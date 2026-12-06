use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    sync::{Arc, Mutex},
};

use aho_corasick::{AhoCorasick, AhoCorasickBuilder, AhoCorasickKind};
#[cfg(feature = "fuzzy")]
use anyhow::bail;
use anyhow::Result;
use binseq::{
    cbq, write::Format, BinseqReader, BinseqRecord, BinseqWriter, BinseqWriterBuilder,
    SequencingRecordBuilder,
};
use gzp::{
    deflate::Gzip,
    par::compress::{ParCompress, ParCompressBuilder},
};
use log::{trace, warn};
#[cfg(feature = "fuzzy")]
use sassy::{profiles::Iupac, EncodedPatterns, Searcher};

/// Builds a case-sensitive Aho-Corasick automaton (DFA unless `no_dfa`).
pub fn corasick_builder(patterns: &[Vec<u8>], no_dfa: bool) -> Result<AhoCorasick> {
    Ok(AhoCorasickBuilder::new()
        .ascii_case_insensitive(false)
        .kind(if no_dfa {
            None
        } else {
            Some(AhoCorasickKind::DFA)
        })
        .build(patterns)?)
}

pub fn match_output<P: AsRef<Path>>(path: Option<P>) -> Result<Box<dyn Write + Send>> {
    let inner: Box<dyn Write + Send> = if let Some(path) = path {
        trace!("Opening writer handle at: {}", path.as_ref().display());
        Box::new(File::create(path)?)
    } else {
        trace!("Opening writer handle to stdout");
        Box::new(io::stdout())
    };
    Ok(Box::new(BufWriter::new(inner)))
}

/// Warns (once per run) that VBQ output is deprecated; call wherever a VBQ writer is built.
pub fn warn_vbq_write() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| {
        warn!("Writing VBQ is deprecated and will be removed in a future release; write CBQ instead (reading VBQ stays supported)");
    });
}

/// Builds a writer with the record layout of the input at `path` (read by `reader`).
///
/// CBQ outputs keep the input's attributes and block size but use the default codec
/// settings rather than the input's, settled once from the start of the input.
pub fn builder_from_reader(reader: &BinseqReader, path: &str) -> Result<BinseqWriterBuilder> {
    Ok(match reader {
        BinseqReader::Bq(r) => BinseqWriterBuilder::from_bq_header(r.header()),
        // VBQ writing is deprecated in binseq 0.12 but VBQ-in, VBQ-out stays supported
        #[allow(deprecated)]
        BinseqReader::Vbq(r) => {
            warn_vbq_write();
            BinseqWriterBuilder::from_vbq_header(r.header())
        }
        BinseqReader::Cbq(r) => {
            settle_codecs(cbq_builder(&r.header()), |w| sample_binseq(path, w))?
        }
        // ponytail: codecs are settled from a second read of the input; buffer the
        // stream's first records if writing BINSEQ from stdin is needed
        BinseqReader::CbqStream(_) => {
            anyhow::bail!("writing BINSEQ output needs a file input, not a stream")
        }
        _ => unimplemented!("Unrecognized reader type"),
    })
}

/// Runs `proc` over `range` of `reader`; `0..usize::MAX` reads a whole stream.
pub fn process<P: binseq::ParallelProcessor>(
    reader: BinseqReader,
    proc: P,
    threads: usize,
    range: std::ops::Range<usize>,
) -> Result<()> {
    use binseq::ParallelReader;
    if range.end == usize::MAX {
        reader.process_parallel(proc, threads)?;
    } else {
        reader.process_parallel_range(proc, threads, range)?;
    }
    Ok(())
}

/// A CBQ builder for the record layout of `header`, with default codec settings.
pub fn cbq_builder(header: &cbq::FileHeader) -> BinseqWriterBuilder {
    BinseqWriterBuilder::new(Format::Cbq)
        .paired(header.is_paired())
        .quality(header.has_qualities())
        .headers(header.has_headers())
        .flags(header.has_flags())
        .block_size(header.block_size as usize)
}

/// Records read ahead to decide CBQ codecs.
pub const CODEC_SAMPLE_SIZE: usize = 4096;

/// Decides the CBQ codec policies once, from the records `fill` pushes with
/// `push_sample`, and fixes them on the CBQ `builder`.
///
/// Every writer built from the result (the global writer, its per-thread buffers, each
/// split output) then codes alike; left on `Auto`, each would trial its own first block.
pub fn settle_codecs(
    builder: BinseqWriterBuilder,
    fill: impl FnOnce(&mut cbq::ColumnarBlockWriter<io::Sink>) -> Result<()>,
) -> Result<BinseqWriterBuilder> {
    let BinseqWriter::Cbq(mut w) = builder.clone().headless(true).build(io::sink())? else {
        return Ok(builder);
    };
    fill(&mut w)?;
    w.settle_codec_policies()?;
    let quality = cbq::Attribute::Quality;
    Ok(builder.codec_policy(quality, w.codec_policy(quality)))
}

/// Pushes the first [`CODEC_SAMPLE_SIZE`] records of the BINSEQ file at `path` as a codec sample.
fn sample_binseq(path: &str, w: &mut cbq::ColumnarBlockWriter<io::Sink>) -> Result<()> {
    if !w.header().has_qualities() {
        return Ok(()); // only the quality codec is trialled
    }
    let reader = BinseqReader::new(path)?;
    let n = reader
        .num_records()?
        .map_or(CODEC_SAMPLE_SIZE, |n| n.min(CODEC_SAMPLE_SIZE));
    let sample = OwnedRecords::default();
    reader.process_parallel_range(sample.clone(), 1, 0..n)?;
    for [sseq, squal, sheader, xseq, xqual, xheader] in sample.0.lock().unwrap().iter() {
        let mut rec = SequencingRecordBuilder::default()
            .s_seq(sseq)
            .s_qual(squal)
            .s_header(sheader);
        if w.header().is_paired() {
            rec = rec.x_seq(xseq).x_qual(xqual).x_header(xheader);
        }
        if !w.push_sample(rec.build()?)? {
            break;
        }
    }
    Ok(())
}

/// Owned copies of records: `[sseq, squal, sheader, xseq, xqual, xheader]`.
#[derive(Clone, Default)]
struct OwnedRecords(Arc<Mutex<Vec<[Vec<u8>; 6]>>>);
impl binseq::ParallelProcessor for OwnedRecords {
    fn process_record<R: BinseqRecord>(&mut self, r: R) -> binseq::Result<()> {
        let fields = [
            r.sseq(),
            r.squal(),
            r.sheader(),
            r.xseq(),
            r.xqual(),
            r.xheader(),
        ];
        self.0.lock().unwrap().push(fields.map(<[u8]>::to_vec));
        Ok(())
    }
}

#[derive(Clone, Copy, Default, Debug, clap::ValueEnum)]
pub enum CompressionType {
    /// Uncompressed
    #[default]
    #[value(name = "u")]
    Uncompressed,
    /// Gzip
    #[value(name = "g")]
    Gzip,
    /// Zstd
    #[value(name = "z")]
    Zstd,
}
impl CompressionType {
    pub fn extension(self) -> Option<&'static str> {
        match self {
            CompressionType::Uncompressed => None,
            CompressionType::Gzip => Some("gz"),
            CompressionType::Zstd => Some("zst"),
        }
    }
}

pub fn compress_passthrough(
    writer: Box<dyn Write + Send>,
    compression_type: CompressionType,
    num_threads: usize,
) -> Result<Box<dyn Write + Send>> {
    match compression_type {
        CompressionType::Uncompressed => Ok(writer),
        CompressionType::Gzip => {
            let encoder: ParCompress<Gzip, _> = ParCompressBuilder::new()
                .num_threads(num_threads)?
                .from_writer(writer);
            Ok(Box::new(encoder))
        }
        CompressionType::Zstd => {
            let mut encoder = zstd::Encoder::new(writer, 3)?;
            encoder.multithread(num_threads as u32)?;
            Ok(Box::new(encoder.auto_finish()))
        }
    }
}

/// Builds a fuzzy (sassy) searcher for one pattern set: validates uniform
/// pattern length, resolves the `max_n_frac` filter (defaulting to
/// `k / pattern_length` when unset), and encodes the patterns into the
/// searcher if any were provided.
#[cfg(feature = "fuzzy")]
pub fn build_fuzzy_searcher(
    patterns: &[Vec<u8>],
    k: usize,
    max_n_frac: Option<f32>,
) -> Result<(Searcher<Iupac>, Option<EncodedPatterns<Iupac>>)> {
    // sassy panics on mixed pattern lengths, so reject them up front
    let pattern_len = patterns.first().map_or(0, Vec::len);
    if let Some(bad) = patterns.iter().find(|p| p.len() != pattern_len) {
        log::error!("Multiple pattern lengths provided - currently cannot handle variable-length patterns in fuzzy matching");
        bail!(
            "Pattern length mismatch: expected length {pattern_len}, found length {}",
            bad.len()
        );
    }
    // default: k / pattern_length, or 1.0 (no restriction) without patterns
    let frac = max_n_frac.unwrap_or_else(|| {
        if pattern_len == 0 {
            1.0
        } else {
            (k as f32 / pattern_len as f32).min(1.0)
        }
    });
    let searcher = Searcher::new_fwd().with_max_n_frac(frac);
    let encoded = (!patterns.is_empty()).then(|| searcher.encode_patterns(patterns));
    Ok((searcher, encoded))
}
