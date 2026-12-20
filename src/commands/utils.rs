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
    SequencingRecord, SequencingSegment, MAX_INLINE_SEGMENTS,
};
use gzp::{
    deflate::Gzip,
    par::compress::{ParCompress, ParCompressBuilder},
};
use log::{trace, warn};

use crate::cli::{BinseqMode, MetaOverrides};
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

/// Warns (once per run) that writing `mode` is deprecated if it is BQ or VBQ; call
/// wherever a BINSEQ writer is built.
pub fn warn_deprecated_write(mode: BinseqMode) {
    static ONCE: std::sync::Once = std::sync::Once::new();
    if mode != BinseqMode::Cbq {
        ONCE.call_once(|| {
            warn!("Writing {} is deprecated and will be removed in a future release; write CBQ instead (reading it stays supported)", mode.name());
        });
    }
}

/// Builds a `mode` writer with the record layout and metadata (plus `meta`) of the input
/// at `path` (read by `reader`).
///
/// CBQ output works from any input and uses the default codec settings, settled once from
/// the start of the input. BQ and VBQ writing is deprecated, so those need an input of
/// the same mode, whose settings they keep.
pub fn builder_from_reader(
    reader: &BinseqReader,
    path: &str,
    mode: BinseqMode,
    meta: &MetaOverrides,
    keep: Option<&[usize]>,
) -> Result<BinseqWriterBuilder> {
    warn_deprecated_write(mode);
    meta.check(
        Some(mode),
        keep.map_or(reader.num_segments(), <[usize]>::len),
    )?;
    Ok(match (reader, mode) {
        // ponytail: codecs are settled from a second read of the input; buffer the
        // stream's first records if writing BINSEQ from stdin is needed
        (BinseqReader::CbqStream(_), _) => {
            anyhow::bail!("writing BINSEQ output needs a file input, not a stream")
        }
        (_, BinseqMode::Bq | BinseqMode::Vbq) if keep.is_some() => {
            anyhow::bail!("`--seg` needs cbq output (e.g. `-o out.cbq`)")
        }
        #[allow(deprecated)]
        (BinseqReader::Bq(r), BinseqMode::Bq) => BinseqWriterBuilder::from_bq_header(r.header()),
        #[allow(deprecated)]
        (BinseqReader::Vbq(r), BinseqMode::Vbq) => BinseqWriterBuilder::from_vbq_header(r.header()),
        (_, BinseqMode::Cbq) => {
            let metadata = kept_names(reader_metadata(reader), &segment_labels(reader), keep);
            let builder = cbq_builder(reader, record_fields(reader), &meta.apply(metadata), keep);
            settle_from_file(builder, path, keep)?
        }
        (_, mode) => anyhow::bail!(
            "writing {} needs {} input; write CBQ instead (e.g. `-o out.cbq`)",
            mode.name(),
            mode.name()
        ),
    })
}

/// Fixes the CBQ codecs of `builder` from the first records of the BINSEQ file at `path`
/// (their `keep` segments).
pub fn settle_from_file(
    builder: BinseqWriterBuilder,
    path: &str,
    keep: Option<&[usize]>,
) -> Result<BinseqWriterBuilder> {
    settle_codecs(builder, |w| sample_binseq(path, w, keep))
}

/// The segments `mask` selects (0-based), or `None` when it selects every one.
pub fn kept_segments(mask: &[bool]) -> Option<Arc<[usize]>> {
    if mask.iter().all(|&m| m) {
        return None;
    }
    Some((0..mask.len()).filter(|&i| mask[i]).collect())
}

/// `metadata` with its [`SEGMENTS_KEY`] entry naming only the `keep` segments (by their
/// `labels`), when not every segment is kept.
pub fn kept_names(
    mut metadata: Vec<(String, String)>,
    labels: &[String],
    keep: Option<&[usize]>,
) -> Vec<(String, String)> {
    let Some(keep) = keep else {
        return metadata;
    };
    let names = keep
        .iter()
        .map(|&i| labels[i].as_str())
        .collect::<Vec<_>>()
        .join(",");
    metadata.retain(|(k, _)| k != SEGMENTS_KEY);
    metadata.push((SEGMENTS_KEY.to_string(), names));
    metadata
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

/// Whether the records of `reader` store `[qualities, headers, flags]`.
pub fn record_fields(reader: &BinseqReader) -> [bool; 3] {
    let cbq = |h: &cbq::FileHeader| [h.has_qualities(), h.has_headers(), h.has_flags()];
    match reader {
        BinseqReader::Bq(r) => [false, false, r.header().flags],
        BinseqReader::Vbq(r) => {
            let h = r.header();
            [h.qual, h.headers, h.flags]
        }
        BinseqReader::Cbq(r) => cbq(&r.header()),
        BinseqReader::CbqStream(r) => cbq(r.header()),
        _ => unimplemented!("Unrecognized reader type"),
    }
}

/// Whether any record of `reader` may have tags (a stream cannot tell in advance).
pub fn has_tags(reader: &BinseqReader) -> bool {
    match reader {
        // an unreadable header counts as a yes: reading the records reports the error
        BinseqReader::Cbq(r) => r
            .iter_block_headers()
            .any(|b| b.map_or(true, |b| b.get(cbq::Attribute::Tags).is_some())),
        BinseqReader::CbqStream(_) => true,
        _ => false,
    }
}

/// The metadata entries of `reader`, in order (none for BQ/VBQ).
pub fn reader_metadata(reader: &BinseqReader) -> Vec<(String, String)> {
    reader
        .metadata()
        .iter()
        .flat_map(|m| m.iter())
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect()
}

/// A CBQ builder for `reader`'s segment count, or the `keep` segments (and block size, for
/// CBQ input), storing `[qualities, headers, flags]` and `metadata`, with default codec
/// settings.
pub fn cbq_builder(
    reader: &BinseqReader,
    [quality, headers, flags]: [bool; 3],
    metadata: &[(String, String)],
    keep: Option<&[usize]>,
) -> BinseqWriterBuilder {
    let builder = BinseqWriterBuilder::new(Format::Cbq)
        .segments(keep.map_or(reader.num_segments(), <[usize]>::len) as u8)
        .quality(quality)
        .headers(headers)
        .flags(flags);
    let builder = metadata
        .iter()
        .fold(builder, |b, (key, value)| b.metadata(key, value));
    match reader {
        BinseqReader::Cbq(r) => builder.block_size(r.header().block_size as usize),
        _ => builder,
    }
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

/// Pushes the `keep` segments of the first [`CODEC_SAMPLE_SIZE`] records of the BINSEQ file
/// at `path` as a codec sample.
fn sample_binseq(
    path: &str,
    w: &mut cbq::ColumnarBlockWriter<io::Sink>,
    keep: Option<&[usize]>,
) -> Result<()> {
    if !w.header().has_qualities() {
        return Ok(()); // only the quality codec is trialled
    }
    let reader = BinseqReader::new(path)?;
    let n = reader
        .num_records()?
        .map_or(CODEC_SAMPLE_SIZE, |n| n.min(CODEC_SAMPLE_SIZE));
    let sample = OwnedRecords::default();
    reader.process_parallel_range(sample.clone(), 1, 0..n)?;
    for (flag, segs) in sample.0.lock().unwrap().iter() {
        let seg = |j: usize| {
            let [seq, qual, header] = &segs[keep.map_or(j, |k| k[j])];
            SequencingSegment::new(seq).qual(qual).header(header)
        };
        let n = keep.map_or(segs.len(), <[usize]>::len);
        if !with_segments(n, seg, *flag, |rec| w.push_sample(rec))? {
            break;
        }
    }
    Ok(())
}

/// An owned record: its flag and each segment's `[seq, qual, header]`.
type OwnedRecord = (Option<u64>, Vec<[Vec<u8>; 3]>);

/// Owned copies of records.
#[derive(Clone, Default)]
struct OwnedRecords(Arc<Mutex<Vec<OwnedRecord>>>);
impl binseq::ParallelProcessor for OwnedRecords {
    fn process_record<R: BinseqRecord>(&mut self, r: R) -> binseq::Result<()> {
        let segs = r
            .segments()
            .map(|s| [s.seq(), s.qual(), s.header()].map(<[u8]>::to_vec))
            .collect();
        self.0.lock().unwrap().push((r.flag(), segs));
        Ok(())
    }
}

/// Calls `f` with the slices `get(0..n)` (e.g. one sequence per segment), held inline
/// when they fit.
pub fn with_slices<'a, T>(
    n: usize,
    get: impl Fn(usize) -> &'a [u8],
    f: impl FnOnce(&[&'a [u8]]) -> T,
) -> T {
    if n <= MAX_INLINE_SEGMENTS {
        let slices: [&[u8]; MAX_INLINE_SEGMENTS] =
            std::array::from_fn(|i| if i < n { get(i) } else { &[] });
        f(&slices[..n])
    } else {
        let slices: Vec<_> = (0..n).map(get).collect();
        f(&slices)
    }
}

/// Metadata key naming a file's segments, comma-separated in order (e.g. `R1,R2,I1`).
pub const SEGMENTS_KEY: &str = "segments";

/// Metadata key of the `@RG`, `@PG` and `@CO` lines of a SAM header, newline-separated.
pub const SAM_HEADER_KEY: &str = "sam_header";

/// Names of the segments of `reader`'s records, for output file names: the
/// [`SEGMENTS_KEY`] metadata entry when it is valid, else `R1`..`RN`.
pub fn segment_labels(reader: &BinseqReader) -> Vec<String> {
    let n = reader.num_segments();
    let entry = reader.metadata().and_then(|m| m.get(SEGMENTS_KEY));
    entry
        .and_then(|value| {
            let names = parse_segment_names(value, n);
            if names.is_none() {
                warn!("Ignoring `{SEGMENTS_KEY}={value}` metadata: expected {n} unique comma-separated names usable in file names");
            }
            names
        })
        .unwrap_or_else(|| (1..=n).map(|i| format!("R{i}")).collect())
}

/// Rejects a `--meta` [`SEGMENTS_KEY`] entry in `entries` that does not name each of `n`
/// segments.
pub fn check_segments_meta(entries: &[(String, String)], n: usize) -> Result<()> {
    if let Some((_, value)) = entries.iter().find(|(k, _)| k == SEGMENTS_KEY) {
        if parse_segment_names(value, n).is_none() {
            anyhow::bail!("--meta {SEGMENTS_KEY}={value} must give {n} unique comma-separated names (one per segment) usable in file names");
        }
    }
    Ok(())
}

/// `n` unique names from comma-separated `value`; `None` unless each is a non-empty
/// file-name part (no path separators, not `.`/`..`).
fn parse_segment_names(value: &str, n: usize) -> Option<Vec<String>> {
    let names: Vec<String> = value.split(',').map(|s| s.trim().to_string()).collect();
    let usable =
        |s: &String| !s.is_empty() && s != "." && s != ".." && !s.contains(['/', '\\', '\0']);
    let unique = names.iter().collect::<std::collections::HashSet<_>>().len() == names.len();
    (names.len() == n && unique && names.iter().all(usable)).then_some(names)
}

/// Calls `f` with a record of the `n` segments `seg(0..n)`, held inline when they fit.
pub fn with_segments<'a, T>(
    n: usize,
    seg: impl Fn(usize) -> SequencingSegment<'a>,
    flag: Option<u64>,
    f: impl FnOnce(SequencingRecord<'_>) -> T,
) -> T {
    if n <= MAX_INLINE_SEGMENTS {
        let mut rec = (0..n).fold(SequencingRecord::new(), |r, i| r.segment(seg(i)));
        rec.flag = flag;
        f(rec)
    } else {
        let segs: Vec<_> = (0..n).map(seg).collect();
        f(SequencingRecord::from_segments(&segs, flag))
    }
}

/// Calls `f` with a [`SequencingRecord`] copy of `r`: its `keep` segments (every one when
/// `None`), its flag, its tags, and its qualities when it has them.
pub fn copy_record<R: BinseqRecord, T>(
    r: &R,
    keep: Option<&[usize]>,
    f: impl FnOnce(SequencingRecord<'_>) -> T,
) -> T {
    let qual = r.has_quality();
    let seg = |j| {
        let i = keep.map_or(j, |k| k[j]);
        SequencingSegment::new(r.seg_seq(i))
            .opt_qual(qual.then(|| r.seg_qual(i)))
            .header(r.seg_header(i))
    };
    let n = keep.map_or(r.num_segments(), <[usize]>::len);
    with_segments(n, seg, r.flag(), |rec| f(rec.tags(r.tags().as_bytes())))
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

#[cfg(test)]
mod tests {
    use super::parse_segment_names;

    #[test]
    fn segment_names_need_one_unique_file_name_per_segment() {
        let names = |v, n| parse_segment_names(v, n);
        assert_eq!(names("R1, R2,I1", 3).unwrap(), ["R1", "R2", "I1"]);
        assert!(names("R1,R2", 3).is_none(), "too few");
        assert!(names("R1,R2,I1,I2", 3).is_none(), "too many");
        assert!(names("R1,R1", 2).is_none(), "repeated");
        assert!(names("R1,", 2).is_none(), "empty");
        assert!(names("R1,../x", 2).is_none(), "path");
        assert!(names("R1,..", 2).is_none(), "parent dir");
    }
}

/// `-s 2` writes only R2 to BINSEQ output, in every command that writes records.
#[cfg(test)]
#[allow(clippy::similar_names)]
mod seg_output_tests {
    use anyhow::Result;
    use binseq::BinseqReader;
    use clap::Parser;
    use tempfile::NamedTempFile;

    use crate::cli::{
        CatCommand, DecodeCommand, GrepCommand, RevcompCommand, SampleCommand, SplitCommand,
    };
    use crate::testutils::write_fastx;

    /// Sorted sequences of the FASTA decode of `path` with `args` (e.g. `-s 2`).
    fn seqs(path: &str, args: &[&str]) -> Result<Vec<String>> {
        let out = NamedTempFile::with_suffix(".fasta")?;
        let argv = ["decode", path, "-o", out.path().to_str().unwrap()];
        let cmd = DecodeCommand::try_parse_from(argv.iter().chain(args))?;
        crate::commands::decode::run(&cmd)?;
        let text = std::fs::read_to_string(out.path())?;
        let mut seqs: Vec<_> = text
            .lines()
            .filter(|l| !l.starts_with('>'))
            .map(String::from)
            .collect();
        seqs.sort();
        Ok(seqs)
    }

    fn check(path: &str, want: &[String]) -> Result<()> {
        let reader = BinseqReader::new(path)?;
        assert_eq!(reader.num_segments(), 1, "{path}");
        assert_eq!(
            reader.metadata().and_then(|m| m.get("segments")),
            Some("R2"),
            "{path}"
        );
        assert_eq!(seqs(path, &[])?, want, "{path}");
        Ok(())
    }

    #[test]
    fn test_seg_selects_written_segments() -> Result<()> {
        let (r1, r2) = (write_fastx().call()?, write_fastx().call()?);
        let input = NamedTempFile::with_suffix(".cbq")?;
        let input = input.path().to_str().unwrap();
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1.path().to_str().unwrap(),
            r2.path().to_str().unwrap(),
            "-o",
            input,
        ])?;
        crate::commands::encode::run(&cmd)?;
        let want = seqs(input, &["-s", "2"])?;

        let tmp = tempfile::tempdir()?;
        let out = |name: &str| tmp.path().join(name).to_str().unwrap().to_string();
        let (s, c, g, r) = (out("s.cbq"), out("c.cbq"), out("g.cbq"), out("r.cbq"));
        crate::commands::sample::run(&SampleCommand::try_parse_from([
            "sample", input, "-F", "1", "-s", "2", "-o", &s,
        ])?)?;
        crate::commands::cat::run(CatCommand::try_parse_from([
            "cat", input, "-s", "2", "-o", &c,
        ])?)?;
        // `-v` of a pattern no record has keeps every record
        crate::commands::grep::run(&GrepCommand::try_parse_from([
            "grep", input, "-v", "XXXX", "-s", "2", "-o", &g,
        ])?)?;
        // `-t 1`: only R1 is reverse complemented, so R2 is written unchanged
        crate::commands::revcomp::run(&RevcompCommand::try_parse_from([
            "revcomp", input, "-t", "1", "-s", "2", "-o", &r,
        ])?)?;
        for path in [&s, &c, &g, &r] {
            check(path, &want)?;
        }

        let pats = NamedTempFile::with_suffix(".txt")?;
        std::fs::write(pats.path(), "ACGT")?;
        let outdir = out("split");
        crate::commands::split::run(&SplitCommand::try_parse_from([
            "split",
            input,
            "--file",
            pats.path().to_str().unwrap(),
            "-s",
            "2",
            "-o",
            &outdir,
            "--quiet",
        ])?)?;
        let mut split = Vec::new();
        for entry in std::fs::read_dir(&outdir)? {
            let path = entry?.path();
            let path = path.to_str().unwrap();
            assert_eq!(BinseqReader::new(path)?.num_segments(), 1, "{path}");
            split.extend(seqs(path, &[])?);
        }
        split.sort();
        assert_eq!(split, want);
        Ok(())
    }
}
