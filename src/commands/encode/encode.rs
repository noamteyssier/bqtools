use std::io::Write;

use anyhow::{bail, Result};
use binseq::{cbq, BinseqWriterBuilder};
use log::trace;
use paraseq::{
    fastx::{self},
    prelude::{MultiParallelProcessor, PairedParallelProcessor, ParallelProcessor},
};

use crate::{
    cli::{BinseqConfig, BinseqMode},
    commands::{
        encode::{
            processor::{with_spot, Encoder},
            utils::{get_interleaved_sequence_len, get_sequence_len},
        },
        match_output,
        utils::{settle_codecs, CODEC_SAMPLE_SIZE},
    },
    types::BoxedReader,
};

pub fn encode_collection(
    mut collection: fastx::Collection<BoxedReader>,
    opath: Option<&str>,
    mode: BinseqMode,
    mut config: BinseqConfig,
) -> Result<(usize, usize)> {
    if let Some(infmt) = collection.unique_format() {
        if infmt == fastx::Format::Fasta {
            config.quality = false;
        }
    } else {
        bail!("All input files must have the same format.");
    }
    let ohandle = match_output(opath)?;
    let mut builder = builder(mode, &config);

    let (n_readers, per_reader) = spot_shape(collection.collection_type());
    builder = builder.segments((n_readers * per_reader) as u8);

    // insert the slen and xlen on the builder for BQ
    if matches!(mode, BinseqMode::Bq) {
        let ctype = collection.collection_type();
        let inner = collection.inner_mut();
        match ctype {
            fastx::CollectionType::Single => {
                let slen = get_sequence_len(&mut inner[0])?;
                builder = builder.slen(slen);
            }
            fastx::CollectionType::Paired => {
                let slen = get_sequence_len(&mut inner[0])?;
                let xlen = get_sequence_len(&mut inner[1])?;
                builder = builder.slen(slen).xlen(xlen);
            }
            fastx::CollectionType::Interleaved => {
                let (slen, xlen) = get_interleaved_sequence_len(&mut inner[0])?;
                builder = builder.slen(slen).xlen(xlen);
            }
            _ => {
                bail!("Unsupported collection type found in `encode_collection_bq`");
            }
        }
    }
    if matches!(mode, BinseqMode::Cbq) && config.quality {
        builder = settle_codecs(builder, |w| sample_collection(&mut collection, w))?;
    }
    let writer = builder.build(ohandle)?;
    let mut processor = Encoder::new(writer)?.ordered(config.ordered);
    process_collection(collection, &mut processor, config.threads)?;
    finish(&mut processor)
}

/// Readers per spot and consecutive records per reader in a spot; their product is the
/// number of segments per record.
fn spot_shape(ctype: fastx::CollectionType) -> (usize, usize) {
    match ctype {
        fastx::CollectionType::Single => (1, 1),
        fastx::CollectionType::Paired => (2, 1),
        fastx::CollectionType::Interleaved => (1, 2),
        fastx::CollectionType::Multi { arity } => (arity, 1),
        fastx::CollectionType::InterleavedMulti { arity } => (1, arity),
    }
}

/// Pushes the first records of the collection's first spot of inputs as a codec sample,
/// then rewinds the readers.
fn sample_collection(
    collection: &mut fastx::Collection<BoxedReader>,
    w: &mut cbq::ColumnarBlockWriter<std::io::Sink>,
) -> Result<()> {
    let (n_readers, per_reader) = spot_shape(collection.collection_type());
    let inner = collection.inner_mut();
    let mut sets = Vec::new();
    for reader in &mut inner[..n_readers] {
        let mut rset = reader.new_record_set_with_size(CODEC_SAMPLE_SIZE * per_reader);
        rset.fill(reader)?;
        sets.push(rset);
    }
    push_sample_spots(&sets, per_reader, w)?;
    for (reader, rset) in inner.iter_mut().zip(&mut sets) {
        reader.reload(rset)?;
    }
    Ok(())
}

/// Pushes spots of `per_reader` consecutive records from each of `sets` until a set runs out.
fn push_sample_spots(
    sets: &[fastx::RecordSet],
    per_reader: usize,
    w: &mut cbq::ColumnarBlockWriter<std::io::Sink>,
) -> Result<()> {
    let mut iters: Vec<_> = sets.iter().map(fastx::RecordSet::iter).collect();
    let mut spot = Vec::new();
    'spots: loop {
        spot.clear();
        for it in &mut iters {
            for _ in 0..per_reader {
                match it.next() {
                    Some(rec) => spot.push(rec?),
                    None => break 'spots,
                }
            }
        }
        if !with_spot(&spot, |rec| w.push_sample(rec))? {
            break;
        }
    }
    Ok(())
}

fn process_collection<P>(
    collection: fastx::Collection<BoxedReader>,
    processor: &mut P,
    threads: usize,
) -> Result<()>
where
    P: for<'a> ParallelProcessor<fastx::RefRecord<'a>>
        + for<'a> PairedParallelProcessor<fastx::RefRecord<'a>>
        + for<'a> MultiParallelProcessor<fastx::RefRecord<'a>>,
{
    trace!(
        "Processing {:?} collection of size {}",
        collection.collection_type(),
        collection.inner().len()
    );
    match collection.collection_type() {
        fastx::CollectionType::Single => collection.process_parallel(processor, threads, None)?,
        fastx::CollectionType::Paired => {
            collection.process_parallel_paired(processor, threads, None)?;
        }
        fastx::CollectionType::Interleaved => {
            collection.process_parallel_interleaved(processor, threads, None)?;
        }
        fastx::CollectionType::Multi { .. } => {
            collection.process_parallel_multi(processor, threads, None)?;
        }
        fastx::CollectionType::InterleavedMulti { .. } => {
            collection.process_parallel_multi_interleaved(processor, threads, None)?;
        }
    }
    Ok(())
}

/// Common writer settings for every input type.
fn builder(mode: BinseqMode, config: &BinseqConfig) -> BinseqWriterBuilder {
    crate::commands::utils::warn_deprecated_write(mode);
    let builder = BinseqWriterBuilder::new(mode.into())
        .block_size(config.block_size)
        .compression(config.compress)
        .compression_level(config.compression_level)
        .headers(config.headers)
        .quality(config.quality)
        .policy(config.policy)
        .bitsize(config.bitsize)
        .codec_policy(cbq::Attribute::Quality, config.quality_codec)
        .codec_policy(cbq::Attribute::Headers, config.header_codec);
    config
        .metadata
        .iter()
        .fold(builder, |b, (key, value)| b.metadata(key, value))
}

/// Finish the writer and return the `(written, skipped)` record counts.
fn finish<W: Write + Send>(processor: &mut Encoder<W>) -> Result<(usize, usize)> {
    processor.finish()?;
    Ok(processor.counts())
}

#[cfg(feature = "htslib")]
pub fn encode_htslib(
    inpath: Option<&str>,
    opath: Option<&str>,
    mode: BinseqMode,
    config: &BinseqConfig,
    paired: bool,
) -> Result<(usize, usize)> {
    use super::{
        htslib::{header_lines, HtslibEncoder},
        utils::get_sequence_len_htslib,
    };
    use crate::commands::utils::SAM_HEADER_KEY;
    use anyhow::Context;
    use paraseq::{
        htslib,
        prelude::*,
        rust_htslib::bam::{self, Read},
    };

    let ohandle = match_output(opath)?;
    let mut builder = builder(mode, config).segments(1 + u8::from(paired));

    if matches!(mode, BinseqMode::Bq) {
        // stdin cannot be read twice to probe the sequence length
        let inpath =
            inpath.context("bq from stdin is unsupported with htslib input, use cbq or vbq")?;
        let (slen, xlen) = get_sequence_len_htslib(inpath, paired)?;
        builder = builder.slen(slen).xlen(xlen);
    }
    let reader = match inpath {
        Some(path) => bam::Reader::from_path(path)?,
        None => bam::Reader::from_stdin()?,
    };
    let keep_tags = config.tags && matches!(mode, BinseqMode::Cbq);
    // a `--meta` entry of the same key wins
    if keep_tags && config.metadata.iter().all(|(k, _)| k != SAM_HEADER_KEY) {
        let lines = header_lines(reader.header().as_bytes());
        if !lines.is_empty() {
            builder = builder.metadata(SAM_HEADER_KEY, lines);
        }
    }
    let reader = htslib::Reader::from_reader(reader);
    // ponytail: no codec sample here (htslib readers cannot rewind), so with `--quality-codec
    // auto` each thread trials its own first block; sample via a second reader if it matters.
    let writer = builder.build(ohandle)?;
    let mut processor =
        HtslibEncoder::new(Encoder::new(writer)?.ordered(config.ordered), keep_tags);
    if paired {
        reader.process_parallel_interleaved(&mut processor, config.threads)
    } else {
        reader.process_parallel(&mut processor, config.threads)
    }?;
    processor.warn_conflicts();
    finish(&mut processor.inner)
}
