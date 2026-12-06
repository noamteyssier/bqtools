use std::io::Write;

use anyhow::{bail, Result};
use binseq::{cbq, BinseqWriterBuilder, SequencingRecordBuilder};
use log::trace;
use paraseq::{
    fastx::{self},
    prelude::{PairedParallelProcessor, ParallelProcessor},
    Record,
};

use crate::{
    cli::{BinseqConfig, BinseqMode},
    commands::{
        encode::{
            processor::Encoder,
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

    if !matches!(collection.collection_type(), fastx::CollectionType::Single) {
        builder = builder.paired(true);
    }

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
    let mut processor = Encoder::new(writer)?;
    process_collection(collection, &mut processor, config.threads)?;
    finish(&mut processor)
}

/// Pushes the first records of the collection's first input (pair) as a codec sample,
/// then rewinds the readers.
fn sample_collection(
    collection: &mut fastx::Collection<BoxedReader>,
    w: &mut cbq::ColumnarBlockWriter<std::io::Sink>,
) -> Result<()> {
    let ctype = collection.collection_type();
    let inner = collection.inner_mut();
    let mut sets = Vec::new();
    let n_readers = if matches!(ctype, fastx::CollectionType::Paired) {
        2
    } else {
        1
    };
    for reader in &mut inner[..n_readers] {
        let mut rset = reader.new_record_set_with_size(CODEC_SAMPLE_SIZE);
        rset.fill(reader)?;
        sets.push(rset);
    }
    push_sample_pairs(&sets, ctype, w)?;
    for (reader, rset) in inner.iter_mut().zip(&mut sets) {
        reader.reload(rset)?;
    }
    Ok(())
}

fn push_sample_pairs(
    sets: &[fastx::RecordSet],
    ctype: fastx::CollectionType,
    w: &mut cbq::ColumnarBlockWriter<std::io::Sink>,
) -> Result<()> {
    let mut r1 = sets[0].iter();
    let mut r2 = sets.get(1).map(|s| s.iter());
    while let Some(rec1) = r1.next() {
        let rec1 = rec1?;
        let rec2 = match (&mut r2, ctype) {
            (Some(r2), _) => r2.next().transpose()?,
            (None, fastx::CollectionType::Interleaved) => r1.next().transpose()?,
            (None, _) => None,
        };
        let (sseq, xseq) = (rec1.seq(), rec2.as_ref().map(Record::seq));
        let rec = SequencingRecordBuilder::default()
            .s_seq(&sseq)
            .opt_s_qual(rec1.qual())
            .s_header(rec1.id())
            .opt_x_seq(xseq.as_deref())
            .opt_x_qual(rec2.as_ref().and_then(Record::qual))
            .opt_x_header(rec2.as_ref().map(Record::id))
            .build()?;
        if !w.push_sample(rec)? {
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
        + for<'a> PairedParallelProcessor<fastx::RefRecord<'a>>,
{
    let kind = match collection.collection_type() {
        fastx::CollectionType::Single => "single",
        fastx::CollectionType::Paired => "paired",
        fastx::CollectionType::Interleaved => "interleaved",
        _ => bail!("Unsupported collection type"),
    };
    trace!(
        "Processing {kind} collection of size {}",
        collection.inner().len()
    );
    match collection.collection_type() {
        fastx::CollectionType::Single => collection.process_parallel(processor, threads, None)?,
        fastx::CollectionType::Paired => {
            collection.process_parallel_paired(processor, threads, None)?;
        }
        _ => collection.process_parallel_interleaved(processor, threads, None)?,
    }
    Ok(())
}

/// Common writer settings for every input type.
fn builder(mode: BinseqMode, config: &BinseqConfig) -> BinseqWriterBuilder {
    if mode == BinseqMode::Vbq {
        crate::commands::utils::warn_vbq_write();
    }
    BinseqWriterBuilder::new(mode.into())
        .block_size(config.block_size)
        .compression(config.compress)
        .compression_level(config.compression_level)
        .headers(config.headers)
        .quality(config.quality)
        .policy(config.policy)
        .bitsize(config.bitsize)
        .codec_policy(cbq::Attribute::Quality, config.quality_codec)
        .codec_policy(cbq::Attribute::Headers, config.header_codec)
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
    config: BinseqConfig,
    paired: bool,
) -> Result<(usize, usize)> {
    use super::utils::get_sequence_len_htslib;
    use anyhow::Context;
    use paraseq::{htslib, prelude::*};

    let ohandle = match_output(opath)?;
    let mut builder = builder(mode, &config).paired(paired);

    if matches!(mode, BinseqMode::Bq) {
        // stdin cannot be read twice to probe the sequence length
        let inpath =
            inpath.context("bq from stdin is unsupported with htslib input, use cbq or vbq")?;
        let (slen, xlen) = get_sequence_len_htslib(inpath, paired)?;
        builder = builder.slen(slen).xlen(xlen);
    }
    let reader = htslib::Reader::from_optional_path(inpath)?;
    // ponytail: no codec sample here (htslib readers cannot rewind), so with `--quality-codec
    // auto` each thread trials its own first block; sample via a second reader if it matters.
    let writer = builder.build(ohandle)?;
    let mut processor = Encoder::new(writer)?;
    if paired {
        reader.process_parallel_interleaved(&mut processor, config.threads)
    } else {
        reader.process_parallel(&mut processor, config.threads)
    }?;
    finish(&mut processor)
}
