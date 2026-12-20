use std::io::Write;

use anyhow::{bail, Result};
use binseq::{cbq, BinseqWriterBuilder};

use crate::{
    cli::{BinseqConfig, BinseqMode, InputFile},
    commands::{encode::processor::Encoder, match_output},
};

/// Encodes FASTX input through binseq's [`FastxEncoderBuilder`](binseq::utils::FastxEncoderBuilder).
///
/// Every group of `inputs` (one file per segment, or one interleaved file) goes to the one
/// output, in group order with `--ordered`; no inputs reads stdin.
pub fn encode_fastx(
    input: &InputFile,
    segments: u8,
    opath: Option<&str>,
    mode: BinseqMode,
    config: &BinseqConfig,
) -> Result<(usize, usize)> {
    let width = if input.interleaved {
        1
    } else {
        segments.into()
    };
    if input.is_stdin() && width > 1 {
        bail!("Cannot read {segments} segments per record from stdin without `-I`");
    }
    if !input.input.len().is_multiple_of(width) {
        bail!(
            "Expected a multiple of {width} input files ({segments} segments per record), found {}",
            input.input.len()
        );
    }
    #[cfg(not(feature = "gcs"))]
    if input.input.iter().any(|path| path.starts_with("gs://")) {
        bail!("Missing feature flag - gcs. To process Google Cloud Storage files, enable the 'gcs' feature flag.");
    }
    let mut encoder = builder(mode, config)
        .segments(segments)
        .encode_fastx(match_output(opath)?)
        .threads(config.threads)
        .ordered(config.ordered);
    if let Some(size) = input.batch_size {
        encoder = encoder.batch_size(size);
    }
    let encoder = if input.is_stdin() {
        encoder.input_stdin()
    } else {
        encoder.input_groups(input.input.chunks(width))
    };
    let counts = encoder.run()?;
    Ok((counts.written, counts.skipped))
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
