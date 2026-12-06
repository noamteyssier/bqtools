mod decode_binseq;
mod utils;

use crate::cli::{DecodeCommand, FileFormat, InputBinseq, Mate, OutputFile};
pub use decode_binseq::{Decoder, Sample};
pub use utils::{fill_qual, write_record, Batch, SeqRead, SplitWriter};

use anyhow::{bail, Result};
use binseq::BinseqReader;

use crate::commands::utils::segment_labels;
use log::{info, warn};

/// A writer for the records of `reader`: one file per segment with `--prefix`, named
/// after [`segment_labels`].
pub fn build_writer(
    args: &OutputFile,
    format: FileFormat,
    reader: &BinseqReader,
) -> Result<SplitWriter> {
    let num_segments = reader.num_segments();
    if args.prefix.is_some() {
        if num_segments < 2 {
            bail!("Cannot split single-segment records into separate files");
        }
        if args.mate != Mate::Both {
            bail!("`--prefix` writes every segment to its own file; use `-o` with `--mate 1|2`");
        }
        let labels = segment_labels(reader);
        Ok(SplitWriter::Split(args.as_split_writers(format, &labels)?))
    } else {
        if num_segments < 2 && args.mate != Mate::Both {
            warn!("Ignoring `--mate/-m` flag as only single channel found in file");
        }

        // Interleaved writer
        Ok(SplitWriter::Interleaved {
            inner: args.as_writer()?,
        })
    }
}

/// Decode records to the output, optionally keeping only a sample.
pub fn run_with(
    input: &InputBinseq,
    output: &OutputFile,
    sample: impl FnOnce(std::ops::Range<usize>) -> Option<Sample>,
) -> Result<Decoder> {
    let reader = input.reader()?;
    let range = input.range(reader.num_records()?)?;
    let format = output.format()?;
    let writer = build_writer(output, format, &reader)?;
    let mate = if reader.num_segments() > 1 {
        output.mate
    } else {
        Mate::One
    };
    let proc = Decoder::new(writer, format, mate, sample(range.clone()));
    crate::commands::utils::process(reader, proc.clone(), output.threads(), range)?;
    Ok(proc)
}

pub fn run(args: &DecodeCommand) -> Result<()> {
    let proc = run_with(&args.input, &args.output, |_| None)?;
    info!("Processed {} records...", proc.num_records());
    Ok(())
}

#[cfg(test)]
mod tests {
    use anyhow::Result;
    use clap::Parser;
    use itertools::iproduct;
    use tempfile::NamedTempFile;

    use crate::cli::{BinseqMode, FileFormat};
    use crate::testutils::{
        count_binseq, count_fastx_records, encode, write_fastx, Compression, DEFAULT_NUM_RECORDS,
    };

    fn decode(bq_path: &std::path::Path, out_path: &std::path::Path, extra: &[&str]) -> Result<()> {
        let cmd = crate::cli::DecodeCommand::try_parse_from(
            [
                "decode",
                bq_path.to_str().unwrap(),
                "-o",
                out_path.to_str().unwrap(),
            ]
            .into_iter()
            .chain(extra.iter().copied()),
        )?;
        super::run(&cmd)
    }

    /// Round-trip encode→decode preserves the exact record count across all mode/format/compression combos.
    #[test]
    fn test_round_trip_record_count() -> Result<()> {
        for (mode, fmt, comp) in iproduct!(
            BinseqMode::enum_iter(),
            FileFormat::fastx_iter(),
            Compression::all(),
        ) {
            let in_tmp = write_fastx().format(fmt).comp(comp).call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            let out_tmp = NamedTempFile::with_suffix(fmt.fastx_suffix())?;
            decode(bq_tmp.path(), out_tmp.path(), &[])?;

            let count = count_fastx_records(out_tmp.path())?;
            assert_eq!(
                count, DEFAULT_NUM_RECORDS,
                "round-trip record count wrong for {mode:?} {fmt:?} {comp:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_decode_thread_counts() -> Result<()> {
        let in_tmp = write_fastx().nrec(1000).call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        encode(in_tmp.path(), bq_tmp.path())?;

        for threads in ["1", "2", "4"] {
            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            decode(bq_tmp.path(), out_tmp.path(), &["-T", threads])?;
            assert_eq!(count_fastx_records(out_tmp.path())?, 1000);
        }
        Ok(())
    }

    #[test]
    fn test_decode_output_formats() -> Result<()> {
        let in_tmp = write_fastx().call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        encode(in_tmp.path(), bq_tmp.path())?;

        for (fmt_flag, out_suffix) in [("a", ".fasta"), ("q", ".fastq")] {
            let out_tmp = NamedTempFile::with_suffix(out_suffix)?;
            decode(bq_tmp.path(), out_tmp.path(), &["-f", fmt_flag])?;
            assert_eq!(count_fastx_records(out_tmp.path())?, DEFAULT_NUM_RECORDS);
        }
        Ok(())
    }

    /// `--prefix` with a single mate used to silently fall back to stdout.
    #[test]
    fn test_decode_prefix_rejects_single_mate() -> Result<()> {
        let r1 = write_fastx().call()?;
        let r2 = write_fastx().call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1.path().to_str().unwrap(),
            r2.path().to_str().unwrap(),
            "-o",
            bq_tmp.path().to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&cmd)?;

        let dir = tempfile::tempdir()?;
        let prefix = dir.path().join("out");
        let cmd = crate::cli::DecodeCommand::try_parse_from([
            "decode",
            bq_tmp.path().to_str().unwrap(),
            "-p",
            prefix.to_str().unwrap(),
            "-m",
            "1",
        ])?;
        assert!(super::run(&cmd).is_err());
        Ok(())
    }

    /// Paired decode: mate selection produces the correct number of output records.
    ///
    /// The paired CBQ has N records, each holding (R1, R2). Selecting one mate
    /// yields N output records; selecting both (interleaved) yields 2×N.
    #[test]
    fn test_decode_paired_mate_selection() -> Result<()> {
        let r1 = write_fastx().call()?;
        let r2 = write_fastx().call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1.path().to_str().unwrap(),
            r2.path().to_str().unwrap(),
            "-o",
            bq_tmp.path().to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&cmd)?;

        assert_eq!(count_binseq(bq_tmp.path())?, DEFAULT_NUM_RECORDS);

        // mate=1 or mate=2: one mate per pair → N records
        for mate in ["1", "2"] {
            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            decode(bq_tmp.path(), out_tmp.path(), &["-m", mate])?;
            assert_eq!(
                count_fastx_records(out_tmp.path())?,
                DEFAULT_NUM_RECORDS,
                "mate={mate} should yield one record per pair"
            );
        }

        // mate=both: R1 and R2 interleaved into a single file → 2×N records
        {
            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            decode(bq_tmp.path(), out_tmp.path(), &["-m", "both"])?;
            assert_eq!(
                count_fastx_records(out_tmp.path())?,
                2 * DEFAULT_NUM_RECORDS,
                "mate=both should yield two records per pair (interleaved)"
            );
        }

        Ok(())
    }

    /// --span slices a contiguous range of records from the binseq file.
    ///
    /// decode --span 0..50  on a 200-record file → exactly 50 records
    /// decode --span 50..   on a 200-record file → exactly 150 records
    #[test]
    fn test_decode_span() -> Result<()> {
        let nrec = 200usize;

        for mode in BinseqMode::enum_iter() {
            let in_tmp = write_fastx().nrec(nrec).call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            // First 50 records
            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            decode(bq_tmp.path(), out_tmp.path(), &["--span", "0..50"])?;
            assert_eq!(
                count_fastx_records(out_tmp.path())?,
                50,
                "--span 0..50 should yield 50 records for {mode:?}"
            );

            // Records from 50 to end
            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            decode(bq_tmp.path(), out_tmp.path(), &["--span", "50.."])?;
            assert_eq!(
                count_fastx_records(out_tmp.path())?,
                nrec - 50,
                "--span 50.. should yield {} records for {mode:?}",
                nrec - 50
            );
        }
        Ok(())
    }
}
