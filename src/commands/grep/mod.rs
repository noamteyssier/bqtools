mod engine;
mod filter;
mod pattern_count;
mod patterns;
mod range;

pub use engine::{Engine, Spans};
use filter::{FilterEncoder, FilterProcessor};
use pattern_count::{PatternCountProcessor, PatternCounter};
pub use patterns::{Pattern, PatternCollection, PatternSets, Target};
pub use range::SimpleRange;

use super::{decode::build_writer, encode::processor::Encoder, match_output};
use crate::{
    cli::{output_mode, BinseqMode, FileFormat, GrepCommand},
    commands::{
        decode::SplitWriter,
        utils::{builder_from_reader, kept_segments, record_fields, segment_labels},
    },
};

use anyhow::Result;
use binseq::{cbq, prelude::*};

/// Every pattern with its target segments; `labels` names the file's segments.
fn load_patterns(args: &GrepCommand, labels: &[String]) -> Result<PatternSets> {
    let mut patterns = args.grep.pattern_sets(labels)?;
    if args.grep.rc {
        patterns.reverse_complement()?;
    }
    Ok(patterns)
}

/// `and_logic` (all patterns must hit) only applies to plain grep, not `-P`.
fn build_engine(args: &GrepCommand, patterns: &PatternSets, and_logic: bool) -> Result<Engine> {
    #[cfg(feature = "fuzzy")]
    if args.grep.fuzzy_args.fuzzy {
        return Engine::fuzzy(
            patterns,
            args.grep.fuzzy_args.distance,
            args.grep.fuzzy_args.inexact,
            args.grep.fuzzy_args.max_n_frac,
        );
    }
    if patterns.use_fixed(args.grep.fixed) {
        if and_logic {
            // ponytail: the regex crate's literal search beats aho-corasick's
            // overlapping scan for the few patterns AND is used with; switch
            // back if AND over hundreds of fixed patterns matters
            Engine::regex(&patterns.escaped()?)
        } else {
            Engine::aho_corasick(patterns, args.grep.no_dfa)
        }
    } else {
        Engine::regex(patterns)
    }
}

fn run_pattern_count(
    args: &GrepCommand,
    reader: BinseqReader,
    patterns: &PatternSets,
    range: std::ops::Range<usize>,
) -> Result<()> {
    let counter = PatternCounter::new(
        build_engine(args, patterns, false)?,
        patterns,
        args.grep.invert,
    );
    let proc = PatternCountProcessor::new(
        counter,
        args.grep.range.unwrap_or_default(),
        args.grep.header,
    );
    crate::commands::utils::process(reader, proc.clone(), args.output.threads(), range)?;
    proc.pprint_pattern_counts()?;
    Ok(())
}

fn filter_processor(
    args: &GrepCommand,
    writer: SplitWriter,
    format: FileFormat,
    patterns: &PatternSets,
    mask: Vec<bool>,
    count: bool,
) -> Result<FilterProcessor> {
    // AND vs OR logic is only meaningful when combining 2+ patterns
    let and_logic = args.grep.and_logic() && patterns.len() > 1;
    Ok(FilterProcessor::new(
        build_engine(args, patterns, and_logic)?,
        and_logic,
        args.grep.invert,
        count,
        args.grep.frac,
        args.grep.range.unwrap_or_default(),
        args.grep.header,
        writer,
        format,
        mask,
        args.should_color(),
    ))
}

fn run_grep(
    args: &GrepCommand,
    reader: BinseqReader,
    writer: SplitWriter,
    format: FileFormat,
    patterns: &PatternSets,
    mask: Vec<bool>,
    range: std::ops::Range<usize>,
) -> Result<()> {
    let count = args.grep.count || args.grep.frac;
    let proc = filter_processor(args, writer, format, patterns, mask, count)?;
    crate::commands::utils::process(reader, proc.clone(), args.output.threads(), range)?;
    if count {
        proc.pprint_counts();
    }

    Ok(())
}

/// Writes the matching records (their `mask` segments) to the BINSEQ file at `-o`.
fn run_binseq(
    args: &GrepCommand,
    reader: BinseqReader,
    patterns: &PatternSets,
    mask: Vec<bool>,
    range: std::ops::Range<usize>,
) -> Result<()> {
    let path = args.output.output.as_deref();
    let keep = kept_segments(&mask);
    let mode = output_mode(path);
    let writer = builder_from_reader(
        &reader,
        args.input.path(),
        mode,
        &args.meta,
        keep.as_deref(),
    )?
    .build(match_output(path)?)?;
    // the filter only selects (count mode, nothing written); `Encoder` writes
    let sink = SplitWriter::Interleaved {
        inner: Box::new(std::io::sink()),
    };
    let filter = filter_processor(args, sink, FileFormat::Fastq, patterns, mask, true)?;
    let mut proc = FilterEncoder {
        filter,
        inner: Encoder::new(writer)?.keep(keep),
    };
    crate::commands::utils::process(reader, proc.clone(), args.output.threads(), range)?;
    proc.inner.finish()?;
    Ok(())
}

/// Count modes never write records, so a CBQ reader only needs the column searched.
fn count_only_decode(args: &GrepCommand, reader: &mut BinseqReader) {
    if args.grep.count || args.grep.frac || args.grep.pattern_count {
        let searched = if args.grep.header {
            cbq::Attribute::Headers
        } else {
            cbq::Attribute::Seq
        };
        reader.set_decode(cbq::AttributeSet::new(&[searched]));
    }
}

pub fn run(args: &GrepCommand) -> Result<()> {
    args.grep.validate()?;
    let mut reader = args.input.reader()?;
    let range = args.input.range(reader.num_records()?)?;
    count_only_decode(args, &mut reader);
    let labels = segment_labels(&reader);
    let mask = args.output.seg.mask(&labels)?;
    let patterns = load_patterns(args, &labels)?;
    if args.grep.pattern_count {
        return run_pattern_count(args, reader, &patterns, range);
    }
    if args
        .output
        .output
        .as_deref()
        .is_some_and(|p| BinseqMode::determine(p).is_ok())
    {
        return run_binseq(args, reader, &patterns, mask, range);
    }
    args.meta.check(None, 0)?;
    let format = args.output.format(record_fields(&reader)[0])?;
    let writer = build_writer(&args.output, format, &reader)?;
    run_grep(args, reader, writer, format, &patterns, mask, range)
}

#[cfg(test)]
mod tests {
    use anyhow::Result;
    use clap::Parser;
    use itertools::iproduct;
    use tempfile::NamedTempFile;

    use crate::cli::{BinseqMode, FileFormat};
    use crate::testutils::{count_fastx_records, write_fastx, DEFAULT_NUM_RECORDS};

    fn encode(in_path: &std::path::Path, out_path: &std::path::Path) -> Result<()> {
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&cmd)
    }

    fn grep_count(bq_path: &std::path::Path, pattern: &str, invert: bool) -> Result<usize> {
        // Build a grep command that writes to a temp file and count the result.
        let out_tmp = NamedTempFile::with_suffix(".fastq")?;
        let mut args = vec![
            "grep",
            bq_path.to_str().unwrap(),
            pattern,
            "-o",
            out_tmp.path().to_str().unwrap(),
        ];
        if invert {
            args.push("-v");
        }
        let cmd = crate::cli::GrepCommand::try_parse_from(args)?;
        super::run(&cmd)?;
        count_fastx_records(out_tmp.path())
    }

    /// `-t 1` searches like a `1:` prefix; `-s` never changes what matches.
    #[test]
    fn test_grep_target_and_seg() -> Result<()> {
        let (r1, r2) = (write_fastx().call()?, write_fastx().call()?);
        let bq = NamedTempFile::with_suffix(".cbq")?;
        let bq = bq.path().to_str().unwrap();
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1.path().to_str().unwrap(),
            r2.path().to_str().unwrap(),
            "-o",
            bq,
        ])?;
        crate::commands::encode::run(&cmd)?;
        let count = |args: &[&str]| -> Result<usize> {
            let out = NamedTempFile::with_suffix(".fastq")?;
            let argv = ["grep", bq, "-o", out.path().to_str().unwrap()];
            super::run(&crate::cli::GrepCommand::try_parse_from(
                argv.iter().chain(args),
            )?)?;
            count_fastx_records(out.path())
        };
        let in_r1 = count(&["-e", "1:ACGTA"])?;
        assert_eq!(count(&["ACGTA", "-t", "1"])?, in_r1);
        let anywhere = count(&["ACGTA"])?;
        assert!(anywhere > in_r1, "{anywhere} vs {in_r1}");
        // interleaved output has two FASTQ records per match, `-s 2` one; it still
        // searches both segments
        assert_eq!(count(&["ACGTA", "-s", "2"])? * 2, anywhere);
        // explicit SEG: wins over -t
        assert_eq!(count(&["-e", "1:ACGTA", "-t", "2"])?, in_r1);
        Ok(())
    }

    /// `-o out.cbq` writes the same records the FASTQ output holds, from any input mode.
    #[test]
    fn test_grep_cbq_output() -> Result<()> {
        for (mode, invert) in iproduct!(BinseqMode::enum_iter(), [false, true]) {
            let in_tmp = write_fastx().call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;
            let out = NamedTempFile::with_suffix(".cbq")?;
            let mut argv = vec![
                "grep",
                bq_tmp.path().to_str().unwrap(),
                "ACG",
                "-o",
                out.path().to_str().unwrap(),
                "--meta",
                "k=v",
            ];
            if invert {
                argv.push("-v");
            }
            super::run(&crate::cli::GrepCommand::try_parse_from(argv)?)?;
            let n = crate::testutils::count_binseq(out.path())?;
            assert_eq!(n, grep_count(bq_tmp.path(), "ACG", invert)?, "{mode:?}");
            assert!(n > 0 && n < DEFAULT_NUM_RECORDS, "{mode:?}: {n}");
        }
        Ok(())
    }

    /// grep returns a count ≤ total records and > 0 for a short common pattern.
    #[test]
    fn test_grep_basic_count() -> Result<()> {
        for mode in BinseqMode::enum_iter() {
            let in_tmp = write_fastx().call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            let count = grep_count(bq_tmp.path(), "A", false)?;
            assert!(count > 0, "grep count should be > 0 for {mode:?}");
            assert!(
                count <= DEFAULT_NUM_RECORDS,
                "grep count {count} exceeds total for {mode:?}"
            );
        }
        Ok(())
    }

    /// A single fixed-string pattern under the default AND logic must not
    /// panic (Aho-Corasick doesn't support AND) and must match the count
    /// produced with explicit OR logic, since AND/OR are equivalent with
    /// only one pattern.
    #[test]
    fn test_grep_single_fixed_pattern_with_default_and_logic() -> Result<()> {
        for mode in BinseqMode::enum_iter() {
            let in_tmp = write_fastx().call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            let and_count = grep_count(bq_tmp.path(), "AAAA", false)?;

            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            let cmd = crate::cli::GrepCommand::try_parse_from([
                "grep",
                bq_tmp.path().to_str().unwrap(),
                "AAAA",
                "-o",
                out_tmp.path().to_str().unwrap(),
                "--or-logic",
            ])?;
            super::run(&cmd)?;
            let or_count = count_fastx_records(out_tmp.path())?;

            assert_eq!(
                and_count, or_count,
                "AND and OR logic should match for a single pattern, mode={mode:?}"
            );
        }
        Ok(())
    }

    /// forward matches + inverted matches must equal the total record count exactly.
    #[test]
    fn test_grep_invert_complementary() -> Result<()> {
        for (mode, fmt) in iproduct!(BinseqMode::enum_iter(), FileFormat::fastx_iter()) {
            let in_tmp = write_fastx().format(fmt).call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            let fwd = grep_count(bq_tmp.path(), "AAAA", false)?;
            let inv = grep_count(bq_tmp.path(), "AAAA", true)?;
            assert_eq!(
                fwd + inv,
                DEFAULT_NUM_RECORDS,
                "fwd({fwd}) + inv({inv}) != {DEFAULT_NUM_RECORDS} for {mode:?} {fmt:?}"
            );
        }
        Ok(())
    }

    /// grep writes matching records to a file across all (mode, format) combinations.
    #[test]
    fn test_grep_all_modes_and_formats() -> Result<()> {
        for (mode, fmt) in iproduct!(BinseqMode::enum_iter(), FileFormat::fastx_iter()) {
            let in_tmp = write_fastx().format(fmt).call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            let out_tmp = NamedTempFile::with_suffix(fmt.fastx_suffix())?;
            let cmd = crate::cli::GrepCommand::try_parse_from([
                "grep",
                bq_tmp.path().to_str().unwrap(),
                "A",
                "-o",
                out_tmp.path().to_str().unwrap(),
            ])?;
            super::run(&cmd)
                .map_err(|e| anyhow::anyhow!("grep failed for {mode:?} {fmt:?}: {e}"))?;

            let count = count_fastx_records(out_tmp.path())?;
            assert!(
                count <= DEFAULT_NUM_RECORDS,
                "grep output count {count} > total for {mode:?} {fmt:?}"
            );
        }
        Ok(())
    }

    /// `--rc` should reverse complement the pattern before matching: searching
    /// for the reverse complement of a known substring should match exactly
    /// as if the substring itself had been used directly (without --rc).
    #[test]
    fn test_grep_rc_matches_reverse_complement() -> Result<()> {
        use std::io::Write as _;

        // "GATTACA" is not a palindrome; its reverse complement is "TGTAATC".
        let seq = "ACGTACGTGATTACAACGTACGT";
        let in_tmp = NamedTempFile::with_suffix(".fastq")?;
        {
            let mut f = std::fs::File::create(in_tmp.path())?;
            writeln!(f, "@read1")?;
            writeln!(f, "{seq}")?;
            writeln!(f, "+")?;
            writeln!(f, "{}", "I".repeat(seq.len()))?;
        }
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        encode(in_tmp.path(), bq_tmp.path())?;

        // Without --rc, searching for the RC pattern directly should not match.
        let direct = grep_count(bq_tmp.path(), "TGTAATC", false)?;
        assert_eq!(direct, 0, "TGTAATC should not appear literally in the read");

        // With --rc, the pattern is reverse complemented back to "GATTACA",
        // which does appear in the read.
        let out_tmp = NamedTempFile::with_suffix(".fastq")?;
        let cmd = crate::cli::GrepCommand::try_parse_from([
            "grep",
            bq_tmp.path().to_str().unwrap(),
            "TGTAATC",
            "-o",
            out_tmp.path().to_str().unwrap(),
            "--rc",
        ])?;
        super::run(&cmd)?;
        let rc_count = count_fastx_records(out_tmp.path())?;
        assert_eq!(rc_count, 1, "--rc should match the reverse complement");
        Ok(())
    }

    /// `--rc` must reject regex patterns, since reverse complementing a
    /// regex is undefined.
    #[test]
    fn test_grep_rc_rejects_regex_pattern() -> Result<()> {
        let in_tmp = write_fastx().call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        encode(in_tmp.path(), bq_tmp.path())?;

        let out_tmp = NamedTempFile::with_suffix(".fastq")?;
        let cmd = crate::cli::GrepCommand::try_parse_from([
            "grep",
            bq_tmp.path().to_str().unwrap(),
            "AC.GT",
            "-o",
            out_tmp.path().to_str().unwrap(),
            "--rc",
        ])?;
        assert!(
            super::run(&cmd).is_err(),
            "--rc should reject regex patterns"
        );
        Ok(())
    }

    /// `--header` should match against the record header (`seq.{idx}`, per
    /// `write_fastx`) rather than the sequence. The literal "seq.1" can never
    /// appear in a random ACGT(N) sequence, so it isolates header matching:
    /// it should hit headers seq.1 and seq.10-seq.19 (11 records out of 100)
    /// when searching headers, and 0 records when searching sequences.
    #[test]
    fn test_grep_header_matches_header_not_sequence() -> Result<()> {
        let in_tmp = write_fastx().call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        encode(in_tmp.path(), bq_tmp.path())?;

        let header_out = NamedTempFile::with_suffix(".fastq")?;
        let header_cmd = crate::cli::GrepCommand::try_parse_from([
            "grep",
            bq_tmp.path().to_str().unwrap(),
            "seq.1",
            "-o",
            header_out.path().to_str().unwrap(),
            "--header",
            "-x",
        ])?;
        super::run(&header_cmd)?;
        let header_count = count_fastx_records(header_out.path())?;
        assert_eq!(
            header_count, 11,
            "expected seq.1 and seq.10-seq.19 to match on header"
        );

        let seq_out = NamedTempFile::with_suffix(".fastq")?;
        let seq_cmd = crate::cli::GrepCommand::try_parse_from([
            "grep",
            bq_tmp.path().to_str().unwrap(),
            "seq.1",
            "-o",
            seq_out.path().to_str().unwrap(),
            "-x",
        ])?;
        super::run(&seq_cmd)?;
        let seq_count = count_fastx_records(seq_out.path())?;
        assert_eq!(
            seq_count, 0,
            "'seq.1' cannot appear in an ACGTN sequence, so sequence-mode grep should find nothing"
        );
        Ok(())
    }

    /// Writes a minimal paired FASTQ record set with the given headers and
    /// arbitrary-but-distinct ACGT sequences.
    fn write_paired_fastq(path: &std::path::Path, headers: &[&str]) -> Result<()> {
        use std::io::Write as _;
        let bases = *b"ACGT";
        let mut f = std::fs::File::create(path)?;
        for (idx, header) in headers.iter().enumerate() {
            let seq: String = (0..12).map(|i| bases[(idx + i) % 4] as char).collect();
            writeln!(f, "@{header}")?;
            writeln!(f, "{seq}")?;
            writeln!(f, "+")?;
            writeln!(f, "{}", "I".repeat(seq.len()))?;
        }
        Ok(())
    }

    /// `-s 1:`/`-s 2:`/positional `--header` patterns must match the primary
    /// header, extended header, and either header respectively — and must
    /// NOT cross-match the other mate's header.
    #[test]
    fn test_grep_header_respects_primary_extended_either() -> Result<()> {
        let r1_tmp = NamedTempFile::with_suffix(".fastq")?;
        let r2_tmp = NamedTempFile::with_suffix(".fastq")?;
        write_paired_fastq(r1_tmp.path(), &["primary_A", "primary_B", "primary_C"])?;
        write_paired_fastq(r2_tmp.path(), &["extended_X", "extended_Y", "extended_Z"])?;

        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        let encode_cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1_tmp.path().to_str().unwrap(),
            r2_tmp.path().to_str().unwrap(),
            "-o",
            bq_tmp.path().to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&encode_cmd)?;

        // Counts matched pairs. `--seg` (unset here, defaults to `all`)
        // also controls which mate's patterns are searched (see
        // `PatternSets::restrict`), so it must stay unset to test `-e 1:`/`-e 2:`
        // independently; instead, matched pairs are written interleaved
        // (both mates per match) and the record count is halved.
        let run = |extra: &[&str]| -> Result<usize> {
            let out_tmp = NamedTempFile::with_suffix(".fastq")?;
            let mut args = vec![
                "grep",
                bq_tmp.path().to_str().unwrap(),
                "-o",
                out_tmp.path().to_str().unwrap(),
                "--header",
                "-x",
            ];
            args.extend_from_slice(extra);
            let cmd = crate::cli::GrepCommand::try_parse_from(args)?;
            super::run(&cmd)?;
            let records = count_fastx_records(out_tmp.path())?;
            assert_eq!(records % 2, 0, "expected interleaved R1+R2 pairs");
            Ok(records / 2)
        };

        // `-s 1:` searches the primary header only.
        assert_eq!(
            run(&["-e", "1:primary_B"])?,
            1,
            "-s 1: should match the primary header it names"
        );
        assert_eq!(
            run(&["-e", "1:extended_X"])?,
            0,
            "-s 1: must not match the extended header"
        );

        // `-s 2:` searches the extended header only.
        assert_eq!(
            run(&["-e", "2:extended_Z"])?,
            1,
            "-s 2: should match the extended header it names"
        );
        assert_eq!(
            run(&["-e", "2:primary_A"])?,
            0,
            "-s 2: must not match the primary header"
        );

        // A positional (either) pattern matches against whichever header
        // contains it.
        assert_eq!(
            run(&["primary_C"])?,
            1,
            "positional pattern should match via the primary header"
        );
        assert_eq!(
            run(&["extended_Y"])?,
            1,
            "positional pattern should match via the extended header"
        );

        Ok(())
    }

    /// `--header` must reject `--rc`, since reverse complementing header text
    /// is undefined.
    #[test]
    fn test_grep_header_rejects_rc() {
        let result = crate::cli::GrepCommand::try_parse_from([
            "grep", "input.bq", "seq.1", "--header", "--rc",
        ]);
        assert!(result.is_err(), "--header should conflict with --rc");
    }

    /// `--header` must reject `--range`, since a coordinate range is
    /// meaningless against header text.
    #[test]
    fn test_grep_header_rejects_range() {
        let result = crate::cli::GrepCommand::try_parse_from([
            "grep", "input.bq", "seq.1", "--header", "--range", "0..10",
        ]);
        assert!(result.is_err(), "--header should conflict with --range");
    }

    /// `-s 2` on a single-end file used to move every pattern to the empty
    /// extended sequence, so nothing matched.
    #[test]
    fn test_grep_single_end_ignores_mate() -> Result<()> {
        let in_tmp = write_fastx().call()?;
        let bq_tmp = NamedTempFile::with_suffix(".cbq")?;
        encode(in_tmp.path(), bq_tmp.path())?;

        let out_tmp = NamedTempFile::with_suffix(".fastq")?;
        let cmd = crate::cli::GrepCommand::try_parse_from([
            "grep",
            bq_tmp.path().to_str().unwrap(),
            "A",
            "-s",
            "2",
            "-o",
            out_tmp.path().to_str().unwrap(),
        ])?;
        super::run(&cmd)?;
        assert!(count_fastx_records(out_tmp.path())? > 0);
        Ok(())
    }

    /// Count modes never write records, so `-o/-p` are rejected up front.
    #[test]
    fn test_grep_count_modes_reject_output() {
        for flag in ["-C", "-F", "-P"] {
            assert!(
                crate::cli::GrepCommand::try_parse_from(["grep", "x.cbq", "A", flag, "-o", "o.fq"])
                    .is_err(),
                "{flag} should conflict with -o"
            );
        }
    }

    #[cfg(feature = "fuzzy")]
    #[test]
    fn test_grep_fuzzy_options_require_fuzzy() {
        for extra in [&["-k", "2"][..], &["-i"], &["--max-n-frac", "0.5"]] {
            let mut argv = vec!["grep", "x.cbq", "ACGT"];
            argv.extend_from_slice(extra);
            assert!(
                crate::cli::GrepCommand::try_parse_from(&argv).is_err(),
                "{extra:?} should require -z"
            );
            argv.push("-z");
            assert!(crate::cli::GrepCommand::try_parse_from(&argv).is_ok());
        }
    }
}
