use std::{
    fs,
    io::{self, Read},
};

use anyhow::Result;
use clap::Parser;
use log::trace;
use paraseq::{fasta, ReaderBuilder, Record};

use crate::{
    cli::SegRef,
    commands::grep::{Pattern, PatternSets, SimpleRange, Target},
};

use super::{InputBinseq, MetaOverrides, OutputFile, SegmentSelect};

/// Search a BINSEQ file for regex, fixed-string, or fuzzy patterns.
///
/// Matching records are written as FASTQ, FASTA, or TSV (FASTQ on stdout by
/// default, FASTA for files without qualities), or only counted with `-C`,
/// `-F`, or `-P`. An `-o` ending in `.cbq` writes the matching records to a
/// cbq file from any input; `.bq`/`.vbq` (deprecated) need input of that mode.
/// `-t` chooses the segments searched, `-s` the segments written.
#[derive(Parser, Debug)]
pub struct GrepCommand {
    #[clap(flatten)]
    pub input: InputBinseq,

    #[clap(flatten)]
    pub output: OutputFile,

    #[clap(flatten)]
    pub grep: GrepArgs,

    #[clap(flatten)]
    pub meta: MetaOverrides,
}
impl GrepCommand {
    pub fn should_color(&self) -> bool {
        if self.grep.header {
            // Match positions refer to header text, not the sequence buffer
            // that colorized output highlights.
            return false;
        }
        self.output.output.is_none()
            && self.output.prefix.is_none()
            && self.grep.color.should_color()
    }
}

#[derive(Parser, Debug)]
#[clap(next_help_heading = "SEARCH OPTIONS")]
#[allow(clippy::struct_excessive_bools)]
pub struct GrepArgs {
    /// Pattern to search for in the given segment(s) only, as `SEG:PATTERN` (repeatable)
    ///
    /// `SEG` is a 1-based index or a name from the file's `segments` metadata
    /// (`R1`, `R2`, ... when it has none), or a comma-separated list of them
    /// to search several segments: `-e 1:ACGT`, `-e I1:ACGTACGT`, `-e 1,3:TTTT`.
    #[clap(short = 'e', long, value_name = "SEG:PATTERN", value_parser = parse_targeted)]
    pub pattern: Vec<(Vec<SegRef>, String)>,

    /// Pattern(s) to search for in any segment (or the `--target` ones)
    ///
    /// Multiple patterns are combined with AND logic unless `--or-logic` is set.
    #[clap(value_name = "PATTERN")]
    pub reg: Vec<String>,

    /// Invert pattern criteria (like grep -v)
    #[clap(short = 'v', long)]
    pub invert: bool,

    /// Match patterns against the sequence header instead of the sequence
    ///
    /// `--pattern`/`--seg-file` patterns match the headers of their segments, and
    /// positional/`--file` patterns match any segment's header.
    /// Conflicts with `--rc` (reverse complement is undefined for header text)
    /// and `--range` (which addresses sequence coordinates). Colorized output is
    /// disabled in header mode.
    #[clap(short = 'H', long, conflicts_with_all = ["rc", "range"])]
    #[cfg_attr(feature = "fuzzy", clap(conflicts_with = "fuzzy"))]
    pub header: bool,

    /// Only print the number of matching records to stdout
    #[clap(short = 'C', long, conflicts_with_all = ["pattern_count", "output", "prefix", "compress"])]
    pub count: bool,

    /// Show match count as a fraction of total records
    ///
    /// Implies --count (-C). Displays the number of matches,
    /// total records, and the fraction of records matching.
    #[clap(short = 'F', long, conflicts_with_all = ["pattern_count", "output", "prefix", "compress"])]
    pub frac: bool,

    /// Only match patterns that are within this range.
    ///
    /// 0-based and end-exclusive, applied to every segment. Bounds past the end of a sequence are clamped to its length.
    ///
    /// Examples: --range=0..100, --range=..30, --range=60..
    #[clap(long, conflicts_with = "header")]
    pub range: Option<SimpleRange>,

    /// Count number of matches per pattern
    ///
    /// Writes a TSV (`name`, `count`, `frac_total`) to stdout.
    /// Note that a sequence may contribute to multiple patterns counts.
    /// A pattern will also only be counted once per sequence. With `-v`,
    /// counts records that do NOT contain each pattern.
    #[clap(short = 'P', long, conflicts_with_all = ["count", "output", "prefix", "compress"])]
    pub pattern_count: bool,

    /// Denotes patterns are fixed strings (non-regex)
    ///
    /// Allows usage of Aho-Corasick algorithm for efficient matching.
    /// Auto-detected when all patterns are uppercase ACGT.
    #[clap(short = 'x', long)]
    pub fixed: bool,

    /// Reverse complement all patterns before matching
    ///
    /// Applies to patterns from any source (CLI arguments and pattern files).
    /// Only supported for fixed ACGT patterns; regex patterns are rejected
    /// since reverse complementing a regex is undefined.
    #[clap(long, conflicts_with = "header")]
    pub rc: bool,

    /// Build Aho-Corasick automaton without DFA
    ///
    /// DFA uses more memory, but is significantly faster. Only affects
    /// fixed-string (Aho-Corasick) matching.
    #[clap(long, hide = true)]
    pub no_dfa: bool,

    /// Use OR logic for multiple patterns (default: AND)
    ///
    /// Pattern files (`--file`/`--seg-file`) always use OR logic.
    #[clap(long, conflicts_with = "pattern_count")]
    or_logic: bool,

    /// Colorize matches (auto, always, never)
    ///
    /// Only applies when writing to stdout; disabled with `-o`, `-p`, and `--header`.
    #[clap(long, value_name = "WHEN", default_value = "auto")]
    color: ColorWhen,

    #[cfg(feature = "fuzzy")]
    #[clap(flatten)]
    pub fuzzy_args: FuzzyArgs,

    #[clap(flatten)]
    pub file_args: PatternFileArgs,
}

impl GrepArgs {
    pub fn validate(&self) -> Result<()> {
        if self.pattern.is_empty() && self.reg.is_empty() && self.file_args.empty() {
            anyhow::bail!("At least one pattern must be specified");
        }
        Ok(())
    }
    pub fn and_logic(&self) -> bool {
        if self.file_args.empty() {
            !self.or_logic
        } else {
            // using any FILE args forces OR logic
            false
        }
    }

    /// Every pattern, with the segments it is searched in. `labels` names the
    /// file's segments, for `SEG`s given by name.
    pub fn pattern_sets(&self, labels: &[String]) -> Result<PatternSets> {
        let mut sets = PatternSets::default();
        for (refs, pattern) in &self.pattern {
            let target = Target::Segments(SegRef::resolve_all(refs, labels)?);
            sets.add(target, [Pattern::new(pattern)]);
        }
        sets.add(
            self.file_args.target(labels)?,
            self.reg.iter().map(Pattern::new),
        );
        for set in self.file_args.load_all_patterns(labels)?.0 {
            sets.add(set.target, set.patterns);
        }
        Ok(sets)
    }
}

/// Parses `SEG:VALUE`, where `SEG` is a comma-separated list of segments.
fn parse_targeted(s: &str) -> Result<(Vec<SegRef>, String), String> {
    let (segments, value) = s
        .split_once(':')
        .ok_or_else(|| format!("expected SEG:VALUE (e.g. `1:ACGT` or `I1:ACGT`), got `{s}`"))?;
    if value.is_empty() {
        return Err(format!("empty value in `{s}`"));
    }
    Ok((SegRef::parse_list(segments)?, value.to_string()))
}

#[cfg(feature = "fuzzy")]
#[derive(Parser, Debug)]
#[clap(next_help_heading = "FUZZY MATCHING OPTIONS")]
pub struct FuzzyArgs {
    /// Fuzzy finding using `sassy`
    ///
    /// Note that regex expressions are not supported with this flag. All
    /// patterns searched in the same segments must have the same length;
    /// mismatched lengths are rejected with an error.
    #[clap(short = 'z', long, conflicts_with = "fixed")]
    pub fuzzy: bool,

    /// Maximum edit distance to allow when fuzzy matching
    ///
    /// Only used with fuzzy matching
    #[clap(short = 'k', long, default_value = "1", requires = "fuzzy")]
    pub distance: usize,

    /// Ignore exact (0-edit) hits when fuzzy matching
    ///
    /// Only hits within the edit distance but not exact count as matches, so a
    /// record with only exact hits does not match.
    #[clap(short = 'i', long, requires = "fuzzy")]
    pub inexact: bool,

    /// Maximum fraction of `N` bases allowed within a fuzzy match
    ///
    /// Only used with fuzzy matching. Defaults to `k / pattern_length`, computed
    /// separately for each set of patterns searched in the same segments, since
    /// their pattern lengths may differ. Set explicitly to override, e.g. `0.0` to
    /// reject any `N` in a match, or `1.0` to disable the filter entirely.
    /// Must be between `0.0` and `1.0` (inclusive).
    #[clap(long, value_parser = parse_max_n_frac, requires = "fuzzy")]
    pub max_n_frac: Option<f32>,
}

#[cfg(feature = "fuzzy")]
fn parse_max_n_frac(input: &str) -> Result<f32, String> {
    let value: f32 = input
        .parse()
        .map_err(|_| format!("Invalid max-n-frac value: {input}"))?;
    if !(0.0..=1.0).contains(&value) {
        return Err(format!(
            "max-n-frac must be between 0.0 and 1.0 (inclusive), got {value}"
        ));
    }
    Ok(value)
}

#[cfg(all(test, feature = "fuzzy"))]
mod max_n_frac_tests {
    use super::parse_max_n_frac;

    #[test]
    fn accepts_boundary_and_mid_range_values() {
        assert_eq!(parse_max_n_frac("0.0"), Ok(0.0));
        assert_eq!(parse_max_n_frac("1.0"), Ok(1.0));
        assert_eq!(parse_max_n_frac("0.5"), Ok(0.5));
    }

    #[test]
    fn rejects_negative_values() {
        assert!(parse_max_n_frac("-1.0").is_err());
        assert!(parse_max_n_frac("-0.001").is_err());
    }

    #[test]
    fn rejects_values_above_one() {
        assert!(parse_max_n_frac("1.001").is_err());
        assert!(parse_max_n_frac("5.0").is_err());
    }

    #[test]
    fn rejects_unparseable_input() {
        assert!(parse_max_n_frac("not-a-number").is_err());
    }
}

#[derive(Parser, Debug)]
#[clap(next_help_heading = "PATTERN FILE OPTIONS")]
pub struct PatternFileArgs {
    /// File of patterns to search for in any segment (or the `--target` ones)
    ///
    /// Accepts a plain text file (one pattern per line), a FASTA file
    /// (sequences are used as patterns), or TSV (alias / pattern).
    /// FASTA files and TSVs are auto-detected.
    /// Patterns may be regex or literal (fuzzy doesn't support regex).
    #[clap(long)]
    pub file: Option<String>,

    /// File of patterns to search for in the given segment(s) only, as `SEG:PATH` (repeatable)
    ///
    /// `SEG` is a 1-based index, a segment name, or a comma-separated list of
    /// them, as in `--pattern`. Accepts the same formats as `--file`.
    #[clap(long = "seg-file", value_name = "SEG:PATH", value_parser = parse_targeted)]
    pub seg_file: Vec<(Vec<SegRef>, String)>,

    /// Segment(s) searched by patterns that name none: `all`, or a comma-separated list
    ///
    /// Applies to positional and `--file` patterns; `SEG:` patterns (`-e`,
    /// `--seg-file`) keep their own segments. Segments are 1-based indices or
    /// names from the file's `segments` metadata, e.g. `-t 1`, `-t I1`. Does not
    /// change which segments are written (`-s`).
    #[clap(short = 't', long, value_name = "SEGS", default_value = "all")]
    pub target: SegmentSelect,
}

impl PatternFileArgs {
    pub(crate) fn empty(&self) -> bool {
        self.file.is_none() && self.seg_file.is_empty()
    }

    /// Returns true if the file starts with '>' (FASTA format).
    fn is_fasta(path: &str) -> Result<bool> {
        let file = fs::File::open(path)?;
        // only take up to 10 bytes to determine fasta status
        for byte in io::BufReader::new(file).bytes().take(10) {
            let b = byte?;
            if b != b'\n' && b != b'\r' {
                return Ok(b == b'>');
            }
        }
        Ok(false)
    }

    /// Returns true if the file is a two-column TSV (tab-separated values)
    fn is_tsv(path: &str) -> Result<bool> {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_path(path)?;
        for res in reader.records().take(10) {
            let record = res?;
            if record.len() != 2 {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Load patterns from a file, auto-detecting FASTA vs plain text.
    fn load_patterns(path: &str) -> Result<Vec<Pattern>> {
        if Self::is_fasta(path)? {
            trace!("Loading patterns from fasta: {path}");
            let mut reader = ReaderBuilder::path(path).build_fasta()?;
            let mut rset = fasta::RecordSet::default();
            let mut patterns = Vec::new();

            while rset.fill(&mut reader)? {
                for record in rset.iter() {
                    let record = record?;
                    patterns.push(Pattern {
                        name: Some(record.id_str().to_string()),
                        sequence: record.seq().into_owned(),
                    });
                }
            }

            Ok(patterns)
        } else if Self::is_tsv(path)? {
            trace!("Loading alias+patterns from tsv: {path}");
            let mut reader = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .has_headers(false)
                .from_path(path)?;
            let mut patterns = Vec::new();
            for result in reader.records() {
                let record = result?;
                if record.len() != 2 {
                    anyhow::bail!("TSV file must have exactly two columns: name and pattern");
                }
                patterns.push(Pattern {
                    name: Some(record[0].to_string()),
                    sequence: record[1].as_bytes().to_vec(),
                });
            }
            Ok(patterns)
        } else {
            trace!("Loading patterns from txt: {path}");
            let contents = std::fs::read_to_string(path)?;
            Ok(contents
                .lines()
                .filter(|line| !line.trim().is_empty())
                .map(|line| Pattern {
                    name: None,
                    sequence: line.as_bytes().to_vec(),
                })
                .collect())
        }
    }

    /// The patterns of every file: `--seg-file` ones searched in their segments
    /// (resolved against `labels`), `--file` ones in any segment.
    pub fn load_all_patterns(&self, labels: &[String]) -> Result<PatternSets> {
        let mut sets = PatternSets::default();
        for (refs, path) in &self.seg_file {
            let target = Target::Segments(SegRef::resolve_all(refs, labels)?);
            sets.add(target, Self::load_patterns(path)?);
        }
        if let Some(path) = &self.file {
            sets.add(self.target(labels)?, Self::load_patterns(path)?);
        }
        Ok(sets)
    }

    /// Where patterns without a `SEG:` prefix are searched (`--target`).
    pub fn target(&self, labels: &[String]) -> Result<Target> {
        if self.target.is_all() {
            return Ok(Target::Any);
        }
        let mask = self.target.mask(labels)?;
        Ok(Target::Segments(
            (0..mask.len()).filter(|&i| mask[i]).collect(),
        ))
    }
}

#[derive(Clone, Debug, clap::ValueEnum)]
pub enum ColorWhen {
    Auto,
    Always,
    Never,
}

impl ColorWhen {
    pub fn should_color(&self) -> bool {
        match self {
            ColorWhen::Always => true,
            ColorWhen::Never => false,
            ColorWhen::Auto => {
                use std::io::IsTerminal;
                std::io::stdout().is_terminal()
            }
        }
    }
}
