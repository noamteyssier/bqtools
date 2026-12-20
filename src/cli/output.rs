use anyhow::{bail, Result};
use binseq::{
    cbq::{Codec, CodecPolicy, PhraseMethod},
    BitSize, Policy,
};
use clap::{
    builder::{PossibleValuesParser, TypedValueParser},
    Parser, ValueEnum,
};
use log::warn;
use std::{io::Write, path::Path};

use crate::{
    cli::{formats::format_parser, FileFormat},
    commands::{compress_passthrough, match_output, CompressionType},
};

#[derive(Parser, Debug, Clone)]
#[clap(next_help_heading = "OUTPUT FILE OPTIONS")]
pub struct OutputFile {
    /// Output file [default: stdout]
    #[clap(short = 'o', long)]
    pub output: Option<String>,

    /// Write each segment to its own file: `{PREFIX}_R1.{ext}`, `{PREFIX}_R2.{ext}`, ...
    ///
    /// Files whose `segments` metadata entry names each segment (e.g.
    /// `segments=R1,R2,I1`, see `encode --meta`) use those names instead.
    ///
    /// Only valid for paired (or more) input without `--seg`; a `.gz`/`.zst` suffix
    /// is added when compressing. Without it, segments are interleaved.
    #[clap(short, long, conflicts_with = "output")]
    pub prefix: Option<String>,

    /// Which segment(s) to output: `all`, or a comma-separated list
    ///
    /// Segments are 1-based indices or names from the file's `segments`
    /// metadata (`R1`, `R2`, ... when it has none), e.g. `-s 1`, `-s R2`,
    /// `-s 1,I1`. Applies to BINSEQ output too, whose `segments` entry then names
    /// the kept segments. Ignored for single-end files.
    #[clap(short = 's', long, value_name = "SEGS", default_value = "all")]
    pub seg: SegmentSelect,

    /// Output file format [default: inferred from the output extension, else FASTQ, or FASTA when the input has no qualities]
    #[clap(short, long, value_parser = format_parser(&[FileFormat::Fasta, FileFormat::Fastq, FileFormat::Tsv]))]
    pub format: Option<FileFormat>,

    /// Compress output file [default: inferred from the output extension, else uncompressed]
    #[clap(short, long)]
    pub compress: Option<CompressionType>,

    /// Number of threads for processing and compression (0 = all CPUs; capped at CPU count)
    #[clap(short = 'T', long, default_value = "0")]
    pub threads: usize,
}
impl OutputFile {
    pub fn as_writer(&self) -> Result<Box<dyn Write + Send>> {
        let writer = match_output(self.output.as_deref())?;
        compress_passthrough(writer, self.compress(), self.threads())
    }

    /// Explicit `-c` wins; otherwise compression is inferred from the output extension.
    pub fn compress(&self) -> CompressionType {
        self.compress.unwrap_or_else(|| {
            match self
                .output
                .as_deref()
                .map(Path::new)
                .and_then(Path::extension)
            {
                Some(ext) if ext == "gz" => CompressionType::Gzip,
                Some(ext) if ext == "zst" => CompressionType::Zstd,
                _ => CompressionType::Uncompressed,
            }
        })
    }

    /// `-f`, else inferred from `-o`, else FASTQ (FASTA if the input has no qualities).
    pub fn format(&self, has_quality: bool) -> Result<FileFormat> {
        let format = if let Some(format) = self.format {
            format
        } else if let Some(path) = self.output.as_ref() {
            FileFormat::from_path(path).ok_or_else(|| {
                anyhow::anyhow!("Could not infer file format from `{path}`; pass -f a|q|t")
            })?
        } else if has_quality {
            FileFormat::Fastq
        } else {
            FileFormat::Fasta
        };

        // `-f` can't select BAM, but an output path ending in `.bam` can
        if format == FileFormat::Bam {
            bail!(
                "BAM output is not supported here; use FASTA (-f a), FASTQ (-f q), or TSV (-f t) instead"
            );
        }

        Ok(format)
    }

    pub fn threads(&self) -> usize {
        clamp_threads(self.threads)
    }

    /// Opens `{PREFIX}_{label}.{ext}` for each segment label (e.g. `R1`, `R2`, `I1`).
    pub fn as_split_writers(
        &self,
        format: FileFormat,
        labels: &[String],
    ) -> Result<Vec<Box<dyn Write + Send>>> {
        let prefix = self.prefix.as_ref().ok_or_else(|| {
            anyhow::anyhow!("Output file format prefix is required for paired BINSEQ files")
        })?;
        let compress = self.compress();
        labels
            .iter()
            .map(|label| {
                let mut name = format!("{prefix}_{label}.{}", format.extension());
                if let Some(ext) = compress.extension() {
                    name = format!("{name}.{ext}");
                }
                compress_passthrough(match_output(Some(name))?, compress, self.threads())
            })
            .collect()
    }
}

/// A segment of a record: a 1-based index, or a name from the file's `segments`
/// metadata entry (`R1`..`RN` when it has none).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SegRef {
    /// 0-based
    Index(usize),
    Name(String),
}
impl std::str::FromStr for SegRef {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        let s = s.trim();
        match s.parse::<usize>() {
            Ok(0) => Err("segment indices start at 1".into()),
            Ok(n) => Ok(Self::Index(n - 1)),
            Err(_) if s.is_empty() => Err("empty segment name".into()),
            Err(_) => Ok(Self::Name(s.to_string())),
        }
    }
}
impl SegRef {
    /// Parses a comma-separated list, e.g. `1,I1`.
    pub fn parse_list(s: &str) -> Result<Vec<Self>, String> {
        s.split(',').map(str::parse).collect()
    }

    /// The 0-based index of this segment among `labels` (one per segment).
    pub fn resolve(&self, labels: &[String]) -> Result<usize> {
        match self {
            Self::Index(i) if *i < labels.len() => Ok(*i),
            Self::Index(i) => bail!(
                "segment {} does not exist: records have {} segment(s)",
                i + 1,
                labels.len()
            ),
            Self::Name(name) => labels.iter().position(|l| l == name).ok_or_else(|| {
                anyhow::anyhow!(
                    "unknown segment `{name}`; segments are {}",
                    labels.join(", ")
                )
            }),
        }
    }

    /// Resolves each of `refs`, sorted and without repeats.
    pub fn resolve_all(refs: &[Self], labels: &[String]) -> Result<Vec<usize>> {
        let mut idx = refs
            .iter()
            .map(|r| r.resolve(labels))
            .collect::<Result<Vec<_>>>()?;
        idx.sort_unstable();
        idx.dedup();
        Ok(idx)
    }
}

/// Which segments of each record a command works on (`--seg`): `all` for
/// every segment, or a comma-separated list of [`SegRef`]s such as
/// `1`, `2`, `R1,I1`.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub enum SegmentSelect {
    #[default]
    All,
    Only(Vec<SegRef>),
}
impl std::str::FromStr for SegmentSelect {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "all" => Ok(Self::All),
            _ => SegRef::parse_list(s).map(Self::Only),
        }
    }
}
impl SegmentSelect {
    pub fn is_all(&self) -> bool {
        *self == Self::All
    }

    /// Which of the segments (one label each) are selected. A selection on
    /// single-segment records is ignored with a warning, so `--seg` does not
    /// break single-end input.
    pub fn mask(&self, labels: &[String]) -> Result<Vec<bool>> {
        if labels.len() < 2 && !self.is_all() {
            warn!("Ignoring `--seg` as records have a single segment");
            return Ok(vec![true; labels.len()]);
        }
        self.strict_mask(labels)
    }

    /// Like [`Self::mask`], but selecting a missing segment is always an error.
    pub fn strict_mask(&self, labels: &[String]) -> Result<Vec<bool>> {
        let Self::Only(refs) = self else {
            return Ok(vec![true; labels.len()]);
        };
        let mut mask = vec![false; labels.len()];
        for i in SegRef::resolve_all(refs, labels)? {
            mask[i] = true;
        }
        Ok(mask)
    }
}
impl std::fmt::Display for SegRef {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Index(i) => write!(f, "{}", i + 1),
            Self::Name(name) => f.write_str(name),
        }
    }
}
impl std::fmt::Display for SegmentSelect {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::All => f.write_str("all"),
            Self::Only(refs) => {
                let refs: Vec<_> = refs.iter().map(ToString::to_string).collect();
                f.write_str(&refs.join(","))
            }
        }
    }
}

/// 0 means all CPUs; any other value is capped at the CPU count.
pub fn clamp_threads(n: usize) -> usize {
    let cpus = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
    match n {
        0 => cpus,
        n => n.min(cpus),
    }
}

#[derive(Parser, Debug, Clone)]
#[clap(next_help_heading = "OUTPUT BINSEQ OPTIONS")]
#[allow(clippy::struct_excessive_bools)]
pub struct OutputBinseq {
    /// Output binseq file
    ///
    /// Without `-o`, the name is derived from the input (e.g. `sample_R1.fq` +
    /// `sample_R2.fq` -> `sample.cbq`); `-o` is required for stdin input or
    /// when collating. Ignored when batch encoding yields multiple outputs.
    /// To output to stdout, use the `--pipe` flag.
    #[clap(short = 'o', long)]
    pub output: Option<String>,

    #[clap(flatten)]
    pub options: OutputBinseqOptions,

    /// Pipe the output to stdout (single-output encodes only)
    #[clap(long, conflicts_with = "output")]
    pub pipe: bool,

    /// Add a `KEY=VALUE` entry to the file's metadata section (repeatable, CBQ only)
    ///
    /// Keys must be unique and keep their order; `bqtools info` lists them.
    #[clap(long = "meta", value_name = "KEY=VALUE", value_parser = parse_meta)]
    pub metadata: Vec<(String, String)>,

    /// Write records in input order
    ///
    /// By default each thread writes its blocks as they fill, so batches of records
    /// come out shuffled. Ordered cbq encodes about as fast, holding about one more
    /// block in memory per thread; ordered vbq encodes do not scale with threads.
    #[clap(long)]
    pub ordered: bool,
}

/// `--meta` for commands that rewrite a BINSEQ file.
#[derive(Parser, Debug, Clone, Default)]
pub struct MetaOverrides {
    /// Set a `KEY=VALUE` entry in the output's metadata (repeatable, cbq only)
    ///
    /// The input's entries are kept; this adds the key, or replaces its value.
    #[clap(long = "meta", value_name = "KEY=VALUE", value_parser = parse_meta)]
    pub metadata: Vec<(String, String)>,
}
impl MetaOverrides {
    /// `base` with each entry set: replaced in place if the key exists, else appended.
    pub fn apply(&self, mut base: Vec<(String, String)>) -> Vec<(String, String)> {
        for (key, value) in &self.metadata {
            match base.iter_mut().find(|(k, _)| k == key) {
                Some(entry) => entry.1.clone_from(value),
                None => base.push((key.clone(), value.clone())),
            }
        }
        base
    }

    /// Rejects `--meta` unless the output (`None`: not BINSEQ) is cbq, and a `segments`
    /// entry that does not name each of the `n` segments.
    pub fn check(&self, mode: Option<BinseqMode>, n: usize) -> Result<()> {
        match mode {
            _ if self.metadata.is_empty() => Ok(()),
            Some(BinseqMode::Cbq) => crate::commands::check_segments_meta(&self.metadata, n),
            _ => bail!("`--meta` needs cbq output (e.g. `-o out.cbq`)"),
        }
    }
}

/// Parses `KEY=VALUE` (the value may contain `=`; the key may not be empty).
fn parse_meta(s: &str) -> Result<(String, String), String> {
    match s.split_once('=') {
        Some((key, value)) if !key.is_empty() => Ok((key.to_string(), value.to_string())),
        _ => Err(format!("expected KEY=VALUE, got `{s}`")),
    }
}

impl OutputBinseq {
    /// Writer settings: the encoding options plus the metadata entries.
    pub fn config(&self) -> BinseqConfig {
        BinseqConfig {
            metadata: self.metadata.clone(),
            ordered: self.ordered,
            ..self.options.into()
        }
    }

    pub fn mode(&self) -> Result<BinseqMode> {
        if let Some(mode) = self.options.mode {
            Ok(mode)
        } else if let Some(ref path) = self.output {
            BinseqMode::determine(path)
        } else {
            // STDOUT
            Ok(BinseqMode::default())
        }
    }

    pub fn threads(&self) -> usize {
        self.options.threads()
    }
}

/// BINSEQ output for commands that rewrite BINSEQ input (`cat`, `revcomp`).
#[derive(Parser, Debug, Clone)]
#[clap(next_help_heading = "OUTPUT BINSEQ OPTIONS")]
pub struct OutputBinseqRewrite {
    /// Output BINSEQ file
    ///
    /// Written as cbq unless the extension is `.bq` or `.vbq` (deprecated), which
    /// need input of that mode. To output to stdout, use the `--pipe` flag.
    #[clap(short = 'o', long)]
    pub output: Option<String>,

    /// Pipe the output (cbq) to stdout
    #[clap(long, conflicts_with = "output")]
    pub pipe: bool,

    /// Which segment(s) to write: `all`, or a comma-separated list
    ///
    /// Segments are 1-based indices or names from the file's `segments`
    /// metadata (`R1`, `R2`, ... when it has none), e.g. `-s 1`, `-s R1,I1`.
    /// The output's `segments` entry names the kept segments. Needs cbq output;
    /// ignored for single-end files.
    #[clap(short = 's', long, value_name = "SEGS", default_value = "all")]
    pub seg: SegmentSelect,

    #[clap(flatten)]
    pub meta: MetaOverrides,

    /// Number of threads to use (0 = all CPUs; clamped to CPU count)
    #[clap(short = 'T', long, default_value = "0")]
    pub threads: usize,
}
impl OutputBinseqRewrite {
    /// The mode named by the output extension, else cbq.
    pub fn mode(&self) -> BinseqMode {
        output_mode(self.output.as_deref())
    }

    /// Opens the output, refusing to write binary data to stdout without `--pipe`.
    pub fn as_writer(&self) -> Result<Box<dyn Write + Send>> {
        if self.output.is_none() && !self.pipe {
            bail!(
                "Refusing to write binary BINSEQ data to stdout. Provide an output path with `-o/--output`, or pass `--pipe` to write to stdout explicitly."
            );
        }
        match_output(self.output.as_deref())
    }

    pub fn threads(&self) -> usize {
        clamp_threads(self.threads)
    }
}

/// The BINSEQ mode named by `path`'s extension, else cbq.
pub fn output_mode(path: Option<&str>) -> BinseqMode {
    path.and_then(|p| BinseqMode::determine(p).ok())
        .unwrap_or_default()
}

#[derive(Parser, Debug, Clone, Copy)]
#[allow(clippy::struct_excessive_bools)]
pub struct OutputBinseqOptions {
    /// BINSEQ mode to write [default: inferred from the -o extension, else cbq]
    #[clap(short = 'm', long)]
    pub mode: Option<BinseqMode>,

    /// Policy for handling Ns in sequences (bq/vbq only; cbq stores Ns directly)
    #[clap(long, default_value = "r", hide = true)]
    pub policy: PolicyWrapper,

    /// Encoding bitsize, 2 or 4 bits per nucleotide (bq/vbq only)
    #[clap(long, default_value = "2", value_parser = parse_bitsize(), hide = true)]
    bitsize: u8,

    /// Exclude sequence names (headers) in the binseq file
    ///
    /// Used by vbq+cbq
    #[clap(short = 'H', long)]
    skip_headers: bool,

    /// Skip ZSTD compression of VBQ blocks (vbq only)
    #[clap(long, hide = true)]
    pub uncompressed: bool,

    /// Skip inclusion of quality scores (default: included)
    ///
    /// Used by vbq+cbq
    #[clap(short = 'Q', long)]
    pub skip_quality: bool,

    /// Skip the tags and header of SAM/BAM/CRAM input (default: included)
    ///
    /// Used by cbq (bq and vbq cannot store tags). With `-I`, a record stores the tags
    /// of both mates together; where they differ on a tag, the first mate's value is kept.
    /// The header's `@HD` (without its sort order), `@RG`, `@PG` and `@CO` lines go in the
    /// `sam_header` metadata entry.
    #[clap(long)]
    pub skip_tags: bool,

    /// Virtual block size in bytes; accepts K/M/G suffixes (powers of 1024)
    ///
    /// Used by vbq+cbq
    #[clap(short = 'B', long, value_parser = parse_memory_size, default_value = "128K")]
    block_size: usize,

    /// Number of threads to use (0 = all CPUs; capped at CPU count)
    ///
    /// When batch encoding several files, threads are split across concurrently
    /// encoded files.
    #[clap(short = 'T', long, default_value = "0")]
    pub threads: usize,

    /// Zstd compression level
    ///
    /// Between 1 and 22; higher levels compress better at the cost of speed.
    /// 0 uses zstd's default level.
    ///
    /// Only used by cbq (vbq always uses level 3), for its zstd-coded columns.
    #[clap(short, long, default_value = "3")]
    pub level: i32,

    /// Codec for cbq quality scores
    ///
    /// `auto` picks the smallest of zstd and the phrase codec, decided once from the
    /// start of the input. `trie` is the phrase codec's faster-decoding method.
    #[clap(long, value_enum, default_value = "auto")]
    pub quality_codec: QualityCodec,

    /// Codec for cbq headers
    ///
    /// `auto` uses zstd, or stores headers raw when zstd barely shrinks them. `nametok`
    /// tokenizes read names (Illumina-style names shrink ~4x) but decodes slower than zstd.
    #[clap(long, value_enum, default_value = "auto")]
    pub header_codec: HeaderCodec,
}
impl OutputBinseqOptions {
    pub fn headers(&self) -> bool {
        !self.skip_headers
    }

    pub fn compress(&self) -> bool {
        !self.uncompressed
    }

    pub fn quality(&self) -> bool {
        !self.skip_quality
    }

    pub fn threads(&self) -> usize {
        clamp_threads(self.threads)
    }

    pub fn bitsize(&self) -> BitSize {
        // `parse_bitsize` restricts the value to 2 or 4
        if self.bitsize == 4 {
            BitSize::Four
        } else {
            BitSize::Two
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum QualityCodec {
    Auto,
    Zstd,
    Phrase,
    Trie,
}
impl From<QualityCodec> for CodecPolicy {
    fn from(value: QualityCodec) -> Self {
        match value {
            QualityCodec::Auto => CodecPolicy::Auto,
            QualityCodec::Zstd => CodecPolicy::Fixed(Codec::Zstd),
            QualityCodec::Phrase => CodecPolicy::Phrase(PhraseMethod::Phrase),
            QualityCodec::Trie => CodecPolicy::Phrase(PhraseMethod::Trie),
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum HeaderCodec {
    Auto,
    Zstd,
    Nametok,
}
impl From<HeaderCodec> for CodecPolicy {
    fn from(value: HeaderCodec) -> Self {
        match value {
            HeaderCodec::Auto => CodecPolicy::Auto,
            HeaderCodec::Zstd => CodecPolicy::Fixed(Codec::Zstd),
            HeaderCodec::Nametok => CodecPolicy::Fixed(Codec::NameTok),
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub enum PolicyWrapper {
    /// Ignore any sequence if it contains an N
    #[clap(name = "i")]
    IgnoreSequence,

    /// Panic if any sequence contains an N
    #[clap(name = "p")]
    BreakOnInvalid,

    /// Randomly draw a nucleotide for each N in sequences.
    #[clap(name = "r")]
    RandomDraw,

    /// Sets all Ns to A
    #[clap(name = "a")]
    SetToA,

    /// Sets all Ns to C
    #[clap(name = "c")]
    SetToC,

    /// Sets all Ns to G
    #[clap(name = "g")]
    SetToG,

    /// Sets all Ns to T
    #[clap(name = "t")]
    SetToT,
}
impl From<PolicyWrapper> for Policy {
    fn from(value: PolicyWrapper) -> Self {
        match value {
            PolicyWrapper::IgnoreSequence => Policy::IgnoreSequence,
            PolicyWrapper::BreakOnInvalid => Policy::BreakOnInvalid,
            PolicyWrapper::RandomDraw => Policy::RandomDraw,
            PolicyWrapper::SetToA => Policy::SetToA,
            PolicyWrapper::SetToC => Policy::SetToC,
            PolicyWrapper::SetToG => Policy::SetToG,
            PolicyWrapper::SetToT => Policy::SetToT,
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum, Default, PartialEq)]
pub enum BinseqMode {
    /// Fixed-length, 2/4-bit encoded records
    #[clap(name = "bq")]
    Bq,
    /// Variable-length, block-compressed records
    #[clap(name = "vbq")]
    Vbq,
    /// Columnar, block-compressed records (default)
    #[clap(name = "cbq")]
    #[default]
    Cbq,
}
#[cfg(test)]
impl BinseqMode {
    pub fn enum_iter() -> impl Iterator<Item = Self> + Clone {
        [Self::Bq, Self::Vbq, Self::Cbq].into_iter()
    }
}
impl BinseqMode {
    pub fn determine(path: &str) -> Result<Self> {
        let pathbuf = Path::new(path);
        if let Some(ext) = pathbuf.extension() {
            match ext.to_str() {
                Some("bq") => Ok(Self::Bq),
                Some("vbq") => Ok(Self::Vbq),
                Some("cbq") => Ok(Self::Cbq),
                _ => bail!("Could not determine BINSEQ output mode from path: {path}"),
            }
        } else {
            bail!("Could not determine BINSEQ output mode from path: {path}")
        }
    }
    /// Upper-case name, e.g. `CBQ`.
    pub fn name(&self) -> &'static str {
        match self {
            Self::Bq => "BQ",
            Self::Vbq => "VBQ",
            Self::Cbq => "CBQ",
        }
    }
    pub fn extension(&self) -> &str {
        match self {
            Self::Bq => ".bq",
            Self::Vbq => ".vbq",
            Self::Cbq => ".cbq",
        }
    }
}
impl From<BinseqMode> for binseq::write::Format {
    fn from(val: BinseqMode) -> Self {
        match val {
            BinseqMode::Bq => binseq::write::Format::Bq,
            BinseqMode::Vbq => binseq::write::Format::Vbq,
            BinseqMode::Cbq => binseq::write::Format::Cbq,
        }
    }
}

fn parse_bitsize() -> impl TypedValueParser<Value = u8> {
    PossibleValuesParser::new(["2", "4"]).map(|s| s.parse::<u8>().unwrap())
}

fn parse_memory_size(input: &str) -> Result<usize, String> {
    let input = input.trim().to_uppercase();
    let last_char = input.chars().last().unwrap_or('0');

    let (number_str, multiplier) = match last_char {
        'K' => (&input[..input.len() - 1], 1024),
        'M' => (&input[..input.len() - 1], 1024 * 1024),
        'G' => (&input[..input.len() - 1], 1024 * 1024 * 1024),
        _ if last_char.is_ascii_digit() => (input.as_str(), 1),
        _ => return Err(format!("Invalid memory size format: {input}")),
    };

    match number_str.parse::<usize>() {
        Ok(number) => Ok(number * multiplier),
        Err(_) => Err(format!("Failed to parse number: {number_str}")),
    }
}

#[derive(Clone)]
#[allow(clippy::struct_excessive_bools)]
pub struct BinseqConfig {
    pub compress: bool,
    pub quality: bool,
    pub block_size: usize,
    pub policy: Policy,
    pub bitsize: BitSize,
    pub headers: bool,
    /// Keep the tags of SAM/BAM/CRAM input
    pub tags: bool,
    pub threads: usize,
    pub compression_level: i32,
    pub quality_codec: CodecPolicy,
    pub header_codec: CodecPolicy,
    /// Metadata entries, in order
    pub metadata: Vec<(String, String)>,
    /// Write records in input order (encode only)
    pub ordered: bool,
}
impl From<OutputBinseqOptions> for BinseqConfig {
    fn from(options: OutputBinseqOptions) -> Self {
        BinseqConfig {
            compress: options.compress(),
            quality: options.quality(),
            block_size: options.block_size,
            policy: options.policy.into(),
            bitsize: options.bitsize(),
            headers: options.headers(),
            tags: !options.skip_tags,
            threads: options.threads(),
            compression_level: options.level,
            quality_codec: options.quality_codec.into(),
            header_codec: options.header_codec.into(),
            metadata: Vec::new(),
            ordered: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use clap::Parser;

    use super::{BinseqMode, OutputBinseq, OutputBinseqRewrite, OutputFile};
    use crate::commands::CompressionType;

    fn compress_for(flags: &[&str]) -> CompressionType {
        let mut argv = vec!["output"];
        argv.extend_from_slice(flags);
        OutputFile::try_parse_from(argv).unwrap().compress()
    }

    #[test]
    fn test_compress_explicit_flag_wins() {
        assert!(matches!(compress_for(&["-c", "g"]), CompressionType::Gzip));
        assert!(matches!(
            compress_for(&["-o", "x.fq", "-c", "z"]),
            CompressionType::Zstd
        ));
        assert!(matches!(
            compress_for(&["-o", "x.fq.gz", "-c", "u"]),
            CompressionType::Uncompressed
        ));
    }

    #[test]
    fn test_compress_inferred_from_extension() {
        assert!(matches!(
            compress_for(&["-o", "x.fq.gz"]),
            CompressionType::Gzip
        ));
        assert!(matches!(
            compress_for(&["-o", "x.fq.zst"]),
            CompressionType::Zstd
        ));
        assert!(matches!(
            compress_for(&["-o", "x.fq"]),
            CompressionType::Uncompressed
        ));
        assert!(matches!(compress_for(&[]), CompressionType::Uncompressed));
    }

    /// Without `-o` or `--pipe`, writing binary BINSEQ data to stdout must be
    /// refused rather than silently dumping binary into the terminal.
    #[test]
    fn test_as_writer_rejects_bare_stdout() {
        let args = OutputBinseqRewrite::try_parse_from(["output"]).unwrap();
        assert!(args.as_writer().is_err());
        let args = OutputBinseqRewrite::try_parse_from(["output", "--pipe"]).unwrap();
        assert!(args.as_writer().is_ok());
    }

    #[test]
    fn test_rewrite_mode_defaults_to_cbq() {
        let mode = |argv: &[&str]| OutputBinseqRewrite::try_parse_from(argv).unwrap().mode();
        assert_eq!(mode(&["output", "--pipe"]), BinseqMode::Cbq);
        assert_eq!(mode(&["output", "-o", "x.out"]), BinseqMode::Cbq);
        assert_eq!(mode(&["output", "-o", "x.vbq"]), BinseqMode::Vbq);
    }

    #[test]
    fn test_format_defaults_to_fastq_or_fasta() {
        use crate::cli::FileFormat;
        let format = |argv: &[&str], qual| {
            OutputFile::try_parse_from(argv)
                .unwrap()
                .format(qual)
                .unwrap()
        };
        assert_eq!(format(&["output"], true), FileFormat::Fastq);
        assert_eq!(format(&["output"], false), FileFormat::Fasta);
        assert_eq!(format(&["output", "-f", "t"], true), FileFormat::Tsv);
        assert_eq!(format(&["output", "-o", "x.fa"], true), FileFormat::Fasta);
    }

    #[test]
    fn test_pipe_conflicts_with_output() {
        assert!(OutputBinseq::try_parse_from(["output", "--pipe", "-o", "x.cbq"]).is_err());
    }

    #[test]
    fn test_bitsize_rejects_invalid_values() {
        assert!(OutputBinseq::try_parse_from(["output", "--bitsize", "3"]).is_err());
        assert!(OutputBinseq::try_parse_from(["output", "--bitsize", "4"]).is_ok());
    }
}
