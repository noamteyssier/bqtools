use clap::Parser;

use super::{input::Span, SegmentSelect};

/// Compute an order-independent checksum over a BINSEQ file.
///
/// BINSEQ files are frequently produced by parallel encoders, which make no
/// guarantee that record order matches the input FASTQ/FASTA. `verify`
/// accounts for this by hashing each record independently and combining the
/// per-record hashes with a commutative operation (wrapping sum), so the
/// resulting checksum is identical regardless of record order.
///
/// Use this to confirm that two BINSEQ files carry the same data even if a
/// parallel encoder wrote them in different record orders. Caveats: bq/vbq
/// encodes of input containing `N` differ between runs under the default
/// random N policy (use `--policy a`), headers are never stored in bq files, and
/// `--span` selects records by file position, so spans are order-dependent.
///
/// Prints `<16-hex checksum>\t<num_records>\t<path>` for each input.
#[derive(Parser, Debug)]
pub struct VerifyCommand {
    /// Input BINSEQ files (.bq/.vbq/.cbq); one report line is printed per file
    #[clap(num_args = 1.., required = true, help_heading = "INPUT FILE OPTIONS")]
    pub input: Vec<String>,

    /// Span of records to process, as `START..END` [default: all records]
    ///
    /// 0-based and end-exclusive; either bound may be omitted (e.g. `100..`,
    /// `..500`). An end past the last record is clipped. Applies to every input.
    #[clap(long, help_heading = "INPUT FILE OPTIONS")]
    pub span: Option<Span>,

    #[clap(flatten)]
    pub opts: VerifyOptions,
}

// Each `skip_*` flag independently toggles one field out of the checksum -
// they're orthogonal CLI switches, not states in a state machine, so
// collapsing them into an enum wouldn't fit clap's flag model here.
#[allow(clippy::struct_excessive_bools)]
#[derive(Parser, Debug)]
#[clap(next_help_heading = "VERIFY OPTIONS")]
pub struct VerifyOptions {
    /// Exclude sequence data from the checksum
    #[clap(long)]
    pub skip_seq: bool,

    /// Exclude quality scores from the checksum (no effect on files without qualities)
    #[clap(long)]
    pub skip_qual: bool,

    /// Exclude sequence/record headers from the checksum
    ///
    /// Headers are automatically excluded (with a warning) for files that store
    /// none, such as all bq files.
    #[clap(long)]
    pub skip_headers: bool,

    /// Exclude the per-record flag from the checksum (no effect on files without flags)
    #[clap(long)]
    pub skip_flags: bool,

    /// Exclude the per-record tags from the checksum (no effect on files without tags)
    ///
    /// At least one of sequence, quality, headers, flags, or tags must remain included.
    #[clap(long)]
    pub skip_tags: bool,

    /// Which segment(s) to include in the checksum: `all`, or a list like `1`, `2,I1`
    ///
    /// Segments are 1-based indices or names from the file's `segments`
    /// metadata (`R1`, `R2`, ... when it has none). Selecting a segment the
    /// records do not have (e.g. `2` on single-end files) is an error.
    #[clap(short = 's', long, value_name = "SEGS", default_value = "all")]
    pub seg: SegmentSelect,

    /// Number of threads to use (0 = all CPUs)
    #[clap(short = 'T', long, default_value_t = 0)]
    pub threads: usize,

    /// Print the checksum report as JSON
    #[clap(short, long)]
    pub json: bool,
}
