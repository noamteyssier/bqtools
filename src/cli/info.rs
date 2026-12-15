use clap::Parser;

#[derive(Parser, Debug)]
/// Show metadata and statistics for one or more BINSEQ files (BQ/VBQ/CBQ).
///
/// Unreadable inputs are skipped with a warning; the command fails only if
/// none can be read.
pub struct InfoCommand {
    /// One or more BINSEQ files (.bq/.vbq/.cbq) to inspect
    #[clap(num_args=1.., required=true)]
    pub input: Vec<String>,

    #[clap(flatten)]
    pub opts: InfoOpts,
}

#[derive(Parser, Debug)]
#[clap(next_help_heading = "INFO OPTIONS")]
pub struct InfoOpts {
    /// What to print for each input
    #[clap(long, value_enum, default_value = "summary")]
    pub view: InfoView,

    /// Number of threads for scanning cbq block headers (0 = all CPUs)
    #[clap(short = 'T', long, default_value_t = 0)]
    pub threads: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum InfoView {
    /// File metadata and, for cbq, a composition table
    Summary,
    /// Only the record count, as `<count>\t<path>`
    Num,
    /// File metadata as a JSON array (one object per input)
    Json,
    /// The metadata entries, one `KEY=VALUE` per line (cbq; prefixed `<path>\t` for
    /// several inputs). A newline in a value is printed as `\n`
    Meta,
    /// The block index (vbq/cbq; bq files have no index)
    Index,
    /// A per-block table of codecs and sizes (cbq only; other inputs are skipped)
    Blocks,
}
