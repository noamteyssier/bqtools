use clap::Parser;

use super::{InputBinseq, OutputBinseqInherited, SegmentSelect};

/// Reverse complement the sequences in a BINSEQ file.
///
/// The output keeps the input's BINSEQ mode and encoding settings. Records are
/// written as parallel batches complete, so output order is not preserved.
#[derive(Parser, Debug)]
pub struct RevcompCommand {
    #[clap(flatten)]
    pub input: InputBinseq,

    #[clap(flatten)]
    pub output: OutputBinseqInherited,

    /// Which segment(s) to reverse complement: `both`/`all`, or a list like `1`, `2,I1`
    ///
    /// Segments are 1-based indices or names from the file's `segments`
    /// metadata (`R1`, `R2`, ... when it has none). Defaults to every segment;
    /// ignored (with a warning) on single-end files, where the single read is
    /// always reverse complemented.
    // `-M` rather than `-m` for consistency with `verify --mate`.
    #[clap(short = 'M', long, default_value = "both")]
    pub mate: SegmentSelect,
}
