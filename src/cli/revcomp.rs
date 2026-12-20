use clap::Parser;

use super::{InputBinseq, OutputBinseqRewrite, SegmentSelect};

/// Reverse complement the sequences in a BINSEQ file.
///
/// The output is cbq (or the input's mode, with a matching `.bq`/`.vbq` `-o`).
/// Records are written as parallel batches complete, so output order is not
/// preserved. Per-record tags are copied unchanged, including any that describe
/// single bases (e.g. `MM`/`ML`).
#[derive(Parser, Debug)]
pub struct RevcompCommand {
    #[clap(flatten)]
    pub input: InputBinseq,

    #[clap(flatten)]
    pub output: OutputBinseqRewrite,

    /// Which segment(s) to reverse complement: `all`, or a list like `1`, `2,I1`
    ///
    /// Segments are 1-based indices or names from the file's `segments`
    /// metadata (`R1`, `R2`, ... when it has none). Defaults to every segment;
    /// ignored (with a warning) on single-end files, where the single read is
    /// always reverse complemented.
    #[clap(short = 't', long, value_name = "SEGS", default_value = "all")]
    pub target: SegmentSelect,
}
