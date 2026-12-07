use clap::Parser;

use super::{MultiInputBinseq, OutputBinseqRewrite};

#[derive(Parser, Debug)]
/// Concatenate BINSEQ files.
///
/// Inputs may mix BINSEQ modes but must have the same number of segments per
/// record. The output is cbq (keeping qualities, headers and flags only if every
/// input has them), and its records are re-encoded in parallel, so their order is
/// not preserved. A `.bq`/`.vbq` output (deprecated) needs inputs of that mode;
/// bq inputs are then byte-copied in order.
pub struct CatCommand {
    #[clap(flatten)]
    pub input: MultiInputBinseq,

    #[clap(flatten)]
    pub output: OutputBinseqRewrite,
}
