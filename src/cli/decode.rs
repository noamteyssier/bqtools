use clap::Parser;

use super::{InputBinseq, OutputFile};

/// Decode BINSEQ files to FASTQ, FASTA, or TSV.
///
/// The format is inferred from the `-o` extension, and defaults to FASTQ on
/// stdout (FASTA for files without qualities). Records without stored
/// qualities are written with `?` (Phred 30) as FASTQ.
#[derive(Parser, Debug)]
pub struct DecodeCommand {
    #[clap(flatten)]
    pub input: InputBinseq,

    #[clap(flatten)]
    pub output: OutputFile,
}
