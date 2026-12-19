use clap::Parser;

use crate::cli::FileFormat;

use super::{formats::format_parser, output::clamp_threads, InputBinseq};

/// Split a BINSEQ file into multiple named pipes (FIFOs) for legacy tools (Unix only).
///
/// Without `-x`/`-X`, the command blocks until every FIFO has been opened and
/// fully read. FIFOs are removed on exit.
#[derive(Parser, Debug)]
pub struct PipeCommand {
    #[clap(flatten)]
    pub input: InputBinseq,

    #[clap(flatten)]
    pub pipe: PipeOptions,
}

#[derive(Parser, Debug)]
#[clap(next_help_heading = "PIPE OPTIONS")]
pub struct PipeOptions {
    /// Number of FIFOs to create (0 = number of CPUs; capped at CPU count)
    ///
    /// For records of N > 1 segments (paired: N = 2) this is split into p/N
    /// groups of `R1`..`RN` FIFOs, so `{​n}` ranges over 0..p/N.
    #[clap(short = 'p', long, default_value = "0")]
    num_pipes: usize,

    /// Decode with this many threads into a single FIFO per segment (0 = all CPUs)
    ///
    /// Instead of `-p` shards, write one FIFO (single-end) or one `R1`..`RN`
    /// group holding every record in file order, so `{​n}` is always 0. Each
    /// FIFO has its own writer and up to 128 MiB of queued output, so a reader
    /// may drain one segment that far ahead of the others without stalling.
    /// Parallel decode needs CBQ input; BQ/VBQ inputs work but decode mostly
    /// serially. Mutually exclusive with `-p`.
    #[clap(short = 'T', long, conflicts_with = "num_pipes")]
    threads: Option<usize>,

    /// Record format written to each FIFO
    #[clap(short, long, default_value = "q", value_parser = format_parser(&[FileFormat::Fasta, FileFormat::Fastq]))]
    pub format: FileFormat,

    /// Base path for the FIFOs
    ///
    /// FIFOs are named `{basepath}_{​n}.{fa|fq}` (single-end) or
    /// `{basepath}_{​n}_R1.{ext}`, `{basepath}_{​n}_R2.{ext}`, ... (one per
    /// segment), with `n` starting at 0. An existing FIFO at that path is reused.
    #[clap(short, long, default_value = "bqtools_fifo")]
    pub basepath: String,

    /// Execute a shell command once per pipe, substituting FIFO paths.
    ///
    /// Use `{}` for the FIFO path (single-end), or `{R1}` / `{R2}` / ... for
    /// each segment's path (paired-end, or more segments). Referencing only some
    /// of them processes just those segments; the others' FIFOs are never created.
    /// `{​n}` expands to the pipe index, useful for per-shard output paths.
    /// Commands run via `sh -c`; the template must contain the placeholder for
    /// the input type, and the run exits non-zero if any command fails.
    /// Mutually exclusive with `--exec-batch`.
    #[clap(short = 'x', long, conflicts_with = "exec_batch")]
    pub exec: Option<String>,

    /// Execute a single shell command with all FIFO paths substituted.
    ///
    /// `{}` (single-end) or `{R1}` / `{R2}` / ... each expand to a space-joined
    /// list of every matching FIFO path. Writing the tokens of every used segment
    /// adjacently (`{R1} {R2}`) interleaves the paths as groups (`r1_0` `r2_0`
    /// `r1_1` `r2_1` …) so positional-argument tools receive each record's FIFOs
    /// together.
    /// `{​n}` is not expanded. Mutually exclusive with `--exec`.
    #[clap(short = 'X', long, conflicts_with = "exec")]
    pub exec_batch: Option<String>,
}

impl PipeCommand {
    pub fn num_pipes(&self) -> usize {
        clamp_threads(self.pipe.num_pipes)
    }

    /// Decode threads for the single ordered shard, if `-T` was given.
    pub fn threads(&self) -> Option<usize> {
        self.pipe.threads.map(clamp_threads)
    }
}

#[cfg(test)]
mod tests {
    use clap::Parser;

    use super::PipeCommand;
    use crate::cli::FileFormat;

    #[test]
    fn test_format_defaults_to_fastq_and_rejects_non_fastx() {
        let cmd = PipeCommand::try_parse_from(["pipe", "x.cbq"]).unwrap();
        assert_eq!(cmd.pipe.format, FileFormat::Fastq);
        let cmd = PipeCommand::try_parse_from(["pipe", "x.cbq", "-f", "a"]).unwrap();
        assert_eq!(cmd.pipe.format, FileFormat::Fasta);
        for bad in ["b", "t"] {
            assert!(PipeCommand::try_parse_from(["pipe", "x.cbq", "-f", bad]).is_err());
        }
    }
}
