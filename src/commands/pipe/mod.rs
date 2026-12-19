pub mod exec;
pub mod ordered;
pub mod processor;
pub mod utils;

use std::thread;

use anyhow::Result;
use binseq::BinseqReader;
use log::info;

use crate::cli::{FileFormat, PipeCommand};
use processor::PipeProcessor;
use utils::{create_fifos, FifoGuard};

/// What a FIFO carries: segment `i` of each record (`_R{i+1}` FIFOs), or `None`
/// for the single segment of single-end files (unlabelled FIFOs).
pub type Channel = Option<usize>;

/// `main` restores the default SIGPIPE action (quiet exit for `decode | head`). Here a
/// reader closing its FIFO early would then kill the process before `FifoGuard` unlinks
/// the FIFOs, so ignore SIGPIPE: the write fails with EPIPE, the error propagates and
/// the guard cleans up.
#[cfg(unix)]
fn ignore_sigpipe() {
    // SAFETY: called before any thread is spawned; only changes this process's disposition.
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_IGN);
    }
}

#[cfg(not(unix))]
fn ignore_sigpipe() {}

pub fn run(args: &PipeCommand) -> Result<()> {
    ignore_sigpipe();
    let opts = &args.pipe;
    let format = opts.format;
    if args.input.is_stdin() {
        anyhow::bail!("`pipe` reads its input once per FIFO and needs a file, not a stream");
    }
    let reader = BinseqReader::new(args.input.path())?;
    let span = args.input.range(reader.num_records()?)?;
    let num_segments = reader.num_segments();
    let num_pipes = if args.threads().is_some() {
        1
    } else if num_segments > 1 {
        (args.num_pipes() / num_segments).max(1)
    } else {
        args.num_pipes()
    };

    // Validate exec templates before creating FIFOs so a bad template fails fast
    // rather than leaving an open FIFO with no reader (which would hang).
    let tmpl = opts.exec.as_deref().or(opts.exec_batch.as_deref());
    if let Some(t) = tmpl {
        exec::validate_template(t, num_segments)?;
    }

    // Determine which segments get FIFOs and writer threads. In exec mode the
    // template drives this: a template with only {R1} skips the other FIFOs and
    // writers entirely. Without exec, every segment gets one. Single-end files
    // always use a single unlabelled FIFO.
    let channels: Vec<Channel> = if num_segments > 1 {
        tmpl.map_or_else(
            || (0..num_segments).collect(),
            |t| exec::required_segments(t, num_segments),
        )
        .into_iter()
        .map(Some)
        .collect()
    } else {
        vec![None]
    };

    let basename = opts.basepath.as_str();
    // Wrap the FIFOs in a guard immediately so they are unlinked on any early
    // return or panic below, not just on the happy path.
    let fifo_guard = FifoGuard(create_fifos(basename, &channels, num_pipes, format)?);
    info!(
        "{} FIFOs created. Waiting for readers to connect...",
        fifo_guard.0.len()
    );

    // Spawn consumer processes before writer threads: opening a FIFO for writing
    // blocks until a reader connects, so readers must be in-flight first.
    let mut consumers = match tmpl {
        Some(t) => exec::spawn_consumers(
            t,
            opts.exec.is_none(),
            basename,
            &channels,
            num_pipes,
            format,
        )?,
        None => Vec::new(),
    };

    if let Some(threads) = args.threads() {
        run_ordered(reader, basename, &channels, format, threads, span)?;
    } else {
        run_sharded(args, basename, &channels, format, num_pipes, span)?;
    }

    for child in &mut consumers {
        let status = child.wait()?;
        if !status.success() {
            anyhow::bail!("exec command failed with status: {status}");
        }
    }

    // `fifo_guard` unlinks the FIFOs as it drops here (and on any early return above).
    info!("Closing FIFOs");
    drop(fifo_guard);

    Ok(())
}

/// One FIFO per channel fed by `threads` decode threads, in record order.
fn run_ordered(
    reader: BinseqReader,
    basename: &str,
    channels: &[Channel],
    format: FileFormat,
    threads: usize,
    span: std::ops::Range<usize>,
) -> Result<()> {
    let proc = ordered::OrderedProcessor::new(channels, &span, format);
    let queues = proc.queues().clone();
    thread::scope(|s| -> Result<()> {
        let writers: Vec<_> = queues
            .iter()
            .map(|(ch, q)| {
                let path = utils::name_fifo(basename, 0, *ch, format);
                let end = span.end;
                s.spawn(move || q.drain(&path, end))
            })
            .collect();
        let decoded = reader.process_parallel_range(proc, threads, span.clone());
        queues.iter().for_each(|(_, q)| q.finish());
        // A writer error (e.g. a reader closed its FIFO) is the root cause of
        // any decode error it triggered, so report it first.
        for w in writers {
            w.join().unwrap()?;
        }
        decoded?;
        anyhow::ensure!(
            queues.iter().all(|(_, q)| q.reached(span.end)),
            "pipe stopped before the end of the input"
        );
        Ok(())
    })
}

fn run_sharded(
    args: &PipeCommand,
    basename: &str,
    channels: &[Channel],
    format: FileFormat,
    num_pipes: usize,
    span: std::ops::Range<usize>,
) -> Result<()> {
    let records_per_pipe = span.len() / num_pipes;
    // For each pipe, open a thread which handles the init and exit of the writer.
    // Named pipes block on open until both reader and writer connect.
    let mut handles = Vec::new();
    for pid in 0..num_pipes {
        let rstart = span.start + records_per_pipe * pid;
        let rend = if pid == num_pipes - 1 {
            span.end
        } else {
            rstart + records_per_pipe
        };

        for &channel in channels {
            handles.push(spawn_pipe_thread(
                basename.to_string(),
                args.input.path().to_string(),
                pid,
                format,
                channel,
                rstart..rend,
            ));
        }
    }

    for handle in handles {
        handle.join().unwrap()?;
    }
    Ok(())
}

fn spawn_pipe_thread(
    basename: String,
    input_path: String,
    pid: usize,
    format: FileFormat,
    channel: Channel,
    range: std::ops::Range<usize>,
) -> thread::JoinHandle<Result<()>> {
    thread::spawn(move || -> Result<()> {
        let handle_reader = BinseqReader::new(&input_path)?;
        let proc = PipeProcessor::new(&basename, pid, format, channel)?;
        handle_reader.process_parallel_range(proc, 1, range)?;
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use anyhow::Result;
    use clap::Parser;
    use tempfile::NamedTempFile;

    use crate::testutils::{count_fastx_records, write_fastx, DEFAULT_NUM_RECORDS};

    fn single_cbq() -> Result<NamedTempFile> {
        let fastq = write_fastx().call()?;
        let cbq = NamedTempFile::with_suffix(".cbq")?;
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            fastq.path().to_str().unwrap(),
            "-o",
            cbq.path().to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&cmd)?;
        Ok(cbq)
    }

    fn paired_cbq() -> Result<NamedTempFile> {
        let r1 = write_fastx().call()?;
        let r2 = write_fastx().call()?;
        let cbq = NamedTempFile::with_suffix(".cbq")?;
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1.path().to_str().unwrap(),
            r2.path().to_str().unwrap(),
            "-o",
            cbq.path().to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&cmd)?;
        Ok(cbq)
    }

    fn triple_cbq(dir: &tempfile::TempDir) -> Result<std::path::PathBuf> {
        let inputs: Vec<_> = (0..3)
            .map(|_| write_fastx().call())
            .collect::<Result<_>>()?;
        let cbq = dir.path().join("triple.cbq");
        let mut args = vec!["encode".to_string()];
        args.extend(
            inputs
                .iter()
                .map(|f| f.path().to_str().unwrap().to_string()),
        );
        args.extend(["--segments", "3", "-o", cbq.to_str().unwrap()].map(String::from));
        crate::commands::encode::run(&crate::cli::EncodeCommand::try_parse_from(args)?)?;
        Ok(cbq)
    }

    fn basepath(dir: &tempfile::TempDir) -> String {
        dir.path().join("pipe").to_str().unwrap().to_string()
    }

    /// Single-end pipe with `-x`: one command per FIFO, `{}` substituted with the path.
    #[test]
    fn test_pipe_exec_single() -> Result<()> {
        let cbq = single_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let out = NamedTempFile::with_suffix(".fastq")?;
        let out_path = out.path().to_str().unwrap().to_string();

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "1",
            "-x",
            &format!("cat {{}} > {out_path}"),
        ])?;
        super::run(&cmd)?;

        assert_eq!(
            count_fastx_records(out.path())?,
            DEFAULT_NUM_RECORDS,
            "record count mismatch for single-end -x"
        );
        Ok(())
    }

    /// `--span` restricts the records piped, shared out across the FIFOs.
    #[test]
    fn test_pipe_span() -> Result<()> {
        let cbq = single_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let out = NamedTempFile::with_suffix(".fastq")?;
        let out_path = out.path().to_str().unwrap().to_string();

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "--span",
            "10..60",
            "-b",
            &basepath,
            "-p",
            "2",
            "-X",
            &format!("cat {{}} > {out_path}"),
        ])?;
        super::run(&cmd)?;

        assert_eq!(count_fastx_records(out.path())?, 50, "--span 10..60");
        Ok(())
    }

    /// Single-end pipe with `-X`: one command receives all FIFO paths space-joined via `{}`.
    #[test]
    fn test_pipe_exec_batch_single() -> Result<()> {
        let cbq = single_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let out = NamedTempFile::with_suffix(".fastq")?;
        let out_path = out.path().to_str().unwrap().to_string();

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "2",
            "-X",
            &format!("cat {{}} > {out_path}"),
        ])?;
        super::run(&cmd)?;

        assert_eq!(
            count_fastx_records(out.path())?,
            DEFAULT_NUM_RECORDS,
            "record count mismatch for single-end -X"
        );
        Ok(())
    }

    /// Paired-end pipe with `-x`: one command per pair, `{R1}` and `{R2}` substituted.
    #[test]
    fn test_pipe_exec_paired() -> Result<()> {
        let cbq = paired_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let r1_out = NamedTempFile::with_suffix(".fastq")?;
        let r2_out = NamedTempFile::with_suffix(".fastq")?;
        let r1_path = r1_out.path().to_str().unwrap().to_string();
        let r2_path = r2_out.path().to_str().unwrap().to_string();

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "2",
            "-x",
            &format!("cat {{R1}} > {r1_path} && cat {{R2}} > {r2_path}"),
        ])?;
        super::run(&cmd)?;

        assert_eq!(
            count_fastx_records(r1_out.path())?,
            DEFAULT_NUM_RECORDS,
            "R1 record count mismatch for paired -x"
        );
        assert_eq!(
            count_fastx_records(r2_out.path())?,
            DEFAULT_NUM_RECORDS,
            "R2 record count mismatch for paired -x"
        );
        Ok(())
    }

    /// Paired-end pipe with `-X` and adjacent `{R1} {R2}`: paths are interleaved
    /// (`r1_0` `r2_0` `r1_1` `r2_1` …) so positional-argument tools receive pairs together.
    #[test]
    fn test_pipe_exec_batch_paired_interleaved() -> Result<()> {
        let cbq = paired_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let out = NamedTempFile::with_suffix(".fastq")?;
        let out_path = out.path().to_str().unwrap().to_string();

        // {R1} {R2} adjacent → interleaved expansion; `cat` reads r1_0 r2_0 r1_1 r2_1 …
        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "2",
            "-X",
            &format!("cat {{R1}} {{R2}} > {out_path}"),
        ])?;
        super::run(&cmd)?;

        // Each pair contributes one R1 + one R2 record, so total = 2 × N.
        assert_eq!(
            count_fastx_records(out.path())?,
            DEFAULT_NUM_RECORDS * 2,
            "interleaved paired -X record count mismatch"
        );
        Ok(())
    }

    /// Missing `{}` in a single-end template must be caught before any FIFO is created.
    #[test]
    fn test_pipe_exec_missing_token_single() -> Result<()> {
        let cbq = single_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-x",
            "cat /dev/null",
        ])?;
        assert!(
            super::run(&cmd).is_err(),
            "should error when {{}} is missing from single-end template"
        );
        Ok(())
    }

    /// A paired template with neither `{R1}` nor `{R2}` must be caught before any FIFO is created.
    #[test]
    fn test_pipe_exec_missing_token_paired() -> Result<()> {
        let cbq = paired_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);

        // Template has neither {R1} nor {R2} — nothing to read from either FIFO.
        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-x",
            "cat /dev/null",
        ])?;
        assert!(
            super::run(&cmd).is_err(),
            "should error when neither {{R1}} nor {{R2}} is present in paired template"
        );
        Ok(())
    }

    /// `{n}` expands to the pipe index, letting users route per-shard output to
    /// separate files without stdout collisions.
    #[test]
    fn test_pipe_exec_pipe_index_token() -> Result<()> {
        let cbq = single_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let out_dir = tempfile::tempdir()?;
        let out_prefix = out_dir.path().join("shard").to_str().unwrap().to_string();

        // Each shard writes to its own file: shard_0.fastq, shard_1.fastq
        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "2",
            "-x",
            &format!("cat {{}} > {out_prefix}_{{n}}.fastq"),
        ])?;
        super::run(&cmd)?;

        let shard0 = out_dir.path().join("shard_0.fastq");
        let shard1 = out_dir.path().join("shard_1.fastq");
        let total = count_fastx_records(&shard0)? + count_fastx_records(&shard1)?;
        assert_eq!(total, DEFAULT_NUM_RECORDS, "sharded record total mismatch");
        Ok(())
    }

    /// Paired-end pipe with `-x` using only `{R1}`: only R1 FIFOs are created and
    /// written; R2 is silently skipped. This is valid — one-mate-only processing.
    #[test]
    fn test_pipe_exec_paired_r1_only() -> Result<()> {
        let cbq = paired_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let r1_out = NamedTempFile::with_suffix(".fastq")?;
        let r1_path = r1_out.path().to_str().unwrap().to_string();

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "1",
            "-x",
            &format!("cat {{R1}} > {r1_path}"),
        ])?;
        super::run(&cmd)?;

        assert_eq!(
            count_fastx_records(r1_out.path())?,
            DEFAULT_NUM_RECORDS,
            "R1-only paired -x record count mismatch"
        );
        Ok(())
    }

    /// Paired-end pipe with `-x` using only `{R2}`: only R2 FIFOs are created and
    /// written; R1 is silently skipped. This is valid — one-mate-only processing.
    #[test]
    fn test_pipe_exec_paired_r2_only() -> Result<()> {
        let cbq = paired_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);
        let r2_out = NamedTempFile::with_suffix(".fastq")?;
        let r2_path = r2_out.path().to_str().unwrap().to_string();

        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "1",
            "-x",
            &format!("cat {{R2}} > {r2_path}"),
        ])?;
        super::run(&cmd)?;

        assert_eq!(
            count_fastx_records(r2_out.path())?,
            DEFAULT_NUM_RECORDS,
            "R2-only paired -x record count mismatch"
        );
        Ok(())
    }

    /// When a consumer exits non-zero, `run` returns an error — but the FIFOs must
    /// still be unlinked from disk by the `FifoGuard`, not leaked.
    #[test]
    fn test_pipe_fifos_cleaned_up_on_error() -> Result<()> {
        let cbq = single_cbq()?;

        let fifo_dir = tempfile::tempdir()?;
        let basepath = basepath(&fifo_dir);

        // Drain the FIFO (so writer threads complete), then exit non-zero so
        // `run` bails after the FIFOs have been created.
        let cmd = crate::cli::PipeCommand::try_parse_from([
            "pipe",
            cbq.path().to_str().unwrap(),
            "-b",
            &basepath,
            "-p",
            "2",
            "-x",
            "cat {} > /dev/null; exit 3",
        ])?;
        assert!(
            super::run(&cmd).is_err(),
            "run should propagate the non-zero consumer exit"
        );

        let leftover: Vec<_> = std::fs::read_dir(fifo_dir.path())?
            .filter_map(std::result::Result::ok)
            .map(|e| e.path())
            .collect();
        assert!(
            leftover.is_empty(),
            "FIFOs were leaked on error: {leftover:?}"
        );
        Ok(())
    }

    /// `-T`: one FIFO per segment from several decode threads, in the same
    /// (file) order as a single-threaded `-p 1` and with mates still paired.
    #[test]
    fn test_pipe_threads_ordered_paired() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let (r1, r2) = (
            write_fastx().nrec(5000).call()?,
            write_fastx().nrec(5000).call()?,
        );
        let cbq = dir.path().join("paired.cbq");
        crate::commands::encode::run(&crate::cli::EncodeCommand::try_parse_from([
            "encode",
            r1.path().to_str().unwrap(),
            r2.path().to_str().unwrap(),
            "-B",
            "4K", // many small blocks, so threads finish out of order
            "-o",
            cbq.to_str().unwrap(),
        ])?)?;
        let basepath = basepath(&dir);
        let out = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
        let pipe = |flags: &[&str], tag: &str| -> Result<(String, String)> {
            let (a, b) = (out(&format!("{tag}_1.fq")), out(&format!("{tag}_2.fq")));
            let mut args = vec!["pipe", cbq.to_str().unwrap(), "-b", &basepath];
            args.extend(flags);
            // reads all of R1 before opening R2: the queue absorbs the skew
            let tmpl = format!("cat {{R1}} > {a} && cat {{R2}} > {b}");
            args.extend(["-x", &tmpl]);
            super::run(&crate::cli::PipeCommand::try_parse_from(args)?)?;
            Ok((std::fs::read_to_string(a)?, std::fs::read_to_string(b)?))
        };
        let (ref1, ref2) = pipe(&["-p", "1"], "ref")?;
        let (t1, t2) = pipe(&["-T", "4"], "t")?;
        assert_eq!(t1.lines().count(), 4 * 5000);
        assert_eq!(t1, ref1, "R1 not in file order");
        assert_eq!(t2, ref2, "R2 not in file order");
        let headers = |s: &str| s.lines().step_by(4).map(String::from).collect::<Vec<_>>();
        assert_eq!(headers(&t1), headers(&t2), "mates unpaired");

        assert!(
            crate::cli::PipeCommand::try_parse_from(["pipe", "x.cbq", "-T", "2", "-p", "2"])
                .is_err()
        );
        Ok(())
    }

    /// Three segments: `-p 6` gives 2 groups of `{R1}`/`{R2}`/`{R3}` FIFOs, and a
    /// template referencing only `{R3}` writes just that segment.
    #[test]
    fn test_pipe_exec_three_segments() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let cbq = triple_cbq(&dir)?;
        let basepath = basepath(&dir);
        let out = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
        let (r1, r3, batch) = (out("r1.fq"), out("r3.fq"), out("batch.fq"));

        let run = |flag: &str, template: String| -> Result<()> {
            super::run(&crate::cli::PipeCommand::try_parse_from([
                "pipe",
                cbq.to_str().unwrap(),
                "-b",
                &basepath,
                "-p",
                "6",
                flag,
                &template,
            ])?)
        };
        // per-pipe commands append, so both groups land in one file
        run(
            "-x",
            format!("cat {{R1}} >> {r1} && cat {{R2}} > /dev/null && cat {{R3}} >> {r3}"),
        )?;
        assert_eq!(
            count_fastx_records(std::path::Path::new(&r1))?,
            DEFAULT_NUM_RECORDS
        );
        assert_eq!(
            count_fastx_records(std::path::Path::new(&r3))?,
            DEFAULT_NUM_RECORDS
        );

        run("-X", format!("cat {{R1}} {{R2}} {{R3}} > {batch}"))?;
        assert_eq!(
            count_fastx_records(std::path::Path::new(&batch))?,
            3 * DEFAULT_NUM_RECORDS
        );

        let r3_only = out("r3_only.fq");
        run("-x", format!("cat {{R3}} >> {r3_only}"))?;
        assert_eq!(
            count_fastx_records(std::path::Path::new(&r3_only))?,
            DEFAULT_NUM_RECORDS
        );
        assert!(
            run("-x", "cat {} > /dev/null".into()).is_err(),
            "needs an {{Ri}} token"
        );
        Ok(())
    }
}
