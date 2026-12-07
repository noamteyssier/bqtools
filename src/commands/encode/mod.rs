use std::{
    fs::File,
    io::{BufRead, BufReader},
    os::unix::fs::FileTypeExt,
    path::PathBuf,
    sync::LazyLock,
};

use anyhow::{bail, Result};
use log::{debug, error, info, trace, warn};

use regex::Regex;

#[cfg(feature = "htslib")]
use encode::encode_htslib;

use crate::{
    cli::{EncodeCommand, FileFormat},
    commands::encode::utils::{generate_output_name, pair_r1_r2_files, pull_single_files},
};

mod encode;
pub mod processor;
pub mod utils;

use encode::encode_collection;

/// Run the encoding process for an atomic single/paired input
fn run_atomic(args: &EncodeCommand) -> Result<()> {
    let opath = args.output_path()?;
    let paired = args.input.paired();
    let interleaved = args.input.interleaved;
    // evaluated lazily at each call site so input errors surface first
    let mode = args.output.mode();
    let config = args.output.config();

    let (num_records, num_skipped) = if let Some(n) = args.input.segments {
        trace!("launching {n}-segment encoding (fastx)");
        let collection = args.input.build_multi_collection(n.into())?;
        encode_collection(collection, opath.as_deref(), mode?, config)
    } else if !paired && matches!(args.input.format(), Some(FileFormat::Bam)) {
        #[cfg(not(feature = "htslib"))]
        {
            bail!("Missing feature flag - htslib");
        }

        #[cfg(feature = "htslib")]
        {
            let kind = if interleaved { "interleaved" } else { "single" };
            trace!("launching {kind} encoding (htslib)");
            encode_htslib(
                args.input.single_path()?,
                opath.as_deref(),
                mode?,
                &config,
                interleaved,
            )
        }
    } else {
        let collection = if paired {
            trace!("launching paired encoding");
            args.input.build_paired_collection()?
        } else if interleaved {
            trace!("launching interleaved encoding (fastx)");
            args.input.build_interleaved_collection()?
        } else {
            trace!("launching single encoding (fastx)");
            args.input.build_single_collection()?
        };
        encode_collection(collection, opath.as_deref(), mode?, config)
    }?;

    info!(
        "Wrote {num_records} records to: {}",
        opath.as_deref().unwrap_or("stdout")
    );
    if num_skipped > 0 {
        info!("Skipped {num_skipped} records");
    }

    Ok(())
}

fn process_queue(
    args: &EncodeCommand,
    queue: Vec<Vec<PathBuf>>,
    regex: &'static Regex,
) -> Result<()> {
    let num_threads = args.output.threads();

    // Case where there are more threads than files
    if queue.len() <= num_threads {
        let base_threads_per_file = num_threads / queue.len();
        let leftover_threads = num_threads % queue.len();

        info!(
            "Distributing {} threads across {} files",
            num_threads,
            queue.len()
        );
        if leftover_threads > 0 {
            debug!(
                "Base threads per file: {base_threads_per_file}, extra threads for first {leftover_threads} file(s)"
            );
        } else {
            debug!("Threads per file: {base_threads_per_file}");
        }

        let mut handles = vec![];
        for (i, pair) in queue.into_iter().enumerate() {
            let mut thread_args = args.clone();
            let mode = args.output.mode()?;

            // First `leftover_threads` files get one extra thread
            let threads_for_this_file = if i < leftover_threads {
                base_threads_per_file + 1
            } else {
                base_threads_per_file
            };

            let handle = std::thread::spawn(move || -> Result<()> {
                let inpaths: Vec<String> = pair
                    .iter()
                    .map(|path| path.to_str().unwrap().to_string())
                    .collect();

                // A collated group always writes to the user-provided output path, even if
                // it happens to contain only a single file (or file pair).
                let paired = thread_args.input.batch_encoding_options.paired;
                // `process_file_list` clears `-o` whenever it can't apply to this group.
                let outpath = match (&thread_args.output.output, pair.len()) {
                    (Some(path), _) => path.clone(),
                    (_, 1) => regex.replace_all(&inpaths[0], mode.extension()).to_string(),
                    (_, 2) if paired => generate_output_name(&pair, mode.extension())?,
                    _ => bail!("Output path must be provided when collating files"),
                };

                thread_args.input.input = inpaths;
                thread_args.output.output = Some(outpath.clone());
                thread_args.output.options.threads = threads_for_this_file;

                match run_atomic(&thread_args) {
                    Ok(()) => (),
                    Err(err) => {
                        error!("Error generating output: {outpath}\n{err:?}\nSkipping.");
                        trace!("Removing partial file: {outpath}");
                        std::fs::remove_file(outpath)?;
                    }
                }
                Ok(())
            });
            handles.push(handle);
        }

        for handle in handles {
            match handle.join() {
                Ok(res) => match res {
                    Ok(()) => (),
                    Err(err) => error!("Error in thread: {err:?}"),
                },
                Err(err) => error!("Error joining thread: {err:?}"),
            }
        }

    // Case where there are more files than threads (batching)
    } else {
        for chunk in queue.chunks(num_threads) {
            process_queue(args, chunk.to_vec(), regex)?;
        }
    }

    Ok(())
}

/// Regex for filtering input files (and naming their outputs)
fn file_regex(paired: bool) -> &'static Regex {
    static SINGLE: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"\.(fastq|fq|fasta|fa)(\.gz|\.zst)?$").unwrap());
    static PAIRED: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"_R[12](_[^.]*)?\.(?:fastq|fq|fasta|fa)(?:\.gz|\.zst)?$").unwrap()
    });
    if paired {
        &PAIRED
    } else {
        &SINGLE
    }
}

/// Filter paths based on regex and file type (regular file or FIFO)
fn filter_valid_paths<I>(paths: I, regex: &Regex) -> Result<Vec<PathBuf>>
where
    I: Iterator<Item = PathBuf>,
{
    let mut valid_paths = Vec::new();
    for path in paths {
        if regex.is_match(&path.to_string_lossy()) {
            let metadata = path.metadata()?;
            if metadata.file_type().is_file() || metadata.file_type().is_fifo() {
                valid_paths.push(path);
            }
        }
    }
    Ok(valid_paths)
}

/// Common logic for processing a list of file paths into a queue and executing
fn process_file_list(args: &EncodeCommand, file_queue: Vec<PathBuf>) -> Result<()> {
    if file_queue.is_empty() {
        bail!("No files found");
    }
    if args.output.pipe {
        bail!("--pipe is not supported in batch mode");
    }

    let mut sorted_queue = file_queue;
    sorted_queue.sort_unstable();

    // Build the regex for output naming
    let regex = file_regex(args.input.batch_encoding_options.paired);

    // Pair or pull single files
    let pqueue = if args.input.batch_encoding_options.paired {
        pair_r1_r2_files(&sorted_queue)?
    } else {
        pull_single_files(&sorted_queue)
    };

    // Optionally collate
    let pqueue = if args.input.batch_encoding_options.collate {
        vec![pqueue.into_iter().flatten().collect()]
    } else {
        pqueue
    };

    if pqueue.is_empty() {
        bail!("No files found matching the expected pattern.");
    }

    // A collated group has no natural output name unless it is a single file (or file pair).
    // Check up front so the command fails instead of logging the error from a worker thread.
    let group_size = 1 + usize::from(args.input.batch_encoding_options.paired);
    if args.input.batch_encoding_options.collate
        && args.output.output.is_none()
        && pqueue.iter().any(|group| group.len() > group_size)
    {
        bail!("Output path must be provided when collating multiple files");
    }

    // Log what we found
    if args.input.batch_encoding_options.paired {
        info!("Total file pairs found: {}", pqueue.len());
    } else {
        info!("Total files found: {}", pqueue.len());
    }

    // `-o` names the single output group; with multiple outputs each is auto-named.
    let mut args = args.clone();
    if pqueue.len() > 1 && args.output.output.is_some() {
        warn!("Output path specified but ignored when batch encoding multiple files.");
        args.output.output = None;
    }

    process_queue(&args, pqueue, regex)
}

fn run_manifest(args: &EncodeCommand) -> Result<()> {
    let Some(manifest) = &args.input.manifest else {
        bail!("No manifest file provided");
    };

    let regex = file_regex(args.input.batch_encoding_options.paired);

    let handle = File::open(manifest).map(BufReader::new)?;
    let lines = handle.lines().collect::<Result<Vec<_>, _>>()?;
    let num_lines = lines.len();
    let file_queue = filter_valid_paths(lines.into_iter().map(PathBuf::from), regex)?;
    warn_skipped(num_lines, file_queue.len());

    process_file_list(args, file_queue)
}

fn run_manifest_inline(args: &EncodeCommand) -> Result<()> {
    let regex = file_regex(args.input.batch_encoding_options.paired);

    let file_queue = filter_valid_paths(args.input.input.iter().map(PathBuf::from), regex)?;
    warn_skipped(args.input.num_files(), file_queue.len());

    process_file_list(args, file_queue)
}

/// Explicitly listed inputs that fail the extension (or `_R1/_R2`) filter are dropped.
fn warn_skipped(num_given: usize, num_kept: usize) {
    if num_kept < num_given {
        warn!(
            "Skipping {} input path(s) not matching *.{{fastq,fq,fasta,fa}}[.gz|.zst] (with _R1/_R2 if --paired)",
            num_given - num_kept
        );
    }
}

pub fn run(args: &EncodeCommand) -> Result<()> {
    check_segments_meta(args)?;
    if args.input.manifest.is_some() {
        trace!("launching encode-manifest");
        run_manifest(args)
    } else if args.input.num_files() > 2 && args.input.segments.is_none() {
        trace!("launching inline manifest");
        run_manifest_inline(args)
    } else {
        trace!("launching encode-atomic");
        run_atomic(args).inspect_err(|_| {
            if let Ok(Some(path)) = args.output_path() {
                trace!("Removing partial file: {path}");
                let _ = std::fs::remove_file(path);
            }
        })
    }
}

/// Rejects a `segments` metadata entry that does not name every segment of the records.
fn check_segments_meta(args: &EncodeCommand) -> Result<()> {
    use crate::commands::utils::{parse_segment_names, SEGMENTS_KEY};
    let Some((_, value)) = args.output.metadata.iter().find(|(k, _)| k == SEGMENTS_KEY) else {
        return Ok(());
    };
    let n = match args.input.segments {
        Some(n) => n.into(),
        None if args.input.paired() || args.input.interleaved => 2,
        None => 1,
    };
    if parse_segment_names(value, n).is_none() {
        bail!("--meta {SEGMENTS_KEY}={value} must give {n} unique comma-separated names (one per segment) usable in file names");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use anyhow::Result;
    use clap::Parser;
    use itertools::iproduct;
    use tempfile::NamedTempFile;

    use crate::cli::{BinseqMode, FileFormat};
    use crate::testutils::{count_binseq, write_fastx, Compression, DEFAULT_NUM_RECORDS};

    fn encode(in_path: &std::path::Path, out_path: &std::path::Path) -> Result<()> {
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])?;
        super::run(&cmd)
    }

    #[test]
    fn test_encoding() -> Result<()> {
        for (mode, fmt, comp) in iproduct!(
            BinseqMode::enum_iter(),
            FileFormat::fastx_iter(),
            Compression::all(),
        ) {
            let in_tmp = write_fastx().format(fmt).comp(comp).call()?;
            let out_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), out_tmp.path())?;
            assert_eq!(
                count_binseq(out_tmp.path())?,
                DEFAULT_NUM_RECORDS,
                "record count wrong for {mode:?} {fmt:?} {comp:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_encoding_thread_counts() -> Result<()> {
        for threads in ["0", "1", "4"] {
            let in_tmp = write_fastx().call()?;
            let out_tmp = NamedTempFile::with_suffix(".cbq")?;
            let cmd = crate::cli::EncodeCommand::try_parse_from([
                "encode",
                in_tmp.path().to_str().unwrap(),
                "-o",
                out_tmp.path().to_str().unwrap(),
                "-T",
                threads,
            ])?;
            super::run(&cmd)?;
            assert_eq!(count_binseq(out_tmp.path())?, DEFAULT_NUM_RECORDS);
        }
        Ok(())
    }

    /// Encodes every format/compression with each subset of `flags` and checks the record count.
    fn check_specialization(ext: &str, flags: [&str; 2]) -> Result<()> {
        for (fmt, comp, first, second) in iproduct!(
            FileFormat::fastx_iter(),
            Compression::all(),
            [false, true],
            [false, true],
        ) {
            let in_tmp = write_fastx().format(fmt).comp(comp).call()?;
            let out_tmp = NamedTempFile::with_suffix(ext)?;
            let mut args = vec![
                "encode",
                in_tmp.path().to_str().unwrap(),
                "-o",
                out_tmp.path().to_str().unwrap(),
            ];
            let used: Vec<_> = flags
                .into_iter()
                .zip([first, second])
                .filter_map(|(flag, on)| on.then_some(flag))
                .collect();
            args.extend(&used);
            let cmd = crate::cli::EncodeCommand::try_parse_from(args)?;
            super::run(&cmd)?;
            assert_eq!(
                count_binseq(out_tmp.path())?,
                DEFAULT_NUM_RECORDS,
                "{ext} count wrong: {fmt:?} {comp:?} flags={used:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_vbq_specialization() -> Result<()> {
        check_specialization(".vbq", ["--uncompressed", "--skip-quality"])
    }

    #[test]
    fn test_cbq_specialization() -> Result<()> {
        check_specialization(".cbq", ["--skip-quality", "--skip-headers"])
    }

    #[test]
    fn test_paired_encoding() -> Result<()> {
        for mode in BinseqMode::enum_iter() {
            let r1 = write_fastx().call()?;
            let r2 = write_fastx().call()?;
            let out_tmp = NamedTempFile::with_suffix(mode.extension())?;
            let cmd = crate::cli::EncodeCommand::try_parse_from([
                "encode",
                r1.path().to_str().unwrap(),
                r2.path().to_str().unwrap(),
                "-o",
                out_tmp.path().to_str().unwrap(),
            ])?;
            super::run(&cmd)?;
            assert_eq!(
                count_binseq(out_tmp.path())?,
                DEFAULT_NUM_RECORDS,
                "paired encode count wrong for {mode:?}"
            );
        }
        Ok(())
    }

    /// `--segments 3` writes 3-segment CBQ records that decode back to the inputs and
    /// survive cat/revcomp/qc.
    #[test]
    fn test_three_segment_roundtrip() -> Result<()> {
        let inputs: Vec<_> = (0..3)
            .map(|_| write_fastx().include_n(false).call())
            .collect::<Result<_>>()?;
        let paths: Vec<_> = inputs.iter().map(|f| f.path().to_str().unwrap()).collect();
        let dir = tempfile::tempdir()?;
        let cbq = dir.path().join("x.cbq");
        let cbq_s = cbq.to_str().unwrap();

        let mut args = vec!["encode"];
        args.extend(&paths);
        args.extend([
            "--segments",
            "3",
            "--meta",
            "segments=R1,R2,I1",
            "-o",
            cbq_s,
        ]);
        super::run(&crate::cli::EncodeCommand::try_parse_from(args)?)?;
        assert_eq!(binseq::BinseqReader::new(cbq_s)?.num_segments(), 3);
        assert_eq!(count_binseq(&cbq)?, DEFAULT_NUM_RECORDS);

        // more than one file needs `-o`
        let mut args = vec!["encode"];
        args.extend(&paths);
        args.extend(["--segments", "3"]);
        assert!(crate::cli::EncodeCommand::try_parse_from(args)?
            .output_path()
            .is_err());

        let prefix = dir.path().join("out");
        let prefix = prefix.to_str().unwrap();
        crate::commands::decode::run(&crate::cli::DecodeCommand::try_parse_from([
            "decode", cbq_s, "-p", prefix, "-f", "q",
        ])?)?;
        // `--prefix` names the files after the `segments` metadata entry
        for (name, input) in ["R1", "R2", "I1"].iter().zip(&paths) {
            let out = std::fs::read(format!("{prefix}_{name}.fq"))?;
            assert_eq!(out, std::fs::read(input)?, "segment {name} differs");
        }

        let cat = dir.path().join("cat.cbq");
        crate::commands::cat::run(crate::cli::CatCommand::try_parse_from([
            "cat",
            cbq_s,
            cbq_s,
            "-o",
            cat.to_str().unwrap(),
        ])?)?;
        assert_eq!(binseq::BinseqReader::new(&cat)?.num_segments(), 3);
        assert_eq!(count_binseq(&cat)?, 2 * DEFAULT_NUM_RECORDS);

        let rc = dir.path().join("rc.cbq");
        crate::commands::revcomp::run(&crate::cli::RevcompCommand::try_parse_from([
            "revcomp",
            cbq_s,
            "-o",
            rc.to_str().unwrap(),
        ])?)?;
        assert_eq!(binseq::BinseqReader::new(&rc)?.num_segments(), 3);

        let qc_dir = dir.path().join("qc");
        let qc_dir_s = qc_dir.to_str().unwrap();
        crate::commands::qc::run(&crate::cli::QcCommand::try_parse_from([
            "qc", cbq_s, "-o", qc_dir_s,
        ])?)?;
        assert!(
            qc_dir.join("gc_content_R3.tsv").exists(),
            "qc reports every segment"
        );
        Ok(())
    }

    /// `--meta KEY=VALUE` entries land in the CBQ metadata section, in order.
    #[test]
    fn test_encode_metadata() -> Result<()> {
        let fq = write_fastx().call()?;
        let out = NamedTempFile::with_suffix(".cbq")?;
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            fq.path().to_str().unwrap(),
            "-o",
            out.path().to_str().unwrap(),
            "--meta",
            "sample=S1",
            "--meta",
            "note=a=b",
        ])?;
        super::run(&cmd)?;
        let reader = binseq::BinseqReader::new(out.path().to_str().unwrap())?;
        let meta: Vec<_> = reader.metadata().unwrap().iter().collect();
        assert_eq!(meta, [("sample", "S1"), ("note", "a=b")]);
        assert_eq!(count_binseq(out.path())?, DEFAULT_NUM_RECORDS);

        // BQ/VBQ cannot store metadata
        let vbq = NamedTempFile::with_suffix(".vbq")?;
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            fq.path().to_str().unwrap(),
            "-o",
            vbq.path().to_str().unwrap(),
            "--meta",
            "a=1",
        ])?;
        assert!(super::run(&cmd).is_err());

        // `segments` must name each segment: 3 names for single-segment records fail
        let meta = |value: &str| {
            crate::cli::EncodeCommand::try_parse_from([
                "encode",
                fq.path().to_str().unwrap(),
                "-o",
                out.path().to_str().unwrap(),
                "--meta",
                value,
            ])
        };
        assert!(super::run(&meta("segments=R1,R2,I1")?).is_err());
        super::run(&meta("segments=I1")?)?;
        Ok(())
    }

    /// Writes `n` single-end files (or file pairs) named `sample{i}[_R1|_R2].fq` into `dir`.
    fn write_groups(dir: &std::path::Path, paired: bool, n: usize) -> Result<()> {
        for group in 0..n {
            let names = if paired {
                vec![
                    format!("sample{group}_R1.fq"),
                    format!("sample{group}_R2.fq"),
                ]
            } else {
                vec![format!("sample{group}.fq")]
            };
            for name in names {
                std::fs::copy(write_fastx().call()?.path(), dir.join(name))?;
            }
        }
        Ok(())
    }

    /// Writes `dir/manifest.txt` listing the (earlier) files of `dir`, sorted.
    fn write_manifest(dir: &std::path::Path) -> Result<std::path::PathBuf> {
        let mut paths = std::fs::read_dir(dir)?
            .map(|e| Ok(e?.path().to_string_lossy().into_owned()))
            .collect::<Result<Vec<_>>>()?;
        paths.sort();
        let manifest = dir.join("manifest.txt");
        std::fs::write(&manifest, paths.join("\n"))?;
        Ok(manifest)
    }

    /// Counts `.cbq` files directly inside `dir`.
    fn count_cbq(dir: &std::path::Path) -> Result<usize> {
        Ok(std::fs::read_dir(dir)?
            .filter(|e| {
                e.as_ref()
                    .is_ok_and(|e| e.path().extension().is_some_and(|ext| ext == "cbq"))
            })
            .count())
    }

    /// `-M --collate` without `-o` must refuse to auto-name a group of multiple files
    /// (or file pairs), rather than naming the output after the first file.
    #[test]
    fn test_manifest_collate_requires_output() -> Result<()> {
        for paired in [false, true] {
            let dir = tempfile::tempdir()?;
            write_groups(dir.path(), paired, 2)?;
            let manifest = write_manifest(dir.path())?;

            let mut args = vec!["encode", "-M", manifest.to_str().unwrap(), "--collate"];
            if paired {
                args.push("--paired");
            }
            let cmd = crate::cli::EncodeCommand::try_parse_from(args)?;
            let err = super::run(&cmd).unwrap_err();
            assert!(
                err.to_string()
                    .contains("Output path must be provided when collating multiple files"),
                "unexpected error: paired={paired}: {err}"
            );

            let num_binseq = count_cbq(dir.path())?;
            assert_eq!(num_binseq, 0, "unexpected output written: paired={paired}");
        }
        Ok(())
    }

    /// `-M --collate -o <path>` must honor the output path regardless of how many
    /// files (or file pairs) are found.
    #[test]
    fn test_manifest_collate_respects_output() -> Result<()> {
        for (paired, num_groups) in iproduct!([false, true], [1, 2]) {
            let dir = tempfile::tempdir()?;
            write_groups(dir.path(), paired, num_groups)?;
            let manifest = write_manifest(dir.path())?;

            let out_dir = tempfile::tempdir()?;
            let out_path = out_dir.path().join("collated.cbq");
            let mut args = vec![
                "encode",
                "-M",
                manifest.to_str().unwrap(),
                "--collate",
                "-o",
                out_path.to_str().unwrap(),
            ];
            if paired {
                args.push("--paired");
            }
            let cmd = crate::cli::EncodeCommand::try_parse_from(args)?;
            super::run(&cmd)?;

            assert_eq!(
                count_binseq(&out_path)?,
                DEFAULT_NUM_RECORDS * num_groups,
                "collated count wrong: paired={paired} num_groups={num_groups}"
            );
            let num_binseq = count_cbq(dir.path())?;
            assert_eq!(
                num_binseq, 0,
                "unexpected output written next to inputs: paired={paired} num_groups={num_groups}"
            );
        }
        Ok(())
    }

    /// Batch collation used to force CBQ regardless of the `-o` extension.
    #[test]
    fn test_manifest_collate_respects_output_extension() -> Result<()> {
        let dir = tempfile::tempdir()?;
        write_groups(dir.path(), false, 2)?;
        let manifest = write_manifest(dir.path())?;

        let out_dir = tempfile::tempdir()?;
        let out_path = out_dir.path().join("collated.vbq");
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            "-M",
            manifest.to_str().unwrap(),
            "--collate",
            "-o",
            out_path.to_str().unwrap(),
        ])?;
        super::run(&cmd)?;

        let reader = binseq::BinseqReader::new(out_path.to_str().unwrap())?;
        assert!(matches!(reader, binseq::BinseqReader::Vbq(_)));
        Ok(())
    }

    #[test]
    fn test_pipe_rejected_in_batch_mode() {
        let args =
            crate::cli::EncodeCommand::parse_from(["encode", "a.fq", "b.fq", "c.fq", "--pipe"]);
        assert!(super::run(&args).is_err());
    }

    #[test]
    fn test_failed_atomic_removes_partial_output() {
        let dir = tempfile::tempdir().unwrap();
        let (bad, out) = (dir.path().join("bad.fq"), dir.path().join("o.bq"));
        std::fs::write(&bad, "not fastq\n").unwrap();
        let args = crate::cli::EncodeCommand::parse_from([
            "encode",
            bad.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ]);
        assert!(super::run(&args).is_err());
        assert!(!out.exists());
    }
}
