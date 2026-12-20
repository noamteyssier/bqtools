use std::sync::Arc;
use std::{
    collections::{BTreeSet, HashSet},
    fs::File,
    io::{self, Seek, SeekFrom, Write},
};

use anyhow::{anyhow, bail, Result};
use binseq::{bq, vbq, BinseqReader, BinseqWriter, BinseqWriterBuilder, ParallelReader};
use log::warn;

use crate::{
    cli::{BinseqMode, CatCommand},
    commands::{
        encode::processor::Encoder,
        utils::{
            cbq_builder, kept_names, kept_segments, reader_metadata, record_fields, segment_labels,
            settle_from_file, warn_deprecated_write, SAM_HEADER_KEY,
        },
    },
};

/// Returns the header of the first file, bailing if any other file differs.
fn same_header<H: PartialEq>(paths: &[String], get: impl Fn(&str) -> Result<H>) -> Result<H> {
    let mut it = paths.iter();
    let first = get(it.next().ok_or_else(|| anyhow!("No input files."))?)?;
    for path in it {
        if get(path)? != first {
            bail!("Inconsistent header found for path: {path}");
        }
    }
    Ok(first)
}

/// Merges the SAM header lines of several inputs: the first's, then those each other input
/// adds. When two lines of a type share an `ID`, or two inputs have different `@HD` lines,
/// the first is kept, with a warning.
fn merge_sam_headers<'a>(headers: impl Iterator<Item = &'a str>) -> String {
    let (mut seen, mut ids) = (HashSet::new(), HashSet::new());
    let (mut merged, mut dropped) = (Vec::new(), BTreeSet::new());
    for header in headers {
        // compare with earlier inputs only: an input may repeat a comment
        let new: Vec<_> = header.lines().filter(|l| !seen.contains(l)).collect();
        for line in new {
            seen.insert(line);
            let mut fields = line.split('\t');
            let kind = fields.next().filter(|k| *k != "@CO");
            let id = match kind {
                Some("@HD") => Some(("@HD", "")), // one per header
                kind => kind.zip(fields.find(|f| f.starts_with("ID:"))),
            };
            match id.filter(|id| !ids.insert(*id)) {
                Some((kind, id)) => _ = dropped.insert(format!("{kind} {id}").trim().to_string()),
                None => merged.push(line),
            }
        }
    }
    if !dropped.is_empty() {
        let dropped: Vec<_> = dropped.into_iter().collect();
        warn!(
            "Inputs differ on SAM header lines {}; kept the first of each",
            dropped.join(", ")
        );
    }
    // `@HD` comes first, even when the first input has none
    merged.sort_by_key(|l| !l.starts_with("@HD\t"));
    merged.join("\n")
}

/// The metadata entries every input stores with the same value, in the first input's
/// order; warns once about each entry dropped. SAM headers are merged instead.
fn shared_metadata(readers: &[BinseqReader]) -> Vec<(String, String)> {
    let mut all: Vec<_> = readers.iter().map(reader_metadata).collect();
    let is_header = |entry: &&(String, String)| entry.0 == SAM_HEADER_KEY;
    let headers: Vec<_> = all.iter().flatten().filter(is_header).collect();
    if !headers.is_empty() {
        let merged = merge_sam_headers(headers.iter().map(|(_, v)| v.as_str()));
        for entries in &mut all {
            match entries.iter_mut().find(|(k, _)| k == SAM_HEADER_KEY) {
                Some(entry) => entry.1.clone_from(&merged),
                None => entries.push((SAM_HEADER_KEY.to_string(), merged.clone())),
            }
        }
    }
    let mut seen = HashSet::new();
    let (shared, dropped): (Vec<_>, Vec<_>) = all
        .iter()
        .flatten()
        .filter(|entry| seen.insert(*entry))
        .cloned()
        .partition(|entry| all.iter().all(|m| m.contains(entry)));
    for (key, value) in dropped {
        warn!("Dropping `{key}={value}` metadata: not stored alike by every input");
    }
    shared
}

fn input_mode(reader: &BinseqReader) -> BinseqMode {
    match reader {
        BinseqReader::Bq(_) => BinseqMode::Bq,
        BinseqReader::Vbq(_) => BinseqMode::Vbq,
        _ => BinseqMode::Cbq,
    }
}

fn run_bq(args: CatCommand) -> Result<()> {
    let header = same_header(&args.input.input, |p| Ok(bq::MmapReader::new(p)?.header()))?;
    let mut out_handle = args.output.as_writer()?;
    warn_deprecated_write(BinseqMode::Bq);

    header.write_bytes(&mut out_handle)?;
    for path in args.input.input {
        let mut file = File::open(path)?;
        file.seek(SeekFrom::Start(bq::SIZE_HEADER as u64))?;
        io::copy(&mut file, &mut out_handle)?;
    }
    out_handle.flush()?;

    Ok(())
}

fn run_cat(
    args: CatCommand,
    writer: BinseqWriter<Box<dyn Write + Send>>,
    keep: Option<Arc<[usize]>>,
) -> Result<()> {
    let mut processor = Encoder::new(writer)?.keep(keep);
    for path in args.input.input {
        let reader = BinseqReader::new(&path)?;
        reader.process_parallel(processor.clone(), args.output.threads())?;
    }
    processor.finish()?;
    Ok(())
}

pub fn run(args: CatCommand) -> Result<()> {
    let paths = &args.input.input;
    let readers = paths
        .iter()
        .map(BinseqReader::new)
        .collect::<binseq::Result<Vec<_>>>()?;
    let first = readers.first().ok_or_else(|| anyhow!("No input files."))?;
    let mode = args.output.mode();
    if mode != BinseqMode::Cbq && readers.iter().any(|r| input_mode(r) != mode) {
        bail!(
            "writing {} needs every input to be {}; write CBQ instead (e.g. `-o out.cbq`)",
            mode.name(),
            mode.name()
        );
    }
    let labels = segment_labels(first);
    let keep = kept_segments(&args.output.seg.mask(&labels)?);
    if keep.is_some() && mode != BinseqMode::Cbq {
        bail!("`--seg` needs cbq output (e.g. `-o out.cbq`)");
    }
    let kept = keep.as_ref().map_or(first.num_segments(), |k| k.len());
    args.output.meta.check(Some(mode), kept)?;
    match mode {
        // bq inputs are byte-copied, in order
        BinseqMode::Bq => run_bq(args),
        BinseqMode::Vbq => {
            let out = args.output.as_writer()?;
            let header = same_header(paths, |p| Ok(vbq::MmapReader::new(p)?.header()))?;
            // VBQ writing is deprecated in binseq 0.12 but VBQ cat stays supported
            warn_deprecated_write(BinseqMode::Vbq);
            #[allow(deprecated)]
            let writer = BinseqWriterBuilder::from_vbq_header(header).build(out)?;
            run_cat(args, writer, None)
        }
        BinseqMode::Cbq => {
            // records are re-encoded, so only the segment count must agree; a field
            // (qualities, headers, flags) is kept if every input stores it
            let n = first.num_segments();
            if let Some((path, r)) = paths
                .iter()
                .zip(&readers)
                .find(|(_, r)| r.num_segments() != n)
            {
                bail!(
                    "{path} has {} segment(s) per record but {} has {n}",
                    r.num_segments(),
                    paths[0]
                );
            }
            let mut fields = record_fields(first);
            for reader in &readers[1..] {
                for (kept, has) in fields.iter_mut().zip(record_fields(reader)) {
                    *kept &= has;
                }
            }
            if fields != record_fields(first) {
                warn!("Not every input stores qualities, headers and flags alike; the output keeps only those all inputs store");
            }
            let shared = kept_names(shared_metadata(&readers), &labels, keep.as_deref());
            let metadata = args.output.meta.apply(shared);
            let out = args.output.as_writer()?;
            let builder = cbq_builder(first, fields, &metadata, keep.as_deref());
            let builder = settle_from_file(builder, &paths[0], keep.as_deref())?;
            run_cat(args, builder.build(out)?, keep)
        }
    }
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
        crate::commands::encode::run(&cmd)
    }

    fn cat(in_paths: &[&std::path::Path], out_path: &std::path::Path) -> Result<()> {
        let mut args = vec!["cat".to_string()];
        for p in in_paths {
            args.push(p.to_str().unwrap().to_string());
        }
        args.extend(["-o".to_string(), out_path.to_str().unwrap().to_string()]);
        let cmd = crate::cli::CatCommand::try_parse_from(args)?;
        super::run(cmd)
    }

    /// Concatenating two N-record files must produce 2*N records.
    #[test]
    fn test_cat_two_files() -> Result<()> {
        for (mode, fmt) in iproduct!(BinseqMode::enum_iter(), FileFormat::fastx_iter()) {
            let in1 = write_fastx().format(fmt).call()?;
            let in2 = write_fastx().format(fmt).call()?;
            let bq1 = NamedTempFile::with_suffix(mode.extension())?;
            let bq2 = NamedTempFile::with_suffix(mode.extension())?;
            encode(in1.path(), bq1.path())?;
            encode(in2.path(), bq2.path())?;

            let out = NamedTempFile::with_suffix(mode.extension())?;
            cat(&[bq1.path(), bq2.path()], out.path())?;

            assert_eq!(
                count_binseq(out.path())?,
                DEFAULT_NUM_RECORDS * 2,
                "cat 2-file count wrong for {mode:?} {fmt:?}"
            );
        }
        Ok(())
    }

    /// Inputs of every mode concatenate into cbq; bq/vbq output needs inputs of that mode.
    #[test]
    fn test_cat_mixed_modes() -> Result<()> {
        let fastq = write_fastx().call()?;
        let inputs = BinseqMode::enum_iter()
            .map(|mode| {
                let tmp = NamedTempFile::with_suffix(mode.extension())?;
                encode(fastq.path(), tmp.path())?;
                Ok(tmp)
            })
            .collect::<Result<Vec<_>>>()?;
        let paths: Vec<_> = inputs.iter().map(NamedTempFile::path).collect();

        let out = NamedTempFile::with_suffix(".out")?; // no BINSEQ extension: cbq
        cat(&paths, out.path())?;
        assert!(matches!(
            binseq::BinseqReader::new(out.path())?,
            binseq::BinseqReader::Cbq(_)
        ));
        assert_eq!(count_binseq(out.path())?, DEFAULT_NUM_RECORDS * 3);

        let vbq = NamedTempFile::with_suffix(".vbq")?;
        assert!(cat(&paths, vbq.path()).is_err());
        Ok(())
    }

    #[test]
    fn test_cat_three_files() -> Result<()> {
        for mode in BinseqMode::enum_iter() {
            let parts: Vec<_> = (0..3)
                .map(|_| {
                    let in_tmp = write_fastx().call()?;
                    let bq = NamedTempFile::with_suffix(mode.extension())?;
                    encode(in_tmp.path(), bq.path())?;
                    Ok::<_, anyhow::Error>((in_tmp, bq))
                })
                .collect::<Result<_>>()?;

            let bq_paths: Vec<_> = parts.iter().map(|(_, bq)| bq.path()).collect();
            let out = NamedTempFile::with_suffix(mode.extension())?;
            cat(&bq_paths, out.path())?;

            assert_eq!(
                count_binseq(out.path())?,
                DEFAULT_NUM_RECORDS * 3,
                "cat 3-file count wrong for {mode:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_cat_compressed_inputs() -> Result<()> {
        for (mode, comp) in iproduct!(BinseqMode::enum_iter(), Compression::all()) {
            let in1 = write_fastx().comp(comp).call()?;
            let in2 = write_fastx().comp(comp).call()?;
            let bq1 = NamedTempFile::with_suffix(mode.extension())?;
            let bq2 = NamedTempFile::with_suffix(mode.extension())?;
            encode(in1.path(), bq1.path())?;
            encode(in2.path(), bq2.path())?;

            let out = NamedTempFile::with_suffix(mode.extension())?;
            cat(&[bq1.path(), bq2.path()], out.path())?;

            assert_eq!(
                count_binseq(out.path())?,
                DEFAULT_NUM_RECORDS * 2,
                "cat compressed count wrong for {mode:?} {comp:?}"
            );
        }
        Ok(())
    }

    /// cat keeps the metadata entries every input stores alike, in order.
    #[test]
    fn test_cat_shared_metadata() -> Result<()> {
        let encode_meta = |meta: &[&str]| -> Result<NamedTempFile> {
            let fq = write_fastx().call()?;
            let out = NamedTempFile::with_suffix(".cbq")?;
            let mut argv = vec!["encode", fq.path().to_str().unwrap()];
            argv.extend(["-o", out.path().to_str().unwrap()]);
            for m in meta {
                argv.extend(["--meta", m]);
            }
            crate::commands::encode::run(&crate::cli::EncodeCommand::try_parse_from(argv)?)?;
            Ok(out)
        };
        let a = encode_meta(&["segments=X", "sample=S1", "run=7"])?;
        let b = encode_meta(&["run=7", "sample=S2", "segments=X", "lane=1"])?;
        let out = NamedTempFile::with_suffix(".cbq")?;
        cat(&[a.path(), b.path()], out.path())?;
        let reader = binseq::BinseqReader::new(out.path().to_str().unwrap())?;
        let meta: Vec<_> = reader.metadata().unwrap().iter().collect();
        assert_eq!(meta, [("segments", "X"), ("run", "7")]);
        Ok(())
    }
}
