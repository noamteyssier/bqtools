use std::collections::{BTreeMap, BTreeSet};

use anyhow::{bail, Result};
use binseq::{
    bq, cbq,
    vbq::{self, BlockIndex},
    BinseqReader,
};
use log::warn;
use serde::Serialize;
use thousands::Separable;

use crate::cli::{InfoCommand, InfoView};

#[derive(Serialize)]
struct BqInfo {
    path: String,
    format: &'static str,
    version: u8,
    bitsize: u8,
    paired: bool,
    flags: bool,
    sequence_length: u32,
    extended_length: Option<u32>,
    num_records: usize,
}
impl BqInfo {
    fn new(path: String, reader: &bq::MmapReader, num_records: usize) -> Self {
        let header = reader.header();
        let paired = header.xlen > 0;
        Self {
            path,
            format: "BQ",
            version: header.format,
            bitsize: header.bits.into(),
            paired,
            flags: header.flags,
            sequence_length: header.slen,
            extended_length: paired.then_some(header.xlen),
            num_records,
        }
    }

    fn tabular(&self) {
        println!("Path                : {}", self.path);
        println!("Format              : {}", self.format);
        println!("Version             : {}", self.version);
        println!("Bitsize             : {}", self.bitsize);
        println!("Paired              : {}", self.paired);
        println!("Flags               : {}", self.flags);
        println!("Sequence Length     : {}", self.sequence_length);
        if let Some(extended_length) = self.extended_length {
            println!("Extended Length     : {extended_length}");
        }
        println!(
            "Number of records   : {}",
            self.num_records.separate_with_underscores()
        );
    }
}

#[derive(Serialize)]
#[allow(clippy::struct_excessive_bools)]
struct VbqInfo {
    path: String,
    format: &'static str,
    version: u8,
    bitsize: u8,
    paired: bool,
    quality: bool,
    headers: bool,
    flags: bool,
    block_size: u64,
    n_blocks: usize,
    num_records: usize,
    #[serde(skip)]
    block_index: BlockIndex,
}

impl VbqInfo {
    fn new(path: String, reader: &vbq::MmapReader, num_records: usize) -> Result<Self> {
        let header = reader.header();
        let index = reader.load_index()?;
        Ok(Self {
            path,
            format: "VBQ",
            version: header.format,
            bitsize: header.bits.into(),
            paired: header.paired,
            quality: header.qual,
            headers: header.headers,
            flags: header.flags,
            block_size: header.block,
            n_blocks: index.n_blocks(),
            num_records,
            block_index: index,
        })
    }

    fn tabular(&self) {
        section("             File              ");
        println!("Path                : {}", self.path);
        println!("Format              : {}", self.format);
        println!("Version             : {}", self.version);
        section("           Metadata            ");
        println!("Bits per Nucleotide : {}", self.bitsize);
        println!("Paired              : {}", self.paired);
        println!("Quality             : {}", self.quality);
        println!("Headers             : {}", self.headers);
        println!("Flags               : {}", self.flags);
        section("          Compression          ");
        println!(
            "Virtual Block Size  : {}",
            pprint_block_size(self.block_size as f64)
        );
        section("            Data               ");
        println!("Number of blocks    : {}", self.n_blocks);
        println!(
            "Number of records   : {}",
            self.num_records.separate_with_underscores()
        );
    }

    fn print_index(&self) {
        self.block_index.pprint();
    }
}

#[derive(Serialize)]
#[allow(clippy::struct_excessive_bools)]
struct CbqInfo {
    path: String,
    format: &'static str,
    version: u8,
    writer: Option<String>,
    segments: usize,
    quality: bool,
    headers: bool,
    flags: bool,
    block_size: u64,
    mean_block_size: f64,
    num_blocks: usize,
    num_records: usize,
    file_size: u64,
    /// Stored size and ratio of each attribute's columns, summed over blocks
    columns: Vec<ColumnStats>,
    /// Column bytes not attributed to a known attribute (v1 header lengths, unknown attributes)
    other_bytes: u64,
    /// File header, block headers and index
    overhead_bytes: u64,
    /// Attribute ids written by a newer binseq and skipped by this one
    unknown_attributes: Vec<u8>,
    /// Key-value metadata section (v2 files), in file order
    metadata: Vec<(String, String)>,
    #[serde(skip)]
    index: cbq::Index,
}

#[derive(Serialize, Default)]
struct ColumnStats {
    attribute: &'static str,
    /// Number of blocks per codec label, e.g. `zstd(3)` or `phrase`
    codecs: BTreeMap<String, usize>,
    stored_bytes: u64,
    /// `None` when not recorded (headers of version 1 files)
    raw_bytes: Option<u64>,
    ratio: Option<f64>,
    fraction_of_file: f64,
}

/// Codec of `col` as shown to users; zstd columns carry their level.
fn codec_label(col: &cbq::Column, block_version: u8, v1_level: Option<i32>) -> String {
    match col.codec() {
        Ok(cbq::Codec::Zstd) => {
            let level = if block_version == 1 {
                v1_level.unwrap_or_default()
            } else {
                col.codec_param()
            };
            format!("zstd({level})")
        }
        Ok(codec) => codec.to_string(),
        Err(id) => format!("codec#{id}"),
    }
}

fn ratio(raw: u64, stored: u64) -> Option<f64> {
    (raw > 0 && stored > 0).then(|| raw as f64 / stored as f64)
}

impl CbqInfo {
    fn new(path: String, reader: &cbq::MmapReader, num_records: usize) -> Result<Self> {
        let header = reader.header();
        let index = reader.index().to_owned();
        let file_size = std::fs::metadata(&path)?.len();

        let mut stats: Vec<ColumnStats> = cbq::Attribute::ALL
            .iter()
            .map(|a| ColumnStats {
                attribute: a.name(),
                raw_bytes: Some(0),
                ..Default::default()
            })
            .collect();
        let (mut data_bytes, mut other_bytes) = (0u64, 0u64);
        let mut unknown_attributes = BTreeSet::new();
        for block in reader.iter_block_headers() {
            let block = block?;
            let mut column_bytes = 0;
            for (attribute, col) in block.columns() {
                let s = &mut stats[attribute as usize];
                let label = codec_label(col, block.version(), header.v1_compression_level());
                *s.codecs.entry(label).or_default() += 1;
                s.stored_bytes += col.z_len;
                // v1 blocks do not record the decoded size of the headers column
                s.raw_bytes = s
                    .raw_bytes
                    .filter(|_| block.version() > 1 || attribute != cbq::Attribute::Headers)
                    .map(|r| r + col.raw_len);
                column_bytes += col.z_len;
            }
            data_bytes += block.block_len() as u64;
            other_bytes += block.block_len() as u64 - column_bytes;
            unknown_attributes.extend(block.unknown_attributes());
        }
        stats.retain(|s| !s.codecs.is_empty());
        for s in &mut stats {
            s.ratio = s.raw_bytes.and_then(|raw| ratio(raw, s.stored_bytes));
            s.fraction_of_file = s.stored_bytes as f64 / file_size as f64;
        }
        Ok(Self {
            path,
            format: "CBQ",
            version: header.version,
            writer: header.writer().map(str::to_string),
            segments: header.num_segments(),
            quality: header.has_qualities(),
            headers: header.has_headers(),
            flags: header.has_flags(),
            block_size: header.block_size,
            mean_block_size: index.average_block_size(),
            num_blocks: index.num_blocks(),
            num_records,
            file_size,
            columns: stats,
            other_bytes,
            overhead_bytes: file_size.saturating_sub(data_bytes),
            unknown_attributes: unknown_attributes.into_iter().collect(),
            metadata: reader
                .metadata()
                .iter()
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect(),
            index,
        })
    }

    fn tabular(&self) {
        section("             File              ");
        println!("Path                : {}", self.path);
        println!("Format              : {}", self.format);
        println!("Version             : {}", self.version);
        println!(
            "Writer              : {}",
            self.writer.as_deref().unwrap_or("unknown")
        );
        println!(
            "File Size           : {}",
            pprint_block_size(self.file_size as f64)
        );
        section("            Layout             ");
        println!("Segments            : {}", self.segments);
        println!("Quality             : {}", self.quality);
        println!("Headers             : {}", self.headers);
        println!("Flags               : {}", self.flags);
        if !self.metadata.is_empty() {
            section("           Metadata            ");
            for (key, value) in &self.metadata {
                println!("{key:<20}: {value}");
            }
        }
        section("          Compression          ");
        println!(
            "Virtual Block Size  : {}",
            pprint_block_size(self.block_size as f64)
        );
        println!(
            "Mean Block Size     : {}",
            pprint_block_size(self.mean_block_size)
        );
        section("            Data               ");
        println!("Number of blocks    : {}", self.num_blocks);
        println!(
            "Number of records   : {}",
            self.num_records.separate_with_underscores()
        );
        if !self.unknown_attributes.is_empty() {
            warn!(
                "{}: skipped unknown attribute ids {:?} (written by a newer binseq)",
                self.path, self.unknown_attributes
            );
        }
        section("          Composition          ");
        println!(
            "{:<10} {:<22} {:>10} {:>10} {:>8} {:>8}",
            "Attribute", "Codec(s)", "Stored", "Raw", "Ratio", "% File"
        );
        let pct = |bytes: u64| 100.0 * bytes as f64 / self.file_size as f64;
        for c in &self.columns {
            println!(
                "{:<10} {:<22} {:>10} {:>10} {:>8} {:>7.1}%",
                c.attribute,
                codec_summary(&c.codecs),
                pprint_bytes(c.stored_bytes),
                c.raw_bytes.map_or("n/a".into(), pprint_bytes),
                c.ratio.map_or("n/a".into(), |r| format!("{r:.2}x")),
                pct(c.stored_bytes),
            );
        }
        if self.other_bytes > 0 {
            println!(
                "{:<33} {:>10} {:>10} {:>8} {:>7.1}%",
                "other (v1 header lengths, unknown)",
                pprint_bytes(self.other_bytes),
                "",
                "",
                pct(self.other_bytes)
            );
        }
        println!(
            "{:<33} {:>10} {:>10} {:>8} {:>7.1}%",
            "overhead",
            pprint_bytes(self.overhead_bytes),
            "",
            "",
            pct(self.overhead_bytes)
        );
    }

    fn print_index(&self) {
        self.index.pprint();
    }
}

/// `zstd(3)` for one codec; `zstd(3):98%,stored:2%` (share of blocks) for several.
fn codec_summary(codecs: &BTreeMap<String, usize>) -> String {
    if codecs.len() == 1 {
        return codecs.keys().next().cloned().unwrap_or_default();
    }
    let total: usize = codecs.values().sum();
    codecs
        .iter()
        .map(|(c, n)| format!("{c}:{:.0}%", 100.0 * *n as f64 / total as f64))
        .collect::<Vec<_>>()
        .join(",")
}

/// One table per block: its columns with codec, sizes and ratio.
fn print_block_headers(reader: &cbq::MmapReader) -> Result<()> {
    let v1_level = reader.header().v1_compression_level();
    for (i, block) in reader.iter_block_headers().enumerate() {
        let block = block?;
        println!(
            "block {i}: version={} records={} sequences={} header={}B data={}B",
            block.version(),
            block.num_records,
            block.num_sequences,
            block.encoded_len(),
            block.block_len()
        );
        for (attribute, col) in block.columns() {
            let raw = (block.version() > 1 || attribute != cbq::Attribute::Headers)
                .then_some(col.raw_len);
            println!(
                "  {:<10} {:<10} {:>12} {:>12} {:>8}",
                attribute.name(),
                codec_label(col, block.version(), v1_level),
                col.z_len,
                raw.map_or("n/a".into(), |r| r.to_string()),
                raw.and_then(|r| ratio(r, col.z_len))
                    .map_or("n/a".into(), |r| format!("{r:.2}x")),
            );
        }
        for id in block.unknown_attributes() {
            println!("  attribute#{id} (unknown, skipped)");
        }
    }
    Ok(())
}

#[derive(Serialize)]
#[serde(untagged)]
enum BinseqInfo {
    Bq(BqInfo),
    Vbq(VbqInfo),
    Cbq(CbqInfo),
}
impl BinseqInfo {
    pub fn from_path(path: &str) -> Result<Self> {
        let reader = BinseqReader::new(path)?;
        let num_records = reader.num_records()?.unwrap_or_default(); // files always know it
        match reader {
            BinseqReader::Bq(bq_reader) => Ok(BinseqInfo::Bq(BqInfo::new(
                path.to_string(),
                &bq_reader,
                num_records,
            ))),
            BinseqReader::Vbq(vbq_reader) => Ok(BinseqInfo::Vbq(VbqInfo::new(
                path.to_string(),
                &vbq_reader,
                num_records,
            )?)),
            BinseqReader::Cbq(cbq_reader) => Ok(BinseqInfo::Cbq(CbqInfo::new(
                path.to_string(),
                &cbq_reader,
                num_records,
            )?)),
            _ => unimplemented!("Unrecognized reader type"),
        }
    }
    pub fn tabular(&self) {
        match self {
            BinseqInfo::Bq(bq) => bq.tabular(),
            BinseqInfo::Vbq(vbq) => vbq.tabular(),
            BinseqInfo::Cbq(cbq) => cbq.tabular(),
        }
    }

    pub fn print_index(&self) {
        match self {
            BinseqInfo::Bq(bq) => {
                warn!("No index to print for BQ path: {}", bq.path);
            }
            BinseqInfo::Vbq(vbq) => vbq.print_index(),
            BinseqInfo::Cbq(cbq) => cbq.print_index(),
        }
    }
}

fn section(title: &str) {
    println!("-------------------------------");
    println!("{title}");
    println!("-------------------------------");
}

fn pprint_bytes(bytes: u64) -> String {
    pprint_block_size(bytes as f64)
}

fn pprint_block_size(block_size: f64) -> String {
    const KB: f64 = 1024.0;
    const MB: f64 = KB * KB;
    const GB: f64 = MB * KB;

    if block_size < KB {
        format!("{block_size} bytes")
    } else if block_size < MB {
        format!("{:.2} KB", block_size / KB)
    } else if block_size < GB {
        format!("{:.2} MB", block_size / MB)
    } else {
        format!("{:.2} GB", block_size / GB)
    }
}

pub fn run(args: &InfoCommand) -> Result<()> {
    // case for just CBQ with block headers
    if args.opts.view == InfoView::Blocks {
        let mut num_ok = 0;
        for path in &args.input {
            // dispatch on detected format: the CBQ reader panics on other formats
            let reader = match BinseqReader::new(path.as_str()) {
                Ok(BinseqReader::Cbq(reader)) => reader,
                Ok(_) => {
                    warn!("Skipping non-CBQ path: {path}");
                    continue;
                }
                Err(e) => {
                    warn!("Unable to read path as CBQ: {path} - {e}");
                    continue;
                }
            };
            num_ok += 1;
            if let Err(e) = print_block_headers(&reader) {
                warn!("Unable to read block headers: {path} - {e}");
            }
        }
        if num_ok == 0 {
            bail!("No input could be read as CBQ");
        }
        return Ok(());
    }

    // record counts only: skip building the full info (index loading)
    if args.opts.view == InfoView::Num {
        let mut num_ok = 0;
        for path in &args.input {
            match BinseqReader::new(path.as_str()).and_then(|r| r.num_records()) {
                Ok(Some(n)) => {
                    num_ok += 1;
                    println!("{n}\t{path}");
                }
                Ok(None) => unreachable!("a file always knows its record count"),
                Err(e) => warn!("Unable to read path: {path} - {e}"),
            }
        }
        if num_ok == 0 {
            bail!("No input could be read as a BINSEQ file");
        }
        return Ok(());
    }

    if args.opts.view == InfoView::Meta {
        let mut num_ok = 0;
        let prefix = args.input.len() > 1;
        for path in &args.input {
            match BinseqReader::new(path.as_str()) {
                Ok(reader) => {
                    num_ok += 1;
                    for (key, value) in crate::commands::utils::reader_metadata(&reader) {
                        if prefix {
                            print!("{path}\t");
                        }
                        println!("{key}={value}");
                    }
                }
                Err(e) => warn!("Unable to read path: {path} - {e}"),
            }
        }
        if num_ok == 0 {
            bail!("No input could be read as a BINSEQ file");
        }
        return Ok(());
    }

    // all other cases
    let all_info: Vec<BinseqInfo> = args
        .input
        .iter()
        .filter_map(|path| match BinseqInfo::from_path(path.as_str()) {
            Ok(info) => Some(info),
            Err(e) => {
                warn!("Unable to read path: {path} - {e}");
                None
            }
        })
        .collect();
    if all_info.is_empty() {
        bail!("No input could be read as a BINSEQ file");
    }
    match args.opts.view {
        InfoView::Json => println!("{}", serde_json::to_string_pretty(&all_info)?),
        InfoView::Index => all_info.iter().for_each(BinseqInfo::print_index),
        _ => all_info.iter().for_each(BinseqInfo::tabular),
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
    use crate::testutils::{write_fastx, Compression, DEFAULT_NUM_RECORDS};

    fn encode(in_path: &std::path::Path, out_path: &std::path::Path) -> Result<()> {
        let cmd = crate::cli::EncodeCommand::try_parse_from([
            "encode",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])?;
        crate::commands::encode::run(&cmd)
    }

    /// `BinseqInfo::from_path` must parse the file without error and report the correct record count.
    #[test]
    fn test_info_record_count() -> Result<()> {
        for (mode, fmt, comp) in iproduct!(
            BinseqMode::enum_iter(),
            FileFormat::fastx_iter(),
            Compression::all(),
        ) {
            let in_tmp = write_fastx().format(fmt).comp(comp).call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            let info = super::BinseqInfo::from_path(bq_tmp.path().to_str().unwrap())?;
            let info_count = match &info {
                super::BinseqInfo::Bq(b) => b.num_records,
                super::BinseqInfo::Vbq(v) => v.num_records,
                super::BinseqInfo::Cbq(c) => c.num_records,
            };

            assert_eq!(
                info_count, DEFAULT_NUM_RECORDS,
                "info record count wrong for {mode:?} {fmt:?} {comp:?}"
            );
        }
        Ok(())
    }

    fn cbq_info(flags: &[&str]) -> Result<super::CbqInfo> {
        let in_tmp = write_fastx().nrec(5000).call()?;
        let out = NamedTempFile::with_suffix(".cbq")?;
        let mut argv = vec!["encode", in_tmp.path().to_str().unwrap()];
        argv.extend_from_slice(flags);
        argv.extend_from_slice(&["-o", out.path().to_str().unwrap()]);
        crate::commands::encode::run(&crate::cli::EncodeCommand::try_parse_from(argv)?)?;
        match super::BinseqInfo::from_path(out.path().to_str().unwrap())? {
            super::BinseqInfo::Cbq(info) => Ok(info),
            _ => unreachable!(),
        }
    }

    fn codecs<'a>(info: &'a super::CbqInfo, attribute: &str) -> Vec<&'a str> {
        let col = info
            .columns
            .iter()
            .find(|c| c.attribute == attribute)
            .unwrap();
        col.codecs.keys().map(String::as_str).collect()
    }

    /// The composition table accounts for every byte of the file.
    #[test]
    fn test_cbq_composition_sums_to_file_size() -> Result<()> {
        let info = cbq_info(&[])?;
        let stored: u64 = info.columns.iter().map(|c| c.stored_bytes).sum();
        assert_eq!(
            stored + info.other_bytes + info.overhead_bytes,
            info.file_size
        );
        assert_eq!(
            info.other_bytes, 0,
            "v2 files have no unattributed column bytes"
        );
        assert!(info.columns.iter().all(|c| c.ratio.is_some()));
        let names: Vec<_> = info.columns.iter().map(|c| c.attribute).collect();
        assert!(names.contains(&"quality") && names.contains(&"headers"));
        Ok(())
    }

    /// Codec flags reach every block, across threads and many small blocks.
    #[test]
    fn test_cbq_codec_flags() -> Result<()> {
        let base = ["-T", "4", "-B", "4K"];
        let info = cbq_info(
            &[
                &base[..],
                &["--header-codec", "nametok", "--quality-codec", "zstd"],
            ]
            .concat(),
        )?;
        assert_eq!(codecs(&info, "headers"), ["name_tok"]);
        assert_eq!(codecs(&info, "quality"), ["zstd(3)"]);

        let info = cbq_info(&[&base[..], &["--quality-codec", "phrase", "-l", "5"]].concat())?;
        assert_eq!(codecs(&info, "quality"), ["phrase"]);
        assert_eq!(codecs(&info, "headers"), ["zstd(5)"]);

        // auto is settled once, so all blocks agree
        let info = cbq_info(&base)?;
        assert_eq!(codecs(&info, "quality").len(), 1);
        Ok(())
    }

    /// `info::run` must not error for any mode or output option.
    #[test]
    fn test_info_run_all_modes() -> Result<()> {
        for mode in BinseqMode::enum_iter() {
            let in_tmp = write_fastx().call()?;
            let bq_tmp = NamedTempFile::with_suffix(mode.extension())?;
            encode(in_tmp.path(), bq_tmp.path())?;

            for flags in [
                &[][..],
                &["--view", "num"],
                &["--view", "json"],
                &["--view", "meta"],
                &["--view", "index"],
                &["--view", "blocks"],
            ] {
                // blocks only succeeds on CBQ; other formats must error, not panic
                if flags == ["--view", "blocks"] && !matches!(mode, BinseqMode::Cbq) {
                    let cmd = crate::cli::InfoCommand::try_parse_from([
                        "info",
                        "--view",
                        "blocks",
                        bq_tmp.path().to_str().unwrap(),
                    ])?;
                    assert!(super::run(&cmd).is_err());
                    continue;
                }
                let mut args = vec!["info"];
                args.extend_from_slice(flags);
                args.push(bq_tmp.path().to_str().unwrap());
                let cmd = crate::cli::InfoCommand::try_parse_from(args)?;
                super::run(&cmd).map_err(|e| {
                    anyhow::anyhow!("info failed for {mode:?} flags={flags:?}: {e}")
                })?;
            }
        }
        Ok(())
    }
}
