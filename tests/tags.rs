//! Commands that rewrite cbq keep each record's tags, and `verify` checks them.

use std::{collections::BTreeMap, fs::File, process::Command};

use binseq::{
    write::Format, BinseqReader, BinseqRecord, BinseqWriterBuilder, ParallelProcessor,
    ParallelReader, SequencingRecord, SequencingSegment, TagBuf,
};
use std::sync::{Arc, Mutex};
use tempfile::TempDir;

/// Each record's tag bytes by its first header.
type TagMap = BTreeMap<Vec<u8>, Vec<u8>>;

#[derive(Clone, Default)]
struct Collect(Arc<Mutex<TagMap>>);
impl ParallelProcessor for Collect {
    fn process_record<R: BinseqRecord>(&mut self, r: R) -> binseq::Result<()> {
        let (name, tags) = (r.seg_header(0).to_vec(), r.tags().as_bytes().to_vec());
        self.0.lock().unwrap().insert(name, tags);
        Ok(())
    }
}

fn read_tags(path: &str) -> TagMap {
    let tags = Collect::default();
    let reader = BinseqReader::new(path).unwrap();
    reader.process_parallel(tags.clone(), 1).unwrap();
    let map = tags.0.lock().unwrap().clone();
    map
}

/// Writes 5000 paired records (more than the codec sample), named from `first`; every
/// third one has no tags. `None` writes no tags at all.
fn write_cbq(path: &str, first: usize, barcode: Option<&[u8]>) {
    let mut w = BinseqWriterBuilder::new(Format::Cbq)
        .segments(2)
        .quality(true)
        .headers(true)
        .build(File::create(path).unwrap())
        .unwrap();
    for i in first..first + 5000 {
        let name = format!("r{i}");
        let seg = SequencingSegment::new(b"ACGTACGTAC")
            .qual(b"IIIIIIIIII")
            .header(name.as_bytes());
        let mut tags = TagBuf::new();
        if let Some(barcode) = barcode.filter(|_| i % 3 != 0) {
            tags.push_str(b"CB", barcode)
                .push_int(b"NM", i64::try_from(i).unwrap());
        }
        let rec = SequencingRecord::new().segment(seg).segment(seg);
        w.push(rec.tags(tags.as_bytes())).unwrap();
    }
    w.finish().unwrap();
}

fn bqtools(args: &[&str]) -> Result<String, String> {
    let out = Command::new(env!("CARGO_BIN_EXE_bqtools"))
        .args(args)
        .output()
        .unwrap();
    let text = |b: Vec<u8>| String::from_utf8(b).unwrap();
    if out.status.success() {
        Ok(text(out.stdout))
    } else {
        Err(text(out.stderr))
    }
}

#[test]
fn rewriting_commands_keep_tags() {
    let dir = TempDir::new().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    let (a, b, out) = (path("a.cbq"), path("b.cbq"), path("out.cbq"));
    write_cbq(&a, 0, Some(b"ACGT-1"));
    write_cbq(&b, 5000, Some(b"TTTT-1"));
    let expected = read_tags(&a);
    assert!(expected.values().any(|t| !t.is_empty()));

    let mut both = expected.clone();
    both.extend(read_tags(&b));
    bqtools(&["cat", &a, &b, "-o", &out]).unwrap();
    assert_eq!(read_tags(&out), both, "cat");

    bqtools(&["sample", &a, "-n", "5000", "-o", &out]).unwrap();
    assert_eq!(read_tags(&out), expected, "sample");

    for seg in ["all", "2"] {
        bqtools(&["revcomp", &a, "-s", seg, "-o", &out]).unwrap();
        assert_eq!(read_tags(&out), expected, "revcomp -s {seg}");
    }

    std::fs::write(path("pat.fa"), ">hit\nACGTACGT\n").unwrap();
    let outdir = path("split");
    bqtools(&["split", &a, "--file", &path("pat.fa"), "-o", &outdir]).unwrap();
    assert_eq!(read_tags(&format!("{outdir}/hit.cbq")), expected, "split");
}

#[test]
fn verify_covers_tags() {
    let dir = TempDir::new().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    let files = [path("a.cbq"), path("b.cbq"), path("none.cbq")];
    for (file, barcode) in files.iter().zip([Some("A"), Some("B"), None]) {
        write_cbq(file, 0, barcode.map(str::as_bytes));
    }
    let checksums = |extra: &[&str]| -> Vec<String> {
        let sum = |f: &String| {
            let out = bqtools(&[&["verify", f.as_str()], extra].concat()).unwrap();
            out.split('\t').next().unwrap().to_string()
        };
        files.iter().map(sum).collect()
    };
    let sums = checksums(&[]);
    assert_ne!(sums[0], sums[1]);
    assert_ne!(sums[0], sums[2]);
    let skipped = checksums(&["--skip-tags"]);
    assert_eq!(skipped, vec![sums[2].clone(); 3]);

    // a tags-only checksum needs a file with tags
    let tags_only = [
        "--skip-seq",
        "--skip-qual",
        "--skip-headers",
        "--skip-flags",
    ];
    let verify = |f: &str| bqtools(&[&["verify", f], &tags_only[..]].concat());
    assert!(verify(&files[0]).is_ok());
    assert!(verify(&files[2]).is_err());
}
