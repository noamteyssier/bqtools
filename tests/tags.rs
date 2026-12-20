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
        bqtools(&["revcomp", &a, "-t", seg, "-o", &out]).unwrap();
        assert_eq!(read_tags(&out), expected, "revcomp -t {seg}");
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

/// `encode` keeps the tags of SAM/BAM/CRAM input.
#[cfg(feature = "htslib")]
mod encode {
    use super::*;

    const ALL_TYPES: &str =
        "XA:A:q\tc0:i:-5\tC0:i:200\ts0:i:-300\tS0:i:60000\ti0:i:-70000\tI0:i:4000000000\t\
         rq:f:0.5\tCB:Z:ACGT-1\tHX:H:1AFF\tfi:B:C,1,2,3\tfl:B:f,1.5,-2";

    fn all_types() -> Vec<u8> {
        let mut t = TagBuf::new();
        t.push_char(b"XA", b'q')
            .push_int(b"c0", -5)
            .push_int(b"C0", 200)
            .push_int(b"s0", -300)
            .push_int(b"S0", 60_000)
            .push_int(b"i0", -70_000)
            .push_int(b"I0", 4_000_000_000)
            .push_float(b"rq", 0.5)
            .push_str(b"CB", b"ACGT-1");
        let mut bytes = t.as_bytes().to_vec();
        bytes.extend_from_slice(b"HXH1AFF\0");
        let mut t = TagBuf::new();
        t.push_array(b"fi", &[1u8, 2, 3])
            .push_array(b"fl", &[1.5f32, -2.0]);
        bytes.extend_from_slice(t.as_bytes());
        bytes
    }

    /// One SAM line; a CIGAR and an odd length exercise the offset of the tags.
    fn line(name: &str, flag: u16, tags: &str) -> String {
        let tab = if tags.is_empty() { "" } else { "\t" };
        format!("{name}\t{flag}\tc1\t1\t9\t2S3M\t*\t0\t0\tACGTA\tIIIII{tab}{tags}\n")
    }

    fn encode(sam: &str, ext: &str, extra: &[&str]) -> Result<(TempDir, String), String> {
        let dir = TempDir::new().unwrap();
        let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
        let (input, out) = (path("in.sam"), path("out") + ext);
        std::fs::write(&input, format!("@SQ\tSN:c1\tLN:100\n{sam}")).unwrap();
        bqtools(&[&["encode", &input, "-o", &out], extra].concat())?;
        Ok((dir, out))
    }

    #[test]
    fn keeps_every_type() {
        let mut sam = String::new();
        let mut expected = TagMap::new();
        for i in 0..5000 {
            let name = format!("r{i}");
            let tagged = i % 3 != 0;
            sam += &line(&name, 0, if tagged { ALL_TYPES } else { "" });
            let tags = if tagged { all_types() } else { Vec::new() };
            expected.insert(name.into_bytes(), tags);
        }
        let (_dir, out) = encode(&sam, ".cbq", &["-T", "4"]).unwrap();
        assert_eq!(read_tags(&out), expected);

        let (_dir, out) = encode(&sam, ".cbq", &["--skip-tags"]).unwrap();
        assert!(read_tags(&out).values().all(Vec::is_empty));
        // vbq cannot store tags, but tagged input still encodes
        let (_dir, out) = encode(&sam, ".vbq", &[]).unwrap();
        assert_eq!(read_tags(&out).len(), 5000);
    }

    fn sam_header(path: &str) -> Option<String> {
        let reader = BinseqReader::new(path).unwrap();
        let header = reader.metadata()?.get("sam_header");
        header.map(str::to_string)
    }

    #[test]
    fn keeps_the_header() {
        const HD: &str = "@HD\tVN:1.6\tpb:5.0.0";
        const RG1: &str = "@RG\tID:1\tSM:a";
        const PG: &str = "@PG\tID:x\tPN:x";
        const CO: &str = "@CO\tID:1 twice";
        let with = |header: &[&str], ext: &str, extra: &[&str]| {
            let sam = header.join("\n") + "\n" + &line("r", 0, "RG:Z:1");
            encode(&sam, ext, extra).unwrap()
        };
        let a = [HD, RG1, PG, CO, CO];
        let (dir, a_cbq) = with(
            &[&a[..1], &["@SQ\tSN:c2\tLN:9"], &a[1..]].concat(),
            ".cbq",
            &[],
        );
        // `@SQ` is left out
        assert_eq!(sam_header(&a_cbq).unwrap(), a.join("\n"));
        // so is the sort order
        let sorted = ["@HD\tVN:1.6\tSO:coordinate\tpb:5.0.0\tGO:query\tSS:x", RG1];
        let (_dir, out) = with(&sorted, ".cbq", &[]);
        assert_eq!(sam_header(&out).unwrap(), [HD, RG1].join("\n"));
        let view = bqtools(&["info", "--view", "meta", &a_cbq]).unwrap();
        assert_eq!(view, format!("sam_header={}\n", a.join("\\n")));

        let (_dir, out) = with(&a, ".cbq", &["--skip-tags"]);
        assert_eq!(sam_header(&out), None);
        let (_dir, out) = with(&a, ".cbq", &["--meta", "sam_header=mine"]);
        assert_eq!(sam_header(&out).unwrap(), "mine");
        let (_dir, out) = with(&a, ".vbq", &[]); // cannot store metadata
        assert_eq!(sam_header(&out), None);
        let (_dir, none) = encode(&line("r", 0, ""), ".cbq", &[]).unwrap();
        assert_eq!(sam_header(&none), None);

        // cat merges: an ID both inputs define, and `@HD`, keep the first's line
        let b = [
            "@HD\tVN:1.5",
            "@RG\tID:2\tSM:b",
            "@PG\tID:x\tPN:other",
            CO,
            "@CO\tb",
        ];
        let (_dir, b_cbq) = with(&b, ".cbq", &[]);
        let out = dir.path().join("cat.cbq").to_str().unwrap().to_string();
        bqtools(&["cat", &none, &a_cbq, &b_cbq, "-o", &out]).unwrap();
        let merged = [HD, RG1, PG, CO, CO, b[1], b[4]].join("\n");
        assert_eq!(sam_header(&out).unwrap(), merged);
        // `@HD` stays first when only a later input has one
        let (_dir, c_cbq) = with(&[RG1], ".cbq", &[]);
        bqtools(&["cat", &c_cbq, &b_cbq, "-o", &out]).unwrap();
        let merged = [b[0], RG1, b[1], b[2], b[3], b[4]].join("\n");
        assert_eq!(sam_header(&out).unwrap(), merged);
    }

    #[test]
    fn merges_the_tags_of_mates() {
        let sam = line("p", 65, "CB:Z:AA\tNM:i:1")
            + &line(
                "p",
                129,
                &format!("NM:i:2\tCB:Z:AA\t{}", "MQ:i:300\tML:B:C,7,8\tMD:Z:5"),
            );
        let (_dir, out) = encode(&sam, ".cbq", &["-I"]).unwrap();
        let mut merged = TagBuf::new();
        merged
            .push_str(b"CB", b"AA")
            .push_int(b"NM", 1)
            .push_int(b"MQ", 300)
            .push_array(b"ML", &[7u8, 8])
            .push_str(b"MD", b"5");
        assert_eq!(read_tags(&out)[&b"p"[..]], merged.as_bytes());
    }

    #[test]
    fn repeated_tag_names_the_record_and_the_way_out() {
        let sam = line("bad", 0, "NM:i:1\tNM:i:2");
        let err = encode(&sam, ".cbq", &[]).unwrap_err();
        assert!(
            err.contains("`bad`") && err.contains("--skip-tags"),
            "{err}"
        );
        assert!(encode(&sam, ".cbq", &["--skip-tags"]).is_ok());
    }
}
