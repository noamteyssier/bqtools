use std::{fmt::Write as _, process::Command};

/// `--ordered` keeps input order across threads, batches and (small) blocks.
#[test]
fn encode_ordered_keeps_input_order() {
    let dir = tempfile::tempdir().unwrap();
    let fq = dir.path().join("r.fq");
    let out = dir.path().join("o.cbq");
    let mut s = String::new();
    let mut ids = Vec::new();
    for i in 0..200_000u32 {
        let seq: String = (0..40)
            .map(|j| b"ACGT"[((i.wrapping_mul(2_654_435_761) >> (j % 24)) & 3) as usize] as char)
            .collect();
        writeln!(s, "@r{i}\n{seq}\n+\n{}", "I".repeat(40)).unwrap();
        ids.push(format!("@r{i}"));
    }
    std::fs::write(&fq, s).unwrap();

    let bqtools = env!("CARGO_BIN_EXE_bqtools");
    let status = Command::new(bqtools)
        .args(["encode", "--ordered", "-T", "8", "-B", "4K", "-o"])
        .arg(&out)
        .arg(&fq)
        .status()
        .unwrap();
    assert!(status.success());

    let dec = Command::new(bqtools)
        .args(["decode", "-f", "q", "-T", "1"])
        .arg(&out)
        .output()
        .unwrap();
    assert!(dec.status.success());
    let got: Vec<_> = String::from_utf8(dec.stdout)
        .unwrap()
        .lines()
        .step_by(4)
        .map(str::to_string)
        .collect();
    assert_eq!(got, ids);
}
