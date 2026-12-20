//! Soft-masked (lowercase) sequence must survive encode -> decode exactly.

use std::process::Command;

#[test]
fn lowercase_fasta_round_trips() {
    let dir = tempfile::tempdir().unwrap();
    let (fa, out) = (dir.path().join("a.fa"), dir.path().join("a.cbq"));
    let fasta = ">r0\nACGTacgtACGTnnNNacgt\n>r1\nacgtacgtac\n>r2\nGGGGGGGGGG\n";
    std::fs::write(&fa, fasta).unwrap();
    let bqtools = env!("CARGO_BIN_EXE_bqtools");
    assert!(Command::new(bqtools)
        .args(["encode", "-o"])
        .arg(&out)
        .arg(&fa)
        .status()
        .unwrap()
        .success());
    let dec = Command::new(bqtools)
        .args(["decode", "-f", "a", "-T", "1"])
        .arg(&out)
        .output()
        .unwrap();
    assert!(dec.status.success());
    assert_eq!(String::from_utf8(dec.stdout).unwrap(), fasta);
}
