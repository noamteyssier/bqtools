//! `info --view meta` prints the metadata entries, one `KEY=VALUE` per line, prefixed
//! with the path when given several inputs.

use std::process::Command;

use tempfile::TempDir;

fn bqtools(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_bqtools"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn info_view_meta() {
    let dir = TempDir::new().unwrap();
    let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    std::fs::write(path("a.fq"), "@r0\nACGT\n+\nIIII\n").unwrap();
    let (a, b) = (path("a.cbq"), path("b.cbq"));
    bqtools(&[
        "encode",
        &path("a.fq"),
        "-o",
        &a,
        "--meta",
        "segments=I1",
        "--meta",
        "note=x=y",
    ]);
    bqtools(&["encode", &path("a.fq"), "-o", &b]);

    assert_eq!(
        bqtools(&["info", "--view", "meta", &a]),
        "segments=I1\nnote=x=y\n"
    );
    assert_eq!(bqtools(&["info", "--view", "meta", &b]), "");
    assert_eq!(
        bqtools(&["info", "--view", "meta", &a, &b]),
        format!("{a}\tsegments=I1\n{a}\tnote=x=y\n")
    );
}
