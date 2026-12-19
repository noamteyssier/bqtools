//! `pipe` with a reader that closes its FIFO early: the binary (not the unit-test harness,
//! which already ignores SIGPIPE) must exit with an error instead of dying from SIGPIPE,
//! and unlink its FIFOs.
#![cfg(unix)]
use std::{fmt::Write as _, os::unix::process::ExitStatusExt, process::Command};

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_bqtools"))
}

#[test]
fn pipe_reader_closes_early() {
    let dir = tempfile::tempdir().unwrap();
    let fq = dir.path().join("r.fq");
    let cbq = dir.path().join("r.cbq");
    let mut s = String::new();
    for i in 0..20_000 {
        // ~5 MB of FASTQ: far more than a pipe buffer, so the writer hits EPIPE
        writeln!(s, "@r{i}\n{}\n+\n{}", "ACGT".repeat(25), "I".repeat(100)).unwrap();
    }
    std::fs::write(&fq, s).unwrap();
    assert!(bin()
        .args(["encode", "-o"])
        .arg(&cbq)
        .arg(&fq)
        .status()
        .unwrap()
        .success());

    for mode in [["-p", "1"], ["-T", "2"]] {
        let fifos = tempfile::tempdir().unwrap();
        let base = fifos.path().join("f");
        let mut child = bin()
            .arg("pipe")
            .arg(&cbq)
            .args(mode)
            .arg("-b")
            .arg(&base)
            .args(["-x", "head -c 1 {} > /dev/null"])
            .spawn()
            .unwrap();
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(60);
        let status = loop {
            if let Some(s) = child.try_wait().unwrap() {
                break s;
            }
            if std::time::Instant::now() > deadline {
                child.kill().unwrap();
                panic!("pipe {mode:?} hung after its reader closed the FIFO");
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        };
        assert_eq!(
            status.signal(),
            None,
            "pipe {mode:?} was killed by a signal"
        );
        let left: Vec<_> = std::fs::read_dir(fifos.path()).unwrap().collect();
        assert!(left.is_empty(), "pipe {mode:?} left FIFOs: {left:?}");
    }
}
