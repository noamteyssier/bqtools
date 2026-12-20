//! Black-box guardrails for `bqtools grep`: run the real binary against a tiny
//! hand-written fixture and pin exact stdout. Fixed-string cases in the matrix
//! run through every backend (Aho-Corasick, regex, fuzzy with `-k 0`), which
//! must agree.

use std::{fmt::Write as _, path::PathBuf, process::Command};

use tempfile::TempDir;

// Paired fixture (R1 / R2). Headers are `r0..r3` on both mates.
const R1: [&str; 4] = ["AACCGGTTAA", "GATTACAGAT", "TTTTTTTTTT", "ACGTACGTAC"];
const R2: [&str; 4] = ["GGGGGGGGGG", "CCCCAAAAAA", "GATTACAGAT", "TTTTCCCCGG"];

const RED: &str = "\x1b[31;1m";
const RESET: &str = "\x1b[0m";

struct Fixture {
    dir: TempDir,
    paired: PathBuf,
    single: PathBuf,
}
impl Fixture {
    fn new() -> Self {
        let dir = TempDir::new().unwrap();
        let fastq = |name: &str, seqs: &[&str; 4]| {
            let mut s = String::new();
            for (i, seq) in seqs.iter().enumerate() {
                writeln!(s, "@r{i}\n{seq}\n+\n{}", "I".repeat(seq.len())).unwrap();
            }
            let path = dir.path().join(name);
            std::fs::write(&path, s).unwrap();
            path
        };
        let (r1, r2) = (fastq("a_1.fq", &R1), fastq("a_2.fq", &R2));
        let (paired, single) = (dir.path().join("p.cbq"), dir.path().join("s.cbq"));
        for (out, ins) in [(&paired, vec![&r1, &r2]), (&single, vec![&r1])] {
            let ok = Command::new(env!("CARGO_BIN_EXE_bqtools"))
                .arg("encode")
                .args(ins)
                .arg("-o")
                .arg(out)
                .status()
                .unwrap();
            assert!(ok.success());
        }
        Self {
            dir,
            paired,
            single,
        }
    }

    fn file(&self, name: &str, contents: &str) -> String {
        let path = self.dir.path().join(name);
        std::fs::write(&path, contents).unwrap();
        path.to_str().unwrap().to_string()
    }

    /// Runs `bqtools grep <input> <args>`; returns (success, stdout).
    fn run(&self, single: bool, args: &[String]) -> (bool, String) {
        let input = if single { &self.single } else { &self.paired };
        let out = Command::new(env!("CARGO_BIN_EXE_bqtools"))
            .arg("grep")
            .arg(input)
            .args(args)
            // records are compared as TSV unless a test picks a format
            .args(
                ["-f", "t"]
                    .iter()
                    .filter(|_| !args.iter().any(|a| a == "-f")),
            )
            .output()
            .unwrap();
        (out.status.success(), String::from_utf8(out.stdout).unwrap())
    }

    fn ok(&self, single: bool, args: &[&str]) -> String {
        let args: Vec<String> = args.iter().map(ToString::to_string).collect();
        let (ok, stdout) = self.run(single, &args);
        assert!(ok, "grep {args:?} failed");
        stdout
    }
}

/// Expected TSV lines (sorted) for both mates of the given records.
fn pair(recs: &[usize]) -> Vec<String> {
    let mut v: Vec<_> = recs
        .iter()
        .flat_map(|&i| [format!("r{i}\t{}", R1[i]), format!("r{i}\t{}", R2[i])])
        .collect();
    v.sort();
    v
}
fn mate(seqs: &[&str; 4], recs: &[usize]) -> Vec<String> {
    recs.iter().map(|&i| format!("r{i}\t{}", seqs[i])).collect()
}
fn sorted_lines(s: &str) -> Vec<String> {
    let mut v: Vec<_> = s.lines().map(str::to_string).collect();
    v.sort();
    v
}

/// Expands `@PATTERN` args for a backend: 0 = auto (Aho-Corasick), 1 = regex
/// (last base wrapped in a class so it is no longer a fixed string), 2 = fuzzy
/// with `-k 0` (exact).
fn expand(args: &[&str], backend: usize) -> Vec<String> {
    let mut out: Vec<String> = args
        .iter()
        .map(|a| {
            // `SEG:@PATTERN` expands the pattern after the segment prefix
            let (seg, a) = match a.split_once(":@") {
                Some((seg, p)) => (format!("{seg}:"), format!("@{p}")),
                None => (String::new(), (*a).to_string()),
            };
            let p = match a.strip_prefix('@') {
                Some(p) if backend == 1 => format!("{}[{}]", &p[..p.len() - 1], &p[p.len() - 1..]),
                Some(p) => p.to_string(),
                None => a,
            };
            seg + &p
        })
        .collect();
    if backend == 2 {
        out.extend(["-z", "-k", "0"].map(String::from));
    }
    out
}

fn backends() -> &'static [usize] {
    if cfg!(feature = "fuzzy") {
        &[0, 1, 2]
    } else {
        &[0, 1]
    }
}

/// Runs a matrix case on every backend; `norm` maps stdout to comparable lines.
fn matrix(fx: &Fixture, single: bool, args: &[&str], want: &[String], sort: bool) {
    for &b in backends() {
        let (ok, stdout) = fx.run(single, &expand(args, b));
        assert!(ok, "backend {b}: grep {args:?} failed");
        // `-P` prints pattern text as the row name; undo the regex wrapping
        let stdout = if b == 1 && !stdout.contains('\x1b') {
            stdout.replace(['[', ']'], "")
        } else {
            stdout
        };
        let got: Vec<String> = if sort {
            sorted_lines(&stdout)
        } else {
            stdout.lines().map(str::to_string).collect()
        };
        assert_eq!(got, want, "backend {b}: grep {args:?}");
    }
}

#[test]
fn record_selection() {
    let fx = Fixture::new();
    let (p, s) = (false, true);
    let m = |single, args: &[&str], want: Vec<String>| matrix(&fx, single, args, &want, true);

    // pattern sets: either / primary (-r) / extended (-R)
    m(p, &["@GATTA"], pair(&[1, 2]));
    m(p, &["-e", "1:@GATTA"], pair(&[1]));
    m(p, &["-e", "2:@GATTA"], pair(&[2]));
    m(p, &["@CCCCCCCC"], vec![]);

    // AND (default) vs OR across sets and within a set
    m(p, &["-e", "1:@GATTA", "-e", "2:@CCCC"], pair(&[1]));
    m(
        p,
        &["-e", "1:@GATTA", "-e", "2:@CCCC", "--or-logic"],
        pair(&[1, 3]),
    );
    m(p, &["@GATT", "@CCCC"], pair(&[1]));
    m(p, &["@GATT", "@CCCC", "--or-logic"], pair(&[1, 2, 3]));

    // invert, including inverted AND / OR
    m(p, &["-v", "@GATTA"], pair(&[0, 3]));
    m(p, &["-v", "@GATT", "@CCCC"], pair(&[0, 2, 3]));
    m(p, &["-v", "@GATT", "@CCCC", "--or-logic"], pair(&[0]));

    // --target restricts the search, --seg the output
    m(p, &["-t", "1", "-s", "1", "@TTTT"], mate(&R1, &[2]));
    m(p, &["-t", "2", "-s", "2", "@TTTT"], mate(&R2, &[3]));
    m(p, &["-t", "1", "@TTTT"], pair(&[2]));
    m(p, &["-s", "1", "@TTTT"], mate(&R1, &[2, 3]));
    m(p, &["-s", "all", "@TTTT"], pair(&[2, 3]));
    // an explicit SEG: wins over --target
    m(p, &["-t", "1", "-e", "2:@TTTT"], pair(&[3]));

    // --range is 0-based, end-exclusive, clamped
    m(p, &["--range", "0..5", "@GATTA"], pair(&[1, 2]));
    m(p, &["--range", "1..", "@GATTA"], vec![]);
    m(p, &["--range", "..4", "@GATTA"], vec![]);
    m(p, &["--range", "2..7", "@TTACA"], pair(&[1, 2]));
    m(p, &["--range", "3..", "@TTACA"], vec![]);
    m(p, &["--range", "..100", "@GATTA"], pair(&[1, 2]));

    // single-end: --seg and --target are ignored
    m(s, &["@GATTA"], mate(&R1, &[1]));
    m(s, &["-s", "2", "@GATTA"], mate(&R1, &[1]));
    m(s, &["-t", "2", "@GATTA"], mate(&R1, &[1]));
    m(s, &["-v", "@GATTA"], mate(&R1, &[0, 2, 3]));
    m(s, &["@AC", "@GT"], mate(&R1, &[0, 3]));
    m(s, &["@AC", "@GT", "--or-logic"], mate(&R1, &[0, 1, 3]));

    // knobs that must not change results
    m(p, &["--no-dfa", "@GATTA"], pair(&[1, 2]));
    m(p, &["-T", "4", "@GATTA"], pair(&[1, 2]));
    m(p, &["--span", "2..4", "@GATTA"], pair(&[2]));
}

#[test]
fn count_modes() {
    let fx = Fixture::new();
    let (p, s) = (false, true);
    let m = |single, args: &[&str], want: &str| {
        let want: Vec<String> = want.lines().map(str::to_string).collect();
        matrix(&fx, single, args, &want, false);
    };

    m(p, &["-C", "@GATTA"], "2");
    m(p, &["-C", "-v", "@GATTA"], "2");
    m(p, &["-C", "@CCCCCCCC"], "0");
    m(p, &["-C", "--span", "0..1", "@CCCCCCCC"], "0");
    m(p, &["-C", "--span", "2..4", "@GATTA"], "1");
    m(s, &["-C", "@GATTA"], "1");
    m(p, &["-F", "@GATTA"], "count\ttotal\tfrac\n2\t4\t0.5000");
    m(p, &["-F", "@CCCCCCCC"], "count\ttotal\tfrac\n0\t4\t0.0000");
    m(
        p,
        &["-F", "-v", "@GATT", "@CCCC"],
        "count\ttotal\tfrac\n3\t4\t0.7500",
    );

    // -P: one row per pattern, ordered primary (-r), extended (-R), either
    let head = "name\tcount\tfrac_total\n";
    m(
        p,
        &["-P", "@AAAA", "@CCCC"],
        &format!("{head}AAAA\t1\t0.25\nCCCC\t2\t0.5"),
    );
    m(
        p,
        &["-P", "-v", "@AAAA", "@CCCC"],
        &format!("{head}AAAA\t3\t0.75\nCCCC\t2\t0.5"),
    );
    m(
        p,
        &["-P", "-e", "1:@AAAA", "-e", "2:@AAAA"],
        &format!("{head}AAAA\t0\t0.0\nAAAA\t1\t0.25"),
    );
    m(
        p,
        &["-P", "-e", "1:@GATTA", "-e", "2:@CCCC", "@TTTT"],
        &format!("{head}GATTA\t1\t0.25\nCCCC\t2\t0.5\nTTTT\t2\t0.5"),
    );
    m(
        p,
        &["-P", "--range", "0..5", "@GATTA"],
        &format!("{head}GATTA\t2\t0.5"),
    );
    m(
        s,
        &["-P", "@GATT", "@TTTT"],
        &format!("{head}GATT\t1\t0.25\nTTTT\t1\t0.25"),
    );
}

#[test]
fn color() {
    let fx = Fixture::new();
    let (p, s) = (false, true);
    let hit = |pre: &str, m: &str, post: &str| format!("{pre}{RED}{m}{RESET}{post}");
    let m = |single, args: &[&str], want: Vec<String>| {
        let mut args = args.to_vec();
        args.extend(["--color", "always"]);
        matrix(&fx, single, &args, &want, true);
    };

    m(
        s,
        &["@GATTA"],
        vec![format!("r1\t{}", hit("", "GATTA", "CAGAT"))],
    );
    // highlight positions stay absolute under --range
    m(
        s,
        &["--range", "2..", "@TTACA"],
        vec![format!("r1\t{}", hit("GA", "TTACA", "GAT"))],
    );
    // only the mate containing the match is highlighted
    let mut want = vec![
        format!("r1\t{}", hit("", "GATTA", "CAGAT")),
        format!("r1\t{}", R2[1]),
        format!("r2\t{}", R1[2]),
        format!("r2\t{}", hit("", "GATTA", "CAGAT")),
    ];
    want.sort();
    m(p, &["@GATTA"], want);
    // inverted matches highlight nothing
    m(s, &["-v", "@GATTA"], mate(&R1, &[0, 2, 3]));

    // overlapping hits merge into one span, and every pattern's hits are
    // highlighted (regex under OR used to stop at the first matching pattern)
    m(
        s,
        &["--or-logic", "@GATTA", "@TTACA"],
        vec![format!("r1\t{}", hit("", "GATTACA", "GAT"))],
    );
    m(
        s,
        &["--or-logic", "@GATT", "@CAGA"],
        vec![format!(
            "r1\t{}{}",
            hit("", "GATT", "A"),
            hit("", "CAGA", "T")
        )],
    );

    // a mate's hits are highlighted even when the other mate hits too
    // (Aho-Corasick used to stop after the primary mate)
    let mut want = vec![
        format!("r0\t{}", hit("AACCGG", "TT", "AA")),
        format!("r0\t{}", R2[0]),
        format!("r1\t{}", hit("GA", "TT", "ACAGAT")),
        format!("r1\t{}", R2[1]),
        format!("r2\t{}", hit("", "TTTTTTTTTT", "")),
        format!("r2\t{}", hit("GA", "TT", "ACAGAT")),
        format!("r3\t{}", R1[3]),
        format!("r3\t{}", hit("", "TTTT", "CCCCGG")),
    ];
    want.sort();
    for pattern in ["TT", "T[T]"] {
        let out = fx.ok(false, &[pattern, "--color", "always"]);
        assert_eq!(sorted_lines(&out), want, "pattern {pattern}");
    }

    // fastq colors sequence and quality with the same spans
    assert_eq!(
        fx.ok(true, &["GATTA", "-f", "q", "--color", "always"]),
        format!(
            "@r1\n{}\n+\n{}\n",
            hit("", "GATTA", "CAGAT"),
            hit("", "IIIII", "IIIII")
        )
    );

    // no color unless asked for when stdout is not a terminal
    assert_eq!(fx.ok(true, &["GATTA"]), "r1\tGATTACAGAT\n");
    assert_eq!(
        fx.ok(true, &["GATTA", "--color", "never"]),
        "r1\tGATTACAGAT\n"
    );
}

#[test]
fn regex_semantics() {
    let fx = Fixture::new();
    let g = |args: &[&str]| sorted_lines(&fx.ok(false, args));

    assert_eq!(g(&["A{3}"]), pair(&[1]));
    assert_eq!(g(&["^GATTA"]), pair(&[1, 2]));
    assert_eq!(g(&["GAT$"]), pair(&[1, 2]));
    // anchors apply to the sliced range, not the whole sequence
    assert_eq!(g(&["^ATTA", "--range", "1.."]), pair(&[1, 2]));
    assert_eq!(g(&["^ATTA"]), Vec::<String>::new());
    // -x forces fixed-string matching even for non-ACGT text, and stays literal
    // under AND (it used to fall back to regex there: `r.` would match `r1`)
    assert_eq!(g(&["-x", "GATTA"]), pair(&[1, 2]));
    assert_eq!(g(&["-x", "-H", "r.", "1"]), Vec::<String>::new());
    assert_eq!(g(&["-H", "r.", "1"]), pair(&[1]));
}

#[test]
fn headers() {
    let fx = Fixture::new();
    let g = |args: &[&str]| sorted_lines(&fx.ok(false, args));

    assert_eq!(g(&["-H", "r1"]), pair(&[1]));
    assert_eq!(g(&["-H", "-v", "r1"]), pair(&[0, 2, 3]));
    assert_eq!(g(&["-H", "-e", "1:r[23]"]), pair(&[2, 3]));
    assert_eq!(fx.ok(false, &["-H", "-C", "r[12]"]), "2\n");
    assert_eq!(
        fx.ok(false, &["-H", "-P", "r1", "r2"]),
        "name\tcount\tfrac_total\nr1\t1\t0.25\nr2\t1\t0.25\n"
    );
    // header text is never colored
    assert_eq!(g(&["-H", "r1", "--color", "always"]), pair(&[1]));
}

#[test]
fn reverse_complement() {
    let fx = Fixture::new();
    // GATTACA <-> TGTAATC
    assert_eq!(fx.ok(true, &["--rc", "TGTAATC"]), "r1\tGATTACAGAT\n");
    assert_eq!(
        sorted_lines(&fx.ok(false, &["--rc", "TGTAATC"])),
        pair(&[1, 2])
    );
    assert_eq!(fx.ok(true, &["TGTAATC"]), "");
    assert_eq!(fx.ok(true, &["--rc", "-C", "AAAA"]), "1\n"); // TTTT in r2
}

#[test]
fn pattern_files() {
    let fx = Fixture::new();
    let fa = fx.file("pats.fa", ">alpha\nGATTA\n>beta\nAAAA\n");
    let tsv = fx.file("pats.tsv", "x\tGATTA\ny\tCCCC\n");
    let txt = fx.file("pats.txt", "GATTA\nCCCC\n");
    let head = "name\tcount\tfrac_total\n";

    // blank lines in a txt file are skipped, not empty patterns
    let blank = fx.file("blank.txt", "GATTA\n\nCCCC\n\n");
    assert_eq!(fx.ok(false, &["-C", "--file", &blank]), "3\n");

    // pattern files always combine with OR (AND would give only r1)
    assert_eq!(sorted_lines(&fx.ok(false, &["--file", &fa])), pair(&[1, 2]));
    assert_eq!(fx.ok(false, &["-C", "--file", &txt]), "3\n");
    // -P reports FASTA/TSV names, or the sequence when unnamed
    assert_eq!(
        fx.ok(false, &["-P", "--file", &fa]),
        format!("{head}alpha\t2\t0.5\nbeta\t1\t0.25\n")
    );
    assert_eq!(
        fx.ok(false, &["-P", "--file", &tsv]),
        format!("{head}x\t2\t0.5\ny\t2\t0.5\n")
    );
    assert_eq!(
        fx.ok(false, &["-P", "--file", &txt]),
        format!("{head}GATTA\t2\t0.5\nCCCC\t2\t0.5\n")
    );
    // --seg-file restricts to its segments
    let (s1, s2) = (format!("1:{fa}"), format!("2:{fa}"));
    assert_eq!(
        fx.ok(false, &["-P", "--seg-file", &s1]),
        format!("{head}alpha\t1\t0.25\nbeta\t0\t0.0\n")
    );
    assert_eq!(
        fx.ok(false, &["-P", "--seg-file", &s2]),
        format!("{head}alpha\t1\t0.25\nbeta\t1\t0.25\n")
    );
    // CLI and file patterns are merged into one set
    assert_eq!(
        fx.ok(false, &["-P", "--file", &fa, "TTTT"]),
        format!("{head}TTTT\t2\t0.5\nalpha\t2\t0.5\nbeta\t1\t0.25\n")
    );
}

#[test]
fn rejected_invocations() {
    let fx = Fixture::new();
    let fails = |single, args: &[&str]| {
        let args: Vec<String> = args.iter().map(ToString::to_string).collect();
        assert!(!fx.run(single, &args).0, "grep {args:?} should fail");
    };
    fails(false, &[]); // no patterns
    fails(true, &["-e", "2:GATTA"]); // no segment 2 to search
    fails(true, &["-e", "1:GATTA", "-e", "2:CCCC"]);
    fails(false, &["-e", "R9:GATTA"]); // unknown segment name
    fails(false, &["-t", "R9", "GATTA"]);
    fails(false, &["-s", "R9", "GATTA"]);
    fails(false, &["-e", "0:GATTA"]); // indices are 1-based
    fails(false, &["-e", "GATTA"]); // missing SEG:
    let xfile = fx.file("x.txt", "GATTA\n");
    fails(true, &["--seg-file", &format!("2:{xfile}")]);
    // segment-1 and any-segment patterns stay valid on single-end input
    assert_eq!(
        fx.ok(true, &["--seg-file", &format!("1:{xfile}")]),
        "r1\tGATTACAGAT\n"
    );
    fails(false, &["A("]); // invalid regex
    fails(false, &["--rc", "AC.GT"]); // rc needs fixed ACGT
    fails(false, &["-C", "-P", "GATTA"]); // exclusive modes
    #[cfg(feature = "fuzzy")]
    fails(false, &["-z", "GATTA", "CC"]); // mixed pattern lengths
}

#[test]
fn split_rejects_missing_segment() {
    let f = Fixture::new();
    let x = f.file("x.txt", "GATTACAGAT\n");
    let out = Command::new(env!("CARGO_BIN_EXE_bqtools"))
        .args(["split"])
        .arg(&f.single)
        .args(["--seg-file", &format!("2:{x}"), "--outdir"])
        .arg(f.dir.path().join("o"))
        .output()
        .unwrap();
    assert!(!out.status.success());
}

#[test]
fn count_rejects_compress() {
    let fx = Fixture::new();
    for flag in ["-C", "-F", "-P"] {
        let args = [
            flag.to_string(),
            "-c".to_string(),
            "g".to_string(),
            "@GATTA".to_string(),
        ];
        assert!(!fx.run(false, &args).0, "{flag} -c should be rejected");
    }
}

/// A third segment (an index read) is searched by positional patterns and
/// written with every segment; `-e 1:`/`-e 2:` stay on their segments.
#[test]
fn three_segments() {
    const I1: [&str; 4] = ["ACACAC", "ACACAC", "TGCATG", "ACACAC"];
    let fx = Fixture::new();
    let fastq = |name: &str, seqs: &[&str; 4]| {
        let mut s = String::new();
        for (i, seq) in seqs.iter().enumerate() {
            writeln!(s, "@r{i}\n{seq}\n+\n{}", "I".repeat(seq.len())).unwrap();
        }
        fx.file(name, &s)
    };
    let ins = [
        fastq("t_1.fq", &R1),
        fastq("t_2.fq", &R2),
        fastq("t_3.fq", &I1),
    ];
    let triple = fx.dir.path().join("t.cbq");
    let ok = Command::new(env!("CARGO_BIN_EXE_bqtools"))
        .arg("encode")
        .args(&ins)
        .args(["--segments", "3", "--meta", "segments=R1,R2,I1", "-o"])
        .arg(&triple)
        .status()
        .unwrap();
    assert!(ok.success());

    // every backend must agree; returns their (sorted) stdout lines
    let grep = |args: &[&str]| {
        let runs: Vec<_> = backends()
            .iter()
            .map(|&b| {
                let out = Command::new(env!("CARGO_BIN_EXE_bqtools"))
                    .arg("grep")
                    .arg(&triple)
                    .args(expand(args, b))
                    .args(["-f", "t"])
                    .output()
                    .unwrap();
                assert!(out.status.success(), "backend {b}: grep {args:?} failed");
                let got = String::from_utf8(out.stdout).unwrap();
                sorted_lines(&if b == 1 {
                    got.replace(['[', ']'], "")
                } else {
                    got
                })
            })
            .collect();
        assert!(
            runs.windows(2).all(|w| w[0] == w[1]),
            "backends disagree: {args:?}"
        );
        runs.into_iter().next().unwrap()
    };
    let all = |i: usize| {
        let mut v = pair(&[i]);
        v.push(format!("r{i}\t{}", I1[i]));
        v.sort();
        v
    };

    assert_eq!(grep(&["@TGCAT"]), all(2));
    assert_eq!(grep(&["-e", "1:@TGCAT"]), Vec::<String>::new());
    assert_eq!(grep(&["-e", "2:@TGCAT"]), Vec::<String>::new());
    assert_eq!(grep(&["-t", "1", "-s", "1", "@GATTA"]), mate(&R1, &[1]));
    // segments by index, by metadata name, and as lists
    for seg in ["3", "I1", "1,3", "R2,I1"] {
        assert_eq!(grep(&["-e", &format!("{seg}:@TGCAT")]), all(2), "{seg}");
    }
    assert_eq!(grep(&["-t", "I1", "-s", "I1", "@TGCAT"]), ["r2\tTGCATG"]);
    assert_eq!(
        grep(&["-t", "R1,I1", "-s", "R1,I1", "@GATTA"]),
        sorted_lines("r1\tGATTACAGAT\nr1\tACACAC\n")
    );
    assert_eq!(grep(&["-C", "@ACAC"]), ["3"]);
    assert_eq!(
        grep(&["-P", "@TGCAT"]),
        sorted_lines("name\tcount\tfrac_total\nTGCAT\t1\t0.25\n")
    );
}
