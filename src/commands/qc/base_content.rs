use std::{io::Write, path::Path};

use anyhow::Result;
use binseq::{utils::BaseComposition, BinseqRecord};
use serde::Serialize;
use serde_json::{json, Value};

use super::report::{pct, table, write_tsv, Hist, PerSegment};

/// Base labels in [`binseq::utils::BASES`] order.
const LABELS: [&str; 5] = ["A", "C", "G", "T", "N"];

#[derive(Serialize)]
struct BaseContentRecord {
    pos: usize,
    a: usize,
    c: usize,
    g: usize,
    t: usize,
    n: usize,
    pct_a: f64,
    pct_c: f64,
    pct_g: f64,
    pct_t: f64,
    pct_n: f64,
}

/// Per-position base counts (A, C, G, T, N), ambiguity codes folded into N.
#[derive(Debug, Clone, Default)]
struct BaseContentHistogram(BaseComposition);
impl BaseContentHistogram {
    fn push(&mut self, seq: &[u8]) {
        self.0.push(seq);
    }

    /// Aggregate base composition across all positions.
    fn totals(&self) -> [usize; 5] {
        let mut totals = [0; 5];
        for counts in self.0.counts() {
            for (t, &c) in totals.iter_mut().zip(counts) {
                *t += c;
            }
        }
        totals
    }
}
impl Hist for BaseContentHistogram {
    /// Checks if empty
    fn is_empty(&self) -> bool {
        self.0.counts().is_empty()
    }

    fn ingest(&mut self, other: &mut Self) {
        self.0.merge(&std::mem::take(other).0);
    }

    fn serialize_to<W: Write>(&self, wtr: &mut W) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }

        write_tsv(
            wtr,
            self.0
                .counts()
                .iter()
                .enumerate()
                .map(|(pos, &[a, c, g, t, n])| {
                    let total = a + c + g + t + n;
                    let pct = |x: usize| pct(x, total);
                    BaseContentRecord {
                        pos,
                        a,
                        c,
                        g,
                        t,
                        n,
                        pct_a: pct(a),
                        pct_c: pct(c),
                        pct_g: pct(g),
                        pct_t: pct(t),
                        pct_n: pct(n),
                    }
                }),
        )
    }

    fn summary_table(&self) -> Option<String> {
        if self.is_empty() {
            return None;
        }

        let totals = self.totals();
        let total: usize = totals.iter().sum();

        let rows: Vec<Vec<String>> = LABELS
            .iter()
            .zip(totals)
            .map(|(base, count)| {
                vec![
                    (*base).into(),
                    count.to_string(),
                    format!("{:.2}%", pct(count, total)),
                ]
            })
            .collect();
        Some(table(&["Base", "Count", "Pct"], &rows))
    }

    fn json(&self) -> Option<Value> {
        if self.is_empty() {
            return None;
        }
        let totals = self.totals();
        let total: usize = totals.iter().sum();
        Some(
            LABELS
                .iter()
                .zip(totals)
                .map(|(base, count)| {
                    (
                        (*base).to_string(),
                        json!({"count": count, "pct": pct(count, total)}),
                    )
                })
                .collect::<serde_json::Map<_, _>>()
                .into(),
        )
    }
}

#[derive(Clone, Default)]
pub struct PerBaseSequenceContent(PerSegment<BaseContentHistogram>);
impl PerBaseSequenceContent {
    pub fn push<R: BinseqRecord>(&mut self, record: &R) {
        self.0.push(record, |h, seg| h.push(seg.seq()));
    }

    pub fn sync_final(&mut self) {
        self.0.sync_final();
    }

    pub fn finish(&mut self, outdir: &Path) -> Result<()> {
        self.0.write(outdir, "base_content")
    }

    pub fn summarize(&self) -> String {
        self.0.summarize("Per-Base Sequence Content")
    }

    pub fn json(&self) -> Value {
        self.0.json()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn starts_empty() {
        assert!(BaseContentHistogram::default().is_empty());
    }

    #[test]
    fn push_ignores_empty_sequence() {
        let mut hist = BaseContentHistogram::default();
        hist.push(b"");
        assert!(hist.is_empty());
    }

    #[test]
    fn push_tracks_base_identity_per_position() {
        let mut hist = BaseContentHistogram::default();
        hist.push(b"ACGTN");
        assert!(!hist.is_empty());
        assert_eq!(hist.0.counts().len(), 5);
    }

    #[test]
    fn push_folds_ambiguity_codes_and_lowercase_into_expected_buckets() {
        let mut hist = BaseContentHistogram::default();
        hist.push(b"ACGTRacgt");
        let totals = hist.totals();
        // A/C/G/T each upper + lower; 'R' (ambiguity code) folds into N
        assert_eq!(totals, [2, 2, 2, 2, 1]);
    }

    #[test]
    fn summary_table_none_when_empty() {
        assert!(BaseContentHistogram::default().summary_table().is_none());
    }

    #[test]
    fn summary_table_reports_base_composition() {
        let mut hist = BaseContentHistogram::default();
        hist.push(b"AACG");
        let summary = hist.summary_table().expect("non-empty histogram");
        assert!(summary.contains("| A | 2 | 50.00% |"));
        assert!(summary.contains("| C | 1 | 25.00% |"));
        assert!(summary.contains("| G | 1 | 25.00% |"));
        assert!(summary.contains("| T | 0 | 0.00% |"));
        assert!(summary.contains("| N | 0 | 0.00% |"));
    }

    #[test]
    fn ingest_merges_counts() {
        let mut a = BaseContentHistogram::default();
        let mut b = BaseContentHistogram::default();
        a.push(b"AA");
        b.push(b"CC");

        a.ingest(&mut b);

        assert_eq!(a.totals(), [2, 2, 0, 0, 0]);
        assert!(b.is_empty());
    }
}
