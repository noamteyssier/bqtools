use crate::commands::utils::mate;
use std::{io::Write, path::Path};

use anyhow::Result;
use binseq::BinseqRecord;
use hashbrown::HashMap;
use log::trace;
use serde::Serialize;
use serde_json::{json, Value};

use super::report::{dual_section, pct, sides_json, table, write_tsv, Hist, Pair};
use crate::{cli::QcOptions, commands::match_output};

/// FastQC-style duplication level buckets: exact counts 1-9, then cumulative
/// thresholds beyond that.
const LEVELS: &[usize] = &[
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 50, 100, 500, 1000, 5000, 10000,
];
const LABELS: &[&str] = &[
    "1", "2", "3", "4", "5", "6", "7", "8", "9", ">10", ">50", ">100", ">500", ">1k", ">5k", ">10k",
];

/// Max number of overrepresented sequences shown in the summary report (the
/// full list still goes to the TSV).
const OVERREPRESENTED_SUMMARY_LIMIT: usize = 5;

/// Truncates a sequence for display in the summary report so a single long
/// read doesn't blow out the table width.
fn truncate_sequence(seq: &[u8]) -> String {
    const MAX_LEN: usize = 40;
    let seq = String::from_utf8_lossy(seq);
    if seq.len() > MAX_LEN {
        format!("{}...", &seq[..MAX_LEN])
    } else {
        seq.into_owned()
    }
}

/// One row of the duplication-level report (see [`LEVELS`]/[`LABELS`]).
///
/// A read that occurs `N` times in the sample contributes **one** unit to
/// the `distinct_*` columns (it's one distinct sequence) but **`N`** units
/// to the `total_*` columns (it's `N` of the sampled reads). So a file
/// dominated by a handful of highly-duplicated sequences shows up as low
/// counts/percentages in `distinct_*` but high counts/percentages in
/// `total_*` for the same bucket.
#[derive(Serialize)]
struct DuplicationRecord {
    /// Duplication level bucket this row summarizes (exact counts `1`-`9`,
    /// then cumulative thresholds: `>10`, `>50`, ..., `>10k`).
    level: &'static str,
    /// Number of distinct (unique) sequences whose occurrence count falls
    /// in this bucket.
    distinct_count: usize,
    /// `distinct_count` as a percentage of all distinct sequences sampled.
    distinct_pct: f64,
    /// Total sampled reads accounted for by sequences in this bucket, i.e.
    /// `sum(occurrence count)` over every distinct sequence in the bucket.
    total_count: usize,
    /// `total_count` as a percentage of all sampled reads.
    total_pct: f64,
}

/// One row of the overrepresented-sequences report: a single exact sequence
/// that met the configured overrepresented threshold, sorted most-frequent
/// first.
#[derive(Serialize)]
struct OverrepresentedRecord {
    sequence: String,
    /// Number of sampled reads with this exact sequence.
    count: usize,
    /// `count` as a percentage of all sampled reads.
    pct: f64,
}

/// Counts exact-sequence occurrences.
///
/// Keyed on the sequence itself (not a hash of it), so counts can never be
/// corrupted by a hash collision - two entries only ever merge because the
/// bytes are actually identical.
#[derive(Clone, Default)]
struct DuplicationCounter {
    inner: HashMap<Box<[u8]>, u32>,
}
impl DuplicationCounter {
    fn push(&mut self, seq: &[u8]) {
        if let Some(count) = self.inner.get_mut(seq) {
            *count += 1;
        } else {
            self.inner.insert(seq.into(), 1);
        }
    }

    /// Sequences at or above `threshold_pct` of the sample, most frequent
    /// first, paired with their percentage.
    fn overrepresented(&self, threshold_pct: f64) -> Vec<(&[u8], usize, f64)> {
        let total_reads: usize = self.inner.values().map(|&count| count as usize).sum();

        let mut overrepresented: Vec<(&[u8], usize, f64)> = self
            .inner
            .iter()
            .map(|(seq, &count)| {
                (
                    seq.as_ref(),
                    count as usize,
                    pct(count as usize, total_reads),
                )
            })
            .filter(|&(_, _, pct)| pct >= threshold_pct)
            .collect();
        overrepresented.sort_unstable_by_key(|&(_, count, _)| std::cmp::Reverse(count));
        overrepresented
    }

    /// Writes the overrepresented-sequences report (see [`Self::overrepresented`]).
    /// This is the same underlying counts as [`Self::serialize_levels_to`],
    /// just filtered and listed individually instead of bucketed.
    fn serialize_overrepresented_to<W: Write>(
        &self,
        wtr: &mut W,
        threshold_pct: f64,
    ) -> Result<()> {
        write_tsv(
            wtr,
            self.overrepresented(threshold_pct)
                .into_iter()
                .map(|(seq, count, pct)| OverrepresentedRecord {
                    sequence: String::from_utf8_lossy(seq).into_owned(),
                    count,
                    pct,
                }),
        )
    }

    fn total_reads(&self) -> usize {
        self.inner.values().map(|&count| count as usize).sum()
    }

    /// Top overrepresented sequences (most frequent first), capped at
    /// [`OVERREPRESENTED_SUMMARY_LIMIT`] for the summary report.
    fn overrepresented_table(&self, threshold_pct: f64) -> Option<String> {
        let overrepresented = self.overrepresented(threshold_pct);
        if overrepresented.is_empty() {
            return None;
        }
        let rows = overrepresented
            .into_iter()
            .take(OVERREPRESENTED_SUMMARY_LIMIT)
            .map(|(seq, count, pct)| {
                vec![
                    truncate_sequence(seq),
                    count.to_string(),
                    format!("{pct:.3}%"),
                ]
            })
            .collect::<Vec<_>>();
        Some(table(&["Sequence", "Count", "Pct"], &rows))
    }
}
impl Hist for DuplicationCounter {
    fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Merges `other`'s counts into `self`, consuming `other`.
    ///
    /// This runs once per thread at `sync_final` (not per batch), by which
    /// point `other` (a thread's local counts) is done accumulating for
    /// good - a plain drain is correct and there's no reason to keep its
    /// keys around for reuse.
    fn ingest(&mut self, other: &mut Self) {
        for (seq, count) in other.inner.drain() {
            *self.inner.entry(seq).or_insert(0) += count;
        }
    }

    /// Writes the bucketed duplication-level report (see [`DuplicationRecord`]).
    fn serialize_to<W: Write>(&self, wtr: &mut W) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }

        let mut distinct_buckets = vec![0usize; LEVELS.len()];
        let mut total_buckets = vec![0usize; LEVELS.len()];
        let total_distinct = self.inner.len();
        let total_reads: usize = self.inner.values().map(|&count| count as usize).sum();

        for &count in self.inner.values() {
            let count = count as usize;
            let idx = LEVELS.iter().rposition(|&lvl| lvl <= count).unwrap_or(0);
            distinct_buckets[idx] += 1;
            total_buckets[idx] += count;
        }

        write_tsv(
            wtr,
            LABELS
                .iter()
                .enumerate()
                .map(|(idx, &level)| DuplicationRecord {
                    level,
                    distinct_count: distinct_buckets[idx],
                    distinct_pct: pct(distinct_buckets[idx], total_distinct),
                    total_count: total_buckets[idx],
                    total_pct: pct(total_buckets[idx], total_reads),
                }),
        )
    }

    fn summary_table(&self) -> Option<String> {
        if self.is_empty() {
            return None;
        }
        let distinct = self.inner.len();
        let total = self.total_reads();
        Some(table(
            &["Metric", "Value"],
            &[
                vec!["Sampled Reads".into(), total.to_string()],
                vec!["Distinct Sequences".into(), distinct.to_string()],
                vec!["Pct Unique".into(), format!("{:.2}%", pct(distinct, total))],
            ],
        ))
    }

    fn json(&self) -> Option<Value> {
        if self.is_empty() {
            return None;
        }
        let distinct = self.inner.len();
        let total = self.total_reads();
        Some(json!({
            "sampled_reads": total,
            "distinct": distinct,
            "pct_unique": pct(distinct, total),
        }))
    }
}

#[derive(Clone)]
pub struct SequenceDuplicationLevels {
    /// Only records with `index() < sample_end` are counted, i.e. the first
    /// `--dup-sample-size` records of the processed span. `None` means unlimited.
    sample_end: Option<usize>,
    /// Whether to write the bucketed duplication-level report.
    emit_levels: bool,
    /// Whether to write the overrepresented-sequences report.
    emit_overrepresented: bool,
    /// Minimum percentage of sampled reads a sequence must represent to be
    /// flagged as overrepresented.
    overrepresented_threshold: f64,
    counts: Pair<DuplicationCounter>,
}
impl SequenceDuplicationLevels {
    /// Both `emit_levels` and `emit_overrepresented` read from the same
    /// underlying per-sequence counts, so this module only needs
    /// constructing once even when both reports are wanted.
    pub fn new(opts: &QcOptions, span_start: usize) -> Self {
        Self {
            // record indices are file-global, so offset the limit by the span start
            sample_end: (opts.dup_sample_size > 0).then(|| span_start + opts.dup_sample_size),
            emit_levels: !opts.skip_dup_levels,
            emit_overrepresented: !opts.skip_overrepresented,
            overrepresented_threshold: opts.overrepresented_threshold,
            counts: Pair::default(),
        }
    }
}
impl SequenceDuplicationLevels {
    pub fn push<R: BinseqRecord>(&mut self, record: &R) {
        if self
            .sample_end
            .is_some_and(|end| record.index() as usize >= end)
        {
            return;
        }
        self.counts.t[0].push(record.seg_seq(0));
        if record.num_segments() > 1 {
            self.counts.t[1].push(mate(record, BinseqRecord::seg_seq));
        }
    }

    pub fn sync_final(&mut self) {
        self.counts.sync_final();
    }

    pub fn finish(&mut self, outdir: &Path) -> Result<()> {
        if self.emit_levels {
            self.counts.write(outdir, "duplication_levels")?;
        }
        if self.emit_overrepresented {
            self.counts.each(|counter, side| {
                if counter
                    .overrepresented(self.overrepresented_threshold)
                    .is_empty()
                {
                    trace!(
                        "No {side} sequences met the overrepresented threshold ({}%)",
                        self.overrepresented_threshold
                    );
                    return Ok(());
                }
                let mut handle = match_output(Some(
                    outdir.join(format!("overrepresented_sequences_{side}.tsv")),
                ))?;
                counter.serialize_overrepresented_to(&mut handle, self.overrepresented_threshold)
            })?;
        }

        Ok(())
    }

    pub fn json(&self) -> Value {
        let mut out = serde_json::Map::new();
        if self.emit_levels {
            out.insert("levels".into(), self.counts.json());
        }
        if self.emit_overrepresented {
            let (p, x) = self.counts.map(|c| {
                let rows: Vec<Value> = c
                    .overrepresented(self.overrepresented_threshold)
                    .into_iter()
                    .map(|(seq, count, pct)| {
                        json!({"sequence": String::from_utf8_lossy(seq), "count": count, "pct": pct})
                    })
                    .collect();
                (!rows.is_empty()).then(|| Value::from(rows))
            });
            out.insert("overrepresented".into(), sides_json(p, x));
        }
        out.retain(|_, v| !v.is_null());
        if out.is_empty() {
            Value::Null
        } else {
            out.into()
        }
    }

    pub fn summarize(&self) -> String {
        let mut out = String::new();

        if self.emit_levels {
            out.push_str(&self.counts.summarize("Sequence Duplication Levels"));
        }

        if self.emit_overrepresented {
            let (primary, extended) = self
                .counts
                .map(|c| c.overrepresented_table(self.overrepresented_threshold));
            let section = dual_section("Overrepresented Sequences", primary, extended);
            if !section.is_empty() {
                if !out.is_empty() {
                    out.push('\n');
                }
                out.push_str(&section);
            }
        }

        out
    }
}

#[cfg(test)]
// Expected values below are exact (small-integer division that lands on a
// representable value), so strict float equality is correct here.
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn pct_handles_zero_total() {
        assert_eq!(pct(5, 0), 0.0);
    }

    #[test]
    fn pct_computes_percentage() {
        assert_eq!(pct(1, 4), 25.0);
    }

    #[test]
    fn truncate_sequence_passes_through_short_sequences() {
        assert_eq!(truncate_sequence(b"ACGT"), "ACGT");
    }

    #[test]
    fn truncate_sequence_truncates_long_sequences() {
        let long = vec![b'A'; 50];
        assert_eq!(truncate_sequence(&long), format!("{}...", "A".repeat(40)));
    }

    #[test]
    fn counter_starts_empty() {
        assert!(DuplicationCounter::default().is_empty());
    }

    #[test]
    fn push_counts_exact_sequence_occurrences() {
        let mut counter = DuplicationCounter::default();
        counter.push(b"ACGT");
        counter.push(b"ACGT");
        counter.push(b"TTTT");
        assert!(!counter.is_empty());
        assert_eq!(counter.inner.len(), 2);
        assert_eq!(counter.total_reads(), 3);
    }

    #[test]
    fn ingest_merges_and_drains_source() {
        let mut a = DuplicationCounter::default();
        let mut b = DuplicationCounter::default();
        a.push(b"ACGT");
        b.push(b"ACGT");
        b.push(b"TTTT");

        a.ingest(&mut b);

        assert_eq!(a.total_reads(), 3);
        assert_eq!(a.inner.len(), 2);
        assert!(b.is_empty());
    }

    #[test]
    fn summary_table_none_when_empty() {
        assert!(DuplicationCounter::default().summary_table().is_none());
    }

    #[test]
    fn summary_table_reports_distinct_and_unique_pct() {
        let mut counter = DuplicationCounter::default();
        counter.push(b"ACGT");
        counter.push(b"ACGT");
        counter.push(b"TTTT");
        let summary = counter.summary_table().expect("non-empty counter");
        assert!(summary.contains("| Sampled Reads | 3 |"));
        assert!(summary.contains("| Distinct Sequences | 2 |"));
        assert!(summary.contains("66.67%"));
    }

    #[test]
    fn overrepresented_filters_by_threshold_and_sorts_descending() {
        let mut counter = DuplicationCounter::default();
        for _ in 0..8 {
            counter.push(b"COMMON");
        }
        for _ in 0..2 {
            counter.push(b"RARE");
        }
        counter.push(b"SINGLETON");

        // total = 11 reads; 50% threshold only keeps COMMON (8/11 ~= 72.7%)
        let over = counter.overrepresented(50.0);
        assert_eq!(over.len(), 1);
        assert_eq!(over[0].0, b"COMMON".as_slice());
        assert_eq!(over[0].1, 8);

        // lower threshold keeps both, sorted most-frequent first
        let over = counter.overrepresented(10.0);
        assert_eq!(over.len(), 2);
        assert_eq!(over[0].0, b"COMMON".as_slice());
        assert_eq!(over[1].0, b"RARE".as_slice());
    }

    #[test]
    fn overrepresented_table_none_when_nothing_meets_threshold() {
        let mut counter = DuplicationCounter::default();
        counter.push(b"ACGT");
        assert!(counter.overrepresented_table(150.0).is_none());
    }

    #[test]
    fn overrepresented_table_caps_at_summary_limit() {
        let mut counter = DuplicationCounter::default();
        for i in 0..(OVERREPRESENTED_SUMMARY_LIMIT + 3) {
            let seq = format!("SEQ{i}");
            for _ in 0..(OVERREPRESENTED_SUMMARY_LIMIT + 3 - i) {
                counter.push(seq.as_bytes());
            }
        }
        let rendered = counter.overrepresented_table(0.0).expect("non-empty");
        let row_count = rendered.lines().count() - 2; // minus header + separator
        assert_eq!(row_count, OVERREPRESENTED_SUMMARY_LIMIT);
    }
}
