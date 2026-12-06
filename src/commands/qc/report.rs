use std::{
    io::Write,
    path::Path,
    sync::{Arc, Mutex},
};

use anyhow::Result;
use binseq::{BinseqRecord, Segment};
use serde::Serialize;

use crate::commands::match_output;

/// `n` as a percentage of `total` (0 when `total` is 0).
pub fn pct(n: usize, total: usize) -> f64 {
    if total == 0 {
        0.0
    } else {
        (n as f64 / total as f64) * 100.0
    }
}

/// Writes `rows` as a tab-separated file with a header row.
pub fn write_tsv<W: Write, S: Serialize>(wtr: W, rows: impl IntoIterator<Item = S>) -> Result<()> {
    let mut ser = csv::WriterBuilder::default()
        .delimiter(b'\t')
        .from_writer(wtr);
    for row in rows {
        ser.serialize(row)?;
    }
    ser.flush()?;
    Ok(())
}

/// Adds `src` into `dst` element-wise and zeroes `src`.
pub fn add_assign(dst: &mut [usize], src: &mut [usize]) {
    for (d, s) in dst.iter_mut().zip(src) {
        *d += std::mem::take(s);
    }
}

/// `(total, mean, median, mode)` of a histogram indexed by value.
pub fn stats(counts: &[usize]) -> (usize, f64, usize, usize) {
    let total: usize = counts.iter().sum();
    if total == 0 {
        return (0, 0.0, 0, counts.len().saturating_sub(1));
    }
    let sum: usize = counts.iter().enumerate().map(|(v, &c)| v * c).sum();
    let half = total / 2;
    let mut cum = 0;
    let median = counts
        .iter()
        .position(|&c| {
            cum += c;
            cum > half
        })
        .unwrap_or(0);
    let mode = counts
        .iter()
        .enumerate()
        .max_by_key(|&(_, &c)| c)
        .map_or(0, |(v, _)| v);
    (total, sum as f64 / total as f64, median, mode)
}

/// A per-segment (R1, R2, ...) accumulator merged across threads.
pub trait Hist: Default {
    fn is_empty(&self) -> bool;
    /// Merges `other` into `self`, zeroing `other`.
    fn ingest(&mut self, other: &mut Self);
    fn serialize_to<W: Write>(&self, wtr: &mut W) -> Result<()>;
    fn summary_table(&self) -> Option<String>;
    /// Headline stats as structured JSON (same numbers as `summary_table`, unrounded).
    fn json(&self) -> Option<serde_json::Value>;
}

/// `R1`, `R2`, ... for segment `i`.
fn label(i: usize) -> String {
    format!("R{}", i + 1)
}

/// Thread-local (`t`) and shared (`g`) accumulators, one per segment of the
/// records (R1, R2, an index read, ...). Cloning shares `g` and starts with
/// fresh `t`.
#[derive(Default)]
pub struct PerSegment<H> {
    t: Vec<H>,
    g: Arc<Mutex<Vec<H>>>,
}
impl<H: Hist> Clone for PerSegment<H> {
    fn clone(&self) -> Self {
        Self {
            t: Vec::new(),
            g: Arc::clone(&self.g),
        }
    }
}
impl<H: Hist> PerSegment<H> {
    /// Feeds every segment of `record` to its accumulator with `f`.
    pub fn push<R: BinseqRecord>(&mut self, record: &R, mut f: impl FnMut(&mut H, Segment<'_, R>)) {
        let n = record.num_segments();
        if self.t.len() < n {
            self.t.resize_with(n, H::default);
        }
        for (h, seg) in self.t.iter_mut().zip(record.segments()) {
            f(h, seg);
        }
    }

    /// Merges this thread's accumulators into the shared ones.
    pub fn sync_final(&mut self) {
        let mut g = self.g.lock().unwrap();
        if g.len() < self.t.len() {
            g.resize_with(self.t.len(), H::default);
        }
        for (g, t) in g.iter_mut().zip(&mut self.t) {
            g.ingest(t);
        }
    }

    /// Runs `f` on each non-empty segment with its `R1`/`R2`/... label.
    pub fn each(&self, mut f: impl FnMut(&H, &str) -> Result<()>) -> Result<()> {
        let g = self.g.lock().unwrap();
        for (i, h) in g.iter().enumerate() {
            if !h.is_empty() {
                f(h, &label(i))?;
            }
        }
        Ok(())
    }

    /// Writes `{stem}_R1.tsv`, `{stem}_R2.tsv`, ... into `outdir` for each non-empty segment.
    pub fn write(&self, outdir: &Path, stem: &str) -> Result<()> {
        self.each(|h, side| {
            let mut handle = match_output(Some(outdir.join(format!("{stem}_{side}.tsv"))))?;
            h.serialize_to(&mut handle)
        })
    }

    /// Maps `f` over the shared accumulators, one value per segment.
    pub fn map<T>(&self, f: impl Fn(&H) -> T) -> Vec<T> {
        self.g.lock().unwrap().iter().map(f).collect()
    }

    /// `{"R1": …, "R2": …}` for each segment with a JSON value; `Null` if none has one.
    pub fn json(&self) -> serde_json::Value {
        segments_json(self.map(H::json))
    }

    pub fn summarize(&self, title: &str) -> String {
        segments_section(title, self.map(H::summary_table))
    }
}

/// Combines per-segment values into `{"R1": …, "R2": …}`; `Null` if all are `None`.
pub fn segments_json(values: Vec<Option<serde_json::Value>>) -> serde_json::Value {
    let map: serde_json::Map<_, _> = values
        .into_iter()
        .enumerate()
        .filter_map(|(i, v)| v.map(|v| (label(i), v)))
        .collect();
    if map.is_empty() {
        serde_json::Value::Null
    } else {
        map.into()
    }
}

/// Renders a markdown table. Returns an empty string if `rows` is empty, so
/// callers can unconditionally splice the result into a report without an
/// extra emptiness check.
pub fn table(headers: &[&str], rows: &[Vec<String>]) -> String {
    use std::fmt::Write as _;

    if rows.is_empty() {
        return String::new();
    }

    let mut out = format!("| {} |\n", headers.join(" | "));
    let _ = writeln!(
        out,
        "|{}|",
        headers.iter().map(|_| "---").collect::<Vec<_>>().join("|")
    );
    for row in rows {
        let _ = writeln!(out, "| {} |", row.join(" | "));
    }
    out
}

/// Wraps a module's already-rendered per-segment summary bodies under one
/// heading. `None` means that segment had no data to report. Sub-headings
/// (`### R1`, `### R2`, ...) are only added when more than one segment has a
/// body. Returns an empty string if none has, so callers can splice the result
/// in unconditionally.
pub fn segments_section(title: &str, bodies: Vec<Option<String>>) -> String {
    let split = bodies.iter().flatten().count() > 1;
    let mut out = String::new();
    for (i, body) in bodies.into_iter().enumerate() {
        let Some(body) = body else { continue };
        if out.is_empty() {
            out = format!("## {title}\n\n");
        }
        if split {
            out.push_str("### ");
            out.push_str(&label(i));
            out.push_str("\n\n");
        }
        out.push_str(&body);
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_with_no_rows_is_empty() {
        assert_eq!(table(&["A", "B"], &[]), "");
    }

    #[test]
    fn table_renders_header_separator_and_rows() {
        let rows = vec![
            vec!["1".to_string(), "2".to_string()],
            vec!["3".to_string(), "4".to_string()],
        ];
        assert_eq!(
            table(&["A", "B"], &rows),
            "| A | B |\n|---|---|\n| 1 | 2 |\n| 3 | 4 |\n"
        );
    }

    #[test]
    fn segments_section_with_neither_side_is_empty() {
        assert_eq!(segments_section("Title", vec![None, None]), "");
    }

    #[test]
    fn segments_section_primary_only_has_no_r1_r2_headings() {
        let out = segments_section("Title", vec![Some("body\n".to_string()), None]);
        assert!(out.contains("## Title"));
        assert!(out.contains("body"));
        assert!(!out.contains("### R1"));
        assert!(!out.contains("### R2"));
    }

    #[test]
    fn segments_section_extended_only_has_no_r1_r2_headings() {
        let out = segments_section("Title", vec![None, Some("body\n".to_string())]);
        assert!(out.contains("## Title"));
        assert!(out.contains("body"));
        assert!(!out.contains("### R1"));
        assert!(!out.contains("### R2"));
    }

    #[test]
    fn segments_section_both_sides_split_r1_before_r2() {
        let out = segments_section(
            "Title",
            vec![
                Some("primary body\n".to_string()),
                Some("extended body\n".to_string()),
            ],
        );
        assert!(out.contains("primary body"));
        assert!(out.contains("extended body"));
        assert!(out.find("### R1").unwrap() < out.find("### R2").unwrap());
    }
}
