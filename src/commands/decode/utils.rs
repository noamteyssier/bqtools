use std::io::Write;

use anyhow::Result;
use binseq::BinseqRecord;

use crate::cli::FileFormat;
use crate::types::BoxedWriter;

/// Placeholder quality (`?`, Phred 30) of length `len`, growing `buf` as needed.
pub fn fill_qual(buf: &mut Vec<u8>, len: usize) -> &[u8] {
    if buf.len() < len {
        buf.resize(len, b'?');
    }
    &buf[..len]
}

pub enum SplitWriter {
    Interleaved {
        inner: BoxedWriter,
    },
    /// One output per segment
    Split(Vec<BoxedWriter>),
}
impl SplitWriter {
    /// Number of per-segment outputs (0 when interleaved).
    pub fn num_parts(&self) -> usize {
        match self {
            Self::Interleaved { .. } => 0,
            Self::Split(parts) => parts.len(),
        }
    }

    /// Write one batch: each part to its output when split, `mixed` when interleaved.
    pub fn write_batch(&mut self, batch: &Batch) -> std::io::Result<()> {
        match self {
            Self::Interleaved { inner } => inner.write_all(&batch.mixed)?,
            Self::Split(parts) => {
                for (w, buf) in parts.iter_mut().zip(&batch.parts) {
                    w.write_all(buf)?;
                }
            }
        }
        self.flush()
    }

    pub fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Self::Interleaved { inner } => inner.flush(),
            Self::Split(parts) => parts.iter_mut().try_for_each(Write::flush),
        }
    }
}

// ANSI red + bold, and reset
const RED_BOLD: &[u8] = b"\x1b[31;1m";
const RESET: &[u8] = b"\x1b[0m";

/// Half-open `(start, end)` span of a hit within a sequence.
type Interval = (usize, usize);

/// Sorts `matches` and merges overlapping or touching intervals in place.
fn merge_matches(matches: &mut Vec<Interval>) {
    matches.sort_unstable();
    let mut write = 0;
    for read in 1..matches.len() {
        if matches[read].0 <= matches[write].1 {
            matches[write].1 = matches[write].1.max(matches[read].1);
        } else {
            write += 1;
            matches[write] = matches[read];
        }
    }
    matches.truncate((write + 1).min(matches.len()));
}

/// Writes `buffer`, wrapping each span of `hits` (if any) in color codes.
fn write_marked<W: Write>(
    writer: &mut W,
    buffer: &[u8],
    hits: Option<&mut Vec<Interval>>,
) -> std::io::Result<()> {
    let Some(hits) = hits else {
        return writer.write_all(buffer);
    };
    merge_matches(hits);
    let mut pos = 0;
    for &(start, end) in hits.iter() {
        writer.write_all(&buffer[pos..start])?;
        writer.write_all(RED_BOLD)?;
        writer.write_all(&buffer[start..end])?;
        writer.write_all(RESET)?;
        pos = end;
    }
    writer.write_all(&buffer[pos..])
}

/// One read of a record: its header, sequence and (at least as long) quality.
#[derive(Clone, Copy)]
pub struct SeqRead<'a> {
    pub header: &'a [u8],
    pub seq: &'a [u8],
    pub qual: &'a [u8],
}

/// Writes `read`, coloring the `hits` in its sequence and quality if given.
pub fn write_record<W: Write>(
    writer: &mut W,
    read: SeqRead,
    hits: Option<&mut Vec<Interval>>,
    format: FileFormat,
) -> Result<(), std::io::Error> {
    let (head, mid): (&[u8], &[u8]) = match format {
        FileFormat::Fasta => (b">", b"\n"),
        FileFormat::Fastq => (b"@", b"\n"),
        FileFormat::Tsv => (b"", b"\t"),
        FileFormat::Bam => unimplemented!("Cannot write BAM record from here"),
    };
    writer.write_all(head)?;
    writer.write_all(read.header)?;
    writer.write_all(mid)?;
    if format == FileFormat::Fastq {
        // the same hits color both lines
        let mut hits = hits;
        write_marked(writer, read.seq, hits.as_deref_mut())?;
        writer.write_all(b"\n+\n")?;
        write_marked(writer, &read.qual[..read.seq.len()], hits)?;
    } else {
        write_marked(writer, read.seq, hits)?;
    }
    writer.write_all(b"\n")
}

/// A thread-local buffer of records waiting to be written by a [`SplitWriter`].
#[derive(Clone, Default)]
pub struct Batch {
    /// Interleaved records, or singlets
    mixed: Vec<u8>,
    /// One buffer per segment when writing to split files
    parts: Vec<Vec<u8>>,
    /// Placeholder qualities for records without them
    qual: Vec<u8>,
}
impl Batch {
    pub fn new(writer: &SplitWriter) -> Self {
        Self {
            mixed: Vec::new(),
            parts: vec![Vec::new(); writer.num_parts()],
            qual: Vec::new(),
        }
    }

    pub fn clear(&mut self) {
        self.mixed.clear();
        self.parts.iter_mut().for_each(Vec::clear);
    }

    /// Appends the segments of `record` selected by `mask`, each to its own output when
    /// split, else to the interleaved one; segment `i` is colored with `hits[i]` if given.
    pub fn push_record<R: BinseqRecord>(
        &mut self,
        record: &R,
        mask: &[bool],
        mut hits: Option<&mut [Vec<Interval>]>,
        format: FileFormat,
    ) -> std::io::Result<()> {
        let has_quality = record.has_quality();
        for seg in record.segments().filter(|seg| mask[seg.index()]) {
            let i = seg.index();
            let read = SeqRead {
                header: seg.header(),
                seq: seg.seq(),
                qual: if has_quality {
                    seg.qual()
                } else {
                    fill_qual(&mut self.qual, seg.len())
                },
            };
            let buf = self.parts.get_mut(i).unwrap_or(&mut self.mixed);
            write_record(buf, read, hits.as_deref_mut().map(|h| &mut h[i]), format)?;
        }
        Ok(())
    }
}
