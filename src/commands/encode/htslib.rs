//! Encodes SAM/BAM/CRAM records with their tags.

use std::{
    borrow::Cow,
    collections::BTreeSet,
    io::Write,
    sync::{Arc, Mutex},
};

use binseq::{TagValue, Tags};
use log::warn;
use paraseq::{
    htslib::RefRecord,
    prelude::{PairedParallelProcessor, ParallelProcessor},
    rust_htslib::bam,
    IntoParaseqError, Record,
};

use super::processor::Encoder;

/// The tags of `rec` as BAM stores them.
fn aux_bytes(rec: &bam::Record) -> &[u8] {
    let raw = rec.inner();
    let core = &raw.core;
    let len = usize::try_from(raw.l_data).unwrap_or(0);
    if len == 0 {
        return &[];
    }
    // SAFETY: htslib keeps `l_data` initialized bytes at `data` while the record lives,
    // and `rec` is borrowed for as long as the slice
    let data = unsafe { std::slice::from_raw_parts(raw.data, len) };
    // name, CIGAR (u32 each), sequence (4 bits per base), qualities, then tags
    let seq_len = rec.seq_len();
    let start =
        usize::from(core.l_qname) + 4 * core.n_cigar as usize + seq_len.div_ceil(2) + seq_len;
    &data[start..]
}

/// The `@HD`, `@RG`, `@PG` and `@CO` lines of a SAM header. `@HD` loses its sort order and
/// grouping (`SO`, `GO`, `SS`), which a cbq file need not keep; `@SQ` describes alignments,
/// which cbq does not store.
pub fn header_lines(header: &[u8]) -> String {
    let text = String::from_utf8_lossy(header);
    if matches!(text, Cow::Owned(_)) {
        warn!("The SAM header is not valid UTF-8; storing it with replacement characters");
    }
    let no_order = |f: &&str| !["SO:", "GO:", "SS:"].iter().any(|k| f.starts_with(k));
    text.lines()
        .filter_map(|l| match l {
            _ if l.starts_with("@HD\t") => Some(
                l.split('\t')
                    .filter(no_order)
                    .collect::<Vec<_>>()
                    .join("\t"),
            ),
            _ if ["@RG\t", "@PG\t", "@CO\t"].iter().any(|k| l.starts_with(k)) => {
                Some(l.to_string())
            }
            _ => None,
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// Appends to `dst` (the first mate's tags) the tags of `mate` it does not have, and adds
/// the keys on which the two differ to `conflicts`.
fn merge_tags(
    dst: &mut Vec<u8>,
    mate: &[u8],
    conflicts: &mut BTreeSet<[u8; 2]>,
) -> binseq::Result<()> {
    let first = dst.clone();
    let first = Tags::parse(&first)?;
    let mut rest = mate;
    for tag in &Tags::parse(mate)? {
        let value_len = match (tag.value, rest[2]) {
            (TagValue::Char(_), _) | (TagValue::Int(_), b'c' | b'C') => 1,
            (TagValue::Int(_), b's' | b'S') => 2,
            (TagValue::Int(_) | TagValue::Float(_), _) => 4,
            (TagValue::String(s) | TagValue::Hex(s), _) => s.len() + 1,
            (TagValue::Array(a), _) => a.as_bytes().len() + 5,
        };
        let (entry, tail) = rest.split_at(3 + value_len);
        rest = tail;
        match first.get(&tag.key) {
            None => dst.extend_from_slice(entry),
            Some(value) if value != tag.value => {
                conflicts.insert(tag.key);
            }
            Some(_) => {}
        }
    }
    Ok(())
}

/// An [`Encoder`] that also stores the records' tags.
pub struct HtslibEncoder<W: Write + Send> {
    pub inner: Encoder<W>,
    keep_tags: bool,
    /// Tags of the current record
    tags: Vec<u8>,
    /// Keys on which some pair of mates differ
    t_conflicts: BTreeSet<[u8; 2]>,
    conflicts: Arc<Mutex<BTreeSet<[u8; 2]>>>,
}
impl<W: Write + Send> Clone for HtslibEncoder<W> {
    fn clone(&self) -> Self {
        Self {
            inner: self.inner.clone(),
            keep_tags: self.keep_tags,
            tags: Vec::new(),
            t_conflicts: BTreeSet::new(),
            conflicts: self.conflicts.clone(),
        }
    }
}
impl<W: Write + Send> HtslibEncoder<W> {
    pub fn new(inner: Encoder<W>, keep_tags: bool) -> Self {
        Self {
            inner,
            keep_tags,
            tags: Vec::new(),
            t_conflicts: BTreeSet::new(),
            conflicts: Arc::default(),
        }
    }

    /// Warns about the tags whose second-mate value was dropped from some record.
    pub fn warn_conflicts(&self) {
        let keys = self.conflicts.lock().unwrap();
        if !keys.is_empty() {
            let keys: Vec<_> = keys.iter().map(|k| String::from_utf8_lossy(k)).collect();
            warn!(
                "Mates differ on tags {}; kept the first mate's values",
                keys.join(", ")
            );
        }
    }

    /// Pushes a read, or a pair of mates, as one record.
    fn push(&mut self, records: &[RefRecord<'_>]) -> paraseq::Result<()> {
        self.tags.clear();
        let mut res = Ok(());
        if self.keep_tags {
            self.tags.extend_from_slice(aux_bytes(records[0].inner));
            if let Some(mate) = records.get(1) {
                let mate = aux_bytes(mate.inner);
                res = merge_tags(&mut self.tags, mate, &mut self.t_conflicts);
            }
        }
        res.and_then(|()| self.inner.process_records(records, &self.tags))
            .map_err(|e| match e {
                binseq::Error::MalformedTags(_) => paraseq::Error::Process(
                    format!(
                        "record `{}`: {e} (use --skip-tags to encode without tags)",
                        String::from_utf8_lossy(records[0].id())
                    )
                    .into(),
                ),
                e => e.into_paraseq_error(),
            })
    }

    fn batch_complete(&mut self) -> paraseq::Result<()> {
        self.inner
            .batch_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }

    fn thread_complete(&mut self) -> paraseq::Result<()> {
        self.conflicts.lock().unwrap().append(&mut self.t_conflicts);
        self.inner
            .thread_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
}

impl<W: Write + Send> ParallelProcessor<RefRecord<'_>> for HtslibEncoder<W> {
    fn process_record(&mut self, record: RefRecord<'_>) -> paraseq::Result<()> {
        self.push(&[record])
    }
    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.batch_complete()
    }
    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.inner
            .batch_released()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn requires_ordering(&self) -> bool {
        self.inner.ordered
    }
    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.thread_complete()
    }
}

impl<W: Write + Send> PairedParallelProcessor<RefRecord<'_>> for HtslibEncoder<W> {
    fn process_record_pair(
        &mut self,
        record1: RefRecord<'_>,
        record2: RefRecord<'_>,
    ) -> paraseq::Result<()> {
        self.push(&[record1, record2])
    }
    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.batch_complete()
    }
    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.inner
            .batch_released()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn requires_ordering(&self) -> bool {
        self.inner.ordered
    }
    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.thread_complete()
    }
}
