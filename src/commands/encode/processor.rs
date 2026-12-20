use std::{io::Write, sync::Arc};

use binseq::{BinseqWriter, SequencingRecord, SequencingSegment, MAX_INLINE_SEGMENTS};
use std::sync::Mutex;

use crate::commands::utils::{copy_record, with_segments};

/// Calls `f` with a record of the FASTX `records` of one spot, one segment each.
pub fn with_spot<Rf: paraseq::Record, T>(
    records: &[Rf],
    f: impl FnOnce(SequencingRecord<'_>) -> T,
) -> T {
    // paraseq spots hold at most MAX_ARITY (8) records, so no allocation per record
    let seqs: [_; MAX_INLINE_SEGMENTS] =
        std::array::from_fn(|i| records.get(i).map(paraseq::Record::seq));
    let seg = |i: usize| {
        SequencingSegment::new(seqs[i].as_deref().unwrap_or_default())
            .opt_qual(records[i].qual())
            .header(records[i].id())
    };
    with_segments(records.len(), seg, None, f)
}

pub struct Encoder<W: Write + Send> {
    /// Thread-local writer for the encoder.
    t_writer: BinseqWriter<Vec<u8>>,

    /// Global writer for the encoder.
    writer: Arc<Mutex<BinseqWriter<W>>>,

    /// Whether records are written in input order
    pub(super) ordered: bool,
    /// Turn of the cbq block `t_writer` still has to compress (ordered only)
    pending: Option<binseq::cbq::DeferredTurn>,

    /// Segments of each BINSEQ record to write (`None`: every one)
    keep: Option<Arc<[usize]>>,
}
impl<W: Write + Send> Clone for Encoder<W> {
    fn clone(&self) -> Self {
        Self {
            t_writer: self.t_writer.clone(),
            writer: self.writer.clone(),
            ordered: self.ordered,
            pending: None,
            keep: self.keep.clone(),
        }
    }
}
impl<W: Write + Send> Encoder<W> {
    pub fn new(writer: BinseqWriter<W>) -> binseq::Result<Self> {
        let t_writer = writer.new_headless_buffer()?;
        Ok(Self {
            writer: Arc::new(Mutex::new(writer)),
            t_writer,
            ordered: false,
            pending: None,
            keep: None,
        })
    }

    /// Write only these segments of each BINSEQ record (`None`: every one).
    #[must_use]
    pub fn keep(mut self, keep: Option<Arc<[usize]>>) -> Self {
        self.keep = keep;
        self
    }

    /// Write records in input order (paraseq input only).
    #[must_use]
    pub fn ordered(mut self, ordered: bool) -> Self {
        self.ordered = ordered;
        self
    }

    /// Push a record into the thread-local writer.
    fn push(&mut self, rec: &SequencingRecord<'_>) -> binseq::Result<()> {
        self.t_writer.push(*rec).map(drop)
    }

    /// Pushes the records of one spot, one segment each, with `tags` (BAM aux bytes).
    #[cfg(feature = "htslib")]
    pub(super) fn process_records<Rf: paraseq::Record>(
        &mut self,
        records: &[Rf],
        tags: &[u8],
    ) -> binseq::Result<()> {
        with_spot(records, |rec| self.push(&rec.tags(tags)))
    }

    pub(super) fn batch_complete(&mut self) -> binseq::Result<()> {
        let mut writer = self.writer.lock().unwrap();
        match (&mut *writer, &mut self.t_writer) {
            // runs in batch order: only move records here, compress in `batch_released`
            (BinseqWriter::Cbq(w), BinseqWriter::Cbq(t)) if self.ordered => {
                self.pending = w.ingest_deferred(t)?;
                Ok(())
            }
            (w, t) if self.ordered => w.ingest(t),
            (w, t) => w.ingest_completed(t),
        }
    }

    /// Compresses the block `batch_complete` handed this thread, off the writer's lock and
    /// after later batches were let through, and hands it back to be written in turn.
    pub(super) fn batch_released(&mut self) -> binseq::Result<()> {
        let (Some(turn), BinseqWriter::Cbq(t)) = (self.pending.take(), &mut self.t_writer) else {
            return Ok(());
        };
        t.flush()?;
        match &mut *self.writer.lock().unwrap() {
            BinseqWriter::Cbq(w) => w.submit(turn, t),
            _ => unreachable!("pending turns come from cbq writers"),
        }
    }

    pub(super) fn thread_complete(&mut self) -> binseq::Result<()> {
        self.batch_released()?;
        self.writer.lock().unwrap().ingest(&mut self.t_writer)
    }

    pub fn finish(&mut self) -> binseq::Result<()> {
        self.writer.lock().unwrap().finish()
    }
}

impl<W: Write + Send> binseq::ParallelProcessor for Encoder<W> {
    fn process_record<R: binseq::BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        let keep = self.keep.clone();
        copy_record(&record, keep.as_deref(), |rec| self.push(&rec))
    }
    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        self.batch_complete()
    }
    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        self.thread_complete()
    }
}
