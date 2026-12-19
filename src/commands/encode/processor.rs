use std::{
    io::Write,
    sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    },
};

use binseq::{BinseqWriter, SequencingRecord, SequencingSegment, MAX_INLINE_SEGMENTS};
use paraseq::{
    prelude::{MultiParallelProcessor, PairedParallelProcessor, ParallelProcessor},
    IntoParaseqError,
};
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
    /// Thread-local record count for the encoder.
    t_count: usize,
    /// Thread-local skip count for the encoder.
    t_skip: usize,

    /// Global writer for the encoder.
    writer: Arc<Mutex<BinseqWriter<W>>>,
    /// Global record count for the encoder.
    count: Arc<AtomicUsize>,
    /// Global skip count for the encoder.
    skip: Arc<AtomicUsize>,

    /// Whether records are written in input order
    pub(super) ordered: bool,
    /// Turn of the cbq block `t_writer` still has to compress (ordered only)
    pending: Option<binseq::cbq::DeferredTurn>,
}
impl<W: Write + Send> Clone for Encoder<W> {
    fn clone(&self) -> Self {
        Self {
            t_writer: self.t_writer.clone(),
            t_count: self.t_count,
            t_skip: self.t_skip,
            writer: self.writer.clone(),
            count: self.count.clone(),
            skip: self.skip.clone(),
            ordered: self.ordered,
            pending: None,
        }
    }
}
impl<W: Write + Send> Encoder<W> {
    pub fn new(writer: BinseqWriter<W>) -> binseq::Result<Self> {
        let t_writer = writer.new_headless_buffer()?;
        Ok(Self {
            writer: Arc::new(Mutex::new(writer)),
            t_writer,
            t_count: 0,
            t_skip: 0,
            count: Arc::new(AtomicUsize::new(0)),
            skip: Arc::new(AtomicUsize::new(0)),
            ordered: false,
            pending: None,
        })
    }

    /// Write records in input order (paraseq input only).
    #[must_use]
    pub fn ordered(mut self, ordered: bool) -> Self {
        self.ordered = ordered;
        self
    }

    /// Push a record into the thread-local writer, counting it as written or skipped.
    fn push(&mut self, rec: &SequencingRecord<'_>) -> binseq::Result<()> {
        if self.t_writer.push(*rec)? {
            self.t_count += 1;
        } else {
            self.t_skip += 1;
        }
        Ok(())
    }

    /// Pushes the records of one spot, one segment each, with `tags` (BAM aux bytes).
    pub(super) fn process_records<Rf: paraseq::Record>(
        &mut self,
        records: &[Rf],
        tags: &[u8],
    ) -> binseq::Result<()> {
        with_spot(records, |rec| self.push(&rec.tags(tags)))
    }

    pub(super) fn batch_complete(&mut self) -> binseq::Result<()> {
        self.count.fetch_add(self.t_count, Ordering::Relaxed);
        self.skip.fetch_add(self.t_skip, Ordering::Relaxed);
        self.t_count = 0;
        self.t_skip = 0;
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

    /// Global `(written, skipped)` record counts.
    pub fn counts(&self) -> (usize, usize) {
        (
            self.count.load(Ordering::Relaxed),
            self.skip.load(Ordering::Relaxed),
        )
    }
}

impl<W: Write + Send, Rf: paraseq::Record> ParallelProcessor<Rf> for Encoder<W> {
    fn process_record(&mut self, record: Rf) -> paraseq::Result<()> {
        self.process_records(&[record], &[])
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.batch_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.batch_released()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn requires_ordering(&self) -> bool {
        self.ordered
    }
    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.thread_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
}

impl<W: Write + Send, Rf: paraseq::Record> PairedParallelProcessor<Rf> for Encoder<W> {
    fn process_record_pair(&mut self, record1: Rf, record2: Rf) -> paraseq::Result<()> {
        self.process_records(&[record1, record2], &[])
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.batch_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.batch_released()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn requires_ordering(&self) -> bool {
        self.ordered
    }
    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.thread_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
}
impl<W: Write + Send, Rf: paraseq::Record> MultiParallelProcessor<Rf> for Encoder<W> {
    fn process_multi_record(&mut self, records: &[Rf]) -> paraseq::Result<()> {
        self.process_records(records, &[])
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.batch_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn on_batch_released(&mut self) -> paraseq::Result<()> {
        self.batch_released()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
    fn requires_ordering(&self) -> bool {
        self.ordered
    }
    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.thread_complete()
            .map_err(IntoParaseqError::into_paraseq_error)
    }
}
impl<W: Write + Send> binseq::ParallelProcessor for Encoder<W> {
    fn process_record<R: binseq::BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        copy_record(&record, |rec| self.push(&rec))
    }
    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        self.batch_complete()
    }
    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        self.thread_complete()
    }
}
