use std::{
    borrow::Cow,
    io::Write,
    sync::{
        atomic::{AtomicUsize, Ordering},
        Arc, Mutex,
    },
};

use binseq::{
    utils::reverse_complement, BinseqRecord, BinseqWriter, ParallelProcessor, SequencingSegment,
};

use crate::commands::utils::with_segments;

/// Returns the sequence and quality, reverse complemented / reversed when `rc` is set.
fn orient<'a>(
    seq: &'a [u8],
    qual: Option<&'a [u8]>,
    rc: bool,
) -> (Cow<'a, [u8]>, Option<Cow<'a, [u8]>>) {
    if !rc {
        return (seq.into(), qual.map(Into::into));
    }
    let mut seq = seq.to_vec();
    reverse_complement(&mut seq);
    let qual = qual.map(|q| q.iter().rev().copied().collect());
    (seq.into(), qual)
}

pub struct RevCompProcessor<W: Write + Send> {
    /// Which segments to reverse complement
    mask: Arc<[bool]>,
    /// Which segments to write (`None`: every one)
    keep: Option<Arc<[usize]>>,

    /// Thread-local writer for the processor
    t_writer: BinseqWriter<Vec<u8>>,
    t_count: usize,

    /// Global writer for the processor
    writer: Arc<Mutex<BinseqWriter<W>>>,
    /// Global record count
    count: Arc<AtomicUsize>,
}
impl<W: Write + Send> Clone for RevCompProcessor<W> {
    fn clone(&self) -> Self {
        Self {
            mask: Arc::clone(&self.mask),
            keep: self.keep.clone(),
            t_writer: self.t_writer.clone(),
            t_count: 0,
            writer: self.writer.clone(),
            count: self.count.clone(),
        }
    }
}
impl<W: Write + Send> RevCompProcessor<W> {
    pub fn new(
        writer: BinseqWriter<W>,
        mask: Vec<bool>,
        keep: Option<Arc<[usize]>>,
    ) -> binseq::Result<Self> {
        let t_writer = writer.new_headless_buffer()?;
        Ok(Self {
            mask: mask.into(),
            keep,
            t_writer,
            t_count: 0,
            writer: Arc::new(Mutex::new(writer)),
            count: Arc::new(AtomicUsize::new(0)),
        })
    }

    pub fn finish(&mut self) -> binseq::Result<()> {
        self.writer.lock().unwrap().finish()
    }

    pub fn get_global_record_count(&self) -> usize {
        self.count.load(Ordering::Relaxed)
    }
}

impl<W: Write + Send> ParallelProcessor for RevCompProcessor<W> {
    fn process_record<B: BinseqRecord>(&mut self, record: B) -> binseq::Result<()> {
        let has_quality = record.has_quality();
        let oriented: Vec<_> = record
            .segments()
            .map(|seg| {
                let rc = self.mask[seg.index()];
                orient(seg.seq(), has_quality.then(|| seg.qual()), rc)
            })
            .collect();
        let keep = self.keep.as_deref();
        let seg = |j: usize| {
            let i = keep.map_or(j, |k| k[j]);
            let (seq, qual) = &oriented[i];
            SequencingSegment::new(seq)
                .opt_qual(qual.as_deref())
                .header(record.seg_header(i))
        };
        let n = keep.map_or(oriented.len(), <[usize]>::len);
        let pushed = with_segments(n, seg, record.flag(), |rec| {
            self.t_writer.push(rec.tags(record.tags().as_bytes()))
        })?;
        if pushed {
            self.t_count += 1;
        }
        Ok(())
    }

    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        self.count.fetch_add(self.t_count, Ordering::Relaxed);
        self.t_count = 0;
        self.writer
            .lock()
            .unwrap()
            .ingest_completed(&mut self.t_writer)
    }

    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        self.writer.lock().unwrap().ingest(&mut self.t_writer)
    }
}
