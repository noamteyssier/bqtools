use crate::{
    cli::FileFormat,
    commands::{
        decode::{Batch, SplitWriter},
        encode::processor::Encoder,
        grep::{Engine, SimpleRange, Spans},
        utils::with_slices,
    },
    types::BoxedWriter,
};
use binseq::prelude::*;
use fixedbitset::FixedBitSet;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc, Mutex,
};

#[derive(Clone)]
#[allow(clippy::struct_excessive_bools)]
pub struct FilterProcessor {
    engine: Engine,

    /// Match logic (true = AND, false = OR)
    and_logic: bool,

    /// Invert the pattern selection
    invert: bool,

    /// Only count the number of matches
    count: bool,

    /// Show count as fraction of total records
    frac: bool,

    /// Match within range
    range: SimpleRange,

    /// Match against the sequence header instead of the sequence
    header: bool,

    /// Local count
    local_count: usize,

    /// Local total records processed
    local_total: usize,

    /// Local pattern hits, and where they are (only filled for colored output)
    bits: FixedBitSet,
    spans: Spans,
    collect_spans: bool,

    /// Local write buffers
    batch: Batch,

    /// Write Options
    format: FileFormat,
    /// Segments to write
    mask: Vec<bool>,

    /// Global values
    global_writer: Arc<Mutex<SplitWriter>>,
    global_count: Arc<AtomicUsize>,
    global_total: Arc<AtomicUsize>,
}
impl FilterProcessor {
    #[allow(clippy::fn_params_excessive_bools)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        engine: Engine,
        and_logic: bool,
        invert: bool,
        count: bool,
        frac: bool,
        range: SimpleRange,
        header: bool,
        writer: SplitWriter,
        format: FileFormat,
        mask: Vec<bool>,
        color: bool,
    ) -> Self {
        Self {
            batch: Batch::new(&writer),
            bits: engine.bitset(),
            spans: Spans::default(),
            // hit positions are only drawn for colored, non-inverted, written matches
            collect_spans: color && !invert && !count,
            engine,
            and_logic,
            invert,
            count,
            frac,
            range,
            header,
            format,
            mask,
            global_writer: Arc::new(Mutex::new(writer)),
            local_count: 0,
            local_total: 0,
            global_count: Arc::new(AtomicUsize::new(0)),
            global_total: Arc::new(AtomicUsize::new(0)),
        }
    }
    /// Whether the record (one searched slice per segment, already cut to the
    /// range) is selected.
    fn pattern_match(&mut self, seqs: &[&[u8]]) -> bool {
        let found = match (self.and_logic, self.collect_spans) {
            // AND gives up at the first missing pattern; positions are only
            // worth collecting once everything is known to hit
            (true, _) => self.engine.all(seqs, &mut self.bits),
            // OR without positions only needs to know whether anything hits
            (false, false) => self.engine.any(seqs),
            // a separate yes/no pass would scan matching records twice
            (false, true) => {
                self.collect(seqs);
                !self.bits.is_clear()
            }
        };
        if found && self.and_logic && self.collect_spans {
            self.collect(seqs);
        }
        found != self.invert
    }

    /// Finds every pattern and where it hits, for colored output.
    fn collect(&mut self, seqs: &[&[u8]]) {
        self.bits.clear();
        self.engine.hit(seqs, &mut self.bits, Some(&mut self.spans));
        self.spans.shift(self.range.offset());
    }
    /// Whether `record` is selected, counting it toward the totals.
    fn select<B: BinseqRecord>(&mut self, record: &B) -> bool {
        self.local_total += 1;
        let (range, header) = (self.range, self.header);
        let get = |i| {
            if header {
                record.seg_header(i)
            } else {
                range.slice(record.seg_seq(i))
            }
        };
        let found = with_slices(record.num_segments(), get, |seqs| self.pattern_match(seqs));
        self.local_count += usize::from(found);
        found
    }

    pub fn pprint_counts(&self) {
        let count = self.global_count.load(Ordering::Relaxed);
        if self.frac {
            let total = self.global_total.load(Ordering::Relaxed);
            let frac = if total > 0 {
                count as f64 / total as f64
            } else {
                0.0
            };
            println!("count\ttotal\tfrac");
            println!("{count}\t{total}\t{frac:.4}");
        } else {
            println!("{count}");
        }
    }
}

impl ParallelProcessor for FilterProcessor {
    fn process_record<B: BinseqRecord>(&mut self, record: B) -> binseq::Result<()> {
        if !self.select(&record) || self.count {
            // No further processing needed
            return Ok(());
        }

        let hits = self.collect_spans.then_some(&mut self.spans.0[..]);
        self.batch
            .push_record(&record, &self.mask, hits, self.format)?;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        // Lock the mutex to write to the global buffer
        if !self.count {
            let mut writer = self.global_writer.lock().unwrap();
            writer.write_batch(&self.batch)?;
        }

        // Clear the local buffer and reset the local record count
        self.batch.clear();

        // Increment the global count and reset local
        self.global_count
            .fetch_add(std::mem::take(&mut self.local_count), Ordering::Relaxed);

        // Increment the global total and reset local
        self.global_total
            .fetch_add(std::mem::take(&mut self.local_total), Ordering::Relaxed);

        Ok(())
    }
}

/// Writes the records a [`FilterProcessor`] (built with `count` set) selects as BINSEQ.
#[derive(Clone)]
pub struct FilterEncoder {
    pub filter: FilterProcessor,
    pub inner: Encoder<BoxedWriter>,
}
impl ParallelProcessor for FilterEncoder {
    fn process_record<B: BinseqRecord>(&mut self, record: B) -> binseq::Result<()> {
        if self.filter.select(&record) {
            self.inner.process_record(record)?;
        }
        Ok(())
    }
    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        self.filter.on_batch_complete()?;
        self.inner.on_batch_complete()
    }
    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        self.inner.on_thread_complete()
    }
}
