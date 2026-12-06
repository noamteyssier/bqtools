use crate::{
    cli::{FileFormat, Mate},
    commands::{
        decode::{fill_qual, Batch, SeqRead, SplitWriter},
        grep::{Engine, SimpleRange, Spans},
        utils::with_slices,
    },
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

    /// Placeholder quality buffer
    qual: Vec<u8>,

    /// Write Options
    format: FileFormat,
    mate: Option<Mate>,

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
        mate: Option<Mate>,
        color: bool,
    ) -> Self {
        Self {
            batch: Batch::new(&writer),
            qual: Vec::new(),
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
            mate,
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
        self.local_total += 1;

        let (range, header) = (self.range, self.header);
        let get = |i| {
            if header {
                record.seg_header(i)
            } else {
                range.slice(record.seg_seq(i))
            }
        };
        if !with_slices(record.num_segments(), get, |seqs| self.pattern_match(seqs)) {
            return Ok(());
        }
        self.local_count += 1;
        if self.count {
            // No further processing needed
            return Ok(());
        }

        let has_quality = record.has_quality();
        for seg in record.segments() {
            let i = seg.index();
            let selected = match self.mate {
                None | Some(Mate::Both) => true,
                Some(Mate::One) => i == 0,
                Some(Mate::Two) => i == 1,
            };
            if !selected {
                continue;
            }
            let qual = if has_quality {
                seg.qual()
            } else {
                fill_qual(&mut self.qual, seg.len())
            };
            let read = SeqRead {
                header: seg.header(),
                seq: seg.seq(),
                qual,
            };
            let hits = self.collect_spans.then(|| &mut self.spans.0[i]);
            self.batch.push(i, read, hits, self.format)?;
        }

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
