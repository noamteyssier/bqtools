//! `pipe -T N`: one FIFO per segment, N decode threads, records in file order.
//!
//! Workers format each batch into one buffer per segment and hand it to that
//! segment's queue, keyed by the batch's first record index. One writer thread
//! per FIFO drains its queue in record order, so no writer ever waits on
//! another segment's FIFO and every FIFO carries records in the same order.

use std::{
    collections::BTreeMap,
    fs::File,
    io::Write,
    ops::Range,
    sync::{Arc, Condvar, Mutex},
};

use anyhow::Result;
use binseq::{BinseqRecord, ParallelProcessor};

use super::Channel;
use crate::{
    cli::FileFormat,
    commands::decode::{fill_qual, write_record, SeqRead},
};

/// Formatted bytes a segment may hold beyond the batch its writer needs next.
///
/// A paired reader may run this far ahead on one FIFO while the other sits
/// unread (plus the kernel pipe buffer) before decoding stalls. The batch a
/// writer needs next is always admitted, so a full queue never deadlocks.
pub const QUEUE_BYTES: usize = 128 << 20;

#[derive(Default)]
struct State {
    /// Record index the writer needs next.
    next: usize,
    /// first record index -> (record count, formatted bytes)
    pending: BTreeMap<usize, (usize, Vec<u8>)>,
    bytes: usize,
    /// No more batches will arrive (decode finished, or failed).
    done: bool,
    /// The writer stopped early; workers must give up instead of waiting.
    closed: bool,
}

#[derive(Default)]
pub struct Queue {
    state: Mutex<State>,
    cv: Condvar,
    /// Written buffers handed back to the workers, so a batch reuses warm pages instead of
    /// faulting in a fresh allocation (2.2M minor faults on Revio without this).
    free: Mutex<Vec<Vec<u8>>>,
}
impl Queue {
    pub fn new(start: usize) -> Self {
        let q = Self::default();
        q.state.lock().unwrap().next = start;
        q
    }

    fn push(&self, first: usize, count: usize, buf: Vec<u8>) -> binseq::Result<()> {
        let mut s = self.state.lock().unwrap();
        while !s.closed && first != s.next && s.bytes >= QUEUE_BYTES {
            s = self.cv.wait(s).unwrap();
        }
        if s.closed {
            return Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe).into());
        }
        s.bytes += buf.len();
        s.pending.insert(first, (count, buf));
        self.cv.notify_all();
        Ok(())
    }

    /// An empty buffer, reusing a written one when available.
    fn recycled(&self) -> Vec<u8> {
        self.free.lock().unwrap().pop().unwrap_or_default()
    }

    pub fn finish(&self) {
        self.state.lock().unwrap().done = true;
        self.cv.notify_all();
    }

    /// Writes batches to `path` in record order until `end`.
    pub fn drain(&self, path: &str, end: usize) -> Result<()> {
        let res = self.drain_inner(path, end);
        self.state.lock().unwrap().closed = true;
        self.cv.notify_all();
        res
    }

    fn drain_inner(&self, path: &str, end: usize) -> Result<()> {
        let mut fifo = File::options().write(true).open(path)?;
        grow_pipe(&fifo);
        loop {
            let buf = {
                let mut s = self.state.lock().unwrap();
                loop {
                    let next = s.next;
                    if let Some((count, buf)) = s.pending.remove(&next) {
                        s.next += count;
                        s.bytes -= buf.len();
                        self.cv.notify_all();
                        break buf;
                    }
                    // Stopping short of `end` means decode failed; it reports why.
                    if s.next == end || s.done {
                        return Ok(());
                    }
                    s = self.cv.wait(s).unwrap();
                }
            };
            fifo.write_all(&buf)?;
            let mut buf = buf;
            buf.clear();
            self.free.lock().unwrap().push(buf);
        }
    }
}

/// Ask for a 1 MiB pipe buffer (capped by /proc/sys/fs/pipe-max-size): with the default
/// 64 KiB the writer and reader wake each other every 64 KiB. Best effort; failure is ignored.
#[cfg(target_os = "linux")]
fn grow_pipe(fifo: &File) {
    use std::os::fd::AsRawFd;
    // SAFETY: plain fcntl on an fd we own.
    unsafe {
        libc::fcntl(fifo.as_raw_fd(), libc::F_SETPIPE_SZ, 1 << 20);
    }
}

#[cfg(not(target_os = "linux"))]
fn grow_pipe(_: &File) {}

/// Formats each batch into one buffer per channel and queues them.
#[derive(Clone)]
pub struct OrderedProcessor {
    queues: Arc<Vec<(Channel, Queue)>>,
    local: Vec<Vec<u8>>,
    /// (first record index, record count) of the current batch
    batch: Option<(usize, usize)>,
    format: FileFormat,
    fallback: Vec<u8>,
}
impl OrderedProcessor {
    pub fn new(channels: &[Channel], range: &Range<usize>, format: FileFormat) -> Self {
        let queues = channels
            .iter()
            .map(|&ch| (ch, Queue::new(range.start)))
            .collect();
        Self {
            queues: Arc::new(queues),
            local: vec![Vec::new(); channels.len()],
            batch: None,
            format,
            fallback: Vec::new(),
        }
    }

    pub fn queues(&self) -> &Arc<Vec<(Channel, Queue)>> {
        &self.queues
    }
}
impl ParallelProcessor for OrderedProcessor {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        let idx = record.index() as usize;
        let (_, count) = self.batch.get_or_insert((idx, 0));
        *count += 1;
        for ((ch, _), buf) in self.queues.iter().zip(&mut self.local) {
            let seg = record.segment(ch.unwrap_or(0));
            let len = seg.len();
            let qual = if record.has_quality() {
                seg.qual()
            } else {
                fill_qual(&mut self.fallback, len)
            };
            let read = SeqRead {
                header: seg.header(),
                seq: seg.seq(),
                qual,
            };
            write_record(buf, read, None, self.format)?;
        }
        Ok(())
    }

    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        let Some((first, count)) = self.batch.take() else {
            return Ok(()); // block held no records in range
        };
        for ((_, q), buf) in self.queues.iter().zip(&mut self.local) {
            let next = q.recycled();
            q.push(first, count, std::mem::replace(buf, next))?;
        }
        Ok(())
    }
}
