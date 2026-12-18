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
    sync::{mpsc, Arc, Condvar, Mutex, PoisonError},
    time::Duration,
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

/// FIFO write sizes on Linux for one output and for several. Both were
/// tuned separately; they are not meant to match.
const WRITE_BYTES: usize = 44 << 10;
const WRITE_BYTES_MULTI: usize = 48 << 10;

#[derive(Default)]
struct State {
    /// Record index the writer needs next.
    next: usize,
    /// first record index -> (record count, formatted bytes)
    pending: BTreeMap<usize, (usize, Vec<u8>)>,
    bytes: usize,
    /// Dropping a sender releases one worker. Resume the most recent first
    /// so a fast decoder can reuse its hot buffers while others stay asleep.
    idle: Vec<mpsc::Sender<()>>,
    /// No more batches will arrive (decode finished, or failed).
    done: bool,
    /// The writer stopped early; workers must give up instead of waiting.
    closed: bool,
    /// A decode thread exited without finishing, so a batch may never arrive.
    /// Batches over the limit are dropped instead of waiting on the gap.
    lost: bool,
}

#[derive(Default)]
pub struct Queue<const LIMIT: usize = QUEUE_BYTES> {
    state: Mutex<State>,
    ready: Condvar,
    single_output: bool,
    space: Condvar,
    /// Written buffers handed back to the workers, so a batch reuses warm pages instead of
    /// faulting in a fresh allocation (2.2M minor faults on Revio without this).
    free: Mutex<Vec<Vec<u8>>>,
}
impl<const LIMIT: usize> Queue<LIMIT> {
    fn new(start: usize, single_output: bool) -> Self {
        let q = Self {
            single_output,
            ..Self::default()
        };
        q.state.lock().unwrap().next = start;
        q
    }

    fn push(&self, first: usize, count: usize, buf: Vec<u8>) -> binseq::Result<()> {
        let mut s = self.state.lock().unwrap();
        let full = |s: &State| first != s.next && s.bytes >= LIMIT;
        while !s.closed && !s.lost && full(&s) {
            s = self.space.wait(s).unwrap();
        }
        if s.closed {
            return Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe).into());
        }
        if s.lost && full(&s) {
            // Return Ok so the failed thread's error is the one reported.
            // `reached` catches the truncation if no thread failed.
            return Ok(());
        }
        s.bytes += buf.len();
        s.pending.insert(first, (count, buf));
        if first == s.next {
            self.ready.notify_one();
        }
        // A large dequeue can make room for more than one smaller batch.
        if s.bytes < LIMIT {
            self.space.notify_one();
        }
        // With one FIFO, decoding far ahead evicts batches from cache before
        // the writer can copy them. Pause only after publishing a batch
        // with the next batch ready. Never pause between segments of a batch.
        if self.single_output && s.pending.contains_key(&s.next) {
            let (resume, wait) = mpsc::channel();
            s.idle.push(resume);
            drop(s);
            let _ = wait.recv();
        }
        Ok(())
    }

    /// An empty buffer, reusing a written one when available.
    fn recycled(&self) -> Vec<u8> {
        self.free.lock().unwrap().pop().unwrap_or_default()
    }

    /// A decode thread exited early: stop waiting on space for its batches.
    fn lose(&self) {
        self.state
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .lost = true;
        self.space.notify_all();
    }

    /// Whether the writer got every record up to `end`.
    pub fn reached(&self, end: usize) -> bool {
        self.state.lock().unwrap().next == end
    }

    pub fn finish(&self) {
        self.state.lock().unwrap().done = true;
        self.ready.notify_one();
    }

    /// Writes batches to `path` in record order until `end`.
    pub fn drain(&self, path: &str, end: usize) -> Result<()> {
        let res = self.drain_inner(path, end);
        let mut s = self.state.lock().unwrap();
        s.closed = true;
        s.idle.clear();
        self.space.notify_all();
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
                        // Usually only one producer can refill the space. At a
                        // gap, the producer of the next batch must wake even
                        // if the queue is full and other producers are waiting.
                        if !s.pending.contains_key(&s.next) {
                            self.space.notify_all();
                        } else if s.bytes < LIMIT {
                            self.space.notify_one();
                        }
                        if s.pending.is_empty() {
                            s.idle.pop();
                        }
                        break buf;
                    }
                    // Stopping short of `end` means decode failed; it reports why.
                    if s.next == end || s.done {
                        return Ok(());
                    }
                    // The writer caught up. Add another decoder. If the gap
                    // persists, release everyone, including on decode errors
                    // where finish() cannot run until all workers return.
                    s.idle.pop();
                    if s.idle.is_empty() {
                        s = self.ready.wait(s).unwrap();
                    } else {
                        let (guard, timeout) = self
                            .ready
                            .wait_timeout(s, Duration::from_millis(1))
                            .unwrap();
                        s = guard;
                        if timeout.timed_out() {
                            s.idle.clear();
                        }
                    }
                }
            };
            // On Linux, shorter writes let the reader drain the FIFO
            // between copies. Keep the larger pipe to absorb scheduling gaps.
            #[cfg(target_os = "linux")]
            for chunk in buf.chunks(if self.single_output {
                WRITE_BYTES
            } else {
                WRITE_BYTES_MULTI
            }) {
                fifo.write_all(chunk)?;
            }
            #[cfg(not(target_os = "linux"))]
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
pub struct OrderedProcessor {
    queues: Arc<Vec<(Channel, Queue)>>,
    local: Vec<Vec<u8>>,
    /// (first record index, record count) of the current batch
    batch: Option<(usize, usize)>,
    format: FileFormat,
    fallback: Vec<u8>,
    /// False for a worker clone until `on_thread_complete`. binseq gives no
    /// other sign that a worker failed (its error is reported only after
    /// every worker returns), so dropping an unfinished clone releases the
    /// queues. BQ also skips `on_thread_complete` for a thread with no records;
    /// `reached` turns that case into an error, not lost records.
    finished: bool,
}
impl Clone for OrderedProcessor {
    fn clone(&self) -> Self {
        Self {
            queues: self.queues.clone(),
            local: vec![Vec::new(); self.local.len()],
            batch: None,
            format: self.format,
            fallback: Vec::new(),
            finished: false,
        }
    }
}
impl Drop for OrderedProcessor {
    fn drop(&mut self) {
        if !self.finished {
            self.queues.iter().for_each(|(_, q)| q.lose());
        }
    }
}
impl OrderedProcessor {
    pub fn new(channels: &[Channel], range: &Range<usize>, format: FileFormat) -> Self {
        let queues = channels
            .iter()
            .map(|&ch| (ch, Queue::new(range.start, channels.len() == 1)))
            .collect();
        Self {
            queues: Arc::new(queues),
            local: vec![Vec::new(); channels.len()],
            batch: None,
            format,
            fallback: Vec::new(),
            finished: true, // the template, never a worker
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

    fn on_thread_complete(&mut self) -> binseq::Result<()> {
        self.finished = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_output_releases_idle_decoders_on_writer_error() -> Result<()> {
        let queue = Queue::<QUEUE_BYTES>::new(0, true);
        let dir = tempfile::tempdir()?;
        std::thread::scope(|scope| {
            let worker = scope.spawn(|| queue.push(0, 1, vec![0; WRITE_BYTES]));
            let state = queue.state.lock().unwrap();
            let state = queue
                .ready
                .wait_while(state, |s| s.pending.is_empty())
                .unwrap();
            let idle = state.idle.len();
            drop(state);

            let missing = dir.path().join("missing");
            assert!(queue.drain(missing.to_str().unwrap(), 1).is_err());
            assert_eq!(idle, 1);
            worker.join().unwrap().unwrap();
            assert!(queue.push(1, 1, vec![1]).is_err());
        });
        Ok(())
    }

    /// A worker that dies holding the next batch must not leave the others
    /// blocked on a full queue (decode could then never return).
    #[test]
    fn lost_worker_releases_full_queue() {
        let queue = Queue::<8>::new(0, false);
        queue.push(1, 1, vec![1; 8]).unwrap(); // full, and batch 0 never comes
        std::thread::scope(|scope| {
            let blocked = scope.spawn(|| queue.push(2, 1, vec![2; 8]));
            std::thread::sleep(Duration::from_millis(50));
            assert!(!blocked.is_finished());
            queue.lose();
            blocked.join().unwrap().unwrap();
        });
        assert!(!queue.reached(3));

        // Only an unfinished worker clone counts as lost.
        let proc = OrderedProcessor::new(&[None], &(0..1), FileFormat::Fastq);
        let mut done = proc.clone();
        done.on_thread_complete().unwrap();
        drop(done);
        let lost = |p: &OrderedProcessor| p.queues()[0].1.state.lock().unwrap().lost;
        assert!(!lost(&proc));
        drop(proc.clone());
        assert!(lost(&proc));
    }

    #[test]
    fn full_queue_drains_across_gaps_and_chunk_boundaries() -> Result<()> {
        check_order(false)?;
        check_order(true)
    }

    fn check_order(single_output: bool) -> Result<()> {
        const LEN: usize = (96 << 10) + 1;
        // One out-of-order batch fills the queue. The writer must still be
        // able to get the missing batches and unblock the other producers.
        let queue = Queue::<LEN>::new(0, single_output);
        queue.push(3, 1, vec![3; LEN])?;
        let out = tempfile::NamedTempFile::new()?;
        std::thread::scope(|scope| -> Result<()> {
            for offset in 0..3 {
                let q = &queue;
                scope.spawn(move || {
                    for i in (offset..24).step_by(3) {
                        if i != 3 {
                            q.push(i, 1, vec![i as u8; LEN]).unwrap();
                        }
                    }
                });
            }
            queue.drain(out.path().to_str().unwrap(), 24)
        })?;
        let bytes = std::fs::read(out.path())?;
        assert_eq!(bytes.len(), 24 * LEN);
        for (i, batch) in bytes.chunks(LEN).enumerate() {
            assert!(batch.iter().all(|&b| b == i as u8));
        }
        Ok(())
    }
}
