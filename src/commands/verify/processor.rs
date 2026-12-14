use std::hash::Hasher;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;

use binseq::{BinseqRecord, ParallelProcessor};
use xxhash_rust::xxh3::Xxh3;

/// Which record fields feed into the per-record hash.
// Each field is an independent inclusion toggle, not a state machine.
#[allow(clippy::struct_excessive_bools)]
#[derive(Debug, Clone, Copy)]
pub struct FieldMask {
    pub seq: bool,
    pub qual: bool,
    pub headers: bool,
    pub flags: bool,
    pub tags: bool,
}
impl FieldMask {
    pub fn any(self) -> bool {
        self.seq || self.qual || self.headers || self.flags || self.tags
    }
}

/// Writes a length-prefixed byte field into the hasher.
///
/// The length prefix keeps adjacent fields from being confused for one
/// another (e.g. hashing "AB" then "C" must not collide with "A" then "BC").
///
/// The length is written via an explicit `to_le_bytes()`, not
/// `Hasher::write_u64` - that default method serializes via `to_ne_bytes()`,
/// so the bytes actually fed into the hasher (and thus the checksum) would
/// differ between little- and big-endian hosts for the exact same file.
fn write_field<H: Hasher>(hasher: &mut H, data: &[u8]) {
    hasher.write(&(data.len() as u64).to_le_bytes());
    hasher.write(data);
}

/// Hashes the user-selected fields of a single record.
///
/// Per-record hashes are combined by [`VerifyProcessor`] with a commutative
/// wrapping sum, so the resulting checksum does not depend on record order -
/// required because parallel BINSEQ writers make no guarantee that output
/// order matches input order.
///
/// `fields.headers` must already be forced off by the caller for files that
/// don't actually store headers: `sheader()`/`xheader()` fall back to a
/// synthesized string derived from the record's position in that case, and
/// hashing it would leak record order into the checksum. See
/// [`super::reader_has_headers`].
fn hash_record<R: BinseqRecord>(record: &R, fields: FieldMask, mask: &[bool]) -> u64 {
    let mut hasher = Xxh3::new();

    for seg in record.segments() {
        if !mask[seg.index()] {
            continue;
        }
        if fields.seq {
            write_field(&mut hasher, seg.seq());
        }
        if fields.qual && record.has_quality() {
            write_field(&mut hasher, seg.qual());
        }
        if fields.headers {
            write_field(&mut hasher, seg.header());
        }
    }
    if fields.flags {
        if let Some(value) = record.flag() {
            hasher.write(&value.to_le_bytes());
        }
    }
    // untagged records hash as they did before tags existed
    let tags = record.tags();
    if fields.tags && !tags.as_bytes().is_empty() {
        write_field(&mut hasher, tags.as_bytes());
    }

    hasher.finish()
}

pub struct VerifyProcessor {
    /// Which fields (and mate(s)) feed into each record's hash.
    fields: FieldMask,
    mask: Arc<[bool]>,

    /// Thread-local partial sum/count, merged into the shared totals on each batch.
    /// (Per-record atomic adds contend badly across threads.)
    t_checksum: u64,
    t_count: usize,

    /// Shared totals across all threads.
    total: Arc<(AtomicU64, AtomicUsize)>,
}

impl Clone for VerifyProcessor {
    fn clone(&self) -> Self {
        Self {
            t_checksum: 0,
            t_count: 0,
            total: self.total.clone(),
            mask: Arc::clone(&self.mask),
            ..*self
        }
    }
}

impl VerifyProcessor {
    pub fn new(fields: FieldMask, mask: Vec<bool>) -> Self {
        Self {
            fields,
            mask: mask.into(),
            t_checksum: 0,
            t_count: 0,
            total: Arc::default(),
        }
    }

    pub fn checksum(&self) -> u64 {
        self.total.0.load(Ordering::Relaxed)
    }

    pub fn num_records(&self) -> usize {
        self.total.1.load(Ordering::Relaxed)
    }
}

impl ParallelProcessor for VerifyProcessor {
    fn process_record<R: BinseqRecord>(&mut self, record: R) -> binseq::Result<()> {
        self.t_checksum =
            self.t_checksum
                .wrapping_add(hash_record(&record, self.fields, &self.mask));
        self.t_count += 1;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> binseq::Result<()> {
        self.total.0.fetch_add(self.t_checksum, Ordering::Relaxed);
        self.total.1.fetch_add(self.t_count, Ordering::Relaxed);
        self.t_checksum = 0;
        self.t_count = 0;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::num::Wrapping;

    use super::*;

    /// Minimal single-segment `BinseqRecord` impl for exercising `hash_record` directly.
    struct MockRecord {
        seq: Vec<u8>,
        header: Vec<u8>,
        flag: Option<u64>,
    }
    impl BinseqRecord for MockRecord {
        fn index(&self) -> u64 {
            0
        }
        fn flag(&self) -> Option<u64> {
            self.flag
        }
        fn num_segments(&self) -> usize {
            1
        }
        fn seg_seq(&self, _: usize) -> &[u8] {
            &self.seq
        }
        fn seg_qual(&self, _: usize) -> &[u8] {
            &[]
        }
        fn seg_header(&self, _: usize) -> &[u8] {
            &self.header
        }
    }

    fn record(seq: &[u8], header: &[u8], flag: Option<u64>) -> MockRecord {
        MockRecord {
            seq: seq.to_vec(),
            header: header.to_vec(),
            flag,
        }
    }

    const ALL_FIELDS: FieldMask = FieldMask {
        seq: true,
        qual: true,
        headers: true,
        flags: true,
        tags: true,
    };

    /// Records every byte handed to it via `Hasher::write`, so tests can pin
    /// down the exact byte sequence fed into the hash - specifically, that
    /// it's little-endian and not `Hasher::write_u64`'s `to_ne_bytes()`.
    /// Note this only catches a regression to `write_u64` if these tests are
    /// ever run on a big-endian host: on the little-endian hosts this CI
    /// actually runs on, `to_ne_bytes()` and `to_le_bytes()` produce
    /// byte-identical output, so a reintroduced `write_u64` call would pass
    /// this test right along with the intended `to_le_bytes()` call. Code
    /// review is the real guard against that regression; this test exists to
    /// pin the intended (portable) encoding, not to detect the mistake.
    #[derive(Default)]
    struct SpyHasher {
        bytes: Vec<u8>,
    }
    impl Hasher for SpyHasher {
        fn finish(&self) -> u64 {
            0
        }
        fn write(&mut self, bytes: &[u8]) {
            self.bytes.extend_from_slice(bytes);
        }
    }

    #[test]
    fn test_write_field_length_prefix_is_little_endian() {
        let mut spy = SpyHasher::default();
        write_field(&mut spy, b"AC");
        let mut expected = 2u64.to_le_bytes().to_vec();
        expected.extend_from_slice(b"AC");
        assert_eq!(spy.bytes, expected);
    }

    #[test]
    fn test_hash_record_is_deterministic() {
        let r1 = record(b"ACGT", b"read1", Some(3));
        let r2 = record(b"ACGT", b"read1", Some(3));
        assert_eq!(
            hash_record(&r1, ALL_FIELDS, &[true]),
            hash_record(&r2, ALL_FIELDS, &[true])
        );
    }

    #[test]
    fn test_hash_record_differs_on_sequence() {
        let r1 = record(b"ACGT", b"read1", Some(3));
        let r2 = record(b"TTTT", b"read1", Some(3));
        assert_ne!(
            hash_record(&r1, ALL_FIELDS, &[true]),
            hash_record(&r2, ALL_FIELDS, &[true])
        );
    }

    /// Concatenation without length-framing could let a header/sequence
    /// boundary shift produce the same bytes; length-prefixing must prevent
    /// that collision.
    #[test]
    fn test_hash_record_no_boundary_collision() {
        let a = record(b"AC", b"GT", None);
        let b = record(b"ACG", b"T", None);
        let fields = FieldMask {
            seq: true,
            qual: false,
            headers: true,
            flags: false,
            tags: false,
        };
        assert_ne!(
            hash_record(&a, fields, &[true]),
            hash_record(&b, fields, &[true])
        );
    }

    /// A record with no flag (`None`) contributes nothing to the hash - same
    /// as `--skip-flags` - since binseq only produces `None` for records in
    /// files that don't carry flags at all. A record that does carry a flag
    /// (even `Some(0)`) must still change the hash.
    #[test]
    fn test_hash_record_flag_none_is_noop() {
        let with_none = record(b"ACGT", b"h", None);
        let with_zero = record(b"ACGT", b"h", Some(0));
        let fields = FieldMask {
            seq: false,
            qual: false,
            headers: false,
            flags: true,
            tags: false,
        };
        let no_flags = FieldMask {
            flags: false,
            ..fields
        };
        assert_eq!(
            hash_record(&with_none, fields, &[true]),
            hash_record(&with_none, no_flags, &[true]),
            "a record with no flag should hash the same whether or not flags are included"
        );
        assert_ne!(
            hash_record(&with_none, fields, &[true]),
            hash_record(&with_zero, fields, &[true]),
            "a record that does carry a flag must still change the hash"
        );
    }

    #[test]
    fn test_processor_checksum_is_order_independent() {
        let records = [
            record(b"AAAA", b"r1", Some(1)),
            record(b"CCCC", b"r2", Some(2)),
            record(b"GGGG", b"r3", None),
        ];

        let forward: Wrapping<u64> = records
            .iter()
            .map(|r| Wrapping(hash_record(r, ALL_FIELDS, &[true])))
            .sum();
        let reversed: Wrapping<u64> = records
            .iter()
            .rev()
            .map(|r| Wrapping(hash_record(r, ALL_FIELDS, &[true])))
            .sum();

        assert_eq!(forward, reversed);
    }
}
