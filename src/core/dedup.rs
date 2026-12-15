//! Exact duplicate removal (`--dedup`).
//!
//! Records are marked as duplicates **in input order** before the parallel
//! analysis, so the first occurrence is always the one kept and the result
//! does not depend on the thread count. Keys are 64-bit xxh3 fingerprints of
//! the raw sequence (R1 and R2 together for pairs); with 64 bits the chance
//! of any collision among 10⁹ distinct reads is about 3 %, and a collision
//! only drops one read. Memory: about 16 bytes per distinct read.

use std::collections::HashSet;
use std::hash::{BuildHasherDefault, Hasher};

use xxhash_rust::xxh3::xxh3_64_with_seed;

/// The fingerprints are already uniformly distributed hashes.
#[derive(Default)]
struct PassThrough(u64);

impl Hasher for PassThrough {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("only u64 keys are hashed")
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = v;
    }
}

/// Fingerprint of a single read. `seed` separates otherwise identical reads
/// (e.g. a hash of their UMI); 0 for none.
#[inline]
pub fn read_key(seq: &[u8], seed: u64) -> u64 {
    xxh3_64_with_seed(seq, seed)
}

/// Fingerprint of a read pair (order matters: R1 then R2).
#[inline]
pub fn pair_key(r1: &[u8], r2: &[u8], seed: u64) -> u64 {
    xxh3_64_with_seed(r2, xxh3_64_with_seed(r1, seed) ^ 0x9e37_79b9_7f4a_7c15)
}

/// Remembers every fingerprint seen so far.
#[derive(Default)]
pub struct Deduper {
    seen: HashSet<u64, BuildHasherDefault<PassThrough>>,
}

impl Deduper {
    pub fn new() -> Self {
        Self::default()
    }

    /// Mark keys in order; `None` (e.g. malformed records) is never a duplicate.
    /// Returns one flag per key: `true` = seen before.
    pub fn mark(&mut self, keys: impl IntoIterator<Item = Option<u64>>) -> Vec<bool> {
        keys.into_iter().map(|k| k.is_some_and(|k| !self.seen.insert(k))).collect()
    }

    /// Number of distinct keys seen.
    pub fn distinct(&self) -> usize {
        self.seen.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_occurrence_is_kept() {
        let mut d = Deduper::new();
        let k = |s: &str| Some(read_key(s.as_bytes(), 0));
        assert_eq!(d.mark([k("ACGT"), k("TTTT"), k("ACGT"), None, k("TTTT")]), vec![false, false, true, false, true]);
        assert_eq!(d.mark([k("ACGT"), k("GGGG")]), vec![true, false], "state carries across batches");
        assert_eq!(d.distinct(), 3);
    }

    #[test]
    fn pair_key_depends_on_both_mates_and_order() {
        assert_ne!(pair_key(b"AC", b"GT", 0), pair_key(b"GT", b"AC", 0));
        assert_ne!(pair_key(b"AC", b"GT", 0), pair_key(b"AC", b"GA", 0));
        assert_ne!(pair_key(b"AC", b"GT", 0), pair_key(b"AC", b"GT", 1), "the seed (UMI) separates molecules");
        assert_eq!(pair_key(b"AC", b"GT", 0), pair_key(b"AC", b"GT", 0));
    }
}
