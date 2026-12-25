//! Adapter sequences inferred from paired-end read-through.
//!
//! When the insert is shorter than the read, both mates run past the end of the
//! fragment into the adapter. The insert size found by overlapping the mates
//! says exactly where the adapter starts, so stacking those tails and taking
//! the majority base per position gives each mate's adapter without knowing it
//! in advance.

use crate::core::adapters::AdapterSet;
use crate::types::{InferredAdapter, ReadThroughStats};

/// Longest adapter prefix reconstructed.
pub const TAIL_LEN: usize = 32;
/// Reads needed at a position to call its base.
const MIN_DEPTH: u64 = 20;
/// Share (%) of reads that must agree on a position's base.
const MIN_AGREEMENT_PCT: u64 = 70;
/// Shortest consensus that is reported.
const MIN_LEN: usize = 12;
/// Share (%) of compared bases that must match a known adapter to take its name.
const MIN_IDENTITY_PCT: usize = 90;

/// Base counts (A, C, G, T) of one mate's stacked adapter tails.
#[derive(Clone, Debug)]
pub struct Tails([[u64; 4]; TAIL_LEN]);

impl Default for Tails {
    fn default() -> Self {
        Tails([[0; 4]; TAIL_LEN])
    }
}

impl Tails {
    /// Add the bases of a read after the end of the insert.
    #[inline]
    pub fn add(&mut self, tail: &[u8]) {
        for (c, &b) in self.0.iter_mut().zip(tail) {
            match b {
                b'A' | b'a' => c[0] += 1,
                b'C' | b'c' => c[1] += 1,
                b'G' | b'g' => c[2] += 1,
                b'T' | b't' => c[3] += 1,
                _ => {}
            }
        }
    }

    fn merge(&mut self, o: &Tails) {
        for (d, s) in self.0.iter_mut().flatten().zip(o.0.iter().flatten()) {
            *d += s;
        }
    }

    /// Majority sequence up to the first position without a clear majority.
    fn consensus(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(TAIL_LEN);
        for c in &self.0 {
            let depth: u64 = c.iter().sum();
            let (i, &n) = c.iter().enumerate().max_by_key(|&(_, &n)| n).expect("four bases");
            if depth < MIN_DEPTH || n * 100 < depth * MIN_AGREEMENT_PCT {
                break;
            }
            out.push(b"ACGT"[i]);
        }
        out
    }
}

/// Read-through evidence of a run (or chunk).
#[derive(Clone, Debug, Default)]
pub struct ReadThrough {
    /// Pairs in which at least one mate runs past the insert.
    pub pairs: u64,
    pub tails: [Tails; 2],
}

impl ReadThrough {
    /// Add an overlapping pair. `skip` is the number of bases between the end
    /// of the insert and the adapter in each mate (a UMI removed from the other
    /// mate's 5′ end, which this mate reads through before its adapter).
    #[inline]
    pub fn add_pair(&mut self, insert: usize, s1: &[u8], s2: &[u8], skip: (usize, usize)) {
        if insert >= s1.len() && insert >= s2.len() {
            return;
        }
        self.pairs += 1;
        self.tails[0].add(s1.get(insert + skip.0..).unwrap_or_default());
        self.tails[1].add(s2.get(insert + skip.1..).unwrap_or_default());
    }

    pub fn merge(&mut self, o: &ReadThrough) {
        self.pairs += o.pairs;
        for (d, s) in self.tails.iter_mut().zip(&o.tails) {
            d.merge(s);
        }
    }

    pub fn finish(&self, known: &AdapterSet) -> ReadThroughStats {
        let infer = |m: usize| {
            let seq = self.tails[m].consensus();
            (seq.len() >= MIN_LEN).then(|| InferredAdapter {
                known_as: identify(&seq, known, m + 1),
                sequence: String::from_utf8(seq).expect("ACGT only"),
            })
        };
        ReadThroughStats { pairs: self.pairs, adapters: [infer(0), infer(1)] }
    }
}

/// Name of the known adapter that `seq` starts with (or that starts with `seq`).
/// Adapters sharing a prefix are told apart by the longest match, then by the
/// mate they belong to.
fn identify(seq: &[u8], known: &AdapterSet, mate: usize) -> Option<String> {
    let own = format!("Read {mate}");
    known
        .adapters
        .iter()
        .filter_map(|a| {
            let n = a.seq.len().min(seq.len());
            let same = a.seq.iter().zip(seq).filter(|(x, y)| x.eq_ignore_ascii_case(y)).count();
            (n >= MIN_LEN && same * 100 >= n * MIN_IDENTITY_PCT).then_some((same, a.name.ends_with(&own), a))
        })
        .max_by_key(|&(same, own, _)| (same, own))
        .map(|(_, _, a)| a.name.clone())
}

#[cfg(test)]
mod tests {
    use super::*;

    const R1: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
    const R2: &[u8] = b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT";

    /// `n` pairs with a 50 bp insert and reads of `50 + tail` bases.
    fn stacked(n: usize, a1: &[u8], a2: &[u8], tail: usize) -> ReadThrough {
        let mut rt = ReadThrough::default();
        let read = |a: &[u8]| [&[b'C'; 50][..], &a[..tail.min(a.len())]].concat();
        for _ in 0..n {
            rt.add_pair(50, &read(a1), &read(a2), (0, 0));
        }
        rt
    }

    #[test]
    fn truseq_is_recognised_per_mate() {
        let s = stacked(100, R1, R2, 40).finish(&AdapterSet::new(&[]));
        assert_eq!(s.pairs, 100);
        let [a, b] = s.adapters.map(Option::unwrap);
        assert_eq!(a.sequence.as_bytes(), &R1[..TAIL_LEN]);
        assert_eq!(b.sequence.as_bytes(), &R2[..TAIL_LEN]);
        assert_eq!(a.known_as.as_deref(), Some("Illumina TruSeq Read 1"));
        assert_eq!(b.known_as.as_deref(), Some("Illumina TruSeq Read 2"));
        // Only the shared prefix visible: named after the mate.
        let s = stacked(100, R1, R2, 13).finish(&AdapterSet::new(&[]));
        let names = s.adapters.map(|a| a.unwrap().known_as.unwrap());
        assert_eq!(names, ["Illumina TruSeq Read 1", "Illumina TruSeq Read 2"]);
    }

    #[test]
    fn unknown_adapter_is_reported_without_a_name() {
        let own = b"GTCAGTTACCGATCCATTGCAAGT";
        let s = stacked(50, own, own, 24).finish(&AdapterSet::new(&[]));
        let a = s.adapters[0].as_ref().unwrap();
        assert_eq!((a.sequence.as_bytes(), a.known_as.as_deref()), (&own[..], None));
        let s = stacked(50, own, own, 24).finish(&AdapterSet::new(&[own.to_vec()]));
        assert_eq!(s.adapters[0].as_ref().unwrap().known_as.as_deref(), Some("Custom 1"));
    }

    #[test]
    fn no_call_from_few_or_inconsistent_tails() {
        let few = stacked(MIN_DEPTH as usize - 1, R1, R2, 30).finish(&AdapterSet::new(&[]));
        assert_eq!(few.adapters, [None, None]);
        // Unrelated tails, as from chance overlaps.
        let mut rt = ReadThrough::default();
        for i in 0..400usize {
            let tail: Vec<u8> = (0..30).map(|p| b"ACGT"[(i / 4usize.pow((p % 4) as u32) + p) % 4]).collect();
            let read = [&[b'C'; 50][..], &tail].concat();
            rt.add_pair(50, &read, &read, (0, 0));
        }
        assert_eq!(rt.finish(&AdapterSet::new(&[])).adapters, [None, None]);
    }

    #[test]
    fn umi_before_the_adapter_is_skipped() {
        let mut rt = ReadThrough::default();
        for i in 0..64usize {
            let umi: Vec<u8> = (0..3).map(|p| b"ACGT"[(i >> (2 * p)) & 3]).collect();
            let r1 = [&[b'C'; 50][..], R1].concat();
            let r2 = [&[b'G'; 50][..], &umi, R2].concat();
            rt.add_pair(50, &r1, &r2, (0, 3));
        }
        let s = rt.finish(&AdapterSet::new(&[]));
        assert_eq!(s.adapters[1].as_ref().unwrap().sequence.as_bytes(), &R2[..TAIL_LEN]);
    }

    #[test]
    fn inserts_as_long_as_the_reads_do_not_count() {
        let mut rt = ReadThrough::default();
        rt.add_pair(50, &[b'A'; 50], &[b'A'; 50], (0, 0));
        rt.add_pair(80, &[b'A'; 50], &[b'A'; 50], (0, 0));
        assert_eq!(rt.pairs, 0);
    }
}
