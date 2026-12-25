//! Merging overlapping read pairs into one read (`--merge`).
//!
//! The insert size from [`detect_insert`](crate::core::overlap::detect_insert)
//! places both mates on the fragment: R1 position `i` is fragment position `i`,
//! R2 position `j` is fragment position `insert − 1 − j`. The merged read runs
//! from the first kept base of R1 to the first kept base of R2, so 5′ trimming
//! of either mate is respected and adapter read-through is never included.
//!
//! Where both mates cover a base:
//!
//! * same call: that base, with the higher of the two qualities;
//! * one call is `N`: the other call, with its quality;
//! * different calls: the call with the higher quality, with the *difference*
//!   of the qualities (at least Q2), because the two observations contradict
//!   each other.

use crate::core::overlap::complement;
use crate::types::MergeStats;

/// Lowest Phred given to a base on which the mates disagree.
const MIN_CONFLICT_Q: u8 = 2;

/// One mate as the merger sees it.
#[derive(Clone, Copy, Debug)]
pub struct Mate<'a> {
    pub seq: &'a [u8],
    pub qual: Option<&'a [u8]>,
    /// Range kept by the trimmer.
    pub kept: (usize, usize),
}

/// Reusable output buffers.
#[derive(Debug, Default)]
pub struct Merged {
    pub seq: Vec<u8>,
    /// Phred+33; empty when the mates have no qualities.
    pub qual: Vec<u8>,
    /// Overlapping positions where the mates called different bases.
    pub conflicts: u64,
}

/// Merge a pair with insert size `insert`. Returns `false`, leaving `out`
/// unspecified, when trimming left a gap between the mates.
pub fn merge_pair(insert: usize, r1: Mate, r2: Mate, out: &mut Merged) -> bool {
    out.seq.clear();
    out.qual.clear();
    out.conflicts = 0;
    // Fragment ranges covered by the kept part of each mate.
    let (a1, b1) = (r1.kept.0, r1.kept.1.min(insert));
    let (a2, b2) = (insert.saturating_sub(r2.kept.1), insert.saturating_sub(r2.kept.0));
    if a1 >= b1 || a2 >= b2 || a1 >= b2 || a2 > b1 {
        return false;
    }
    let (lo, hi) = (a1.max(a2), b1.min(b2));
    let quals = r1.qual.zip(r2.qual);

    // R1 only, both mates, R2 only.
    out.seq.extend_from_slice(&r1.seq[a1..lo]);
    if let Some((q1, _)) = quals {
        out.qual.extend_from_slice(&q1[a1..lo]);
    }
    for i in lo..hi {
        let j = insert - 1 - i;
        let (x, y) = (r1.seq[i], complement(r2.seq[j]));
        let (qx, qy) = quals.map_or((33, 33), |(q1, q2)| (q1[i], q2[j]));
        let (base, q) = if x.eq_ignore_ascii_case(&y) {
            (x, qx.max(qy))
        } else if y == b'N' {
            (x, qx)
        } else if x.eq_ignore_ascii_case(&b'N') {
            (y, qy)
        } else {
            out.conflicts += 1;
            let q = 33 + qx.abs_diff(qy).max(MIN_CONFLICT_Q);
            (if qy > qx { y } else { x }, q)
        };
        out.seq.push(base);
        if quals.is_some() {
            out.qual.push(q);
        }
    }
    for i in hi..b2 {
        let j = insert - 1 - i;
        out.seq.push(complement(r2.seq[j]));
        if let Some((_, q2)) = quals {
            out.qual.push(q2[j]);
        }
    }
    true
}

impl MergeStats {
    /// Count one merged read.
    pub fn add(&mut self, m: &Merged) {
        self.pairs += 1;
        self.bases += m.seq.len() as u64;
        self.conflicts += m.conflicts;
        self.quality_bases += m.qual.len() as u64;
        for &q in &m.qual {
            let q = q.saturating_sub(33);
            self.quality_sum += q as u64;
            self.q30_bases += (q >= 30) as u64;
        }
    }

    pub fn merge(&mut self, o: &MergeStats) {
        self.pairs += o.pairs;
        self.bases += o.bases;
        self.conflicts += o.conflicts;
        self.quality_bases += o.quality_bases;
        self.quality_sum += o.quality_sum;
        self.q30_bases += o.q30_bases;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::overlap::{detect_insert, revcomp_into};

    const FRAG: &[u8] = b"ACGTTGCATGCAAGCTTGACCTGAGGATCCGTAACGTTAGCATCGATCGGATCCTAGGCTAGCATGCAGGATCCAAGT";

    fn rc(s: &[u8]) -> Vec<u8> {
        let mut v = Vec::new();
        revcomp_into(s, &mut v);
        v
    }

    fn mate<'a>(seq: &'a [u8], qual: &'a [u8]) -> Mate<'a> {
        Mate { seq, qual: Some(qual), kept: (0, seq.len()) }
    }

    #[test]
    fn long_insert_rebuilds_the_fragment() {
        let (s1, s2) = (FRAG[..60].to_vec(), rc(&FRAG[18..]));
        let (q1, q2) = (vec![b'5'; 60], vec![b'I'; 60]);
        let ins = detect_insert(&s1, &rc(&s2), 30, 5).unwrap();
        let mut m = Merged::default();
        assert!(merge_pair(ins, mate(&s1, &q1), mate(&s2, &q2), &mut m));
        assert_eq!(m.seq, FRAG);
        // R1 alone up to 18, then the better (R2) quality.
        assert_eq!(m.qual, [vec![b'5'; 18], vec![b'I'; 60]].concat());
        assert_eq!(m.conflicts, 0);
    }

    #[test]
    fn read_through_drops_both_adapters() {
        let frag = &FRAG[..40];
        let s1 = [frag, b"AGATCGGAAGAGCACACGTC"].concat();
        let s2 = [&rc(frag)[..], b"AGATCGGAAGAGCGTCGTGT"].concat();
        let q = vec![b'I'; 60];
        let mut m = Merged::default();
        assert!(merge_pair(40, mate(&s1, &q), mate(&s2, &q), &mut m));
        assert_eq!(m.seq, frag);
    }

    #[test]
    fn conflicts_take_the_better_call_and_lose_quality() {
        let (mut s1, s2) = (FRAG[..60].to_vec(), rc(&FRAG[18..]));
        let (mut q1, mut q2) = (vec![b'I'; 60], vec![b'I'; 60]);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        // 30: R1 wrong at Q10, R2 right at Q40 -> R2's call at Q30.
        s1[30] = other(FRAG[30]);
        q1[30] = 33 + 10;
        // 40: equally confident -> R1's call, Q2.
        s1[40] = other(FRAG[40]);
        // 50: N in R1 -> R2's call and quality, not a conflict.
        s1[50] = b'N';
        q1[50] = 33 + 2;
        q2[78 - 1 - 50] = 33 + 35;
        let mut m = Merged::default();
        assert!(merge_pair(78, mate(&s1, &q1), mate(&s2, &q2), &mut m));
        assert_eq!((m.seq[30], m.qual[30]), (FRAG[30], 33 + 30));
        assert_eq!((m.seq[40], m.qual[40]), (s1[40], 33 + 2));
        assert_eq!((m.seq[50], m.qual[50]), (FRAG[50], 33 + 35));
        assert_eq!(m.conflicts, 2);
    }

    #[test]
    fn trimming_is_respected() {
        let (s1, s2) = (FRAG[..60].to_vec(), rc(&FRAG[18..]));
        let q = vec![b'I'; 60];
        let mut m = Merged::default();
        // 5' ends trimmed by 4 and 6; 3' ends trimmed but still overlapping.
        let (a, b) = (Mate { kept: (4, 45), ..mate(&s1, &q) }, Mate { kept: (6, 50), ..mate(&s2, &q) });
        assert!(merge_pair(78, a, b, &mut m));
        assert_eq!(m.seq, &FRAG[4..72]);
        assert_eq!(m.qual.len(), m.seq.len());
        // The mates just touch: R1 covers ..40, R2 covers 40..
        let (a, b) = (Mate { kept: (0, 40), ..mate(&s1, &q) }, Mate { kept: (0, 38), ..mate(&s2, &q) });
        assert!(merge_pair(78, a, b, &mut m));
        assert_eq!(m.seq, FRAG);
        // One base short: a gap, so no merge.
        let a = Mate { kept: (0, 39), ..a };
        assert!(!merge_pair(78, a, b, &mut m));
    }

    #[test]
    fn five_prime_trim_is_not_undone_by_the_mate() {
        // Both mates span the whole 40 bp fragment; bases trimmed from one
        // mate's 5' end must not come back from the other mate's 3' end.
        let frag = &FRAG[..40];
        let (s1, s2, q) = (frag.to_vec(), rc(frag), vec![b'I'; 40]);
        let (a, b) = (Mate { kept: (5, 40), ..mate(&s1, &q) }, Mate { kept: (3, 40), ..mate(&s2, &q) });
        let mut m = Merged::default();
        assert!(merge_pair(40, a, b, &mut m));
        assert_eq!(m.seq, &frag[5..37]);
    }

    #[test]
    fn works_without_qualities() {
        let (s1, s2) = (FRAG[..60].to_vec(), rc(&FRAG[18..]));
        let m1 = Mate { seq: &s1, qual: None, kept: (0, 60) };
        let m2 = Mate { seq: &s2, qual: None, kept: (0, 60) };
        let mut m = Merged::default();
        assert!(merge_pair(78, m1, m2, &mut m));
        assert_eq!(m.seq, FRAG);
        assert!(m.qual.is_empty());
    }
}
