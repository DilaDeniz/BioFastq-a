//! Paired-end overlap analysis.
//!
//! R2 is reverse-complemented and aligned ungapped against R1. Two layouts are
//! tried, both with early termination on too many mismatches:
//!
//! * **insert ≥ read length** — R1's suffix overlaps the start of rc(R2):
//!   `R1[off..] == rc(R2)[..]`, insert = `off + len(R2)`.
//! * **insert < read length** — the fragment is shorter than the read so both
//!   mates run into adapter: `R1[..] == rc(R2)[off..]`, insert = `len(R2) − off`.
//!   Cutting both reads to the insert size removes the adapter without
//!   needing to know its sequence.

/// Reverse complement into `out` (cleared first).
pub fn revcomp_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(seq.iter().rev().map(|&b| match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }));
}

#[inline]
fn mismatches_within(a: &[u8], b: &[u8], limit: usize) -> bool {
    let mut mm = 0;
    for (x, y) in a.iter().zip(b) {
        if !x.eq_ignore_ascii_case(y) {
            mm += 1;
            if mm > limit {
                return false;
            }
        }
    }
    true
}

/// Insert size implied by the best R1/R2 overlap, if any.
///
/// `rc2` must be the reverse complement of R2. The mismatch limit is
/// `min(max_mismatch, 20% of the overlap)`.
pub fn detect_insert(r1: &[u8], rc2: &[u8], min_overlap: usize, max_mismatch: usize) -> Option<usize> {
    let (l1, l2) = (r1.len(), rc2.len());
    if l1 < min_overlap || l2 < min_overlap {
        return None;
    }
    let limit = |ol: usize| max_mismatch.min(ol / 5);
    // Layout 1: insert >= len1 (and offsets 0 = full containment).
    for off in 0..=(l1 - min_overlap) {
        let ol = (l1 - off).min(l2);
        if mismatches_within(&r1[off..off + ol], &rc2[..ol], limit(ol)) {
            return Some(off + l2);
        }
    }
    // Layout 2: insert < read length (adapter read-through on both mates).
    for off in 1..=(l2 - min_overlap) {
        let ol = l1.min(l2 - off);
        if mismatches_within(&r1[..ol], &rc2[off..off + ol], limit(ol)) {
            return Some(l2 - off);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rc(s: &[u8]) -> Vec<u8> {
        let mut v = Vec::new();
        revcomp_into(s, &mut v);
        v
    }

    const FRAG: &[u8] = b"ACGTTGCATGCAAGCTTGACCTGAGGATCCGTAACGTTAGCATCGATCGGATCCTAGGCTAGCATGCAGGATCCAAGT";

    #[test]
    fn long_insert_overlap() {
        // Fragment of 78 bp, 60 bp reads: overlap 42 bp.
        assert_eq!(FRAG.len(), 78);
        let r1 = &FRAG[..60];
        let r2 = rc(&FRAG[18..78]);
        let ins = detect_insert(r1, &rc(&r2), 30, 5).unwrap();
        assert_eq!(ins, 78);
    }

    #[test]
    fn short_insert_read_through() {
        let frag = &FRAG[..40];
        let adapter1 = b"AGATCGGAAGAGCACACGTC";
        let adapter2 = b"AGATCGGAAGAGCGTCGTGT";
        let mut r1 = frag.to_vec();
        r1.extend_from_slice(adapter1);
        let mut r2 = rc(frag);
        r2.extend_from_slice(adapter2);
        assert_eq!(detect_insert(&r1, &rc(&r2), 30, 5), Some(40));
    }

    #[test]
    fn unrelated_reads_do_not_overlap() {
        let r1 = &FRAG[..60];
        let r2 = b"TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCC";
        assert_eq!(detect_insert(r1, &rc(r2), 30, 5), None);
    }
}
