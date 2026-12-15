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

/// Bits that differ between upper and lower case ASCII letters are ignored.
const CASE_MASK: u64 = 0xDFDF_DFDF_DFDF_DFDF;
const LOW7: u64 = 0x7F7F_7F7F_7F7F_7F7F;
const HIGH: u64 = 0x8080_8080_8080_8080;

/// Number of non-zero bytes in `x`.
#[inline(always)]
fn nonzero_bytes(x: u64) -> u32 {
    // One flag bit per non-zero byte, moved to bit 0 of its byte and summed
    // by a multiply (cheaper than `count_ones` without a POPCNT instruction).
    let flags = (((x & LOW7).wrapping_add(LOW7) | x) & HIGH) >> 7;
    (flags.wrapping_mul(0x0101_0101_0101_0101) >> 56) as u32
}

/// True if `a` and `b` (same length) differ, ignoring letter case, in at most
/// `limit` positions. Compares 8 bases per step and stops as soon as the
/// limit is exceeded, which for unrelated sequences is usually the first word.
#[inline]
fn mismatches_within(a: &[u8], b: &[u8], limit: usize) -> bool {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let limit = limit as u32;
    let mut mm = 0u32;
    let (mut ca, mut cb) = (a.chunks_exact(8), b.chunks_exact(8));
    for (x, y) in (&mut ca).zip(&mut cb) {
        let x = u64::from_ne_bytes(x.try_into().unwrap());
        let y = u64::from_ne_bytes(y.try_into().unwrap());
        mm += nonzero_bytes((x ^ y) & CASE_MASK);
        if mm > limit {
            return false;
        }
    }
    for (x, y) in ca.remainder().iter().zip(cb.remainder()) {
        mm += ((x ^ y) & 0xDF != 0) as u32;
    }
    mm <= limit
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

/// Phred at or above which a base can overrule its mate (`--correction`).
pub const CORRECT_HIGH_Q: u8 = 30;
/// Phred at or below which a base may be overruled.
pub const CORRECT_LOW_Q: u8 = 15;

#[inline]
fn complement(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Correct mismatches inside the overlap of a read pair with insert size
/// `insert` (as returned by [`detect_insert`]).
///
/// R1 position `i` and R2 position `insert − 1 − i` cover the same fragment
/// base. Where they disagree and one call has Phred ≥ 30 while the other has
/// Phred ≤ 15, the low-quality call is replaced by the high-quality one (and
/// takes its quality). Qualities are Phred+33. Returns the number of bases
/// changed in R1 and in R2.
pub fn correct_overlap(insert: usize, s1: &mut [u8], q1: &mut [u8], s2: &mut [u8], q2: &mut [u8]) -> (u32, u32) {
    let (l1, l2) = (s1.len(), s2.len());
    if insert == 0 || q1.len() != l1 || q2.len() != l2 {
        return (0, 0);
    }
    let lo = insert.saturating_sub(l2);
    let hi = l1.min(insert);
    let (mut c1, mut c2) = (0u32, 0u32);
    let (high, low) = (CORRECT_HIGH_Q + 33, CORRECT_LOW_Q + 33);
    for i in lo..hi {
        let j = insert - 1 - i;
        let b2 = complement(s2[j]);
        if s1[i].eq_ignore_ascii_case(&b2) {
            continue;
        }
        if q1[i] >= high && q2[j] <= low {
            s2[j] = complement(s1[i]);
            q2[j] = q1[i];
            c2 += 1;
        } else if q2[j] >= high && q1[i] <= low {
            s1[i] = b2;
            q1[i] = q2[j];
            c1 += 1;
        }
    }
    (c1, c2)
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

    #[test]
    fn word_mismatch_count_matches_bytewise() {
        let slow = |a: &[u8], b: &[u8], limit: usize| {
            a.iter().zip(b).filter(|(x, y)| !x.eq_ignore_ascii_case(y)).count() <= limit
        };
        let a = b"ACGTACGTNNacgtTTGCAGTCAGGATCCATGACGATGCAgatcGATCC";
        let mut b = a.to_vec();
        for (i, c) in [(0, b'T'), (9, b'A'), (17, b'c'), (31, b'N'), (40, b'G'), (48, b'A')] {
            b[i] = c;
        }
        b[12] = b'G'; // case-only difference (g -> G): not a mismatch
        for len in [0, 3, 8, 15, 16, 33, a.len()] {
            for limit in 0..8 {
                assert_eq!(
                    mismatches_within(&a[..len], &b[..len], limit),
                    slow(&a[..len], &b[..len], limit),
                    "len {len} limit {limit}"
                );
            }
        }
        assert!(mismatches_within(b"acgtACGTacgt", b"ACGTacgtACGT", 0), "case is ignored");
    }

    #[test]
    fn correction_uses_the_confident_mate() {
        // Fragment of 78 bp, 60 bp reads overlapping by 42 bp (R1[18..60] ↔ R2[0..42]).
        let mut s1 = FRAG[..60].to_vec();
        let mut s2 = rc(&FRAG[18..78]);
        let mut q1 = vec![b'I'; 60]; // Q40
        let mut q2 = vec![b'I'; 60];
        // R1 error at fragment position 30 (low quality), R2 error at fragment position 50 (low quality).
        s1[30] = if s1[30] == b'A' { b'C' } else { b'A' };
        q1[30] = b'#'; // Q2
        let j = 78 - 1 - 50;
        s2[j] = if s2[j] == b'A' { b'C' } else { b'A' };
        q2[j] = b'+'; // Q10
                      // A confident disagreement must be left alone.
        s1[40] = if s1[40] == b'A' { b'C' } else { b'A' };
        let ins = detect_insert(&s1, &rc(&s2), 30, 5).unwrap();
        assert_eq!(ins, 78);
        assert_eq!(correct_overlap(ins, &mut s1, &mut q1, &mut s2, &mut q2), (1, 1));
        assert_eq!(s1[30], FRAG[30]);
        assert_eq!(q1[30], b'I');
        assert_eq!(rc(&s2)[50 - 18], FRAG[50]);
        assert_ne!(s1[40], FRAG[40], "two confident calls are not changed");
        // Outside the overlap nothing is touched.
        assert_eq!(&s1[..18], &FRAG[..18]);
    }

    #[test]
    fn correction_on_short_insert_ignores_adapter_tails() {
        let frag = &FRAG[..40];
        let mut s1 = frag.to_vec();
        s1.extend_from_slice(b"AGATCGGAAGAGCACACGTC");
        let mut s2 = rc(frag);
        s2.extend_from_slice(b"AGATCGGAAGAGCGTCGTGT");
        let (mut q1, mut q2) = (vec![b'I'; 60], vec![b'I'; 60]);
        s1[5] = b'N';
        q1[5] = b'#';
        let ins = detect_insert(&s1, &rc(&s2), 30, 5).unwrap();
        assert_eq!(ins, 40);
        assert_eq!(correct_overlap(ins, &mut s1, &mut q1, &mut s2, &mut q2), (1, 0));
        assert_eq!(&s1[..40], frag);
    }
}
