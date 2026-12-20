//! Reference-free sequencing error profile from paired-end overlaps.
//!
//! Where R1 and R2 overlap they read the same fragment base twice, from
//! opposite strands, in independent sequencing cycles; a disagreement means at
//! least one call is wrong. The mismatch rate of a base pair is the sum of the
//! two calls' error rates, so errors are estimated against a *reference bin*:
//!
//! 1. For every quality value q, base pairs where both calls have quality q
//!    disagree at rate ≈ 2·e(q): their error rate is half that.
//! 2. The reference bin r is the quality value with the lowest such rate
//!    (among values with enough data). It is not always the highest reported
//!    value: on some instruments Q40+ calls are less accurate than Q35 ones.
//! 3. Any other call is measured against mates from the reference bin: its
//!    error rate is the mismatch rate minus e(r).
//!
//! This gives, per read and without a reference genome, the empirical error
//! rate of every reported quality value (a quality-score calibration), the
//! error rate per sequencing cycle, and the substitution spectrum.

use crate::types::{ErrorProfileStats, MAX_QUAL_POSITION};

/// Quality values tracked: 0..NQ (higher values are pooled into NQ − 1).
pub const NQ: usize = 48;
/// Base pairs needed in a cell before an error rate is reported.
const MIN_OBS: u64 = 100;
/// Same-quality base pairs needed for a quality value to be the reference bin.
const MIN_REF_OBS: u64 = 2_000;

/// Index of a base A/C/G/T, either case (others → None).
#[inline]
fn base_index(b: u8) -> Option<usize> {
    match b | 0x20 {
        b'a' => Some(0),
        b'c' => Some(1),
        b'g' => Some(2),
        b't' => Some(3),
        _ => None,
    }
}

#[inline]
fn bump(v: &mut Vec<[u64; 2]>, i: usize, mm: u64) {
    if v.len() <= i {
        v.resize((i + 1).next_multiple_of(NQ), [0; 2]);
    }
    v[i][0] += 1;
    v[i][1] += mm;
}

fn add_into(dst: &mut Vec<[u64; 2]>, src: &[[u64; 2]]) {
    if dst.len() < src.len() {
        dst.resize(src.len(), [0; 2]);
    }
    for (d, s) in dst.iter_mut().zip(src) {
        d[0] += s[0];
        d[1] += s[1];
    }
}

/// Overlap counts for a run, mergeable across chunks. Every table cell is
/// (base pairs, mismatches).
#[derive(Clone, Debug, Default)]
pub struct ErrorProfile {
    /// `[q1 * NQ + q2]`: by the qualities of the R1 and R2 calls.
    by_quality: Vec<[u64; 2]>,
    /// Per mate: `[cycle * NQ + mate quality]`.
    by_cycle: [Vec<[u64; 2]>; 2],
    /// Per mate: `[mate quality][true][called]` for mismatches.
    substitutions: [Vec<[[u64; 4]; 4]>; 2],
    pub pairs: u64,
}

impl ErrorProfile {
    /// Add the overlap of one read pair with insert size `insert` (from
    /// [`detect_insert`](crate::core::overlap::detect_insert)). Qualities are
    /// Phred+33; `cycle1` / `cycle2` are the sequencing cycles of the first
    /// base of each read (non-zero when bases were removed before, e.g. a UMI).
    pub fn add_pair(
        &mut self,
        insert: usize,
        (s1, q1, cycle1): (&[u8], &[u8], usize),
        (s2, q2, cycle2): (&[u8], &[u8], usize),
    ) {
        let (l1, l2) = (s1.len(), s2.len());
        if insert == 0 || q1.len() != l1 || q2.len() != l2 {
            return;
        }
        let lo = insert.saturating_sub(l2);
        let hi = l1.min(insert);
        if lo >= hi {
            return;
        }
        self.pairs += 1;
        if self.by_quality.is_empty() {
            self.by_quality = vec![[0; 2]; NQ * NQ];
            self.substitutions = [vec![[[0; 4]; 4]; NQ], vec![[[0; 4]; 4]; NQ]];
        }
        let qi = |q: u8| (q.saturating_sub(33) as usize).min(NQ - 1);
        let last_cycle = MAX_QUAL_POSITION - 1;
        for i in lo..hi {
            let j = insert - 1 - i;
            let (Some(a), Some(b)) = (base_index(s1[i]), base_index(s2[j])) else { continue };
            // R2's call on R1's strand.
            let b_on_1 = 3 - b;
            let mm = (a != b_on_1) as u64;
            let (qa, qb) = (qi(q1[i]), qi(q2[j]));
            let cell = &mut self.by_quality[qa * NQ + qb];
            cell[0] += 1;
            cell[1] += mm;
            bump(&mut self.by_cycle[0], (cycle1 + i).min(last_cycle) * NQ + qb, mm);
            bump(&mut self.by_cycle[1], (cycle2 + j).min(last_cycle) * NQ + qa, mm);
            if mm != 0 {
                self.substitutions[0][qb][b_on_1][a] += 1;
                self.substitutions[1][qa][3 - a][b] += 1;
            }
        }
    }

    pub fn merge(&mut self, o: &ErrorProfile) {
        if o.pairs == 0 {
            return;
        }
        add_into(&mut self.by_quality, &o.by_quality);
        for m in 0..2 {
            add_into(&mut self.by_cycle[m], &o.by_cycle[m]);
            if self.substitutions[m].len() < o.substitutions[m].len() {
                self.substitutions[m].resize(o.substitutions[m].len(), [[0; 4]; 4]);
            }
            for (d, s) in self.substitutions[m].iter_mut().zip(&o.substitutions[m]) {
                for (dr, sr) in d.iter_mut().zip(s) {
                    for (x, y) in dr.iter_mut().zip(sr) {
                        *x += y;
                    }
                }
            }
        }
        self.pairs += o.pairs;
    }

    /// (base pairs, mismatches) of the R1-quality / R2-quality cell.
    fn cell(&self, q1: usize, q2: usize) -> [u64; 2] {
        self.by_quality.get(q1 * NQ + q2).copied().unwrap_or([0; 2])
    }

    /// Reference quality value and its error rate: the value whose
    /// same-quality base pairs disagree least.
    pub fn reference_bin(&self) -> Option<(usize, f64)> {
        let candidates = |min: u64| {
            (0..NQ)
                .filter_map(|q| {
                    let [n, m] = self.cell(q, q);
                    (n >= min).then(|| (q, m as f64 / n as f64 / 2.0, n))
                })
                .collect::<Vec<_>>()
        };
        let mut c = candidates(MIN_REF_OBS);
        if c.is_empty() {
            c = candidates(1);
            // Too little data for a fair comparison: use the best-populated value.
            return c.into_iter().max_by_key(|x| x.2).map(|x| (x.0, x.1));
        }
        c.into_iter().min_by(|a, b| a.1.total_cmp(&b.1).then(b.2.cmp(&a.2))).map(|x| (x.0, x.1))
    }

    /// Summary for the reports. `None` when no overlap had quality scores.
    pub fn finish(&self) -> Option<ErrorProfileStats> {
        let (bases, mismatches) = self.by_quality.iter().fold((0u64, 0u64), |(a, b), c| (a + c[0], b + c[1]));
        if bases == 0 {
            return None;
        }
        let (r, er) = self.reference_bin()?;
        // Error rate given mismatches against reference-bin mates; floored at
        // one error in (base pairs + 1) so error-free cells stay finite.
        let rate = |[n, m]: [u64; 2]| -> f64 { (m as f64 / n as f64 - er).max(1.0 / (n as f64 + 1.0)) };
        let phred = |e: f64| -10.0 * e.log10();
        let mut calibration: [Vec<(u8, f64, u64)>; 2] = Default::default();
        let mut cycle_error_pct: [Vec<f64>; 2] = Default::default();
        let mut substitutions = [[[0u64; 4]; 4]; 2];
        let mut error_pct = [0.0; 2];
        for m in 0..2 {
            let mut total = [0u64; 2];
            for q in 0..NQ {
                let c = if m == 0 { self.cell(q, r) } else { self.cell(r, q) };
                total[0] += c[0];
                total[1] += c[1];
                if c[0] >= MIN_OBS {
                    calibration[m].push((q as u8, phred(rate(c)), c[0]));
                }
            }
            if total[0] > 0 {
                error_pct[m] = rate(total) * 100.0;
            }
            let cycles = self.by_cycle[m].len() / NQ;
            cycle_error_pct[m] = (0..cycles)
                .map(|cy| {
                    let c = self.by_cycle[m][cy * NQ + r];
                    if c[0] >= MIN_OBS {
                        rate(c) * 100.0
                    } else {
                        f64::NAN
                    }
                })
                .collect();
            if let Some(s) = self.substitutions[m].get(r) {
                substitutions[m] = *s;
            }
        }
        Some(ErrorProfileStats {
            pairs: self.pairs,
            overlap_bases: bases,
            mismatches,
            mismatch_pct: mismatches as f64 / bases as f64 * 100.0,
            reference_quality: r as u8,
            reference_error_pct: er * 100.0,
            error_pct,
            calibration,
            cycle_error_pct,
            substitutions,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::overlap::revcomp_into;

    fn q(n: usize, phred: u8) -> Vec<u8> {
        vec![phred + 33; n]
    }

    #[test]
    fn counts_mismatches_in_the_overlap() {
        // Fragment of 60 bp, reads of 40 bp: overlap = R1[20..40] / R2[20..40].
        let frag: Vec<u8> = b"ACGTTGCAAGGCTTACCGATAGCTAGGCTTAACGGATCCATGCAATCGGATCCAGTCAGT".to_vec();
        let r1 = frag[..40].to_vec();
        let mut r2 = Vec::new();
        revcomp_into(&frag[20..], &mut r2);
        let mut p = ErrorProfile::default();
        p.add_pair(60, (&r1, &q(40, 37), 0), (&r2, &q(40, 37), 0));
        assert_eq!(p.cell(37, 37), [20, 0]);
        // One error in R1 at position 25, low quality.
        let mut r1e = r1.clone();
        r1e[25] = if r1e[25] == b'A' { b'C' } else { b'A' };
        let mut q1 = q(40, 37);
        q1[25] = 12 + 33;
        p.add_pair(60, (&r1e, &q1, 0), (&r2, &q(40, 37), 0));
        assert_eq!(p.cell(12, 37), [1, 1]);
        assert_eq!(p.cell(37, 37), [39, 0]);
        assert_eq!(p.by_cycle[0][25 * NQ + 37], [2, 1]);
        // R2 base facing it: cycle 60 − 1 − 25 = 34, mate (R1) quality 12.
        assert_eq!(p.by_cycle[1][34 * NQ + 12], [1, 1]);
        let t = base_index(frag[25]).unwrap();
        let c = base_index(r1e[25]).unwrap();
        assert_eq!(p.substitutions[0][37][t][c], 1);
        // No overlap → nothing recorded.
        let mut e = ErrorProfile::default();
        e.add_pair(200, (&r1, &q(40, 37), 0), (&r2, &q(40, 37), 0));
        assert_eq!(e.pairs, 0);
    }

    /// Simulated overlaps: R1 bases reported as Q20 are wrong 1% of the time;
    /// Q35 calls (both reads) 0.02%; Q41 calls (both reads) 0.2% — reported
    /// higher but less accurate, as on some HiSeq runs.
    #[test]
    fn calibration_recovers_the_true_error_rates() {
        let mut p = ErrorProfile::default();
        let mut x = 0x1234_5678u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let flip = |b: &mut u8| *b = if *b == b'A' { b'C' } else { b'A' };
        let frag: Vec<u8> = (0..150).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]).collect();
        let (e20, e35, e41) = (0.01, 0.0002, 0.002);
        for _ in 0..40_000 {
            let mut r1 = frag[..100].to_vec();
            let mut r2 = Vec::new();
            revcomp_into(&frag[50..], &mut r2);
            let (mut q1, mut q2) = (vec![0u8; 100], vec![0u8; 100]);
            for i in 0..100 {
                let (qa, ea) = match i % 3 {
                    0 => (20, e20),
                    1 => (35, e35),
                    _ => (41, e41),
                };
                let (qb, eb) = if i % 2 == 0 { (35, e35) } else { (41, e41) };
                q1[i] = qa + 33;
                q2[i] = qb + 33;
                if rnd() < ea {
                    flip(&mut r1[i]);
                }
                if rnd() < eb {
                    flip(&mut r2[i]);
                }
            }
            p.add_pair(150, (&r1, &q1, 0), (&r2, &q2, 0));
        }
        let s = p.finish().unwrap();
        assert_eq!(s.reference_quality, 35, "Q35 is the most accurate bin");
        assert!((s.reference_error_pct - 0.02).abs() < 0.008, "{}", s.reference_error_pct);
        let emp = |m: usize, q: u8| s.calibration[m].iter().find(|c| c.0 == q).unwrap().1;
        assert!((emp(0, 20) - 20.0).abs() < 0.4, "R1 Q20 → {}", emp(0, 20));
        assert!((emp(0, 41) - 27.0).abs() < 0.6, "R1 Q41 → {}", emp(0, 41));
        assert!((emp(1, 41) - 27.0).abs() < 0.6, "R2 Q41 → {}", emp(1, 41));
        assert!((emp(0, 35) - 37.0).abs() < 2.0, "R1 Q35 → {}", emp(0, 35));
        // Cycles are reported for the overlap only (R1 cycles 50–99), where
        // the facing R2 base has the reference quality (every other cycle).
        assert!(s.cycle_error_pct[0][..50].iter().all(|v| v.is_nan()));
        assert_eq!(s.cycle_error_pct[0][50..100].iter().filter(|v| v.is_finite()).count(), 25);
    }
}
