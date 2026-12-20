//! Library complexity and duplicate origin.
//!
//! * **How many distinct molecules does the library hold, and what would more
//!   sequencing return?** Duplicate keys are sampled by hash value: a key is
//!   kept when its 64-bit hash is ≤ a threshold that halves whenever more than
//!   [`SAMPLER_MAX_KEYS`] keys are held. Every kept key has an exact count, so
//!   the histogram of counts (how many sequences were seen once, twice, …) is
//!   an unbiased, scaled-down copy of the full histogram, in bounded memory,
//!   for any input size. From it:
//!   - **Lander–Waterman library size** (as Picard `EstimateLibraryComplexity`);
//!   - **expected distinct reads at other depths**: exact rarefaction below the
//!     current depth, and above it the Good–Toulmin series made convergent by
//!     a continued-fraction (rational function) approximation, the method of
//!     preseq (Daley & Smith, Nat Methods 2013). If no approximation is stable
//!     the Lander–Waterman model is used instead.
//! * **Optical vs PCR duplicates.** For sampled keys seen more than once, the
//!   Illumina tile coordinates of the first copies are kept; copies on the same
//!   tile within a pixel distance of each other are optical (or clustering)
//!   duplicates, the rest arose in library PCR (as Picard's optical duplicate
//!   finder, applied to sequence-identical reads).
//!
//! All state depends only on the keys and their input order, so results do
//! not depend on the number of threads.

use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::hash::BuildHasherDefault;

use crate::core::analyzer::IdentityHasher;
use crate::types::{ComplexityStats, OpticalStats};

/// Most keys held before the sampling rate halves (it then holds 0.5–1 M).
pub const SAMPLER_MAX_KEYS: usize = 1 << 20;
/// Copies whose tile coordinates are kept per key (first occurrences).
const MAX_COORDS: usize = 8;
/// Default optical-duplicate distance (pixels) for unpatterned flow cells.
pub const OPTICAL_DISTANCE_UNPATTERNED: u32 = 100;
/// Default optical-duplicate distance for patterned flow cells (ExAmp).
pub const OPTICAL_DISTANCE_PATTERNED: u32 = 2500;

/// Cluster position of a read on the flow cell.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Coord {
    /// Lane and tile packed together (`lane << 24 | tile`); [`Coord::NONE`] if unknown.
    pub loc: u32,
    pub x: u32,
    pub y: u32,
}

impl Coord {
    pub const NONE: Coord = Coord { loc: u32::MAX, x: 0, y: 0 };

    pub fn new(lane: u32, tile: u32, x: u32, y: u32) -> Self {
        Coord { loc: (lane.min(0xFF) << 24) | tile.min(0x00FF_FFFF), x, y }
    }

    #[inline]
    pub fn known(&self) -> bool {
        self.loc != u32::MAX
    }

    #[inline]
    fn near(&self, o: &Coord, d: u32) -> bool {
        self.known() && self.loc == o.loc && self.x.abs_diff(o.x) <= d && self.y.abs_diff(o.y) <= d
    }
}

#[derive(Clone, Copy, Debug)]
struct Slot {
    count: u32,
    first: Coord,
}

type IdMap<V> = HashMap<u64, V, BuildHasherDefault<IdentityHasher>>;

/// Hash-sampled key counts with the coordinates of duplicated keys.
#[derive(Clone, Debug, Default)]
pub struct ComplexitySampler {
    /// Keys with hash ≤ `u64::MAX >> shift` are kept (sampling rate 2^-shift).
    shift: u32,
    slots: IdMap<Slot>,
    /// Coordinates of the 2nd..MAX_COORDS-th copies of duplicated keys.
    extra: IdMap<Vec<Coord>>,
    /// Every key offered (sampled or not).
    reads: u64,
}

impl ComplexitySampler {
    pub fn new() -> Self {
        Self::default()
    }

    /// Keys above this value are not sampled; callers can skip work for them.
    #[inline]
    pub fn threshold(&self) -> u64 {
        u64::MAX >> self.shift
    }

    /// Count one read that was not sampled at the chunk level (hash above the
    /// threshold the chunk was given).
    #[inline]
    pub fn skip(&mut self, n: u64) {
        self.reads += n;
    }

    /// Offer one read's key (and its coordinates). Must be called in input order.
    pub fn insert(&mut self, key: u64, coord: Coord) {
        self.reads += 1;
        if key > self.threshold() {
            return;
        }
        match self.slots.entry(key) {
            Entry::Vacant(v) => {
                v.insert(Slot { count: 1, first: coord });
            }
            Entry::Occupied(mut o) => {
                let s = o.get_mut();
                s.count = s.count.saturating_add(1);
                if coord.known() && s.first.known() {
                    let v = self.extra.entry(key).or_default();
                    if v.len() + 1 < MAX_COORDS {
                        v.push(coord);
                    }
                }
            }
        }
        if self.slots.len() > SAMPLER_MAX_KEYS {
            self.shift += 1;
            let t = self.threshold();
            self.slots.retain(|&k, _| k <= t);
            self.extra.retain(|&k, _| k <= t);
        }
    }

    pub fn reads(&self) -> u64 {
        self.reads
    }

    pub fn is_empty(&self) -> bool {
        self.reads == 0
    }

    /// Fraction of keys sampled.
    pub fn rate(&self) -> f64 {
        0.5f64.powi(self.shift as i32)
    }

    /// `hist[j]` = sampled keys seen exactly `j` times (index 0 unused).
    pub fn count_histogram(&self) -> Vec<u64> {
        let mut h = vec![0u64; 2];
        for s in self.slots.values() {
            let j = s.count as usize;
            if h.len() <= j {
                h.resize(j + 1, 0);
            }
            h[j] += 1;
        }
        h
    }

    /// Optical duplicates among the stored copies of duplicated keys:
    /// copies are grouped by single linkage (same tile, |Δx| and |Δy| ≤
    /// `distance`); each group of k copies holds k − 1 optical duplicates.
    pub fn optical(&self, distance: u32) -> Option<OpticalStats> {
        let (mut examined, mut optical) = (0u64, 0u64);
        let mut pts: Vec<Coord> = Vec::with_capacity(MAX_COORDS);
        for (k, more) in &self.extra {
            let Some(s) = self.slots.get(k) else { continue };
            pts.clear();
            pts.push(s.first);
            pts.extend_from_slice(more);
            examined += (pts.len() - 1) as u64;
            optical += (pts.len() - components(&pts, distance)) as u64;
        }
        (examined > 0).then(|| OpticalStats {
            distance,
            duplicates_examined: examined,
            optical_duplicates: optical,
            optical_pct: optical as f64 / examined as f64 * 100.0,
        })
    }

    /// Complexity estimates and the yield curve.
    pub fn finish(&self, optical_distance: u32) -> Option<ComplexityStats> {
        if self.reads == 0 || self.slots.is_empty() {
            return None;
        }
        let rate = self.rate();
        let hist = self.count_histogram();
        // Scaled to the whole input.
        let scaled: Vec<f64> = hist.iter().map(|&c| c as f64 / rate).collect();
        let reads = self.reads as f64;
        let distinct: f64 = scaled.iter().sum();
        let library_size = lander_waterman(distinct, reads);

        let cf = GoodToulmin::fit(&scaled, reads);
        let method = if cf.is_some() { "rational function (Good–Toulmin)" } else { "Lander–Waterman" };
        let expected_at = |m: f64| -> Option<f64> {
            if m <= 1.0 {
                Some(rarefy(&scaled, m))
            } else if let Some(cf) = &cf {
                Some(distinct + cf.delta(m - 1.0))
            } else {
                library_size.map(|x| x * (1.0 - (-(reads * m) / x).exp()))
            }
        };
        let mut curve = Vec::new();
        for i in 0..=20 {
            let m = i as f64 / 20.0;
            curve.push((reads * m, expected_at(m).unwrap_or(0.0)));
        }
        if cf.is_some() || library_size.is_some() {
            for i in 1..=36 {
                let m = 1.0 + i as f64 * 0.25;
                if let Some(d) = expected_at(m) {
                    curve.push((reads * m, d));
                }
            }
        }
        let projections: Vec<(f64, f64)> =
            [2.0, 5.0, 10.0].iter().filter_map(|&m| expected_at(m).map(|d| (m, d.round()))).collect();
        Some(ComplexityStats {
            method: method.to_string(),
            reads: self.reads,
            distinct_estimate: distinct.round() as u64,
            sampling_rate: rate,
            sampled_keys: self.slots.len() as u64,
            library_size: library_size.map(f64::round),
            curve: curve.into_iter().map(|(x, y)| (x.round(), y.round())).collect(),
            projections,
            count_histogram: hist.iter().enumerate().skip(1).take(50).map(|(j, &c)| (j as u32, c)).collect(),
            optical: self.optical(optical_distance),
        })
    }
}

/// Number of single-linkage groups among `pts` (≤ MAX_COORDS points).
fn components(pts: &[Coord], d: u32) -> usize {
    let n = pts.len();
    let mut parent: [usize; MAX_COORDS] = std::array::from_fn(|i| i);
    fn root(p: &mut [usize; MAX_COORDS], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut groups = n;
    for i in 0..n {
        for j in i + 1..n {
            if pts[i].near(&pts[j], d) {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                if a != b {
                    parent[a] = b;
                    groups -= 1;
                }
            }
        }
    }
    groups
}

/// Default optical distance for an instrument (from the read name): 2500 px
/// for patterned flow cells (HiSeq 3000/4000/X, NovaSeq, NextSeq 1000/2000),
/// 100 px otherwise.
pub fn optical_distance_for(instrument: Option<&str>) -> u32 {
    let patterned = instrument.is_some_and(|i| {
        let b = i.as_bytes();
        let num = |k: usize| b.len() > k && b[k].is_ascii_digit();
        // A00…: NovaSeq 6000, E00…: HiSeq X, J00/K00…: HiSeq 3000/4000,
        // LH…: NovaSeq X, VH/VL…: NextSeq 1000/2000.
        (matches!(b.first(), Some(b'A' | b'E' | b'J' | b'K')) && num(1))
            || ((b.starts_with(b"LH") || b.starts_with(b"VH") || b.starts_with(b"VL")) && num(2))
    });
    if patterned {
        OPTICAL_DISTANCE_PATTERNED
    } else {
        OPTICAL_DISTANCE_UNPATTERNED
    }
}

/// Expected distinct reads when a fraction `f` (0–1) of the reads is drawn:
/// Σ_j N_j (1 − (1 − f)^j).
pub fn rarefy(hist: &[f64], f: f64) -> f64 {
    if f >= 1.0 {
        return hist.iter().sum();
    }
    let keep = 1.0 - f;
    hist.iter().enumerate().skip(1).map(|(j, &n)| n * (1.0 - keep.powi(j as i32))).sum()
}

/// Library size X under the Lander–Waterman model: `distinct = X (1 − e^(−reads/X))`.
/// Solved by bisection as in Picard. `None` when every read is distinct.
pub fn lander_waterman(distinct: f64, reads: f64) -> Option<f64> {
    if distinct <= 0.0 || reads <= 0.0 || distinct >= reads {
        return None;
    }
    let f = |x: f64| distinct / x - 1.0 + (-reads / x).exp();
    let (mut lo, mut hi) = (1.0f64, 100.0f64);
    if f(lo * distinct) < 0.0 {
        return None;
    }
    while f(hi * distinct) > 0.0 {
        hi *= 10.0;
        if hi > 1e12 {
            return None;
        }
    }
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        let v = f(mid * distinct);
        if v == 0.0 {
            return Some(mid * distinct);
        } else if v > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(distinct * (lo + hi) / 2.0)
}

/// Continued-fraction form of the Good–Toulmin series
/// Δ(t) = Σ_j (−1)^(j+1) N_j t^j, the expected number of new distinct reads
/// when sequencing `t` times as many reads again.
#[derive(Debug, Clone)]
pub struct GoodToulmin {
    s0: f64,
    alphas: Vec<f64>,
}

/// Coefficients of the power series used at most (as preseq).
const MAX_TERMS: usize = 100;
/// Largest extrapolation checked for stability: 100× the current depth.
const CHECK_T: f64 = 99.0;

impl GoodToulmin {
    /// Fit the longest stable approximation for the histogram `hist`
    /// (`hist[j]` = sequences seen j times). Stable means Δ is finite,
    /// non-negative, increasing and concave up to 100× the current depth,
    /// and never adds more distinct reads than reads.
    pub fn fit(hist: &[f64], reads: f64) -> Option<Self> {
        // Use counts up to the first gap so every coefficient is non-zero.
        let mut k = 0;
        while k + 1 < hist.len() && k < MAX_TERMS && hist[k + 1] > 0.0 {
            k += 1;
        }
        if k < 4 {
            return None;
        }
        let series: Vec<f64> = (0..k).map(|i| if i % 2 == 0 { hist[i + 1] } else { -hist[i + 1] }).collect();
        let alphas = quotient_difference(&series);
        // Odd depths give rational functions that level off (the library is
        // finite); try the deepest first.
        let mut depth = alphas.len();
        if depth.is_multiple_of(2) {
            depth = depth.saturating_sub(1);
        }
        while depth >= 3 {
            let cf = GoodToulmin { s0: series[0], alphas: alphas[..depth].to_vec() };
            if cf.stable(reads) {
                return Some(cf);
            }
            depth -= 2;
        }
        None
    }

    /// Δ(t): new distinct reads when adding `t` × the current reads.
    pub fn delta(&self, t: f64) -> f64 {
        let mut v = 1.0;
        for &a in self.alphas.iter().rev() {
            v = 1.0 - a * t / v;
        }
        t * self.s0 / v
    }

    pub fn depth(&self) -> usize {
        self.alphas.len()
    }

    fn stable(&self, reads: f64) -> bool {
        const STEPS: usize = 400;
        let mut prev = 0.0;
        let mut prev_slope = f64::INFINITY;
        for i in 1..=STEPS {
            // Denser sampling near the current depth, out to CHECK_T.
            let t = CHECK_T * (i as f64 / STEPS as f64).powi(2);
            let d = self.delta(t);
            if !d.is_finite() || d < 0.0 || d > t * reads * (1.0 + 1e-9) {
                return false;
            }
            let dt = t - CHECK_T * ((i - 1) as f64 / STEPS as f64).powi(2);
            let slope = (d - prev) / dt;
            if slope < -1e-9 * reads || slope > prev_slope * (1.0 + 1e-6) + 1e-9 * reads {
                return false;
            }
            prev = d;
            prev_slope = slope;
        }
        true
    }
}

/// Coefficients α of the continued fraction
/// `s0 / (1 − α1 t / (1 − α2 t / (1 − …)))` equal to the power series
/// Σ s_i t^i, by Rutishauser's quotient-difference algorithm. Stops at the
/// first non-finite coefficient.
pub fn quotient_difference(s: &[f64]) -> Vec<f64> {
    let n = s.len();
    let mut alphas = Vec::with_capacity(n.saturating_sub(1));
    if n < 2 {
        return alphas;
    }
    // q_1^(k) = s_{k+1} / s_k
    let mut q: Vec<f64> = (0..n - 1).map(|k| s[k + 1] / s[k]).collect();
    let mut e_prev = vec![0.0; q.len() + 1];
    while let Some(&q0) = q.first() {
        if !q0.is_finite() {
            break;
        }
        alphas.push(q0);
        if q.len() < 2 {
            break;
        }
        // e_r^(k) = e_{r−1}^(k+1) + q_r^(k+1) − q_r^(k)
        let e: Vec<f64> = (0..q.len() - 1).map(|k| e_prev[k + 1] + q[k + 1] - q[k]).collect();
        if !e[0].is_finite() || e[0] == 0.0 {
            break;
        }
        alphas.push(e[0]);
        if e.len() < 2 {
            break;
        }
        // q_{r+1}^(k) = q_r^(k+1) e_r^(k+1) / e_r^(k)
        q = (0..e.len() - 1).map(|k| q[k + 1] * e[k + 1] / e[k]).collect();
        e_prev = e;
    }
    alphas
}

#[cfg(test)]
mod tests {
    use super::*;

    /// xorshift64* — deterministic test randomness.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }
        fn unit(&mut self) -> f64 {
            (self.next() >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn mix(x: u64) -> u64 {
        let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[test]
    fn continued_fraction_reproduces_a_rational_function() {
        // g(t) = (1 + 2t) / (1 + 5t + 3t²); its series via the recurrence
        // s_i = [i==0] + 2[i==1] − 5 s_{i−1} − 3 s_{i−2}.
        let mut s = vec![0.0f64; 8];
        for i in 0..8 {
            let mut v = match i {
                0 => 1.0,
                1 => 2.0,
                _ => 0.0,
            };
            if i >= 1 {
                v -= 5.0 * s[i - 1];
            }
            if i >= 2 {
                v -= 3.0 * s[i - 2];
            }
            s[i] = v;
        }
        let a = quotient_difference(&s);
        for t in [0.01, 0.1, 0.5, 2.0] {
            let mut v = 1.0;
            for &x in a[..3].iter().rev() {
                v = 1.0 - x * t / v;
            }
            let cf = s[0] / v;
            let exact = (1.0 + 2.0 * t) / (1.0 + 5.0 * t + 3.0 * t * t);
            assert!((cf - exact).abs() < 1e-9, "t={t}: {cf} vs {exact}");
        }
        // Geometric series 1/(1 − 2t): the fraction terminates after one term.
        assert_eq!(quotient_difference(&[1.0, 2.0, 4.0, 8.0]), vec![2.0]);
    }

    #[test]
    fn lander_waterman_matches_closed_form() {
        // A library of 1e6 molecules sampled with 2e6 reads.
        let x: f64 = 1e6;
        let reads = 2e6;
        let distinct = x * (1.0 - (-reads / x).exp());
        let est = lander_waterman(distinct, reads).unwrap();
        assert!((est - x).abs() / x < 1e-6, "{est}");
        assert!(lander_waterman(100.0, 100.0).is_none());
    }

    /// Draw `reads` reads from a library with log-normally distributed
    /// abundances; return the key of each read.
    fn library(molecules: usize, reads: usize, seed: u64) -> Vec<u64> {
        let mut rng = Rng(seed);
        let mut cum = Vec::with_capacity(molecules);
        let mut total = 0.0;
        for _ in 0..molecules {
            // Box–Muller normal, σ = 0.8
            let (u1, u2) = (rng.unit().max(1e-12), rng.unit());
            let z = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
            total += (0.8 * z).exp();
            cum.push(total);
        }
        (0..reads)
            .map(|_| {
                let r = rng.unit() * total;
                let i = cum.partition_point(|&c| c < r);
                mix(i as u64)
            })
            .collect()
    }

    #[test]
    fn extrapolation_predicts_deeper_sequencing() {
        let all = library(400_000, 800_000, 7);
        let shallow = &all[..200_000];
        let mut s = ComplexitySampler::new();
        for &k in shallow {
            s.insert(k, Coord::NONE);
        }
        let c = s.finish(100).unwrap();
        assert_eq!(c.sampling_rate, 1.0);
        assert!(c.method.starts_with("rational"), "{}", c.method);
        let truth = |n: usize| all[..n].iter().collect::<std::collections::HashSet<_>>().len() as f64;
        for (m, est) in &c.projections {
            let n = (200_000.0 * m) as usize;
            if n <= all.len() {
                let t = truth(n);
                assert!((est - t).abs() / t < 0.03, "{m}×: estimated {est}, true {t}");
            }
        }
        // Rarefaction at half depth is exact in expectation.
        let half = c.curve[10];
        let t = truth(100_000);
        assert!((half.1 - t).abs() / t < 0.01, "{} vs {t}", half.1);
    }

    #[test]
    fn hash_sampling_keeps_estimates_unbiased() {
        let all = library(3_000_000, 3_000_000, 11);
        let mut s = ComplexitySampler::new();
        for &k in &all {
            s.insert(k, Coord::NONE);
        }
        assert!(s.rate() < 1.0, "the sampler should have subsampled");
        let c = s.finish(100).unwrap();
        let truth = all.iter().collect::<std::collections::HashSet<_>>().len() as f64;
        let est = c.distinct_estimate as f64;
        assert!((est - truth).abs() / truth < 0.01, "{est} vs {truth}");
        assert_eq!(c.reads, 3_000_000);
    }

    #[test]
    fn optical_duplicates_by_tile_distance() {
        let mut s = ComplexitySampler::new();
        // Key 1: original + a copy 40 px away (optical) + a copy on another tile (PCR).
        s.insert(1, Coord::new(1, 1101, 1000, 1000));
        s.insert(1, Coord::new(1, 1101, 1030, 1040));
        s.insert(1, Coord::new(1, 1102, 1000, 1000));
        // Key 2: two copies far apart on one tile (PCR).
        s.insert(2, Coord::new(1, 1101, 100, 100));
        s.insert(2, Coord::new(1, 1101, 5000, 100));
        s.insert(3, Coord::new(1, 1101, 7, 7));
        let o = s.optical(100).unwrap();
        assert_eq!((o.duplicates_examined, o.optical_duplicates), (3, 1));
        let o = s.optical(5000).unwrap();
        assert_eq!(o.optical_duplicates, 2);
        // Chained copies are one group.
        assert_eq!(components(&[Coord::new(1, 1, 0, 0), Coord::new(1, 1, 90, 0), Coord::new(1, 1, 180, 0)], 100), 1);
    }

    #[test]
    fn patterned_flow_cells() {
        assert_eq!(optical_distance_for(Some("A00123")), 2500);
        assert_eq!(optical_distance_for(Some("LH00456")), 2500);
        assert_eq!(optical_distance_for(Some("HSQ1004")), 100);
        assert_eq!(optical_distance_for(Some("M01234")), 100);
        assert_eq!(optical_distance_for(Some("NB501234")), 100);
        assert_eq!(optical_distance_for(None), 100);
    }
}
