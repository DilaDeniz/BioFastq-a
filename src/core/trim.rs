//! Read trimming and filtering.
//!
//! [`trim_record`] applies every configured step in a fixed, biologically
//! sensible order and returns the surviving `[start, end)` range of the
//! original read (so sequence and quality are sliced identically and the
//! pipeline never runs twice per read):
//!
//! 1. paired-end overlap cut (insert size shorter than the read)
//! 2. hard trim 5′ / 3′ (`--trim-front`, `--trim-tail`)
//! 3. sliding-window quality trims (`--cut-front`, `--cut-right`, `--cut-tail`)
//! 4. poly-G tail (`--poly-g`)
//! 5. 3′ per-base quality trim (`--quality-trim`)
//! 6. adapter clipping (`--trim`)
//! 7. poly-X tail (`--poly-x`)
//! 8. filters: length, N count, mean quality, expected errors, complexity

use crate::core::adapters::AdapterSet;
use crate::types::{FilterReason, ProcessConfig};

pub const STEP_HARD: u8 = 1;
pub const STEP_QUALITY: u8 = 2;
pub const STEP_POLY_G: u8 = 4;
pub const STEP_ADAPTER: u8 = 8;
pub const STEP_POLY_X: u8 = 16;
pub const STEP_OVERLAP: u8 = 32;

/// Outcome of processing one read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TrimResult {
    Keep {
        start: usize,
        end: usize,
        /// Adapter index (in the [`AdapterSet`]) and its start position in the original read.
        adapter: Option<(usize, usize)>,
        /// Bitmask of `STEP_*` constants that shortened the read.
        steps: u8,
    },
    Drop(FilterReason),
}

/// Error probability for each ASCII quality byte (Phred+33).
pub static ERR_PROB: [f32; 256] = {
    let mut t = [1.0f32; 256];
    let mut i = 33;
    // 10^(-q/10) computed via repeated multiplication (const-eval friendly).
    let step = 0.794_328_2_f32; // 10^(-0.1)
    let mut p = 1.0f32;
    while i < 256 {
        t[i] = p;
        p *= step;
        i += 1;
    }
    t
};

/// Expected number of errors in a read: Σ 10^(-Q/10).
#[inline]
pub fn expected_errors(qual: &[u8]) -> f64 {
    // Four independent sums, so the additions do not wait on each other.
    let mut acc = [0f32; 4];
    let mut chunks = qual.chunks_exact(4);
    for c in &mut chunks {
        for k in 0..4 {
            acc[k] += ERR_PROB[c[k] as usize];
        }
    }
    let rest: f32 = chunks.remainder().iter().map(|&b| ERR_PROB[b as usize]).sum();
    (((acc[0] + acc[1]) + (acc[2] + acc[3])) + rest) as f64
}

/// Trim trailing 3′ bases whose Phred score is below `threshold`. Returns the cut index.
pub fn quality_trim_3p(qual: &[u8], threshold: u8) -> usize {
    let mut cut = qual.len();
    while cut > 0 && qual[cut - 1].saturating_sub(33) < threshold {
        cut -= 1;
    }
    cut
}

/// Length to keep after removing a 3′ homopolymer run of `base` that is at least `min_len` long.
pub fn trim_poly_base(seq: &[u8], base: u8, min_len: usize) -> usize {
    let n = seq.len();
    let run = seq.iter().rev().take_while(|b| b.eq_ignore_ascii_case(&base)).count();
    if run >= min_len.max(1) {
        n - run
    } else {
        n
    }
}

#[inline]
fn window_ok(sum: u32, w: usize, threshold: u8) -> bool {
    sum / (w as u32) >= threshold as u32
}

/// Cut-right: slide a window 5′→3′ and cut at the first window whose mean Phred
/// is below `threshold` (Trimmomatic SLIDINGWINDOW). Returns the cut index.
pub fn sliding_window_cut_right(qual: &[u8], window_size: usize, threshold: u8) -> usize {
    let n = qual.len();
    if window_size == 0 || n < window_size {
        return n;
    }
    let mut wsum: u32 = qual[..window_size].iter().map(|&b| b.saturating_sub(33) as u32).sum();
    if !window_ok(wsum, window_size, threshold) {
        return 0;
    }
    for i in 1..=(n - window_size) {
        wsum -= qual[i - 1].saturating_sub(33) as u32;
        wsum += qual[i + window_size - 1].saturating_sub(33) as u32;
        if !window_ok(wsum, window_size, threshold) {
            return i;
        }
    }
    n
}

/// Cut-front: advance the start while the window mean Phred is below `threshold`.
/// Returns the new start index (== `qual.len()` if no window passes).
pub fn sliding_window_cut_front(qual: &[u8], window_size: usize, threshold: u8) -> usize {
    let n = qual.len();
    if window_size == 0 || n < window_size {
        return 0;
    }
    let mut wsum: u32 = qual[..window_size].iter().map(|&b| b.saturating_sub(33) as u32).sum();
    if window_ok(wsum, window_size, threshold) {
        return 0;
    }
    for i in 1..=(n - window_size) {
        wsum -= qual[i - 1].saturating_sub(33) as u32;
        wsum += qual[i + window_size - 1].saturating_sub(33) as u32;
        if window_ok(wsum, window_size, threshold) {
            return i;
        }
    }
    n
}

/// Cut-tail: shrink the end while the trailing window mean Phred is below `threshold`.
/// Returns the cut index (0 if no window passes).
pub fn sliding_window_cut_tail(qual: &[u8], window_size: usize, threshold: u8) -> usize {
    let n = qual.len();
    if window_size == 0 || n < window_size {
        return n;
    }
    let mut cut = n;
    let mut wsum: u32 = qual[cut - window_size..cut].iter().map(|&b| b.saturating_sub(33) as u32).sum();
    if window_ok(wsum, window_size, threshold) {
        return cut;
    }
    while cut > window_size {
        wsum -= qual[cut - 1].saturating_sub(33) as u32;
        cut -= 1;
        wsum += qual[cut - window_size].saturating_sub(33) as u32;
        if window_ok(wsum, window_size, threshold) {
            return cut;
        }
    }
    0
}

/// Sequence complexity as used by fastp: % of bases that differ from the next base.
pub fn complexity_pct(seq: &[u8]) -> f64 {
    if seq.len() < 2 {
        return 100.0;
    }
    let diff = seq.windows(2).filter(|w| !w[0].eq_ignore_ascii_case(&w[1])).count();
    diff as f64 / (seq.len() - 1) as f64 * 100.0
}

/// Apply post-trim filters to `seq[..]`/`qual[..]`.
pub fn check_filters(seq: &[u8], qual: Option<&[u8]>, cfg: &ProcessConfig) -> Option<FilterReason> {
    let len = seq.len() as u64;
    if len < cfg.effective_min_length() {
        return Some(FilterReason::TooShort);
    }
    if let Some(max) = cfg.max_length {
        if len > max {
            return Some(FilterReason::TooLong);
        }
    }
    if let Some(max_n) = cfg.max_n_bases {
        let n = seq.iter().filter(|&&b| b == b'N' || b == b'n').count() as u32;
        if n > max_n {
            return Some(FilterReason::TooManyN);
        }
    }
    if let Some(q) = qual {
        if cfg.min_avg_quality > 0 {
            if q.is_empty() {
                return Some(FilterReason::LowQuality);
            }
            let sum: u64 = q.iter().map(|&b| b.saturating_sub(33) as u64).sum();
            if sum / (q.len() as u64) < cfg.min_avg_quality as u64 {
                return Some(FilterReason::LowQuality);
            }
        }
        if let Some(max_ee) = cfg.max_expected_errors {
            if expected_errors(q) > max_ee {
                return Some(FilterReason::TooManyExpectedErrors);
            }
        }
    }
    if let Some(min_c) = cfg.low_complexity_pct {
        if complexity_pct(seq) < min_c {
            return Some(FilterReason::LowComplexity);
        }
    }
    None
}

/// Run the full trimming + filtering pipeline on one read.
///
/// `overlap_cut` is the paired-end insert size when it is shorter than the read.
pub fn trim_record(
    seq: &[u8],
    qual: Option<&[u8]>,
    cfg: &ProcessConfig,
    adapters: &AdapterSet,
    overlap_cut: Option<usize>,
) -> TrimResult {
    trim_record_with_hit(seq, qual, cfg, adapters, overlap_cut, None)
}

/// [`trim_record`], reusing `adapters.find(seq)` when the caller already
/// computed it (`known_hit`), so the adapter search usually runs once per read.
pub fn trim_record_with_hit(
    seq: &[u8],
    qual: Option<&[u8]>,
    cfg: &ProcessConfig,
    adapters: &AdapterSet,
    overlap_cut: Option<usize>,
    known_hit: Option<Option<(usize, usize)>>,
) -> TrimResult {
    let mut s = 0usize;
    let mut e = seq.len();
    let mut steps = 0u8;
    let mut adapter = None;

    // 1. Paired-end overlap cut
    if let Some(c) = overlap_cut {
        if c < e {
            e = c;
            steps |= STEP_OVERLAP;
        }
    }

    // 2. Hard trims
    let front = cfg.trim_front_bases as usize;
    if front > 0 {
        if e - s <= front {
            return TrimResult::Drop(FilterReason::TooShort);
        }
        s += front;
        steps |= STEP_HARD;
    }
    let tail = cfg.trim_tail_bases as usize;
    if tail > 0 {
        if e - s <= tail {
            return TrimResult::Drop(FilterReason::TooShort);
        }
        e -= tail;
        steps |= STEP_HARD;
    }

    // 3. Sliding-window quality trims
    if let Some(q) = qual {
        if cfg.cut_front_window > 0 {
            let st = sliding_window_cut_front(&q[s..e], cfg.cut_front_window as usize, cfg.cut_front_qual);
            if st >= e - s {
                return TrimResult::Drop(FilterReason::LowQuality);
            }
            if st > 0 {
                s += st;
                steps |= STEP_QUALITY;
            }
        }
        if cfg.cut_right_window > 0 {
            let c = sliding_window_cut_right(&q[s..e], cfg.cut_right_window as usize, cfg.cut_right_qual);
            if c == 0 {
                return TrimResult::Drop(FilterReason::LowQuality);
            }
            if s + c < e {
                e = s + c;
                steps |= STEP_QUALITY;
            }
        }
        if cfg.cut_tail_window > 0 {
            let c = sliding_window_cut_tail(&q[s..e], cfg.cut_tail_window as usize, cfg.cut_tail_qual);
            if c == 0 {
                return TrimResult::Drop(FilterReason::LowQuality);
            }
            if s + c < e {
                e = s + c;
                steps |= STEP_QUALITY;
            }
        }
    }

    // 4. Poly-G tail (2-colour chemistry no-signal artefact)
    if cfg.poly_g_min_len > 0 {
        let c = trim_poly_base(&seq[s..e], b'G', cfg.poly_g_min_len as usize);
        if s + c < e {
            e = s + c;
            steps |= STEP_POLY_G;
        }
    }

    // 5. 3′ per-base quality trim
    if cfg.quality_trim_threshold > 0 {
        if let Some(q) = qual {
            let c = quality_trim_3p(&q[s..e], cfg.quality_trim_threshold);
            if s + c < e {
                e = s + c;
                steps |= STEP_QUALITY;
            }
        }
    }

    // 6. Adapter clipping
    if cfg.trim_adapters && cfg.flags.adapter_detection {
        if let Some((pos, idx)) = adapters.find_for_trim_in(seq, s, e, cfg.adapter_min_overlap, known_hit) {
            adapter = Some((idx, s + pos));
            e = s + pos;
            steps |= STEP_ADAPTER;
        }
    }

    // 7. Poly-X tail (any homopolymer; G handled by poly-G when enabled)
    if cfg.poly_x_min_len > 0 && e > s {
        let base = seq[e - 1].to_ascii_uppercase();
        if base != b'G' || cfg.poly_g_min_len == 0 {
            let c = trim_poly_base(&seq[s..e], base, cfg.poly_x_min_len as usize);
            if s + c < e {
                e = s + c;
                steps |= STEP_POLY_X;
            }
        }
    }

    // 8. Filters
    if let Some(reason) = check_filters(&seq[s..e], qual.map(|q| &q[s..e]), cfg) {
        return TrimResult::Drop(reason);
    }
    TrimResult::Keep { start: s, end: e, adapter, steps }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(phreds: &[u8]) -> Vec<u8> {
        phreds.iter().map(|p| p + 33).collect()
    }

    #[test]
    fn quality_trim() {
        assert_eq!(quality_trim_3p(&q(&[30, 30, 30, 10, 10]), 20), 3);
        assert_eq!(quality_trim_3p(&q(&[5, 5]), 20), 0);
    }

    #[test]
    fn poly_g() {
        assert_eq!(trim_poly_base(b"ACGTGGGGGGGGGG", b'G', 10), 4);
        assert_eq!(trim_poly_base(b"ACGTGGGGG", b'G', 10), 9);
        assert_eq!(trim_poly_base(b"ACGTggggg", b'G', 5), 4);
    }

    #[test]
    fn sliding_windows() {
        let qual = q(&[30, 30, 30, 30, 5, 5, 5, 5]);
        assert_eq!(sliding_window_cut_right(&qual, 4, 20), 2);
        assert_eq!(sliding_window_cut_tail(&qual, 4, 20), 5);
        let front = q(&[2, 2, 2, 2, 30, 30, 30, 30]);
        // Windows starting at 0..=2 average < 20; the window at 3 (2,30,30,30) passes.
        assert_eq!(sliding_window_cut_front(&front, 4, 20), 3);
        assert_eq!(sliding_window_cut_front(&q(&[2, 2, 2, 2]), 4, 20), 4);
    }

    #[test]
    fn expected_errors_matches_formula() {
        let qual = q(&[10, 20, 30]);
        let ee = expected_errors(&qual);
        assert!((ee - (0.1 + 0.01 + 0.001)).abs() < 1e-4, "{ee}");
    }

    #[test]
    fn complexity() {
        assert_eq!(complexity_pct(b"AAAAAAAA"), 0.0);
        assert_eq!(complexity_pct(b"ACACACAC"), 100.0);
    }

    #[test]
    fn pipeline_clips_adapter_and_filters_short() {
        let cfg = ProcessConfig { trim_adapters: true, trim_output: true, ..Default::default() };
        let set = AdapterSet::new(&[]);
        let seq = b"ACGTTGCAACGTTGCAACGTTGCAACGTAGATCGGAAGAGCACACGTCTGAAC";
        let qual = vec![b'I'; seq.len()];
        match trim_record(seq, Some(&qual), &cfg, &set, None) {
            TrimResult::Keep { start, end, adapter, steps } => {
                assert_eq!((start, end), (0, 28));
                assert_eq!(adapter.unwrap().1, 28);
                assert!(steps & STEP_ADAPTER != 0);
            }
            other => panic!("{other:?}"),
        }
        // Adapter right at the start leaves nothing: too short.
        let dimer = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
        let dq = vec![b'I'; dimer.len()];
        assert_eq!(trim_record(dimer, Some(&dq), &cfg, &set, None), TrimResult::Drop(FilterReason::TooShort));
    }

    #[test]
    fn overlap_cut_applies_first() {
        let cfg = ProcessConfig { min_length: Some(5), ..Default::default() };
        let set = AdapterSet::new(&[]);
        let seq = b"ACGTACGTACGTACGTACGT";
        match trim_record(seq, None, &cfg, &set, Some(12)) {
            TrimResult::Keep { start, end, steps, .. } => {
                assert_eq!((start, end), (0, 12));
                assert_eq!(steps, STEP_OVERLAP);
            }
            other => panic!("{other:?}"),
        }
    }
}
