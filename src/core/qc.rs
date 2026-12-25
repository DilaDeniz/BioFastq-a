//! Finalisation: turn accumulated totals into [`FileStats`], and evaluate the
//! FastQC-style pass / warn / fail modules.

use std::collections::HashMap;

use crate::core::accum::{ReadStats, LEN_HIST_CAP};
use crate::core::adapters::AdapterSet;
use crate::core::analyzer::{FileAccumulator, PairAccum, DUP_KEY_LEN};
use crate::core::complexity::optical_distance_for;
use crate::core::header::{detect_platform, illumina_run_info};
use crate::types::{
    hist_percentiles, BarcodeCount, FileStats, HeaderInfo, LaneStats, OverrepSeq, PairStats, QcStatus, PHRED_BUCKETS,
};

/// File-level facts known to the driver rather than the accumulator.
#[derive(Debug, Clone, Default)]
pub struct FinishInfo {
    pub path: String,
    pub file_size: u64,
    pub input_format: String,
    pub phred_offset: u8,
    pub first_id: Vec<u8>,
    pub long_read: bool,
    pub malformed: u64,
    pub mate: Option<u8>,
    pub trim_output_path: Option<String>,
    pub processing_secs: f64,
}

/// Copy the core per-read statistics into a [`FileStats`].
pub fn fill_from_read_stats(f: &mut FileStats, rs: &ReadStats, adapters: &AdapterSet) {
    f.read_count = rs.reads;
    f.total_bases = rs.bases;
    f.gc_count = rs.base_counts[1] + rs.base_counts[2];
    f.n_count = rs.base_counts[4];
    f.quality_sum = rs.qual_sum;
    f.quality_bases = rs.qual_bases;
    let h = rs.global_qual_hist();
    f.q10_bases = rs.bases_at_least(&h, 10);
    f.q20_bases = rs.bases_at_least(&h, 20);
    f.q30_bases = rs.bases_at_least(&h, 30);
    f.min_length = rs.min_len;
    f.max_length = rs.max_len;
    let mut lh: HashMap<u64, u64> =
        rs.len_hist.iter().enumerate().filter(|(_, &c)| c > 0).map(|(l, &c)| (l as u64, c)).collect();
    for (&l, &c) in &rs.len_overflow {
        debug_assert!(l as usize >= LEN_HIST_CAP);
        *lh.entry(l).or_insert(0) += c;
    }
    f.length_histogram = lh;
    f.quality_by_position = rs.pos_qual_sum.iter().zip(&rs.pos_qual_hist).map(|(&s, h)| (s, h.iter().sum())).collect();
    f.qual_hist_by_position = rs.pos_qual_hist.clone();
    f.base_composition = rs.pos_base.clone();
    f.tail_qual_hist = rs.tail_qual_hist.to_vec();
    f.quality_distribution = rs.read_mean_q_hist.to_vec();
    f.gc_distribution = rs.gc_hist.to_vec();
    f.expected_errors_hist = rs.ee_hist.to_vec();
    f.quality_by_length_bin =
        rs.qual_by_len_bin.iter().enumerate().filter(|(_, b)| b.1 > 0).map(|(i, &b)| (i as u32, b)).collect();
    f.adapter_hits = rs.adapter_reads;
    f.adapter_names = adapters.names();
    f.adapter_counts = rs.adapter_reads_by.clone();
    f.adapter_position_hist = rs.adapter_pos_by.clone();
    f.kmer_counts = rs.kmers.clone();
}

/// Build the final [`FileStats`] for one file / mate.
pub fn finish_file(acc: FileAccumulator, adapters: &AdapterSet, info: FinishInfo) -> FileStats {
    let mut f = FileStats::new(info.path.clone(), info.file_size);
    f.input_format = info.input_format.clone();
    f.phred_offset = info.phred_offset;
    f.bytes_processed = info.file_size;
    f.long_read_mode = info.long_read;
    f.malformed_records = info.malformed;
    f.mate = info.mate;
    f.trim_output_path = info.trim_output_path.clone();
    f.processing_secs = info.processing_secs;
    fill_from_read_stats(&mut f, &acc.main, adapters);

    // Trimming / filtering
    f.filter = acc.filter.clone();
    f.reads_filtered = acc.filter.total();
    f.trim = acc.trim.clone();
    f.trimmed_reads = acc.trim.adapter_trimmed;
    f.trimmed_bases_removed = acc.trim.bases_removed;
    f.trimmed_by_adapter = adapters
        .adapters
        .iter()
        .zip(&acc.trimmed_by_adapter)
        .filter(|(_, &c)| c > 0)
        .map(|(a, &c)| (a.name.clone(), c))
        .collect();

    // Duplication
    let (distinct, method) = acc.distinct();
    f.distinct_fingerprints = distinct;
    if acc.exact_fps.is_some() || acc.hll.estimate() > 0.0 {
        f.dup_method = method.to_string();
        if f.read_count > 0 {
            f.dup_rate_pct = f.read_count.saturating_sub(distinct) as f64 / f.read_count as f64 * 100.0;
        }
    }
    f.dup_level_histogram = dup_level_histogram(&acc.dup_sample);
    f.phix_reads = acc.phix_screen.then_some(acc.phix_reads);
    f.overrepresented_sequences = finish_overrep(&acc.overrep, acc.overrep_sampled, adapters);

    // Illumina tiles / lanes
    f.per_tile_quality = acc.tiles.clone();
    let mut lanes: Vec<LaneStats> = acc
        .lanes
        .iter()
        .map(|(&lane, &(reads, qs, qb))| LaneStats {
            lane,
            reads,
            mean_quality: if qb > 0 { qs as f64 / qb as f64 } else { 0.0 },
        })
        .collect();
    lanes.sort_by_key(|l| l.lane);
    f.lanes = lanes;

    // Long-read extras
    f.ont_channel_counts = acc.ont_channels.clone();
    f.reads_over_time = bucket_reads_over_time(&acc.ont_slots);
    let mut qvl = acc.qvl.clone();
    if qvl.len() > crate::types::MAX_QUAL_VS_LEN_POINTS {
        let step = qvl.len() as f64 / crate::types::MAX_QUAL_VS_LEN_POINTS as f64;
        qvl = (0..crate::types::MAX_QUAL_VS_LEN_POINTS).map(|i| qvl[(i as f64 * step) as usize]).collect();
    }
    f.qual_vs_length = qvl.into_iter().map(|(_, l, q)| (l, q)).collect();

    // Header metadata
    let mut header = HeaderInfo {
        platform: detect_platform(&info.first_id).to_string(),
        first_read_id: String::from_utf8_lossy(&info.first_id).into_owned(),
        chastity_failed: acc.chastity_failed,
        barcode_sampled_reads: acc.barcode_sampled,
        ..Default::default()
    };
    if let Some((inst, run, fc)) = illumina_run_info(&info.first_id) {
        header.instrument = Some(inst);
        header.run_id = Some(run);
        header.flowcell = Some(fc);
    }
    let mut bc: Vec<(&Vec<u8>, &u64)> = acc.barcodes.iter().collect();
    bc.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
    header.top_barcodes = bc
        .into_iter()
        .take(10)
        .map(|(k, &c)| BarcodeCount {
            index: String::from_utf8_lossy(k).into_owned(),
            count: c,
            percentage: c as f64 / acc.barcode_sampled.max(1) as f64 * 100.0,
        })
        .collect();
    if let Some(cx) = &acc.complexity {
        let d = acc.optical_distance.unwrap_or_else(|| optical_distance_for(header.instrument.as_deref()));
        f.complexity = cx.finish(d);
    }
    f.header = header;

    // Raw (pre-processing) statistics
    if let Some(raw) = &acc.raw {
        let mut b = FileStats::new(info.path.clone(), info.file_size);
        b.input_format = info.input_format.clone();
        b.phred_offset = info.phred_offset;
        b.long_read_mode = info.long_read;
        fill_from_read_stats(&mut b, raw, adapters);
        b.module_status = compute_module_status(&b);
        f.before_trim = Some(Box::new(b));
    }

    f.module_status = compute_module_status(&f);
    f
}

/// Lightweight live view of an in-progress file (for progress displays).
pub fn snapshot(acc: &FileAccumulator, adapters: &AdapterSet, info: &FinishInfo, bytes_processed: u64) -> FileStats {
    let mut f = FileStats::new(info.path.clone(), info.file_size);
    f.input_format = info.input_format.clone();
    f.long_read_mode = info.long_read;
    f.mate = info.mate;
    f.trim_output_path = info.trim_output_path.clone();
    fill_from_read_stats(&mut f, &acc.main, adapters);
    f.bytes_processed = bytes_processed;
    f.per_tile_quality = acc.tiles.clone();
    f.filter = acc.filter.clone();
    f.reads_filtered = acc.filter.total();
    f.trim = acc.trim.clone();
    f.trimmed_reads = acc.trim.adapter_trimmed;
    f.trimmed_bases_removed = acc.trim.bases_removed;
    let (distinct, method) = acc.distinct();
    if f.read_count > 0 && (acc.exact_fps.is_some() || acc.hll.estimate() > 0.0) {
        f.dup_method = method.to_string();
        f.distinct_fingerprints = distinct;
        f.dup_rate_pct = f.read_count.saturating_sub(distinct) as f64 / f.read_count as f64 * 100.0;
    }
    f
}

/// Paired-end summary. Complexity and the error profile are computed only
/// when `first_id` (the first R1 name, used to recognise the instrument) is
/// given, i.e. not for live progress snapshots.
pub fn finish_pair(p: &PairAccum, first_id: Option<&[u8]>, adapters: &AdapterSet) -> PairStats {
    let (complexity, error_profile) = match first_id {
        Some(id) => {
            let d = p
                .optical_distance
                .unwrap_or_else(|| optical_distance_for(illumina_run_info(id).map(|(inst, _, _)| inst).as_deref()));
            (p.complexity.as_ref().and_then(|c| c.finish(d)), p.errors.finish())
        }
        None => (None, None),
    };
    PairStats {
        pairs: p.pairs,
        pairs_passed: p.pairs_passed,
        overlapping_pairs: p.overlapping,
        insert_size_hist: p.insert_hist.clone(),
        name_mismatches: p.name_mismatches,
        complexity,
        error_profile,
        merged: p.merged.clone(),
        read_through: p.read_through.as_ref().map(|r| r.finish(adapters)),
    }
}

/// % of sampled reads at each duplication level (1, 2, 3–4, 5–9, 10–49,
/// 50–99, 100–499, 500–999, ≥1000 copies). Sums to 100.
pub fn dup_level_histogram<S: std::hash::BuildHasher>(sample: &HashMap<u64, u32, S>) -> Vec<f64> {
    let total: u64 = sample.values().map(|&c| c as u64).sum();
    if total == 0 {
        return vec![0.0; 9];
    }
    let mut bins = [0u64; 9];
    for &count in sample.values() {
        let idx = match count {
            1 => 0,
            2 => 1,
            3..=4 => 2,
            5..=9 => 3,
            10..=49 => 4,
            50..=99 => 5,
            100..=499 => 6,
            500..=999 => 7,
            _ => 8,
        };
        bins[idx] += count as u64;
    }
    bins.iter().map(|&c| c as f64 / total as f64 * 100.0).collect()
}

/// Overrepresented sequences: keys seen in ≥ 0.1% of sampled reads (and at
/// least the 99th percentile count, min 5). Top 20.
pub fn finish_overrep<S: std::hash::BuildHasher>(
    map: &HashMap<[u8; DUP_KEY_LEN], u64, S>,
    sampled: u64,
    adapters: &AdapterSet,
) -> Vec<OverrepSeq> {
    if sampled == 0 {
        return Vec::new();
    }
    let mut counts: Vec<u64> = map.values().copied().collect();
    counts.sort_unstable();
    let p99 = counts.get((counts.len() as f64 * 0.99) as usize).copied().unwrap_or(1);
    let threshold = ((sampled as f64 * 0.001).ceil() as u64).max(p99).max(5);
    let mut hits: Vec<(&[u8; DUP_KEY_LEN], u64)> =
        map.iter().filter(|(_, &c)| c >= threshold).map(|(k, &c)| (k, c)).collect();
    hits.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    hits.truncate(20);
    hits.into_iter()
        .map(|(key, count)| {
            let seq = &key[..key.iter().rposition(|&b| b != 0).map(|p| p + 1).unwrap_or(0)];
            OverrepSeq {
                sequence: String::from_utf8_lossy(seq).into_owned(),
                count,
                percentage: count as f64 / sampled as f64 * 100.0,
                possible_source: adapters.source_of(seq).unwrap_or("No hit").to_string(),
            }
        })
        .collect()
}

/// Bucket 5-minute slots into cumulative reads since the first slot.
pub fn bucket_reads_over_time(slots: &HashMap<u64, u64>) -> Vec<(u64, u64)> {
    if slots.is_empty() {
        return Vec::new();
    }
    let lo = *slots.keys().min().unwrap();
    let hi = *slots.keys().max().unwrap();
    // Coarsen if timestamps span an implausibly long time (bad clocks).
    let span = hi - lo + 1;
    let factor = span.div_ceil(5000).max(1);
    let n = ((hi - lo) / factor + 1) as usize;
    let mut buckets = vec![0u64; n];
    for (&s, &c) in slots {
        buckets[((s - lo) / factor) as usize] += c;
    }
    let mut cum = 0;
    buckets
        .iter()
        .enumerate()
        .map(|(i, &c)| {
            cum += c;
            (i as u64 * 5 * factor, cum)
        })
        .collect()
}

/// Positions covered by at least 1% of the best-covered position: ignores the
/// sparse tail of variable-length data when judging per-position modules.
fn covered_positions(f: &FileStats) -> Vec<usize> {
    let cov: Vec<u64> = f.base_composition.iter().map(|c| c.iter().sum()).collect();
    let max = cov.iter().copied().max().unwrap_or(0);
    let min_cov = (max / 100).max(1);
    cov.iter().enumerate().filter(|(_, &c)| c >= min_cov).map(|(i, _)| i).collect()
}

/// Sum of |observed − normal fit| over the per-read GC histogram, as % of reads.
pub fn gc_normal_deviation(gc_hist: &[u64]) -> Option<f64> {
    let total: u64 = gc_hist.iter().sum();
    if total < 10 {
        return None;
    }
    let t = total as f64;
    let mean = gc_hist.iter().enumerate().map(|(g, &c)| g as f64 * c as f64).sum::<f64>() / t;
    let var = gc_hist.iter().enumerate().map(|(g, &c)| c as f64 * (g as f64 - mean).powi(2)).sum::<f64>() / t;
    let sd = var.sqrt().max(1.0);
    let pdf: Vec<f64> = (0..gc_hist.len()).map(|g| (-0.5 * ((g as f64 - mean) / sd).powi(2)).exp()).collect();
    let norm: f64 = pdf.iter().sum();
    let dev: f64 = gc_hist.iter().zip(&pdf).map(|(&o, &p)| (o as f64 - p / norm * t).abs()).sum();
    Some(dev / t * 100.0)
}

/// FastQC-style module evaluation.
pub fn compute_module_status(f: &FileStats) -> Vec<(String, QcStatus)> {
    let mut m: Vec<(String, QcStatus)> = Vec::with_capacity(12);
    let lr = f.long_read_mode;
    let grade = |v: f64, warn: f64, fail: f64, higher_is_better: bool| -> QcStatus {
        if higher_is_better {
            if v < fail {
                QcStatus::Fail
            } else if v < warn {
                QcStatus::Warn
            } else {
                QcStatus::Pass
            }
        } else if v > fail {
            QcStatus::Fail
        } else if v > warn {
            QcStatus::Warn
        } else {
            QcStatus::Pass
        }
    };
    if f.read_count == 0 {
        return m;
    }
    let covered = covered_positions(f);

    if f.has_quality() {
        // Per-base quality: FastQC uses the per-position lower quartile and median.
        let pct = f.qual_percentiles_per_position();
        let (mut min_lq, mut min_med) = (f64::MAX, f64::MAX);
        for &i in covered.iter().filter(|&&i| i < pct.len()) {
            min_lq = min_lq.min(pct[i][0]);
            min_med = min_med.min(pct[i][1]);
        }
        if min_med == f64::MAX {
            min_lq = 0.0;
            min_med = 0.0;
        }
        let status = if lr {
            grade(min_med, 10.0, 7.0, true)
        } else if min_lq < 5.0 || min_med < 20.0 {
            QcStatus::Fail
        } else if min_lq < 10.0 || min_med < 25.0 {
            QcStatus::Warn
        } else {
            QcStatus::Pass
        };
        m.push(("Per-base quality".into(), status));

        // Per-sequence quality: most frequent per-read mean quality.
        let mode = f
            .quality_distribution
            .iter()
            .enumerate()
            .max_by_key(|&(q, &c)| (c, q))
            .map(|(q, _)| q as f64)
            .unwrap_or(0.0);
        let status = if lr { grade(f.avg_quality(), 10.0, 7.0, true) } else { grade(mode, 27.0, 20.0, true) };
        m.push(("Per-sequence quality".into(), status));
    }

    // Per-base sequence content
    let bc = f.base_composition_pct();
    let max_diff = covered
        .iter()
        .filter(|&&i| i < bc.len())
        .map(|&i| (bc[i][0] - bc[i][3]).abs().max((bc[i][1] - bc[i][2]).abs()))
        .fold(0.0_f64, f64::max);
    m.push(("Per-base sequence content".into(), grade(max_diff, 10.0, 20.0, false)));

    // Per-sequence GC content: deviation from a normal fit (FastQC).
    if let Some(dev) = gc_normal_deviation(&f.gc_distribution) {
        m.push(("Per-sequence GC content".into(), grade(dev, 15.0, 30.0, false)));
    }

    // N content
    let max_n = covered.iter().filter(|&&i| i < bc.len()).map(|&i| bc[i][4]).fold(0.0_f64, f64::max);
    m.push(("N content".into(), grade(max_n, 5.0, 20.0, false)));

    // Length distribution: variable lengths are expected for long reads and trimmed data.
    let status = if lr || f.before_trim.is_some() || f.max_length == f.effective_min_length() {
        QcStatus::Pass
    } else if f.effective_min_length() == 0 {
        QcStatus::Fail
    } else {
        QcStatus::Warn
    };
    m.push(("Sequence length".into(), status));

    if !f.dup_method.is_empty() {
        m.push(("Duplication level".into(), grade(f.dup_rate_pct, 20.0, 50.0, false)));
    }

    let max_over = f.overrepresented_sequences.iter().map(|s| s.percentage).fold(0.0_f64, f64::max);
    m.push((
        "Overrepresented seqs".into(),
        if f.overrepresented_sequences.is_empty() { QcStatus::Pass } else { grade(max_over, 0.1, 1.0, false) },
    ));

    if !f.adapter_names.is_empty() {
        m.push(("Adapter content".into(), grade(f.max_adapter_content(), 5.0, 10.0, false)));
    }

    // Per-tile quality: tiles well below the file mean.
    let tiles = f.sorted_tile_quality();
    if tiles.len() >= 2 {
        let mean = f.avg_quality();
        let worst = tiles.iter().map(|&(_, q)| mean - q).fold(0.0_f64, f64::max);
        m.push(("Per-tile quality".into(), grade(worst, 2.0, 5.0, false)));
    }
    m
}

/// Mean of a Phred histogram.
pub fn hist_mean(h: &[u64; PHRED_BUCKETS]) -> f64 {
    let t: u64 = h.iter().sum();
    if t == 0 {
        return 0.0;
    }
    h.iter().enumerate().map(|(q, &c)| q as f64 * c as f64).sum::<f64>() / t as f64
}

/// Median of a Phred histogram.
pub fn hist_median(h: &[u64]) -> usize {
    hist_percentiles(h, &[0.5])[0]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dup_levels_sum_to_100() {
        let mut s: HashMap<u64, u32> = HashMap::new();
        s.insert(1, 1);
        s.insert(2, 1);
        s.insert(3, 2);
        let h = dup_level_histogram(&s);
        assert!((h.iter().sum::<f64>() - 100.0).abs() < 1e-9);
        assert!((h[0] - 50.0).abs() < 1e-9 && (h[1] - 50.0).abs() < 1e-9);
    }

    #[test]
    fn gc_deviation_flags_bimodal() {
        let mut normal = vec![0u64; 101];
        for (g, v) in normal.iter_mut().enumerate().take(71).skip(30) {
            *v = (1000.0 * (-0.5 * ((g as f64 - 50.0) / 6.0).powi(2)).exp()) as u64;
        }
        let mut bimodal = vec![0u64; 101];
        bimodal[30] = 5000;
        bimodal[70] = 5000;
        assert!(gc_normal_deviation(&normal).unwrap() < 5.0);
        assert!(gc_normal_deviation(&bimodal).unwrap() > 30.0);
    }

    #[test]
    fn reads_over_time_cumulative() {
        let mut slots = HashMap::new();
        slots.insert(100, 2);
        slots.insert(102, 3);
        assert_eq!(bucket_reads_over_time(&slots), vec![(0, 2), (5, 2), (10, 5)]);
    }
}
