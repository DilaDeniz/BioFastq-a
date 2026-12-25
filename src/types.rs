//! Shared data types: configuration, per-file statistics and UI state.

use std::collections::HashMap;
use std::time::{Duration, Instant};

use serde::Serialize;

/// Maximum read position tracked for per-position charts (quality, base
/// content, adapter content). Bases beyond it still count in every global
/// statistic; only the per-position breakdown stops here.
pub const MAX_QUAL_POSITION: usize = 2000;
/// Phred scores 0–42 are histogrammed individually; higher scores fold into 42.
pub const PHRED_BUCKETS: usize = 43;
/// Reads sampled (from the start of the file) for overrepresented sequences,
/// the duplication-level histogram and index/barcode counting.
pub const OVERREP_SAMPLE: usize = 200_000;
/// Maximum number of quality-vs-length scatter points kept (uniform sample).
pub const MAX_QUAL_VS_LEN_POINTS: usize = 2000;
/// Exact distinct-fingerprint tracking is used for duplication until this many
/// distinct sequences have been seen; beyond it a HyperLogLog sketch takes over.
pub const EXACT_DUP_LIMIT: usize = 1 << 21;
pub const MAX_LOG_ENTRIES: usize = 1_000;
/// Default minimum length applied when trimming / filtering is active.
pub const DEFAULT_MIN_LENGTH: u64 = 20;
/// k used by the k-mer enrichment module.
pub const KMER_K: usize = 5;
/// Upper bin edges of the per-read expected-errors histogram (last bin is open).
pub const EE_BIN_EDGES: [f64; 8] = [0.1, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0];
pub const EE_BIN_LABELS: [&str; 9] = ["<0.1", "0.1-0.5", "0.5-1", "1-2", "2-3", "3-5", "5-10", "10-20", ">=20"];
/// Insert sizes above this are folded into the last histogram bucket.
pub const MAX_INSERT_SIZE: usize = 1000;

#[derive(Clone, PartialEq, Debug)]
pub enum ProcessingStatus {
    Running,
    Completed,
    Error(String),
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LogLevel {
    Info,
    Success,
    Warning,
    Error,
}

#[derive(Clone, Debug)]
pub struct LogEntry {
    pub timestamp: Duration,
    pub level: LogLevel,
    pub message: String,
}

// ---------------------------------------------------------------------------
// QC module status (FastQC-style traffic lights)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum QcStatus {
    Pass,
    Warn,
    Fail,
}

impl QcStatus {
    pub fn css_class(&self) -> &'static str {
        match self {
            QcStatus::Pass => "pass",
            QcStatus::Warn => "warn",
            QcStatus::Fail => "fail",
        }
    }
    pub fn icon(&self) -> &'static str {
        match self {
            QcStatus::Pass => "✓",
            QcStatus::Warn => "!",
            QcStatus::Fail => "✗",
        }
    }
    pub fn label(&self) -> &'static str {
        match self {
            QcStatus::Pass => "PASS",
            QcStatus::Warn => "WARN",
            QcStatus::Fail => "FAIL",
        }
    }
}

/// A single overrepresented sequence found in the sample.
#[derive(Clone, Debug, Serialize)]
pub struct OverrepSeq {
    pub sequence: String,
    pub count: u64,
    pub percentage: f64,
    pub possible_source: String,
}

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------

/// Controls which optional QC modules and outputs are enabled.
#[derive(Debug, Clone)]
pub struct FeatureFlags {
    pub kmer_analysis: bool,
    pub duplication_check: bool,
    pub per_tile_quality: bool,
    pub overrep_sequences: bool,
    pub adapter_detection: bool,
    /// Library complexity (yield curve, library size, optical duplicates).
    pub complexity: bool,
    /// PhiX spike-in screen.
    pub phix_screen: bool,
    /// Paired-end: error profile from the R1/R2 overlap.
    pub error_profile: bool,
    pub html_report: bool,
    pub json_report: bool,
}

impl Default for FeatureFlags {
    fn default() -> Self {
        Self {
            kmer_analysis: true,
            duplication_check: true,
            per_tile_quality: true,
            overrep_sequences: true,
            adapter_detection: true,
            complexity: true,
            phix_screen: true,
            error_profile: true,
            html_report: true,
            json_report: true,
        }
    }
}

/// Validate and normalise a user-supplied adapter sequence (A/C/G/T/N, ≥ 6 bp).
pub fn parse_adapter(a: &str) -> Result<Vec<u8>, String> {
    let up = a.trim().to_ascii_uppercase();
    if up.len() < 6 {
        return Err(format!("adapter '{a}' is too short (need ≥ 6 bp)"));
    }
    if let Some(c) = up.chars().find(|c| !matches!(c, 'A' | 'C' | 'G' | 'T' | 'N')) {
        return Err(format!("adapter '{a}' contains '{c}'; only A, C, G, T, N are allowed"));
    }
    Ok(up.into_bytes())
}

/// How the quality-score ASCII offset is determined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhredMode {
    /// Inspect the first records (Phred+64 if no character below `@`).
    Auto,
    Fixed(u8),
}

/// Configuration passed to the processing engine.
///
/// Statistics are computed on the **raw** reads unless *processing* is active
/// (see [`ProcessConfig::processing_active`]): any trimming or filtering option
/// switches the main statistics to the post-processing reads and additionally
/// records the raw statistics in [`FileStats::before_trim`].
#[derive(Debug, Clone)]
pub struct ProcessConfig {
    /// Write processed reads (`--trim`, or implied by `--out1`).
    pub trim_output: bool,
    /// Clip adapters (`--trim`).
    pub trim_adapters: bool,
    /// Explicit output paths for processed reads (R1 / R2). Default:
    /// `<output_dir>/<stem>_trimmed.fastq.gz`.
    pub out1: Option<String>,
    pub out2: Option<String>,
    /// gzip level for processed output (0–9).
    pub compression_level: u32,
    /// Minimum read length after processing. `None` = default (20) and does
    /// not by itself activate processing.
    pub min_length: Option<u64>,
    pub max_length: Option<u64>,
    pub output_dir: String,
    pub custom_adapters: Vec<Vec<u8>>,
    /// Minimum partial adapter overlap trimmed at the 3′ end (0 disables).
    pub adapter_min_overlap: usize,
    /// If > 0, quality-trim the 3′ end: drop trailing bases with Phred < threshold.
    pub quality_trim_threshold: u8,
    pub poly_g_min_len: u8,
    pub poly_x_min_len: u8,
    pub cut_right_window: u8,
    pub cut_right_qual: u8,
    pub cut_front_window: u8,
    pub cut_front_qual: u8,
    pub cut_tail_window: u8,
    pub cut_tail_qual: u8,
    pub trim_front_bases: u16,
    pub trim_tail_bases: u16,
    /// Discard reads whose mean Phred (post-trim) is below this (0 = off).
    pub min_avg_quality: u8,
    pub max_n_bases: Option<u32>,
    /// Discard reads whose complexity (% of bases differing from the next) is below this.
    pub low_complexity_pct: Option<f64>,
    /// Discard reads whose expected number of errors (Σ 10^(-Q/10)) exceeds this.
    pub max_expected_errors: Option<f64>,
    /// Abort on the first malformed record instead of skipping it.
    pub strict: bool,
    /// Paired-end mode: R2 path (the primary input is R1).
    pub paired_end_r2: Option<String>,
    pub flags: FeatureFlags,
    /// Force long-read mode (ONT/PacBio) regardless of auto-detection.
    pub is_long_read: bool,
    /// Stop after this many records (pairs in paired-end mode).
    pub max_reads: Option<u64>,
    pub phred: PhredMode,
    /// Paired-end overlap detection: minimum overlap and maximum mismatches.
    pub overlap_min_len: usize,
    pub overlap_max_mismatch: usize,
    /// Paired-end: correct mismatches in the R1/R2 overlap from the higher-quality mate.
    pub correction: bool,
    /// Remove exact duplicates of reads (pairs) seen earlier in the input.
    pub dedup: bool,
    /// Move a unique molecular identifier into the read name.
    pub umi: Option<UmiConfig>,
    /// Discard reads (pairs) from the PhiX spike-in.
    pub remove_phix: bool,
    /// Pixel distance for optical duplicates; `None` = by instrument (100 or 2500).
    pub optical_distance: Option<u32>,
    /// Paired-end: merge overlapping mates into one read.
    pub merge: bool,
    /// Output path of merged reads. Default: `<output_dir>/<sample>_merged.fastq.gz`.
    pub merged_out: Option<String>,
    /// Paired-end: write reads that pass while their mate is discarded here.
    pub unpaired_out: Option<String>,
    /// Write discarded reads here, unmodified, with the reason in the name.
    pub failed_out: Option<String>,
}

/// Where a UMI is read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UmiLoc {
    /// The first bases of R1 (removed from the read).
    Read1,
    /// The first bases of R2 (removed from the read).
    Read2,
    /// The index sequence at the end of an Illumina header comment.
    Index,
}

/// UMI extraction settings (`--umi LOC:LEN`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UmiConfig {
    pub loc: UmiLoc,
    /// UMI length (ignored for `Index`, which uses the whole index).
    pub len: usize,
    /// Bases removed after the UMI (spacer), read locations only.
    pub skip: usize,
    /// Text placed before the UMI in the read name: `name:PREFIX_UMI`.
    pub prefix: String,
}

impl UmiConfig {
    /// Parse `read1:8`, `read2:12`, `index` (optionally `read1:8:2` with a 2-base spacer).
    pub fn parse(spec: &str) -> Result<Self, String> {
        let mut it = spec.split(':');
        let loc = match it.next().unwrap_or("").to_ascii_lowercase().as_str() {
            "read1" | "r1" => UmiLoc::Read1,
            "read2" | "r2" => UmiLoc::Read2,
            "index" | "index1" => UmiLoc::Index,
            other => return Err(format!("unknown UMI location '{other}' (use read1:LEN, read2:LEN or index)")),
        };
        let num = |v: Option<&str>, what: &str| -> Result<usize, String> {
            v.map(|x| x.parse::<usize>().map_err(|_| format!("UMI {what} '{x}' is not a number"))).unwrap_or(Ok(0))
        };
        let len = num(it.next(), "length")?;
        let skip = num(it.next(), "spacer")?;
        if it.next().is_some() {
            return Err(format!("invalid UMI specification '{spec}'"));
        }
        if loc != UmiLoc::Index && !(1..=100).contains(&len) {
            return Err("UMI length must be between 1 and 100 (e.g. --umi read1:8)".into());
        }
        Ok(Self { loc, len, skip, prefix: "UMI".into() })
    }
}

impl Default for ProcessConfig {
    fn default() -> Self {
        Self {
            trim_output: false,
            trim_adapters: false,
            out1: None,
            out2: None,
            compression_level: 4,
            min_length: None,
            max_length: None,
            output_dir: ".".to_string(),
            custom_adapters: Vec::new(),
            adapter_min_overlap: 5,
            quality_trim_threshold: 0,
            poly_g_min_len: 0,
            poly_x_min_len: 0,
            cut_right_window: 0,
            cut_right_qual: 20,
            cut_front_window: 0,
            cut_front_qual: 20,
            cut_tail_window: 0,
            cut_tail_qual: 20,
            trim_front_bases: 0,
            trim_tail_bases: 0,
            min_avg_quality: 0,
            max_n_bases: None,
            low_complexity_pct: None,
            max_expected_errors: None,
            strict: false,
            paired_end_r2: None,
            flags: FeatureFlags::default(),
            is_long_read: false,
            max_reads: None,
            phred: PhredMode::Auto,
            overlap_min_len: 30,
            overlap_max_mismatch: 5,
            correction: false,
            dedup: false,
            umi: None,
            remove_phix: false,
            optical_distance: None,
            merge: false,
            merged_out: None,
            unpaired_out: None,
            failed_out: None,
        }
    }
}

impl ProcessConfig {
    /// True when any trimming or filtering step is configured.
    pub fn processing_active(&self) -> bool {
        self.trim_output
            || self.trim_adapters
            || self.poly_g_min_len > 0
            || self.poly_x_min_len > 0
            || self.cut_right_window > 0
            || self.cut_front_window > 0
            || self.cut_tail_window > 0
            || self.trim_front_bases > 0
            || self.trim_tail_bases > 0
            || self.quality_trim_threshold > 0
            || self.min_avg_quality > 0
            || self.max_n_bases.is_some()
            || self.low_complexity_pct.is_some()
            || self.max_expected_errors.is_some()
            || self.max_length.is_some()
            || self.min_length.is_some()
            || self.correction
            || self.dedup
            || self.umi.is_some()
            || self.remove_phix
            || self.merge
            || self.unpaired_out.is_some()
            || self.failed_out.is_some()
    }

    /// Explicit output paths for reads, with the option that set each.
    pub fn explicit_outputs(&self) -> Vec<(&'static str, &str)> {
        [
            ("--out1", &self.out1),
            ("--out2", &self.out2),
            ("--merged-out", &self.merged_out),
            ("--unpaired-out", &self.unpaired_out),
            ("--failed-out", &self.failed_out),
        ]
        .into_iter()
        .filter_map(|(o, p)| Some((o, p.as_deref()?)))
        .collect()
    }

    pub fn effective_min_length(&self) -> u64 {
        self.min_length.unwrap_or(DEFAULT_MIN_LENGTH)
    }
}

// ---------------------------------------------------------------------------
// Per-file statistics
// ---------------------------------------------------------------------------

/// Why a read was discarded during processing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FilterReason {
    TooShort,
    TooLong,
    TooManyN,
    LowQuality,
    TooManyExpectedErrors,
    LowComplexity,
    /// Paired-end: this mate passed but its partner did not.
    MateFiltered,
    /// An identical read (pair) occurred earlier in the input (`--dedup`).
    Duplicate,
    /// The read (pair) comes from the PhiX spike-in (`--remove-phix`).
    Phix,
}

impl FilterReason {
    /// Machine-readable name, as in the JSON report and `--failed-out` names.
    pub fn key(self) -> &'static str {
        match self {
            FilterReason::TooShort => "too_short",
            FilterReason::TooLong => "too_long",
            FilterReason::TooManyN => "too_many_n",
            FilterReason::LowQuality => "low_quality",
            FilterReason::TooManyExpectedErrors => "too_many_expected_errors",
            FilterReason::LowComplexity => "low_complexity",
            FilterReason::MateFiltered => "mate_filtered",
            FilterReason::Duplicate => "duplicate",
            FilterReason::Phix => "phix",
        }
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct FilterStats {
    pub too_short: u64,
    pub too_long: u64,
    pub too_many_n: u64,
    pub low_quality: u64,
    pub too_many_expected_errors: u64,
    pub low_complexity: u64,
    pub mate_filtered: u64,
    pub duplicate: u64,
    pub phix: u64,
}

impl FilterStats {
    pub fn add(&mut self, r: FilterReason) {
        match r {
            FilterReason::TooShort => self.too_short += 1,
            FilterReason::TooLong => self.too_long += 1,
            FilterReason::TooManyN => self.too_many_n += 1,
            FilterReason::LowQuality => self.low_quality += 1,
            FilterReason::TooManyExpectedErrors => self.too_many_expected_errors += 1,
            FilterReason::LowComplexity => self.low_complexity += 1,
            FilterReason::MateFiltered => self.mate_filtered += 1,
            FilterReason::Duplicate => self.duplicate += 1,
            FilterReason::Phix => self.phix += 1,
        }
    }
    pub fn merge(&mut self, o: &FilterStats) {
        self.too_short += o.too_short;
        self.too_long += o.too_long;
        self.too_many_n += o.too_many_n;
        self.low_quality += o.low_quality;
        self.too_many_expected_errors += o.too_many_expected_errors;
        self.low_complexity += o.low_complexity;
        self.mate_filtered += o.mate_filtered;
        self.duplicate += o.duplicate;
        self.phix += o.phix;
    }
    pub fn total(&self) -> u64 {
        self.too_short
            + self.too_long
            + self.too_many_n
            + self.low_quality
            + self.too_many_expected_errors
            + self.low_complexity
            + self.mate_filtered
            + self.duplicate
            + self.phix
    }
    pub fn rows(&self) -> Vec<(&'static str, u64)> {
        vec![
            ("Too short", self.too_short),
            ("Too long", self.too_long),
            ("Too many N", self.too_many_n),
            ("Low mean quality", self.low_quality),
            ("Too many expected errors", self.too_many_expected_errors),
            ("Low complexity", self.low_complexity),
            ("Mate filtered (paired)", self.mate_filtered),
            ("Duplicate (--dedup)", self.duplicate),
            ("PhiX (--remove-phix)", self.phix),
        ]
    }
}

/// What trimming did to the reads that survived processing.
#[derive(Clone, Debug, Default, Serialize)]
pub struct TrimStats {
    /// Surviving reads shortened by any step.
    pub reads_trimmed: u64,
    pub bases_removed: u64,
    pub adapter_trimmed: u64,
    pub adapter_bases_removed: u64,
    pub poly_g_trimmed: u64,
    pub poly_x_trimmed: u64,
    pub quality_trimmed: u64,
    /// Paired-end: reads cut to the insert size found by R1/R2 overlap.
    pub overlap_trimmed: u64,
    /// Reads whose name received a UMI (`--umi`).
    pub umi_extracted: u64,
    /// Paired-end: bases changed by overlap correction (`--correction`).
    pub bases_corrected: u64,
    /// Paired-end: reads with at least one corrected base.
    pub reads_corrected: u64,
}

impl TrimStats {
    pub fn merge(&mut self, o: &TrimStats) {
        self.reads_trimmed += o.reads_trimmed;
        self.bases_removed += o.bases_removed;
        self.adapter_trimmed += o.adapter_trimmed;
        self.adapter_bases_removed += o.adapter_bases_removed;
        self.poly_g_trimmed += o.poly_g_trimmed;
        self.poly_x_trimmed += o.poly_x_trimmed;
        self.quality_trimmed += o.quality_trimmed;
        self.overlap_trimmed += o.overlap_trimmed;
        self.umi_extracted += o.umi_extracted;
        self.bases_corrected += o.bases_corrected;
        self.reads_corrected += o.reads_corrected;
    }
}

/// Illumina lane summary.
#[derive(Clone, Debug, Serialize)]
pub struct LaneStats {
    pub lane: u32,
    pub reads: u64,
    pub mean_quality: f64,
}

/// Index / barcode observed in read headers.
#[derive(Clone, Debug, Serialize)]
pub struct BarcodeCount {
    pub index: String,
    pub count: u64,
    pub percentage: f64,
}

/// Run / instrument metadata derived from read headers.
#[derive(Clone, Debug, Default, Serialize)]
pub struct HeaderInfo {
    pub platform: String,
    pub instrument: Option<String>,
    pub run_id: Option<String>,
    pub flowcell: Option<String>,
    pub first_read_id: String,
    /// Reads flagged as failing the Illumina chastity filter (`:Y:` in the comment).
    pub chastity_failed: u64,
    pub top_barcodes: Vec<BarcodeCount>,
    pub barcode_sampled_reads: u64,
}

/// Optical (clustering) vs PCR duplicates among sampled duplicate reads.
#[derive(Clone, Debug, Serialize)]
pub struct OpticalStats {
    /// Maximum |Δx| and |Δy| (pixels, same tile) for an optical duplicate.
    pub distance: u32,
    /// Duplicate copies with known tile coordinates that were examined.
    pub duplicates_examined: u64,
    pub optical_duplicates: u64,
    pub optical_pct: f64,
}

/// Library complexity: distinct molecules and the expected yield of deeper sequencing.
#[derive(Clone, Debug, Serialize)]
pub struct ComplexityStats {
    /// Extrapolation model: `rational function (Good–Toulmin)` or `Lander–Waterman`.
    pub method: String,
    /// Reads (pairs) analysed.
    pub reads: u64,
    pub distinct_estimate: u64,
    /// Fraction of distinct keys sampled (1 = exact).
    pub sampling_rate: f64,
    pub sampled_keys: u64,
    /// Estimated number of distinct molecules in the library (Lander–Waterman).
    pub library_size: Option<f64>,
    /// (reads, expected distinct reads) from 0 to 10× the current depth.
    pub curve: Vec<(f64, f64)>,
    /// (depth multiplier, expected distinct reads) at 2×, 5× and 10×.
    pub projections: Vec<(f64, f64)>,
    /// (copies j, sampled sequences seen exactly j times), j = 1..50.
    pub count_histogram: Vec<(u32, u64)>,
    pub optical: Option<OpticalStats>,
}

impl ComplexityStats {
    /// Expected distinct reads at `m` × the current depth, from the projections.
    pub fn projected(&self, m: f64) -> Option<f64> {
        self.projections.iter().find(|p| (p.0 - m).abs() < 1e-9).map(|p| p.1)
    }
    /// % of new reads that would be distinct if sequencing continued
    /// (slope of the curve just above the current depth).
    pub fn marginal_distinct_pct(&self) -> Option<f64> {
        let i = self.curve.iter().position(|p| p.0 > self.reads as f64)?;
        let (a, b) = (self.curve[i - 1], self.curve[i]);
        (b.0 > a.0).then(|| ((b.1 - a.1) / (b.0 - a.0) * 100.0).clamp(0.0, 100.0))
    }
}

/// Reference-free error profile from the R1/R2 overlap (index 0 = R1, 1 = R2).
#[derive(Clone, Debug, Serialize)]
pub struct ErrorProfileStats {
    /// Overlapping pairs analysed.
    pub pairs: u64,
    /// Overlapping base pairs compared, and how many disagreed.
    pub overlap_bases: u64,
    pub mismatches: u64,
    pub mismatch_pct: f64,
    /// Reference quality value: the most accurate one, measured from base
    /// pairs where both calls have it; other calls are measured against it.
    pub reference_quality: u8,
    /// Estimated error rate (%) of reference-quality calls.
    pub reference_error_pct: f64,
    /// Estimated error rate (%) of each read's overlapping bases.
    pub error_pct: [f64; 2],
    /// Per mate: (reported Phred, empirical Phred, bases).
    pub calibration: [Vec<(u8, f64, u64)>; 2],
    /// Per mate: estimated error rate (%) per cycle (NaN = too few bases).
    pub cycle_error_pct: [Vec<f64>; 2],
    /// Per mate: substitutions[true][called] (A, C, G, T).
    pub substitutions: [[[u64; 4]; 4]; 2],
}

/// Merged read pairs (`--merge`).
#[derive(Clone, Debug, Default, Serialize)]
pub struct MergeStats {
    /// Pairs merged into one read.
    pub pairs: u64,
    pub bases: u64,
    /// Overlapping positions where the mates called different bases.
    pub conflicts: u64,
    pub quality_sum: u64,
    pub quality_bases: u64,
    pub q30_bases: u64,
}

impl MergeStats {
    pub fn mean_length(&self) -> f64 {
        self.bases as f64 / self.pairs.max(1) as f64
    }
    pub fn mean_quality(&self) -> Option<f64> {
        (self.quality_bases > 0).then(|| self.quality_sum as f64 / self.quality_bases as f64)
    }
    pub fn q30_pct(&self) -> Option<f64> {
        (self.quality_bases > 0).then(|| self.q30_bases as f64 / self.quality_bases as f64 * 100.0)
    }
}

/// Adapter reconstructed from paired-end read-through.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct InferredAdapter {
    pub sequence: String,
    /// The built-in or custom adapter it matches, if any.
    pub known_as: Option<String>,
}

/// Adapter read-through measured from the insert sizes.
#[derive(Clone, Debug, Default, Serialize)]
pub struct ReadThroughStats {
    /// Pairs whose insert is shorter than a read.
    pub pairs: u64,
    /// Adapter following the insert in R1 and in R2.
    pub adapters: [Option<InferredAdapter>; 2],
}

/// An additional file of reads written by the run.
#[derive(Clone, Debug, Serialize)]
pub struct ReadOutput {
    /// `merged`, `unpaired` or `failed`.
    pub kind: &'static str,
    pub path: String,
    pub reads: u64,
}

/// Paired-end summary computed from R1/R2 overlap analysis.
#[derive(Clone, Debug, Default, Serialize)]
pub struct PairStats {
    pub pairs: u64,
    pub pairs_passed: u64,
    pub overlapping_pairs: u64,
    /// Count per insert size (index = bp); last bucket = ≥ MAX_INSERT_SIZE.
    pub insert_size_hist: Vec<u64>,
    pub name_mismatches: u64,
    /// Pair-level library complexity (both mates form the key).
    pub complexity: Option<ComplexityStats>,
    pub error_profile: Option<ErrorProfileStats>,
    /// `None` without `--merge`.
    pub merged: Option<MergeStats>,
    /// `None` when adapter detection is off.
    pub read_through: Option<ReadThroughStats>,
}

impl PairStats {
    /// % of pairs that pass the filters and were merged.
    pub fn merged_pct(&self) -> Option<f64> {
        self.merged.as_ref().map(|m| m.pairs as f64 / self.pairs_passed.max(1) as f64 * 100.0)
    }
    pub fn read_through_pct(&self) -> Option<f64> {
        self.read_through.as_ref().map(|r| r.pairs as f64 / self.pairs.max(1) as f64 * 100.0)
    }
    pub fn overlap_pct(&self) -> f64 {
        if self.pairs == 0 {
            0.0
        } else {
            self.overlapping_pairs as f64 / self.pairs as f64 * 100.0
        }
    }
    /// (mean, median, mode) insert size over overlapping pairs.
    pub fn insert_summary(&self) -> Option<(f64, u64, u64)> {
        let total: u64 = self.insert_size_hist.iter().sum();
        if total == 0 {
            return None;
        }
        let sum: u64 = self.insert_size_hist.iter().enumerate().map(|(i, &c)| i as u64 * c).sum();
        let mean = sum as f64 / total as f64;
        let half = total.div_ceil(2);
        let mut cum = 0;
        let mut median = 0;
        for (i, &c) in self.insert_size_hist.iter().enumerate() {
            cum += c;
            if cum >= half {
                median = i as u64;
                break;
            }
        }
        let mode = self
            .insert_size_hist
            .iter()
            .enumerate()
            .max_by_key(|&(i, &c)| (c, usize::MAX - i))
            .map(|(i, _)| i as u64)
            .unwrap_or(0);
        Some((mean, median, mode))
    }
}

/// Per-file statistics accumulated during analysis.
///
/// Per-position vectors are sized to the longest read observed (capped at
/// [`MAX_QUAL_POSITION`]).
#[derive(Clone, Debug)]
pub struct FileStats {
    pub file_path: String,
    pub file_size: u64,
    pub input_format: String,
    // Counts
    pub read_count: u64,
    pub total_bases: u64,
    pub gc_count: u64,
    pub n_count: u64,
    // Quality
    pub quality_sum: u64,
    pub quality_bases: u64,
    pub q10_bases: u64,
    pub q20_bases: u64,
    pub q30_bases: u64,
    pub phred_offset: u8,
    // k-mers: flat table of 4^KMER_K counts (empty when disabled)
    pub kmer_counts: Vec<u64>,
    // Progress
    pub bytes_processed: u64,
    // Lengths
    pub min_length: u64,
    pub max_length: u64,
    pub length_histogram: HashMap<u64, u64>,
    /// (phred_sum, base_count) per position.
    pub quality_by_position: Vec<(u64, u64)>,
    // Adapters
    pub adapter_hits: u64,
    pub adapter_names: Vec<String>,
    pub adapter_counts: Vec<u64>,
    /// Per adapter: count of reads whose adapter hit starts at each position.
    pub adapter_position_hist: Vec<Vec<u64>>,
    // Trimming / filtering
    pub trimmed_reads: u64,
    pub trimmed_bases_removed: u64,
    pub trim_output_path: Option<String>,
    /// Merged, unpaired and failed reads written (the same for both mates).
    pub extra_outputs: Vec<ReadOutput>,
    pub trim: TrimStats,
    pub reads_filtered: u64,
    pub filter: FilterStats,
    // Duplication
    pub dup_rate_pct: f64,
    pub dup_method: String,
    pub distinct_fingerprints: u64,
    /// Library complexity (single-end; paired-end runs report it per pair).
    pub complexity: Option<ComplexityStats>,
    /// Input reads matching the PhiX genome (`None` when the screen is off).
    pub phix_reads: Option<u64>,
    // Per-tile / lane (Illumina)
    pub per_tile_quality: HashMap<u32, (u64, u64)>,
    pub lanes: Vec<LaneStats>,
    // Composition and distributions
    pub base_composition: Vec<[u64; 5]>,
    /// Reads per mean Phred (index = floor(mean)).
    pub quality_distribution: Vec<u64>,
    pub qual_hist_by_position: Vec<[u64; PHRED_BUCKETS]>,
    /// Phred histogram of bases beyond MAX_QUAL_POSITION.
    pub tail_qual_hist: Vec<u64>,
    pub quality_by_length_bin: HashMap<u32, (u64, u64)>,
    pub trimmed_by_adapter: HashMap<String, u64>,
    pub overrepresented_sequences: Vec<OverrepSeq>,
    pub module_status: Vec<(String, QcStatus)>,
    /// Reads per GC% of called (ACGT) bases, index 0..=100.
    pub gc_distribution: Vec<u64>,
    /// % of reads at each duplication level (9 bins), from the first OVERREP_SAMPLE reads.
    pub dup_level_histogram: Vec<f64>,
    /// Reads per expected-errors bin (see EE_BIN_LABELS).
    pub expected_errors_hist: Vec<u64>,
    // Long-read / ONT
    pub long_read_mode: bool,
    pub ont_channel_counts: HashMap<u32, u64>,
    /// (minutes_since_run_start, cumulative_reads), 5-minute buckets.
    pub reads_over_time: Vec<(u64, u64)>,
    /// Uniformly sampled (read_length, mean_phred) points.
    pub qual_vs_length: Vec<(u32, f32)>,
    // Metadata
    pub header: HeaderInfo,
    pub malformed_records: u64,
    /// Paired-end mate number (1 or 2) when produced by paired-end mode.
    pub mate: Option<u8>,
    pub pair: Option<PairStats>,
    pub processing_secs: f64,
    /// Raw (input) statistics when processing was active; the main fields then
    /// describe the reads that passed processing.
    pub before_trim: Option<Box<FileStats>>,
}

impl FileStats {
    pub fn new(file_path: String, file_size: u64) -> Self {
        Self {
            file_path,
            file_size,
            input_format: String::new(),
            read_count: 0,
            total_bases: 0,
            gc_count: 0,
            n_count: 0,
            quality_sum: 0,
            quality_bases: 0,
            q10_bases: 0,
            q20_bases: 0,
            q30_bases: 0,
            phred_offset: 33,
            kmer_counts: Vec::new(),
            bytes_processed: 0,
            min_length: u64::MAX,
            max_length: 0,
            length_histogram: HashMap::new(),
            quality_by_position: Vec::new(),
            adapter_hits: 0,
            adapter_names: Vec::new(),
            adapter_counts: Vec::new(),
            adapter_position_hist: Vec::new(),
            trimmed_reads: 0,
            trimmed_bases_removed: 0,
            trim_output_path: None,
            extra_outputs: Vec::new(),
            trim: TrimStats::default(),
            reads_filtered: 0,
            filter: FilterStats::default(),
            dup_rate_pct: 0.0,
            dup_method: String::new(),
            distinct_fingerprints: 0,
            complexity: None,
            phix_reads: None,
            per_tile_quality: HashMap::new(),
            lanes: Vec::new(),
            base_composition: Vec::new(),
            quality_distribution: vec![0; PHRED_BUCKETS],
            qual_hist_by_position: Vec::new(),
            tail_qual_hist: vec![0; PHRED_BUCKETS],
            quality_by_length_bin: HashMap::new(),
            trimmed_by_adapter: HashMap::new(),
            overrepresented_sequences: Vec::new(),
            module_status: Vec::new(),
            gc_distribution: vec![0; 101],
            dup_level_histogram: vec![0.0; 9],
            expected_errors_hist: vec![0; EE_BIN_LABELS.len()],
            long_read_mode: false,
            ont_channel_counts: HashMap::new(),
            reads_over_time: Vec::new(),
            qual_vs_length: Vec::new(),
            header: HeaderInfo::default(),
            malformed_records: 0,
            mate: None,
            pair: None,
            processing_secs: 0.0,
            before_trim: None,
        }
    }

    pub fn file_name(&self) -> &str {
        std::path::Path::new(&self.file_path).file_name().and_then(|n| n.to_str()).unwrap_or(&self.file_path)
    }

    fn pct(num: u64, den: u64) -> f64 {
        if den == 0 {
            0.0
        } else {
            num as f64 / den as f64 * 100.0
        }
    }

    /// GC% over all bases (N included in the denominator).
    pub fn gc_content(&self) -> f64 {
        Self::pct(self.gc_count, self.total_bases)
    }
    pub fn n_pct(&self) -> f64 {
        Self::pct(self.n_count, self.total_bases)
    }
    /// Arithmetic mean of per-base Phred scores.
    pub fn avg_quality(&self) -> f64 {
        if self.quality_bases == 0 {
            0.0
        } else {
            self.quality_sum as f64 / self.quality_bases as f64
        }
    }
    pub fn has_quality(&self) -> bool {
        self.quality_bases > 0
    }
    pub fn avg_length(&self) -> f64 {
        if self.read_count == 0 {
            0.0
        } else {
            self.total_bases as f64 / self.read_count as f64
        }
    }
    /// % of reads containing a full adapter seed.
    pub fn adapter_pct(&self) -> f64 {
        Self::pct(self.adapter_hits, self.read_count)
    }
    pub fn q10_pct(&self) -> f64 {
        Self::pct(self.q10_bases, self.quality_bases)
    }
    pub fn q20_pct(&self) -> f64 {
        Self::pct(self.q20_bases, self.quality_bases)
    }
    pub fn q30_pct(&self) -> f64 {
        Self::pct(self.q30_bases, self.quality_bases)
    }
    pub fn trimmed_pct(&self) -> f64 {
        Self::pct(self.trimmed_reads, self.read_count)
    }
    /// Reads seen in the input (passing + filtered).
    pub fn input_reads(&self) -> u64 {
        self.read_count + self.reads_filtered
    }
    pub fn filtered_pct(&self) -> f64 {
        Self::pct(self.reads_filtered, self.input_reads())
    }

    /// Whole-file Phred histogram (all positions, including beyond the per-position cap).
    pub fn global_qual_hist(&self) -> Vec<u64> {
        let mut h = self.tail_qual_hist.clone();
        h.resize(PHRED_BUCKETS, 0);
        for pos in &self.qual_hist_by_position {
            for (d, s) in h.iter_mut().zip(pos.iter()) {
                *d += s;
            }
        }
        h
    }

    /// Mean per-base error probability, Σ 10^(-Q/10) / bases.
    pub fn mean_error_rate(&self) -> Option<f64> {
        let h = self.global_qual_hist();
        let total: u64 = h.iter().sum();
        if total == 0 {
            return None;
        }
        let s: f64 = h.iter().enumerate().map(|(q, &c)| c as f64 * 10f64.powf(-(q as f64) / 10.0)).sum();
        Some(s / total as f64)
    }

    /// Phred score of the mean error rate — the statistically correct "average
    /// quality" (always ≤ the arithmetic mean Phred).
    pub fn error_weighted_quality(&self) -> Option<f64> {
        self.mean_error_rate().map(|p| if p <= 0.0 { 60.0 } else { -10.0 * p.log10() })
    }

    /// Number of distinct Phred values observed (≤ 4–8 indicates binned qualities, e.g. NovaSeq).
    pub fn distinct_quality_values(&self) -> usize {
        self.global_qual_hist().iter().filter(|&&c| c > 0).count()
    }

    /// Returns 0 if no reads have been seen yet.
    pub fn effective_min_length(&self) -> u64 {
        if self.min_length == u64::MAX {
            0
        } else {
            self.min_length
        }
    }

    /// N50 / N90: the length L such that reads ≥ L contain ≥ 50% / 90% of all bases.
    pub fn compute_n50_n90(&self) -> (u64, u64) {
        if self.length_histogram.is_empty() || self.total_bases == 0 {
            return (0, 0);
        }
        let mut sorted: Vec<(u64, u64)> = self.length_histogram.iter().map(|(&l, &c)| (l, c)).collect();
        sorted.sort_unstable_by_key(|&(l, _)| std::cmp::Reverse(l));
        let n50_thresh = self.total_bases.div_ceil(2);
        let n90_thresh = (self.total_bases * 9).div_ceil(10);
        let (mut cumsum, mut n50, mut n90) = (0u64, 0u64, 0u64);
        for (len, cnt) in &sorted {
            cumsum += len * cnt;
            if n50 == 0 && cumsum >= n50_thresh {
                n50 = *len;
            }
            if n90 == 0 && cumsum >= n90_thresh {
                n90 = *len;
                break;
            }
        }
        (n50, n90)
    }

    /// Median read length.
    pub fn median_length(&self) -> u64 {
        let dist = self.sorted_length_dist();
        let half = self.read_count.div_ceil(2);
        let mut cum = 0;
        for (l, c) in dist {
            cum += c;
            if cum >= half {
                return l;
            }
        }
        0
    }

    /// Average Phred quality per base position.
    pub fn avg_qual_per_position(&self) -> Vec<f64> {
        let last = self.quality_by_position.iter().rposition(|(_, c)| *c > 0).map(|p| p + 1).unwrap_or(0);
        self.quality_by_position[..last]
            .iter()
            .map(|(s, c)| if *c == 0 { 0.0 } else { *s as f64 / *c as f64 })
            .collect()
    }

    /// Read length distribution sorted by length ascending.
    pub fn sorted_length_dist(&self) -> Vec<(u64, u64)> {
        let mut v: Vec<_> = self.length_histogram.iter().map(|(&l, &c)| (l, c)).collect();
        v.sort_unstable_by_key(|(l, _)| *l);
        v
    }

    /// Per-tile quality sorted by tile ID: (tile_id, avg_phred).
    pub fn sorted_tile_quality(&self) -> Vec<(u32, f64)> {
        let mut v: Vec<(u32, f64)> = self
            .per_tile_quality
            .iter()
            .map(|(&tile, &(sum, cnt))| (tile, if cnt == 0 { 0.0 } else { sum as f64 / cnt as f64 }))
            .collect();
        v.sort_by_key(|(tile, _)| *tile);
        v
    }

    /// (A%, C%, G%, T%, N%) per position.
    pub fn base_composition_pct(&self) -> Vec<[f64; 5]> {
        let last =
            self.base_composition.iter().rposition(|counts| counts.iter().any(|&c| c > 0)).map(|p| p + 1).unwrap_or(0);
        self.base_composition[..last]
            .iter()
            .map(|counts| {
                let total: u64 = counts.iter().sum();
                if total == 0 {
                    [0.0; 5]
                } else {
                    let t = total as f64;
                    [
                        counts[0] as f64 / t * 100.0,
                        counts[1] as f64 / t * 100.0,
                        counts[2] as f64 / t * 100.0,
                        counts[3] as f64 / t * 100.0,
                        counts[4] as f64 / t * 100.0,
                    ]
                }
            })
            .collect()
    }

    pub fn n_content_per_position(&self) -> Vec<f64> {
        self.base_composition_pct().iter().map(|pct| pct[4]).collect()
    }

    /// Q25 / median / Q75 per position (nearest-rank percentiles of the Phred histogram).
    pub fn qual_percentiles_per_position(&self) -> Vec<[f64; 3]> {
        let last =
            self.qual_hist_by_position.iter().rposition(|h| h.iter().any(|&c| c > 0)).map(|p| p + 1).unwrap_or(0);
        self.qual_hist_by_position[..last]
            .iter()
            .map(|hist| {
                let p = hist_percentiles(hist, &[0.25, 0.5, 0.75]);
                [p[0] as f64, p[1] as f64, p[2] as f64]
            })
            .collect()
    }

    /// Per adapter: cumulative % of reads with that adapter starting at or before each position.
    pub fn adapter_content_curves(&self) -> Vec<(String, Vec<f64>)> {
        let n = self.base_composition.len().max(1);
        let total = self.read_count.max(1) as f64;
        self.adapter_names
            .iter()
            .zip(self.adapter_position_hist.iter())
            .zip(self.adapter_counts.iter())
            .filter(|(_, &c)| c > 0)
            .map(|((name, hist), _)| {
                let mut cum = 0u64;
                let curve = (0..n)
                    .map(|i| {
                        cum += hist.get(i).copied().unwrap_or(0);
                        cum as f64 / total * 100.0
                    })
                    .collect();
                (name.clone(), curve)
            })
            .collect()
    }

    /// Highest cumulative adapter content (%) at any position, any adapter.
    pub fn max_adapter_content(&self) -> f64 {
        self.adapter_content_curves().iter().filter_map(|(_, c)| c.last().copied()).fold(0.0, f64::max)
    }

    fn kmer_string(idx: usize) -> String {
        const B: [char; 4] = ['A', 'C', 'G', 'T'];
        (0..KMER_K).rev().map(|i| B[(idx >> (2 * i)) & 3]).collect()
    }

    /// Top N k-mers by raw count.
    pub fn top_kmers(&self, n: usize) -> Vec<(String, u64)> {
        let mut v: Vec<(usize, u64)> = self.kmer_counts.iter().copied().enumerate().filter(|&(_, c)| c > 0).collect();
        v.sort_unstable_by_key(|&(i, c)| (std::cmp::Reverse(c), i));
        v.truncate(n);
        v.into_iter().map(|(i, c)| (Self::kmer_string(i), c)).collect()
    }

    /// k-mers ranked by observed / expected ratio, where the expectation is the
    /// product of the file's mononucleotide frequencies. Returns
    /// (kmer, count, obs/exp). Only k-mers with ≥ `min_count` occurrences.
    pub fn enriched_kmers(&self, n: usize, min_count: u64) -> Vec<(String, u64, f64)> {
        let total: u64 = self.kmer_counts.iter().sum();
        if total == 0 {
            return Vec::new();
        }
        let mut base = [0u64; 4];
        for c in &self.base_composition {
            for i in 0..4 {
                base[i] += c[i];
            }
        }
        let bt: u64 = base.iter().sum();
        if bt == 0 {
            return Vec::new();
        }
        let freq: Vec<f64> = base.iter().map(|&b| b as f64 / bt as f64).collect();
        let mut v: Vec<(usize, u64, f64)> = self
            .kmer_counts
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c >= min_count)
            .map(|(i, &c)| {
                let p: f64 = (0..KMER_K).map(|k| freq[(i >> (2 * k)) & 3]).product();
                let exp = p * total as f64;
                (i, c, if exp > 0.0 { c as f64 / exp } else { 0.0 })
            })
            .collect();
        v.sort_by(|a, b| b.2.total_cmp(&a.2).then(b.1.cmp(&a.1)));
        v.truncate(n);
        v.into_iter().map(|(i, c, r)| (Self::kmer_string(i), c, r)).collect()
    }

    /// Worst module status (None if no modules computed).
    pub fn worst_status(&self) -> Option<QcStatus> {
        self.module_status.iter().map(|(_, s)| *s).max()
    }
}

/// Nearest-rank percentiles of a histogram (index = value). `ps` in (0, 1].
pub fn hist_percentiles(hist: &[u64], ps: &[f64]) -> Vec<usize> {
    let total: u64 = hist.iter().sum();
    if total == 0 {
        return vec![0; ps.len()];
    }
    ps.iter()
        .map(|&p| {
            let rank = ((p * total as f64).ceil() as u64).clamp(1, total);
            let mut cum = 0u64;
            for (v, &c) in hist.iter().enumerate() {
                cum += c;
                if cum >= rank {
                    return v;
                }
            }
            hist.len() - 1
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Shared UI state (native front-end)
// ---------------------------------------------------------------------------

/// Global state shared by the processing thread and the UI thread.
#[derive(Clone)]
pub struct SharedState {
    pub completed_files: Vec<FileStats>,
    pub current: Option<FileStats>,
    pub current_file_idx: usize,
    pub total_files: usize,
    pub start_time: Instant,
    pub status: ProcessingStatus,
    pub log_messages: Vec<LogEntry>,
}

impl SharedState {
    pub fn new(total_files: usize) -> Self {
        Self {
            completed_files: Vec::new(),
            current: None,
            current_file_idx: 0,
            total_files,
            start_time: Instant::now(),
            status: ProcessingStatus::Running,
            log_messages: Vec::new(),
        }
    }

    pub fn log(&mut self, level: LogLevel, message: String) {
        let ts = self.start_time.elapsed();
        self.log_messages.push(LogEntry { timestamp: ts, level, message });
        if self.log_messages.len() > MAX_LOG_ENTRIES {
            self.log_messages.drain(0..MAX_LOG_ENTRIES / 2);
        }
    }

    pub fn elapsed_secs(&self) -> f64 {
        self.start_time.elapsed().as_secs_f64()
    }

    pub fn active_stats(&self) -> Option<&FileStats> {
        self.current.as_ref().or_else(|| self.completed_files.last())
    }

    pub fn all_files(&self) -> Vec<&FileStats> {
        let mut all: Vec<&FileStats> = self.completed_files.iter().collect();
        if let Some(c) = &self.current {
            all.push(c);
        }
        all
    }
}

// ---------------------------------------------------------------------------
// Formatting helpers
// ---------------------------------------------------------------------------

/// File name without directories, compression and sequence extensions:
/// `/data/S1_R1.fastq.gz` → `S1_R1`. `-` (stdin) → `stdin`.
pub fn file_stem(path: &str) -> String {
    if path == "-" {
        return "stdin".to_string();
    }
    let name = std::path::Path::new(path).file_name().and_then(|n| n.to_str()).unwrap_or(path);
    let mut stem = name;
    for ext in [".gz", ".bgz", ".bz2", ".xz", ".zst", ".zstd"] {
        if stem.len() > ext.len() && stem.to_ascii_lowercase().ends_with(ext) {
            stem = &stem[..stem.len() - ext.len()];
            break;
        }
    }
    for ext in [".fastq", ".fq", ".fasta", ".fa", ".fna", ".ffn", ".fas", ".txt", ".seq"] {
        if stem.len() > ext.len() && stem.to_ascii_lowercase().ends_with(ext) {
            stem = &stem[..stem.len() - ext.len()];
            break;
        }
    }
    stem.to_string()
}

/// Longest common prefix of two stems, trimmed of trailing `_`, `.`, `-` and a
/// dangling `R`/`r` (so `S1_R1` + `S1_R2` → `S1`).
pub fn common_stem(a: &str, b: &str) -> String {
    let n = a.bytes().zip(b.bytes()).take_while(|(x, y)| x == y).count();
    let mut p = &a[..n];
    loop {
        let t = p.trim_end_matches(['_', '.', '-']);
        let t = if t.len() < p.len() {
            t
        } else {
            t.strip_suffix(['R', 'r']).filter(|s| s.ends_with(['_', '.', '-'])).unwrap_or(t)
        };
        if t.len() == p.len() {
            break;
        }
        p = t;
    }
    if p.is_empty() {
        a.to_string()
    } else {
        p.to_string()
    }
}

pub fn format_number(n: u64) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let len = bytes.len();
    let mut result = String::with_capacity(len + len / 3);
    for (i, &b) in bytes.iter().enumerate() {
        result.push(b as char);
        let remaining = len - i - 1;
        if remaining > 0 && remaining.is_multiple_of(3) {
            result.push(',');
        }
    }
    result
}

pub fn format_duration(d: Duration) -> String {
    let secs = d.as_secs();
    format!("{:02}:{:02}:{:02}", secs / 3600, (secs % 3600) / 60, secs % 60)
}

pub fn format_bases(n: u64) -> String {
    if n >= 1_000_000_000 {
        format!("{:.2} Gb", n as f64 / 1_000_000_000.0)
    } else if n >= 1_000_000 {
        format!("{:.2} Mb", n as f64 / 1_000_000.0)
    } else if n >= 1_000 {
        format!("{:.2} Kb", n as f64 / 1_000.0)
    } else {
        format!("{} bp", n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn percentiles_are_nearest_rank() {
        // 4 values at Q2 and 4 at Q30: Q25 = 2, median = 2, Q75 = 30.
        let mut h = [0u64; PHRED_BUCKETS];
        h[2] = 4;
        h[30] = 4;
        assert_eq!(hist_percentiles(&h, &[0.25, 0.5, 0.75]), vec![2, 2, 30]);
        // All mass at Q0 must give 0 (regression: old code returned the next non-zero bin).
        let mut z = [0u64; PHRED_BUCKETS];
        z[0] = 10;
        z[40] = 1;
        assert_eq!(hist_percentiles(&z, &[0.25, 0.5, 0.75]), vec![0, 0, 0]);
    }

    #[test]
    fn n50_n90_exact() {
        let mut f = FileStats::new("x".into(), 0);
        f.length_histogram.insert(100, 3);
        f.length_histogram.insert(50, 1);
        f.total_bases = 350;
        f.read_count = 4;
        // 90% of 350 = 315 bases are only reached once the 50 bp read is included.
        assert_eq!(f.compute_n50_n90(), (100, 50));
        f.length_histogram.insert(5000, 1);
        f.total_bases += 5000;
        assert_eq!(f.compute_n50_n90().0, 5000);
    }

    #[test]
    fn stems() {
        assert_eq!(file_stem("/x/S1_R1.fastq.gz"), "S1_R1");
        assert_eq!(file_stem("reads.FQ"), "reads");
        assert_eq!(file_stem("a.fasta.zst"), "a");
        assert_eq!(file_stem("-"), "stdin");
        assert_eq!(common_stem("S1_R1", "S1_R2"), "S1");
        assert_eq!(common_stem("sample_1", "sample_2"), "sample");
        assert_eq!(common_stem("a", "b"), "a");
    }

    #[test]
    fn format_helpers() {
        assert_eq!(format_number(1234567), "1,234,567");
        assert_eq!(format_number(12), "12");
        assert_eq!(format_bases(1500), "1.50 Kb");
    }
}
