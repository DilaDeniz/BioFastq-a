//! Report generation: HTML, JSON, MultiQC custom content and TSV summaries.
//!
//! Every function renders to a `String` (no file-system access), so the same
//! code serves the native CLI and the WebAssembly build.

pub mod assets;
pub mod html;

use serde_json::{json, Map, Value};

use crate::types::{
    common_stem, file_stem, format_number, ComplexityStats, ErrorProfileStats, FileStats, QcStatus, EE_BIN_LABELS,
    KMER_K,
};

pub use html::{render_batch_html, render_html};

/// Run-level metadata shown in reports.
#[derive(Debug, Clone, Default)]
pub struct ReportMeta {
    /// Human-readable generation time (e.g. `2026-12-14 21:03:10`).
    pub generated: String,
    pub elapsed_secs: f64,
    /// Command line used for the run, if known.
    pub command: Option<String>,
}

pub const DUP_LEVEL_LABELS: [&str; 9] = ["1", "2", "3-4", "5-9", "10-49", "50-99", "100-499", "500-999", ">=1000"];

/// Sample name of one file (`S1_R1.fastq.gz` → `S1_R1`).
pub fn sample_name(f: &FileStats) -> String {
    file_stem(&f.file_path)
}

/// Base name for report files: the file stem for one input, the common stem
/// of a paired-end pair, `batch` otherwise.
pub fn report_stem(files: &[&FileStats]) -> String {
    match files {
        [] => "report".to_string(),
        [f] => sample_name(f),
        [a, b] if a.mate == Some(1) && b.mate == Some(2) => common_stem(&sample_name(a), &sample_name(b)),
        _ => "batch".to_string(),
    }
}

pub(crate) fn status_str(s: Option<QcStatus>) -> &'static str {
    match s {
        Some(QcStatus::Pass) => "pass",
        Some(QcStatus::Warn) => "warn",
        Some(QcStatus::Fail) => "fail",
        None => "n/a",
    }
}

fn r2(v: f64) -> f64 {
    (v * 100.0).round() / 100.0
}
fn r4(v: f64) -> f64 {
    (v * 10_000.0).round() / 10_000.0
}

/// Compact metric summary (also used for the before/after comparison).
pub fn summary_json(f: &FileStats) -> Value {
    let (n50, n90) = f.compute_n50_n90();
    json!({
        "reads": f.read_count,
        "bases": f.total_bases,
        "mean_length": r2(f.avg_length()),
        "median_length": f.median_length(),
        "min_length": f.effective_min_length(),
        "max_length": f.max_length,
        "n50": n50,
        "n90": n90,
        "gc_percent": r2(f.gc_content()),
        "n_percent": r4(f.n_pct()),
        "mean_quality": r2(f.avg_quality()),
        "error_weighted_quality": f.error_weighted_quality().map(r2),
        "q10_bases_percent": r2(f.q10_pct()),
        "q20_bases_percent": r2(f.q20_pct()),
        "q30_bases_percent": r2(f.q30_pct()),
        "adapter_reads_percent": r2(f.adapter_pct()),
        "max_adapter_content_percent": r2(f.max_adapter_content()),
        "duplication_percent": if f.dup_method.is_empty() { Value::Null } else { json!(r2(f.dup_rate_pct)) },
    })
}

/// Full per-file JSON object. Keys from v2.3 are kept for compatibility.
pub fn file_json(f: &FileStats) -> Value {
    let (n50, n90) = f.compute_n50_n90();
    let mut o = Map::new();
    // --- v2.3-compatible keys ---
    o.insert("file_name".into(), json!(f.file_name()));
    o.insert("file_path".into(), json!(f.file_path));
    o.insert("read_count".into(), json!(f.read_count));
    o.insert("total_bases".into(), json!(f.total_bases));
    o.insert("average_read_length".into(), json!(r2(f.avg_length())));
    o.insert("min_read_length".into(), json!(f.effective_min_length()));
    o.insert("max_read_length".into(), json!(f.max_length));
    o.insert("n50".into(), json!(n50));
    o.insert("n90".into(), json!(n90));
    o.insert("gc_content_percent".into(), json!(r4(f.gc_content())));
    o.insert("average_phred_quality".into(), json!(r4(f.avg_quality())));
    // Historically misnamed: these are % of *bases* ≥ Q20 / Q30.
    o.insert("q20_reads_percent".into(), json!(r4(f.q20_pct())));
    o.insert("q30_reads_percent".into(), json!(r4(f.q30_pct())));
    o.insert("adapter_contamination_percent".into(), json!(r4(f.adapter_pct())));
    o.insert("duplication_rate_estimate_percent".into(), json!(r4(f.dup_rate_pct)));
    o.insert("trimmed_reads".into(), json!(f.trimmed_reads));
    o.insert("trimmed_reads_percent".into(), json!(r4(f.trimmed_pct())));
    o.insert("trim_output_path".into(), json!(f.trim_output_path));
    o.insert("top_kmers".into(), json!(f.top_kmers(20)));

    // --- v2.4 ---
    o.insert("sample".into(), json!(sample_name(f)));
    o.insert("format".into(), json!(f.input_format));
    o.insert("file_size_bytes".into(), json!(f.file_size));
    o.insert("phred_offset".into(), json!(f.phred_offset));
    o.insert("long_read_mode".into(), json!(f.long_read_mode));
    o.insert("mate".into(), json!(f.mate));
    o.insert("processing_seconds".into(), json!(r2(f.processing_secs)));
    o.insert("malformed_records".into(), json!(f.malformed_records));
    o.insert("summary".into(), summary_json(f));
    o.insert("status".into(), json!(status_str(f.worst_status())));
    let modules: Map<String, Value> =
        f.module_status.iter().map(|(n, s)| (n.clone(), json!(status_str(Some(*s))))).collect();
    o.insert("module_status".into(), Value::Object(modules));
    o.insert("header".into(), json!(f.header));
    o.insert("lanes".into(), json!(f.lanes));

    let curves = f.adapter_content_curves();
    let adapters: Vec<Value> = f
        .adapter_names
        .iter()
        .zip(&f.adapter_counts)
        .filter(|(_, &c)| c > 0)
        .map(|(name, &c)| {
            let max = curves.iter().find(|(n, _)| n == name).and_then(|(_, c)| c.last().copied()).unwrap_or(0.0);
            json!({"name": name, "reads": c, "percent": r4(c as f64 / f.read_count.max(1) as f64 * 100.0), "cumulative_percent_at_end": r4(max)})
        })
        .collect();
    o.insert("adapters".into(), json!(adapters));
    o.insert("overrepresented_sequences".into(), json!(f.overrepresented_sequences));
    if !f.dup_method.is_empty() {
        let levels: Map<String, Value> =
            DUP_LEVEL_LABELS.iter().zip(&f.dup_level_histogram).map(|(l, &p)| (l.to_string(), json!(r4(p)))).collect();
        o.insert(
            "duplication".into(),
            json!({
                "rate_percent": r4(f.dup_rate_pct),
                "method": f.dup_method,
                "distinct_sequences": f.distinct_fingerprints,
                "level_percent_of_sampled_reads": levels,
            }),
        );
    }
    if !f.kmer_counts.is_empty() {
        let enriched: Vec<Value> = f
            .enriched_kmers(20, 10)
            .into_iter()
            .map(|(k, c, r)| json!({"kmer": k, "count": c, "obs_exp": r4(r)}))
            .collect();
        o.insert("kmers".into(), json!({"k": KMER_K, "top": f.top_kmers(20), "enriched": enriched}));
    }
    o.insert(
        "filtering".into(),
        json!({
            "reads_input": f.input_reads(),
            "reads_passed": f.read_count,
            "reads_filtered": f.reads_filtered,
            "reasons": f.filter,
        }),
    );
    if f.before_trim.is_some() {
        o.insert("trimming".into(), json!({"stats": f.trim, "by_adapter": f.trimmed_by_adapter}));
    }
    if let Some(b) = &f.before_trim {
        o.insert("before_processing".into(), summary_json(b));
    }
    if !f.extra_outputs.is_empty() {
        o.insert("extra_outputs".into(), json!(f.extra_outputs));
    }
    if let Some(n) = f.phix_reads {
        o.insert("phix".into(), json!({"reads": n, "percent": r4(n as f64 / f.input_reads().max(1) as f64 * 100.0)}));
    }
    if let Some(c) = &f.complexity {
        o.insert("complexity".into(), complexity_json(c));
    }
    if let Some(p) = &f.pair {
        let ins = p.insert_summary();
        let mut pj = json!({
            "pairs": p.pairs,
            "pairs_passed": p.pairs_passed,
            "overlapping_pairs": p.overlapping_pairs,
            "overlap_percent": r2(p.overlap_pct()),
            "insert_size_mean": ins.map(|i| r2(i.0)),
            "insert_size_median": ins.map(|i| i.1),
            "insert_size_mode": ins.map(|i| i.2),
            "name_mismatches": p.name_mismatches,
        });
        if let Some(m) = &p.merged {
            pj["merged"] = json!({
                "pairs": m.pairs,
                "percent_of_passing_pairs": p.merged_pct().map(r2),
                "bases": m.bases,
                "mean_length": r2(m.mean_length()),
                "mean_quality": m.mean_quality().map(r2),
                "q30_bases_percent": m.q30_pct().map(r2),
                "conflicting_bases": m.conflicts,
            });
        }
        if let Some(r) = &p.read_through {
            pj["adapter_read_through"] = json!({
                "pairs": r.pairs,
                "percent": p.read_through_pct().map(r2),
                "read1_adapter": r.adapters[0],
                "read2_adapter": r.adapters[1],
            });
        }
        if let Some(c) = &p.complexity {
            pj["complexity"] = complexity_json(c);
        }
        if let Some(e) = &p.error_profile {
            pj["error_profile"] = error_profile_json(e);
        }
        o.insert("pair".into(), pj);
    }
    let ee: Map<String, Value> =
        EE_BIN_LABELS.iter().zip(&f.expected_errors_hist).map(|(l, &c)| (l.to_string(), json!(c))).collect();
    let adapter_curves: Map<String, Value> =
        curves.into_iter().map(|(n, c)| (n, json!(c.into_iter().map(r4).collect::<Vec<_>>()))).collect();
    o.insert(
        "distributions".into(),
        json!({
            "per_base_quality_mean": f.avg_qual_per_position().into_iter().map(r2).collect::<Vec<_>>(),
            "per_base_quality_q25_q50_q75": f.qual_percentiles_per_position(),
            "per_base_content_percent_acgtn": f.base_composition_pct().into_iter().map(|p| p.map(r2)).collect::<Vec<_>>(),
            "per_read_mean_quality": f.quality_distribution,
            "per_read_gc_percent": f.gc_distribution,
            "length": f.sorted_length_dist(),
            "expected_errors": ee,
            "adapter_content_cumulative_percent": adapter_curves,
            "per_tile_mean_quality": f.sorted_tile_quality().into_iter().map(|(t, q)| json!([t, r2(q)])).collect::<Vec<_>>(),
        }),
    );
    Value::Object(o)
}

/// Library complexity section of the JSON report.
pub fn complexity_json(c: &ComplexityStats) -> Value {
    let proj: Map<String, Value> =
        c.projections.iter().map(|&(m, d)| (format!("{m}x"), json!(d.round() as u64))).collect();
    json!({
        "method": c.method,
        "reads": c.reads,
        "distinct_reads_estimate": c.distinct_estimate,
        "sampling_rate": c.sampling_rate,
        "library_size_estimate": c.library_size.map(|x| x.round() as u64),
        "projected_distinct_reads": proj,
        "marginal_distinct_percent": c.marginal_distinct_pct().map(r2),
        "curve_reads_distinct": c.curve.iter().map(|&(x, y)| [x as u64, y as u64]).collect::<Vec<_>>(),
        "count_histogram": c.count_histogram,
        "optical_duplicates": c.optical.as_ref().map(|o| json!({
            "distance_pixels": o.distance,
            "duplicates_examined": o.duplicates_examined,
            "optical": o.optical_duplicates,
            "optical_percent": r2(o.optical_pct),
        })),
    })
}

/// Overlap error-profile section of the JSON report.
pub fn error_profile_json(e: &ErrorProfileStats) -> Value {
    const B: [char; 4] = ['A', 'C', 'G', 'T'];
    let mate = |m: usize| {
        let mut subs = Map::new();
        for (t, row) in e.substitutions[m].iter().enumerate() {
            for (c, &n) in row.iter().enumerate() {
                if t != c {
                    subs.insert(format!("{}>{}", B[t], B[c]), json!(n));
                }
            }
        }
        json!({
            "error_percent": r4(e.error_pct[m]),
            "calibration": e.calibration[m].iter().map(|&(q, emp, n)| json!({"reported": q, "empirical": r2(emp), "bases": n})).collect::<Vec<_>>(),
            "cycle_error_percent": e.cycle_error_pct[m].iter().map(|&v| v.is_finite().then(|| r4(v))).collect::<Vec<_>>(),
            "substitutions": subs,
        })
    };
    json!({
        "overlapping_pairs": e.pairs,
        "overlap_bases": e.overlap_bases,
        "mismatches": e.mismatches,
        "mismatch_percent": r4(e.mismatch_pct),
        "reference_quality": e.reference_quality,
        "reference_error_percent": r4(e.reference_error_pct),
        "read1": mate(0),
        "read2": mate(1),
    })
}

/// Complete JSON document for a run.
pub fn json_value(files: &[&FileStats], meta: &ReportMeta) -> Value {
    json!({
        "tool": "BioFastq-A",
        "version": crate::VERSION,
        "schema_version": 2,
        "generated": meta.generated,
        "processing_time_seconds": r2(meta.elapsed_secs),
        "command": meta.command,
        "files": files.iter().map(|f| file_json(f)).collect::<Vec<_>>(),
    })
}

pub fn render_json(files: &[&FileStats], meta: &ReportMeta) -> String {
    serde_json::to_string_pretty(&json_value(files, meta)).expect("JSON serialisation cannot fail")
}

/// MultiQC custom-content file (`*_mqc.json`) with General Statistics columns.
/// See <https://multiqc.info/docs/custom_content/>.
pub fn render_multiqc(files: &[&FileStats]) -> String {
    let mut data = Map::new();
    for f in files {
        let (n50, _) = f.compute_n50_n90();
        let mut m = Map::new();
        m.insert("total_sequences".into(), json!(f.read_count));
        m.insert("total_bases".into(), json!(f.total_bases));
        m.insert("avg_sequence_length".into(), json!(r2(f.avg_length())));
        m.insert("percent_gc".into(), json!(r2(f.gc_content())));
        m.insert("mean_quality".into(), json!(r2(f.avg_quality())));
        m.insert("percent_q30".into(), json!(r2(f.q30_pct())));
        m.insert("percent_adapter".into(), json!(r2(f.adapter_pct())));
        if !f.dup_method.is_empty() {
            m.insert("percent_duplicates".into(), json!(r2(f.dup_rate_pct)));
        }
        m.insert("n50".into(), json!(n50));
        if let Some(p) = phix_pct(f) {
            m.insert("percent_phix".into(), json!(r4(p)));
        }
        if let Some(c) = complexity_of(f) {
            m.insert("percent_distinct".into(), json!(r2(c.distinct_estimate as f64 / c.reads.max(1) as f64 * 100.0)));
            if let Some(x) = c.library_size {
                m.insert("library_size".into(), json!(x.round()));
            }
            if let Some(o) = &c.optical {
                m.insert("percent_optical_duplicates".into(), json!(r2(o.optical_pct)));
            }
        }
        if let Some(e) = overlap_error_pct(f) {
            m.insert("percent_overlap_error".into(), json!(r4(e)));
        }
        if let Some(p) = f.pair.as_ref().and_then(|p| p.merged_pct()) {
            m.insert("percent_merged".into(), json!(r2(p)));
        }
        if f.before_trim.is_some() {
            m.insert("percent_passing_filter".into(), json!(r2(100.0 - f.filtered_pct())));
        }
        data.insert(sample_name(f), Value::Object(m));
    }
    let pconfig = json!({
        "total_sequences": {"title": "Reads", "description": "Total reads", "format": "{:,.0f}", "scale": "Blues", "shared_key": "read_count"},
        "percent_gc": {"title": "% GC", "description": "GC content (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}", "scale": "RdYlGn"},
        "avg_sequence_length": {"title": "Avg len", "description": "Mean read length (bp)", "suffix": " bp", "format": "{:.0f}"},
        "mean_quality": {"title": "Mean Q", "description": "Mean Phred quality", "min": 0, "max": 42, "format": "{:.1f}", "scale": "RdYlGn"},
        "percent_q30": {"title": "% Q30", "description": "Bases with Phred ≥ 30 (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}", "scale": "RdYlGn"},
        "percent_adapter": {"title": "% Adapter", "description": "Reads containing an adapter (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.2f}", "scale": "OrRd"},
        "percent_duplicates": {"title": "% Dups", "description": "Duplicate reads (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}", "scale": "RdYlGn-rev"},
        "total_bases": {"title": "Bases", "description": "Total bases", "format": "{:,.0f}", "shared_key": "base_count", "hidden": true},
        "n50": {"title": "N50", "description": "N50 read length (bp)", "suffix": " bp", "format": "{:,.0f}", "hidden": true},
        "percent_phix": {"title": "% PhiX", "description": "Reads from the PhiX spike-in (%)", "min": 0, "suffix": "%", "format": "{:.2f}", "scale": "OrRd", "hidden": true},
        "percent_distinct": {"title": "% Distinct", "description": "Distinct reads (pairs for paired-end), from library-complexity sampling (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}", "scale": "RdYlGn"},
        "library_size": {"title": "Library size", "description": "Estimated number of distinct molecules in the library (Lander–Waterman)", "format": "{:,.0f}", "scale": "Purples", "hidden": true},
        "percent_optical_duplicates": {"title": "% Optical", "description": "Duplicates that are optical (close on the same tile) (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}", "scale": "OrRd", "hidden": true},
        "percent_overlap_error": {"title": "% Error", "description": "Sequencing error rate measured where the mates overlap, without a reference (%)", "min": 0, "suffix": "%", "format": "{:.3f}", "scale": "OrRd"},
        "percent_merged": {"title": "% Merged", "description": "Passing read pairs merged into one read (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}", "scale": "Greens"},
        "percent_passing_filter": {"title": "% Pass", "description": "Reads passing trimming/filtering (%)", "min": 0, "max": 100, "suffix": "%", "format": "{:.1f}"},
    });
    serde_json::to_string_pretty(&json!({
        "id": "biofastq_a",
        "section_name": "BioFastq-A",
        "description": "FASTQ/FASTA quality control by BioFastq-A",
        "plot_type": "generalstats",
        "pconfig": pconfig,
        "data": data,
    }))
    .expect("JSON serialisation cannot fail")
}

pub const TSV_HEADER: &[&str] = &[
    "sample",
    "file",
    "format",
    "reads",
    "bases",
    "mean_length",
    "min_length",
    "max_length",
    "n50",
    "gc_percent",
    "mean_quality",
    "error_weighted_quality",
    "q20_bases_percent",
    "q30_bases_percent",
    "adapter_reads_percent",
    "duplication_percent",
    "reads_filtered",
    "phix_percent",
    "distinct_percent",
    "library_size",
    "optical_duplicates_percent",
    "overlap_error_percent",
    "merged_percent",
    "status",
    "warn_modules",
    "fail_modules",
];

/// Library complexity of a file: its own, or the pair's for a mate.
pub fn complexity_of(f: &FileStats) -> Option<&ComplexityStats> {
    f.complexity.as_ref().or_else(|| f.pair.as_ref()?.complexity.as_ref())
}

/// Percentage of input reads that are PhiX, when screened.
pub fn phix_pct(f: &FileStats) -> Option<f64> {
    f.phix_reads.map(|n| n as f64 / f.input_reads().max(1) as f64 * 100.0)
}

/// This mate's error rate measured in R1/R2 overlaps.
pub fn overlap_error_pct(f: &FileStats) -> Option<f64> {
    let e = f.pair.as_ref()?.error_profile.as_ref()?;
    let m = usize::from(f.mate? == 2);
    Some(e.error_pct[m]).filter(|x| x.is_finite())
}

fn opt(v: Option<f64>, digits: usize) -> String {
    v.map(|x| format!("{x:.digits$}")).unwrap_or_else(|| "NA".into())
}

/// One row per file, tab-separated, with a header line.
pub fn render_tsv(files: &[&FileStats]) -> String {
    let mut out = TSV_HEADER.join("\t");
    out.push('\n');
    for f in files {
        let (n50, _) = f.compute_n50_n90();
        let mods = |want: QcStatus| {
            let v: Vec<&str> = f.module_status.iter().filter(|(_, s)| *s == want).map(|(n, _)| n.as_str()).collect();
            if v.is_empty() {
                "-".to_string()
            } else {
                v.join(",")
            }
        };
        let row = [
            sample_name(f),
            f.file_path.clone(),
            f.input_format.clone(),
            f.read_count.to_string(),
            f.total_bases.to_string(),
            format!("{:.2}", f.avg_length()),
            f.effective_min_length().to_string(),
            f.max_length.to_string(),
            n50.to_string(),
            format!("{:.2}", f.gc_content()),
            format!("{:.2}", f.avg_quality()),
            f.error_weighted_quality().map(|q| format!("{q:.2}")).unwrap_or_else(|| "NA".into()),
            format!("{:.2}", f.q20_pct()),
            format!("{:.2}", f.q30_pct()),
            format!("{:.2}", f.adapter_pct()),
            if f.dup_method.is_empty() { "NA".into() } else { format!("{:.2}", f.dup_rate_pct) },
            f.reads_filtered.to_string(),
            opt(phix_pct(f), 3),
            opt(complexity_of(f).map(|c| c.distinct_estimate as f64 / c.reads.max(1) as f64 * 100.0), 2),
            opt(complexity_of(f).and_then(|c| c.library_size), 0),
            opt(complexity_of(f).and_then(|c| c.optical.as_ref()).map(|o| o.optical_pct), 2),
            opt(overlap_error_pct(f), 4),
            opt(f.pair.as_ref().and_then(|p| p.merged_pct()), 2),
            status_str(f.worst_status()).to_string(),
            mods(QcStatus::Warn),
            mods(QcStatus::Fail),
        ];
        out.push_str(&row.map(|c| c.replace(['\t', '\n'], " ")).join("\t"));
        out.push('\n');
    }
    out
}

/// A recommended option, with the evidence behind it.
#[derive(Debug, Clone, PartialEq)]
pub struct Suggestion {
    pub option: String,
    pub reason: String,
}

impl std::fmt::Display for Suggestion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}  — {}", self.option, self.reason)
    }
}

/// Positions covered by ≥ 50% of reads (ignores the sparse tail of variable-length data).
fn well_covered(f: &FileStats) -> usize {
    let half = f.read_count / 2;
    f.base_composition.iter().take_while(|c| c.iter().sum::<u64>() >= half.max(1)).count()
}

/// Suggest trimming / filtering options from QC statistics.
///
/// When the reads were processed, the suggestions are based on the processed
/// reads, so they name the problems that the options used did not fix.
pub fn suggest_parameters(f: &FileStats) -> Vec<Suggestion> {
    let mut out = Vec::new();
    if f.read_count == 0 {
        return out;
    }
    let s = |o: &str, r: String| Suggestion { option: o.to_string(), reason: r };
    let lr = f.long_read_mode;

    // Adapters.
    let max_ad = f.max_adapter_content();
    if max_ad > 1.0 {
        let top = f
            .adapter_names
            .iter()
            .zip(&f.adapter_counts)
            .max_by_key(|(_, &c)| c)
            .map(|(n, _)| n.as_str())
            .unwrap_or("adapter");
        out.push(s("--trim", format!("{max_ad:.1}% of reads reach adapter sequence (mostly {top})")));
    }
    // An adapter that is not in the library, seen where the mates read past the insert.
    if let (Some(p), Some(m)) = (&f.pair, f.mate) {
        let unknown = p.read_through.as_ref().and_then(|r| r.adapters[usize::from(m == 2)].as_ref());
        match (unknown, p.read_through_pct()) {
            (Some(a), Some(pct)) if a.known_as.is_none() && pct >= 1.0 => out.push(s(
                &format!("--trim --adapter {}", a.sequence),
                format!("{pct:.1}% of pairs read through into this adapter, which is not a built-in one"),
            )),
            _ => {}
        }
    }
    // Poly-G at the 3' end (two-colour chemistry: NovaSeq / NextSeq / iSeq).
    let cov = well_covered(f);
    if !lr && cov >= 30 {
        let pct = f.base_composition_pct();
        let tail_g = pct[cov - 10..cov].iter().map(|p| p[2]).sum::<f64>() / 10.0;
        let body_g = pct[..cov - 10].iter().map(|p| p[2]).sum::<f64>() / (cov - 10) as f64;
        if tail_g > body_g + 5.0 && tail_g > 25.0 {
            out.push(s(
                "--poly-g",
                format!("G rises to {tail_g:.0}% over the last 10 bp (vs {body_g:.0}% before): typical of two-colour no-signal calls"),
            ));
        }
    }
    // PhiX spike-in left in the reads.
    if let Some(pct) = phix_pct(f) {
        if pct >= 1.0 {
            out.push(s("--remove-phix", format!("{pct:.1}% of reads are PhiX spike-in")));
        }
    }
    // Quality drop along the read.
    if f.has_quality() && !lr {
        let means = f.avg_qual_per_position();
        if let Some(pos) = means.iter().take(cov).position(|&q| q < 20.0) {
            if pos >= 10 {
                out.push(s(
                    "--cut-right --window-quality 20",
                    format!("mean quality falls below Q20 at position {}", pos + 1),
                ));
            } else {
                out.push(s(
                    "--cut-front --cut-right",
                    format!("mean quality is below Q20 already at position {}", pos + 1),
                ));
            }
        }
    }
    // Low-quality reads.
    if f.has_quality() {
        let threshold = if lr { 10 } else { 20 };
        let below: u64 = f.quality_distribution.iter().take(threshold).sum();
        let pct = below as f64 / f.read_count as f64 * 100.0;
        if pct > 5.0 {
            out.push(s(
                &format!("--min-quality {threshold}"),
                format!("{pct:.1}% of reads have a mean quality below Q{threshold}"),
            ));
        }
    }
    // N content.
    let max_n = f.n_content_per_position().iter().take(cov.max(1)).copied().fold(0.0, f64::max);
    if max_n > 5.0 {
        out.push(s("--max-n 5", format!("up to {max_n:.1}% N at a single position")));
    }
    // Expected errors.
    if f.has_quality() && !lr {
        let hi: u64 = f.expected_errors_hist.iter().skip(6).sum(); // ≥ 5 expected errors
        let pct = hi as f64 / f.read_count as f64 * 100.0;
        if pct > 5.0 {
            out.push(s("--max-ee 3", format!("{pct:.1}% of reads carry ≥ 5 expected errors")));
        }
    }
    // Unknown overrepresented sequences.
    if let Some(o) = f.overrepresented_sequences.iter().find(|o| o.possible_source == "No hit" && o.percentage >= 1.0) {
        out.push(s(
            &format!("--adapter {}", &o.sequence[..o.sequence.len().min(20)]),
            format!("unidentified sequence in {:.1}% of reads — if it is an adapter or primer, trim it", o.percentage),
        ));
    }
    // Long reads.
    if lr {
        let short = f.length_histogram.iter().filter(|(&l, _)| l < 1000).map(|(_, &c)| c).sum::<u64>();
        let pct = short as f64 / f.read_count as f64 * 100.0;
        if pct > 10.0 {
            out.push(s("--min-length 1000", format!("{pct:.1}% of reads are shorter than 1 kb")));
        }
    }
    if f.phred_offset == 64 {
        out.push(s("--phred64", "qualities are Phred+64 (auto-detected; pass explicitly to silence detection)".into()));
    }
    if !f.dup_method.is_empty() && f.dup_rate_pct > 50.0 {
        out.push(s(
            "(downstream) deduplicate",
            format!(
                "{:.1}% duplicate reads — expected for amplicon/RNA-seq, otherwise consider PCR deduplication",
                f.dup_rate_pct
            ),
        ));
    }
    out
}

/// One-line human summary used by the CLI.
pub fn one_line(f: &FileStats) -> String {
    format!(
        "{} reads · {} · Q{:.1} · GC {:.1}% · adapters {:.2}% · {}",
        format_number(f.read_count),
        crate::types::format_bases(f.total_bases),
        f.avg_quality(),
        f.gc_content(),
        f.adapter_pct(),
        status_str(f.worst_status()).to_uppercase()
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tsv_has_header_and_one_row_per_file() {
        let mut f = FileStats::new("/x/S1.fastq.gz".into(), 0);
        f.read_count = 10;
        f.total_bases = 1000;
        let t = render_tsv(&[&f, &f]);
        let lines: Vec<&str> = t.lines().collect();
        assert_eq!(lines.len(), 3);
        assert_eq!(lines[0].split('\t').count(), TSV_HEADER.len());
        assert_eq!(lines[1].split('\t').count(), TSV_HEADER.len());
        assert!(lines[1].starts_with("S1\t"));
    }

    #[test]
    fn stems() {
        let mut a = FileStats::new("S1_R1.fq.gz".into(), 0);
        let mut b = FileStats::new("S1_R2.fq.gz".into(), 0);
        assert_eq!(report_stem(&[&a]), "S1_R1");
        assert_eq!(report_stem(&[&a, &b]), "batch");
        a.mate = Some(1);
        b.mate = Some(2);
        assert_eq!(report_stem(&[&a, &b]), "S1");
    }
}
