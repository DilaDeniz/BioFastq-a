//! Self-contained HTML reports (inline CSS/JS, no external requests).

use std::fmt::Write as _;

use serde_json::{json, Map, Value};

use super::assets::{CSS, JS, THEME_BOOT};
use super::{
    json_value, report_stem, sample_name, status_str, suggest_parameters, summary_json, ReportMeta, DUP_LEVEL_LABELS,
};
use crate::types::{
    format_bases, format_number, ComplexityStats, ErrorProfileStats, FileStats, QcStatus, EE_BIN_LABELS,
};

// ---------------------------------------------------------------------------
// Small helpers
// ---------------------------------------------------------------------------

pub fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o.push_str("&amp;"),
            '<' => o.push_str("&lt;"),
            '>' => o.push_str("&gt;"),
            '"' => o.push_str("&quot;"),
            '\'' => o.push_str("&#39;"),
            _ => o.push(c),
        }
    }
    o
}

fn r2(v: f64) -> f64 {
    (v * 100.0).round() / 100.0
}

fn pts<I: IntoIterator<Item = (f64, f64)>>(it: I) -> Vec<[f64; 2]> {
    it.into_iter().map(|(x, y)| [x, r2(y)]).collect()
}

fn class_for(status: Option<QcStatus>) -> &'static str {
    status.map(|s| s.css_class()).unwrap_or("")
}

fn module(f: &FileStats, name: &str) -> Option<QcStatus> {
    f.module_status.iter().find(|(n, _)| n == name).map(|(_, s)| *s)
}

fn anchor(name: &str) -> String {
    name.chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '-' }).collect()
}

/// Positions with coverage ≥ 1% of the best-covered position.
fn covered_len(f: &FileStats) -> usize {
    let cov: Vec<u64> = f.base_composition.iter().map(|c| c.iter().sum()).collect();
    let max = cov.iter().copied().max().unwrap_or(0);
    let min = (max / 100).max(1);
    cov.iter().rposition(|&c| c >= min).map(|p| p + 1).unwrap_or(0)
}

struct Charts {
    specs: Map<String, Value>,
}

impl Charts {
    fn add(&mut self, id: &str, spec: Value) -> String {
        self.specs.insert(id.to_string(), spec);
        id.to_string()
    }
}

fn chart_box(id: &str, title: &str, note: &str) -> String {
    chart_box_at(&format!("{id}-box"), id, title, note)
}

/// Chart box whose element id is `anchor` (target of the module badges).
fn chart_box_at(anchor: &str, id: &str, title: &str, note: &str) -> String {
    format!(
        "<div class=\"chart-box\" id=\"{anchor}\"><div class=\"chart-head\"><h3>{}</h3><div class=\"tools no-print\">\
<button class=\"tbtn\" data-act=\"png\" data-id=\"{id}\">PNG</button><button class=\"tbtn\" data-act=\"csv\" data-id=\"{id}\">CSV</button></div></div>\
<div class=\"chart\" data-chart=\"{id}\"></div>{}</div>\n",
        esc(title),
        if note.is_empty() { String::new() } else { format!("<p class=\"note\">{note}</p>") }
    )
}

fn card(label: &str, value: &str, sub: &str, cls: &str) -> String {
    format!(
        "<div class=\"card\"><div class=\"l\">{}</div><div class=\"v {cls}\">{value}</div>{}</div>",
        esc(label),
        if sub.is_empty() { String::new() } else { format!("<div class=\"s\">{sub}</div>") }
    )
}

fn empty_box(title: &str, msg: &str) -> String {
    empty_box_at("", title, msg)
}

fn empty_box_at(anchor: &str, title: &str, msg: &str) -> String {
    let id = if anchor.is_empty() { String::new() } else { format!(" id=\"{anchor}\"") };
    format!(
        "<div class=\"chart-box\"{id}><div class=\"chart-head\"><h3>{}</h3></div><p class=\"empty\">{msg}</p></div>\n",
        esc(title)
    )
}

// ---------------------------------------------------------------------------
// Chart specs
// ---------------------------------------------------------------------------

fn quality_spec(f: &FileStats, n: usize) -> Value {
    let mean = f.avg_qual_per_position();
    let pct = f.qual_percentiles_per_position();
    let n = n.min(mean.len());
    let zones = if f.long_read_mode {
        json!([[0, 7, "--zone-bad"], [7, 10, "--zone-mid"], [10, 42, "--zone-good"]])
    } else {
        json!([[0, 20, "--zone-bad"], [20, 28, "--zone-mid"], [28, 42, "--zone-good"]])
    };
    let mut series = vec![
        json!({"name": "Q25–Q75", "type": "band", "color": 0,
               "data": pct.iter().take(n).enumerate().map(|(i, p)| [(i + 1) as f64, p[0], p[2]]).collect::<Vec<_>>()}),
        json!({"name": "Median", "color": 1, "width": 1.4,
               "data": pts(pct.iter().take(n).enumerate().map(|(i, p)| ((i + 1) as f64, p[1])))}),
        json!({"name": "Mean", "color": 0, "width": 2.2,
               "data": pts(mean.iter().take(n).enumerate().map(|(i, &q)| ((i + 1) as f64, q)))}),
    ];
    if let Some(b) = &f.before_trim {
        let bm = b.avg_qual_per_position();
        let bn = covered_len(b).min(bm.len());
        series.push(json!({"name": "Mean (raw input)", "color": "--muted", "dash": true, "width": 1.4,
                           "data": pts(bm.iter().take(bn).enumerate().map(|(i, &q)| ((i + 1) as f64, q)))}));
    }
    json!({"height": 270, "x": {"label": "Position in read (bp)", "tipLabel": "Position"}, "y": {"label": "Phred score", "min": 0, "max": 42},
           "zones": zones, "series": series})
}

fn read_quality_spec(f: &FileStats) -> Value {
    let to_pct = |h: &[u64]| -> Vec<[f64; 2]> {
        let total: u64 = h.iter().sum();
        let lo = h.iter().position(|&c| c > 0).unwrap_or(0);
        let hi = h.iter().rposition(|&c| c > 0).unwrap_or(0);
        (lo..=hi).map(|q| [q as f64, r2(h[q] as f64 / total.max(1) as f64 * 100.0)]).collect()
    };
    let mut series = vec![json!({"name": "Reads", "type": "bar", "color": 0, "data": to_pct(&f.quality_distribution)})];
    if let Some(b) = &f.before_trim {
        series.push(
            json!({"name": "Raw input", "color": "--muted", "dash": true, "data": to_pct(&b.quality_distribution)}),
        );
    }
    json!({"x": {"label": "Mean Phred score of read", "tipLabel": "Q"}, "y": {"label": "% of reads", "unit": "%"}, "series": series})
}

fn content_spec(f: &FileStats, n: usize) -> Value {
    let pct = f.base_composition_pct();
    let n = n.min(pct.len());
    let s = |name: &str, idx: usize, col: &str| json!({"name": name, "color": col, "data": pts(pct.iter().take(n).enumerate().map(|(i, p)| ((i + 1) as f64, p[idx])))});
    json!({"x": {"label": "Position in read (bp)", "tipLabel": "Position"}, "y": {"label": "% of bases", "min": 0, "unit": "%"},
           "series": [s("A", 0, "--cA"), s("C", 1, "--cC"), s("G", 2, "--cG"), s("T", 3, "--cT")]})
}

fn gc_spec(f: &FileStats) -> Value {
    let h = &f.gc_distribution;
    let total: u64 = h.iter().sum();
    let t = total.max(1) as f64;
    let mean = h.iter().enumerate().map(|(g, &c)| g as f64 * c as f64).sum::<f64>() / t;
    let var = h.iter().enumerate().map(|(g, &c)| c as f64 * (g as f64 - mean).powi(2)).sum::<f64>() / t;
    let sd = var.sqrt().max(1.0);
    let pdf: Vec<f64> = (0..h.len()).map(|g| (-0.5 * ((g as f64 - mean) / sd).powi(2)).exp()).collect();
    let norm: f64 = pdf.iter().sum();
    json!({"x": {"label": "Mean GC content of read (%)", "min": 0, "max": 100, "tipLabel": "GC", "unit": "%"},
           "y": {"label": "% of reads", "unit": "%"}, "series": [
        {"name": "Observed", "color": 0, "fill": true, "data": pts(h.iter().enumerate().map(|(g, &c)| (g as f64, c as f64 / t * 100.0)))},
        {"name": "Theoretical (normal)", "color": 1, "dash": true, "data": pts(pdf.iter().enumerate().map(|(g, &p)| (g as f64, p / norm * 100.0)))}
    ]})
}

fn n_spec(f: &FileStats, n: usize) -> Value {
    let nc = f.n_content_per_position();
    let n = n.min(nc.len());
    json!({"x": {"label": "Position in read (bp)", "tipLabel": "Position"}, "y": {"label": "% N", "min": 0, "unit": "%"},
           "hlines": [[5, "--yellow"], [20, "--red"]],
           "series": [{"name": "N", "color": "--cN", "fill": true, "data": pts(nc.iter().take(n).enumerate().map(|(i, &v)| ((i + 1) as f64, v)))}]})
}

/// Length distribution, binned when there are many distinct lengths.
fn length_spec(f: &FileStats, before: Option<&FileStats>) -> Value {
    let lr = f.long_read_mode;
    let series_for = |s: &FileStats, as_bar: bool| -> Vec<[f64; 2]> {
        let dist = s.sorted_length_dist();
        let total = s.read_count.max(1) as f64;
        if dist.len() <= 250 && !lr {
            return dist.iter().map(|&(l, c)| [l as f64, r2(c as f64 / total * 100.0)]).collect();
        }
        let lo = dist.first().map(|d| d.0.max(1)).unwrap_or(1) as f64;
        let hi = dist.last().map(|d| d.0.max(1)).unwrap_or(1) as f64;
        let bins = 120usize;
        let mut counts = vec![0u64; bins];
        let edge = |i: usize| {
            if lr {
                lo * (hi / lo).powf(i as f64 / bins as f64)
            } else {
                lo + (hi - lo) * i as f64 / bins as f64
            }
        };
        for &(l, c) in &dist {
            let x = l.max(1) as f64;
            let frac = if lr { (x / lo).ln() / (hi / lo).ln().max(1e-9) } else { (x - lo) / (hi - lo).max(1e-9) };
            counts[((frac * bins as f64) as usize).min(bins - 1)] += c;
        }
        let _ = as_bar;
        counts
            .iter()
            .enumerate()
            .map(|(i, &c)| [r2((edge(i) + edge(i + 1)) / 2.0), r2(c as f64 / total * 100.0)])
            .collect()
    };
    let bars = f.sorted_length_dist().len() <= 250 && !lr;
    let mut series = vec![
        json!({"name": "Reads", "type": if bars { "bar" } else { "line" }, "fill": !bars, "color": 0, "data": series_for(f, bars)}),
    ];
    if let Some(b) = before {
        series.push(json!({"name": "Raw input", "color": "--muted", "dash": true, "data": series_for(b, false)}));
    }
    json!({"x": {"label": "Read length (bp)", "log": lr, "tipLabel": "Length", "unit": " bp"}, "y": {"label": "% of reads", "unit": "%"}, "series": series})
}

fn dup_spec(f: &FileStats) -> Value {
    json!({"cat": DUP_LEVEL_LABELS, "x": {"label": "Copies of the sequence"}, "y": {"label": "% of sampled reads", "unit": "%", "min": 0},
           "series": [{"name": "Reads", "type": "bar", "color": 0,
                       "data": f.dup_level_histogram.iter().enumerate().map(|(i, &p)| [i as f64, r2(p)]).collect::<Vec<_>>()}]})
}

fn adapter_spec(f: &FileStats) -> Option<Value> {
    let curves: Vec<(String, Vec<f64>)> =
        f.adapter_content_curves().into_iter().filter(|(_, c)| c.last().copied().unwrap_or(0.0) >= 0.05).collect();
    let before: Vec<(String, Vec<f64>)> = f
        .before_trim
        .as_ref()
        .map(|b| {
            b.adapter_content_curves().into_iter().filter(|(_, c)| c.last().copied().unwrap_or(0.0) >= 0.05).collect()
        })
        .unwrap_or_default();
    if curves.is_empty() && before.is_empty() {
        return None;
    }
    let n = covered_len(f).max(before.first().map(|c| c.1.len()).unwrap_or(0));
    let maxv = curves.iter().chain(&before).filter_map(|(_, c)| c.last().copied()).fold(0.0, f64::max);
    let mut series = Vec::new();
    for (i, (name, c)) in curves.iter().enumerate() {
        series.push(json!({"name": name, "color": i, "data": pts(c.iter().take(n).enumerate().map(|(p, &v)| ((p + 1) as f64, v)))}));
    }
    for (i, (name, c)) in before.iter().enumerate() {
        series.push(json!({"name": format!("{name} (raw)"), "color": i + curves.len(), "dash": true,
                           "data": pts(c.iter().take(n).enumerate().map(|(p, &v)| ((p + 1) as f64, v)))}));
    }
    Some(json!({"x": {"label": "Position in read (bp)", "tipLabel": "Position"},
                "y": {"label": "% of reads (cumulative)", "min": 0, "max": (maxv * 1.15).max(6.0), "unit": "%"},
                "hlines": [[5, "--yellow"], [10, "--red"]], "series": series}))
}

fn ee_spec(f: &FileStats) -> Value {
    let total = f.read_count.max(1) as f64;
    let mut series = vec![json!({"name": "Reads", "type": "bar", "color": 0,
        "data": f.expected_errors_hist.iter().enumerate().map(|(i, &c)| [i as f64, r2(c as f64 / total * 100.0)]).collect::<Vec<_>>()})];
    if let Some(b) = &f.before_trim {
        let t = b.read_count.max(1) as f64;
        series.push(json!({"name": "Raw input", "type": "bar", "color": "--muted",
            "data": b.expected_errors_hist.iter().enumerate().map(|(i, &c)| [i as f64, r2(c as f64 / t * 100.0)]).collect::<Vec<_>>()}));
    }
    json!({"cat": EE_BIN_LABELS, "x": {"label": "Expected errors per read  (Σ 10^(−Q/10))"}, "y": {"label": "% of reads", "unit": "%", "min": 0}, "series": series})
}

fn kmer_spec(f: &FileStats) -> Option<Value> {
    let rows: Vec<Value> = f
        .enriched_kmers(15, 20)
        .into_iter()
        .filter(|(_, _, r)| *r >= 1.5)
        .map(|(k, c, r)| {
            json!([
                k,
                r2(r),
                0,
                format!("{r:.2}×  ({})", format_number(c)),
                format!("obs/exp {r:.2} · {} occurrences", format_number(c))
            ])
        })
        .collect();
    (!rows.is_empty()).then(|| json!({"kind": "hbar", "rows": rows}))
}

fn tile_spec(f: &FileStats) -> Option<Value> {
    let tiles = f.sorted_tile_quality();
    if tiles.len() < 2 {
        return None;
    }
    let mean = f.avg_quality();
    let colors: Vec<&str> = tiles
        .iter()
        .map(|&(_, q)| {
            if mean - q > 5.0 {
                "--red"
            } else if mean - q > 2.0 {
                "--yellow"
            } else {
                "--c1"
            }
        })
        .collect();
    let lo = tiles.iter().map(|t| t.1).fold(f64::MAX, f64::min);
    Some(json!({"cat": tiles.iter().map(|t| t.0.to_string()).collect::<Vec<_>>(), "x": {"label": "Tile"},
                "y": {"label": "Mean Phred", "min": (lo - 3.0).floor().max(0.0)},
                "hlines": [[mean, "--muted"]], "tipDigits": 2,
                "series": [{"name": "Mean quality", "type": "bar", "colors": colors,
                            "data": tiles.iter().enumerate().map(|(i, t)| [i as f64, r2(t.1)]).collect::<Vec<_>>()}]}))
}

fn insert_spec(f: &FileStats) -> Option<Value> {
    let p = f.pair.as_ref()?;
    let h = &p.insert_size_hist;
    let lo = h.iter().position(|&c| c > 0)?;
    let hi = h.iter().rposition(|&c| c > 0)?;
    Some(
        json!({"x": {"label": "Insert size (bp) — from R1/R2 overlap", "tipLabel": "Insert", "unit": " bp"}, "y": {"label": "Pairs"},
                "series": [{"name": "Pairs", "color": 0, "fill": true, "data": (lo..=hi).map(|i| [i as f64, h[i] as f64]).collect::<Vec<_>>()}]}),
    )
}

fn filter_spec(f: &FileStats) -> Option<Value> {
    let rows: Vec<Value> = f
        .filter
        .rows()
        .into_iter()
        .filter(|(_, c)| *c > 0)
        .enumerate()
        .map(|(i, (name, c))| {
            json!([
                name,
                c,
                i + 1,
                format!("{} ({:.2}%)", format_number(c), c as f64 / f.input_reads().max(1) as f64 * 100.0)
            ])
        })
        .collect();
    (!rows.is_empty()).then(|| json!({"kind": "hbar", "rows": rows}))
}

fn complexity_spec(c: &ComplexityStats, unit: &str) -> Value {
    let lower = unit.to_lowercase();
    let now = c.reads as f64;
    let pts = |keep: &dyn Fn(f64) -> bool| -> Vec<[f64; 2]> {
        c.curve.iter().filter(|p| keep(p.0)).map(|p| [p.0, p.1]).collect()
    };
    let observed = pts(&|x| x <= now);
    let projected = pts(&|x| x >= now);
    let top = c.curve.last().map(|p| p.1).unwrap_or(now);
    let mut series = vec![
        json!({"name": format!("Every {} distinct", lower.trim_end_matches('s')), "color": "--muted", "dash": true, "data": [[0.0, 0.0], [top, top]]}),
        json!({"name": "Expected (subsampling)", "color": 0, "data": observed}),
    ];
    if projected.len() > 1 {
        series.push(json!({"name": "Projected", "color": 0, "dash": true, "data": projected}));
    }
    series.push(json!({"name": "This run", "type": "scatter", "color": 1, "r": 4, "opacity": 1, "data": [[now, c.distinct_estimate as f64]]}));
    json!({"x": {"label": format!("{unit} sequenced"), "min": 0, "tipLabel": unit}, "y": {"label": format!("Distinct {lower}"), "min": 0}, "series": series})
}

fn complexity_table(c: &ComplexityStats, unit: &str) -> String {
    let mut t = String::from("<table class=\"t\"><tbody>");
    let mut row = |k: &str, v: String| {
        let _ = write!(t, "<tr><td>{k}</td><td class=\"num\">{v}</td></tr>");
    };
    let d = c.distinct_estimate as f64;
    row(&format!("{unit} analysed"), format_number(c.reads));
    row(
        &format!("Distinct {}", unit.to_lowercase()),
        format!(
            "{} ({:.1}%){}",
            format_number(c.distinct_estimate),
            d / c.reads.max(1) as f64 * 100.0,
            if c.sampling_rate < 1.0 { " · estimated" } else { "" }
        ),
    );
    if let Some(x) = c.library_size {
        row("Library size (Lander–Waterman)", format!("{} molecules", format_number(x as u64)));
    }
    for &(m, v) in &c.projections {
        row(
            &format!("Distinct at {m}× the depth"),
            format!("{} (+{:.0}%)", format_number(v as u64), (v / d.max(1.0) - 1.0) * 100.0),
        );
    }
    if let Some(m) = c.marginal_distinct_pct() {
        row("New reads that would be distinct", format!("{m:.1}%"));
    }
    match &c.optical {
        Some(o) => row(
            "Optical duplicates",
            format!(
                "{:.1}% of duplicates ({} of {}, ≤ {} px)",
                o.optical_pct,
                format_number(o.optical_duplicates),
                format_number(o.duplicates_examined),
                o.distance
            ),
        ),
        None => row("Optical duplicates", "— (no duplicate with tile coordinates)".into()),
    }
    let _ = write!(
        t,
        "</tbody></table><p class=\"note\">Projection: {}. Keys are the first 50 bp{}{}.</p>",
        if c.method.starts_with("rational") {
            "Good–Toulmin estimator made convergent by a rational-function approximation (as in preseq)"
        } else {
            "Lander–Waterman model (no stable rational-function approximation)"
        },
        if unit == "Pairs" { " of both mates" } else { "" },
        if c.sampling_rate < 1.0 {
            format!("; counts from a {:.2}% hash sample of distinct keys", c.sampling_rate * 100.0)
        } else {
            String::new()
        }
    );
    let beyond = c.library_size.zip(c.projections.last()).is_some_and(|(x, &(_, v))| v > x);
    if beyond {
        t.truncate(t.len() - "</p>".len());
        t += " The projection exceeds the Lander–Waterman library size: that model assumes every molecule is equally \
              likely to be sequenced, so with uneven coverage it is a lower bound.</p>";
    }
    t
}

fn complexity_block(c: &ComplexityStats, unit: &str, p: &str, ch: &mut Charts) -> String {
    let id = ch.add(&format!("{p}-cx"), complexity_spec(c, unit));
    format!(
        "<div class=\"grid2\" id=\"{p}-library-complexity\">{}<div class=\"chart-box\"><div class=\"chart-head\"><h3>Library complexity</h3></div>{}</div></div>\n",
        chart_box(&id, "Yield of deeper sequencing", &format!("Distinct {} expected at other sequencing depths: below the current depth by exact subsampling, above it extrapolated from how often sequences were seen once, twice, …", unit.to_lowercase())),
        complexity_table(c, unit)
    )
}

fn calibration_spec(e: &ErrorProfileStats) -> Value {
    let maxq = e.calibration.iter().flatten().map(|c| c.0 as f64).fold(41.0, f64::max);
    let mut series = vec![
        json!({"name": "Reported = empirical", "color": "--muted", "dash": true, "data": [[0.0, 0.0], [maxq, maxq]]}),
    ];
    for (m, name) in [(0, "R1"), (1, "R2")] {
        let data: Vec<[f64; 2]> = e.calibration[m].iter().map(|c| [c.0 as f64, r2(c.1)]).collect();
        series.push(json!({"name": name, "color": m, "data": data}));
    }
    json!({"x": {"label": "Reported Phred", "min": 0, "tipLabel": "Reported Q"}, "y": {"label": "Empirical Phred", "min": 0}, "tipDigits": 1, "series": series})
}

fn cycle_error_spec(e: &ErrorProfileStats) -> Value {
    let series: Vec<Value> = [(0, "R1"), (1, "R2")]
        .iter()
        .map(|&(m, name)| {
            let data: Vec<[f64; 2]> = e.cycle_error_pct[m]
                .iter()
                .enumerate()
                .filter(|(_, v)| v.is_finite())
                .map(|(i, &v)| [(i + 1) as f64, (v * 1000.0).round() / 1000.0])
                .collect();
            json!({"name": name, "color": m, "data": data})
        })
        .collect();
    json!({"x": {"label": "Cycle", "tipLabel": "Cycle"}, "y": {"label": "Error rate (%)", "min": 0, "unit": "%"}, "tipDigits": 3, "series": series})
}

fn substitution_table(e: &ErrorProfileStats) -> String {
    const B: [char; 4] = ['A', 'C', 'G', 'T'];
    let totals: Vec<u64> = (0..2).map(|m| e.substitutions[m].iter().flatten().sum::<u64>().max(1)).collect();
    let mut s = String::from("<table class=\"t\"><thead><tr><th>True → called</th><th class=\"num\">R1</th><th class=\"num\">R2</th></tr></thead><tbody>");
    for (t, bt) in B.iter().enumerate() {
        for (c, bc) in B.iter().enumerate() {
            if t == c {
                continue;
            }
            let _ = write!(
                s,
                "<tr><td class=\"mono\">{} → {}</td><td class=\"num\">{:.1}%</td><td class=\"num\">{:.1}%</td></tr>",
                bt,
                bc,
                e.substitutions[0][t][c] as f64 / totals[0] as f64 * 100.0,
                e.substitutions[1][t][c] as f64 / totals[1] as f64 * 100.0
            );
        }
    }
    s += "</tbody></table>";
    s
}

fn error_profile_block(e: &ErrorProfileStats, p: &str, ch: &mut Charts) -> String {
    let mut s = format!("<div class=\"grid2\" id=\"{p}-error-profile\">");
    let id = ch.add(&format!("{p}-calib"), calibration_spec(e));
    s += &chart_box(
        &id,
        "Quality-score calibration (R1/R2 overlap)",
        &format!(
            "Empirical error rate of each reported quality value, measured without a reference: where the mates overlap they read each base twice. \
             Calls are compared with reference-quality mates (Q{}, {:.3}% errors, from pairs of Q{} calls). Points below the diagonal are over-confident.",
            e.reference_quality, e.reference_error_pct, e.reference_quality
        ),
    );
    let id = ch.add(&format!("{p}-cycerr"), cycle_error_spec(e));
    s += &chart_box(
        &id,
        "Error rate by cycle (R1/R2 overlap)",
        "Only cycles covered by overlaps with enough reference-quality mates are shown.",
    );
    s += "</div>\n<div class=\"grid2\">";
    let mut t = String::from("<table class=\"t\"><tbody>");
    let mut row = |k: &str, v: String| {
        let _ = write!(t, "<tr><td>{k}</td><td class=\"num\">{v}</td></tr>");
    };
    row("Overlapping pairs analysed", format_number(e.pairs));
    row("Overlapping bases compared", format_number(e.overlap_bases));
    row("Mate disagreements", format!("{} ({:.3}%)", format_number(e.mismatches), e.mismatch_pct));
    row("Estimated error rate R1 / R2", format!("{:.3}% / {:.3}%", e.error_pct[0], e.error_pct[1]));
    t += "</tbody></table>";
    let _ = write!(s, "<div class=\"chart-box\"><div class=\"chart-head\"><h3>Sequencing errors</h3></div>{t}</div>");
    let _ = write!(
        s,
        "<div class=\"chart-box\"><div class=\"chart-head\"><h3>Substitution spectrum</h3></div>{}<p class=\"note\">Share of errors by type; the true base is the reference-quality mate's call.</p></div>",
        substitution_table(e)
    );
    s += "</div>\n";
    s
}

// ---------------------------------------------------------------------------
// Sections
// ---------------------------------------------------------------------------

fn quality_class(f: &FileStats) -> &'static str {
    let q = f.avg_quality();
    let (good, ok) = if f.long_read_mode { (10.0, 8.0) } else { (30.0, 20.0) };
    if q >= good {
        "pass"
    } else if q >= ok {
        "warn"
    } else {
        "fail"
    }
}

fn cards(f: &FileStats) -> String {
    let (n50, n90) = f.compute_n50_n90();
    let lr = f.long_read_mode;
    let mut s = String::from("<div class=\"cards\">");
    s += &card(
        "Reads",
        &format_number(f.read_count),
        &if f.reads_filtered > 0 { format!("of {} input", format_number(f.input_reads())) } else { String::new() },
        "",
    );
    s += &card("Bases", &format_bases(f.total_bases), "", "");
    s += &card("Mean length", &format!("{:.1} bp", f.avg_length()), &format!("median {} bp", f.median_length()), "");
    s += &card("Min / max", &format!("{} / {}", f.effective_min_length(), f.max_length), "bp", "");
    s += &card("N50", &format!("{} bp", format_number(n50)), &format!("N90 {} bp", format_number(n90)), "");
    s += &card("GC content", &format!("{:.2}%", f.gc_content()), "", class_for(module(f, "Per-sequence GC content")));
    if f.has_quality() {
        let ew = f.error_weighted_quality().map(|q| format!("error-weighted Q{q:.1}")).unwrap_or_default();
        s += &card("Mean quality", &format!("Q{:.1}", f.avg_quality()), &ew, quality_class(f));
        if lr {
            s += &card(
                "≥ Q10 bases",
                &format!("{:.1}%", f.q10_pct()),
                "",
                if f.q10_pct() >= 80.0 { "pass" } else { "warn" },
            );
            s += &card("≥ Q20 bases", &format!("{:.1}%", f.q20_pct()), "", "");
        } else {
            s += &card(
                "≥ Q20 bases",
                &format!("{:.1}%", f.q20_pct()),
                "",
                if f.q20_pct() >= 80.0 { "pass" } else { "warn" },
            );
            s += &card(
                "≥ Q30 bases",
                &format!("{:.1}%", f.q30_pct()),
                "",
                if f.q30_pct() >= 70.0 { "pass" } else { "warn" },
            );
        }
    }
    if !f.adapter_names.is_empty() {
        s += &card(
            "Adapter reads",
            &format!("{:.2}%", f.adapter_pct()),
            &format!("max curve {:.1}%", f.max_adapter_content()),
            class_for(module(f, "Adapter content")),
        );
    }
    if !f.dup_method.is_empty() {
        let m = if f.dup_method == "exact" { "exact" } else { "HyperLogLog estimate" };
        s += &card("Duplication", &format!("{:.1}%", f.dup_rate_pct), m, class_for(module(f, "Duplication level")));
    }
    if f.before_trim.is_some() {
        s += &card(
            "Filtered reads",
            &format!("{:.2}%", f.filtered_pct()),
            &format_number(f.reads_filtered),
            if f.filtered_pct() > 20.0 { "warn" } else { "" },
        );
    }
    if let Some(n) = f.phix_reads.filter(|&n| n > 0) {
        let pct = n as f64 / f.input_reads().max(1) as f64 * 100.0;
        s += &card(
            "PhiX",
            &format!("{pct:.2}%"),
            &format!("{} spike-in reads", format_number(n)),
            if pct > 5.0 { "warn" } else { "" },
        );
    }
    if f.malformed_records > 0 {
        s += &card("Malformed records", &format_number(f.malformed_records), "skipped", "fail");
    }
    s += "</div>\n";
    s
}

fn before_after(f: &FileStats) -> String {
    let Some(b) = &f.before_trim else { return String::new() };
    let rows: [(&str, String, String); 9] = [
        ("Reads", format_number(b.read_count), format_number(f.read_count)),
        ("Bases", format_bases(b.total_bases), format_bases(f.total_bases)),
        ("Mean length", format!("{:.1}", b.avg_length()), format!("{:.1}", f.avg_length())),
        ("Mean quality", format!("Q{:.2}", b.avg_quality()), format!("Q{:.2}", f.avg_quality())),
        ("≥ Q30 bases", format!("{:.2}%", b.q30_pct()), format!("{:.2}%", f.q30_pct())),
        ("GC content", format!("{:.2}%", b.gc_content()), format!("{:.2}%", f.gc_content())),
        ("Adapter reads", format!("{:.2}%", b.adapter_pct()), format!("{:.2}%", f.adapter_pct())),
        ("Max adapter curve", format!("{:.2}%", b.max_adapter_content()), format!("{:.2}%", f.max_adapter_content())),
        ("N content", format!("{:.3}%", b.n_pct()), format!("{:.3}%", f.n_pct())),
    ];
    let mut s = String::from("<table class=\"t\"><thead><tr><th>Metric</th><th class=\"num\">Raw input</th><th class=\"num\">After processing</th></tr></thead><tbody>");
    for (m, a, c) in rows {
        let _ = write!(s, "<tr><td>{m}</td><td class=\"num\">{a}</td><td class=\"num\">{c}</td></tr>");
    }
    s += "</tbody></table>";
    s
}

fn trim_table(f: &FileStats) -> String {
    let t = &f.trim;
    let rows = [
        ("Reads shortened (any step)", t.reads_trimmed),
        ("Bases removed", t.bases_removed),
        ("Adapter-trimmed reads", t.adapter_trimmed),
        ("Adapter bases removed", t.adapter_bases_removed),
        ("Overlap-trimmed reads (paired)", t.overlap_trimmed),
        ("Poly-G trimmed reads", t.poly_g_trimmed),
        ("Poly-X trimmed reads", t.poly_x_trimmed),
        ("Quality-trimmed reads", t.quality_trimmed),
        ("Reads with corrected bases (paired)", t.reads_corrected),
        ("Bases corrected from the mate (paired)", t.bases_corrected),
        ("Reads with UMI moved to the name", t.umi_extracted),
    ];
    let mut s = String::from("<table class=\"t\"><tbody>");
    for (name, v) in rows.iter().filter(|r| r.1 > 0) {
        let _ = write!(s, "<tr><td>{name}</td><td class=\"num\">{}</td></tr>", format_number(*v));
    }
    let mut by: Vec<_> = f.trimmed_by_adapter.iter().collect();
    by.sort_by(|a, b| b.1.cmp(a.1));
    for (name, c) in by {
        let _ = write!(s, "<tr><td>&nbsp;&nbsp;↳ {}</td><td class=\"num\">{}</td></tr>", esc(name), format_number(*c));
    }
    s += "</tbody></table>";
    s
}

fn overrep_table(f: &FileStats) -> String {
    if f.overrepresented_sequences.is_empty() {
        return "<p class=\"empty\">No overrepresented sequences (≥ 0.1% of the first 200,000 reads).</p>".into();
    }
    let mut s = String::from("<div class=\"scroll\"><table class=\"t sortable\"><thead><tr><th>Sequence (first 50 bp)</th><th class=\"num\">Count</th><th class=\"num\">%</th><th>Possible source</th></tr></thead><tbody>");
    for o in &f.overrepresented_sequences {
        let _ = write!(
            s,
            "<tr><td class=\"seq\">{}</td><td class=\"num\" data-v=\"{}\">{}</td><td class=\"num\" data-v=\"{:.4}\">{:.3}%</td><td>{}</td></tr>",
            esc(&o.sequence),
            o.count,
            format_number(o.count),
            o.percentage,
            o.percentage,
            esc(&o.possible_source)
        );
    }
    s += "</tbody></table></div>";
    s
}

fn header_box(f: &FileStats) -> String {
    let h = &f.header;
    let mut rows: Vec<(String, String)> = vec![("Platform".into(), esc(&h.platform))];
    if let Some(v) = &h.instrument {
        rows.push(("Instrument".into(), esc(v)));
    }
    if let Some(v) = &h.run_id {
        rows.push(("Run".into(), esc(v)));
    }
    if let Some(v) = &h.flowcell {
        rows.push(("Flow cell".into(), esc(v)));
    }
    rows.push(("First read".into(), format!("<span class=\"mono\">{}</span>", esc(&h.first_read_id))));
    rows.push((
        "Quality encoding".into(),
        if f.has_quality() { format!("Phred+{}", f.phred_offset) } else { "none (FASTA)".into() },
    ));
    if f.has_quality() {
        let dq = f.distinct_quality_values();
        rows.push((
            "Distinct quality values".into(),
            format!("{dq}{}", if dq <= 8 { " (binned qualities)" } else { "" }),
        ));
    }
    if let Some(n) = f.phix_reads {
        rows.push((
            "PhiX spike-in".into(),
            format!("{} ({:.2}%)", format_number(n), n as f64 / f.input_reads().max(1) as f64 * 100.0),
        ));
    }
    if h.chastity_failed > 0 {
        rows.push((
            "Chastity-filter failed".into(),
            format!(
                "{} ({:.2}%)",
                format_number(h.chastity_failed),
                h.chastity_failed as f64 / f.input_reads().max(1) as f64 * 100.0
            ),
        ));
    }
    let mut s = String::from("<table class=\"t\"><tbody>");
    for (k, v) in rows {
        let _ = write!(s, "<tr><td style=\"width:38%\">{k}</td><td>{v}</td></tr>");
    }
    s += "</tbody></table>";
    if f.lanes.len() > 1 {
        s += "<h3 style=\"margin:12px 0 6px\">Lanes</h3><table class=\"t\"><thead><tr><th>Lane</th><th class=\"num\">Reads</th><th class=\"num\">%</th><th class=\"num\">Mean Q</th></tr></thead><tbody>";
        let total: u64 = f.lanes.iter().map(|l| l.reads).sum();
        for l in &f.lanes {
            let _ = write!(
                s,
                "<tr><td>{}</td><td class=\"num\">{}</td><td class=\"num\">{:.1}%</td><td class=\"num\">{:.2}</td></tr>",
                l.lane,
                format_number(l.reads),
                l.reads as f64 / total.max(1) as f64 * 100.0,
                l.mean_quality
            );
        }
        s += "</tbody></table>";
    }
    if !h.top_barcodes.is_empty() {
        let _ = write!(
            s,
            "<h3 style=\"margin:12px 0 6px\">Index / barcode (first {} reads)</h3><table class=\"t\"><thead><tr><th>Index</th><th class=\"num\">Reads</th><th class=\"num\">%</th></tr></thead><tbody>",
            format_number(h.barcode_sampled_reads)
        );
        for b in &h.top_barcodes {
            let _ = write!(
                s,
                "<tr><td class=\"seq\">{}</td><td class=\"num\">{}</td><td class=\"num\">{:.2}%</td></tr>",
                esc(&b.index),
                format_number(b.count),
                b.percentage
            );
        }
        s += "</tbody></table>";
    }
    s
}

fn file_section(f: &FileStats, idx: usize, ch: &mut Charts) -> String {
    let p = format!("f{idx}");
    let n = covered_len(f);
    let lr = f.long_read_mode;
    let mut s = String::new();
    let mate = match f.mate {
        Some(m) => format!(" <span class=\"pill\">R{m}</span>"),
        None => String::new(),
    };
    let worst = f.worst_status();
    let _ = writeln!(
        s,
        "<div class=\"section\" id=\"{p}\"><div class=\"section-head\"><div><div class=\"fname mono\">{}{mate}</div><div class=\"fpath mono\">{}</div></div>\
<div><span class=\"pill\">{}</span> {}<span class=\"pill {}\">{}</span></div></div><div class=\"section-body\">",
        esc(f.file_name()),
        esc(&f.file_path),
        esc(&f.input_format),
        if lr { "<span class=\"pill\">long-read mode</span> " } else { "" },
        class_for(worst),
        worst.map(|w| w.label()).unwrap_or("—")
    );

    // Module status
    if !f.module_status.is_empty() {
        s += "<div class=\"modules\">";
        for (name, st) in &f.module_status {
            let _ = write!(
                s,
                "<a class=\"badge {}\" href=\"#{p}-{}\"><span class=\"i\">{}</span>{}</a>",
                st.css_class(),
                anchor(name),
                st.icon(),
                esc(name)
            );
        }
        s += "</div>\n";
    }
    s += &cards(f);

    // Suggestions
    let sugg = suggest_parameters(f);
    if !sugg.is_empty() && f.before_trim.is_none() {
        s += "<div class=\"sugg\"><h3 style=\"margin-bottom:6px\">Suggested options</h3><ul>";
        for g in &sugg {
            let _ = write!(s, "<li><code>{}</code> — {}</li>", esc(&g.option), esc(&g.reason));
        }
        s += "</ul></div>\n";
    }

    // Processing summary
    if f.before_trim.is_some() {
        s += "<div class=\"grid2\">";
        let out = f
            .trim_output_path
            .as_ref()
            .map(|o| format!("<p class=\"note\">Processed reads written to <code>{}</code></p>", esc(o)))
            .unwrap_or_else(|| {
                "<p class=\"note\">Statistics describe reads passing all filters (they were not written to a file).</p>"
                    .into()
            });
        let out = f.extra_outputs.iter().fold(out, |acc, o| {
            let (n, path) = (format_number(o.reads), esc(&o.path));
            format!("{acc}<p class=\"note\">{n} {} reads written to <code>{path}</code></p>", o.kind)
        });
        let _ = write!(
            s,
            "<div class=\"chart-box\"><div class=\"chart-head\"><h3>Before / after processing</h3></div>{}{out}</div>",
            before_after(f)
        );
        s += "<div class=\"chart-box\"><div class=\"chart-head\"><h3>Trimming and filtering</h3></div>";
        s += &trim_table(f);
        if let Some(spec) = filter_spec(f) {
            let id = ch.add(&format!("{p}-filter"), spec);
            let _ = write!(s, "<h3 style=\"margin:12px 0 4px\">Reads removed, by reason</h3><div class=\"chart\" data-chart=\"{id}\"></div>");
        }
        s += "</div></div>\n";
    }

    // Paired-end
    if let (Some(pair), Some(1)) = (&f.pair, f.mate) {
        s += "<div class=\"grid2\">";
        let ins = pair.insert_summary();
        let mut t = String::from("<table class=\"t\"><tbody>");
        let mut row = |k: &str, v: String| {
            let _ = write!(t, "<tr><td>{k}</td><td class=\"num\">{v}</td></tr>");
        };
        row("Read pairs", format_number(pair.pairs));
        row(
            "Pairs passing filters",
            format!(
                "{} ({:.2}%)",
                format_number(pair.pairs_passed),
                pair.pairs_passed as f64 / pair.pairs.max(1) as f64 * 100.0
            ),
        );
        row("Overlapping pairs", format!("{} ({:.1}%)", format_number(pair.overlapping_pairs), pair.overlap_pct()));
        if let Some((mean, med, mode)) = ins {
            row("Insert size mean / median / mode", format!("{mean:.1} / {med} / {mode} bp"));
        }
        if let (Some(m), Some(pct)) = (&pair.merged, pair.merged_pct()) {
            row("Merged pairs", format!("{} ({pct:.1}% of passing pairs)", format_number(m.pairs)));
            let q = m.mean_quality().map(|q| format!(" / Q{q:.1}")).unwrap_or_default();
            row("Merged reads, mean length / quality", format!("{:.1} bp{q}", m.mean_length()));
            row("Conflicting bases in merged overlaps", format_number(m.conflicts));
        }
        if let (Some(r), Some(pct)) = (&pair.read_through, pair.read_through_pct()) {
            row("Adapter read-through (insert &lt; read)", format!("{} ({pct:.1}%)", format_number(r.pairs)));
            for (m, a) in r.adapters.iter().enumerate() {
                if let Some(a) = a {
                    let name = a.known_as.as_deref().unwrap_or("not a built-in adapter");
                    row(
                        &format!("Adapter found in R{}", m + 1),
                        format!("<code>{}</code><br>{}", esc(&a.sequence), esc(name)),
                    );
                }
            }
        }
        if pair.name_mismatches > 0 {
            row(
                "Mate name mismatches",
                format!("<span class=\"fail-t\">{}</span>", format_number(pair.name_mismatches)),
            );
        }
        t += "</tbody></table><p class=\"note\">Insert sizes are measured for pairs whose mates overlap (≥ 30 bp); pairs with longer inserts are not represented.</p>";
        let _ =
            write!(s, "<div class=\"chart-box\"><div class=\"chart-head\"><h3>Paired-end summary</h3></div>{t}</div>");
        if let Some(spec) = insert_spec(f) {
            let id = ch.add(&format!("{p}-insert"), spec);
            s += &chart_box(&id, "Insert size distribution", "");
        }
        s += "</div>\n";
        if let Some(c) = &pair.complexity {
            s += &complexity_block(c, "Pairs", &p, ch);
        }
        if let Some(e) = &pair.error_profile {
            s += &error_profile_block(e, &p, ch);
        }
    }

    // Quality
    s += "<div class=\"grid2\">";
    if f.has_quality() {
        let id = ch.add(&format!("{p}-qual"), quality_spec(f, n));
        s += &chart_box_at(
            &format!("{p}-per-base-quality"),
            &id,
            "Per-base quality",
            if lr {
                "Mean, median and interquartile range of the Phred score at each position. Long-read thresholds: Q10 (good) / Q7."
            } else {
                "Mean, median and interquartile range of the Phred score at each position. Green ≥ Q28, red &lt; Q20."
            },
        );
        let id = ch.add(&format!("{p}-rq"), read_quality_spec(f));
        s += &chart_box_at(
            &format!("{p}-per-sequence-quality"),
            &id,
            "Per-read mean quality",
            "Distribution of the mean Phred score of each read.",
        );
    } else {
        s += &empty_box("Quality", "FASTA input carries no quality scores.");
    }
    s += "</div>\n<div class=\"grid2\">";
    let id = ch.add(&format!("{p}-content"), content_spec(f, n));
    s += &chart_box_at(&format!("{p}-per-base-sequence-content"), &id, "Per-base sequence content", "Base composition per position. Random libraries give parallel, flat lines; the first ~12 bp of many library preps are biased.");
    let id = ch.add(&format!("{p}-gc"), gc_spec(f));
    s += &chart_box_at(&format!("{p}-per-sequence-gc-content"), &id, "Per-read GC content", "Observed per-read GC distribution and a normal curve fitted to it. Extra peaks suggest contamination or adapter dimers.");
    s += "</div>\n<div class=\"grid2\">";
    let id = ch.add(&format!("{p}-len"), length_spec(f, f.before_trim.as_deref()));
    s += &chart_box_at(&format!("{p}-sequence-length"), &id, "Read length distribution", "");
    let id = ch.add(&format!("{p}-n"), n_spec(f, n));
    s += &chart_box_at(&format!("{p}-n-content"), &id, "Per-base N content", "");
    s += "</div>\n<div class=\"grid2\">";
    let anc = format!("{p}-adapter-content");
    if f.adapter_names.is_empty() {
        s += &empty_box_at(&anc, "Adapter content", "Adapter detection was disabled.");
    } else if let Some(spec) = adapter_spec(f) {
        let id = ch.add(&format!("{p}-adapter"), spec);
        s += &chart_box_at(&anc, &id, "Adapter content", "Cumulative % of reads in which the adapter has started by each position (FastQC-style). Partial adapters at the very 3′ end are only counted from 11 bp.");
    } else {
        s += &empty_box_at(&anc, "Adapter content", "No known adapter found in ≥ 0.05% of reads.");
    }
    if f.has_quality() {
        let id = ch.add(&format!("{p}-ee"), ee_spec(f));
        s += &chart_box(&id, "Expected errors per read", "Expected number of base-call errors in each read, from its quality scores (the statistic behind <code>--max-ee</code>).");
    }
    s += "</div>\n<div class=\"grid2\">";
    let anc = format!("{p}-duplication-level");
    if f.dup_method.is_empty() {
        s += &empty_box("Duplication levels", "Duplication analysis was disabled.");
    } else {
        let id = ch.add(&format!("{p}-dup"), dup_spec(f));
        let note = format!(
            "{:.1}% of reads are duplicates ({} distinct of {}, {}). Levels from the first 200,000 reads; keys are the first 50 bp.",
            f.dup_rate_pct,
            format_number(f.distinct_fingerprints),
            format_number(f.read_count),
            if f.dup_method == "exact" { "exact count" } else { "HyperLogLog estimate, ±1%" }
        );
        s += &chart_box_at(&anc, &id, "Duplication levels", &note);
    }
    s += &format!(
        "<div class=\"chart-box\" id=\"{p}-overrepresented-seqs\"><div class=\"chart-head\"><h3>Overrepresented sequences</h3></div>{}</div>",
        overrep_table(f)
    );
    s += "</div>\n";
    if let Some(c) = &f.complexity {
        s += &complexity_block(c, "Reads", &p, ch);
    }
    s += "<div class=\"grid2\">";
    if f.kmer_counts.is_empty() {
        s += &empty_box("Enriched k-mers", "k-mer analysis was disabled.");
    } else if let Some(spec) = kmer_spec(f) {
        let id = ch.add(&format!("{p}-kmer"), spec);
        s += &chart_box(&id, "Enriched 5-mers", "5-mers ranked by observed / expected count, where the expectation comes from the file's base composition. Strong enrichment points to adapters, primers or other technical sequence.");
    } else {
        s += &empty_box("Enriched 5-mers", "No 5-mer is enriched ≥ 1.5× over its expected frequency.");
    }
    let _ = write!(
        s,
        "<div class=\"chart-box\"><div class=\"chart-head\"><h3>Run metadata</h3></div>{}</div>",
        header_box(f)
    );
    s += "</div>\n";

    if let Some(spec) = tile_spec(f) {
        let id = ch.add(&format!("{p}-tile"), spec);
        s += &chart_box_at(&format!("{p}-per-tile-quality"), &id, "Per-tile mean quality", "Tiles more than 2 (yellow) or 5 (red) Phred points below the file mean point to flow-cell problems (bubbles, debris).");
    }

    if lr {
        s += "<div class=\"grid2\">";
        if !f.qual_vs_length.is_empty() {
            let id = ch.add(
                &format!("{p}-qvl"),
                json!({"height": 280, "x": {"label": "Read length (bp)", "log": true}, "y": {"label": "Mean Phred", "min": 0},
                       "series": [{"name": "Reads (uniform sample)", "type": "scatter", "color": 0, "data": f.qual_vs_length.iter().map(|&(l, q)| [l as f64, r2(q as f64)]).collect::<Vec<_>>()}]}),
            );
            s += &chart_box(&id, "Read length vs quality", "Uniform sample of up to 2,000 reads.");
        }
        if f.reads_over_time.len() > 1 {
            let id = ch.add(
                &format!("{p}-time"),
                json!({"x": {"label": "Hours since first read", "tipLabel": "Hour"}, "y": {"label": "Cumulative reads"},
                       "series": [{"name": "Reads", "color": 0, "fill": true, "data": f.reads_over_time.iter().map(|&(m, c)| [r2(m as f64 / 60.0), c as f64]).collect::<Vec<_>>()}]}),
            );
            s += &chart_box(&id, "Yield over time", "From the start_time field of ONT read headers.");
        }
        s += "</div>\n";
        if !f.ont_channel_counts.is_empty() {
            let maxc = *f.ont_channel_counts.keys().max().unwrap_or(&512) as usize;
            let n = if maxc <= 512 {
                512
            } else if maxc <= 3000 {
                3000
            } else {
                maxc
            };
            let mut vals = vec![0u64; n];
            for (&c, &v) in &f.ont_channel_counts {
                if c >= 1 && (c as usize) <= n {
                    vals[c as usize - 1] = v;
                }
            }
            let active = vals.iter().filter(|&&v| v > 0).count();
            let id = ch.add(
                &format!("{p}-chan"),
                json!({"kind": "grid", "cols": if n == 512 { 32 } else { 50 }, "values": vals, "cellLabel": "Channel", "unit": "reads",
                       "legend": format!("{active} of {n} channels produced reads")}),
            );
            s += &chart_box(&id, "Channel activity", "Reads per sequencing channel (darker = more).");
        }
    }
    s += "</div></div>\n";
    s
}

#[allow(clippy::too_many_arguments)]
fn page(
    title: &str,
    nav: &str,
    body: &str,
    charts: Map<String, Value>,
    stem: &str,
    summary: Value,
    meta: &ReportMeta,
    nfiles: usize,
) -> String {
    let data = json!({"charts": charts, "stem": stem, "summary": summary});
    // `<` is escaped so the JSON can never close the <script> element.
    let data = serde_json::to_string(&data).expect("JSON serialisation cannot fail").replace('<', "\\u003c");
    let mut html = String::with_capacity(body.len() + data.len() + CSS.len() + JS.len() + 4096);
    let _ = write!(
        html,
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"UTF-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
<meta name=\"generator\" content=\"BioFastq-A {ver}\">\n<title>{t}</title>\n<script>{THEME_BOOT}</script>\n<style>{CSS}</style>\n</head>\n<body>\n\
<div class=\"layout\">\n<nav class=\"side\"><div class=\"brand\">BioFastq-<span>A</span></div><div class=\"ver\">v{ver}</div>{nav}</nav>\n<main>\n\
<div class=\"header\"><div><h1>{t}</h1><div class=\"meta\"><span>Generated {gen}</span><span>{nfiles} file(s)</span><span>{secs:.1} s</span>{cmd}</div></div>\
<div class=\"actions no-print\"><button class=\"btn\" data-act=\"theme\">◐ Theme</button><button class=\"btn\" data-act=\"json\">⇩ JSON</button><button class=\"btn\" data-act=\"print\">⎙ Print / PDF</button></div></div>\n\
{body}<div class=\"footer\">Generated by <strong>BioFastq-A v{ver}</strong> · <a href=\"https://github.com/DilaDeniz/BioFastq-a\">github.com/DilaDeniz/BioFastq-a</a></div>\n\
</main>\n</div>\n<script type=\"application/json\" id=\"bfq-data\">{data}</script>\n<script>{JS}</script>\n</body>\n</html>\n",
        ver = crate::VERSION,
        t = esc(title),
        gen = esc(&meta.generated),
        secs = meta.elapsed_secs,
        cmd = meta
            .command
            .as_ref()
            .map(|c| format!("<span class=\"mono\" title=\"command\">{}</span>", esc(c)))
            .unwrap_or_default(),
    );
    html
}

fn nav_for(files: &[&FileStats]) -> String {
    let mut nav = String::from("<h4>Files</h4>");
    for (i, f) in files.iter().enumerate() {
        let st = f.worst_status();
        let _ = write!(
            nav,
            "<a href=\"#f{i}\"><span class=\"{}-t\">{}</span>{}</a>",
            class_for(st),
            st.map(|s| s.icon()).unwrap_or("·"),
            esc(f.file_name())
        );
        if files.len() == 1 {
            for (name, st) in &f.module_status {
                let _ = write!(
                    nav,
                    "<a class=\"sub\" href=\"#f{i}-{}\"><span class=\"{}-t\">{}</span>{}</a>",
                    anchor(name),
                    st.css_class(),
                    st.icon(),
                    esc(name)
                );
            }
        }
    }
    nav
}

fn summary_table(files: &[&FileStats], links: Option<&[Option<String>]>) -> String {
    let mut s = String::from("<div class=\"section\"><div class=\"section-head\"><h2 style=\"margin:0\">Summary</h2></div><div class=\"section-body\" style=\"overflow:auto\">\
<table class=\"t sortable\"><thead><tr><th>File</th><th class=\"num\">Reads</th><th class=\"num\">Bases</th><th class=\"num\">Mean len</th><th class=\"num\">GC %</th>\
<th class=\"num\">Mean Q</th><th class=\"num\">≥Q30 %</th><th class=\"num\">Adapter %</th><th class=\"num\">Dup %</th><th class=\"num\">Filtered %</th><th>Status</th></tr></thead><tbody>");
    for (i, f) in files.iter().enumerate() {
        let name = match links.and_then(|l| l.get(i).cloned().flatten()) {
            Some(href) => format!("<a href=\"{}\">{}</a>", esc(&href), esc(f.file_name())),
            None => format!("<a href=\"#f{i}\">{}</a>", esc(f.file_name())),
        };
        let st = f.worst_status();
        let _ = write!(
            s,
            "<tr><td class=\"mono\">{name}</td><td class=\"num\" data-v=\"{}\">{}</td><td class=\"num\" data-v=\"{}\">{}</td><td class=\"num\">{:.1}</td><td class=\"num\">{:.2}</td>\
<td class=\"num\">{:.2}</td><td class=\"num\">{:.2}</td><td class=\"num\">{:.2}</td><td class=\"num\">{}</td><td class=\"num\">{}</td><td class=\"{}-t\" data-v=\"{}\">{}</td></tr>",
            f.read_count,
            format_number(f.read_count),
            f.total_bases,
            format_bases(f.total_bases),
            f.avg_length(),
            f.gc_content(),
            f.avg_quality(),
            f.q30_pct(),
            f.adapter_pct(),
            if f.dup_method.is_empty() { "–".into() } else { format!("{:.1}", f.dup_rate_pct) },
            if f.before_trim.is_some() { format!("{:.2}", f.filtered_pct()) } else { "–".into() },
            class_for(st),
            st.map(|s| s as u8).unwrap_or(0),
            st.map(|s| s.label()).unwrap_or("—")
        );
    }
    s += "</tbody></table>";

    // Module matrix
    let mut names: Vec<&str> = Vec::new();
    for f in files {
        for (n, _) in &f.module_status {
            if !names.contains(&n.as_str()) {
                names.push(n);
            }
        }
    }
    if !names.is_empty() {
        s += "<h3 style=\"margin:16px 0 6px\">Module status</h3><table class=\"t matrix\"><thead><tr><th>File</th>";
        for n in &names {
            let _ = write!(s, "<th style=\"font-size:9.5px\">{}</th>", esc(n));
        }
        s += "</tr></thead><tbody>";
        for f in files {
            let _ = write!(s, "<tr><td class=\"mono\">{}</td>", esc(f.file_name()));
            for n in &names {
                match module(f, n) {
                    Some(st) => {
                        let _ = write!(
                            s,
                            "<td class=\"st {}-t\" title=\"{}\">{}</td>",
                            st.css_class(),
                            st.label(),
                            st.icon()
                        );
                    }
                    None => s += "<td class=\"st\">·</td>",
                }
            }
            s += "</tr>";
        }
        s += "</tbody></table>";
    }
    s += "</div></div>\n";
    s
}

/// Overlay charts comparing several files.
fn overlay_section(files: &[&FileStats], ch: &mut Charts) -> String {
    let mut s = String::from("<div class=\"section\" id=\"compare\"><div class=\"section-head\"><h2 style=\"margin:0\">Comparison</h2></div><div class=\"section-body\"><div class=\"grid2\">");
    let name = |f: &FileStats| sample_name(f);
    let qual: Vec<Value> = files
        .iter()
        .filter(|f| f.has_quality())
        .enumerate()
        .map(|(i, f)| {
            let n = covered_len(f);
            json!({"name": name(f), "color": i, "data": pts(f.avg_qual_per_position().iter().take(n).enumerate().map(|(p, &q)| ((p + 1) as f64, q)))})
        })
        .collect();
    if !qual.is_empty() {
        let id = ch.add("cmp-qual", json!({"height": 270, "x": {"label": "Position (bp)", "tipLabel": "Position"}, "y": {"label": "Mean Phred", "min": 0, "max": 42},
            "zones": [[0, 20, "--zone-bad"], [20, 28, "--zone-mid"], [28, 42, "--zone-good"]], "series": qual}));
        s += &chart_box(&id, "Mean quality per position", "");
    }
    let rq: Vec<Value> = files
        .iter()
        .filter(|f| f.has_quality())
        .enumerate()
        .map(|(i, f)| {
            let t = f.read_count.max(1) as f64;
            json!({"name": name(f), "color": i, "data": pts(f.quality_distribution.iter().enumerate().map(|(q, &c)| (q as f64, c as f64 / t * 100.0)))})
        })
        .collect();
    if !rq.is_empty() {
        let id = ch.add("cmp-rq", json!({"x": {"label": "Mean Phred of read", "tipLabel": "Q"}, "y": {"label": "% of reads", "unit": "%"}, "series": rq}));
        s += &chart_box(&id, "Per-read mean quality", "");
    }
    let gc: Vec<Value> = files
        .iter()
        .enumerate()
        .map(|(i, f)| {
            let t = f.read_count.max(1) as f64;
            json!({"name": name(f), "color": i, "data": pts(f.gc_distribution.iter().enumerate().map(|(g, &c)| (g as f64, c as f64 / t * 100.0)))})
        })
        .collect();
    let id = ch.add("cmp-gc", json!({"x": {"label": "GC (%)", "min": 0, "max": 100, "tipLabel": "GC", "unit": "%"}, "y": {"label": "% of reads", "unit": "%"}, "series": gc}));
    s += &chart_box(&id, "Per-read GC content", "");
    let lr = files.iter().any(|f| f.long_read_mode);
    let len: Vec<Value> = files
        .iter()
        .enumerate()
        .map(|(i, f)| {
            let mut spec = length_spec(f, None);
            let mut se = spec["series"][0].take();
            se["name"] = json!(name(f));
            se["color"] = json!(i);
            se["type"] = json!("line");
            se["fill"] = json!(false);
            se
        })
        .collect();
    let id = ch.add("cmp-len", json!({"x": {"label": "Read length (bp)", "log": lr, "tipLabel": "Length", "unit": " bp"}, "y": {"label": "% of reads", "unit": "%"}, "series": len}));
    s += &chart_box(&id, "Read length distribution", "");
    let ad: Vec<Value> = files
        .iter()
        .filter(|f| !f.adapter_names.is_empty())
        .enumerate()
        .map(|(i, f)| {
            let curves = f.adapter_content_curves();
            let n = covered_len(f);
            let total: Vec<f64> = (0..n).map(|p| curves.iter().map(|(_, c)| c.get(p).copied().unwrap_or(0.0)).sum()).collect();
            json!({"name": name(f), "color": i, "data": pts(total.iter().enumerate().map(|(p, &v)| ((p + 1) as f64, v)))})
        })
        .collect();
    if !ad.is_empty() {
        let id = ch.add("cmp-adapter", json!({"x": {"label": "Position (bp)", "tipLabel": "Position"}, "y": {"label": "% of reads (all adapters)", "min": 0, "unit": "%"}, "series": ad}));
        s += &chart_box(&id, "Adapter content (all adapters)", "");
    }
    let dup: Vec<Value> = files
        .iter()
        .filter(|f| !f.dup_method.is_empty())
        .enumerate()
        .map(|(i, f)| json!({"name": name(f), "type": "bar", "color": i, "data": f.dup_level_histogram.iter().enumerate().map(|(k, &p)| [k as f64, r2(p)]).collect::<Vec<_>>()}))
        .collect();
    if !dup.is_empty() {
        let id = ch.add("cmp-dup", json!({"cat": DUP_LEVEL_LABELS, "x": {"label": "Copies"}, "y": {"label": "% of sampled reads", "unit": "%", "min": 0}, "series": dup}));
        s += &chart_box(&id, "Duplication levels", "");
    }
    s += "</div></div></div>\n";
    s
}

/// Full report for one sample (single file or a paired-end pair) or several
/// files; includes a summary and comparison when more than one file is given.
pub fn render_html(files: &[&FileStats], meta: &ReportMeta) -> String {
    let mut ch = Charts { specs: Map::new() };
    let stem = report_stem(files);
    let mut body = String::new();
    if files.len() > 1 {
        body += &summary_table(files, None);
        body += &overlay_section(files, &mut ch);
    }
    for (i, f) in files.iter().enumerate() {
        body += &file_section(f, i, &mut ch);
    }
    if files.is_empty() {
        body += "<p class=\"empty\">No input.</p>";
    }
    let title = format!("{stem} — QC report");
    let mut nav = nav_for(files);
    if files.len() > 1 {
        nav = format!("<h4>Overview</h4><a href=\"#compare\">Comparison</a>{nav}");
    }
    page(&title, &nav, &body, ch.specs, &stem, json_value(files, meta), meta, files.len())
}

/// One entry of a batch report.
pub struct BatchEntry<'a> {
    pub files: Vec<&'a FileStats>,
    /// Link to the sample's own report, relative to the batch report.
    pub href: Option<String>,
}

/// Lightweight overview of many samples: summary table, module matrix and
/// overlay charts, linking to the per-sample reports.
pub fn render_batch_html(entries: &[BatchEntry], meta: &ReportMeta) -> String {
    let mut ch = Charts { specs: Map::new() };
    let files: Vec<&FileStats> = entries.iter().flat_map(|e| e.files.iter().copied()).collect();
    let links: Vec<Option<String>> = entries.iter().flat_map(|e| e.files.iter().map(|_| e.href.clone())).collect();
    let mut body = summary_table(&files, Some(&links));
    body += &overlay_section(&files, &mut ch);
    let mut nav = String::from("<h4>Overview</h4><a href=\"#compare\">Comparison</a><h4>Sample reports</h4>");
    for e in entries {
        let st = e.files.iter().filter_map(|f| f.worst_status()).max();
        let name = report_stem(&e.files);
        match &e.href {
            Some(h) => {
                let _ = write!(
                    nav,
                    "<a href=\"{}\"><span class=\"{}-t\">{}</span>{}</a>",
                    esc(h),
                    class_for(st),
                    st.map(|s| s.icon()).unwrap_or("·"),
                    esc(&name)
                );
            }
            None => {
                let _ = write!(
                    nav,
                    "<a><span class=\"{}-t\">{}</span>{}</a>",
                    class_for(st),
                    st.map(|s| s.icon()).unwrap_or("·"),
                    esc(&name)
                );
            }
        }
    }
    let summary = json!({
        "tool": "BioFastq-A", "version": crate::VERSION, "generated": meta.generated,
        "files": files.iter().map(|f| json!({"sample": sample_name(f), "file_path": f.file_path, "status": status_str(f.worst_status()), "summary": summary_json(f)})).collect::<Vec<_>>()
    });
    page("Batch QC report", &nav, &body, ch.specs, "batch", summary, meta, files.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn escapes_and_embeds_safely() {
        let mut f = FileStats::new("/tmp/<script>alert(1)</script>.fq".into(), 0);
        f.read_count = 1;
        f.total_bases = 4;
        f.base_composition = vec![[1, 1, 1, 1, 0]];
        f.header.first_read_id = "</script><b>x".into();
        let html = render_html(&[&f], &ReportMeta::default());
        assert!(!html.contains("<script>alert"));
        assert!(!html.contains("</script><b>"));
        assert_eq!(html.matches("</script>").count(), 3, "theme boot + data + main script only");
    }
}
