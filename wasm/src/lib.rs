//! BioFastq-A in the browser.
//!
//! A thin `wasm-bindgen` wrapper around the main crate: parsing, statistics,
//! trimming / filtering and the HTML / JSON / TSV / MultiQC reports are the
//! very same code the command-line tool runs, so a file analysed in the browser
//! gives exactly the numbers `biofastq-a` reports for it.
//!
//! ```js
//! import init, { Analysis } from './pkg/biofastq_a_wasm.js';
//! await init();
//! const a = new Analysis(bytes, 'sample.fastq.gz', JSON.stringify({ trim: true, polyG: 10 }));
//! const html = a.html();               // self-contained report
//! const json = a.json();               // same schema as `--json` output
//! const reads = a.outputGzip(4);       // processed reads (when processing is enabled)
//! ```

use std::io::Write;

use serde_json::{json, Value};
use wasm_bindgen::prelude::*;

use biofastq_a::core::process_bytes;
use biofastq_a::report::{self, ReportMeta};
use biofastq_a::types::{parse_adapter, FeatureFlags, FileStats, PhredMode, ProcessConfig, UmiConfig, UmiLoc};

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = console)]
    fn error(s: &str);
}

/// Route Rust panics to the browser console instead of a bare `unreachable`.
#[wasm_bindgen(start)]
pub fn start() {
    std::panic::set_hook(Box::new(|info| error(&format!("BioFastq-A panicked: {info}"))));
}

/// Version of the analysis core (identical to the CLI's `--version`).
#[wasm_bindgen]
pub fn version() -> String {
    biofastq_a::VERSION.to_string()
}

/// One analysed file.
#[wasm_bindgen]
pub struct Analysis {
    stats: FileStats,
    output: Option<Vec<u8>>,
    fasta: bool,
    generated: String,
    elapsed_ms: f64,
    command: String,
}

#[wasm_bindgen]
impl Analysis {
    /// Analyse `data` (FASTQ or FASTA, plain or gzip). `options` is a JSON
    /// object (or an empty string) with any of:
    ///
    /// | key | CLI flag | type |
    /// |---|---|---|
    /// | `maxReads` | `--max-reads` | integer |
    /// | `phred` | `--phred64` / `--phred33` | `"auto"`, `33`, `64` |
    /// | `longRead`, `strict` | `--long-read`, `--strict` | bool |
    /// | `trim` | `--trim` (adapter clipping + output) | bool |
    /// | `adapters` | `--adapter` | string[] |
    /// | `adapterMinOverlap` | `--adapter-min-overlap` | integer |
    /// | `qualityTrim` | `--quality-trim` | integer |
    /// | `polyG`, `polyX` | `--poly-g N`, `--poly-x N` | integer |
    /// | `cutRight`, `cutFront`, `cutTail` | same | bool |
    /// | `windowSize`, `windowQuality` | same | integer |
    /// | `trimFront`, `trimTail` | same | integer |
    /// | `minLength`, `maxLength`, `minQuality`, `maxN` | same | integer |
    /// | `maxEe`, `lowComplexity` | `--max-ee`, `--low-complexity` | number |
    /// | `dedup` | `--dedup` (keep the first copy of identical reads) | bool |
    /// | `umi`, `umiPrefix` | `--umi` (`"read1:8"`, `"read1:8:2"`, `"index"`), `--umi-prefix` | string |
    /// | `removePhix` | `--remove-phix` (drop PhiX spike-in reads) | bool |
    /// | `opticalDistance` | `--optical-distance` (pixels) | integer |
    /// | `noKmer`, `noDup`, `noOverrep`, `noAdapters`, `noTiles` | `--no-kmer`, `--no-duplication`, `--no-overrep`, `--no-adapter`, `--no-per-tile` | bool |
    /// | `noComplexity`, `noPhix` | `--no-complexity`, `--no-phix` | bool |
    #[wasm_bindgen(constructor)]
    pub fn new(data: &[u8], filename: &str, options: &str) -> Result<Analysis, JsError> {
        let t0 = js_sys::Date::now();
        let (cfg, command) = parse_options(options, filename).map_err(|e| JsError::new(&e))?;
        let (mut stats, output) = process_bytes(data, filename, &cfg, true).map_err(|e| JsError::new(&e))?;
        let elapsed_ms = js_sys::Date::now() - t0;
        stats.processing_secs = elapsed_ms / 1000.0;
        let fasta = stats.input_format.starts_with("FASTA");
        Ok(Analysis { stats, output, fasta, generated: now_string(), elapsed_ms, command })
    }

    /// Wall-clock analysis time in milliseconds.
    #[wasm_bindgen(getter, js_name = elapsedMs)]
    pub fn elapsed_ms(&self) -> f64 {
        self.elapsed_ms
    }

    /// Sample name derived from the file name (`S1_R1.fastq.gz` → `S1_R1`).
    #[wasm_bindgen(getter)]
    pub fn sample(&self) -> String {
        report::sample_name(&self.stats)
    }

    /// The equivalent command line, for reproducing the run with the CLI.
    #[wasm_bindgen(getter)]
    pub fn command(&self) -> String {
        self.command.clone()
    }

    /// Self-contained interactive HTML report.
    pub fn html(&self) -> String {
        report::render_html(&[&self.stats], &self.meta())
    }

    /// JSON report (same schema as the CLI's `<sample>_report.json`).
    pub fn json(&self) -> String {
        report::render_json(&[&self.stats], &self.meta())
    }

    /// One-row TSV summary (same columns as `--tsv`).
    pub fn tsv(&self) -> String {
        report::render_tsv(&[&self.stats])
    }

    /// MultiQC custom-content JSON (same as `--multiqc`).
    pub fn multiqc(&self) -> String {
        report::render_multiqc(&[&self.stats])
    }

    /// Compact JSON for the page: headline numbers, overall status, module
    /// statuses and parameter suggestions.
    pub fn summary(&self) -> String {
        let f = &self.stats;
        let suggestions: Vec<Value> = report::suggest_parameters(f)
            .into_iter()
            .map(|s| json!({ "option": s.option, "reason": s.reason }))
            .collect();
        let full = report::file_json(f);
        json!({
            "sample": report::sample_name(f),
            "format": f.input_format,
            "status": f.worst_status(),
            "one_line": report::one_line(f),
            "summary": report::summary_json(f),
            "modules": full.get("module_status").cloned().unwrap_or(Value::Null),
            "processing": f.before_trim.as_ref().map(|raw| json!({
                "reads_in": raw.read_count,
                "reads_out": f.read_count,
                "bases_in": raw.total_bases,
                "bases_out": f.total_bases,
            })),
            "suggestions": suggestions,
            "elapsed_ms": self.elapsed_ms,
            "command": self.command,
            "has_output": self.output.is_some(),
        })
        .to_string()
    }

    /// Whether processed reads are available (any trimming / filtering option set).
    #[wasm_bindgen(js_name = hasOutput)]
    pub fn has_output(&self) -> bool {
        self.output.is_some()
    }

    /// Suggested file name for the processed reads.
    #[wasm_bindgen(js_name = outputName)]
    pub fn output_name(&self, gzip: bool) -> String {
        let ext = if self.fasta { "fasta" } else { "fastq" };
        format!("{}_trimmed.{ext}{}", report::sample_name(&self.stats), if gzip { ".gz" } else { "" })
    }

    /// Processed reads, uncompressed (empty when processing is off).
    #[wasm_bindgen(js_name = outputPlain)]
    pub fn output_plain(&self) -> Vec<u8> {
        self.output.clone().unwrap_or_default()
    }

    /// Processed reads, gzip-compressed at `level` (0–9).
    #[wasm_bindgen(js_name = outputGzip)]
    pub fn output_gzip(&self, level: u32) -> Result<Vec<u8>, JsError> {
        let raw = self.output.as_deref().unwrap_or_default();
        let mut enc =
            flate2::write::GzEncoder::new(Vec::with_capacity(raw.len() / 3), flate2::Compression::new(level.min(9)));
        enc.write_all(raw).map_err(|e| JsError::new(&e.to_string()))?;
        enc.finish().map_err(|e| JsError::new(&e.to_string()))
    }
}

impl Analysis {
    fn meta(&self) -> ReportMeta {
        ReportMeta {
            generated: self.generated.clone(),
            elapsed_secs: self.elapsed_ms / 1000.0,
            command: Some(self.command.clone()),
        }
    }
}

/// Backwards-compatible v2.3 entry point: analyse with default options and
/// return the HTML report (an error page if the input cannot be read).
/// `elapsed_ms = 0` means "measure it".
#[wasm_bindgen]
pub fn analyze(data: &[u8], filename: &str, timestamp: &str, elapsed_ms: f64) -> String {
    match Analysis::new(data, filename, "") {
        Ok(mut a) => {
            if !timestamp.is_empty() {
                a.generated = timestamp.to_string();
            }
            if elapsed_ms > 0.0 {
                a.elapsed_ms = elapsed_ms;
            }
            a.html()
        }
        Err(_) => error_page(filename, data),
    }
}

/// Analyse with default options and return the JSON report (or `{"error": …}`).
#[wasm_bindgen(js_name = analyzeJson)]
pub fn analyze_json(data: &[u8], filename: &str) -> String {
    match process_bytes(data, filename, &ProcessConfig::default(), false) {
        Ok((stats, _)) => {
            report::render_json(&[&stats], &ReportMeta { generated: now_string(), elapsed_secs: 0.0, command: None })
        }
        Err(e) => json!({ "error": e }).to_string(),
    }
}

fn error_page(filename: &str, data: &[u8]) -> String {
    let msg = match process_bytes(data, filename, &ProcessConfig::default(), false) {
        Err(e) => e,
        Ok(_) => "unknown error".into(),
    };
    let esc = |s: &str| s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;");
    format!(
        "<!DOCTYPE html><html><head><meta charset=\"UTF-8\"><title>BioFastq-A error</title></head>\
<body style=\"font-family:system-ui;padding:2rem\"><h1>Could not analyse {}</h1><p>{}</p></body></html>",
        esc(filename),
        esc(&msg)
    )
}

/// Local time as `YYYY-MM-DD HH:MM:SS` (the format the CLI uses).
fn now_string() -> String {
    let d = js_sys::Date::new_0();
    format!(
        "{:04}-{:02}-{:02} {:02}:{:02}:{:02}",
        d.get_full_year(),
        d.get_month() + 1,
        d.get_date(),
        d.get_hours(),
        d.get_minutes(),
        d.get_seconds()
    )
}

/// Map the options object onto a [`ProcessConfig`] (mirroring the CLI) and
/// build the equivalent command line.
pub fn parse_options(options: &str, filename: &str) -> Result<(ProcessConfig, String), String> {
    let o: Value = if options.trim().is_empty() {
        json!({})
    } else {
        serde_json::from_str(options).map_err(|e| format!("invalid options JSON: {e}"))?
    };
    let Value::Object(o) = o else { return Err("options must be a JSON object".into()) };
    const KNOWN: &[&str] = &[
        "maxReads",
        "phred",
        "longRead",
        "strict",
        "trim",
        "adapters",
        "adapterMinOverlap",
        "qualityTrim",
        "polyG",
        "polyX",
        "cutRight",
        "cutFront",
        "cutTail",
        "windowSize",
        "windowQuality",
        "trimFront",
        "trimTail",
        "minLength",
        "maxLength",
        "minQuality",
        "maxN",
        "maxEe",
        "lowComplexity",
        "dedup",
        "umi",
        "umiPrefix",
        "noKmer",
        "noDup",
        "noOverrep",
        "noAdapters",
        "noTiles",
        "removePhix",
        "opticalDistance",
        "noComplexity",
        "noPhix",
    ];
    if let Some(k) = o.keys().find(|k| !KNOWN.contains(&k.as_str())) {
        return Err(format!("unknown option '{k}'"));
    }

    let mut args: Vec<String> = vec!["biofastq-a".into(), shell_quote(filename)];
    let flag = |k: &str| o.get(k).and_then(Value::as_bool).unwrap_or(false);
    let uint = |k: &str| -> Result<Option<u64>, String> {
        match o.get(k) {
            None | Some(Value::Null) => Ok(None),
            Some(v) => v.as_u64().map(Some).ok_or_else(|| format!("option '{k}' must be a non-negative integer")),
        }
    };
    let num = |k: &str| -> Result<Option<f64>, String> {
        match o.get(k) {
            None | Some(Value::Null) => Ok(None),
            Some(v) => v.as_f64().map(Some).ok_or_else(|| format!("option '{k}' must be a number")),
        }
    };
    let small = |k: &str, max: u64| -> Result<Option<u64>, String> {
        match uint(k)? {
            Some(v) if v > max => Err(format!("option '{k}' must be ≤ {max}")),
            v => Ok(v),
        }
    };

    let mut cfg = ProcessConfig::default();
    if let Some(n) = uint("maxReads")? {
        cfg.max_reads = Some(n);
        args.push(format!("--max-reads {n}"));
    }
    cfg.phred = match o.get("phred") {
        None | Some(Value::Null) => PhredMode::Auto,
        Some(v) if v.as_str() == Some("auto") => PhredMode::Auto,
        Some(v) if v.as_u64() == Some(33) || v.as_str() == Some("33") => {
            args.push("--phred33".into());
            PhredMode::Fixed(33)
        }
        Some(v) if v.as_u64() == Some(64) || v.as_str() == Some("64") => {
            args.push("--phred64".into());
            PhredMode::Fixed(64)
        }
        Some(_) => return Err("option 'phred' must be \"auto\", 33 or 64".into()),
    };
    if flag("longRead") {
        cfg.is_long_read = true;
        args.push("--long-read".into());
    }
    if flag("strict") {
        cfg.strict = true;
        args.push("--strict".into());
    }
    if flag("trim") {
        cfg.trim_output = true;
        cfg.trim_adapters = true;
        args.push("--trim".into());
    }
    if let Some(list) = o.get("adapters") {
        let list = list.as_array().ok_or("option 'adapters' must be an array of strings")?;
        for a in list {
            let a = a.as_str().ok_or("option 'adapters' must be an array of strings")?;
            cfg.custom_adapters.push(parse_adapter(a)?);
            args.push(format!("--adapter {}", a.trim().to_ascii_uppercase()));
        }
    }
    if let Some(n) = small("adapterMinOverlap", 1000)? {
        cfg.adapter_min_overlap = n as usize;
        args.push(format!("--adapter-min-overlap {n}"));
    }
    if let Some(q) = small("qualityTrim", 93)?.filter(|&q| q > 0) {
        cfg.quality_trim_threshold = q as u8;
        args.push(format!("--quality-trim {q}"));
    }
    if let Some(n) = small("polyG", 255)?.filter(|&n| n > 0) {
        cfg.poly_g_min_len = n as u8;
        args.push(format!("--poly-g {n}"));
    }
    if let Some(n) = small("polyX", 255)?.filter(|&n| n > 0) {
        cfg.poly_x_min_len = n as u8;
        args.push(format!("--poly-x {n}"));
    }
    let window = small("windowSize", 100)?.unwrap_or(4).max(1) as u8;
    let wq = small("windowQuality", 93)?.unwrap_or(20) as u8;
    let mut any_cut = false;
    for (key, cli, w, q) in [
        ("cutRight", "--cut-right", &mut cfg.cut_right_window, &mut cfg.cut_right_qual),
        ("cutFront", "--cut-front", &mut cfg.cut_front_window, &mut cfg.cut_front_qual),
        ("cutTail", "--cut-tail", &mut cfg.cut_tail_window, &mut cfg.cut_tail_qual),
    ] {
        *q = wq;
        if flag(key) {
            *w = window;
            any_cut = true;
            args.push(cli.into());
        }
    }
    if any_cut {
        if window != 4 {
            args.push(format!("--window-size {window}"));
        }
        if wq != 20 {
            args.push(format!("--window-quality {wq}"));
        }
    }
    if let Some(n) = small("trimFront", u16::MAX as u64)?.filter(|&n| n > 0) {
        cfg.trim_front_bases = n as u16;
        args.push(format!("--trim-front {n}"));
    }
    if let Some(n) = small("trimTail", u16::MAX as u64)?.filter(|&n| n > 0) {
        cfg.trim_tail_bases = n as u16;
        args.push(format!("--trim-tail {n}"));
    }
    if let Some(n) = uint("minLength")? {
        cfg.min_length = Some(n);
        args.push(format!("--min-length {n}"));
    }
    if let Some(n) = uint("maxLength")? {
        cfg.max_length = Some(n);
        args.push(format!("--max-length {n}"));
    }
    if let (Some(lo), Some(hi)) = (cfg.min_length, cfg.max_length) {
        if lo > hi {
            return Err("minLength is larger than maxLength".into());
        }
    }
    if let Some(q) = small("minQuality", 93)?.filter(|&q| q > 0) {
        cfg.min_avg_quality = q as u8;
        args.push(format!("--min-quality {q}"));
    }
    if let Some(n) = small("maxN", u32::MAX as u64)? {
        cfg.max_n_bases = Some(n as u32);
        args.push(format!("--max-n {n}"));
    }
    if let Some(e) = num("maxEe")? {
        if e < 0.0 {
            return Err("option 'maxEe' must be ≥ 0".into());
        }
        cfg.max_expected_errors = Some(e);
        args.push(format!("--max-ee {e}"));
    }
    if let Some(p) = num("lowComplexity")? {
        if !(0.0..=100.0).contains(&p) {
            return Err("option 'lowComplexity' must be between 0 and 100".into());
        }
        cfg.low_complexity_pct = Some(p);
        args.push(format!("--low-complexity {p}"));
    }
    if flag("dedup") {
        cfg.dedup = true;
        cfg.trim_output = true;
        args.push("--dedup".into());
    }
    if flag("removePhix") {
        cfg.remove_phix = true;
        cfg.trim_output = true;
        args.push("--remove-phix".into());
    }
    if let Some(d) = small("opticalDistance", 1_000_000)? {
        cfg.optical_distance = Some(d as u32);
        args.push(format!("--optical-distance {d}"));
    }
    let text = |k: &str| -> Result<Option<&str>, String> {
        match o.get(k) {
            None | Some(Value::Null) => Ok(None),
            Some(v) => v.as_str().map(Some).ok_or_else(|| format!("option '{k}' must be a string")),
        }
    };
    if let Some(spec) = text("umi")?.map(str::trim).filter(|s| !s.is_empty()) {
        let mut u = UmiConfig::parse(spec)?;
        if u.loc == UmiLoc::Read2 {
            return Err("umi 'read2' needs paired-end input, which the browser build does not take".into());
        }
        args.push(format!("--umi {}", shell_quote(spec)));
        if let Some(p) = text("umiPrefix")? {
            if !p.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-') {
                return Err("umiPrefix may only contain letters, digits, '_' and '-'".into());
            }
            if p != u.prefix {
                args.push(format!("--umi-prefix {}", if p.is_empty() { "''".into() } else { p.to_string() }));
            }
            u.prefix = p.to_string();
        }
        cfg.umi = Some(u);
        cfg.trim_output = true;
    }
    let mut flags = FeatureFlags::default();
    for (key, cli, slot) in [
        ("noKmer", "--no-kmer", &mut flags.kmer_analysis),
        ("noDup", "--no-duplication", &mut flags.duplication_check),
        ("noOverrep", "--no-overrep", &mut flags.overrep_sequences),
        ("noAdapters", "--no-adapter", &mut flags.adapter_detection),
        ("noTiles", "--no-per-tile", &mut flags.per_tile_quality),
        ("noComplexity", "--no-complexity", &mut flags.complexity),
        ("noPhix", "--no-phix", &mut flags.phix_screen),
    ] {
        if flag(key) {
            *slot = false;
            args.push(cli.into());
        }
    }
    // As on the command line, removing PhiX needs the screen.
    flags.phix_screen |= cfg.remove_phix;
    cfg.flags = flags;
    Ok((cfg, args.join(" ")))
}

fn shell_quote(s: &str) -> String {
    if !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b"._-+/=:,@".contains(&b)) {
        s.to_string()
    } else {
        format!("'{}'", s.replace('\'', "'\\''"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_map_to_config_and_command() {
        let (cfg, cmd) = parse_options(
            r#"{"trim":true,"polyG":10,"cutRight":true,"windowQuality":25,"minLength":30,"adapters":["agatcggaag"],"noKmer":true}"#,
            "my reads.fq.gz",
        )
        .unwrap();
        assert!(cfg.trim_output && cfg.trim_adapters && cfg.processing_active());
        assert_eq!(cfg.poly_g_min_len, 10);
        assert_eq!((cfg.cut_right_window, cfg.cut_right_qual), (4, 25));
        assert_eq!(cfg.cut_front_window, 0);
        assert_eq!(cfg.min_length, Some(30));
        assert_eq!(cfg.custom_adapters, vec![b"AGATCGGAAG".to_vec()]);
        assert!(!cfg.flags.kmer_analysis);
        assert_eq!(
            cmd,
            "biofastq-a 'my reads.fq.gz' --trim --adapter AGATCGGAAG --poly-g 10 --cut-right --window-quality 25 \
--min-length 30 --no-kmer"
        );
    }

    #[test]
    fn defaults_and_errors() {
        let (cfg, cmd) = parse_options("", "a.fq").unwrap();
        assert!(!cfg.processing_active());
        assert_eq!(cmd, "biofastq-a a.fq");
        assert!(parse_options(r#"{"bogus":1}"#, "a.fq").is_err());
        assert!(parse_options(r#"{"phred":50}"#, "a.fq").is_err());
        assert!(parse_options(r#"{"adapters":["ACG"]}"#, "a.fq").is_err());
        assert!(parse_options(r#"{"minLength":50,"maxLength":10}"#, "a.fq").is_err());
        assert!(parse_options("[1]", "a.fq").is_err());
        assert!(parse_options(r#"{"umi":"read2:8"}"#, "a.fq").is_err());
        assert!(parse_options(r#"{"umi":"read1:8","umiPrefix":"a b"}"#, "a.fq").is_err());
    }

    #[test]
    fn dedup_umi_and_module_switches() {
        let (cfg, cmd) = parse_options(
            r#"{"dedup":true,"umi":"read1:8:2","umiPrefix":"","noDup":true,"noAdapters":true,"noTiles":true}"#,
            "a.fq",
        )
        .unwrap();
        assert!(cfg.dedup && cfg.processing_active());
        let u = cfg.umi.unwrap();
        assert_eq!((u.loc, u.len, u.skip, u.prefix.as_str()), (UmiLoc::Read1, 8, 2, ""));
        assert!(!cfg.flags.duplication_check && !cfg.flags.adapter_detection && !cfg.flags.per_tile_quality);
        assert_eq!(
            cmd,
            "biofastq-a a.fq --dedup --umi read1:8:2 --umi-prefix '' --no-duplication --no-adapter --no-per-tile"
        );
    }
}
