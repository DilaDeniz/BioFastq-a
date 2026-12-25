//! Command-line interface definition.

use clap::{ArgAction, Parser, ValueEnum};

use biofastq_a::types::{FeatureFlags, PhredMode, ProcessConfig, UmiConfig, UmiLoc};

const EXAMPLES: &str = "\
EXAMPLES:
  biofastq-a sample.fastq.gz                          interactive QC
  biofastq-a *.fastq.gz --headless -o qc/            batch QC (+ batch_report.html)
  biofastq-a --paired *_R1_*.fq.gz *_R2_*.fq.gz       auto-pair R1/R2 files
  biofastq-a R1.fq.gz --in2 R2.fq.gz --trim --poly-g  paired-end trimming
  biofastq-a R1.fq.gz --in2 R2.fq.gz --trim --merge   merge overlapping mates
  biofastq-a reads.fq.gz --trim --cut-right --min-length 50 --max-ee 2
  zcat run.fq.gz | biofastq-a - --headless            read from stdin
  biofastq-a ont.fastq.gz --long-read --min-length 1000 --min-quality 10 --trim
  biofastq-a *.fq.gz --headless --tsv --multiqc --fail-on fail   CI gate

OUTPUT FILES (in --output-dir):
  <sample>_report.html     interactive, self-contained HTML report
  <sample>_report.json     machine-readable metrics (schema_version 2)
  <sample>_trimmed.fastq.gz  processed reads (--trim / --out1)
  <sample>_merged.fastq.gz   merged read pairs (--merge)
  batch_report.html|json   overview of all samples (when several are given)
  <stem>_mqc.json          MultiQC custom content (--multiqc)
  <stem>_summary.tsv       one row per file (--tsv)

EXIT CODES: 0 ok · 1 error · 2 a QC module reached the --fail-on level";

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum FailOn {
    Warn,
    Fail,
}

/// High-performance FASTQ/FASTA quality control, trimming and reporting.
#[derive(Parser, Debug)]
#[command(name = "biofastq-a", version, about, after_help = EXAMPLES, max_term_width = 110)]
pub struct Cli {
    /// FASTQ/FASTA input files (plain, gzip/BGZF, bzip2, xz or zstd; `-` = stdin).
    #[arg(value_name = "FILE", required_unless_present = "completions")]
    pub inputs: Vec<String>,

    // ----- Input ---------------------------------------------------------
    /// Paired-end mode: R2 file (the single positional argument is R1).
    #[arg(long, value_name = "FILE", help_heading = "Input")]
    pub in2: Option<String>,
    /// Pair inputs by name (S1_R1 ↔ S1_R2, x_1.fq ↔ x_2.fq) and run each pair in paired-end mode.
    #[arg(long, help_heading = "Input", conflicts_with = "in2")]
    pub paired: bool,
    /// Analyse only the first N reads (pairs) of each input.
    #[arg(long, value_name = "N", help_heading = "Input")]
    pub max_reads: Option<u64>,
    /// Qualities are Phred+64 (default: auto-detected).
    #[arg(long, help_heading = "Input", conflicts_with = "phred33")]
    pub phred64: bool,
    /// Qualities are Phred+33; skip auto-detection.
    #[arg(long, help_heading = "Input")]
    pub phred33: bool,
    /// Force long-read mode (ONT/PacBio). Auto-detected from ONT headers or a median length > 1 kb.
    #[arg(long, help_heading = "Input")]
    pub long_read: bool,
    /// Abort on the first malformed record (default: skip it and report the count).
    #[arg(long, help_heading = "Input")]
    pub strict: bool,

    // ----- Output --------------------------------------------------------
    /// Directory for reports and processed reads.
    #[arg(short = 'o', long, value_name = "DIR", default_value = ".", help_heading = "Output")]
    pub output_dir: String,
    /// Do not write the HTML report.
    #[arg(long, help_heading = "Output")]
    pub no_html: bool,
    /// Do not write the JSON report.
    #[arg(long, help_heading = "Output")]
    pub no_json: bool,
    /// Write a MultiQC custom-content file (<stem>_mqc.json).
    #[arg(long, help_heading = "Output")]
    pub multiqc: bool,
    /// Write a tab-separated summary, one row per file (<stem>_summary.tsv).
    #[arg(long, help_heading = "Output")]
    pub tsv: bool,
    /// Also write comparison.html with all inputs overlaid (needs ≥ 2 files).
    #[arg(long, help_heading = "Output")]
    pub compare: bool,
    /// Exit with status 2 if any QC module reaches this level.
    #[arg(long, value_enum, value_name = "LEVEL", help_heading = "Output")]
    pub fail_on: Option<FailOn>,
    /// No interactive terminal UI (automatic when stdout is not a terminal).
    #[arg(long, help_heading = "Output")]
    pub headless: bool,
    /// Print only errors (implies --headless).
    #[arg(short, long, help_heading = "Output")]
    pub quiet: bool,

    // ----- QC modules ----------------------------------------------------
    /// Skip k-mer enrichment analysis.
    #[arg(long, help_heading = "QC modules")]
    pub no_kmer: bool,
    /// Skip duplication analysis.
    #[arg(long, help_heading = "QC modules")]
    pub no_duplication: bool,
    /// Skip per-tile / lane / barcode analysis of Illumina headers.
    #[arg(long, help_heading = "QC modules")]
    pub no_per_tile: bool,
    /// Skip overrepresented-sequence detection.
    #[arg(long, help_heading = "QC modules")]
    pub no_overrep: bool,
    /// Skip adapter detection.
    #[arg(long, help_heading = "QC modules")]
    pub no_adapter: bool,
    /// Skip library complexity (yield curve, library size, optical duplicates).
    #[arg(long, help_heading = "QC modules")]
    pub no_complexity: bool,
    /// Skip the PhiX spike-in screen.
    #[arg(long, help_heading = "QC modules")]
    pub no_phix: bool,
    /// Paired-end: skip the error profile measured from the R1/R2 overlap.
    #[arg(long, help_heading = "QC modules")]
    pub no_error_profile: bool,
    /// Pixel distance for optical duplicates (default: 2500 on patterned flow cells, else 100).
    #[arg(long, value_name = "PX", help_heading = "QC modules")]
    pub optical_distance: Option<u32>,
    /// Quick mode: skip k-mers, duplication, per-tile, overrepresented sequences, complexity, PhiX and error profile.
    #[arg(long, help_heading = "QC modules")]
    pub fast: bool,

    // ----- Trimming ------------------------------------------------------
    /// Trim adapters and write processed reads (<sample>_trimmed.fastq.gz).
    #[arg(long, help_heading = "Trimming")]
    pub trim: bool,
    /// Output path for processed (R1) reads; `.gz` = gzip, `-` = stdout. Implies writing output.
    #[arg(long, value_name = "FILE", help_heading = "Trimming")]
    pub out1: Option<String>,
    /// Output path for processed R2 reads (paired-end).
    #[arg(long, value_name = "FILE", help_heading = "Trimming", requires = "out1")]
    pub out2: Option<String>,
    /// Paired-end: merge overlapping mates into one read (consensus of both). Merged pairs go to
    /// <sample>_merged.fastq.gz, the other pairs to the usual R1/R2 outputs.
    #[arg(long, help_heading = "Trimming")]
    pub merge: bool,
    /// Output path for merged reads.
    #[arg(long, value_name = "FILE", help_heading = "Trimming", requires = "merge")]
    pub merged_out: Option<String>,
    /// gzip level for processed reads (0-9).
    #[arg(long, value_name = "N", default_value_t = 4, value_parser = clap::value_parser!(u32).range(0..=9), help_heading = "Trimming")]
    pub compression_level: u32,
    /// Extra adapter sequence to detect and trim (repeatable).
    #[arg(long, value_name = "SEQ", action = ArgAction::Append, help_heading = "Trimming")]
    pub adapter: Vec<String>,
    /// Minimum partial-adapter overlap trimmed at the 3′ end (0 = full matches only).
    #[arg(long, value_name = "N", default_value_t = 5, help_heading = "Trimming")]
    pub adapter_min_overlap: usize,
    /// Trim 3′ bases with Phred below Q.
    #[arg(long, value_name = "Q", default_value_t = 0, help_heading = "Trimming")]
    pub quality_trim: u8,
    /// Trim poly-G tails ≥ N bp (default N = 10); for two-colour chemistry (NovaSeq/NextSeq).
    #[arg(long, value_name = "N", num_args = 0..=1, default_missing_value = "10", help_heading = "Trimming")]
    pub poly_g: Option<u8>,
    /// Trim any homopolymer tail ≥ N bp (default N = 10).
    #[arg(long, value_name = "N", num_args = 0..=1, default_missing_value = "10", help_heading = "Trimming")]
    pub poly_x: Option<u8>,
    /// Sliding window 5′→3′: cut the read at the first window below --window-quality.
    #[arg(long, help_heading = "Trimming")]
    pub cut_right: bool,
    /// Sliding window: trim low-quality bases from the 5′ end.
    #[arg(long, help_heading = "Trimming")]
    pub cut_front: bool,
    /// Sliding window: trim low-quality bases from the 3′ end.
    #[arg(long, help_heading = "Trimming")]
    pub cut_tail: bool,
    /// Window size for --cut-* trimming.
    #[arg(long, value_name = "N", default_value_t = 4, value_parser = clap::value_parser!(u8).range(1..=100), help_heading = "Trimming")]
    pub window_size: u8,
    /// Mean Phred threshold for --cut-* trimming.
    #[arg(long, value_name = "Q", default_value_t = 20, help_heading = "Trimming")]
    pub window_quality: u8,
    /// Remove N bases from every read's 5′ end.
    #[arg(long, value_name = "N", default_value_t = 0, help_heading = "Trimming")]
    pub trim_front: u16,
    /// Remove N bases from every read's 3′ end.
    #[arg(long, value_name = "N", default_value_t = 0, help_heading = "Trimming")]
    pub trim_tail: u16,
    /// Paired-end: minimum R1/R2 overlap used for insert-size detection and adapter trimming.
    #[arg(long, value_name = "N", default_value_t = 30, help_heading = "Trimming")]
    pub overlap_len: usize,
    /// Paired-end: maximum mismatches in the R1/R2 overlap.
    #[arg(long, value_name = "N", default_value_t = 5, help_heading = "Trimming")]
    pub overlap_diff: usize,
    /// Paired-end: fix mismatches in the R1/R2 overlap from the mate with the confident call (Q≥30 vs Q≤15).
    #[arg(long, help_heading = "Trimming")]
    pub correction: bool,
    /// Move a UMI into the read name: read1:LEN[:SKIP], read2:LEN[:SKIP] or index (Illumina header index).
    #[arg(long, value_name = "LOC:LEN", value_parser = UmiConfig::parse, help_heading = "Trimming")]
    pub umi: Option<UmiConfig>,
    /// Text before the UMI in the read name (`name:PREFIX_UMI`); empty for `name:UMI`.
    #[arg(long, value_name = "TEXT", default_value = "UMI", requires = "umi", help_heading = "Trimming")]
    pub umi_prefix: String,

    // ----- Filtering -----------------------------------------------------
    /// Discard reads shorter than N after trimming (default 20 when processing).
    #[arg(long, value_name = "N", help_heading = "Filtering")]
    pub min_length: Option<u64>,
    /// Discard reads longer than N after trimming.
    #[arg(long, value_name = "N", help_heading = "Filtering")]
    pub max_length: Option<u64>,
    /// Discard reads whose mean Phred is below Q.
    #[arg(long, value_name = "Q", default_value_t = 0, help_heading = "Filtering")]
    pub min_quality: u8,
    /// Discard reads with more than N uncalled (N) bases.
    #[arg(long, value_name = "N", help_heading = "Filtering")]
    pub max_n: Option<u32>,
    /// Discard reads with more than E expected errors (Σ 10^(−Q/10)).
    #[arg(long, value_name = "E", help_heading = "Filtering")]
    pub max_ee: Option<f64>,
    /// Discard low-complexity reads: < PCT% of bases differ from the next (default 30).
    #[arg(long, value_name = "PCT", num_args = 0..=1, default_missing_value = "30", help_heading = "Filtering")]
    pub low_complexity: Option<f64>,
    /// Remove exact duplicates: keep the first copy of each read (pair) and drop later identical ones.
    #[arg(long, help_heading = "Filtering")]
    pub dedup: bool,
    /// Discard reads (pairs) from the PhiX spike-in.
    #[arg(long, help_heading = "Filtering")]
    pub remove_phix: bool,
    /// Write discarded reads here as they were in the input, with `filter=<reason>` added to the name.
    #[arg(long, value_name = "FILE", help_heading = "Filtering")]
    pub failed_out: Option<String>,
    /// Paired-end: write reads that pass while their mate is discarded here (R1 and R2 in one file).
    #[arg(long, value_name = "FILE", help_heading = "Filtering")]
    pub unpaired_out: Option<String>,

    // ----- Performance / misc ---------------------------------------------
    /// Worker threads (default: all cores).
    #[arg(short = 't', long, value_name = "N", value_parser = clap::value_parser!(u16).range(1..), help_heading = "Performance")]
    pub threads: Option<u16>,
    /// Print a shell completion script and exit.
    #[arg(long, value_enum, value_name = "SHELL", exclusive = true)]
    pub completions: Option<clap_complete::Shell>,
}

/// Options taking an optional numeric value: rewrite `--poly-g file.fq` to
/// `--poly-g=10 file.fq` so the next positional argument is never consumed.
pub fn normalize_args(args: impl IntoIterator<Item = String>) -> Vec<String> {
    let args: Vec<String> = args.into_iter().collect();
    let mut out = Vec::with_capacity(args.len());
    for (i, a) in args.iter().enumerate() {
        let default = match a.as_str() {
            "--poly-g" | "--poly-x" => Some("10"),
            "--low-complexity" => Some("30"),
            _ => None,
        };
        match default {
            Some(d) if args.get(i + 1).is_none_or(|n| n.parse::<f64>().is_err()) => out.push(format!("{a}={d}")),
            _ => out.push(a.clone()),
        }
    }
    out
}

impl Cli {
    pub fn feature_flags(&self) -> FeatureFlags {
        FeatureFlags {
            kmer_analysis: !(self.no_kmer || self.fast),
            duplication_check: !(self.no_duplication || self.fast),
            per_tile_quality: !(self.no_per_tile || self.fast),
            overrep_sequences: !(self.no_overrep || self.fast),
            adapter_detection: !self.no_adapter,
            complexity: !(self.no_complexity || self.fast),
            phix_screen: !(self.no_phix || self.fast) || self.remove_phix,
            error_profile: !(self.no_error_profile || self.fast),
            html_report: !self.no_html,
            json_report: !self.no_json,
        }
    }

    /// Validate custom adapters and build the processing configuration.
    pub fn process_config(&self) -> Result<ProcessConfig, String> {
        let mut adapters = Vec::new();
        for a in &self.adapter {
            adapters.push(biofastq_a::types::parse_adapter(a).map_err(|e| format!("--{e}"))?);
        }
        if let Some(p) = self.low_complexity {
            if !(0.0..=100.0).contains(&p) {
                return Err("--low-complexity must be between 0 and 100".into());
            }
        }
        if let (Some(lo), Some(hi)) = (self.min_length, self.max_length) {
            if lo > hi {
                return Err("--min-length is larger than --max-length".into());
            }
        }
        let paired = self.in2.is_some() || self.paired;
        if self.correction && !paired {
            return Err("--correction needs paired-end input (--in2 or --paired)".into());
        }
        if self.merge && !paired {
            return Err("--merge needs paired-end input (--in2 or --paired)".into());
        }
        if self.unpaired_out.is_some() && !paired {
            return Err("--unpaired-out needs paired-end input (--in2 or --paired)".into());
        }
        let umi = match &self.umi {
            Some(u) if u.loc == UmiLoc::Read2 && !paired => {
                return Err("--umi read2 needs paired-end input (--in2 or --paired)".into());
            }
            Some(u) => {
                if !self.umi_prefix.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-') {
                    return Err("--umi-prefix may only contain letters, digits, '_' and '-'".into());
                }
                Some(UmiConfig { prefix: self.umi_prefix.clone(), ..u.clone() })
            }
            None => None,
        };
        let w = |on: bool| if on { self.window_size } else { 0 };
        Ok(ProcessConfig {
            // Read-modifying options write processed reads like --trim does.
            trim_output: self.trim
                || self.out1.is_some()
                || self.dedup
                || self.correction
                || self.remove_phix
                || self.merge
                || umi.is_some(),
            trim_adapters: self.trim,
            out1: self.out1.clone(),
            out2: self.out2.clone(),
            compression_level: self.compression_level,
            min_length: self.min_length,
            max_length: self.max_length,
            output_dir: self.output_dir.clone(),
            custom_adapters: adapters,
            adapter_min_overlap: self.adapter_min_overlap,
            quality_trim_threshold: self.quality_trim,
            poly_g_min_len: self.poly_g.unwrap_or(0),
            poly_x_min_len: self.poly_x.unwrap_or(0),
            cut_right_window: w(self.cut_right),
            cut_right_qual: self.window_quality,
            cut_front_window: w(self.cut_front),
            cut_front_qual: self.window_quality,
            cut_tail_window: w(self.cut_tail),
            cut_tail_qual: self.window_quality,
            trim_front_bases: self.trim_front,
            trim_tail_bases: self.trim_tail,
            min_avg_quality: self.min_quality,
            max_n_bases: self.max_n,
            low_complexity_pct: self.low_complexity,
            max_expected_errors: self.max_ee,
            strict: self.strict,
            paired_end_r2: self.in2.clone(),
            flags: self.feature_flags(),
            is_long_read: self.long_read,
            max_reads: self.max_reads,
            phred: if self.phred64 {
                PhredMode::Fixed(64)
            } else if self.phred33 {
                PhredMode::Fixed(33)
            } else {
                PhredMode::Auto
            },
            overlap_min_len: self.overlap_len.max(10),
            overlap_max_mismatch: self.overlap_diff,
            correction: self.correction,
            dedup: self.dedup,
            umi,
            remove_phix: self.remove_phix,
            optical_distance: self.optical_distance,
            merge: self.merge,
            merged_out: self.merged_out.clone(),
            unpaired_out: self.unpaired_out.clone(),
            failed_out: self.failed_out.clone(),
        })
    }
}

/// Mate number and pairing key of a file name: `S1_R1_001.fq.gz` → (1, "S1_R?_001.fq.gz").
fn mate_key(path: &str) -> Option<(u8, String)> {
    let name = std::path::Path::new(path).file_name()?.to_str()?;
    let dir = &path[..path.len() - name.len()];
    // Prefer the right-most marker so sample names containing "R1" still work.
    let markers = ["_R1", "_R2", ".R1", ".R2", "-R1", "-R2", "_1.", "_2.", "_1_", "_2_"];
    let (pos, m) = markers.iter().filter_map(|m| name.rfind(m).map(|p| (p, *m))).max_by_key(|(p, _)| *p)?;
    let mate = if m.contains('1') { 1 } else { 2 };
    let key = format!("{dir}{}{}{}", &name[..pos], m.replace(['1', '2'], "?"), &name[pos + m.len()..]);
    Some((mate, key))
}

/// Group inputs into (R1, R2) pairs by name.
pub fn pair_inputs(inputs: &[String]) -> Result<Vec<(String, String)>, String> {
    let mut r1: Vec<(String, String)> = Vec::new();
    let mut r2: std::collections::HashMap<String, String> = std::collections::HashMap::new();
    for p in inputs {
        match mate_key(p) {
            Some((1, k)) => r1.push((k, p.clone())),
            Some((_, k)) => {
                if r2.insert(k, p.clone()).is_some() {
                    return Err(format!("--paired: more than one R2 candidate for '{p}'"));
                }
            }
            None => {
                return Err(format!(
                    "--paired: cannot tell whether '{p}' is R1 or R2 (expected _R1/_R2 or _1/_2 in the name)"
                ))
            }
        }
    }
    let mut pairs = Vec::new();
    for (k, a) in r1 {
        match r2.remove(&k) {
            Some(b) => pairs.push((a, b)),
            None => return Err(format!("--paired: no R2 file found for '{a}'")),
        }
    }
    if let Some((_, b)) = r2.into_iter().next() {
        return Err(format!("--paired: no R1 file found for '{b}'"));
    }
    Ok(pairs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn optional_values_do_not_eat_files() {
        let a = normalize_args(["x", "--poly-g", "in.fq", "--poly-x", "12", "--low-complexity"].map(String::from));
        assert_eq!(a, ["x", "--poly-g=10", "in.fq", "--poly-x", "12", "--low-complexity=30"]);
        let cli = Cli::try_parse_from(normalize_args(["biofastq-a", "--poly-g", "in.fq"].map(String::from))).unwrap();
        assert_eq!(cli.poly_g, Some(10));
        assert_eq!(cli.inputs, ["in.fq"]);
    }

    #[test]
    fn legacy_flags_still_parse() {
        let cli = Cli::try_parse_from([
            "biofastq-a",
            "a.fq",
            "--headless",
            "--output-dir",
            "out",
            "--trim",
            "--min-length",
            "30",
            "--adapter",
            "acgtacgt",
            "--quality-trim",
            "15",
            "--threads",
            "2",
            "--strict",
            "--no-kmer",
            "--no-duplication",
            "--no-per-tile",
            "--no-overrep",
            "--no-adapter",
            "--fast",
            "--long-read",
            "--compare",
            "--no-html",
            "--no-json",
            "--multiqc",
            "--cut-right",
            "--cut-front",
            "--cut-tail",
            "--window-size",
            "5",
            "--window-quality",
            "18",
            "--trim-front",
            "3",
            "--trim-tail",
            "2",
            "--min-quality",
            "20",
            "--max-n",
            "4",
        ])
        .unwrap();
        let cfg = cli.process_config().unwrap();
        assert!(cfg.trim_output && cfg.trim_adapters);
        assert_eq!(cfg.custom_adapters, vec![b"ACGTACGT".to_vec()]);
        assert_eq!((cfg.cut_right_window, cfg.cut_right_qual), (5, 18));
        assert_eq!(cfg.min_length, Some(30));
        assert!(!cfg.flags.kmer_analysis && !cfg.flags.adapter_detection);
    }

    #[test]
    fn bad_adapter_rejected() {
        let cli = Cli::try_parse_from(["biofastq-a", "a.fq", "--adapter", "ACGTXYZ"]).unwrap();
        assert!(cli.process_config().is_err());
    }

    #[test]
    fn pairing() {
        let inputs: Vec<String> =
            ["d/S1_R2_001.fq.gz", "d/S1_R1_001.fq.gz", "x_1.fastq", "x_2.fastq"].map(String::from).to_vec();
        let mut p = pair_inputs(&inputs).unwrap();
        p.sort();
        assert_eq!(
            p,
            vec![
                ("d/S1_R1_001.fq.gz".to_string(), "d/S1_R2_001.fq.gz".to_string()),
                ("x_1.fastq".to_string(), "x_2.fastq".to_string()),
            ]
        );
        assert!(pair_inputs(&["a_R1.fq".to_string()]).is_err());
        // "R1" inside the sample name: the right-most marker wins.
        let p = pair_inputs(&["R1x_R1.fq".to_string(), "R1x_R2.fq".to_string()]).unwrap();
        assert_eq!(p[0].0, "R1x_R1.fq");
    }
}
