//! End-to-end tests of the `biofastq-a` binary.

use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_biofastq-a");
const SAMPLE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/test_data/sample.fastq");

fn run(args: &[&str]) -> std::process::Output {
    Command::new(BIN).args(args).output().expect("binary runs")
}

fn json(path: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

#[test]
fn single_file_writes_all_report_kinds() {
    let d = tempfile::tempdir().unwrap();
    let o = d.path().to_str().unwrap();
    let out = run(&[SAMPLE, "--headless", "-o", o, "--tsv", "--multiqc"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    for f in ["sample_report.html", "sample_report.json", "sample_mqc.json", "sample_summary.tsv"] {
        assert!(d.path().join(f).exists(), "missing {f}");
    }
    let j = json(&d.path().join("sample_report.json"));
    assert_eq!(j["schema_version"], 2);
    let f = &j["files"][0];
    assert_eq!(f["read_count"], 700);
    assert_eq!(f["total_bases"], 94_913);
    assert!(f["module_status"].as_object().unwrap().len() >= 8);
    let mqc = json(&d.path().join("sample_mqc.json"));
    assert_eq!(mqc["data"]["sample"]["total_sequences"], 700);
    let tsv = std::fs::read_to_string(d.path().join("sample_summary.tsv")).unwrap();
    assert_eq!(tsv.lines().count(), 2);
    let html = std::fs::read_to_string(d.path().join("sample_report.html")).unwrap();
    assert!(html.contains("id=\"bfq-data\""));
}

#[test]
fn stdin_input() {
    let d = tempfile::tempdir().unwrap();
    let mut child = Command::new(BIN)
        .args(["-", "--headless", "--no-html", "-o", d.path().to_str().unwrap()])
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&std::fs::read(SAMPLE).unwrap()).unwrap();
    assert!(child.wait().unwrap().success());
    let j = json(&d.path().join("stdin_report.json"));
    assert_eq!(j["files"][0]["read_count"], 700);
}

#[test]
fn trimmed_reads_to_stdout() {
    let out = run(&[
        SAMPLE,
        "--headless",
        "--no-html",
        "--no-json",
        "--trim",
        "--out1",
        "-",
        "-o",
        std::env::temp_dir().to_str().unwrap(),
    ]);
    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(text.starts_with('@'));
    assert!(text.lines().count().is_multiple_of(4) && text.lines().count() >= 4 * 600);
}

#[test]
fn batch_and_paired_runs() {
    let d = tempfile::tempdir().unwrap();
    let src = std::fs::read_to_string(SAMPLE).unwrap();
    for name in ["A_R1.fq", "A_R2.fq", "B_R1.fq", "B_R2.fq"] {
        std::fs::write(d.path().join(name), &src).unwrap();
    }
    let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
    let o = d.path().join("out");
    let out = Command::new(BIN)
        .args([p("A_R1.fq"), p("A_R2.fq"), p("B_R1.fq"), p("B_R2.fq")])
        .args(["--paired", "--headless", "-o", o.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    for f in ["A_report.html", "B_report.json", "batch_report.html", "batch_report.json"] {
        assert!(o.join(f).exists(), "missing {f}");
    }
    let a = json(&o.join("A_report.json"));
    assert_eq!(a["files"].as_array().unwrap().len(), 2);
    assert_eq!(a["files"][0]["pair"]["pairs"], 700);
    let batch = std::fs::read_to_string(o.join("batch_report.html")).unwrap();
    assert!(batch.contains("A_report.html") && batch.contains("B_report.html"));
}

#[test]
fn fail_on_sets_exit_code_2() {
    let d = tempfile::tempdir().unwrap();
    // The fixture fails the adapter-content module.
    let out =
        run(&[SAMPLE, "--headless", "--no-html", "--no-json", "-o", d.path().to_str().unwrap(), "--fail-on", "fail"]);
    assert_eq!(out.status.code(), Some(2));
    let out = run(&[SAMPLE, "--headless", "--no-html", "--no-json", "-o", d.path().to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(0));
}

#[test]
fn missing_input_is_an_error() {
    let out = run(&["/nonexistent/x.fq", "--headless"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("cannot open"));
}

#[test]
fn completions_and_version() {
    let out = run(&["--completions", "bash"]);
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("biofastq-a"));
    let out = run(&["--version"]);
    assert!(String::from_utf8_lossy(&out.stdout).contains(env!("CARGO_PKG_VERSION")));
}

#[test]
fn poly_g_without_value_keeps_the_input_file() {
    let d = tempfile::tempdir().unwrap();
    let out = run(&["--poly-g", SAMPLE, "--headless", "--no-html", "-o", d.path().to_str().unwrap()]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(d.path().join("sample_report.json").exists());
}

#[test]
fn read_modifying_options_need_the_right_input() {
    for (args, msg) in [
        (&["--correction"][..], "--correction needs paired-end input"),
        (&["--umi", "read2:8"][..], "--umi read2 needs paired-end input"),
        (&["--umi", "read1:0"][..], "UMI length must be between 1 and 100"),
        (&["--umi-prefix", "X"][..], "--umi"),
        (&["--merge"][..], "--merge needs paired-end input"),
        (&["--unpaired-out", "u.fq"][..], "--unpaired-out needs paired-end input"),
        (&["--merged-out", "m.fq"][..], "--merge"),
        (&["--trim", "--out1", "x.fq", "--failed-out", "x.fq"][..], "--out1 and --failed-out are the same file"),
        (&["--failed-out", SAMPLE][..], "would overwrite an input file"),
        (&[SAMPLE, "--failed-out", "f.fq"][..], "--failed-out can only be used with a single input"),
    ] {
        let out = run(&[&[SAMPLE, "--headless", "--no-html", "--no-json"][..], args].concat());
        assert!(!out.status.success(), "{args:?} should fail");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(msg),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn dedup_and_umi_write_processed_reads() {
    let d = tempfile::tempdir().unwrap();
    // Every record twice: the second copy is a duplicate.
    let text = std::fs::read_to_string(SAMPLE).unwrap();
    let input = d.path().join("twice.fastq");
    std::fs::write(&input, format!("{text}{text}")).unwrap();
    let o = d.path().to_str().unwrap();
    let out = run(&[input.to_str().unwrap(), "--headless", "--no-html", "-o", o, "--dedup", "--umi", "read1:6"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let f = &json(&d.path().join("twice_report.json"))["files"][0];
    assert_eq!(f["before_processing"]["reads"], 1400);
    let dups = f["filtering"]["reasons"]["duplicate"].as_u64().unwrap();
    assert!(dups >= 700, "every second copy is a duplicate: {dups}");
    assert_eq!(f["read_count"].as_u64().unwrap() + f["filtering"]["reads_filtered"].as_u64().unwrap(), 1400);
    assert_eq!(f["trimming"]["stats"]["umi_extracted"], f["read_count"]);
    let mut reads = String::new();
    use std::io::Read;
    flate2::read::MultiGzDecoder::new(std::fs::File::open(d.path().join("twice_trimmed.fastq.gz")).unwrap())
        .read_to_string(&mut reads)
        .unwrap();
    let first = reads.lines().next().unwrap();
    assert!(first.contains(":UMI_"), "UMI in the read name: {first}");
}

/// Two mates that overlap completely (the sample's reads and their reverse complements).
fn overlapping_mates(dir: &Path) -> (String, String) {
    let text = std::fs::read_to_string(SAMPLE).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let rc = |s: &str| -> String {
        let comp = |b| match b {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            _ => 'N',
        };
        s.chars().rev().map(comp).collect()
    };
    let mate2: String = lines
        .chunks(4)
        .map(|r| format!("{}\n{}\n+\n{}\n", r[0], rc(r[1]), r[3].chars().rev().collect::<String>()))
        .collect();
    let paths = ["s_R1.fastq", "s_R2.fastq"].map(|n| dir.join(n).to_str().unwrap().to_string());
    std::fs::write(&paths[0], text).unwrap();
    std::fs::write(&paths[1], mate2).unwrap();
    let [a, b] = paths;
    (a, b)
}

#[test]
fn merge_writes_a_default_file_and_reports_it() {
    let d = tempfile::tempdir().unwrap();
    let (a, b) = overlapping_mates(d.path());
    let o = d.path().to_str().unwrap();
    // --paired takes any number of pairs, so output names have to be automatic.
    let out = run(&["--paired", &a, &b, "--merge", "--tsv", "--multiqc", "--headless", "-o", o]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(d.path().join("s_merged.fastq.gz").exists());
    let report = json(&d.path().join("s_report.json"));
    let f = &report["files"][0];
    let merged = f["pair"]["merged"]["pairs"].as_u64().unwrap();
    assert!(merged > 600, "{merged}");
    assert_eq!(f["extra_outputs"][0]["kind"], "merged");
    assert_eq!(f["extra_outputs"][0]["reads"], merged);
    let tsv = std::fs::read_to_string(d.path().join("s_summary.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = tsv.lines().map(|l| l.split('\t').collect()).collect();
    let col = rows[0].iter().position(|c| *c == "merged_percent").unwrap();
    let pct = f["pair"]["merged"]["percent_of_passing_pairs"].as_f64().unwrap();
    assert!((rows[1][col].parse::<f64>().unwrap() - pct).abs() < 0.01);
    let html = std::fs::read_to_string(d.path().join("s_report.html")).unwrap();
    assert!(html.contains("Merged pairs") && html.contains("s_merged.fastq.gz"));
}

#[test]
fn merged_reads_to_stdout_are_not_mixed_with_the_summary() {
    let d = tempfile::tempdir().unwrap();
    let (a, b) = overlapping_mates(d.path());
    let o = d.path().to_str().unwrap();
    let out = run(&[&a, "--in2", &b, "--merge", "--merged-out", "-", "--headless", "--no-html", "-o", o]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let text = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert!(!lines.is_empty() && lines.len().is_multiple_of(4));
    for r in lines.chunks(4) {
        assert!(r[0].starts_with('@') && r[2] == "+" && r[1].len() == r[3].len(), "{r:?}");
    }
}
