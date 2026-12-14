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
