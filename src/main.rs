mod cli;
mod tui;

use std::io::{stderr, stdout, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

use clap::{CommandFactory, Parser};
use crossterm::event::{self, Event, KeyCode, KeyModifiers};
use crossterm::execute;
use crossterm::terminal::{disable_raw_mode, LeaveAlternateScreen};

use biofastq_a::engine::{run_pair, run_single, LogFn, Monitor};
use biofastq_a::report::{self, html::BatchEntry, ReportMeta};
use biofastq_a::types::{
    format_bases, format_number, FileStats, LogLevel, ProcessConfig, ProcessingStatus, QcStatus, SharedState,
};

use cli::{Cli, FailOn};

/// One unit of work: a single-end file or a read pair.
#[derive(Clone, Debug)]
enum Job {
    Single(String),
    Pair(String, String),
}

impl Job {
    fn label(&self) -> String {
        match self {
            Job::Single(p) => display_name(p),
            Job::Pair(a, b) => format!("{} + {}", display_name(a), display_name(b)),
        }
    }
}

struct JobResult {
    job: Job,
    outcome: Result<Vec<FileStats>, String>,
}

fn display_name(p: &str) -> String {
    if p == "-" {
        return "stdin".into();
    }
    Path::new(p).file_name().and_then(|n| n.to_str()).unwrap_or(p).to_string()
}

fn fail(msg: impl std::fmt::Display) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(1);
}

fn command_line() -> String {
    std::env::args()
        .map(
            |a| {
                if a.contains([' ', '\'', '"']) || a.is_empty() {
                    format!("'{}'", a.replace('\'', "'\\''"))
                } else {
                    a
                }
            },
        )
        .collect::<Vec<_>>()
        .join(" ")
}

fn build_jobs(cli: &Cli) -> Vec<Job> {
    if let Some(r2) = &cli.in2 {
        if cli.inputs.len() != 1 {
            fail("--in2 needs exactly one R1 input file");
        }
        return vec![Job::Pair(cli.inputs[0].clone(), r2.clone())];
    }
    if cli.paired {
        return match cli::pair_inputs(&cli.inputs) {
            Ok(p) => p.into_iter().map(|(a, b)| Job::Pair(a, b)).collect(),
            Err(e) => fail(e),
        };
    }
    cli.inputs.iter().cloned().map(Job::Single).collect()
}

fn validate_inputs(jobs: &[Job], cfg: &ProcessConfig) {
    let mut stdin_uses = 0;
    let paths: Vec<&String> = jobs
        .iter()
        .flat_map(|j| match j {
            Job::Single(p) => vec![p],
            Job::Pair(a, b) => vec![a, b],
        })
        .collect();
    for p in &paths {
        if p.as_str() == "-" {
            stdin_uses += 1;
            continue;
        }
        match std::fs::metadata(p) {
            Ok(m) if m.is_file() || m.file_type().is_fifo_like() => {}
            Ok(_) => fail(format!("'{p}' is not a regular file")),
            Err(e) => fail(format!("cannot open '{p}': {e}")),
        }
    }
    if stdin_uses > 1 {
        fail("stdin ('-') can only be used once");
    }
    let outputs = cfg.explicit_outputs();
    if let (true, Some((opt, _))) = (jobs.len() > 1, outputs.first()) {
        fail(format!("{opt} can only be used with a single input (or one read pair)"));
    }
    if cfg.out2.is_some() && !matches!(jobs.first(), Some(Job::Pair(..))) {
        fail("--out2 needs paired-end input (--in2 or --paired)");
    }
    for (i, (opt, o)) in outputs.iter().enumerate() {
        if paths.iter().any(|p| same_file(p, o)) {
            fail(format!("output '{o}' would overwrite an input file"));
        }
        if let Some((other, _)) = outputs[..i].iter().find(|(_, p)| same_file(p, o)) {
            fail(format!("{other} and {opt} are the same file '{o}'"));
        }
    }
}

trait FifoLike {
    fn is_fifo_like(&self) -> bool;
}
impl FifoLike for std::fs::FileType {
    #[cfg(unix)]
    fn is_fifo_like(&self) -> bool {
        use std::os::unix::fs::FileTypeExt;
        self.is_fifo() || self.is_char_device()
    }
    #[cfg(not(unix))]
    fn is_fifo_like(&self) -> bool {
        false
    }
}

fn same_file(a: &str, b: &str) -> bool {
    match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(x), Ok(y)) => x == y,
        _ => a == b,
    }
}

/// Run every job on the calling thread, publishing progress into `state`.
fn run_jobs(jobs: Vec<Job>, cfg: ProcessConfig, state: Arc<Mutex<SharedState>>, mon: Monitor) -> Vec<JobResult> {
    let mut results = Vec::with_capacity(jobs.len());
    for (i, job) in jobs.into_iter().enumerate() {
        if mon.cancelled() {
            break;
        }
        {
            let mut s = state.lock().unwrap();
            s.current_file_idx = i;
            s.current = None;
        }
        mon.log(LogLevel::Info, format!("Processing {}", job.label()));
        let t0 = Instant::now();
        let outcome = match &job {
            Job::Single(p) => run_single(p, &cfg, &mon).map(|f| vec![f]),
            Job::Pair(a, b) => run_pair(a, b, &cfg, &mon).map(|(x, y)| vec![x, y]),
        }
        .map_err(|e| e.to_string());
        match &outcome {
            Ok(files) => {
                let reads: u64 = files.iter().map(|f| f.read_count).sum();
                mon.log(
                    LogLevel::Success,
                    format!("{}: {} reads in {:.1}s", job.label(), format_number(reads), t0.elapsed().as_secs_f64()),
                );
                let mut s = state.lock().unwrap();
                s.current = None;
                s.completed_files.extend(files.iter().cloned());
            }
            Err(e) if mon.cancelled() => {
                let _ = e;
                mon.log(LogLevel::Warning, "Cancelled".to_string());
            }
            Err(e) => mon.log(LogLevel::Error, format!("{}: {e}", job.label())),
        }
        results.push(JobResult { job, outcome });
    }
    let mut s = state.lock().unwrap();
    s.status = if mon.cancelled() {
        ProcessingStatus::Error("cancelled".into())
    } else if results.iter().all(|r| r.outcome.is_err()) && !results.is_empty() {
        ProcessingStatus::Error("all inputs failed".into())
    } else {
        ProcessingStatus::Completed
    };
    results
}

/// Live single-line progress on stderr for headless runs in a terminal.
fn progress_loop(state: Arc<Mutex<SharedState>>, done: Arc<std::sync::atomic::AtomicBool>, total_jobs: usize) {
    let mut err = stderr();
    let start = Instant::now();
    while !done.load(Ordering::Relaxed) {
        thread::sleep(Duration::from_millis(200));
        let (line, has) = {
            let s = state.lock().unwrap();
            match &s.current {
                Some(f) => {
                    let pct = if f.file_size > 0 {
                        format!("{:5.1}%", f.bytes_processed as f64 / f.file_size as f64 * 100.0)
                    } else {
                        "  …  ".into()
                    };
                    let secs = start.elapsed().as_secs_f64().max(0.001);
                    let done_reads: u64 =
                        s.completed_files.iter().map(|c| c.input_reads()).sum::<u64>() + f.input_reads();
                    (
                        format!(
                            "[{}/{}] {} {pct}  {} reads  {:.2} M reads/s",
                            s.current_file_idx + 1,
                            total_jobs,
                            f.file_name(),
                            format_number(f.input_reads()),
                            done_reads as f64 / secs / 1e6
                        ),
                        true,
                    )
                }
                None => (String::new(), false),
            }
        };
        if has {
            let _ = write!(err, "\r\x1b[2K{line}");
            let _ = err.flush();
        }
    }
    let _ = write!(err, "\r\x1b[2K");
    let _ = err.flush();
}

fn run_tui(state: &Arc<Mutex<SharedState>>, mon: &Monitor) -> bool {
    let mut terminal = match tui::setup_terminal() {
        Ok(t) => t,
        Err(e) => {
            eprintln!("warning: could not initialise the terminal UI ({e}); continuing headless");
            return false;
        }
    };
    let tick = Duration::from_millis(80);
    loop {
        let snap = state.lock().unwrap().clone();
        let _ = terminal.draw(|f| tui::render(f, &snap));
        if event::poll(tick).unwrap_or(false) {
            if let Ok(Event::Key(key)) = event::read() {
                let ctrl_c = key.code == KeyCode::Char('c') && key.modifiers.contains(KeyModifiers::CONTROL);
                if key.code == KeyCode::Char('q') || key.code == KeyCode::Esc || ctrl_c {
                    mon.cancel.store(true, Ordering::Relaxed);
                    break;
                }
            }
        }
        if !matches!(snap.status, ProcessingStatus::Running) {
            thread::sleep(Duration::from_millis(500));
            break;
        }
    }
    tui::restore_terminal(&mut terminal);
    true
}

fn status_word(s: Option<QcStatus>) -> String {
    match s {
        Some(QcStatus::Pass) => "\x1b[32mPASS\x1b[0m".into(),
        Some(QcStatus::Warn) => "\x1b[33mWARN\x1b[0m".into(),
        Some(QcStatus::Fail) => "\x1b[31mFAIL\x1b[0m".into(),
        None => "—".into(),
    }
}

fn print_file_summary(f: &FileStats, color: bool) {
    let (n50, n90) = f.compute_n50_n90();
    let st = if color {
        status_word(f.worst_status())
    } else {
        report::html::esc(f.worst_status().map(|s| s.label()).unwrap_or("—"))
    };
    let mate = f.mate.map(|m| format!(" (R{m})")).unwrap_or_default();
    println!("  {}{mate}  [{}]  {st}", f.file_name(), f.input_format);
    let mut rows: Vec<(&str, String)> = vec![
        ("Reads", format_number(f.read_count)),
        ("Bases", format_bases(f.total_bases)),
        (
            "Length",
            format!(
                "mean {:.1} · min {} · max {} · N50 {} · N90 {}",
                f.avg_length(),
                f.effective_min_length(),
                f.max_length,
                n50,
                n90
            ),
        ),
        ("GC", format!("{:.2}%", f.gc_content())),
    ];
    if f.has_quality() {
        rows.push((
            "Quality",
            format!(
                "mean Q{:.1} · error-weighted Q{:.1} · ≥Q20 {:.1}% · ≥Q30 {:.1}% (bases)",
                f.avg_quality(),
                f.error_weighted_quality().unwrap_or(0.0),
                f.q20_pct(),
                f.q30_pct()
            ),
        ));
    }
    if !f.adapter_names.is_empty() {
        rows.push((
            "Adapters",
            format!("{:.2}% of reads · max curve {:.2}%", f.adapter_pct(), f.max_adapter_content()),
        ));
    }
    if !f.dup_method.is_empty() {
        rows.push(("Duplication", format!("{:.1}% ({})", f.dup_rate_pct, f.dup_method)));
    }
    if let Some(b) = &f.before_trim {
        rows.push((
            "Processing",
            format!(
                "{} → {} reads ({:.2}% filtered) · {} → {} · {} reads trimmed",
                format_number(b.read_count),
                format_number(f.read_count),
                f.filtered_pct(),
                format_bases(b.total_bases),
                format_bases(f.total_bases),
                format_number(f.trim.reads_trimmed)
            ),
        ));
        let reasons: Vec<String> = f
            .filter
            .rows()
            .into_iter()
            .filter(|r| r.1 > 0)
            .map(|(n, c)| format!("{n}: {}", format_number(c)))
            .collect();
        if !reasons.is_empty() {
            rows.push(("Filtered", reasons.join(" · ")));
        }
        if f.trim.bases_corrected > 0 {
            rows.push((
                "Corrected",
                format!(
                    "{} bases in {} reads (R1/R2 overlap)",
                    format_number(f.trim.bases_corrected),
                    format_number(f.trim.reads_corrected)
                ),
            ));
        }
        if f.trim.umi_extracted > 0 {
            rows.push(("UMI", format!("{} reads tagged in the read name", format_number(f.trim.umi_extracted))));
        }
    }
    if let (Some(p), Some(1)) = (&f.pair, f.mate) {
        let ins = p
            .insert_summary()
            .map(|(m, med, _)| format!(" · insert mean {m:.0} / median {med} bp"))
            .unwrap_or_default();
        rows.push(("Pairs", format!("{} · {:.1}% overlapping{ins}", format_number(p.pairs), p.overlap_pct())));
        if let (Some(m), Some(pct)) = (&p.merged, p.merged_pct()) {
            rows.push((
                "Merged",
                format!(
                    "{} pairs ({pct:.1}% of passing pairs) · mean length {:.1} bp",
                    format_number(m.pairs),
                    m.mean_length()
                ),
            ));
        }
    }
    if f.malformed_records > 0 {
        rows.push(("Malformed", format!("{} records skipped", format_number(f.malformed_records))));
    }
    if let Some(o) = &f.trim_output_path {
        rows.push(("Output", o.clone()));
    }
    // The same files for both mates: listed once.
    for o in f.extra_outputs.iter().filter(|_| f.mate != Some(2)) {
        rows.push(("", format!("{} ({} {} reads)", o.path, format_number(o.reads), o.kind)));
    }
    for (k, v) in rows {
        println!("    {k:<12} {v}");
    }
    let flagged: Vec<String> = f
        .module_status
        .iter()
        .filter(|(_, s)| *s != QcStatus::Pass)
        .map(|(n, s)| format!("{n} ({})", s.label().to_lowercase()))
        .collect();
    if !flagged.is_empty() {
        println!("    {:<12} {}", "Flags", flagged.join(", "));
    }
    let sugg = report::suggest_parameters(f);
    if !sugg.is_empty() && f.before_trim.is_none() {
        println!("    Suggested:");
        for s in sugg {
            println!("      {:<34} {}", s.option, s.reason);
        }
    }
    println!();
}

fn write_out(path: PathBuf, content: &str, written: &mut Vec<(String, String)>, kind: &str) {
    match std::fs::write(&path, content) {
        Ok(()) => written.push((kind.to_string(), path.display().to_string())),
        Err(e) => eprintln!("warning: could not write {}: {e}", path.display()),
    }
}

fn main() {
    let cli = Cli::parse_from(cli::normalize_args(std::env::args()));
    if let Some(shell) = cli.completions {
        clap_complete::generate(shell, &mut Cli::command(), "biofastq-a", &mut stdout());
        return;
    }
    let cfg = cli.process_config().unwrap_or_else(|e| fail(e));
    let jobs = build_jobs(&cli);
    validate_inputs(&jobs, &cfg);
    if let Err(e) = std::fs::create_dir_all(&cli.output_dir) {
        fail(format!("cannot create output directory '{}': {e}", cli.output_dir));
    }
    if let Some(n) = cli.threads {
        if let Err(e) = rayon::ThreadPoolBuilder::new().num_threads(n as usize).build_global() {
            eprintln!("warning: could not set thread count: {e}");
        }
    }

    let quiet = cli.quiet;
    let reads_to_stdout = cfg.explicit_outputs().iter().any(|(_, p)| *p == "-");
    let use_tui = !cli.headless
        && !quiet
        && stdout().is_terminal()
        && !jobs.iter().any(|j| matches!(j, Job::Single(p) if p == "-"))
        && !reads_to_stdout;
    let state = Arc::new(Mutex::new(SharedState::new(jobs.len())));
    let on_log: LogFn = if use_tui {
        Arc::new(|_, _| {})
    } else {
        Arc::new(move |level, msg: &str| match level {
            LogLevel::Error => eprintln!("\r\x1b[2Kerror: {msg}"),
            LogLevel::Warning if !quiet => eprintln!("\r\x1b[2Kwarning: {msg}"),
            _ => {}
        })
    };
    let mon = Monitor { shared: Some(state.clone()), on_log: Some(on_log), cancel: Default::default() };

    // Always restore the terminal, even on panic.
    let default_hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let _ = disable_raw_mode();
        let _ = execute!(stdout(), LeaveAlternateScreen);
        default_hook(info);
    }));

    let started = Instant::now();
    let worker = {
        let (state, mon, cfg, jobs) = (state.clone(), mon.clone(), cfg.clone(), jobs.clone());
        thread::spawn(move || run_jobs(jobs, cfg, state, mon))
    };
    let done = Arc::new(std::sync::atomic::AtomicBool::new(false));
    let progress = (!use_tui && !quiet && stderr().is_terminal()).then(|| {
        let (s, d, n) = (state.clone(), done.clone(), jobs.len());
        thread::spawn(move || progress_loop(s, d, n))
    });
    if use_tui {
        run_tui(&state, &mon);
    }
    let results = worker.join().unwrap_or_else(|_| fail("worker thread panicked"));
    done.store(true, Ordering::Relaxed);
    if let Some(p) = progress {
        let _ = p.join();
    }
    let elapsed = started.elapsed().as_secs_f64();
    if mon.cancelled() {
        eprintln!("Interrupted — no reports written.");
        std::process::exit(130);
    }

    let meta = ReportMeta {
        generated: chrono::Local::now().format("%Y-%m-%d %H:%M:%S").to_string(),
        elapsed_secs: elapsed,
        command: Some(command_line()),
    };
    let ok: Vec<(&Job, &Vec<FileStats>)> =
        results.iter().filter_map(|r| r.outcome.as_ref().ok().map(|f| (&r.job, f))).collect();
    let failed: Vec<(&Job, &String)> =
        results.iter().filter_map(|r| r.outcome.as_ref().err().map(|e| (&r.job, e))).collect();
    let all: Vec<&FileStats> = ok.iter().flat_map(|(_, f)| f.iter()).collect();
    let out_dir = Path::new(&cli.output_dir);
    let mut written: Vec<(String, String)> = Vec::new();

    // Per-sample reports.
    let mut entries: Vec<BatchEntry> = Vec::new();
    let mut used_stems = std::collections::HashSet::new();
    for (_, files) in &ok {
        let refs: Vec<&FileStats> = files.iter().collect();
        let mut stem = report::report_stem(&refs);
        let mut k = 2;
        while !used_stems.insert(stem.clone()) {
            stem = format!("{}_{k}", report::report_stem(&refs));
            k += 1;
        }
        let html_name = format!("{stem}_report.html");
        if !cli.no_html {
            write_out(out_dir.join(&html_name), &report::render_html(&refs, &meta), &mut written, "HTML report");
        }
        if !cli.no_json {
            write_out(
                out_dir.join(format!("{stem}_report.json")),
                &report::render_json(&refs, &meta),
                &mut written,
                "JSON report",
            );
        }
        entries.push(BatchEntry { files: refs, href: (!cli.no_html).then_some(html_name) });
    }
    let run_stem = if entries.len() == 1 { report::report_stem(&entries[0].files) } else { "batch".to_string() };
    if entries.len() > 1 {
        if !cli.no_html {
            write_out(
                out_dir.join("batch_report.html"),
                &report::render_batch_html(&entries, &meta),
                &mut written,
                "Batch report",
            );
        }
        if !cli.no_json {
            write_out(out_dir.join("batch_report.json"), &report::render_json(&all, &meta), &mut written, "Batch JSON");
        }
    }
    if cli.compare {
        if all.len() < 2 {
            eprintln!("warning: --compare needs at least two inputs; skipped");
        } else {
            write_out(out_dir.join("comparison.html"), &report::render_html(&all, &meta), &mut written, "Comparison");
        }
    }
    if cli.multiqc && !all.is_empty() {
        write_out(
            out_dir.join(format!("{run_stem}_mqc.json")),
            &report::render_multiqc(&all),
            &mut written,
            "MultiQC data",
        );
    }
    if cli.tsv && !all.is_empty() {
        write_out(
            out_dir.join(format!("{run_stem}_summary.tsv")),
            &report::render_tsv(&all),
            &mut written,
            "TSV summary",
        );
    }

    // Terminal summary (on stderr when processed reads go to stdout).
    if !quiet && !reads_to_stdout {
        let color = stdout().is_terminal();
        println!();
        for f in &all {
            print_file_summary(f, color);
        }
        for (kind, path) in &written {
            println!("  {kind:<14} {path}");
        }
        let reads: u64 = all.iter().map(|f| f.input_reads()).sum();
        let bytes: u64 = all.iter().map(|f| f.file_size).sum();
        println!(
            "\n  Finished in {} · {:.2} M reads/s{}",
            if elapsed < 1.0 { format!("{:.0} ms", elapsed * 1000.0) } else { format!("{elapsed:.2} s") },
            reads as f64 / elapsed.max(1e-9) / 1e6,
            if bytes > 0 {
                format!(" · {:.0} MB/s", bytes as f64 / 1_048_576.0 / elapsed.max(1e-9))
            } else {
                String::new()
            }
        );
    }

    for (job, e) in &failed {
        eprintln!("error: {}: {e}", job.label());
    }
    if !failed.is_empty() {
        std::process::exit(1);
    }
    if let Some(level) = cli.fail_on {
        let threshold = match level {
            FailOn::Warn => QcStatus::Warn,
            FailOn::Fail => QcStatus::Fail,
        };
        let hits: Vec<String> = all
            .iter()
            .flat_map(|f| {
                f.module_status
                    .iter()
                    .filter(|(_, s)| *s >= threshold)
                    .map(move |(n, s)| format!("{}: {n} ({})", f.file_name(), s.label()))
            })
            .collect();
        if !hits.is_empty() {
            if !quiet {
                eprintln!(
                    "QC gate (--fail-on {}): {} module(s) flagged",
                    if threshold == QcStatus::Warn { "warn" } else { "fail" },
                    hits.len()
                );
                for h in hits.iter().take(20) {
                    eprintln!("  {h}");
                }
            }
            std::process::exit(2);
        }
    }
}
