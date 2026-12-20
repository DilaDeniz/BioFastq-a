//! Native parallel driver (feature `native`).
//!
//! ```text
//!  reader thread ──batches──▶ driver ──chunks──▶ rayon workers (analyse + gzip)
//!                                  ◀──results (in order)──┘
//!                             absorb + write output in input order
//! ```
//!
//! A dedicated reader thread parses batches (zero-copy for plain FASTQ) while
//! the driver splits the previous batch into chunks that are analysed in
//! parallel by [`Analyzer::process_chunk`]. Results are merged **in input
//! order**, so output files keep the input record order and every statistic is
//! deterministic regardless of the thread count.

pub mod output;
pub mod source;

use std::io;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crossbeam_channel::bounded;
use rayon::prelude::*;

use crate::core::analyzer::{Analyzer, ChunkResult, FileAccumulator, PairAccum, PairChunkResult};
use crate::core::dedup::Deduper;
use crate::core::detect_long_read;
use crate::core::fastq::{detect_phred_offset, RecordSpan};
use crate::core::qc::{finish_file, finish_pair, snapshot, FinishInfo};
use crate::types::{file_stem, FileStats, LogLevel, PhredMode, ProcessConfig, SharedState};

use output::{encode, OutputSink};
use source::{convert_phred64, Batch, BatchLimits, Format, Source};

/// Callback receiving log messages.
pub type LogFn = Arc<dyn Fn(LogLevel, &str) + Send + Sync>;

/// Optional observers for a run: live progress for the terminal UI, log
/// messages, and cooperative cancellation.
#[derive(Clone, Default)]
pub struct Monitor {
    pub shared: Option<Arc<Mutex<SharedState>>>,
    pub on_log: Option<LogFn>,
    pub cancel: Arc<AtomicBool>,
}

impl Monitor {
    pub fn log(&self, level: LogLevel, msg: impl Into<String>) {
        let msg = msg.into();
        if let Some(cb) = &self.on_log {
            cb(level, &msg);
        }
        if let Some(s) = &self.shared {
            if let Ok(mut s) = s.lock() {
                s.log(level, msg);
            }
        }
    }

    pub fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }

    fn publish(&self, f: FileStats) {
        if let Some(s) = &self.shared {
            if let Ok(mut s) = s.lock() {
                s.current = Some(f);
            }
        }
    }

    fn wants_snapshots(&self) -> bool {
        self.shared.is_some()
    }
}

const SNAPSHOT_EVERY: Duration = Duration::from_millis(250);
/// Minimum records per parallel chunk.
const MIN_CHUNK: usize = 256;

fn interrupted() -> io::Error {
    io::Error::new(io::ErrorKind::Interrupted, "cancelled")
}

/// Default path for processed reads: `<output_dir>/<stem>_trimmed.<fastq|fasta>.gz`.
pub fn default_output_path(cfg: &ProcessConfig, input: &str, fasta: bool) -> String {
    let ext = if fasta { "fasta" } else { "fastq" };
    let p = std::path::Path::new(&cfg.output_dir).join(format!("{}_trimmed.{ext}.gz", file_stem(input)));
    p.to_string_lossy().into_owned()
}

/// Analyse one single-end file with default observers.
pub fn analyze_file(path: &str, cfg: &ProcessConfig) -> io::Result<FileStats> {
    run_single(path, cfg, &Monitor::default())
}

/// Analyse a paired-end file pair with default observers. Returns (R1, R2).
pub fn analyze_pair(r1: &str, r2: &str, cfg: &ProcessConfig) -> io::Result<(FileStats, FileStats)> {
    run_pair(r1, r2, cfg, &Monitor::default())
}

/// Decide the Phred offset from the first batch and convert it if needed.
fn resolve_phred(cfg: &ProcessConfig, src: &mut Source, first: &mut Option<Batch>, mon: &Monitor) -> u8 {
    let Some(b) = first.as_mut() else { return 33 };
    if src.format == Format::Fasta {
        return 33;
    }
    let offset = match cfg.phred {
        PhredMode::Fixed(o) => o,
        PhredMode::Auto => {
            let data = b.data.bytes();
            detect_phred_offset(
                b.spans.iter().filter(|s| !s.is_malformed()).take(10_000).filter_map(|s| s.get(data).qual),
            )
        }
    };
    if offset == 64 {
        if cfg.phred == PhredMode::Auto {
            mon.log(LogLevel::Warning, format!("{}: Phred+64 qualities detected; converting to Phred+33", src.path));
        }
        src.set_phred64(true);
        let data = std::mem::replace(&mut b.data, source::BatchData::Owned(Vec::new()));
        b.data = convert_phred64(data, &mut b.spans);
    }
    offset
}

fn detect_long(cfg: &ProcessConfig, first: &Option<Batch>) -> bool {
    cfg.is_long_read
        || first.as_ref().is_some_and(|b| {
            let data = b.data.bytes();
            detect_long_read(b.spans.iter().filter(|s| !s.is_malformed()).map(|s| s.get(data)))
        })
}

fn log_batch_errors(mon: &Monitor, path: &str, b: &Batch, logged: &mut usize) {
    for e in &b.errors {
        if *logged < 20 {
            mon.log(LogLevel::Warning, format!("{path}: skipped {e}"));
        }
        *logged += 1;
    }
}

fn chunk_plan(n: usize) -> usize {
    let threads = rayon::current_num_threads().max(1);
    let chunks = (threads * 4).min(n.div_ceil(MIN_CHUNK)).max(1);
    n.div_ceil(chunks).max(1)
}

/// Single-end analysis (and optional processing) of one file.
pub fn run_single(path: &str, cfg: &ProcessConfig, mon: &Monitor) -> io::Result<FileStats> {
    let t0 = Instant::now();
    let an = Analyzer::new(cfg.clone());
    let mut src = Source::open(path, cfg.strict, false, cfg.max_reads)?;
    let limits = BatchLimits::default();
    let mut first = src.next_batch(limits)?;
    let phred = resolve_phred(cfg, &mut src, &mut first, mon);
    let long_read = detect_long(cfg, &first);
    if long_read && !cfg.is_long_read {
        mon.log(LogLevel::Info, format!("{path}: long reads detected; enabling long-read mode"));
    }
    let first_id = first
        .as_ref()
        .and_then(|b| b.spans.iter().find(|s| !s.is_malformed()).map(|s| s.get(b.data.bytes()).id.to_vec()))
        .unwrap_or_default();
    let fasta = src.format == Format::Fasta;
    let out_path = cfg.trim_output.then(|| cfg.out1.clone().unwrap_or_else(|| default_output_path(cfg, path, fasta)));
    let sink = out_path.as_deref().map(|p| OutputSink::create(p, cfg.compression_level)).transpose()?;
    let (gzip, level) = sink.as_ref().map(|s| (s.gzip(), s.level())).unwrap_or((false, 0));
    let write = sink.is_some();

    let mut info = FinishInfo {
        path: path.to_string(),
        file_size: src.file_size,
        input_format: src.format_label(),
        phred_offset: phred,
        first_id,
        long_read,
        malformed: 0,
        mate: None,
        trim_output_path: out_path.clone(),
        processing_secs: 0.0,
    };

    let acc = FileAccumulator::new(&an);
    let params = Mutex::new(acc.params());
    let mut dedup = (an.processing && cfg.dedup).then(Deduper::new);
    let mut index = 0u64;
    let mut logged = 0usize;

    // Driver: mark duplicates, analyse and compress chunks in parallel.
    let mut process = |batch: Batch| -> SingleMsg {
        log_batch_errors(mon, path, &batch, &mut logged);
        let data = batch.data.bytes();
        let size = chunk_plan(batch.spans.len());
        // Duplicates are marked in input order (keys hashed in parallel), so the
        // first copy is the one kept whatever the thread count.
        let dups: Vec<bool> = match dedup.as_mut() {
            Some(d) => {
                let keys: Vec<u64> = batch.spans.par_iter().map(|s| an.dedup_key(&s.get(data))).collect();
                d.mark(keys.into_iter().map(Some))
            }
            None => vec![false; batch.spans.len()],
        };
        let p = *params.lock().unwrap_or_else(|e| e.into_inner());
        let jobs: Vec<_> = batch
            .spans
            .chunks(size)
            .zip(dups.chunks(size))
            .enumerate()
            .map(|(i, (c, d))| (p.ctx(index + (i * size) as u64, long_read, write), c, d))
            .collect();
        let results: Vec<(ChunkResult, Vec<u8>)> = jobs
            .into_par_iter()
            .map(|(ctx, spans, dups)| {
                let mut r = an.process_chunk_marked(ctx, spans.iter().map(|s| s.get(data)).zip(dups.iter().copied()));
                let out = encode(std::mem::take(&mut r.out), gzip, level);
                (r, out)
            })
            .collect();
        index += batch.spans.len() as u64;
        SingleMsg { results, malformed: batch.malformed, progress: batch.progress_bytes }
    };

    let (tx, rx) = bounded::<io::Result<Batch>>(2);
    let (mtx, mrx) = bounded::<SingleMsg>(2);
    let (acc, sink, progress) =
        std::thread::scope(|scope| -> io::Result<(FileAccumulator, Option<OutputSink>, u64)> {
            scope.spawn(move || loop {
                if mon.cancelled() {
                    break;
                }
                match src.next_batch(limits) {
                    Ok(Some(b)) => {
                        if tx.send(Ok(b)).is_err() {
                            break;
                        }
                    }
                    Ok(None) => break,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        break;
                    }
                }
            });
            // Merger: absorbs results in input order and writes the output while
            // the driver already processes the next batch.
            let (params, info, an) = (&params, &info, &an);
            let merger = scope.spawn(move || -> io::Result<(FileAccumulator, Option<OutputSink>, u64)> {
                let (mut acc, mut sink, mut progress) = (acc, sink, 0u64);
                let mut last_snap = Instant::now() - SNAPSHOT_EVERY;
                for msg in mrx {
                    acc.malformed += msg.malformed;
                    for (r, out) in msg.results {
                        acc.absorb(r);
                        if let Some(s) = sink.as_mut() {
                            s.write(&out)?;
                        }
                    }
                    *params.lock().unwrap_or_else(|e| e.into_inner()) = acc.params();
                    progress = msg.progress;
                    if mon.wants_snapshots() && last_snap.elapsed() >= SNAPSHOT_EVERY {
                        last_snap = Instant::now();
                        mon.publish(snapshot(&acc, &an.adapters, info, progress));
                    }
                }
                Ok((acc, sink, progress))
            });
            let driven = (|| -> io::Result<()> {
                if let Some(b) = first.take() {
                    if mtx.send(process(b)).is_err() {
                        return Ok(());
                    }
                }
                for b in rx {
                    if mon.cancelled() {
                        return Err(interrupted());
                    }
                    if mtx.send(process(b?)).is_err() {
                        break;
                    }
                }
                Ok(())
            })();
            drop(mtx);
            let merged = merger.join().unwrap_or_else(|p| std::panic::resume_unwind(p));
            driven?;
            merged
        })?;
    if mon.cancelled() {
        return Err(interrupted());
    }
    if let Some(s) = sink {
        s.finish()?;
    }
    info.malformed = acc.malformed;
    info.processing_secs = t0.elapsed().as_secs_f64();
    if acc.malformed > 0 {
        mon.log(LogLevel::Warning, format!("{path}: {} malformed record(s) skipped", acc.malformed));
    }
    let mut stats = finish_file(acc, &an.adapters, info);
    if stats.file_size == 0 {
        stats.bytes_processed = progress;
    }
    Ok(stats)
}

/// Results of one single-end batch, in input order.
struct SingleMsg {
    results: Vec<(ChunkResult, Vec<u8>)>,
    malformed: u64,
    progress: u64,
}

/// One paired chunk: its result, the R1 and R2 output, and the R1 and R2 bytes read.
type PairPart = (PairChunkResult, Vec<u8>, Vec<u8>, u64, u64);

/// Results of one paired-end segment, in input order.
struct PairMsg {
    results: Vec<PairPart>,
    progress: u64,
}

/// A run of aligned records from the R1 and R2 batch queues.
struct PairSegment {
    a: Arc<Batch>,
    ar: Range<usize>,
    b: Arc<Batch>,
    br: Range<usize>,
}

/// Paired-end analysis. Mates are read in lock-step; a pair is kept only if
/// both mates pass every filter. Returns per-mate statistics, each carrying the
/// shared [`crate::types::PairStats`].
pub fn run_pair(
    r1_path: &str,
    r2_path: &str,
    cfg: &ProcessConfig,
    mon: &Monitor,
) -> io::Result<(FileStats, FileStats)> {
    let t0 = Instant::now();
    let an = Analyzer::new(cfg.clone());
    let mut s1 = Source::open(r1_path, cfg.strict, true, cfg.max_reads)?;
    let mut s2 = Source::open(r2_path, cfg.strict, true, None)?;
    let limits = BatchLimits::default();
    let mut f1 = s1.next_batch(limits)?;
    let mut f2 = s2.next_batch(limits)?;
    let phred1 = resolve_phred(cfg, &mut s1, &mut f1, mon);
    let phred2 = resolve_phred(cfg, &mut s2, &mut f2, mon);
    let long_read = detect_long(cfg, &f1);
    let first_id = |b: &Option<Batch>| {
        b.as_ref()
            .and_then(|b| b.spans.iter().find(|s| !s.is_malformed()).map(|s| s.get(b.data.bytes()).id.to_vec()))
            .unwrap_or_default()
    };
    let fasta = s1.format == Format::Fasta;
    let (out1, out2) = if cfg.trim_output {
        (
            Some(cfg.out1.clone().unwrap_or_else(|| default_output_path(cfg, r1_path, fasta))),
            Some(cfg.out2.clone().unwrap_or_else(|| default_output_path(cfg, r2_path, fasta))),
        )
    } else {
        (None, None)
    };
    if out1.is_some() && out1 == out2 {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "R1 and R2 output paths are identical"));
    }
    let sink1 = out1.as_deref().map(|p| OutputSink::create(p, cfg.compression_level)).transpose()?;
    let sink2 = out2.as_deref().map(|p| OutputSink::create(p, cfg.compression_level)).transpose()?;
    let (gzip1, level) = sink1.as_ref().map(|s| (s.gzip(), s.level())).unwrap_or((false, 0));
    let gzip2 = sink2.as_ref().is_some_and(|s| s.gzip());
    let write = sink1.is_some();

    let mk_info = |path: &str, src: &Source, phred: u8, id: Vec<u8>, mate: u8, out: &Option<String>| FinishInfo {
        path: path.to_string(),
        file_size: src.file_size,
        input_format: src.format_label(),
        phred_offset: phred,
        first_id: id,
        long_read,
        malformed: 0,
        mate: Some(mate),
        trim_output_path: out.clone(),
        processing_secs: 0.0,
    };
    let mut info1 = mk_info(r1_path, &s1, phred1, first_id(&f1), 1, &out1);
    let mut info2 = mk_info(r2_path, &s2, phred2, first_id(&f2), 2, &out2);
    let max_reads_set = cfg.max_reads.is_some();

    let mut acc1 = FileAccumulator::new(&an);
    let mut acc2 = FileAccumulator::new(&an);
    // Complexity is measured on pairs, not on each mate.
    acc1.complexity = None;
    acc2.complexity = None;
    let pair = PairAccum::for_run(&an);
    let params = Mutex::new((acc1.params(), pair.complexity_threshold()));
    let mut dedup = (an.processing && cfg.dedup).then(Deduper::new);
    let mut index = 0u64;

    // Driver: mark duplicates, analyse and compress chunks in parallel.
    let mut process = |seg: PairSegment| -> PairMsg {
        let (da, db) = (seg.a.data.bytes(), seg.b.data.bytes());
        let sa = &seg.a.spans[seg.ar.clone()];
        let sb = &seg.b.spans[seg.br.clone()];
        let size = chunk_plan(sa.len());
        let dups: Vec<bool> = match dedup.as_mut() {
            Some(d) => {
                let keys: Vec<Option<u64>> = sa
                    .par_iter()
                    .zip(sb)
                    .map(|(x, y)| {
                        (!x.is_malformed() && !y.is_malformed()).then(|| an.dedup_pair_key(&x.get(da), &y.get(db)))
                    })
                    .collect();
                d.mark(keys)
            }
            None => vec![false; sa.len()],
        };
        let (p, cx) = *params.lock().unwrap_or_else(|e| e.into_inner());
        let jobs: Vec<_> = sa
            .chunks(size)
            .zip(sb.chunks(size))
            .zip(dups.chunks(size))
            .enumerate()
            .map(|(i, ((ca, cb), d))| {
                let mut ctx = p.ctx(index + (i * size) as u64, long_read, write);
                ctx.complexity = cx;
                (ctx, ca, cb, d)
            })
            .collect();
        let results: Vec<PairPart> = jobs
            .into_par_iter()
            .map(|(ctx, ca, cb, dups)| {
                let valid = |x: &(&RecordSpan, &RecordSpan, bool)| !x.0.is_malformed() && !x.1.is_malformed();
                let pairs: Vec<(&RecordSpan, &RecordSpan, bool)> =
                    ca.iter().zip(cb).zip(dups).map(|((x, y), d)| (x, y, *d)).collect();
                let mut pr = an.process_pair_chunk_marked(
                    ctx,
                    pairs.iter().filter(|p| valid(p)).map(|(x, y, d)| ((x.get(da), y.get(db)), *d)),
                );
                let (mut bad1, mut bad2) = (0, 0);
                for (x, y, _) in &pairs {
                    match (x.is_malformed(), y.is_malformed()) {
                        (true, false) => {
                            bad1 += 1;
                            pr.r2.filter.mate_filtered += 1;
                        }
                        (false, true) => {
                            bad2 += 1;
                            pr.r1.filter.mate_filtered += 1;
                        }
                        (true, true) => {
                            bad1 += 1;
                            bad2 += 1;
                        }
                        _ => {}
                    }
                }
                let o1 = encode(std::mem::take(&mut pr.r1.out), gzip1, level);
                let o2 = encode(std::mem::take(&mut pr.r2.out), gzip2, level);
                (pr, o1, o2, bad1, bad2)
            })
            .collect();
        index += sa.len() as u64;
        PairMsg { results, progress: seg.a.progress_bytes }
    };

    let (tx, rx) = bounded::<io::Result<PairSegment>>(4);
    let (mtx, mrx) = bounded::<PairMsg>(2);
    type Merged = (FileAccumulator, FileAccumulator, PairAccum, Option<OutputSink>, Option<OutputSink>);
    let (merged, leftover) = std::thread::scope(|scope| -> io::Result<(Merged, (u64, u64))> {
        let producer_leftover = scope.spawn(move || -> (u64, u64) {
            let mut logged = 0usize;
            let mut q1: Option<(Arc<Batch>, usize)> = f1.map(|b| (Arc::new(b), 0));
            let mut q2: Option<(Arc<Batch>, usize)> = f2.map(|b| (Arc::new(b), 0));
            if let Some((b, _)) = &q1 {
                log_batch_errors(mon, r1_path, b, &mut logged);
            }
            if let Some((b, _)) = &q2 {
                log_batch_errors(mon, r2_path, b, &mut logged);
            }
            loop {
                if mon.cancelled() {
                    return (0, 0);
                }
                // Refill exhausted sides.
                for (q, src, path) in [(&mut q1, &mut s1, r1_path), (&mut q2, &mut s2, r2_path)] {
                    if q.as_ref().is_none_or(|(b, off)| *off >= b.spans.len()) {
                        match src.next_batch(limits) {
                            Ok(Some(b)) => {
                                log_batch_errors(mon, path, &b, &mut logged);
                                *q = Some((Arc::new(b), 0));
                            }
                            Ok(None) => *q = None,
                            Err(e) => {
                                let _ = tx.send(Err(e));
                                return (0, 0);
                            }
                        }
                    }
                }
                match (&mut q1, &mut q2) {
                    (Some((a, ao)), Some((b, bo))) => {
                        let n = (a.spans.len() - *ao).min(b.spans.len() - *bo);
                        let seg = PairSegment { a: a.clone(), ar: *ao..*ao + n, b: b.clone(), br: *bo..*bo + n };
                        *ao += n;
                        *bo += n;
                        if tx.send(Ok(seg)).is_err() {
                            return (0, 0);
                        }
                    }
                    (None, None) => return (0, 0),
                    (Some((a, ao)), None) => {
                        let mut extra = (a.spans.len() - *ao) as u64;
                        while let Ok(Some(b)) = s1.next_batch(limits) {
                            extra += b.spans.len() as u64;
                        }
                        return (extra, 0);
                    }
                    (None, Some((b, bo))) => {
                        let mut extra = (b.spans.len() - *bo) as u64;
                        if !max_reads_set {
                            while let Ok(Some(b)) = s2.next_batch(limits) {
                                extra += b.spans.len() as u64;
                            }
                        }
                        return (0, extra);
                    }
                }
            }
        });

        // Merger: absorbs results in input order and writes the output while
        // the driver already processes the next segment.
        let (params, info1, an) = (&params, &info1, &an);
        let merger = scope.spawn(move || -> io::Result<Merged> {
            let (mut acc1, mut acc2, mut pair, mut sink1, mut sink2) = (acc1, acc2, pair, sink1, sink2);
            let mut last_snap = Instant::now() - SNAPSHOT_EVERY;
            for msg in mrx {
                for (pr, o1, o2, bad1, bad2) in msg.results {
                    acc1.absorb(pr.r1);
                    acc2.absorb(pr.r2);
                    pair.merge(&pr.pair);
                    acc1.malformed += bad1;
                    acc2.malformed += bad2;
                    if let Some(s) = sink1.as_mut() {
                        s.write(&o1)?;
                    }
                    if let Some(s) = sink2.as_mut() {
                        s.write(&o2)?;
                    }
                }
                *params.lock().unwrap_or_else(|e| e.into_inner()) = (acc1.params(), pair.complexity_threshold());
                if mon.wants_snapshots() && last_snap.elapsed() >= SNAPSHOT_EVERY {
                    last_snap = Instant::now();
                    let mut snap = snapshot(&acc1, &an.adapters, info1, msg.progress);
                    snap.pair = Some(finish_pair(&pair, None));
                    mon.publish(snap);
                }
            }
            Ok((acc1, acc2, pair, sink1, sink2))
        });
        let driven = (|| -> io::Result<()> {
            for seg in rx {
                if mon.cancelled() {
                    return Err(interrupted());
                }
                if mtx.send(process(seg?)).is_err() {
                    break;
                }
            }
            Ok(())
        })();
        drop(mtx);
        let merged = merger.join().unwrap_or_else(|p| std::panic::resume_unwind(p));
        let leftover = producer_leftover.join().unwrap_or((0, 0));
        driven?;
        Ok((merged?, leftover))
    })?;
    let (acc1, acc2, pair, sink1, sink2) = merged;
    if mon.cancelled() {
        return Err(interrupted());
    }
    if leftover.0 > 0 || leftover.1 > 0 {
        let (who, n) = if leftover.0 > 0 { ("R1", leftover.0) } else { ("R2", leftover.1) };
        let msg = format!("{who} has {n} more record(s) than its mate; the unpaired records were ignored");
        if cfg.strict {
            return Err(io::Error::new(io::ErrorKind::InvalidData, msg));
        }
        mon.log(LogLevel::Warning, msg);
    }
    if pair.name_mismatches > 0 {
        mon.log(
            LogLevel::Warning,
            format!("{} pair(s) have mismatched read names — are R1 and R2 in the same order?", pair.name_mismatches),
        );
    }
    if let Some(s) = sink1 {
        s.finish()?;
    }
    if let Some(s) = sink2 {
        s.finish()?;
    }
    let secs = t0.elapsed().as_secs_f64();
    info1.malformed = acc1.malformed;
    info2.malformed = acc2.malformed;
    info1.processing_secs = secs;
    info2.processing_secs = secs;
    let ps = finish_pair(&pair, Some(&info1.first_id));
    let mut a = finish_file(acc1, &an.adapters, info1);
    let mut b = finish_file(acc2, &an.adapters, info2);
    a.pair = Some(ps.clone());
    b.pair = Some(ps);
    Ok((a, b))
}
