//! Platform-neutral analysis core (compiles for native and `wasm32`).

pub mod accum;
pub mod adapters;
pub mod analyzer;
pub mod complexity;
pub mod dedup;
pub mod errprof;
pub mod fastq;
pub mod header;
pub mod hll;
pub mod merge;
pub mod overlap;
pub mod phix;
pub mod qc;
pub mod readthrough;
pub mod trim;

/// Median of read lengths, used for long-read auto-detection.
pub fn median(values: &mut [u64]) -> u64 {
    if values.is_empty() {
        return 0;
    }
    values.sort_unstable();
    let mid = values.len() / 2;
    if values.len().is_multiple_of(2) {
        (values[mid - 1] + values[mid]) / 2
    } else {
        values[mid]
    }
}

/// Long-read mode heuristic over the first records of a file: ONT headers, or
/// a median length above 1 000 bp.
pub fn detect_long_read<'a>(records: impl IntoIterator<Item = fastq::RecordRef<'a>>) -> bool {
    let mut lens = Vec::with_capacity(1000);
    for r in records.into_iter().take(1000) {
        if header::is_ont_header(r.id) {
            return true;
        }
        lens.push(r.seq.len() as u64);
    }
    median(&mut lens) > 1000
}

/// Analyse an in-memory FASTQ/FASTA file (plain or gzip) sequentially.
///
/// This is the entry point of the WebAssembly build. It runs exactly the same
/// chunk analysis and finalisation as the parallel native engine, so both
/// produce identical statistics for the same input.
pub fn analyze_bytes(
    data: &[u8],
    name: &str,
    cfg: &crate::types::ProcessConfig,
) -> Result<crate::types::FileStats, String> {
    process_bytes(data, name, cfg, false).map(|(stats, _)| stats)
}

/// Like [`analyze_bytes`], and additionally returns the processed records
/// (uncompressed FASTQ/FASTA) when `collect_output` is set and processing is
/// active (`cfg.processing_active()`).
pub fn process_bytes(
    data: &[u8],
    name: &str,
    cfg: &crate::types::ProcessConfig,
    collect_output: bool,
) -> Result<(crate::types::FileStats, Option<Vec<u8>>), String> {
    use std::io::Read;

    use crate::types::PhredMode;
    use analyzer::{Analyzer, FileAccumulator};
    use fastq::{detect_phred_offset, parse_fasta_into, phred64_to_33, FastqParser, RecordSpan, NO_QUAL};

    let file_size = data.len() as u64;
    let (buf, compression): (std::borrow::Cow<[u8]>, &str) = match data {
        [0x1f, 0x8b, ..] => {
            let mut out = Vec::with_capacity(data.len() * 3);
            flate2::read::MultiGzDecoder::new(data).read_to_end(&mut out).map_err(|e| format!("{name}: gzip: {e}"))?;
            (out.into(), " (gzip)")
        }
        [b'B', b'Z', b'h', ..] | [0xfd, b'7', b'z', b'X', b'Z', 0x00, ..] | [0x28, 0xb5, 0x2f, 0xfd, ..] => {
            return Err(format!("{name}: only plain and gzip input are supported here; decompress the file first"))
        }
        _ => (data.into(), ""),
    };
    let first = buf.iter().find(|b| !b.is_ascii_whitespace()).copied();
    let mut spans: Vec<RecordSpan> = Vec::new();
    let mut malformed = 0u64;
    let (mut store, fasta) = match first {
        Some(b'>') => {
            let mut out = Vec::with_capacity(buf.len());
            parse_fasta_into(&buf, &mut out, &mut spans);
            (out, true)
        }
        Some(b'@') | None => {
            let mut p = FastqParser::new();
            loop {
                match p.next(&buf) {
                    Ok(Some(s)) => spans.push(s),
                    Ok(None) => break,
                    Err(e) if cfg.strict => return Err(format!("{name}: {e}")),
                    Err(_) => malformed += 1,
                }
            }
            (buf.into_owned(), false)
        }
        Some(_) => return Err(format!("{name}: not a FASTQ/FASTA file (first record must start with '@' or '>')")),
    };
    if let Some(m) = cfg.max_reads {
        spans.truncate(m as usize);
    }
    let phred = if fasta {
        33
    } else {
        match cfg.phred {
            PhredMode::Fixed(o) => o,
            PhredMode::Auto => detect_phred_offset(spans.iter().take(10_000).filter_map(|s| s.get(&store).qual)),
        }
    };
    if phred == 64 {
        for s in spans.iter().filter(|s| s.qual_start != NO_QUAL) {
            phred64_to_33(&mut store[s.qual_start..s.qual_start + s.seq_len as usize]);
        }
    }
    let long_read = cfg.is_long_read || detect_long_read(spans.iter().map(|s| s.get(&store)));
    let an = Analyzer::new(cfg.clone());
    let mut acc = FileAccumulator::new(&an);
    let write_output = collect_output && cfg.processing_active();
    let mut output = write_output.then(Vec::new);
    let dups: Vec<bool> = if an.processing && cfg.dedup {
        dedup::Deduper::new().mark(spans.iter().map(|s| Some(an.dedup_key(&s.get(&store)))))
    } else {
        vec![false; spans.len()]
    };
    let mut index = 0u64;
    for (chunk, dups) in spans.chunks(4096).zip(dups.chunks(4096)) {
        let ctx = acc.ctx(index, long_read, write_output);
        let records = chunk.iter().map(|s| s.get(&store)).zip(dups.iter().copied());
        let out = acc.absorb(an.process_chunk_marked(ctx, records));
        if let Some(o) = output.as_mut() {
            o.extend_from_slice(&out);
        }
        index += chunk.len() as u64;
    }
    acc.malformed = malformed;
    let info = qc::FinishInfo {
        path: name.to_string(),
        file_size,
        input_format: format!("{}{compression}", if fasta { "FASTA" } else { "FASTQ" }),
        phred_offset: phred,
        first_id: spans.first().map(|s| s.get(&store).id.to_vec()).unwrap_or_default(),
        long_read,
        malformed,
        mate: None,
        trim_output_path: None,
        processing_secs: 0.0,
    };
    Ok((qc::finish_file(acc, &an.adapters, info), output))
}
