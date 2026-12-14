//! Platform-neutral analysis core (compiles for native and `wasm32`).

pub mod accum;
pub mod adapters;
pub mod analyzer;
pub mod fastq;
pub mod header;
pub mod hll;
pub mod overlap;
pub mod qc;
pub mod trim;

/// Median of read lengths, used for long-read auto-detection.
pub fn median(values: &mut [u64]) -> u64 {
    if values.is_empty() {
        return 0;
    }
    values.sort_unstable();
    let mid = values.len() / 2;
    if values.len() % 2 == 0 {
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
