//! Integration tests for the native engine, checked against values computed
//! independently (see `reference()` below) rather than re-implementing logic.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use biofastq_a::engine::{analyze_file, analyze_pair};
use biofastq_a::types::{FileStats, PhredMode, ProcessConfig};

const SAMPLE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/test_data/sample.fastq");

/// Straightforward reference statistics over a plain 4-line FASTQ.
struct Reference {
    reads: u64,
    bases: u64,
    gc: u64,
    qual_sum: u64,
    q20: u64,
    q30: u64,
    min_len: u64,
    max_len: u64,
}

fn reference(text: &str) -> Reference {
    let lines: Vec<&str> = text.lines().collect();
    let mut r = Reference { reads: 0, bases: 0, gc: 0, qual_sum: 0, q20: 0, q30: 0, min_len: u64::MAX, max_len: 0 };
    for rec in lines.chunks(4).filter(|c| c.len() == 4) {
        let (seq, qual) = (rec[1], rec[3]);
        r.reads += 1;
        r.bases += seq.len() as u64;
        r.gc += seq.bytes().filter(|b| matches!(b, b'G' | b'C' | b'g' | b'c')).count() as u64;
        for q in qual.bytes().map(|b| (b - 33) as u64) {
            r.qual_sum += q;
            r.q20 += (q >= 20) as u64;
            r.q30 += (q >= 30) as u64;
        }
        r.min_len = r.min_len.min(seq.len() as u64);
        r.max_len = r.max_len.max(seq.len() as u64);
    }
    r
}

fn tmp() -> tempfile::TempDir {
    tempfile::tempdir().unwrap()
}

fn gzip_to(src: &str, dst: &Path) {
    let data = std::fs::read(src).unwrap();
    let mut enc = flate2::write::GzEncoder::new(std::fs::File::create(dst).unwrap(), flate2::Compression::new(6));
    enc.write_all(&data).unwrap();
    enc.finish().unwrap();
}

fn write(dir: &Path, name: &str, content: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, content).unwrap();
    p
}

fn assert_core_eq(a: &FileStats, b: &FileStats) {
    assert_eq!(a.read_count, b.read_count);
    assert_eq!(a.total_bases, b.total_bases);
    assert_eq!(a.gc_count, b.gc_count);
    assert_eq!(a.quality_sum, b.quality_sum);
    assert_eq!(a.q30_bases, b.q30_bases);
    assert_eq!(a.quality_by_position, b.quality_by_position);
    assert_eq!(a.base_composition, b.base_composition);
    assert_eq!(a.length_histogram, b.length_histogram);
    assert_eq!(a.adapter_hits, b.adapter_hits);
    assert_eq!(a.kmer_counts, b.kmer_counts);
    assert_eq!(a.distinct_fingerprints, b.distinct_fingerprints);
    assert_eq!(a.gc_distribution, b.gc_distribution);
    assert_eq!(a.overrepresented_sequences.len(), b.overrepresented_sequences.len());
}

#[test]
fn plain_qc_matches_reference_exactly() {
    let r = reference(&std::fs::read_to_string(SAMPLE).unwrap());
    let s = analyze_file(SAMPLE, &ProcessConfig::default()).unwrap();
    assert_eq!(s.read_count, r.reads);
    assert_eq!(s.total_bases, r.bases, "QC-only mode must not clip or drop reads");
    assert_eq!(s.gc_count, r.gc);
    assert_eq!(s.quality_sum, r.qual_sum);
    assert_eq!(s.q20_bases, r.q20);
    assert_eq!(s.q30_bases, r.q30);
    assert_eq!(s.min_length, r.min_len);
    assert_eq!(s.max_length, r.max_len);
    assert_eq!(s.input_format, "FASTQ");
    assert_eq!(s.phred_offset, 33);
    assert!(s.before_trim.is_none());
    assert_eq!(s.reads_filtered, 0);
    assert!(!s.module_status.is_empty());
    // Per-position coverage sums to total bases.
    let cov: u64 = s.base_composition.iter().map(|c| c.iter().sum::<u64>()).sum();
    assert_eq!(cov, r.bases);
    let qcov: u64 = s.quality_by_position.iter().map(|p| p.1).sum();
    assert_eq!(qcov, r.bases);
    // Distributions sum to the read count.
    assert_eq!(s.gc_distribution.iter().sum::<u64>(), r.reads);
    assert_eq!(s.quality_distribution.iter().sum::<u64>(), r.reads);
    assert_eq!(s.expected_errors_hist.iter().sum::<u64>(), r.reads);
    // Fixture has 14.29% adapter-containing reads (100 of 700).
    assert_eq!(s.adapter_hits, 100);
    assert!(s.header.platform.starts_with("Illumina"), "{}", s.header.platform);
}

#[test]
fn gzip_and_plain_inputs_agree() {
    let d = tmp();
    let gz = d.path().join("s.fq.gz");
    gzip_to(SAMPLE, &gz);
    let a = analyze_file(SAMPLE, &ProcessConfig::default()).unwrap();
    let b = analyze_file(gz.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_core_eq(&a, &b);
    assert_eq!(b.input_format, "FASTQ (gzip)");
    assert_eq!(b.bytes_processed, b.file_size);
}

#[test]
fn compression_detected_by_content_not_extension() {
    let d = tmp();
    let disguised = d.path().join("reads.fastq"); // gzip data, misleading name
    gzip_to(SAMPLE, &disguised);
    let s = analyze_file(disguised.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.read_count, 700);
    assert_eq!(s.input_format, "FASTQ (gzip)");
}

#[test]
fn bzip2_xz_and_zstd_inputs_match_plain() {
    let data = std::fs::read(SAMPLE).unwrap();
    let plain = analyze_file(SAMPLE, &ProcessConfig::default()).unwrap();
    // Two concatenated streams split at a record boundary, as parallel compressors write them.
    let half = data.len() / 2;
    let cut = half + data[half..].windows(2).position(|w| w == b"\n@").unwrap() + 1;
    let parts = [&data[..cut], &data[cut..]];
    let bz2 = |part: &[u8]| {
        let mut e = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::default());
        e.write_all(part).unwrap();
        e.finish().unwrap()
    };
    let xz = |part: &[u8]| {
        let mut e = liblzma::write::XzEncoder::new(Vec::new(), 6);
        e.write_all(part).unwrap();
        e.finish().unwrap()
    };
    let zst = |part: &[u8]| zstd::encode_all(part, 3).unwrap();
    type Encoder<'a> = &'a dyn Fn(&[u8]) -> Vec<u8>;
    let encoders: [(&str, &str, Encoder); 3] =
        [("x.fq.bz2", "FASTQ (bzip2)", &bz2), ("x.fq.xz", "FASTQ (xz)", &xz), ("x.fq.zst", "FASTQ (zstd)", &zst)];
    let d = tmp();
    for (name, format, encode) in encoders {
        let p = d.path().join(name);
        std::fs::write(&p, parts.iter().flat_map(|part| encode(part)).collect::<Vec<u8>>()).unwrap();
        let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
        assert_eq!(s.input_format, format, "{name}");
        assert_eq!(s.read_count, plain.read_count, "{name}");
        assert_core_eq(&s, &plain);
    }
}

#[test]
fn results_do_not_depend_on_thread_count() {
    let run = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| analyze_file(SAMPLE, &ProcessConfig::default()).unwrap())
    };
    let (a, b) = (run(1), run(4));
    assert_core_eq(&a, &b);
    assert_eq!(a.dup_level_histogram, b.dup_level_histogram);
}

#[test]
fn multiline_fasta() {
    let d = tmp();
    let p = write(d.path(), "x.fa", ">s1 first\nACGT\nGGCC\n\n>s2\nNNAT\n>s3\n\n");
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.read_count, 3);
    assert_eq!(s.total_bases, 12);
    assert_eq!(s.gc_count, 6);
    assert_eq!(s.n_count, 2);
    assert!(!s.has_quality());
    assert_eq!(s.input_format, "FASTA");
}

#[test]
fn malformed_records_are_skipped_or_fatal_in_strict_mode() {
    let d = tmp();
    let text = "@ok1\nACGT\n+\nIIII\n@bad\nACGT\n+\nII\n@ok2\nGGCC\n+\nIIII\n";
    let p = write(d.path(), "bad.fq", text);
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.read_count, 2);
    assert_eq!(s.malformed_records, 1);
    let strict = ProcessConfig { strict: true, ..Default::default() };
    let err = analyze_file(p.to_str().unwrap(), &strict).unwrap_err();
    assert!(err.to_string().contains("quality length"), "{err}");
}

#[test]
fn crlf_and_truncated_last_record() {
    let d = tmp();
    let p = write(d.path(), "crlf.fq", "@a\r\nACGT\r\n+\r\nIIII\r\n@b\nAC");
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.read_count, 1);
    assert_eq!(s.total_bases, 4);
    assert_eq!(s.malformed_records, 1);
}

#[test]
fn phred64_is_detected_and_converted() {
    let d = tmp();
    // 'h' = Phred 40 in +64, 'B' = Phred 2 in +64.
    let p = write(d.path(), "p64.fq", "@a\nACGT\n+\nhhhB\n@b\nACGT\n+\nhhhh\n");
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.phred_offset, 64);
    assert_eq!(s.quality_sum, 40 * 7 + 2);
    let forced = ProcessConfig { phred: PhredMode::Fixed(33), ..Default::default() };
    let s = analyze_file(p.to_str().unwrap(), &forced).unwrap();
    assert_eq!(s.quality_sum, 71 * 7 + 33);
}

#[test]
fn max_reads_limits_input() {
    let cfg = ProcessConfig { max_reads: Some(123), ..Default::default() };
    let s = analyze_file(SAMPLE, &cfg).unwrap();
    assert_eq!(s.read_count, 123);
}

#[test]
fn empty_input() {
    let d = tmp();
    let p = write(d.path(), "empty.fq", "");
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.read_count, 0);
    assert_eq!(s.effective_min_length(), 0);
}

#[test]
fn not_a_sequence_file_is_an_error() {
    let d = tmp();
    let p = write(d.path(), "x.txt", "hello world\n");
    assert!(analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).is_err());
}

#[test]
fn trimming_writes_valid_multimember_gzip_and_tracks_before_after() {
    let d = tmp();
    let out = d.path().join("out.fastq.gz");
    let cfg = ProcessConfig {
        trim_output: true,
        trim_adapters: true,
        out1: Some(out.to_str().unwrap().to_string()),
        ..Default::default()
    };
    let s = analyze_file(SAMPLE, &cfg).unwrap();
    let raw = s.before_trim.as_ref().expect("raw stats recorded when processing");
    assert_eq!(raw.read_count, 700);
    assert_eq!(raw.total_bases, 94_913);
    assert_eq!(s.read_count + s.reads_filtered, 700);
    assert!(s.trim.adapter_trimmed >= 90, "adapter-trimmed reads: {}", s.trim.adapter_trimmed);
    assert!(s.adapter_hits < raw.adapter_hits);
    assert_eq!(s.trim_output_path.as_deref(), Some(out.to_str().unwrap()));

    // Output must decode and match the reported post-trim statistics.
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(&out).unwrap()).read_to_string(&mut text).unwrap();
    let r = reference(&text);
    assert_eq!(r.reads, s.read_count);
    assert_eq!(r.bases, s.total_bases);
    assert_eq!(r.qual_sum, s.quality_sum);
    assert!(r.min_len >= 20, "min-length filter applies to output");
}

#[test]
fn explicit_filters_without_trim_report_filtered_reads() {
    let cfg = ProcessConfig { min_length: Some(120), ..Default::default() };
    let s = analyze_file(SAMPLE, &cfg).unwrap();
    assert!(s.filter.too_short > 0);
    assert_eq!(s.read_count + s.filter.too_short, 700);
    assert!(s.min_length >= 120);
    assert!(s.trim_output_path.is_none());
}

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

/// Deterministic pseudo-random DNA.
fn dna(seed: u64, n: usize) -> String {
    let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x % 4) as usize] as char
        })
        .collect()
}

#[test]
fn paired_end_insert_size_and_overlap_trimming() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    let adapter1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
    let adapter2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT";
    for i in 0..200u64 {
        // Half the pairs have a 60 bp insert (adapter read-through), half 150 bp (50 bp overlap).
        let insert = if i % 2 == 0 { 60 } else { 150 };
        let frag = dna(i + 1, insert);
        let mut a: String = frag.chars().take(100).collect();
        let mut b: String = revcomp(&frag).chars().take(100).collect();
        if insert < 100 {
            a.push_str(&adapter1[..(100 - insert).min(adapter1.len())]);
            a.push_str(&"A".repeat(100 - a.len()));
            b.push_str(&adapter2[..(100 - insert).min(adapter2.len())]);
            b.push_str(&"A".repeat(100 - b.len()));
        }
        let q = "I".repeat(100);
        r1.push_str(&format!("@p{i}/1\n{a}\n+\n{q}\n"));
        r2.push_str(&format!("@p{i}/2\n{b}\n+\n{q}\n"));
    }
    let p1 = write(d.path(), "s_R1.fq", &r1);
    let p2 = write(d.path(), "s_R2.fq", &r2);

    let (a, b) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    let pair = a.pair.as_ref().unwrap();
    assert_eq!(pair.pairs, 200);
    assert_eq!(pair.name_mismatches, 0);
    assert_eq!(pair.overlapping_pairs, 200);
    assert_eq!(pair.insert_size_hist[60], 100);
    assert_eq!(pair.insert_size_hist[150], 100);
    assert_eq!((a.mate, b.mate), (Some(1), Some(2)));
    assert_eq!(a.read_count, 200);

    let cfg = ProcessConfig {
        trim_output: true,
        trim_adapters: true,
        out1: Some(d.path().join("o1.fq").to_str().unwrap().into()),
        out2: Some(d.path().join("o2.fq").to_str().unwrap().into()),
        ..Default::default()
    };
    let (a, b) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap();
    assert_eq!(a.read_count, b.read_count, "pairs stay in sync");
    // Short inserts are cut to the insert size (a few may lose a further
    // 5-10 bp to chance partial-adapter matches at the new 3' end).
    for m in [&a, &b] {
        let at60 = m.length_histogram.get(&60).copied().unwrap_or(0);
        assert!(at60 >= 95, "reads cut to the 60 bp insert: {at60}");
        assert!(m.length_histogram.keys().all(|&l| l <= 60 || l == 100));
    }
    let o1 = std::fs::read_to_string(d.path().join("o1.fq")).unwrap();
    let o2 = std::fs::read_to_string(d.path().join("o2.fq")).unwrap();
    assert_eq!(o1.lines().count(), o2.lines().count());
}

#[test]
fn paired_end_malformed_mate_drops_the_pair() {
    let d = tmp();
    let p1 = write(
        d.path(),
        "a_R1.fq",
        "@x/1\nACGTACGTAC\n+\nIIIIIIIIII\n@y/1\nACGTACGTAC\n+\nIII\n@z/1\nACGTACGTAC\n+\nIIIIIIIIII\n",
    );
    let p2 = write(
        d.path(),
        "a_R2.fq",
        "@x/2\nGTACGTACGT\n+\nIIIIIIIIII\n@y/2\nGTACGTACGT\n+\nIIIIIIIIII\n@z/2\nGTACGTACGT\n+\nIIIIIIIIII\n",
    );
    let (a, b) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(a.read_count, 2);
    assert_eq!(b.read_count, 2);
    assert_eq!(a.malformed_records, 1);
    assert_eq!(b.filter.mate_filtered, 1);
    assert_eq!(a.pair.as_ref().unwrap().name_mismatches, 0, "pairs stay aligned after a malformed record");
}

#[test]
fn illumina_header_metadata() {
    let d = tmp();
    let mut t = String::new();
    for (i, (lane, tile, flag, bc)) in
        [(1, 1101, 'N', "ACGT"), (1, 1102, 'Y', "ACGT"), (2, 2101, 'N', "TTTT")].iter().enumerate()
    {
        t.push_str(&format!(
            "@M001:42:000000000-ABCDE:{lane}:{tile}:{}:{} 1:{flag}:0:{bc}\nACGTACGT\n+\nIIIIIIII\n",
            100 + i,
            200 + i
        ));
    }
    let p = write(d.path(), "h.fq", &t);
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.header.instrument.as_deref(), Some("M001"));
    assert_eq!(s.header.flowcell.as_deref(), Some("000000000-ABCDE"));
    assert_eq!(s.header.chastity_failed, 1);
    assert_eq!(s.lanes.len(), 2);
    assert_eq!(s.per_tile_quality.len(), 3);
    assert_eq!(s.header.top_barcodes[0].index, "ACGT");
    assert_eq!(s.header.top_barcodes[0].count, 2);
}

#[test]
fn duplication_and_overrepresentation() {
    let d = tmp();
    let mut t = String::new();
    let dup = dna(99, 60);
    for i in 0..1000u64 {
        let s = if i % 4 == 0 { dup.clone() } else { dna(1000 + i, 60) };
        t.push_str(&format!("@r{i}\n{s}\n+\n{}\n", "I".repeat(60)));
    }
    let p = write(d.path(), "dup.fq", &t);
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    assert_eq!(s.distinct_fingerprints, 751);
    assert!((s.dup_rate_pct - 24.9).abs() < 1e-9);
    assert_eq!(s.overrepresented_sequences.len(), 1);
    assert_eq!(s.overrepresented_sequences[0].count, 250);
    assert!((s.dup_level_histogram.iter().sum::<f64>() - 100.0).abs() < 1e-6);
}

#[test]
fn in_memory_core_matches_parallel_engine() {
    // The WebAssembly build uses `core::analyze_bytes`; it must agree with the engine.
    let d = tmp();
    let gz = d.path().join("s.fq.gz");
    gzip_to(SAMPLE, &gz);
    for path in [SAMPLE, gz.to_str().unwrap()] {
        let engine = analyze_file(path, &ProcessConfig::default()).unwrap();
        let mem =
            biofastq_a::core::analyze_bytes(&std::fs::read(path).unwrap(), path, &ProcessConfig::default()).unwrap();
        assert_core_eq(&engine, &mem);
        assert_eq!(engine.module_status, mem.module_status);
        assert_eq!(engine.input_format, mem.input_format);
        assert_eq!(engine.dup_level_histogram, mem.dup_level_histogram);
    }
}

#[test]
fn in_memory_processing_matches_engine_output() {
    let d = tmp();
    let out = d.path().join("out.fastq.gz");
    let cfg = ProcessConfig {
        trim_output: true,
        trim_adapters: true,
        poly_g_min_len: 10,
        cut_right_window: 4,
        cut_right_qual: 20,
        out1: Some(out.to_str().unwrap().to_string()),
        ..Default::default()
    };
    let engine = analyze_file(SAMPLE, &cfg).unwrap();
    let (mem, output) = biofastq_a::core::process_bytes(&std::fs::read(SAMPLE).unwrap(), SAMPLE, &cfg, true).unwrap();
    assert_core_eq(&engine, &mem);
    assert_core_eq(engine.before_trim.as_deref().unwrap(), mem.before_trim.as_deref().unwrap());
    assert_eq!(engine.trim.adapter_trimmed, mem.trim.adapter_trimmed);

    let mut on_disk = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(&out).unwrap()).read_to_end(&mut on_disk).unwrap();
    assert_eq!(output.expect("output collected"), on_disk, "browser and CLI must write identical reads");
}

#[test]
fn suggestions_describe_what_processing_left_unfixed() {
    use biofastq_a::report::suggest_parameters;
    let raw = analyze_file(SAMPLE, &ProcessConfig::default()).unwrap();
    let before: Vec<String> = suggest_parameters(&raw).into_iter().map(|s| s.option).collect();
    assert!(before.iter().any(|o| o == "--trim"), "raw sample has adapters: {before:?}");

    let d = tmp();
    let cfg = ProcessConfig {
        trim_output: true,
        trim_adapters: true,
        out1: Some(d.path().join("o.fq.gz").to_str().unwrap().to_string()),
        ..Default::default()
    };
    let trimmed = analyze_file(SAMPLE, &cfg).unwrap();
    let after: Vec<String> = suggest_parameters(&trimmed).into_iter().map(|s| s.option).collect();
    assert!(!after.iter().any(|o| o == "--trim"), "adapters were clipped: {after:?}");
}

fn fastq_records(text: &str) -> Vec<(String, String, String)> {
    let lines: Vec<&str> = text.lines().collect();
    lines.chunks(4).map(|c| (c[0][1..].to_string(), c[1].to_string(), c[3].to_string())).collect()
}

fn read_output(p: &Path) -> String {
    let mut s = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(p).unwrap()).read_to_string(&mut s).unwrap_or_else(|_| {
        s = std::fs::read_to_string(p).unwrap();
        0
    });
    s
}

fn with_outputs(d: &Path, cfg: ProcessConfig) -> ProcessConfig {
    ProcessConfig {
        trim_output: true,
        out1: Some(d.join("o1.fq").to_str().unwrap().into()),
        out2: Some(d.join("o2.fq").to_str().unwrap().into()),
        ..cfg
    }
}

#[test]
fn paired_end_correction_fixes_low_quality_mismatches_in_the_overlap() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    let mut truth = Vec::new();
    let flip = |c: u8| match c {
        b'A' => 'C',
        b'C' => 'G',
        b'G' => 'T',
        _ => 'A',
    };
    for i in 0..300u64 {
        // 150 bp insert, 100 bp reads: R1[50..100] overlaps R2[50..100].
        let frag = dna(i + 7, 150);
        let a: String = frag.chars().take(100).collect();
        let b: String = revcomp(&frag).chars().take(100).collect();
        let (mut a_err, mut qa) = (a.clone().into_bytes(), vec![b'I'; 100]);
        let (mut b_err, mut qb) = (b.clone().into_bytes(), vec![b'I'; 100]);
        // A confident R2 call fixes R1[70]; a confident R1 call fixes R2[60].
        a_err[70] = flip(a_err[70]) as u8;
        qa[70] = b'#';
        b_err[60] = flip(b_err[60]) as u8;
        qb[60] = b'+'; // Q10
        let s = |v: &[u8]| String::from_utf8(v.to_vec()).unwrap();
        r1.push_str(&format!("@p{i}/1\n{}\n+\n{}\n", s(&a_err), s(&qa)));
        r2.push_str(&format!("@p{i}/2\n{}\n+\n{}\n", s(&b_err), s(&qb)));
        truth.push((a, b));
    }
    let p1 = write(d.path(), "c_R1.fq", &r1);
    let p2 = write(d.path(), "c_R2.fq", &r2);
    let cfg = with_outputs(d.path(), ProcessConfig { correction: true, ..Default::default() });
    let (a, b) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap();
    assert_eq!((a.trim.bases_corrected, a.trim.reads_corrected), (300, 300));
    assert_eq!((b.trim.bases_corrected, b.trim.reads_corrected), (300, 300));
    let o1 = fastq_records(&read_output(&d.path().join("o1.fq")));
    let o2 = fastq_records(&read_output(&d.path().join("o2.fq")));
    assert_eq!(o1.len(), 300);
    for (k, (a, b)) in truth.iter().enumerate() {
        assert_eq!(&o1[k].1, a, "R1 of pair {k} corrected");
        assert_eq!(&o2[k].1, b, "R2 of pair {k} corrected");
        assert!(o1[k].2.bytes().all(|q| q == b'I'), "corrected base takes the confident quality");
    }
    // Raw statistics still describe the input (300 Q2 + 300 Q10 calls).
    let raw = a.before_trim.as_deref().unwrap();
    assert_eq!(raw.quality_sum, 300 * (99 * 40 + 2));
    assert_eq!(a.quality_sum, 300 * 100 * 40);

    // Without --correction nothing changes.
    let cfg = with_outputs(d.path(), ProcessConfig { trim_adapters: true, ..Default::default() });
    let (a, _) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap();
    assert_eq!(a.trim.bases_corrected, 0);
    assert_eq!(
        fastq_records(&read_output(&d.path().join("o1.fq")))[0].1.as_bytes()[70],
        r1.lines().nth(1).unwrap().as_bytes()[70]
    );
}

#[test]
fn dedup_keeps_the_first_copy_whatever_the_thread_count() {
    let d = tmp();
    let mut text = String::new();
    let mut first: Vec<String> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    // 20 000 reads over 8 000 distinct sequences, in scrambled order.
    for i in 0..20_000u64 {
        let k = (i.wrapping_mul(2_654_435_761) >> 3) % 8_000;
        let name = format!("r{i}");
        if seen.insert(k) {
            first.push(name.clone());
        }
        text.push_str(&format!("@{name}\n{}\n+\n{}\n", dna(k + 1, 80), "I".repeat(80)));
    }
    let input = write(d.path(), "dups.fq", &text);
    let run = |threads, out: &str| {
        let cfg = ProcessConfig {
            dedup: true,
            trim_output: true,
            out1: Some(d.path().join(out).to_str().unwrap().into()),
            ..Default::default()
        };
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| analyze_file(input.to_str().unwrap(), &cfg).unwrap())
    };
    let (s1, s4) = (run(1, "t1.fq"), run(4, "t4.fq"));
    for s in [&s1, &s4] {
        assert_eq!(s.read_count, seen.len() as u64);
        assert_eq!(s.filter.duplicate, 20_000 - seen.len() as u64);
        assert_eq!(s.before_trim.as_deref().unwrap().read_count, 20_000);
    }
    let out1 = read_output(&d.path().join("t1.fq"));
    assert_eq!(out1, read_output(&d.path().join("t4.fq")), "output independent of threads");
    let names: Vec<String> = fastq_records(&out1).into_iter().map(|r| r.0).collect();
    assert_eq!(names, first, "first occurrences kept, in input order");

    // The in-memory (browser) path agrees.
    let cfg = ProcessConfig { dedup: true, trim_output: true, ..Default::default() };
    let (mem, out) = biofastq_a::core::process_bytes(text.as_bytes(), "dups.fq", &cfg, true).unwrap();
    assert_eq!(mem.filter.duplicate, s1.filter.duplicate);
    assert_eq!(String::from_utf8(out.unwrap()).unwrap(), out1);
}

#[test]
fn paired_dedup_needs_both_mates_identical() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    let q = "I".repeat(60);
    let (x, y, z) = (dna(1, 60), dna(2, 60), dna(3, 60));
    for (i, (a, b)) in [(&x, &y), (&x, &y), (&x, &z), (&y, &x), (&x, &y)].into_iter().enumerate() {
        r1.push_str(&format!("@p{i}/1\n{a}\n+\n{q}\n"));
        r2.push_str(&format!("@p{i}/2\n{b}\n+\n{q}\n"));
    }
    let p1 = write(d.path(), "d_R1.fq", &r1);
    let p2 = write(d.path(), "d_R2.fq", &r2);
    let cfg = with_outputs(d.path(), ProcessConfig { dedup: true, ..Default::default() });
    let (a, b) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap();
    assert_eq!((a.read_count, b.read_count), (3, 3));
    assert_eq!((a.filter.duplicate, b.filter.duplicate), (2, 2));
    assert_eq!(a.pair.as_ref().unwrap().pairs_passed, 3);
    let names: Vec<String> = fastq_records(&read_output(&d.path().join("o2.fq"))).into_iter().map(|r| r.0).collect();
    assert_eq!(names, ["p0/2", "p2/2", "p3/2"]);
}

#[test]
fn umi_from_read1_moves_into_both_names() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    for i in 0..50u64 {
        let umi = dna(i + 100, 8);
        let insert = dna(i + 200, 90);
        r1.push_str(&format!("@m{i} 1:N:0:ACGT\n{umi}TT{insert}\n+\n{}\n", "I".repeat(100)));
        r2.push_str(&format!("@m{i} 2:N:0:ACGT\n{}\n+\n{}\n", dna(i + 300, 100), "I".repeat(100)));
    }
    let p1 = write(d.path(), "u_R1.fq", &r1);
    let p2 = write(d.path(), "u_R2.fq", &r2);
    let umi = biofastq_a::types::UmiConfig::parse("read1:8:2").unwrap();
    let cfg = with_outputs(d.path(), ProcessConfig { umi: Some(umi), ..Default::default() });
    let (a, b) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap();
    assert_eq!((a.trim.umi_extracted, b.trim.umi_extracted), (50, 50));
    assert_eq!(a.max_length, 90, "UMI and spacer removed from R1");
    assert_eq!(b.max_length, 100, "R2 untouched");
    let o1 = fastq_records(&read_output(&d.path().join("o1.fq")));
    let o2 = fastq_records(&read_output(&d.path().join("o2.fq")));
    for i in 0..50usize {
        let umi = dna(i as u64 + 100, 8);
        assert_eq!(o1[i].0, format!("m{i}:UMI_{umi} 1:N:0:ACGT"));
        assert_eq!(o2[i].0, format!("m{i}:UMI_{umi} 2:N:0:ACGT"));
        assert_eq!(o1[i].1, dna(i as u64 + 200, 90));
        assert_eq!(o1[i].2.len(), 90);
    }
}

#[test]
fn umi_from_the_index_separates_duplicates() {
    let d = tmp();
    let seq = dna(9, 70);
    let q = "I".repeat(70);
    let text: String = ["AAAA", "CCCC", "AAAA"]
        .iter()
        .enumerate()
        .map(|(i, ix)| format!("@x{i} 1:N:0:{ix}\n{seq}\n+\n{q}\n"))
        .collect();
    let input = write(d.path(), "ix.fq", &text);
    let umi = biofastq_a::types::UmiConfig::parse("index").unwrap();
    let cfg = ProcessConfig {
        umi: Some(umi),
        dedup: true,
        trim_output: true,
        out1: Some(d.path().join("o.fq").to_str().unwrap().into()),
        ..Default::default()
    };
    let s = analyze_file(input.to_str().unwrap(), &cfg).unwrap();
    assert_eq!(s.read_count, 2, "same sequence, different UMI: both kept");
    assert_eq!(s.filter.duplicate, 1);
    let names: Vec<String> = fastq_records(&read_output(&d.path().join("o.fq"))).into_iter().map(|r| r.0).collect();
    assert_eq!(names, ["x0:UMI_AAAA 1:N:0:AAAA", "x1:UMI_CCCC 1:N:0:CCCC"]);
    assert_eq!(s.max_length, 70, "index UMIs leave the read untouched");
}

/// Synthetic paired library for the complexity / error-profile / PhiX tests:
/// 6,000 pairs from 2,000 fragments (three copies each) (150 bp inserts, 100 bp reads, so the
/// mates overlap on R1 cycles 50–99), ENA-style names, every 4th duplicate
/// copy placed 20 px from the fragment's first copy (an optical duplicate),
/// 120 PhiX pairs, and R1 overlap bases alternating Q20 (5% errors) / Q40;
/// R2 is Q40 and error-free. Returns (R1 text, R2 text, optical copies, PhiX pairs).
fn synthetic_library() -> (String, String, u64, u64) {
    let mut x = 0x9E37_79B9u64;
    let mut rnd = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let phix = biofastq_a::core::phix::PHIX174;
    let (mut r1, mut r2) = (String::new(), String::new());
    let mut first_pos: std::collections::HashMap<u64, (u64, u64, u64)> = Default::default();
    let (mut optical, mut phix_pairs, mut copies) = (0u64, 0u64, 0u64);
    for i in 0..6000u64 {
        let (frag, coord) = if i % 50 == 7 {
            phix_pairs += 1;
            let p = (rnd() % 5000) as usize;
            (phix[p..p + 150].to_string(), (1 + rnd() % 60, rnd() % 20_000, rnd() % 20_000))
        } else {
            // Each fragment appears three times (all copies' coordinates are kept).
            let f = (i * 7919) % 2000;
            let fresh = (1101 + rnd() % 60, rnd() % 20_000, rnd() % 20_000);
            let coord = match first_pos.get(&f) {
                None => {
                    first_pos.insert(f, fresh);
                    fresh
                }
                Some(&(t, cx, cy)) => {
                    copies += 1;
                    if copies % 4 == 0 {
                        optical += 1;
                        (t, cx + 20, cy + 20)
                    } else {
                        fresh
                    }
                }
            };
            (dna(10_000 + f, 150), coord)
        };
        let mut a: Vec<u8> = frag.as_bytes()[..100].to_vec();
        let b = revcomp(&frag[50..]);
        let mut qa = vec![b'I'; 100];
        for (k, q) in qa.iter_mut().enumerate().skip(50) {
            if k % 2 == 0 {
                *q = b'5'; // Q20
                if rnd() % 100 < 5 {
                    a[k] = if a[k] == b'A' { b'C' } else { b'A' };
                }
            }
        }
        let (tile, cx, cy) = coord;
        let name = format!("ERR1.{i} HSQ1:7:FC:1:{tile}:{cx}:{cy}");
        r1.push_str(&format!("@{name}/1\n{}\n+\n{}\n", String::from_utf8(a).unwrap(), String::from_utf8(qa).unwrap()));
        r2.push_str(&format!("@{name}/2\n{b}\n+\n{}\n", "I".repeat(100)));
    }
    (r1, r2, optical, phix_pairs)
}

#[test]
fn paired_complexity_error_profile_and_phix() {
    let d = tmp();
    let (t1, t2, optical, phix_pairs) = synthetic_library();
    let p1 = write(d.path(), "lib_R1.fq", &t1);
    let p2 = write(d.path(), "lib_R2.fq", &t2);
    let (p1, p2) = (p1.to_str().unwrap(), p2.to_str().unwrap());
    let run = |n: usize, cfg: &ProcessConfig| {
        rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| analyze_pair(p1, p2, cfg).unwrap())
    };
    let (a, b) = run(4, &ProcessConfig::default());
    let pair = a.pair.as_ref().unwrap();

    // Library complexity: exact while fewer than 2^20 keys are held.
    let c = pair.complexity.as_ref().unwrap();
    let firsts = |t: &str| -> Vec<String> { fastq_records(t).into_iter().map(|r| r.1[..50].to_string()).collect() };
    let truth: std::collections::HashSet<(String, String)> = firsts(&t1).into_iter().zip(firsts(&t2)).collect();
    assert_eq!(c.reads, 6000);
    assert_eq!(c.sampling_rate, 1.0);
    assert_eq!(c.distinct_estimate, truth.len() as u64);
    let o = c.optical.as_ref().unwrap();
    assert_eq!(o.distance, 100, "HiSeq 2000 (unpatterned) distance");
    assert_eq!(o.optical_duplicates, optical);
    assert_eq!(o.duplicates_examined, 6000 - truth.len() as u64);
    // More sequencing would find more molecules, but fewer than one per read.
    let at2 = c.projected(2.0).unwrap();
    assert!(at2 > c.distinct_estimate as f64 && at2 < c.distinct_estimate as f64 + 6000.0, "{at2}");
    assert!(c.library_size.unwrap() >= c.distinct_estimate as f64);
    assert!(a.complexity.is_none() && b.complexity.is_none(), "paired runs report complexity per pair");

    // Error profile: Q40 calls are exact (reference bin), R1 Q20 calls are wrong 5% of the time.
    let e = pair.error_profile.as_ref().unwrap();
    assert_eq!(e.reference_quality, 40);
    let q20 = e.calibration[0].iter().find(|c| c.0 == 20).unwrap();
    assert!((q20.1 - 13.0).abs() < 1.0, "empirical Phred of R1 Q20 calls: {}", q20.1);
    assert!(e.error_pct[1] < 0.05, "R2 is error-free: {}", e.error_pct[1]);
    let subs: u64 = e.substitutions[0].iter().flatten().sum();
    assert!(subs > 0);

    // PhiX: counted in QC, removed with --remove-phix.
    assert_eq!(a.phix_reads, Some(phix_pairs));
    assert_eq!(b.phix_reads, Some(phix_pairs));
    let cfg = with_outputs(d.path(), ProcessConfig { remove_phix: true, ..Default::default() });
    let (fa, fb) = run(2, &cfg);
    assert_eq!(fa.filter.phix, phix_pairs);
    assert_eq!(fb.filter.phix, phix_pairs);
    assert_eq!(fa.read_count, 6000 - phix_pairs);
    assert_eq!(fa.pair.as_ref().unwrap().pairs_passed, 6000 - phix_pairs);

    // ENA / SRA names carry the Illumina name after the accession.
    assert_eq!(a.header.platform, "Illumina (SRA / ENA archive)");
    assert_eq!(a.header.instrument.as_deref(), Some("HSQ1"));
    assert!(a.per_tile_quality.len() > 50);

    // Summary table: the pair's complexity on both rows, each mate's own error rate.
    let tsv = biofastq_a::report::render_tsv(&[&a, &b]);
    let rows: Vec<Vec<&str>> = tsv.lines().map(|l| l.split('\t').collect()).collect();
    let col = |name: &str| rows[0].iter().position(|h| *h == name).unwrap();
    for r in &rows[1..] {
        assert_eq!(r[col("phix_percent")], "2.000");
        assert_eq!(r[col("distinct_percent")], format!("{:.2}", truth.len() as f64 / 60.0));
        assert_ne!(r[col("library_size")], "NA");
    }
    assert!(rows[1][col("overlap_error_percent")].parse::<f64>().unwrap() > 0.5);
    assert!(rows[2][col("overlap_error_percent")].parse::<f64>().unwrap() < 0.05);

    // Identical results with one thread.
    let (a1, b1) = run(1, &ProcessConfig::default());
    let json = |v: &dyn erased::Ser| v.to_json();
    assert_eq!(json(&a1.pair.as_ref().unwrap().complexity), json(&pair.complexity));
    assert_eq!(json(&a1.pair.as_ref().unwrap().error_profile), json(&pair.error_profile));
    assert_eq!((a1.phix_reads, b1.phix_reads), (a.phix_reads, b.phix_reads));
    assert_core_eq(&a1, &a);
    assert_core_eq(&b1, &b);
}

/// JSON comparison helper (NaN-safe: compares the serialised text).
mod erased {
    pub trait Ser {
        fn to_json(&self) -> String;
    }
    impl<T: serde::Serialize> Ser for T {
        fn to_json(&self) -> String {
            serde_json::to_string(self).unwrap()
        }
    }
}

#[test]
fn single_end_complexity_and_umi_keep_tile_statistics() {
    let d = tmp();
    let mut t = String::new();
    let dup = dna(99, 60);
    for i in 0..1000u64 {
        let s = if i % 4 == 0 { dup.clone() } else { dna(1000 + i, 60) };
        t.push_str(&format!("@M001:1:FC:1:{}:{}:{} 1:N:0:ACGT\n{s}\n+\n{}\n", 1101 + i % 3, i, i, "I".repeat(60)));
    }
    let p = write(d.path(), "se.fq", &t);
    let s = analyze_file(p.to_str().unwrap(), &ProcessConfig::default()).unwrap();
    let c = s.complexity.as_ref().unwrap();
    assert_eq!(c.distinct_estimate, s.distinct_fingerprints);
    assert_eq!(c.count_histogram[0], (1, 750), "750 sequences seen once (one seen 250 times)");
    assert_eq!(c.reads, 1000);
    // A UMI appended to the name adds a field; tile statistics still come from the raw name.
    let cfg = with_outputs(
        d.path(),
        ProcessConfig { umi: Some(biofastq_a::types::UmiConfig::parse("read1:6").unwrap()), ..Default::default() },
    );
    let u = analyze_file(p.to_str().unwrap(), &cfg).unwrap();
    assert_eq!(u.per_tile_quality.len(), 3);
    assert_eq!(u.trim.umi_extracted, 1000);
}

/// Reads of `len` bases from both ends of `frag`, running into the adapters.
fn sequence_pair(frag: &str, len: usize, adapters: (&str, &str)) -> (String, String) {
    let read = |s: &str, adapter: &str| format!("{s}{adapter}{}", "A".repeat(len)).chars().take(len).collect();
    (read(frag, adapters.0), read(&revcomp(frag), adapters.1))
}

const TRUSEQ: (&str, &str) = ("AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT");

fn path_in(d: &Path, name: &str) -> String {
    d.join(name).to_str().unwrap().to_string()
}

fn with_threads<T: Send>(n: usize, f: impl FnOnce() -> T + Send) -> T {
    rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(f)
}

#[test]
fn merging_rebuilds_the_fragments() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    let (mut fragments, mut unmerged) = (Vec::new(), Vec::new());
    for i in 0..3000u64 {
        // Inserts of 40-169 bp overlap by at least 30 bp with 100 bp reads; every tenth is too long.
        let insert = if i % 10 == 9 { 300 } else { 40 + (i as usize * 7) % 130 };
        let frag = dna(i + 1, insert);
        let (a, b) = sequence_pair(&frag, 100, TRUSEQ);
        r1.push_str(&format!("@p{i}/1 lib=x\n{a}\n+\n{}\n", "5".repeat(100)));
        r2.push_str(&format!("@p{i}/2 lib=x\n{b}\n+\n{}\n", "I".repeat(100)));
        if insert == 300 {
            unmerged.push((format!("p{i}/1 lib=x"), a));
        } else {
            fragments.push((format!("p{i} lib=x"), frag));
        }
    }
    let p1 = write(d.path(), "m_R1.fq", &r1);
    let p2 = write(d.path(), "m_R2.fq", &r2);
    let run = |threads: usize| {
        let cfg = ProcessConfig {
            merge: true,
            merged_out: Some(path_in(d.path(), &format!("merged{threads}.fq.gz"))),
            ..with_outputs(d.path(), ProcessConfig::default())
        };
        with_threads(threads, || analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap())
    };
    let (a, b) = run(1);
    let out = read_output(&d.path().join("merged1.fq.gz"));
    let merged = fastq_records(&out);
    assert_eq!(merged.len(), 2700);
    for ((name, seq, qual), (id, frag)) in merged.iter().zip(&fragments) {
        assert_eq!((name, seq), (id, frag));
        // Q20 where only R1 reaches, Q40 wherever R2 was read.
        let r1_only = frag.len().saturating_sub(100);
        assert_eq!(*qual, format!("{}{}", "5".repeat(r1_only), "I".repeat(frag.len() - r1_only)));
    }
    let o1 = fastq_records(&read_output(&d.path().join("o1.fq")));
    let o2 = fastq_records(&read_output(&d.path().join("o2.fq")));
    assert_eq!(o1.iter().map(|r| (r.0.clone(), r.1.clone())).collect::<Vec<_>>(), unmerged);
    assert_eq!(o2.len(), 300);

    let pair = a.pair.as_ref().unwrap();
    let m = pair.merged.as_ref().unwrap();
    assert_eq!((m.pairs, m.conflicts, pair.pairs_passed), (2700, 0, 3000));
    assert_eq!(m.bases, fragments.iter().map(|f| f.1.len() as u64).sum::<u64>());
    assert_eq!(pair.merged_pct(), Some(90.0));
    // The per-mate statistics describe every passing pair, merged or not.
    assert_eq!((a.read_count, b.read_count), (3000, 3000));
    assert_eq!((a.extra_outputs[0].kind, a.extra_outputs[0].reads), ("merged", 2700));

    run(4);
    assert_eq!(out, read_output(&d.path().join("merged4.fq.gz")), "output independent of threads");
}

#[test]
fn every_read_ends_up_in_exactly_one_file() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    let mut input = std::collections::HashMap::new();
    for i in 0..2000u64 {
        // Every fifth pair repeats an earlier one.
        let key = if i % 5 == 4 { i - 4 } else { i };
        let frag = dna(key + 1, if key % 2 == 0 { 120 } else { 400 });
        let (a, b) = sequence_pair(&frag, 100, TRUSEQ);
        // Low quality: R1 of every 7th, R2 of every 11th fragment (both for 77).
        let q = |bad: bool| (if bad { "&" } else { "I" }).repeat(100);
        let (qa, qb) = (q(key % 7 == 0), q(key % 11 == 0));
        r1.push_str(&format!("@p{i}/1\n{a}\n+\n{qa}\n"));
        r2.push_str(&format!("@p{i}/2\n{b}\n+\n{qb}\n"));
        input.insert(format!("p{i}/1"), (a, qa));
        input.insert(format!("p{i}/2"), (b, qb));
    }
    let p1 = write(d.path(), "e_R1.fq", &r1);
    let p2 = write(d.path(), "e_R2.fq", &r2);
    let run = |threads: usize| {
        let cfg = ProcessConfig {
            merge: true,
            dedup: true,
            min_avg_quality: 20,
            merged_out: Some(path_in(d.path(), &format!("m{threads}.fq"))),
            unpaired_out: Some(path_in(d.path(), &format!("u{threads}.fq"))),
            failed_out: Some(path_in(d.path(), &format!("f{threads}.fq"))),
            ..with_outputs(d.path(), ProcessConfig::default())
        };
        with_threads(threads, || analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap())
    };
    let (a, _) = run(1);
    let read = |name: &str| fastq_records(&read_output(&d.path().join(name)));
    let (merged, unpaired, failed) = (read("m1.fq"), read("u1.fq"), read("f1.fq"));

    let mut seen: Vec<String> = Vec::new();
    seen.extend(merged.iter().flat_map(|r| [format!("{}/1", r.0), format!("{}/2", r.0)]));
    seen.extend(["o1.fq", "o2.fq"].iter().flat_map(|f| read(f)).map(|r| r.0));
    seen.extend(unpaired.iter().map(|r| r.0.clone()));
    seen.extend(failed.iter().map(|r| r.0.split(' ').next().unwrap().to_string()));
    seen.sort();
    let mut all: Vec<String> = input.keys().cloned().collect();
    all.sort();
    assert_eq!(seen, all, "each read exactly once");

    // Expected routing, from the way the input was built.
    let good = |i: u64| (!i.is_multiple_of(7), !i.is_multiple_of(11));
    let first_copies = (0..2000u64).filter(|i| i % 5 != 4);
    let singles = first_copies.filter(|&i| good(i).0 != good(i).1).count();
    assert_eq!(unpaired.len(), singles);
    for (name, seq, qual) in &failed {
        let (id, reason) = name.split_once(" filter=").unwrap();
        assert_eq!((seq, qual), (&input[id].0, &input[id].1), "failed reads are written unmodified");
        let i: u64 = id[1..id.len() - 2].parse().unwrap();
        let key = if i % 5 == 4 { i - 4 } else { i };
        let (g1, g2) = good(key);
        let (own, mate) = if id.ends_with("/1") { (g1, g2) } else { (g2, g1) };
        let expected = match (own, mate) {
            (true, true) => "duplicate",
            (true, false) => "mate_filtered",
            (false, _) => "low_quality",
        };
        assert_eq!(reason, expected, "{id}");
        assert!(i % 5 == 4 || !own, "{id}: only bad reads and later copies fail");
    }
    let counts: Vec<(&str, u64)> = a.extra_outputs.iter().map(|o| (o.kind, o.reads)).collect();
    let n = |v: &Vec<_>| v.len() as u64;
    assert_eq!(counts, [("merged", n(&merged)), ("unpaired", n(&unpaired)), ("failed", n(&failed))]);

    run(4);
    for f in ["m", "u", "f"] {
        let (x, y) = (read(&format!("{f}1.fq")), read(&format!("{f}4.fq")));
        assert_eq!(x, y, "{f}: output independent of threads");
    }
}

#[test]
fn failed_single_end_reads_are_written_unmodified() {
    let d = tmp();
    let cfg = ProcessConfig {
        trim_adapters: true,
        min_avg_quality: 25,
        failed_out: Some(path_in(d.path(), "failed.fq.gz")),
        ..Default::default()
    };
    let f = analyze_file(SAMPLE, &cfg).unwrap();
    let failed = fastq_records(&read_output(&d.path().join("failed.fq.gz")));
    assert!(f.reads_filtered > 0);
    assert_eq!(failed.len() as u64, f.reads_filtered);
    assert_eq!(f.extra_outputs[0].reads, f.reads_filtered);
    assert!(f.trim_output_path.is_none(), "passing reads are only written when asked for");
    let input: std::collections::HashMap<_, _> =
        fastq_records(&std::fs::read_to_string(SAMPLE).unwrap()).into_iter().map(|r| (r.0, (r.1, r.2))).collect();
    let mut low_quality = 0;
    for (name, seq, qual) in failed {
        let (id, reason) = name.rsplit_once(" filter=").unwrap();
        assert_eq!(input[id], (seq, qual));
        low_quality += (reason == "low_quality") as u64;
    }
    assert_eq!(low_quality, f.filter.low_quality);
}

#[test]
fn unknown_adapters_are_found_from_read_through() {
    let d = tmp();
    let own = ("GTCAGTTACCGATCCATTGCAAGTCCTAGACT", "CTTGACCAGTAGGCATTCGATACCGGTATTGC");
    let report = |adapters, custom: Vec<Vec<u8>>| {
        let (mut r1, mut r2) = (String::new(), String::new());
        for i in 0..400u64 {
            let (a, b) = sequence_pair(&dna(i + 1, if i % 4 == 0 { 60 } else { 150 }), 100, adapters);
            r1.push_str(&format!("@p{i}/1\n{a}\n+\n{}\n", "I".repeat(100)));
            r2.push_str(&format!("@p{i}/2\n{b}\n+\n{}\n", "I".repeat(100)));
        }
        let p1 = write(d.path(), "a_R1.fq", &r1);
        let p2 = write(d.path(), "a_R2.fq", &r2);
        let cfg = ProcessConfig { custom_adapters: custom, ..Default::default() };
        analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap()
    };
    let suggests = |f: &FileStats, adapter: &str| {
        let option = format!("--trim --adapter {adapter}");
        biofastq_a::report::suggest_parameters(f).iter().any(|s| s.option == option)
    };

    let (a, b) = report(own, vec![]);
    let pair = a.pair.as_ref().unwrap();
    let rt = pair.read_through.as_ref().unwrap();
    assert_eq!((rt.pairs, pair.read_through_pct()), (100, Some(25.0)));
    let found = rt.adapters.each_ref().map(|x| x.as_ref().unwrap());
    assert_eq!((found[0].sequence.as_str(), found[1].sequence.as_str()), own);
    assert!(found.iter().all(|x| x.known_as.is_none()));
    assert!(suggests(&a, own.0) && suggests(&b, own.1));

    // Known (built-in or given) adapters are named and need no suggestion.
    let (a, _) = report(TRUSEQ, vec![]);
    let rt = a.pair.as_ref().unwrap().read_through.clone().unwrap();
    let names = rt.adapters.map(|x| x.unwrap().known_as.unwrap());
    assert_eq!(names, ["Illumina TruSeq Read 1", "Illumina TruSeq Read 2"]);
    let (a, b) = report(own, vec![own.0.into(), own.1.into()]);
    assert!(!suggests(&a, own.0) && !suggests(&b, own.1));
}

#[test]
fn umi_is_kept_out_of_merged_reads_and_inferred_adapters() {
    let d = tmp();
    let (mut r1, mut r2) = (String::new(), String::new());
    let mut expected = Vec::new();
    for i in 0..200u64 {
        // R1 starts with a 6 bp UMI and a 2 bp spacer; R2 reads through both before its adapter.
        let (umi, frag) = (dna(i + 5000, 6), dna(i + 1, 50));
        let (a, b) = sequence_pair(&format!("{umi}TT{frag}"), 100, TRUSEQ);
        r1.push_str(&format!("@p{i}/1\n{a}\n+\n{}\n", "I".repeat(100)));
        r2.push_str(&format!("@p{i}/2\n{b}\n+\n{}\n", "I".repeat(100)));
        expected.push((format!("p{i}:UMI_{umi}"), frag));
    }
    let p1 = write(d.path(), "u_R1.fq", &r1);
    let p2 = write(d.path(), "u_R2.fq", &r2);
    let cfg = ProcessConfig {
        merge: true,
        merged_out: Some(path_in(d.path(), "m.fq")),
        umi: Some(biofastq_a::types::UmiConfig::parse("read1:6:2").unwrap()),
        ..with_outputs(d.path(), ProcessConfig::default())
    };
    let (a, _) = analyze_pair(p1.to_str().unwrap(), p2.to_str().unwrap(), &cfg).unwrap();
    let merged = fastq_records(&read_output(&d.path().join("m.fq")));
    assert_eq!(merged.into_iter().map(|r| (r.0, r.1)).collect::<Vec<_>>(), expected);
    let adapters = a.pair.unwrap().read_through.unwrap().adapters.map(|x| x.unwrap().sequence);
    assert_eq!(adapters, [&TRUSEQ.0[..32], &TRUSEQ.1[..32]]);
}
