<div align="center">

<img src="logo.png" width="180" alt="BioFastq-A logo"/>

# BioFastq-A

**Fast FASTQ/FASTA quality control, trimming and reporting, written in Rust**

[![CI](https://github.com/DilaDeniz/BioFastq-a/actions/workflows/ci.yml/badge.svg)](https://github.com/DilaDeniz/BioFastq-a/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Rust](https://img.shields.io/badge/rust-1.88%2B-orange.svg)](https://www.rust-lang.org)
[![Version](https://img.shields.io/badge/version-2.4.0-blue.svg)](CHANGELOG.md)
[![Bioconda](https://img.shields.io/conda/dn/bioconda/biofastq-a.svg?label=Bioconda)](https://anaconda.org/bioconda/biofastq-a)

One self-contained binary · no Java, no Python · also runs [in the browser](https://diladeniz.github.io/BioFastq-a/)

</div>

---

BioFastq-A reads FASTQ or FASTA (plain, gzip/BGZF, bzip2, xz, zstd or stdin) and in a single pass:

- computes the FastQC module set with pass/warn/fail calls, plus N50/N90, expected errors, k-mer enrichment, Illumina tile/lane/barcode statistics, paired-end insert sizes and ONT run statistics;
- optionally trims and filters the reads (adapters, paired-end overlap, poly-G/X, sliding-window and per-base quality, hard trims, length, N, mean quality, expected errors, complexity), corrects bases in the R1/R2 overlap, removes duplicates and moves UMIs into read names, reporting statistics both before and after;
- writes a self-contained interactive HTML report, JSON (schema v2), a TSV summary and MultiQC custom content, and suggests trimming options from what it found;
- shows a live terminal dashboard, or a progress line in scripts.

## Contents

[Benchmarks](#benchmarks) · [Install](#installation) · [Quick start](#quick-start) · [Options](#command-line-options) · [Outputs](#output-files) · [QC modules](#qc-modules) · [Trimming](#trimming-and-filtering) · [Browser version](#browser-version-webassembly) · [Pipelines](#pipeline-integration) · [How it works](#how-it-works) · [Development](#development)

---

## Benchmarks

Synthetic gzipped FASTQ, 1,000,000 reads × 150 bp, 4 vCPU (Linux x86-64), best of several runs, warm cache.
Produced with [`benchmark.sh`](benchmark.sh).

| Command | Wall time | Peak memory |
|---|---:|---:|
| **biofastq-a** (QC) | **0.96 s** | **156 MB** |
| fastp 0.23.4 `-A -G -Q -L` (QC; also rewrites the reads) | 4.48 s | 1,346 MB |
| **biofastq-a `--trim`** (adapters, length filter, gzip output) | **1.98 s** | **228 MB** |
| **biofastq-a `--trim --cut-right --poly-g`** | **2.13 s** | **234 MB** |
| fastp 0.23.4 (default trimming, gzip output) | 6.68 s | 1,829 MB |

Real paired-end data: the first 2,000,000 read pairs of NA12878 (ERR194147, HiSeq 2000, 2 × 101 bp, 293 MB gzipped),
same machine (`./benchmark.sh` with `READS=2000000`):

| Command | Wall time | Peak memory |
|---|---:|---:|
| **biofastq-a `--in2`** (QC, insert sizes) | **2.27 s** | **461 MB** |
| fastp 0.23.4 `-A -G -Q -L` | 7.00 s | 1,985 MB |
| **biofastq-a `--in2 --trim`** (adapters + overlap trimming) | **5.25 s** | **557 MB** |
| fastp 0.23.4 (default trimming, `--detect_adapter_for_pe`) | 11.20 s | 2,065 MB |
| **biofastq-a `--in2 --trim --correction --dedup`** | **5.20 s** | **542 MB** |
| fastp 0.23.4 `--correction --dedup` | 9.74 s | 5,081 MB |

Both tools write gzip level 4 with libdeflate, so the trimmed outputs are the same size (within 0.5 %).

Version 2.4.0 against 2.3.1 on the same machine and data (runs interleaved):

| Mode | v2.3.1 | v2.4.0 | Speed-up |
|---|---:|---:|---:|
| Plain FASTQ, QC | 1.29 s | 0.48 s | 2.7× |
| gzip FASTQ, QC | 2.67 s | 0.99 s | 2.7× |
| `--trim` | 11.96 s | 2.36 s | 5.1× |
| `--fast` (plain) | 1.12 s | 0.24 s | 4.7× |

Reproduce with `./benchmark.sh your.fastq.gz` (single-end), `./benchmark.sh R1.fq.gz R2.fq.gz` (paired-end), or
`./benchmark.sh` with no arguments to stream a subsample of NA12878 (ERR194147) from ENA. fastp and FastQC are
included when installed.

---

## Installation

### Bioconda

```bash
conda install -c bioconda biofastq-a
```

### Prebuilt binaries

Each [release](https://github.com/DilaDeniz/BioFastq-a/releases) has binaries for Linux (x86-64 glibc and static
musl, aarch64), macOS (Intel, Apple silicon) and Windows, with SHA-256 checksums.

### Docker

```bash
docker pull ghcr.io/diladeniz/biofastq-a:latest
docker run --rm -v "$PWD":/data ghcr.io/diladeniz/biofastq-a sample.fastq.gz
# or build it yourself
docker build -t biofastq-a .
```

### From source

Requires [Rust 1.88 or newer](https://rustup.rs) and a C compiler (for the bzip2/xz/zstd decoders).

```bash
git clone https://github.com/DilaDeniz/BioFastq-a.git
cd BioFastq-a
cargo build --release          # → target/release/biofastq-a
bash install.sh                # copy to /usr/local/bin (or: bash install.sh ~/bin)
```

For a binary tuned to your own CPU only (not for distribution):
`RUSTFLAGS="-C target-cpu=native" cargo build --release`.

Shell completions: `biofastq-a --completions bash > ~/.local/share/bash-completion/completions/biofastq-a`
(also `zsh`, `fish`, `powershell`, `elvish`).

---

## Quick start

```bash
biofastq-a sample.fastq.gz                            # live dashboard, then reports in .
biofastq-a *.fastq.gz --headless -o qc/               # batch: one report per file + batch_report.html
biofastq-a R1.fq.gz --in2 R2.fq.gz --trim --poly-g    # paired-end trimming
biofastq-a --paired *_R1_*.fq.gz *_R2_*.fq.gz -o qc/  # pair many files by name
biofastq-a reads.fq.gz --trim --cut-right --min-length 50 --max-ee 2
biofastq-a R1.fq.gz --in2 R2.fq.gz --trim --correction --dedup   # overlap correction + pair dedup
biofastq-a R1.fq.gz --in2 R2.fq.gz --umi read1:8:2 --trim        # 8 bp UMI + 2 bp spacer → read names
zcat run.fq.gz | biofastq-a - --headless              # stdin
biofastq-a ont.fastq.gz --min-length 1000 --min-quality 10 --trim   # long reads (auto-detected)
biofastq-a a.fq.gz b.fq.gz --compare                  # overlay samples in comparison.html
biofastq-a *.fq.gz --headless --tsv --multiqc --fail-on fail        # CI gate, exit status 2 on FAIL
```

Without a terminal (pipes, cron, CI, Docker) the dashboard is replaced by a progress line on stderr. Press `q` or
Ctrl-C to cancel a run (exit status 130). A finished run prints a summary with suggested options (`biofastq-a test_data/sample.fastq --headless -o qc`):

```
  sample.fastq  [FASTQ]  FAIL
    Reads        700
    Bases        94.91 Kb
    Length       mean 135.6 · min 31 · max 150 · N50 150 · N90 113
    GC           49.84%
    Quality      mean Q33.5 · error-weighted Q18.9 · ≥Q20 95.0% · ≥Q30 91.3% (bases)
    Adapters     14.29% of reads · max curve 14.29%
    Duplication  0.0% (exact)
    Flags        Per-sequence GC content (warn), Sequence length (warn), Adapter content (fail), Per-tile quality (fail)
    Suggested:
      --trim                             14.3% of reads reach adapter sequence (mostly Illumina TruSeq Read 1)
      --min-quality 20                   7.1% of reads have a mean quality below Q20
      --max-ee 3                         7.1% of reads carry ≥ 5 expected errors

  HTML report    qc/sample_report.html
  JSON report    qc/sample_report.json
```

---

## Command-line options

`biofastq-a --help` lists everything. Inputs are positional; compression and FASTQ/FASTA are detected from the file
contents, not the extension.

### Input

| Option | Description |
|---|---|
| `FILE...` | FASTQ/FASTA files: plain, gzip/BGZF, bzip2, xz or zstd. `-` reads stdin. |
| `--in2 FILE` | Paired-end mode: R2 file (the single positional file is R1). |
| `--paired` | Pair the inputs by name (`S1_R1` ↔ `S1_R2`, `x_1.fq` ↔ `x_2.fq`) and run each pair in paired-end mode. |
| `--max-reads N` | Analyse only the first N reads (pairs) of each input. |
| `--phred64` / `--phred33` | Force the quality encoding (default: detected from the data). |
| `--long-read` | Force long-read mode. Detected automatically from ONT headers or a median length above 1 kb. |
| `--strict` | Abort on the first malformed record. By default malformed records are skipped and counted. |

### Output

| Option | Description |
|---|---|
| `-o, --output-dir DIR` | Directory for reports and processed reads (default `.`). |
| `--no-html`, `--no-json` | Skip the HTML or JSON report. |
| `--tsv` | Tab-separated summary, one row per file. |
| `--multiqc` | MultiQC custom-content file. |
| `--compare` | `comparison.html` with all inputs overlaid (needs at least 2 files). |
| `--fail-on warn\|fail` | Exit with status 2 if any QC module reaches this level. |
| `--headless` | No terminal dashboard (automatic when stdout is not a terminal). |
| `-q, --quiet` | Errors only (implies `--headless`). |
| `-t, --threads N` | Worker threads (default: all cores). |

### QC modules

| Option | Skips |
|---|---|
| `--no-kmer` | k-mer enrichment |
| `--no-duplication` | duplication rate and level histogram |
| `--no-per-tile` | Illumina header parsing: tiles, lanes, barcodes, chastity filter |
| `--no-overrep` | overrepresented sequences |
| `--no-adapter` | adapter detection |
| `--fast` | all of the above except adapters |

### Trimming and filtering

| Option | Description |
|---|---|
| `--trim` | Clip adapters and write processed reads to `<sample>_trimmed.fastq.gz`. |
| `--out1 FILE`, `--out2 FILE` | Output paths for processed reads (`.gz` → gzip, `-` → stdout). `--out1` alone also enables output. |
| `--compression-level N` | gzip level of processed reads, 0–9 (default 4). |
| `--adapter SEQ` | Extra adapter to detect and trim (repeatable, ≥ 6 bp of A/C/G/T/N). |
| `--adapter-min-overlap N` | Shortest partial adapter trimmed at the 3′ end (default 5; 0 = full matches only). |
| `--trim-front N`, `--trim-tail N` | Remove N bases from every read's 5′ / 3′ end. |
| `--cut-front`, `--cut-tail`, `--cut-right` | Sliding-window quality trimming (5′ end, 3′ end, or cut at the first bad window). |
| `--window-size N`, `--window-quality Q` | Window for the `--cut-*` options (default 4 bp, Q20). |
| `--poly-g [N]` | Trim poly-G tails of at least N bp (default 10): no-signal calls on two-colour instruments (NovaSeq, NextSeq, iSeq). |
| `--poly-x [N]` | Trim any homopolymer tail of at least N bp (default 10). |
| `--quality-trim Q` | Trim 3′ bases with Phred below Q. |
| `--overlap-len N`, `--overlap-diff N` | Paired-end overlap detection: minimum overlap (default 30) and maximum mismatches (default 5). |
| `--correction` | Paired-end: where R1 and R2 disagree inside their overlap and one call is Q≥30 while the other is Q≤15, replace the weak call with the confident one. |
| `--umi LOC:LEN[:SKIP]` | Move a UMI into the read name (`name:UMI_ACGTACGT`): `read1:8` / `read2:8` take the first 8 bases of R1 / R2 and remove them (plus `SKIP` spacer bases); `index` uses the index of the Illumina header. In paired-end mode both mates get the UMI. |
| `--umi-prefix TEXT` | Text before the UMI in the name (default `UMI`; empty for `name:ACGT`). |
| `--dedup` | Remove exact duplicates: the first read (pair) with a given sequence is kept, later identical ones are dropped. With `--umi index` the UMI is part of the identity. |
| `--min-length N`, `--max-length N` | Length limits after trimming (`--min-length` defaults to 20 when processing). |
| `--min-quality Q` | Discard reads whose mean Phred is below Q. |
| `--max-n N` | Discard reads with more than N uncalled bases. |
| `--max-ee E` | Discard reads with more than E expected errors (Σ 10^(−Q/10)). |
| `--low-complexity [PCT]` | Discard reads in which fewer than PCT % of bases differ from the next one (default 30). |

---

## Output files

Written to `--output-dir`:

| File | When | Content |
|---|---|---|
| `<sample>_report.html` | always (unless `--no-html`) | Interactive, self-contained report: no network access needed. |
| `<sample>_report.json` | always (unless `--no-json`) | All metrics, schema version 2. |
| `<input>_trimmed.fastq.gz` | `--trim` / `--out1` | Processed reads, one file per input (and mate), or the `--out1`/`--out2` paths. |
| `batch_report.html`, `batch_report.json` | several samples | Overview table with links to each report. |
| `comparison.html` | `--compare` | All samples overlaid in each chart. |
| `<run>_summary.tsv` | `--tsv` | One row per file: reads, bases, lengths, N50, GC, quality, Q20/Q30, adapters, duplication, filtered reads, status, flagged modules. |
| `<run>_mqc.json` | `--multiqc` | MultiQC custom content (General Statistics columns). |

`<sample>` is the file name without sequence and compression extensions; a pair uses the common prefix of both
names (`S1_R1.fq.gz` + `S1_R2.fq.gz` → `S1`).

### JSON

```jsonc
{
  "tool": "BioFastq-A", "version": "2.4.0", "schema_version": 2,
  "generated": "2026-12-14 21:58:02", "processing_time_seconds": 1.37, "command": "biofastq-a bench_1m.fastq.gz",
  "files": [{
    "sample": "bench_1m", "file_path": "bench_1m.fastq.gz", "format": "FASTQ (gzip)", "phred_offset": 33,
    "status": "fail",
    "module_status": { "Per-base quality": "pass", "Adapter content": "warn", "Per-sequence GC content": "fail", … },
    "summary": { "reads": 1000000, "bases": 150000000, "mean_length": 150.0, "median_length": 150,
                 "n50": 150, "n90": 150, "gc_percent": 51.51, "n_percent": 0.0, "mean_quality": 31.02,
                 "error_weighted_quality": 28.82, "q20_bases_percent": 100.0, "q30_bases_percent": 62.67,
                 "adapter_reads_percent": 9.54, "max_adapter_content_percent": 9.52, "duplication_percent": 4.73, … },
    "before_processing": { … },     // raw statistics, when reads were processed
    "trimming": { … }, "filtering": { … },
    "distributions": { … },         // per-position quality and content, length, GC, expected errors, duplication levels, …
    "adapters": [ … ], "overrepresented_sequences": [ … ], "kmers": [ … ],
    "header": { … }, "lanes": [ … ], "duplication": { … }
  }]
}
```

Keys from v2.3 (`read_count`, `average_phred_quality`, `gc_content_percent`, `q30_reads_percent`, `n50`, …) are still
present.

---

## QC modules

Each module gets a pass/warn/fail call (FastQC-like thresholds; long-read data uses ONT-appropriate ones).

| Module | What is measured |
|---|---|
| Per-base quality | Mean, median and quartiles of Phred per position. |
| Per-sequence quality | Histogram of per-read mean quality. |
| Per-base sequence content | A/C/G/T/N % per position. |
| Per-sequence GC content | Per-read GC histogram against the fitted normal distribution. |
| N content | % N per position. |
| Sequence length | Length distribution, N50/N90, median. |
| Duplication level | Exact duplicate rate for up to 2 M distinct sequences, then a HyperLogLog estimate (≈ 0.8 % error); duplication-level histogram from the first 200 k reads. |
| Overrepresented sequences | Sequences above max(0.1 %, 99th percentile), with the matching adapter or “No hit”. |
| Adapter content | Cumulative adapter curve per position, per-adapter counts. |
| Per-tile quality | Mean quality per Illumina tile relative to the run (CASAVA 1.8+ headers). |

Also reported: Q10/Q20/Q30 base fractions, error-weighted mean quality, the expected-errors distribution,
5-mer observed/expected enrichment, lanes, index/barcode frequencies, chastity-filtered reads, paired-end insert
sizes and overlap rate, and for ONT data read length versus quality, reads over time and channel occupancy.

### Built-in adapters

| Name | Sequence |
|---|---|
| Illumina TruSeq Read 1 | `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` |
| Illumina TruSeq Read 2 | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` |
| Illumina Nextera | `CTGTCTCTTATACACATCT` |
| Illumina Small RNA 3′ | `TGGAATTCTCGGGTGCCAAGG` |
| MGI/DNBSEQ Read 1 | `AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA` |
| MGI/DNBSEQ Read 2 | `AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG` |
| Poly-A / Poly-T | 22 × A / 22 × T |
| ONT Ligation (SQK-LSK) | `AATGTACTTCGTTCAGTTACGTATTGCT` |
| ONT PCR (SQK-PCS) | `ACTTGCCTGTCGCTCTATCTTC` |
| ONT Rapid (SQK-RAD) | `GCTTGGGTGTTTAACCTTTTTTCGCAACGGGT` |

Illumina and MGI adapters are also trimmed when only their first `--adapter-min-overlap` bases reach the 3′ end.

---

## Trimming and filtering

All steps run in one pass per read, in this order:

0. UMI extraction (`--umi`), then, for pairs, overlap detection and overlap base correction (`--correction`);
1. paired-end overlap cut: when the insert is shorter than the read, both mates are cut to the insert size, which
   removes adapter read-through without needing its sequence;
2. hard trims (`--trim-front`, `--trim-tail`);
3. sliding-window quality trims (`--cut-front`, `--cut-right`, `--cut-tail`);
4. poly-G tail (`--poly-g`);
5. 3′ per-base quality trim (`--quality-trim`);
6. adapter clipping (`--trim`), including partial adapters at the 3′ end;
7. poly-X tail (`--poly-x`);
8. filters: length, N count, mean quality, expected errors, complexity. In paired-end mode a pair is kept only if
   both mates pass;
9. duplicate removal (`--dedup`).

`--dedup` compares 64-bit fingerprints of the raw sequence (R1 and R2 together for pairs). Duplicates are marked in
input order before the parallel stage, so the first copy is always the one kept and the output does not depend on
the thread count; identical reads are trimmed identically, so a kept copy is never lost to a filter while a later
copy survives. Memory is about 16 bytes per distinct read (about 1.6 GB for 100 million distinct pairs).
`--correction`, `--dedup` and `--umi` change the reads, so like `--trim` they write processed reads.

When any processing option is given, the report's main statistics describe the processed reads and a
before/after table shows the raw values, the trimming counts and the reasons reads were filtered.

---

## Browser version (WebAssembly)

**<https://diladeniz.github.io/BioFastq-a/>**: drop one or more FASTQ/FASTA files (plain or `.gz`) and get the same
report as the CLI. Nothing is uploaded; the analysis runs in a Web Worker on your machine.

The browser build compiles the same analysis core as the CLI. A [parity test](wasm/tests/parity.mjs) run in CI
runs the CLI with the command line the page generates and checks that both produce identical JSON reports and
byte-identical processed reads. The page also offers:

- presets and processing options (adapter, poly-G and quality trimming, length / expected-error filters,
  duplicate removal, UMI extraction, read limit);
- a download of the trimmed reads, plus the HTML, JSON, TSV and MultiQC outputs;
- the equivalent `biofastq-a` command line, to repeat the run on a server;
- a queue for several files and a combined TSV.

On the 1M-read gzip file above, the browser build takes about 3 s for QC and 6 s with trimming (single thread).
Files are held in memory, so for multi-GB runs prefer the CLI or set *Max reads*. Not available in the browser:
bzip2/xz/zstd input, paired-end mode and multi-threading.

Build it yourself:

```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130   # must match wasm/Cargo.toml
./wasm/build.sh                                    # → docs/pkg/
cd docs && python3 -m http.server 8080             # open http://localhost:8080
```

The module can also be used directly from JavaScript:

```js
import init, { Analysis } from './pkg/biofastq_a_wasm.js';
await init();
const a = new Analysis(bytes, 'S1.fastq.gz', JSON.stringify({ trim: true, polyG: 10, minLength: 30 }));
const report = a.html();          // also a.json(), a.tsv(), a.multiqc(), a.summary()
const reads = a.outputGzip(4);    // Uint8Array with the processed reads
```

---

## Pipeline integration

### Snakemake

```python
rule biofastq:
    input:  r1="data/{s}_R1.fastq.gz", r2="data/{s}_R2.fastq.gz"
    output:
        r1="trimmed/{s}_R1.fastq.gz", r2="trimmed/{s}_R2.fastq.gz",
        html="qc/{s}_report.html", json="qc/{s}_report.json"
    threads: 8
    shell:
        "biofastq-a {input.r1} --in2 {input.r2} --trim --poly-g --cut-right "
        "--out1 {output.r1} --out2 {output.r2} -t {threads} -o qc --headless"
```

### Nextflow

```groovy
process BIOFASTQ {
    tag "$id"
    cpus 8
    input:  tuple val(id), path(r1), path(r2)
    output:
        tuple val(id), path("${id}_R{1,2}.trimmed.fq.gz"), emit: reads
        path "*_report.{html,json}",                      emit: reports
        path "*_mqc.json",                                 emit: multiqc
    script:
    """
    biofastq-a $r1 --in2 $r2 --trim --poly-g \\
        --out1 ${id}_R1.trimmed.fq.gz --out2 ${id}_R2.trimmed.fq.gz \\
        -t $task.cpus --multiqc --headless
    """
}
```

### MultiQC

```bash
biofastq-a data/*.fastq.gz --headless --multiqc -o qc/
multiqc qc/
```

### Quality gate in CI

```bash
biofastq-a run/*.fastq.gz --headless --tsv --fail-on fail -o qc/ || echo "QC failed"
```

Exit status: 0 success · 1 error (unreadable file, invalid option, …) · 2 a module reached the `--fail-on` level ·
130 cancelled.

---

## How it works

- **One analysis core.** `src/core` analyses a chunk of records and merges chunk results in input order. The
  native engine runs it in parallel; the WebAssembly build runs the same code sequentially. Tests check that both
  produce identical statistics and output.
- **Parallel without reordering.** A reader thread produces batches of records; each batch is split into chunks
  processed on all cores (rayon). Results, including the gzip-compressed output (libdeflate, written as independent
  gzip members), are merged in order, so output order and statistics do not depend on the thread count.
- **Zero-copy input.** Plain FASTQ is memory-mapped and records are byte ranges into the map. Compressed input is
  streamed through multi-member gzip (zlib-rs), bzip2, xz or zstd decoders on a dedicated decompression thread,
  so parsing never waits on inflate and memory stays bounded for any file size.
- **Single pass, constant memory.** Duplication uses an exact fingerprint set up to 2 M distinct sequences and then
  switches to a mergeable HyperLogLog sketch; overrepresented sequences, the duplication-level histogram and the
  quality-versus-length scatter use bounded samples.
- **Fast inner loops.** Adapters are matched with one Aho-Corasick automaton for all sequences (and the raw-read hit
  is reused when trimming), line scanning uses SIMD `memchr`, paired-end overlap detection compares 8 bases per
  word, and per-position statistics are flat arrays with packed base counters.

---

## Development

```bash
cargo test                                  # unit, engine and CLI tests
cargo clippy --all-targets -- -D warnings
cargo fmt --all
./wasm/build.sh && node wasm/tests/parity.mjs docs/pkg target/release/biofastq-a test_data/sample.fastq
```

The library (`biofastq_a`) can be used from other Rust code:

```rust
let stats = biofastq_a::engine::analyze_file("reads.fq.gz", &Default::default())?;
println!("{} reads, Q30 {:.1}%", stats.read_count, stats.q30_pct());
```

See [CONTRIBUTING.md](CONTRIBUTING.md) and [CHANGELOG.md](CHANGELOG.md).

---

## Support

If you find BioFastq-A useful in your research, consider citing it or starring the repository.

Due to age restrictions I'm unable to use traditional payment platforms — crypto is the only way I can receive support:

| Network | Address |
|---------|---------|
| **Solana (SOL)** | `AY5SwVxbvTHL16SUGj6kJBqMk4USniZmbqdXxH8xVrTa` |
| **Ethereum (ETH)** | `0x5176d005DD096aFa145B3ffff308b72ed76f1554` |

---

## License

MIT © 2026 Zeynep Dila Deniz
