# Changelog

All notable changes to BioFastq-A are documented here.

---

## [2.6.0] — 2026-12-25

### Summary

v2.6.0 merges overlapping read pairs into consensus reads, can keep every discarded or orphaned read, and finds
adapters it was not told about from the reads themselves. 2.4.0 and 2.5.0 were not published as releases, so when
upgrading from 2.3.1 this release also brings everything listed under those versions in
[CHANGELOG.md](https://github.com/DilaDeniz/BioFastq-a/blob/main/CHANGELOG.md): the rewritten parallel engine, overlap
correction, duplicate removal, UMI extraction, library complexity, the error profile and the PhiX screen.

### New features

- **Pair merging** (`--merge`, `--merged-out FILE`):
  - overlapping mates become one read covering the fragment, without adapter read-through; other pairs still go to
    the R1/R2 outputs;
  - in the overlap, agreeing calls keep the higher quality; disagreeing calls take the more confident base with the
    difference of the two qualities;
  - on 40,000 simulated 2 × 150 bp pairs with known fragments, reads merged with `--trim --merge` had 1,400 errors per
    Mb, against 3,161 for fastp's `--merge` with its filters off (31,419 and 32,054 pairs merged);
  - the merged share, mean length and quality are in the HTML, JSON (`pair.merged`), TSV (`merged_percent`) and
    MultiQC reports.
- **Discarded reads can be kept:**
  - `--failed-out FILE` writes discarded reads unmodified, with `filter=<reason>` added to the name;
  - `--unpaired-out FILE` writes processed reads whose mate was discarded;
  - together with the usual outputs, every read of a well-formed record or pair ends up in exactly one file. The files
    and their read counts are listed in the reports (`extra_outputs` in JSON).
- **Adapters inferred from read-through** (paired-end; `--no-adapter` to skip):
  - pairs whose insert is shorter than the read show where the adapter starts, so each mate's adapter is reconstructed
    from the reads and named if it is a built-in or `--adapter` sequence;
  - an unknown adapter in at least 1 % of pairs gives a ready-to-use `--trim --adapter …` suggestion;
  - JSON has `pair.adapter_read_through`. Runtime of a paired-end QC run grows by about 2 %.

### Changes

- `merged_percent` is a new TSV column before `status`.
- Two read outputs given the same path are now an error for every combination of output options.

### Internal

- New modules `core::merge` and `core::readthrough`, with tests that rebuild known fragments, account for every input
  read across the output files, and compare the results at 1 and 4 threads.
- Constant-size `chunks_exact` calls replaced by `as_chunks`, as current clippy asks.

---

## [2.5.0] — 2026-12-15

### Summary

v2.5.0 adds analyses that FastQC, Falco and fastp do not offer and that usually need separate tools (preseq,
Picard, an alignment to a reference or to PhiX): library-complexity extrapolation with the library size and optical
duplicates, a reference-free sequencing error profile with quality-score calibration from the R1/R2 overlap, and a
PhiX spike-in screen with `--remove-phix`. They run in the same single pass and cost about 2 % on 20 million read
pairs (22.9 s against 22.4 s for v2.4.0; fastp takes 66 s for QC alone).

### New features

- **Library complexity** (single-end per read, paired-end per pair; `--no-complexity` to skip):
  - distinct reads now and expected at 2×, 5× and 10× the depth, plus a yield curve from 0 to 10× the depth;
  - below the current depth the curve comes from exact subsampling; above it, from the Good–Toulmin estimator made
    convergent with a rational-function approximation (continued fraction from the quotient-difference
    algorithm), as in preseq. When no stable approximation exists it falls back to the Lander–Waterman model;
  - library size (Lander–Waterman, as Picard `EstimateLibraryComplexity`) and the share of new reads that would be
    distinct;
  - optical duplicates: copies of the same sequence on the same tile within `--optical-distance` pixels. The
    default is 2500 for patterned flow cells (NovaSeq, HiSeq X/3000/4000, NextSeq 1000/2000) and 100 otherwise,
    chosen from the instrument ID;
  - memory stays bounded: counts are exact within a hash sample of at most about a million distinct keys, and the
    sample shrinks by halves as needed. Results do not depend on the thread count.
- **Error profile** (paired-end; `--no-error-profile` to skip):
  - where the mates overlap, each base was read twice, so the two calls are compared, grouped by the quality of
    both calls;
  - from this comes each mate's true error rate, its error rate per cycle, its substitution spectrum, and the
    empirical Phred of every reported quality value. No reference genome is needed, and real variants do not
    affect it.
- **PhiX** (`--no-phix` to skip):
  - every read is screened against the embedded PhiX174 genome (both strands, k = 24, up to 4 windows per read);
  - the share of PhiX reads is reported, and above 1 % the report suggests `--remove-phix`;
  - `--remove-phix` drops PhiX reads (pairs) and counts them as a filter reason.
- **Reports:**
  - HTML has a "Yield of deeper sequencing" chart with a library-complexity table, quality-calibration and
    error-by-cycle charts, a substitution table, and a PhiX card;
  - JSON has `complexity`, `phix`, `pair.complexity` and `pair.error_profile`;
  - TSV gains `phix_percent`, `distinct_percent`, `library_size`, `optical_duplicates_percent` and
    `overlap_error_percent`;
  - MultiQC gains the matching General Statistics columns.
- **Browser build:**
  - new options `removePhix`, `opticalDistance`, `noComplexity` and `noPhix`;
  - a "Remove PhiX spike-in" option and a library-complexity module toggle on the page.

### Fixes

- **SRA/ENA read names** (`ERR194147.1 HSQ1004:134:C0D8DACXX:1:1104:3874:86238/1`):
  - the Illumina name after the accession is now parsed, so per-tile quality, lanes and instrument detection work
    on archive downloads;
  - the platform is reported as "Illumina (SRA / ENA archive)".
- Per-tile statistics are now also collected when `--umi` rewrites read names.

### Performance

- Merging chunk results, writing output and taking snapshots run on a separate thread, so workers no longer wait
  for the in-order merge.
- Illumina names are parsed in one pass, and only once per pair. Tile and lane tables use an identity hasher.
- Paired-end complexity keys reuse the per-mate duplication fingerprints.
- The PhiX screen rejects k-mers with a 32 KiB bit filter that stays in L1 cache.

### Dependencies

- zstd 0.14, liblzma 0.4, crossterm 0.29 (now the same version ratatui uses, so only one copy is built), and the
  latest minor/patch releases of serde, serde_json, aho-corasick, xxhash-rust, memchr, flate2, rayon, memmap2,
  crossbeam-channel, ratatui, clap and chrono. Rust 1.88 remains the minimum.
- GitHub Actions: actions/upload-artifact v7, actions/download-artifact v8 (now fails on an artifact digest mismatch),
  docker/login-action v4, docker/setup-buildx-action v4.

### Internal

- The CI workflow is removed. `test/run.sh` runs the same checks locally: format, clippy (native, core without
  native dependencies, wasm32), tests, a release-binary smoke test, tests on Rust 1.88, the WebAssembly build with
  the CLI parity check, a check that `docs/pkg/` matches the source, the Windows cross-build and the Docker image.
  The tag-triggered release workflow is unchanged.
- New modules `core::complexity`, `core::errprof` and `core::phix`.
- 102 Rust tests. New ones cover:
  - the continued-fraction fit (exact on rational series);
  - extrapolation accuracy on a simulated library;
  - hash-sampling accuracy and optical grouping;
  - error-rate recovery on simulated qualities;
  - PhiX detection on both strands and across the origin;
  - bzip2, xz and zstd input (two concatenated streams each) against plain FASTQ;
  - an end-to-end paired run with known duplicates, optical copies, PhiX pairs and error rates, checked at 1 and
    4 threads.
- The browser/CLI parity check covers the new options.

---

## [2.4.0] — 2026-12-14

### Summary

v2.4.0 rebuilds the analysis on one shared core used by both the command-line tool and the browser build, so both
produce identical results. QC is 2.7× faster and trimming 5.1× faster than v2.3.1, and paired-end trimming is about twice as fast as fastp. Reports are correct in QC-only
mode. The release adds paired-end insert-size analysis, broader input support (bzip2, xz, zstd, stdin, Phred+64),
new QC modules and filters, overlap base correction, duplicate removal and UMI extraction, TSV output, a CI quality
gate, browser-side trimming, and CI/release automation.

### Breaking changes

- **QC-only runs now report the raw reads.** v2.3 clipped adapters and dropped reads shorter than 20 bp even
  without `--trim`, so read counts, lengths and N50 in plain QC reports described modified reads. Raw statistics are
  now reported unless a processing option is given. With processing, the main statistics describe the processed
  reads and the raw ones are in `before_processing` (JSON) and the before/after table (HTML).
- Minimum Rust version is 1.88 (needed by the locked dependencies).
- JSON reports are `schema_version: 2`. All v2.3 keys are still present; new data is in new keys.
- Reports for `x.fastq.gz` are named `x_report.html` (previously `x.fastq_report.html`).

### New features

- **Input:** compression detected from content, not the extension: gzip/BGZF (multi-member), bzip2, xz, zstd. Also
  plain stdin (`-`), FASTA detection, Phred+64 auto-detection and conversion (`--phred64`, `--phred33`),
  `--max-reads`, and `--strict` (abort on malformed records; by default they are skipped and counted).
- **Paired-end:** `--paired` pairs many files by name. Insert-size histogram and overlap rate from R1/R2
  alignment; overlap-based adapter trimming (`--overlap-len`, `--overlap-diff`); pairs are kept or dropped together;
  per-mate statistics.
- **Read processing:**
  - `--correction` (paired-end): inside the R1/R2 overlap, a base call with Phred ≤ 15 that disagrees with a
    Phred ≥ 30 call on the mate is replaced by the confident call. Raw statistics still describe the input reads.
  - `--dedup`: exact duplicate removal for single reads and pairs. The first copy is kept and the result does not
    depend on the thread count. Counted as `Duplicate (--dedup)` among the filter reasons. On NA12878 pairs it
    removes the same 9.2 % of pairs as fastp's `--dedup`, using about 0.4 GB of memory where fastp uses about 5 GB.
  - `--umi read1:LEN[:SKIP] | read2:LEN[:SKIP] | index` with `--umi-prefix`: moves a UMI into the read name
    (`name:UMI_ACGT`, keeping `/1` `/2` mate suffixes last), removing it and an optional spacer from the read. For
    pairs, both mates get the UMI.
  - Reported in the trimming section of the HTML/JSON reports and in the terminal summary.
- **QC modules:** per-position adapter content curves and per-adapter counts (MGI/DNBSEQ adapters added);
  5-mer observed/expected enrichment; expected-errors distribution; error-weighted mean quality; Q10 base fraction;
  duplication-level histogram; GC deviation from the fitted normal; Illumina header metadata (instrument, run,
  flowcell, lanes, index/barcode frequencies, chastity-filtered reads); median length.
- **Duplication:** exact for up to 2 M distinct sequences, then a mergeable HyperLogLog sketch (≈ 0.8 % error).
- **Trimming and filters:** partial adapters at the 3′ end (`--adapter-min-overlap`), `--max-length`,
  `--max-ee`, `--low-complexity`, `--out1`/`--out2` (including stdout), and `--compression-level`.
- **Outputs:** `--tsv` summary, `--fail-on warn|fail` (exit status 2, for CI), `--quiet`, shell completions
  (`--completions`), `batch_report.json`, and the command line recorded in every report.
- **HTML report:** rewritten as data plus one chart renderer. Charts are HiDPI with tooltips, a light/dark theme,
  and PNG/CSV export per chart; tables are sortable. Adds a module matrix, a before/after table, trimming and filter
  breakdowns, header metadata, and all-sample overlays in batch and comparison reports.
- **Suggestions** are computed from the processed reads, so they name what the chosen options left unfixed.
  New ones cover N content, expected errors, unidentified overrepresented sequences (`--adapter`), Phred+64 and
  duplication.
- **Browser build** (docs/): now the shared core compiled to WebAssembly. Adds gzip input, trimming with download
  of the processed reads, HTML/JSON/TSV/MultiQC downloads, presets, a multi-file queue running in a Web Worker,
  the equivalent CLI command line, duplicate removal and UMI extraction, and dark mode. A JavaScript `Analysis` API
  is exported.
- **Library:** `biofastq_a` is usable as a Rust crate (`engine::analyze_file`, `engine::analyze_pair`,
  `core::analyze_bytes`). The analysis core builds without the native feature.

### Performance

| Mode (1M × 150 bp, 4 cores, interleaved runs) | v2.3.1 | v2.4.0 | Speed-up |
|---|---:|---:|---:|
| plain FASTQ, QC | 1.29 s | 0.48 s | 2.7× |
| gzip FASTQ, QC | 2.67 s | 0.99 s | 2.7× |
| `--trim` (gzip in and out) | 11.96 s | 2.36 s | 5.1× |
| `--fast` | 1.12 s | 0.24 s | 4.7× |

Against fastp 0.23.4 on the same machine, 2 M NA12878 read pairs (2 × 101 bp): QC 2.3 s vs 7.0 s, paired `--trim`
5.3 s vs 11.2 s, `--trim --correction --dedup` 5.2 s vs 9.7 s, using 3.7–9× less memory.

- A reader thread feeds ordered parallel chunk processing over a bounded channel. Plain FASTQ is read zero-copy
  from a memory map; compressed input is streamed, so memory is bounded for any file size.
- Decompression runs on its own thread, ahead of parsing, in 4 MiB blocks.
- Processed reads are gzip-compressed in parallel with libdeflate, as independent gzip members (valid multi-member
  gzip).
- Paired-end overlap detection compares 8 bases per instruction, and stops as soon as a candidate exceeds its
  mismatch limit.
- The adapter hit found for the raw read is reused when trimming, instead of searching the read twice.
- Per-position base counts are packed into one word per position update, and the quality loop is fused.
- One chunk analysis replaces five duplicated loops. Modules disabled with `--no-*` cost nothing.

### Bug fixes

- QC-only statistics described adapter-clipped, length-filtered reads (see Breaking changes).
- The per-position quality quartiles were wrong when a quartile fell on Phred 0 (a zero value was used as the
  “not found yet” marker).
- The poly-G suggestion fired on the last 10 positions even when few reads reached them, and used an absolute G
  threshold. It now uses well-covered positions only and compares the tail with the read body.
- Reads-over-time buckets for ONT runs had an off-by-one count.
- Records read through the memory map are validated exactly like streamed ones (header, separator,
  sequence/quality length). In paired-end mode a malformed record drops its pair, so the mates stay aligned.
- Progress for compressed input is measured on compressed bytes, so the bar reaches 100 %.
- `test_data/sample.fastq`: 100 records had quality strings longer than their sequences.

### Project

- GitHub Actions:
  - CI: fmt, clippy with `-D warnings`, tests on Linux, macOS and Windows, MSRV, the WebAssembly build with a
    CLI/browser parity check, and the Docker image.
  - Release workflow: binaries for 6 targets with checksums, a GitHub release from the changelog, and a GHCR image.
  - Dependabot.
- Tests: 90 Rust tests (unit, engine and CLI end-to-end, all checked against independently computed reference
  values), plus the JavaScript parity check, which runs the CLI with the command line the browser generates.
- `benchmark.sh` is reproducible and opt-in: it no longer runs `git pull` or installs software.
- Dockerfile: the dependency-caching stub no longer matched the library + binary layout. It now uses BuildKit
  cache mounts, and the image is built and smoke-tested in CI.

---

## [2.3.1] — 2026-06-24

### Summary

v2.3.1 is a correctness and stability release. It fixes a long-read accuracy regression and a paired-end pairing bug introduced by v2.3.0's performance work, fixes a packaging issue that could crash already-published Bioconda binaries on some CPUs, ships a WebAssembly build for running BioFastq-A in the browser, and removes the last hardcoded version strings from report/TUI output.

### New Features

#### WebAssembly Browser Build
BioFastq-A now compiles to a `wasm/` target with the same analysis pipeline as the native CLI — adapter detection, full metrics, HTML report generation — running entirely client-side via a drag-and-drop browser UI. No install, no upload: FASTQ files never leave the browser.

### Performance

| Change | Effect |
|---|---|
| zlib-rs backend for flate2 gzip I/O | Faster `.fastq.gz` decompression on the read path |
| `parse_illumina_tile` iterator rewrite | Removes a per-read `Vec` allocation during per-tile quality tracking |

### Bug Fixes

- **Critical (packaging):** the build was pinned to `target-cpu=native`, baking in the exact CPU instruction set of whatever machine compiled the binary. Bioconda builds once per platform and ships that same binary to everyone, so any user with a CPU that didn't match the build server's feature set got an instant crash (`SIGILL`) on startup with no explanation. The flag served no purpose — BioFastq-A's SIMD (via `memchr`) already does runtime CPU-feature detection — so it's removed with zero performance cost, confirmed via benchmark (554K reads/s on 200K reads before vs. after).
- **Critical:** N50/N90 were wrong for any read ≥2000bp (long-read/ONT/PacBio data) — v2.3.0's flat-array length histogram collapsed all such reads into one bucket keyed by 2000, corrupting the cumulative-length calculation. Now tracked exactly via an overflow map, with no performance cost for ordinary short-read data.
- **Major:** paired-end mode (`--compare`/R1+R2) could permanently shift every read pair by one position after a single malformed R2 record, silently cross-pairing the rest of the file. R2 retries are now isolated from the R1 cursor.
- FASTA input (no quality scores) showed a misleading Pass/Fail for "Per-base quality" and "Per-sequence quality" instead of omitting modules that don't apply.
- Hardcoded version strings in the HTML report and TUI title bar (`v2.0`) could drift from `Cargo.toml`; both now derive from it at compile time.

### Installation
```
# Bioconda
conda install -c bioconda biofastq-a

# Build from source
cargo install --path .
```

Have fun using!
by Dila Deniz

---

## [2.3.0] — 2026-05-18

### Summary

v2.3.0 is the biggest release since the initial Rust rewrite. Every analysis that takes extra CPU is now offset by the new parallel pipeline — experimental benchmarks show v2.3.0 is **faster than v2.2.0** on identical hardware despite computing significantly more statistics.

### New Features

#### Per-Position Quality Boxplots
The quality chart now shows the full Q25/median/Q75 band per position in addition to the mean line. This makes it immediately obvious whether a position has a tight quality distribution or a fat tail of bad reads.

#### Per-Read GC Distribution
A histogram of per-read GC% across all reads. Bimodal distributions flag contamination; a sharp spike flags adapter dimer; a broad flat distribution flags PCR over-amplification.

#### Quality-vs-Length Scatter (Long-Read Mode)
For ONT/PacBio data (`--long-read` flag), a 2D scatter of read quality vs. read length is plotted instead of per-position quality. Automatically activated when median read length > 1 000 bp.

#### Long-Read / ONT Support (`--long-read`)
- N50, N90, read-length histogram, longest/shortest read
- Correct adapter detection for ONT consensus adapters
- Quality-vs-length scatter (see above)

#### Two-File Comparison Mode (`--compare file2.fastq`)
Run BioFastq-A on two FASTQ files and produce a unified comparison report. Useful for before/after trimming QC, sample-vs-control, or replicate agreement. Side-by-side charts highlight every metric that diverges between the two files.

#### Auto Parameter Suggestions
After analysis, BioFastq-A inspects the results and prints actionable trimming recommendations:
- Adapter content detected → `--adapter-trim`
- 3′ quality drop-off → `--quality-trim 20`
- Poly-G tail (NextSeq/NovaSeq) → `--poly-g-trim`
- Overrepresented sequences → `--filter-overrep`

#### Sliding-Window Quality Trimming (`--window-size`, `--window-quality`)
Trim reads as soon as a sliding window of N bases drops below a mean quality threshold. Gentler than hard 3′ trimming; preserves more of the read when only the last few bases degrade.

#### Poly-G / Poly-X Trimming (`--poly-g-trim`, `--poly-x-trim`)
Two-colour chemistry (NextSeq, NovaSeq) encodes signal loss as poly-G. BioFastq-A now detects and removes poly-G/X tails without any adapter file.

### Performance

Three sources of overhead introduced by the new statistics were eliminated:

| Change | Effect |
|--------|--------|
| `Vec<Vec<u8>>` → `Vec<[u8;50]>` for overrep sampling | Eliminates 200K heap allocs per file; rayon reduce becomes memcpy instead of HashMap merge |
| `qual_hist_by_pos [u64;43]` → `[u32;43]` | Halves working set from ~52 KB to ~26 KB; active region fits in L1 cache |
| Split combined quality loop into two passes | Allows LLVM to auto-vectorise the sequential pass; scatter pass runs independently |

**Result on 1M × 150 bp benchmark (8 threads):**

| Version | Throughput |
|---------|-----------|
| v2.2.0 (main) | ~295 MB/s |
| v2.3.0 (this release) | ~308 MB/s |

v2.3.0 computes more statistics and is still ~4% faster.

### What BioFastq-A Does That Competitors Don't

| Feature | BioFastq-A | FastQC | fastp | MultiQC |
|---------|:---:|:---:|:---:|:---:|
| Single native binary (no JVM, no Python) | ✓ | ✗ | ✓ | ✗ |
| mmap zero-copy I/O pipeline | ✓ | ✗ | ✗ | ✗ |
| Per-position Q25/median/Q75 boxplot | ✓ | ✓ | ✗ | ✗ |
| Per-read GC histogram | ✓ | ✓ | partial | ✗ |
| Quality-vs-length scatter (long read) | ✓ | ✗ | ✗ | ✗ |
| Long-read / ONT mode (N50, N90) | ✓ | ✗ | ✗ | ✗ |
| Two-file comparison report | ✓ | ✗ | ✗ | ✓ |
| Auto trimming parameter suggestions | ✓ | ✗ | ✗ | ✗ |
| Sliding-window quality trimming | ✓ | ✗ | ✓ | ✗ |
| Poly-G / poly-X trimming | ✓ | ✗ | ✓ | ✗ |
| Built-in adapter library | ✓ | ✓ | ✓ | ✗ |
| Paired-end support | ✓ | ✓ | ✓ | ✗ |
| HyperLogLog deduplication estimate | ✓ | ✗ | ✗ | ✗ |
| JSON + HTML output | ✓ | ✗ | ✓ | ✓ |
| Bioconda package | ✓ | ✓ | ✓ | ✓ |

### Bug Fixes

- Fixed `cut_tail` edge case where reads shorter than the trim window produced an off-by-one in the output length calculation
- Fixed N90 threshold precision: was using integer division for the cumulative length threshold; now uses exact u64 arithmetic

### Installation

```bash
# Bioconda
conda install -c bioconda biofastq-a

# Build from source
cargo install --path .
```

---

## [2.2.0]

- Redesigned HTML report: scientific light theme, chart PNG downloads, Q25/Q50/Q75 overlay
- Added GC distribution, duplication level histogram, and N-content charts
- Added poly-G/X trimming, sliding window QC, global trim, and per-read filters

## [2.1.0]

- Initial Bioconda release
- Core FASTQ/FASTA quality analysis
- Overrepresented sequence detection
- k-mer analysis
- Adapter content detection
- Per-tile quality (Illumina)
- Paired-end mode
- JSON + HTML reports
