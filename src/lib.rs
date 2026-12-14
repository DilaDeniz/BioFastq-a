//! # BioFastq-A
//!
//! High-performance FASTQ/FASTA quality control, trimming and reporting.
//!
//! The crate is split in two layers:
//!
//! * [`core`] — the platform-neutral analysis engine: record parsing, adapter
//!   detection, trimming / filtering, statistics accumulators and their
//!   finalisation into [`types::FileStats`]. It has no threading or I/O
//!   dependencies and compiles to `wasm32-unknown-unknown`, which is how the
//!   browser build in `wasm/` guarantees *identical* metrics to the CLI.
//! * [`engine`] (feature `native`, on by default) — the parallel driver used by
//!   the command-line tool: mmap / streaming readers, a Rayon worker pool,
//!   parallel gzip output and progress reporting.
//!
//! [`report`] renders HTML / JSON / MultiQC / TSV output from finished stats and
//! is shared by both front-ends.
//!
//! ## Library example
//!
//! ```no_run
//! # #[cfg(feature = "native")] {
//! use biofastq_a::engine::analyze_file;
//! use biofastq_a::types::ProcessConfig;
//!
//! let stats = analyze_file("reads.fastq.gz", &ProcessConfig::default()).unwrap();
//! println!("{} reads, Q{:.1}, {:.1}% GC", stats.read_count, stats.avg_quality(), stats.gc_content());
//! # }
//! ```

pub mod core;
pub mod report;
pub mod types;

#[cfg(feature = "native")]
pub mod engine;

/// Crate version, as compiled.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
