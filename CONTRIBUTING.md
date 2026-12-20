# Contributing to BioFastq-A

Bug reports, feature requests and pull requests are welcome. For a bug, please include the command line, the
`biofastq-a --version` output and, if possible, a few records that reproduce it.

## Layout

| Path | What lives there |
|---|---|
| `src/core/` | Platform-neutral analysis: FASTQ/FASTA parsing, adapters, trimming, paired-end overlap, statistics, QC calls. Compiles without the `native` feature. |
| `src/engine/` | Native driver: input sniffing and decompression, reader thread, parallel ordered chunk processing, output writing. |
| `src/report/` | HTML (`html.rs`, `assets.rs`), JSON, TSV and MultiQC renderers and the parameter suggestions. |
| `src/main.rs`, `src/cli.rs`, `src/tui.rs` | Command-line front-end and terminal dashboard. |
| `wasm/` | WebAssembly wrapper (`wasm-bindgen`) around the same core; `wasm/tests/parity.mjs` checks it against the CLI. |
| `docs/` | The browser version (GitHub Pages): `index.html`, `worker.js`, and the built module in `docs/pkg/`. |
| `tests/` | Integration tests: `engine.rs` (library) and `cli.rs` (binary). |
| `test/` | `run.sh`: every check to run before merging (the project has no CI). |

The rule that keeps the CLI and the browser identical: **all analysis happens in `src/core`**. The engine and the
WebAssembly wrapper only feed records in and collect results.

## Before opening a pull request

There is no CI, so run the checks yourself and say in the pull request that they pass:

```bash
cargo fmt --all
./test/run.sh          # or ./test/run.sh --quick for format, clippy and tests only
```

If you changed anything in `src/core` or `src/report`, rebuild the browser module (`test/run.sh` fails while
`docs/pkg/` is out of date). The tools it needs:

```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version "$(sed -n 's/^wasm-bindgen = "=\(.*\)".*/\1/p' wasm/Cargo.toml)"
./wasm/build.sh
```

Commit the rebuilt `docs/pkg/` together with the change.

## Guidelines

- New metrics need a test with an independently computed expected value (see `tests/engine.rs`). For example,
  count with a short script, not with the code under test.
- Statistics must not depend on the thread count or chunk boundaries: accumulate per chunk and merge in order.
- Keep JSON backwards compatible: add keys and do not rename them. Bump `schema_version` only for removals.
- Per-read work happens once per record in `Analyzer::process_chunk`. Guard optional work with the feature
  flags so that `--no-*` options really skip it.
- User-visible changes go into `CHANGELOG.md`; new or changed flags also go into `README.md`.

## Benchmarks

`./benchmark.sh <file.fastq.gz> [R2]` compares against fastp and FastQC when they are installed. Please quote
results together with the machine, thread count and input.

## Releases

1. Bump `version` in `Cargo.toml` and `wasm/Cargo.toml`, add the `CHANGELOG.md` section, rebuild `docs/pkg`.
2. Tag `vX.Y.Z` and push the tag. The release workflow builds the binaries, publishes the GitHub release and the
   GHCR image, and prints the source-tarball SHA-256 for `Formula/biofastq-a.rb` and `recipes/biofastq-a/meta.yaml`.
