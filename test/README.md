# Checks

The project has no CI. These checks are run locally before anything is merged into `main`:

```bash
./test/run.sh           # everything
./test/run.sh --quick   # format, lint and tests only (about a minute)
```

| Step | What it checks |
|---|---|
| rustfmt | `cargo fmt --check` for the crate and `wasm/` |
| clippy | warnings are errors: all targets, the core without native dependencies, and the wasm32 build |
| cargo test | unit tests, `tests/engine.rs` (library) and `tests/cli.rs` (binary) |
| smoke test | the release binary writes every report and the trimmed reads |
| MSRV | `cargo test` on the minimum Rust version in `Cargo.toml` |
| WebAssembly | builds the browser module, checks it against the CLI (`wasm/tests/parity.mjs`) and that `docs/pkg/` is up to date |
| Windows | cross-build for `x86_64-pc-windows-gnu` |
| Docker | builds the image and runs it on the sample data |

Steps whose tools are not installed are reported as `SKIP`; any `FAIL` makes the script exit non-zero. The tools:

```bash
rustup toolchain install 1.88                       # MSRV
rustup target add wasm32-unknown-unknown x86_64-pc-windows-gnu
cargo install wasm-bindgen-cli --version "$(sed -n 's/^wasm-bindgen = "=\(.*\)".*/\1/p' wasm/Cargo.toml)"
# plus Node.js, mingw-w64 and Docker
```

The Rust tests themselves live in `tests/` (Cargo's integration-test directory) and next to the code they test.
