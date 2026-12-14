## Summary

<!-- What does this change and why? -->

## Checklist

- [ ] `cargo fmt --all` and `cargo clippy --all-targets -- -D warnings` are clean
- [ ] `cargo test` passes
- [ ] Changes to analysis or reports: the WebAssembly build was rebuilt (`wasm/build.sh`) and the parity check passes (`node wasm/tests/parity.mjs docs/pkg target/release/biofastq-a test_data/sample.fastq`)
- [ ] User-visible changes are listed in `CHANGELOG.md` (and `README.md` if flags changed)
