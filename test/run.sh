#!/usr/bin/env bash
# Run every check the project needs before merging, locally (there is no CI).
#
#   ./test/run.sh           all checks
#   ./test/run.sh --quick   format, lint and tests only
#
# Steps whose tools are missing (the Rust 1.88 toolchain, the wasm32 target and
# wasm-bindgen CLI, Node.js, Docker, the Windows target) are reported as SKIP.
# The script exits non-zero if any step fails.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

QUICK=0
[[ "${1:-}" == "--quick" ]] && QUICK=1

MSRV="$(sed -n 's/^rust-version = "\(.*\)"/\1/p' Cargo.toml)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
export CARGO_TERM_COLOR="${CARGO_TERM_COLOR:-always}"

results=()
failed=0

step() { # step "name" command...
  local name=$1
  shift
  printf '\n\033[1m==> %s\033[0m\n' "$name"
  local t0=$SECONDS
  if "$@"; then
    results+=("PASS  $name ($((SECONDS - t0)) s)")
  else
    results+=("FAIL  $name ($((SECONDS - t0)) s)")
    failed=1
  fi
}

skip() { # skip "name" "reason"
  printf '\n\033[1m==> %s\033[0m\nskipped: %s\n' "$1" "$2"
  results+=("SKIP  $1 ($2)")
}

have() { command -v "$1" >/dev/null 2>&1; }

# ---------------------------------------------------------------------------
# Format and lint
# ---------------------------------------------------------------------------
step "rustfmt" bash -c 'cargo fmt --all --check && cargo fmt --manifest-path wasm/Cargo.toml --check'
step "clippy (native, all targets)" cargo clippy --all-targets --locked -- -D warnings
step "clippy (core without native deps)" cargo clippy --lib --no-default-features --locked -- -D warnings

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
step "cargo test" cargo test --locked

smoke() {
  cargo build --release --locked || return 1
  local bin=target/release/biofastq-a out="$TMP/smoke"
  "$bin" --version || return 1
  # Exit status 2 means a module reached --fail-on, which the sample data does.
  "$bin" test_data/sample.fastq --headless -o "$out" --trim --tsv --multiqc --fail-on fail
  local rc=$?
  [[ $rc -eq 0 || $rc -eq 2 ]] || return 1
  for f in sample_report.html sample_report.json sample_summary.tsv sample_mqc.json sample_trimmed.fastq.gz; do
    [[ -s "$out/$f" ]] || { echo "missing $f"; return 1; }
  done
}
step "smoke test (release binary)" smoke

[[ $QUICK -eq 1 ]] && { echo; printf '%s\n' "${results[@]}"; exit $failed; }

if rustup toolchain list 2>/dev/null | grep -q "^$MSRV"; then
  step "cargo test on Rust $MSRV (MSRV)" env CARGO_TARGET_DIR="$ROOT/target/msrv" cargo "+$MSRV" test --locked
else
  skip "cargo test on Rust $MSRV (MSRV)" "rustup toolchain install $MSRV"
fi

# ---------------------------------------------------------------------------
# Browser build
# ---------------------------------------------------------------------------
if rustup target list --installed 2>/dev/null | grep -q wasm32-unknown-unknown && have wasm-bindgen && have node; then
  step "clippy (wasm32)" cargo clippy --manifest-path wasm/Cargo.toml --target wasm32-unknown-unknown --locked -- -D warnings
  step "wasm crate tests" cargo test --manifest-path wasm/Cargo.toml --locked
  step "WebAssembly build + CLI parity" bash -c "
    ./wasm/build.sh '$TMP/pkg' >/dev/null &&
    node wasm/tests/parity.mjs '$TMP/pkg' target/release/biofastq-a test_data/sample.fastq test_data/tiny.fastq docs/example/sample.fastq.gz"
  # The committed module must be the one built from this source.
  step "docs/pkg is up to date" bash -c "cmp -s '$TMP/pkg/biofastq_a_wasm_bg.wasm' docs/pkg/biofastq_a_wasm_bg.wasm &&
    cmp -s '$TMP/pkg/biofastq_a_wasm.js' docs/pkg/biofastq_a_wasm.js || { echo 'run ./wasm/build.sh and commit docs/pkg'; exit 1; }"
else
  skip "WebAssembly build + CLI parity" "needs the wasm32-unknown-unknown target, wasm-bindgen CLI and Node.js"
fi

# ---------------------------------------------------------------------------
# Other platforms
# ---------------------------------------------------------------------------
if rustup target list --installed 2>/dev/null | grep -q x86_64-pc-windows-gnu && have x86_64-w64-mingw32-gcc; then
  step "Windows cross-build" env CARGO_TARGET_DIR="$ROOT/target/windows" cargo build --release --locked --target x86_64-pc-windows-gnu
else
  skip "Windows cross-build" "needs the x86_64-pc-windows-gnu target and mingw-w64"
fi

if have docker && docker info >/dev/null 2>&1; then
  step "Docker image" bash -c "
    docker build -q -t biofastq-a:test . >/dev/null &&
    docker run --rm biofastq-a:test --version &&
    docker run --rm -v '$ROOT/test_data':/data biofastq-a:test sample.fastq -o /tmp --no-html"
else
  skip "Docker image" "Docker daemon not available"
fi

echo
printf '%s\n' "${results[@]}"
exit $failed
