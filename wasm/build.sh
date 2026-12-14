#!/usr/bin/env bash
# Build the BioFastq-A WebAssembly module into docs/pkg/ (served by GitHub Pages).
#
# Prerequisites:
#   rustup target add wasm32-unknown-unknown
#   cargo install wasm-bindgen-cli --version <the wasm-bindgen version pinned in wasm/Cargo.toml>
# Optional: wasm-opt (binaryen) for a smaller module.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
OUT="${1:-$ROOT/docs/pkg}"
cd "$SCRIPT_DIR"

want="$(sed -n 's/^wasm-bindgen = "=\([0-9.]*\)".*/\1/p' Cargo.toml)"
have="$(wasm-bindgen --version 2>/dev/null | awk '{print $2}')" || true
if [[ -z "$have" ]]; then
  echo "error: wasm-bindgen CLI not found; run: cargo install wasm-bindgen-cli --version $want" >&2
  exit 1
fi
if [[ "$have" != "$want" ]]; then
  echo "error: wasm-bindgen CLI is $have but the crate pins $want; run: cargo install wasm-bindgen-cli --version $want" >&2
  exit 1
fi

echo "==> cargo build (wasm32-unknown-unknown, release)"
cargo build --release --target wasm32-unknown-unknown --locked

echo "==> wasm-bindgen -> $OUT"
rm -rf "$OUT"
wasm-bindgen --target web --no-typescript --remove-name-section --remove-producers-section --out-dir "$OUT" \
  target/wasm32-unknown-unknown/release/biofastq_a_wasm.wasm

if command -v wasm-opt >/dev/null 2>&1; then
  echo "==> wasm-opt -Os"
  wasm-opt -Os --enable-bulk-memory --enable-nontrapping-float-to-int --enable-sign-ext \
    "$OUT/biofastq_a_wasm_bg.wasm" -o "$OUT/biofastq_a_wasm_bg.wasm"
fi

ls -l "$OUT"
cat <<MSG

Done. To try it locally:
  cd "$ROOT/docs" && python3 -m http.server 8080   # then open http://localhost:8080
MSG
