#!/usr/bin/env bash
# Benchmark BioFastq-A against fastp and FastQC on the same input.
#
# Usage:
#   ./benchmark.sh                      # subsample of NA12878 (ERR194147), paired-end
#   ./benchmark.sh R1.fastq.gz          # your own single-end file
#   ./benchmark.sh R1.fq.gz R2.fq.gz    # your own pair
#
# Environment:
#   THREADS=8        worker threads for every tool (default: all cores)
#   READS=4000000    reads streamed from the default dataset (default 4M pairs)
#   RUNS=3           repetitions per command (best wall time is reported)
#   WORKDIR=...      where data and results go (default ./bench)
#   DROP_CACHES=1    drop the page cache before each run (needs root / sudo)
#
# Tools that are not installed (fastp, fastqc) are skipped. Install them with e.g.
#   conda install -c bioconda fastp fastqc
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THREADS="${THREADS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"
READS="${READS:-4000000}"
RUNS="${RUNS:-3}"
WORKDIR="$(mkdir -p "${WORKDIR:-$REPO_DIR/bench}" && cd "${WORKDIR:-$REPO_DIR/bench}" && pwd)"
RESULTS="$WORKDIR/results.tsv"

# ── Input ────────────────────────────────────────────────────────────────────
ENA="https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR194/ERR194147"
if [[ $# -ge 1 ]]; then
  R1="$1"
  R2="${2:-}"
else
  R1="$WORKDIR/ERR194147_${READS}_1.fastq.gz"
  R2="$WORKDIR/ERR194147_${READS}_2.fastq.gz"
  for mate in 1 2; do
    out="$WORKDIR/ERR194147_${READS}_${mate}.fastq.gz"
    if [[ ! -s "$out" ]]; then
      echo "Streaming the first $READS reads of ERR194147_${mate} (NA12878, HiSeq 2000 2x101) ..."
      # Only the needed prefix is downloaded: upstream commands stop with SIGPIPE
      # once head has enough lines, so pipefail is off for this pipeline.
      for attempt in 1 2 3 4; do
        (
          set +o pipefail
          curl -fsSL "$ENA/ERR194147_${mate}.fastq.gz" 2> /dev/null | gzip -dc 2> /dev/null \
            | head -n $((READS * 4)) | gzip -1 > "$out.tmp"
        )
        lines=$(gzip -dc "$out.tmp" | wc -l)
        [[ "$lines" -eq $((READS * 4)) ]] && break
        echo "  download incomplete ($lines lines), retrying ($attempt/4) ..." >&2
        sleep $((attempt * 5))
      done
      [[ "$lines" -eq $((READS * 4)) ]] || { echo "error: could not download $mate" >&2; exit 1; }
      mv "$out.tmp" "$out"
    fi
  done
fi
for f in "$R1" ${R2:+"$R2"}; do
  [[ -s "$f" ]] || { echo "error: $f is missing or empty" >&2; exit 1; }
done

# ── Tools ────────────────────────────────────────────────────────────────────
echo "Building BioFastq-A (release) ..."
(cd "$REPO_DIR" && cargo build --release --locked --quiet)
BIOFASTQ="$REPO_DIR/target/release/biofastq-a"

have() { command -v "$1" > /dev/null 2>&1; }
TIME_BIN=""
if /usr/bin/time -v true > /dev/null 2>&1; then TIME_BIN="/usr/bin/time -v";
elif /usr/bin/time -l true > /dev/null 2>&1; then TIME_BIN="/usr/bin/time -l"; fi

drop_caches() {
  [[ "${DROP_CACHES:-0}" == 1 ]] || return 0
  sync
  if [[ -w /proc/sys/vm/drop_caches ]]; then echo 3 > /proc/sys/vm/drop_caches
  else sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches' 2> /dev/null || true; fi
}

# run <label> <command...>: best wall time of $RUNS runs and peak RSS.
run() {
  local label="$1"; shift
  local best="" rss="-" log="$WORKDIR/time.log"
  for ((i = 1; i <= RUNS; i++)); do
    drop_caches
    local t0 t1
    t0=$(date +%s.%N)
    if [[ -n "$TIME_BIN" ]]; then $TIME_BIN "$@" > /dev/null 2> "$log"; else "$@" > /dev/null 2> "$log"; fi
    t1=$(date +%s.%N)
    local wall; wall=$(echo "$t1 - $t0" | bc)
    if [[ -z "$best" ]] || (( $(echo "$wall < $best" | bc) )); then best=$wall; fi
    if [[ -n "$TIME_BIN" ]]; then
      # GNU time: kB; BSD time: bytes.
      local kb; kb=$(awk '/Maximum resident set size/ {print $NF}' "$log")
      [[ -z "$kb" ]] && kb=$(awk '/maximum resident set size/ {print int($1/1024)}' "$log")
      [[ -n "$kb" ]] && rss=$((kb / 1024))
    fi
  done
  printf '%-34s %8.2f s %8s MB\n' "$label" "$best" "$rss"
  printf '%s\t%.3f\t%s\n' "$label" "$best" "$rss" >> "$RESULTS"
}

OUT="$WORKDIR/out"; rm -rf "$OUT"; mkdir -p "$OUT"
PAIR_BFQ=(); PAIR_FASTP=()
if [[ -n "$R2" ]]; then
  PAIR_BFQ=(--in2 "$R2"); PAIR_FASTP=(-I "$R2" -O "$OUT/fastp_R2.fq.gz")
fi

echo
echo "Input:   $R1${R2:+ + $R2} ($(du -ch "$R1" ${R2:+"$R2"} | tail -1 | cut -f1))"
echo "Threads: $THREADS · runs: $RUNS (best wall time) · $(uname -sm)"
echo "BioFastq-A $("$BIOFASTQ" --version | awk '{print $2}')${R2:+ · paired-end}"
have fastp && echo "$(fastp --version 2>&1 | head -1)"
have fastqc && echo "$(fastqc --version 2>&1 | head -1)"
echo
printf '%-34s %10s %11s\n' "command" "wall" "peak RSS"
printf 'command\twall_seconds\tpeak_rss_mb\n' > "$RESULTS"

# QC only: statistics and report, reads untouched.
run "biofastq-a (QC)" "$BIOFASTQ" "$R1" ${PAIR_BFQ[@]+"${PAIR_BFQ[@]}"} -t "$THREADS" --headless -q -o "$OUT/bfq_qc"
if have fastp; then
  run "fastp (QC: -A -G -Q -L)" fastp -i "$R1" -o "$OUT/fastp_R1.fq.gz" ${PAIR_FASTP[@]+"${PAIR_FASTP[@]}"} -w "$THREADS" \
    -A -G -Q -L -j "$OUT/fastp.json" -h "$OUT/fastp.html"
fi
if have fastqc; then
  run "fastqc" fastqc -t "$THREADS" -q -o "$OUT" "$R1" ${R2:+"$R2"}
fi

# Trimming: adapters, quality, length filter, gzip output.
run "biofastq-a (--trim)" "$BIOFASTQ" "$R1" ${PAIR_BFQ[@]+"${PAIR_BFQ[@]}"} -t "$THREADS" --headless -q -o "$OUT/bfq_trim" --trim
run "biofastq-a (--trim --cut-right)" "$BIOFASTQ" "$R1" ${PAIR_BFQ[@]+"${PAIR_BFQ[@]}"} -t "$THREADS" --headless -q -o "$OUT/bfq_trim2" \
  --trim --cut-right --poly-g
if have fastp; then
  run "fastp (default trimming)" fastp -i "$R1" -o "$OUT/fastp_R1.fq.gz" ${PAIR_FASTP[@]+"${PAIR_FASTP[@]}"} -w "$THREADS" \
    ${R2:+--detect_adapter_for_pe} -j "$OUT/fastp.json" -h "$OUT/fastp.html"
fi

echo
echo "Results: $RESULTS"
