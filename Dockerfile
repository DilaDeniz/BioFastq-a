# syntax=docker/dockerfile:1
# ── Stage 1: build ──────────────────────────────────────────────────────────
FROM rust:1-slim-bookworm AS builder

WORKDIR /app
COPY Cargo.toml Cargo.lock ./
COPY src ./src

# Cache mounts keep the crate registry and build artefacts between builds.
RUN --mount=type=cache,target=/usr/local/cargo/registry \
    --mount=type=cache,target=/app/target \
    cargo build --release --locked && \
    cp target/release/biofastq-a /usr/local/bin/biofastq-a

# ── Stage 2: runtime ────────────────────────────────────────────────────────
FROM debian:bookworm-slim

LABEL org.opencontainers.image.title="BioFastq-A" \
      org.opencontainers.image.description="Fast FASTQ/FASTA quality control, trimming and reporting" \
      org.opencontainers.image.source="https://github.com/DilaDeniz/BioFastq-a" \
      org.opencontainers.image.licenses="MIT"

COPY --from=builder /usr/local/bin/biofastq-a /usr/local/bin/biofastq-a

WORKDIR /data
ENTRYPOINT ["biofastq-a"]
CMD ["--help"]

# ── Usage ────────────────────────────────────────────────────────────────────
# Build:
#   docker build -t biofastq-a .
#
# Run (mount the current directory as /data; containers have no TTY, so the
# progress line is used instead of the terminal UI):
#   docker run --rm -v "$PWD":/data biofastq-a sample.fastq.gz
#   docker run --rm -v "$PWD":/data biofastq-a *_R1*.fastq.gz --paired --trim -o reports
#   zcat reads.fq.gz | docker run --rm -i -v "$PWD":/data biofastq-a - --no-html
