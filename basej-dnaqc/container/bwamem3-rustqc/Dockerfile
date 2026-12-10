# bwamem3-rustqc (linux/amd64) - fused aligner + dedup + sort + QC image.
# Tag: bwamem3-rustqc_0.1.2
#   - bwa-mem3 0.16.0 (MIT): bwa-mem2-derived aligner (default mode reproduces BWA-MEM);
#     Bioconda build, AVX2 / AVX-512BW selected at runtime (AVX2 floor)
#   - dupblaster 0.1.1 (MIT): streaming duplicate marking
#   - bam-insort 0.1.0 (MIT): in-memory coordinate sort + BAI index
#   - bskryb-qc 0.1.7 (GPL-3.0-or-later): single-pass QC metrics (--sentieon-parity)
#   - samtools (Debian package)
# The bskryb-src/ and bam-insort-src/ build inputs ship next to this Dockerfile.
# Build:
#   docker build --platform linux/amd64 -t basejumper_bwamem3-rustqc_0.1.2 .

# ---- bwa-mem3 (Bioconda, pinned version + build string) ----
FROM mambaorg/micromamba:2.10.0 AS bwamem3
USER root
ARG BWAMEM3_VERSION=0.16.0
ARG BWAMEM3_BUILD=h8d53bd0_0
RUN micromamba create -y -p /opt/bwa-mem3 --platform linux-64 \
        -c conda-forge -c bioconda --strict-channel-priority \
        "bioconda::bwa-mem3=${BWAMEM3_VERSION}=${BWAMEM3_BUILD}" \
    && micromamba clean -a -y \
    && rm -rf /opt/bwa-mem3/include /opt/bwa-mem3/share/man /opt/bwa-mem3/share/doc

FROM rust:1.90-bookworm AS builder
# ---- dupblaster (pinned) ----
RUN cargo install dupblaster --version 0.1.1 --root /usr/local \
    && strip /usr/local/bin/dupblaster
# ---- bskryb-qc ----
WORKDIR /build/bskryb
COPY bskryb-src/Cargo.toml bskryb-src/Cargo.lock ./
COPY bskryb-src/src ./src
RUN cargo build --release && strip target/release/bskryb-qc
# ---- bam-insort ----
WORKDIR /build/bam-insort
COPY bam-insort-src/Cargo.toml bam-insort-src/Cargo.lock ./
COPY bam-insort-src/src ./src
RUN cargo build --release && strip target/release/bam-insort

FROM debian:bookworm-slim
LABEL org.opencontainers.image.title="bwamem3-rustqc" \
      org.opencontainers.image.version="0.1.2" \
      org.opencontainers.image.licenses="MIT AND GPL-3.0-or-later"
# bash + procps: Nextflow runs tasks via /bin/bash and collects metrics with `ps`.
RUN apt-get update \
    && apt-get install -y --no-install-recommends samtools ca-certificates procps bash \
    && rm -rf /var/lib/apt/lists/*
# The conda prefix keeps its original path so the binary's $ORIGIN/../lib RPATH resolves.
COPY --from=bwamem3 /opt/bwa-mem3 /opt/bwa-mem3
RUN ln -s /opt/bwa-mem3/bin/bwa-mem3 /usr/local/bin/bwa-mem3 \
    && bwa-mem3 version
COPY --from=builder /usr/local/bin/dupblaster /usr/local/bin/dupblaster
COPY --from=builder /build/bskryb/target/release/bskryb-qc /usr/local/bin/bskryb-qc
COPY --from=builder /build/bam-insort/target/release/bam-insort /usr/local/bin/bam-insort
# Run as a non-root user (Trivy DS-0002)
RUN useradd --create-home --shell /bin/bash appuser
USER appuser
# No ENTRYPOINT: Nextflow invokes /bin/bash on the task script.
