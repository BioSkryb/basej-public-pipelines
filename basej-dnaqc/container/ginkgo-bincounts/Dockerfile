# ginkgo-bincounts container (per-cell Ginkgo bin counts: bedtools bamtobed + binUnsorted)
# Tag: ginkgo-bincounts_0.1.0
# Serves GINKGO_BIN_COUNTS, which replaces the separate BAM_TO_BED (bedtools) and
# GINKGO_BINUNSORT (ginkgo) steps with one task per cell. It carries the same two
# binaries those steps used: bedtools 2.28.0 from the biocontainer and binUnsorted
# from the ginkgo image, so the per-cell .mapped output is unchanged.
# Build (after ../ginkgo, which provides binUnsorted; build_all_x86.sh orders this):
#   docker build -t basejumper_ginkgo-bincounts_0.1.0 .
FROM basejumper_ginkgo_0.3.1 AS ginkgo

FROM quay.io/biocontainers/bedtools:2.28.0--hdf88d34_0
COPY --from=ginkgo /usr/local/bin/binUnsorted /usr/local/libexec/binUnsorted
COPY binUnsorted.sh /usr/local/bin/binUnsorted
RUN chmod 0755 /usr/local/bin/binUnsorted /usr/local/libexec/binUnsorted
# Run as a non-root user (Trivy DS-0002). The base is busybox, so adduser, not useradd.
RUN adduser -D appuser
USER appuser
