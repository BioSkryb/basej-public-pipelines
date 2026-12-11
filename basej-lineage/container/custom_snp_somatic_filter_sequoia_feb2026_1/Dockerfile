# custom_snp_somatic_filter_sequoia container (feb2026_1)
# Tag: custom_snp_somatic_filter_sequoia_feb2026_1
# The custom_snp_somatic_filter_sequoia_feb2026 image (same R stack and scripts) with an
# updated plot_matrix_signature_bargraphs.R that labels each bar with its sample name.
# Serves PLOT_MATRIX_SIGNATURE_BARGRAPHS (PLOT_BARGRAPHS_SBS/DBS/ID).
# Build (x86/amd64 only; after ../custom_snp_somatic_filter_sequoia_feb2026,
# build_all_x86.sh orders this):
#   docker build -t basejumper_custom_snp_somatic_filter_sequoia_feb2026_1 .
FROM basejumper_custom_snp_somatic_filter_sequoia_feb2026
COPY plot_matrix_signature_bargraphs.R /usr/local/bin/plot_matrix_signature_bargraphs.R
CMD ["/bin/bash"]
