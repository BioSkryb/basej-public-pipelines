# ginkgo-call container (plate-level Ginkgo: segmentation, ploidy metrics, MAPD/skew summary)
# Tag: ginkgo-call_0.1.0
# Serves GINKGO_CALL, which replaces GINKGO_SEGMENTATION_R, PARSE_RDS_CNV_METRICS and
# GINKGO_CNV_SUMMARY with one task per plate. Built on the ginkgo image so segmentation
# keeps the same R / DNAcopy stack; cnv_ginkgo.R seeds DNAcopy::segment() per cell so the
# result is reproducible, and cnvSummarizer.R (previously run in custom_r_qcplots) is
# added with the optparse/getopt versions it ran with there.
# Build (after ../ginkgo; build_all_x86.sh orders this):
#   docker build -t basejumper_ginkgo-call_0.1.0 .
FROM basejumper_ginkgo_0.3.1

# The ginkgo image ends as appuser, which cannot write the R site library.
# Install as root, then run as appuser again (Trivy DS-0002).
USER root
RUN R -e "install.packages(c('https://cran.r-project.org/src/contrib/Archive/getopt/getopt_1.20.4.tar.gz', 'https://cran.r-project.org/src/contrib/Archive/optparse/optparse_1.7.5.tar.gz'), repos = NULL, type = 'source')" \
    && R -e "stopifnot(packageVersion('optparse') == '1.7.5', packageVersion('getopt') == '1.20.4')"

COPY cnv_ginkgo.R rscript_parse_rds_cnv_metrics.R cnvSummarizer.R /usr/local/bin/
USER appuser
