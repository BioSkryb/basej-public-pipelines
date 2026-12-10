// ============================================================================
// BASEJ-DNAQC LOCAL MODULES — Ginkgo CNV workflow
// ============================================================================

nextflow.enable.dsl=2

// ============================================================================
// PROCESS: GINKGO_BIN_COUNTS — per-cell Ginkgo read counts per bin
// ----------------------------------------------------------------------------
// bamtobed + binUnsorted in one task so the BED intermediate never leaves it.
// Cells with no aligned reads are filtered out upstream (bedtools rejects their
// header-only BAM).
// ============================================================================
process GINKGO_BIN_COUNTS {
    tag "${sample_name}_binsize_${bin_size}"

    input:
    tuple val(sample_name), path(bam), path(bai)
    path(ginkgo_binning_file)
    val(bin_size)

    output:
    tuple val(sample_name), path("*.mapped"), emit: binunsorted_data
    path("bedtools_version.yml"), emit: version

    script:
    """
    bedtools bamtobed -i ${bam} > ${sample_name}.bed
    NB_BINS=\$(wc -l < ${ginkgo_binning_file})
    name=\$(echo ${sample_name}.bed  | sed 's|.bed||')
    binUnsorted ${ginkgo_binning_file} \${NB_BINS} ${sample_name}.bed \${name} \${name}.mapped
    rm -f ${sample_name}.bed

    export BEDTOOLS_VER=\$(bedtools --version 2>&1 | sed -e "s/bedtools //g")
    echo bedtools: \$BEDTOOLS_VER > bedtools_version.yml
    """
}

// ============================================================================
// PROCESS: GINKGO_CALL — plate-level Ginkgo: segmentation, metrics, CNV summary
//   If it fails (ignored after retries), main.nf falls back to the no-CNV inputs.
// ============================================================================
process GINKGO_CALL {
    tag "binsize_${bin_size}"

    input:
    path(binunsorted_file)
    path(binref_file)
    path(gcref_file)
    path(boundsref_file)
    val(min_ploidy)
    val(max_ploidy)
    val(min_bin_width)
    val(bin_size)
    val(is_haplotype)

    output:
    path("ginkgo_res.binsize_${bin_size}.RDS"), emit: RDS
    path("cnv_plots_binsize_${bin_size}.tar.gz"), emit: jpeg
    path("SegCopy.binsize_${bin_size}.tsv"), emit: segcopy
    path("binUnsorted.${bin_size}.outdata"), emit: raw_counts_merged
    path("AllSample-GinkgoSegmentSummary.txt"), emit: metrics
    path("AllSample-GinkgoCnvSummary.txt"), emit: cnv_summary

    script:
    """
    # ---- 1. Segmentation (was GINKGO_SEGMENTATION_R) ----
    paste *.mapped > binUnsorted.${bin_size}.outdata
    if [ ${is_haplotype} == 0 ]; then

        echo "Other";

        /usr/bin/Rscript /usr/local/bin/cnv_ginkgo.R binUnsorted.${bin_size}.outdata ${binref_file} ${gcref_file} ${boundsref_file} ${min_ploidy} ${max_ploidy} ${min_bin_width} 0

    else

        echo "Provided ploidy";

    cat binUnsorted.${bin_size}.outdata | head -n1 | tr '\\t' '\\n' | while read line;
    do

        echo -e "\${line}\t${is_haplotype}"

    done > ploidy.txt

    /usr/bin/Rscript /usr/local/bin/cnv_ginkgo.R binUnsorted.${bin_size}.outdata ${binref_file} ${gcref_file} ${boundsref_file} ${min_ploidy} ${max_ploidy} ${min_bin_width} 1

    fi

    mv ginkgo_res.RDS ginkgo_res.binsize_${bin_size}.RDS
    mv SegCopy SegCopy.binsize_${bin_size}.tsv

    ls *.jpeg | while read file;
    do

        mv "\${file}" cnv_binsize_${bin_size}_"\${file}"

    done

    tar -czf cnv_plots_binsize_${bin_size}.tar.gz cnv_binsize_${bin_size}_*.jpeg

    # ---- 2. Ploidy metrics (was PARSE_RDS_CNV_METRICS) ----
    Rscript /usr/local/bin/rscript_parse_rds_cnv_metrics.R ginkgo_res.binsize_${bin_size}.RDS

    # ---- 3. MAPD / skew summary for QC scoring (was GINKGO_CNV_SUMMARY) ----
    Rscript /usr/local/bin/cnvSummarizer.R --rds_file ginkgo_res.binsize_${bin_size}.RDS --out_file AllSample-GinkgoCnvSummary.txt
    """
}

// ============================================================================
// WORKFLOW: GINKO_NOPUBLISH — Ginkgo CNV calling (outputs published by main.nf)
// ============================================================================
workflow GINKO_NOPUBLISH {
    take:
        ch_bam
        ch_bin_size
        ch_binref
        ch_gcref
        ch_boundsref_file
        ch_min_ploidy
        ch_max_ploidy
        ch_min_bin_width
        ch_is_haplotype

    main:
        GINKGO_BIN_COUNTS(ch_bam, ch_binref.collect(), ch_bin_size)
        ch_mapped_files = GINKGO_BIN_COUNTS.out.binunsorted_data.map { it -> it.last() }.collect()

        GINKGO_CALL(
            ch_mapped_files,
            ch_binref.collect(),
            ch_gcref.collect(),
            ch_boundsref_file.collect(),
            ch_min_ploidy,
            ch_max_ploidy,
            ch_min_bin_width,
            ch_bin_size,
            ch_is_haplotype
        )

    emit:
        metrics = GINKGO_CALL.out.metrics
        cnv_summary = GINKGO_CALL.out.cnv_summary
        graph = GINKGO_CALL.out.jpeg
        rds = GINKGO_CALL.out.RDS
        segcopy = GINKGO_CALL.out.segcopy
        raw_counts_merged = GINKGO_CALL.out.raw_counts_merged
        bedtools_version = GINKGO_BIN_COUNTS.out.version
}
