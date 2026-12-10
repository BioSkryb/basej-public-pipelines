# BaseJumper BASEJ-WGS (v2)

The BioSkryb BASEJ-WGS pipeline (manifest name `basej-wgsqc`) assesses
single-cell whole-genome or whole-exome libraries sequenced at depth. It aligns
reads, marks duplicates, and reports genome-wide (WGS) or target-panel (exome)
coverage, alignment, insert-size, GC-bias and duplication metrics. Every
biosample gets a QC score, and the run is summarized in a MultiQC report.

Version 2 replaces the BWA-MEM2 / Picard / Sentieon implementation of 1.x with
an open-source Rust toolchain. See [Migrating from 1.x](#migrating-from-1x).

# Pipeline Overview

- Concatenate multi-lane FASTQs (pipe-delimited lanes in the input CSV)
- Cap each biosample at `--max_total_reads` (default 1 B reads) with **SeqKit** (FASTQ) or
  **samtools** (CRAM); biosamples under the cap use all reads. See [Read subsampling](#read-subsampling)
- Align, mark duplicates, coordinate-sort, index and collect QC metrics in one fused
  step: **bwa-mem3** (bwa-mem2-derived; reproduces BWA-MEM alignments) | **dupblaster** (Picard
  MarkDuplicates algorithm) | **bam-insort** (in-memory sort + BAI) | **bskryb-qc**
  (single-pass alignment, insert-size, WGS-coverage, quality-yield and GC-bias metrics)
- Ultima CRAMs are not realigned: QC metrics come straight from the vendor CRAM and its
  duplicate flags
- Exome mode (`--mode exome`) adds **Picard CollectHsMetrics** on the panel targets and
  restricts bskryb-qc coverage to the targets
- Score every biosample (1-5 tiers plus PASS / Borderline / FAIL) and draw QC
  composition plots
- Write per-biosample Parquet tables and a **MultiQC** report

The pipeline runs on **x86_64** only. Custom images are built locally from the
Dockerfiles in [`container/`](container/). Picard and MultiQC come from public
`quay.io/biocontainers` images.

# Running Locally

## Requirements

- Java 17+ and [Nextflow](https://www.nextflow.io/) 26.04.0 or newer
- Docker (with the `buildx` plugin)
- AWS CLI, if your inputs or references are on S3

```
wget -qO- https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/
```

## Build the container images

```
bash container/build_all_x86.sh
cat container/_build_logs/SUMMARY.log    # every line should read OK
```

This builds the `basejumper_*` images referenced in `nextflow.config` (SeqKit,
samtools, bwamem3-rustqc, bskryb-rustqc, Parquet/metrics and R plotting images).
The Rust images compile from source and take a few minutes each.

## Resources

The fused alignment step requests 62 CPUs / 240 GB for WGS and 16 CPUs / 60 GB for
exome. The aligner needs about 11 GB for the GRCh38 index, and the in-memory sort
uses a quarter of the task memory before it spills to disk. On a smaller machine,
cap the requests:

```
--max_cpus 16 --max_memory 64.GB
```

# Reference Data

References are resolved under `--genomes_base` (default
`s3://bioskryb-shared-data`). For a local run, download the GRCh38 bundle once and
point `--genomes_base` at it. Under
`<genomes_base>/genomes/Homo_sapiens/NCBI/GRCh38/Annotation/` the pipeline reads:

| File | Used for |
|---|---|
| `GATK_bundle/Sequence_bwamem2/genome.fa.{bwt.2bit.64,pac,ann,amb}` | bwa-mem3 alignment index (the BWA-MEM2 index, read as-is) |
| `GATK_bundle/Sequence/genome.fa.alt` | ALT contig list (`--bwamem3_alt none` aligns ALT-unaware) |
| `GATK_bundle/Sequence/genome.fa`, `.fai`, `.dict` | GC bias, CRAM decoding, Picard |
| base-metrics and WGS-coverage intervals (`genomes.config`) | alignment and coverage metrics |
| `GATK_bundle/gcbias_windows/gcwin_basemetrics_w100.txt` | precomputed GC-bias windows |
| exome panel target/bait interval lists (`genomes.config`) | exome mode |

Genomes: GRCh38, GRCm39. See [Running on mouse (GRCm39)](#running-on-mouse-grcm39).

# Input

The platform is auto-detected from the CSV columns (one platform per run).

**Illumina / Element (FASTQ)**: `biosampleName,read1,read2`

```
biosampleName,read1,read2
sample1,/data/sample1_R1.fastq.gz,/data/sample1_R2.fastq.gz
sample2,/data/s2_L001_R1.fastq.gz|/data/s2_L002_R1.fastq.gz,/data/s2_L001_R2.fastq.gz|/data/s2_L002_R2.fastq.gz
```

Separate multiple lanes with `|`. read1 and read2 must list the same number of lanes.

**Ultima (CRAM)**: `biosampleName,cram[,crai]`. If `crai` is omitted, `<cram>.crai`
is used.

# Usage

```
# Whole genome
nextflow run main.nf \
  --input_csv input.csv \
  --genomes_base /path/to/genomes \
  --outputDir results

# Exome
nextflow run main.nf \
  --input_csv input.csv \
  --genomes_base /path/to/genomes \
  --mode exome --exome_panel "xGen Exome Hyb Panel v2" \
  --outputDir results
```

| Option | Default | Description |
|---|---|---|
| `--input_csv` | (required) | Input CSV (see [Input](#input)) |
| `--outputDir` | `results` | Output directory |
| `--genomes_base` | `s3://bioskryb-shared-data` | Root of the reference bundle |
| `--genome` | `GRCh38` | Reference genome: `GRCh38` or `GRCm39` |
| `--mode` | `wgs` | `wgs` or `exome` |
| `--exome_panel` | `xGen Exome Hyb Panel v2` | Exome panel: `xGen Exome Hyb Panel v2`, `TruSight One`, `TWIST`, `Agilent Clinical Exome`, `Twist Exome 2.0`, `xGen Pan-Cancer Hybridization Panel`, `Twist Alliance CNTG Hereditary Oncology Panel` |
| `--target_intervals` | panel default | Custom exome target interval list |
| `--max_total_reads` | `1000000000` | Per-biosample read cap, counted across both mates. See [Read subsampling](#read-subsampling) |
| `--skip_subsampling` | `false` | `true` disables the cap and runs every biosample at full depth |
| `--seqkit_sample_seed` / `--samtools_seed` | `12345` | Subsampling seeds (FASTQ / CRAM) |
| `--platform` | `ILLUMINA` | Read-group platform tag for FASTQ input |
| `--run_gcbias` | `true` | Compute GC-bias metrics |
| `--publish_bam` | `true` | Publish the deduplicated BAM + BAI |
| `--genome_territory` | value for `--genome` | Non-N reference bases for WGS coverage metrics (from `genomes.config`) |
| `--workspace`, `--workflow_id`, `--dataset_id` | | Labels used in output paths and tables |
| `--max_cpus`, `--max_memory` | | Per-task resource caps |

## Running on mouse (GRCm39)

The GRCm39 bundle lives under `<genomes_base>/genomes/Mus_musculus/NCBI/GRCm39/`, with the
same files as GRCh38 (no ALT list). For exome, pass `--exome_panel TWIST`: the default
xGen panel has no GRCm39 entry.

```
# Whole genome
nextflow run main.nf \
  --input_csv input.csv \
  --genome GRCm39 \
  --genomes_base /path/to/genomes \
  --outputDir results

# Exome (Twist Mouse Exome)
nextflow run main.nf \
  --input_csv input.csv \
  --genome GRCm39 \
  --genomes_base /path/to/genomes \
  --mode exome --exome_panel TWIST \
  --outputDir results
```

Note: QC scoring thresholds are calibrated on human data, and mouse coverage metrics use
chr1-19, X, Y and M where human uses chr1-22, so `pct_Nx` is not directly comparable to human.

# Read subsampling

By default each biosample is capped at `--max_total_reads` reads, the same as v1.x:

| `--skip_subsampling` | Reads in the biosample (R1 + R2) | What runs |
|---|---|---|
| `false` (default) | at or under `--max_total_reads` | All reads, no subsampling |
| `false` (default) | over `--max_total_reads` | Subsampled to about `--max_total_reads`, with a fixed seed; R1 and R2 stay paired |
| `true` | any | All reads (full depth) |

- `--max_total_reads` counts reads across **both** mates: the default of 1 000 000 000 is
  500 M read pairs, about 50x for 2x150 bp human WGS. For Ultima CRAM it counts primary
  records.
- The outputs report both counts: `total_reads` is the raw input, `final_reads` is what was
  aligned and measured.
- Full depth (`--skip_subsampling true`) aligns each biosample in one task. Deep bulk
  libraries then need a long time limit and a large scratch disk; a 39x library
  (3.2 B reads) took about 8 hours on 62 CPUs.

# Outputs

Under `--outputDir` (`<ws>` = `--workspace`, `<wf>` = `--workflow_id`,
`<mode>` = `wgs` or `wes`):

| Path | Contents |
|---|---|
| `workflow_outputs/<ws>/<wf>/reports/multiqc_report.html` | MultiQC report |
| `workflow_outputs/<ws>/<wf>/metrics/<mode>qc_metrics/` | All metrics and QC scores, one row per biosample |
| `workflow_outputs/<ws>/<wf>/index/per_biosample_status.csv` | QC verdict per biosample |
| `workflow_outputs/<ws>/<wf>/index/{metrics,dedup_metrics,bam}.csv` | Indexes of the per-sample files |
| `workflow_outputs/<ws>/<wf>/metrics/{rustqc,dedup}/` | Per-sample bskryb-qc and dupblaster outputs |
| `workflow_outputs/<ws>/<wf>/qc_plots/` | QC composition plot and score tables |
| `workflow_outputs/<ws>/<wf>/execution_info/tool_mqc_versions.yml` | Tool and container versions |
| `tables/<mode>qc_summary/...` | Per-biosample QC Parquet |
| `bam/<ws>/dna/tool=bwa-mem3/pipeline=wgsqc/workflow_id=<wf>/` | Duplicate-marked BAMs + BAI (`--publish_bam`) |

# Migrating from 1.x

| | 1.x | 2.0 |
|---|---|---|
| Aligner | BWA-MEM2 (or Sentieon) | bwa-mem3 (same `-M -Y` flags) |
| Duplicates | samtools markdup `-r` (removed) | dupblaster (flagged with 0x400, kept in the BAM) |
| Metrics | Picard / Sentieon | bskryb-qc single pass (Picard CollectHsMetrics in exome mode) |
| `--pipeline_tool` | `opensource` / `sentieon` | removed (single implementation) |
| `--architecture` | `arm` / `x86` | x86 only |
| Genomes | GRCh38, GRCm39 | GRCh38, GRCm39 |
| BAM output path | `bam/<ws>/dna/tool=bwa-mem2/pipeline=wgsqc/` | `bam/<ws>/dna/tool=bwa-mem3/pipeline=wgsqc/workflow_id=<wf>/` |
| Reference bundle | BWA-MEM2 index | same BWA-MEM2 index; **adds** the ALT list and GC-bias windows (see [Reference Data](#reference-data)) |

QC verdicts and the WGS/WES summary schemas matched 1.x (Sentieon) on our benchmark
biosamples. Known metric differences:

- `pct_adapter` is not measured and is reported empty.
- Insert-size metrics are empty for single-end (Ultima) data.
- Alignment-derived rates drift slightly because of the new aligner.

# Docker User / File Permissions

The custom images run as a non-root `appuser`. If tasks fail with
`touch: cannot touch '.command.trace': Permission denied`, run containers as your
own user with a `local.config`:

```groovy
docker {
    runOptions = '-u $(id -u):$(id -g)'
}
```

and add `-c local.config` to `nextflow run`.

# Testing

The nf-test cases (`wgsqc_GRCh38_test`, `wesqc_GRCh38_test`) run two biosamples each
against chr22 test references. The inputs live on the Wasabi-backed
`s3://bioskryb-public-data` bucket (contact BioSkryb support for access keys). Point
Nextflow at Wasabi in `~/.nextflow/config`:

```groovy
aws {
  region = 'us-east-1'
  client {
    endpoint = 'https://s3.us-east-1.wasabisys.com'
    s3PathStyleAccess = true
  }
}
```

Then:

```
bash container/build_all_x86.sh
nf-test test tests/main.nf.test --tag GRCh38
```

`NFTEST_GENOMES_BASE` overrides the test reference location (default
`s3://bioskryb-public-data/pipeline_resources/test_genomes`).

# Need Help?

If you need any help, please [submit a helpdesk ticket](https://bioskryb.atlassian.net/servicedesk/customer/portal/3/group/14/create/156).

# References

NOTE: Several studies have utilized BaseJumper pipelines as part of standard
quality control processes implemented through ResolveServices<sup>SM</sup>. While these
pipelines may not be explicitly cited, they are integral to the methodologies described.
