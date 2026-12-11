#!/usr/bin/env python3
"""Write Picard-format metrics files for MultiQC's picard module.

Reformats values basej-wgsqc already produces, so the report gets the same Picard
sections basej-wgs (Sentieon) shows; no metric is recomputed:

  <sample>.bskryb_picard.alignment_summary_metrics.txt
      AlignmentSummaryMetrics rows from rustqc.json alignment_stat.
      -> "Alignment Summary", "Mean read length"
  <sample>.bskryb_picard.duplication_metrics.txt   (FASTQ path only)
      DuplicationMetrics from the sample's wgsqc_all_metrics.tsv row (read pairs examined,
      pair duplicates, optical duplicates, PERCENT_DUPLICATION, library size) plus the
      orphan/unmapped counts in dupblaster.tsv.
      -> "Mark Duplicates"
  <sample>.bskryb_picard.wgs_metrics.txt           (wgs mode only)
      WgsMetrics row and coverage histogram from rustqc.json coverage.
      -> "WGS Coverage", "WGS Filtered Bases"

Pre-aligned CRAMs have no dupblaster stats (duplication comes from samtools flagstat), so
they get no duplication file. Exome runs have no WGS coverage block, so no WgsMetrics file.

A sample whose inputs are missing or unreadable is skipped with a warning; the report is
optional output and must not fail the run.

Sample names come from the file name (MultiQC strips ".bskryb_picard" via
extra_fn_clean_exts). The header comment deliberately names no Picard tool or INPUT=
argument, which MultiQC would otherwise try to parse as the sample name.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

SUFFIX = ".bskryb_picard"
HEADER = "## htsjdk.samtools.metrics.StringHeader\n# Picard-format metrics from basej-wgsqc ({source})\n\n"

ALIGNMENT_COLUMNS = (
    "TOTAL_READS",
    "PF_READS_ALIGNED",
    "PCT_PF_READS_ALIGNED",
    "PF_ALIGNED_BASES",
    "PF_HQ_ALIGNED_READS",
    "PF_HQ_ALIGNED_BASES",
    "PF_HQ_ALIGNED_Q20_BASES",
    "PF_MISMATCH_RATE",
    "PF_HQ_ERROR_RATE",
    "PF_INDEL_RATE",
    "MEAN_READ_LENGTH",
    "READS_ALIGNED_IN_PAIRS",
    "PCT_READS_ALIGNED_IN_PAIRS",
    "STRAND_BALANCE",
    "PCT_CHIMERAS",
)
ALIGNMENT_CATEGORIES = ("FIRST_OF_PAIR", "SECOND_OF_PAIR", "UNPAIRED", "PAIR")

WGS_COLUMNS = (
    "GENOME_TERRITORY",
    "MEAN_COVERAGE",
    "SD_COVERAGE",
    "MEDIAN_COVERAGE",
    "MAD_COVERAGE",
    "PCT_EXC_MAPQ",
    "PCT_EXC_DUPE",
    "PCT_EXC_UNPAIRED",
    "PCT_EXC_BASEQ",
    "PCT_EXC_OVERLAP",
    "PCT_EXC_CAPPED",
    "PCT_EXC_TOTAL",
    "PCT_1X",
    "PCT_5X",
    "PCT_10X",
    "PCT_15X",
    "PCT_20X",
    "PCT_25X",
    "PCT_30X",
    "PCT_40X",
    "PCT_50X",
    "PCT_60X",
    "PCT_70X",
    "PCT_80X",
    "PCT_90X",
    "PCT_100X",
)

# SECONDARY_OR_SUPPLEMENTARY_RDS is omitted: dupblaster does not report it and MultiQC
# does not use it.
DUPLICATION_COLUMNS = (
    "LIBRARY",
    "UNPAIRED_READS_EXAMINED",
    "READ_PAIRS_EXAMINED",
    "UNMAPPED_READS",
    "UNPAIRED_READ_DUPLICATES",
    "READ_PAIR_DUPLICATES",
    "READ_PAIR_OPTICAL_DUPLICATES",
    "PERCENT_DUPLICATION",
    "ESTIMATED_LIBRARY_SIZE",
)


def warn(message: str) -> None:
    print(f"WARNING: wgsqc_picard_mqc: {message}", file=sys.stderr)


def cell(value) -> str:
    if value is None or value == "NA":
        return ""
    return str(value)


def write_alignment(sample: str, metrics: dict, out_dir: Path) -> bool:
    stats = metrics.get("alignment_stat") or {}
    rows = [c for c in ALIGNMENT_CATEGORIES if stats.get(c) and stats[c].get("TOTAL_READS")]
    if not rows:
        warn(f"{sample}: rustqc.json has no alignment_stat; no alignment summary file")
        return False
    path = out_dir / f"{sample}{SUFFIX}.alignment_summary_metrics.txt"
    with open(path, "w") as fh:
        fh.write(HEADER.format(source="bskryb-qc alignment_stat"))
        fh.write("## METRICS CLASS\tpicard.analysis.AlignmentSummaryMetrics\n")
        fh.write("\t".join(("CATEGORY",) + ALIGNMENT_COLUMNS) + "\n")
        for category in rows:
            fh.write("\t".join([category] + [cell(stats[category].get(c)) for c in ALIGNMENT_COLUMNS]) + "\n")
        fh.write("\n")
    return True


def write_wgs(sample: str, metrics: dict, out_dir: Path) -> bool:
    coverage = metrics.get("coverage") or {}
    histogram = coverage.get("DEPTH_HISTOGRAM")
    if not coverage or coverage.get("MEAN_COVERAGE") is None:
        return False  # exome mode (no WGS territory): no WgsMetrics, as in basej-wgs
    path = out_dir / f"{sample}{SUFFIX}.wgs_metrics.txt"
    with open(path, "w") as fh:
        fh.write(HEADER.format(source="bskryb-qc coverage"))
        fh.write("## METRICS CLASS\tpicard.analysis.WgsMetrics\n")
        fh.write("\t".join(WGS_COLUMNS) + "\n")
        fh.write("\t".join(cell(coverage.get(c)) for c in WGS_COLUMNS) + "\n")
        fh.write("\n")
        if histogram:
            fh.write("## HISTOGRAM\tjava.lang.Integer\n")
            fh.write("coverage\thigh_quality_coverage_count\n")
            for depth, count in enumerate(histogram):
                fh.write(f"{depth}\t{int(count)}\n")
            fh.write("\n")
    return True


def read_dupblaster(path: Path) -> dict:
    """Orphan and unmapped counts summed over dupblaster's per-library rows."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"{path.name} has no rows")

    def total(name):
        return sum(int(row.get(name) or 0) for row in rows)

    mapped_orphans = total("mapped_orphans")
    return {
        "LIBRARY": rows[0]["library"] if len(rows) == 1 else "All libraries",
        "UNPAIRED_READS_EXAMINED": mapped_orphans,
        "UNPAIRED_READ_DUPLICATES": total("duplicate_orphans"),
        # Unmapped reads: the unmapped mate of each mapped orphan, both reads of each
        # unmapped pair, and each unmapped single-record template.
        "UNMAPPED_READS": mapped_orphans + 2 * total("unmapped_pairs") + total("unmapped_orphans"),
    }


def as_int(value):
    if value in (None, "", "NA"):
        return None
    return int(float(value))


def write_duplication(sample: str, row: dict, dupblaster: Path, out_dir: Path) -> bool:
    counts = read_dupblaster(dupblaster)
    values = dict(counts)
    values.update({
        "READ_PAIRS_EXAMINED": as_int(row.get("read_pairs_examined")),
        "READ_PAIR_DUPLICATES": as_int(row.get("read_pair_duplicates")),
        "READ_PAIR_OPTICAL_DUPLICATES": as_int(row.get("read_pair_optical_duplicates")) or 0,
        "PERCENT_DUPLICATION": row.get("pct_duplication"),
        "ESTIMATED_LIBRARY_SIZE": as_int(row.get("estimated_library_size")),
    })
    if values["READ_PAIRS_EXAMINED"] is None or values["READ_PAIR_DUPLICATES"] is None:
        warn(f"{sample}: metrics row has no read-pair duplication counts; no duplication file")
        return False
    path = out_dir / f"{sample}{SUFFIX}.duplication_metrics.txt"
    with open(path, "w") as fh:
        fh.write(HEADER.format(source="dupblaster + bskryb-qc optical duplicates"))
        fh.write("## METRICS CLASS\tpicard.sam.DuplicationMetrics\n")
        fh.write("\t".join(DUPLICATION_COLUMNS) + "\n")
        fh.write("\t".join(cell(values.get(c)) for c in DUPLICATION_COLUMNS) + "\n")
        fh.write("\n")
    return True


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--metrics-tsv", required=True, help="wgsqc_all_metrics.tsv / wesqc_all_metrics.tsv")
    parser.add_argument("--inputs-dir", required=True,
                        help="directory with <sample>.rustqc.json and <sample>.dupblaster.tsv files")
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args(argv)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    inputs = Path(args.inputs_dir)
    rows = {}
    try:
        with open(args.metrics_tsv, newline="") as fh:
            rows = {row["biosample"]: row for row in csv.DictReader(fh, delimiter="\t")}
    except (OSError, KeyError, csv.Error) as exc:
        warn(f"cannot read {args.metrics_tsv} ({exc}); no duplication files")

    written = 0
    json_files = sorted(inputs.glob("*.rustqc.json")) if inputs.is_dir() else []
    if not json_files:
        warn(f"no *.rustqc.json in {inputs}; Picard sections omitted")
    for json_path in json_files:
        sample = json_path.name[: -len(".rustqc.json")]
        try:
            with open(json_path) as fh:
                metrics = json.load(fh)
            written += write_alignment(sample, metrics, out_dir)
            written += write_wgs(sample, metrics, out_dir)
            dupblaster = inputs / f"{sample}.dupblaster.tsv"
            if dupblaster.is_file() and sample in rows:
                written += write_duplication(sample, rows[sample], dupblaster, out_dir)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            warn(f"{sample}: skipped ({type(exc).__name__}: {exc})")
    print(f"wgsqc_picard_mqc: wrote {written} Picard-format files for {len(json_files)} samples")
    return 0


if __name__ == "__main__":
    sys.exit(main())
