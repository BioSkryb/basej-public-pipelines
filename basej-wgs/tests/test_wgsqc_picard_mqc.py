#!/usr/bin/env python3
"""Tests for bin/wgsqc_picard_mqc.py (Picard-format files for the MultiQC report).
Run from the repo root:
    python3 -m pytest pipelines/basej-wgsqc/tests/test_wgsqc_picard_mqc.py -q
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bin"))
import wgsqc_picard_mqc as picard  # noqa: E402


def category(total, aligned):
    return {
        "TOTAL_READS": total, "PF_READS_ALIGNED": aligned, "PF_ALIGNED_BASES": aligned * 150,
        "PCT_PF_READS_ALIGNED": aligned / total if total else 0.0, "MEAN_READ_LENGTH": 150.0,
        "PCT_CHIMERAS": 0.1, "CHIMERAS_BREAKDOWN": {"different_contig": 1},
    }


def rustqc(sample, coverage=True, paired=True):
    stats = {
        "FIRST_OF_PAIR": category(50, 49) if paired else category(0, 0),
        "SECOND_OF_PAIR": category(50, 48) if paired else category(0, 0),
        "PAIR": category(100, 97) if paired else category(0, 0),
    }
    if not paired:
        stats["UNPAIRED"] = category(80, 80)
    out = {"sample": sample, "alignment_stat": stats}
    if coverage:
        out["coverage"] = {
            "GENOME_TERRITORY": 10, "MEAN_COVERAGE": 1.5, "PCT_EXC_MAPQ": 0.01, "PCT_EXC_DUPE": 0.0,
            "PCT_EXC_UNPAIRED": 0.0, "PCT_EXC_BASEQ": 0.02, "PCT_EXC_OVERLAP": 0.03,
            "PCT_EXC_CAPPED": 0.0, "PCT_1X": 0.8, "DEPTH_HISTOGRAM": [2, 3, 5],
        }
    return out


def write_inputs(tmp_path, samples):
    """samples: {name: dict(json=..., dupblaster=bool)}"""
    inputs = tmp_path / "picard_inputs"
    inputs.mkdir()
    rows = []
    for name, spec in samples.items():
        (inputs / f"{name}.rustqc.json").write_text(
            spec["json"] if isinstance(spec["json"], str) else json.dumps(spec["json"]))
        if spec.get("dupblaster"):
            (inputs / f"{name}.dupblaster.tsv").write_text(
                "sample\tlibrary\tmapped_pairs\tduplicate_pairs\tmapped_orphans\tduplicate_orphans"
                "\tunmapped_orphans\tunmapped_pairs\n"
                f"{name}\tLib1\t40\t4\t6\t1\t2\t3\n")
        rows.append({"biosample": name, "read_pairs_examined": "40", "read_pair_duplicates": "4",
                     "read_pair_optical_duplicates": "1", "pct_duplication": "0.104348",
                     "estimated_library_size": "123.0"})
    tsv = tmp_path / "wgsqc_all_metrics.tsv"
    with open(tsv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return tsv, inputs


def table(path, metrics_class):
    """Header + value rows of the table under `## METRICS CLASS <metrics_class>`."""
    lines = path.read_text().splitlines()
    i = lines.index(f"## METRICS CLASS\t{metrics_class}")
    out = []
    for line in lines[i + 1:]:
        if not line:
            break
        out.append(line.split("\t"))
    return [dict(zip(out[0], row)) for row in out[1:]]


def run(tmp_path, tsv, inputs):
    out = tmp_path / "picard_mqc"
    assert picard.main(["--metrics-tsv", str(tsv), "--inputs-dir", str(inputs), "--out-dir", str(out)]) == 0
    return out


def test_fastq_wgs_sample_gets_all_three_files(tmp_path):
    tsv, inputs = write_inputs(tmp_path, {"S1": {"json": rustqc("S1"), "dupblaster": True}})
    out = run(tmp_path, tsv, inputs)
    assert sorted(p.name for p in out.iterdir()) == [
        "S1.bskryb_picard.alignment_summary_metrics.txt",
        "S1.bskryb_picard.duplication_metrics.txt",
        "S1.bskryb_picard.wgs_metrics.txt",
    ]
    aln = table(out / "S1.bskryb_picard.alignment_summary_metrics.txt", "picard.analysis.AlignmentSummaryMetrics")
    assert [r["CATEGORY"] for r in aln] == ["FIRST_OF_PAIR", "SECOND_OF_PAIR", "PAIR"]
    assert aln[-1]["TOTAL_READS"] == "100" and aln[-1]["PF_READS_ALIGNED"] == "97"
    assert "CHIMERAS_BREAKDOWN" not in aln[-1]

    dup = table(out / "S1.bskryb_picard.duplication_metrics.txt", "picard.sam.DuplicationMetrics")[0]
    # Pair counts, optical, PERCENT_DUPLICATION and library size come from the metrics row;
    # orphans/unmapped from dupblaster: unmapped = 6 + 2*3 + 2.
    assert dup == {
        "LIBRARY": "Lib1", "UNPAIRED_READS_EXAMINED": "6", "READ_PAIRS_EXAMINED": "40",
        "UNMAPPED_READS": "14", "UNPAIRED_READ_DUPLICATES": "1", "READ_PAIR_DUPLICATES": "4",
        "READ_PAIR_OPTICAL_DUPLICATES": "1", "PERCENT_DUPLICATION": "0.104348",
        "ESTIMATED_LIBRARY_SIZE": "123",
    }

    wgs_path = out / "S1.bskryb_picard.wgs_metrics.txt"
    wgs = table(wgs_path, "picard.analysis.WgsMetrics")[0]
    assert wgs["MEAN_COVERAGE"] == "1.5" and wgs["PCT_EXC_OVERLAP"] == "0.03"
    text = wgs_path.read_text()
    assert "## HISTOGRAM\tjava.lang.Integer\ncoverage\thigh_quality_coverage_count\n0\t2\n1\t3\n2\t5\n" in text


def test_header_has_no_sample_name_triggers(tmp_path):
    # MultiQC takes the sample name from a "# <tool> ... INPUT=" line when present; the files
    # must fall back to the file name, so the comment names no Picard tool and no INPUT.
    tsv, inputs = write_inputs(tmp_path, {"S1": {"json": rustqc("S1"), "dupblaster": True}})
    out = run(tmp_path, tsv, inputs)
    for path in out.iterdir():
        comments = [l for l in path.read_text().splitlines() if l.startswith("# ")]
        for line in comments:
            upper = line.upper()
            assert "INPUT" not in upper
            for tool in ("COLLECTALIGNMENTSUMMARYMETRICS", "MARKDUPLICATES", "COLLECTWGSMETRICS"):
                assert tool not in upper


def test_cram_single_end_and_exome_cases(tmp_path):
    tsv, inputs = write_inputs(tmp_path, {
        "CRAM": {"json": rustqc("CRAM", paired=False), "dupblaster": False},  # flagstat path
        "WES": {"json": rustqc("WES", coverage=False), "dupblaster": True},
    })
    out = run(tmp_path, tsv, inputs)
    assert sorted(p.name for p in out.iterdir()) == [
        "CRAM.bskryb_picard.alignment_summary_metrics.txt",
        "CRAM.bskryb_picard.wgs_metrics.txt",
        "WES.bskryb_picard.alignment_summary_metrics.txt",
        "WES.bskryb_picard.duplication_metrics.txt",
    ]
    aln = table(out / "CRAM.bskryb_picard.alignment_summary_metrics.txt", "picard.analysis.AlignmentSummaryMetrics")
    # zero-read paired categories are left out so MultiQC uses the UNPAIRED row
    assert [r["CATEGORY"] for r in aln] == ["UNPAIRED"]


def test_bad_or_missing_inputs_do_not_fail(tmp_path, capsys):
    tsv, inputs = write_inputs(tmp_path, {
        "BAD": {"json": "{not json", "dupblaster": True},
        "OK": {"json": rustqc("OK"), "dupblaster": True},
    })
    out = run(tmp_path, tsv, inputs)
    names = sorted(p.name for p in out.iterdir())
    assert all(n.startswith("OK.") for n in names) and len(names) == 3
    assert "BAD: skipped" in capsys.readouterr().err

    empty = tmp_path / "missing_dir"
    assert picard.main(["--metrics-tsv", str(tmp_path / "nope.tsv"), "--inputs-dir", str(empty),
                        "--out-dir", str(tmp_path / "out2")]) == 0
    assert list((tmp_path / "out2").iterdir()) == []
