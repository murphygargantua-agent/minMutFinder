#!/usr/bin/env python3
"""Unit tests for bin/tiling_viz.py (per-sample coverage figures + coverage table).

Covers:
  * a covered sample -> plots/coverage_tracks.html, plots/read_tiling.html and
    qc/<sample>_coverage_mqc.csv with the expected breadth values;
  * a sample with no reads/coverage -> exit 0 and NO files written (the outputs
    are optional in the pipeline, MultiQC errors on an empty custom-content CSV).
"""

import csv
import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
SCRIPT = os.path.join(BIN, "tiling_viz.py")

SAM_HEADER = "@HD\tVN:1.6\tSO:unsorted\n"


def _sam_line(qname, pos, cigar="50M", length=50, flag=0):
    seq = "A" * length
    qual = "I" * length
    return "\t".join([qname, str(flag), "CDS1", str(pos), "60", cigar,
                      "*", "0", "0", seq, qual]) + "\n"


def _write_depth(out_dir, cds, depths):
    d = os.path.join(out_dir, "assembly")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, cds + "_depth.tsv"), "w") as fh:
        fh.write("ref\tpos\tdepth\n")
        for i, dep in enumerate(depths, 1):
            fh.write("%s\t%d\t%d\n" % (cds, i, dep))


def _setup(tmp, sample, depths, sam_lines):
    out_dir = os.path.join(tmp, sample)
    _write_depth(out_dir, "CDS1", depths)
    asm = os.path.join(out_dir, "assembly")
    with open(os.path.join(asm, "prot_names.txt"), "w") as fh:
        fh.write("CDS1\n")
    with open(os.path.join(asm, sample + "_reads-mapped_to_prot.sam"), "w") as fh:
        fh.write(SAM_HEADER)
        for line in sam_lines:
            fh.write(line)
    return out_dir


def _run(out_dir, sample):
    return subprocess.run([sys.executable, SCRIPT, "--out-dir", out_dir, "--sample", sample],
                          capture_output=True, text=True)


def test_covered_sample_outputs():
    tmp = tempfile.mkdtemp(prefix="mm_tiling_")
    try:
        out_dir = _setup(tmp, "S1", [15] * 200,
                         [_sam_line("r1", 1), _sam_line("r2", 60), _sam_line("r3", 120, cigar="50M")])
        p = _run(out_dir, "S1")
        assert p.returncode == 0, p.stdout + p.stderr

        cov = os.path.join(out_dir, "plots", "coverage_tracks.html")
        til = os.path.join(out_dir, "plots", "read_tiling.html")
        mqc = os.path.join(out_dir, "qc", "S1_coverage_mqc.csv")
        for f in (cov, til, mqc):
            assert os.path.isfile(f), "missing " + f
            assert os.path.getsize(f) > 0, "empty " + f

        lines = open(mqc).read().splitlines()
        assert lines[0].startswith("# id: minmutfinder_coverage"), lines[0]
        rows = [l for l in lines if not l.startswith("#")]
        header = rows[0].split(",")
        assert "Breadth_10x_pct" in header and "CDS" in header, header
        data = list(csv.DictReader(rows))
        assert len(data) == 1, data
        assert data[0]["CDS"] == "CDS1"
        assert float(data[0]["Breadth_10x_pct"]) == 100.0, data[0]
        assert int(data[0]["Reads"]) == 3, data[0]
        print("PASS: tiling_viz writes coverage track, read tiling and coverage table")
    finally:
        shutil.rmtree(tmp)


def test_empty_coverage_writes_nothing():
    tmp = tempfile.mkdtemp(prefix="mm_tiling_empty_")
    try:
        out_dir = _setup(tmp, "S1", [0] * 200, [])
        p = _run(out_dir, "S1")
        assert p.returncode == 0, p.stdout + p.stderr
        assert "no reads mapped" in p.stdout, p.stdout
        for rel in (("plots", "coverage_tracks.html"), ("plots", "read_tiling.html"),
                    ("qc", "S1_coverage_mqc.csv")):
            assert not os.path.isfile(os.path.join(out_dir, *rel)), rel
        print("PASS: tiling_viz writes nothing when no CDS has coverage")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_covered_sample_outputs()
    test_empty_coverage_writes_nothing()
    print("all tiling_viz tests passed")
