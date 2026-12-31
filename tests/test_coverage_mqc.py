#!/usr/bin/env python3
"""Unit tests for bin/coverage_mqc.py (MultiQC coverage custom content).

coverage_mqc.py now writes ONLY the two heatmaps (breadth at >=10x and mean
depth); the per-CDS depth profiles moved to depth_profiles.py (Plotly HTML),
so no coverage_profile_*.tsv linegraph files may be produced here.

The heatmap TSVs must follow the MultiQC 1.35 custom-content heatmap layout:
header row ``\\t`` + column labels (samples), data rows
``rowlabel\\tv1\\tv2...`` with numeric cells.
"""

import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
SCRIPT = os.path.join(BIN, "coverage_mqc.py")
CDS = "UL54|NC_006273.2"


def _write_depth(root, sample, cds, depths):
    d = os.path.join(root, sample, "assembly")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, cds + "_depth.tsv"), "w") as fh:
        fh.write("ref\tpos\tdepth\n")
        for i, dep in enumerate(depths, 1):
            fh.write("%s\t%d\t%d\n" % (cds, i, dep))


def _run(out_dir, sample_dirs):
    return subprocess.run(
        [sys.executable, SCRIPT, "--out-dir", out_dir] + sample_dirs,
        capture_output=True, text=True)


def test_heatmaps_only():
    tmp = tempfile.mkdtemp(prefix="mm_covmqc_")
    try:
        # S1: half the CDS at 20x -> 50% breadth at 10x, mean depth 10.0
        # S2: 5x everywhere       ->  0% breadth at 10x, mean depth 5.0
        _write_depth(tmp, "S1", CDS, [0] * 50 + [20] * 50)
        _write_depth(tmp, "S2", CDS, [5] * 100)
        out = os.path.join(tmp, "custom")
        p = _run(out, [os.path.join(tmp, "S1"), os.path.join(tmp, "S2")])
        assert p.returncode == 0, p.stderr

        files = sorted(os.listdir(out))

        # depth profiles moved to depth_profiles.py: no linegraph TSVs here
        profiles = [f for f in files if f.startswith("coverage_profile_")]
        assert profiles == [], "coverage_mqc must not write profile TSVs: %s" % profiles

        # heatmaps: header + one row per CDS
        for fname, expect_s1, expect_s2 in (
            ("coverage_breadth_heatmap_mqc.tsv", 50.0, 0.0),
            ("coverage_depth_heatmap_mqc.tsv", 10.0, 5.0),
        ):
            assert fname in files, files
            hlines = [l for l in open(os.path.join(out, fname)).read().splitlines()
                      if not l.startswith("#")]
            assert hlines[0] == "\tS1\tS2", hlines[0]
            assert hlines[1].startswith(CDS + "\t"), hlines[1]
            v1, v2 = [float(x) for x in hlines[1].split("\t")[1:]]
            assert abs(v1 - expect_s1) < 0.01 and abs(v2 - expect_s2) < 0.01, (fname, v1, v2, expect_s1, expect_s2)
        print("PASS: coverage_mqc writes breadth/depth heatmaps and no profile TSVs")
    finally:
        shutil.rmtree(tmp)


def test_no_coverage_writes_nothing():
    """A sample with zero depth everywhere must produce no custom-content files."""
    tmp = tempfile.mkdtemp(prefix="mm_covmqc_empty_")
    try:
        _write_depth(tmp, "S1", CDS, [0] * 100)
        out = os.path.join(tmp, "custom")
        p = _run(out, [os.path.join(tmp, "S1")])
        assert p.returncode == 0, p.stderr
        assert os.listdir(out) == [], os.listdir(out)
        print("PASS: coverage_mqc writes nothing when no CDS has coverage")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_heatmaps_only()
    test_no_coverage_writes_nothing()
    print("all coverage_mqc tests passed")
