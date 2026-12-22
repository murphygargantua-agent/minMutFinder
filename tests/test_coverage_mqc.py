#!/usr/bin/env python3
"""Unit tests for bin/coverage_mqc.py (MultiQC coverage custom content).

The generated files must follow the MultiQC 1.35 custom-content TSV layouts:
  * linegraph: first row is ``\\t`` + x values (empty first cell), then one row
    per sample (``sample\\ty0\\ty1...``).  An x-column + sample-columns table makes
    MultiQC fail with "could not convert string to float: '<sample>'".
  * heatmap: header row ``\\t`` + column labels, data rows ``rowlabel\\tv1\\tv2...``.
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


def test_profiles_and_heatmaps():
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
        profiles = [f for f in files if f.startswith("coverage_profile_")]
        assert profiles == ["coverage_profile_UL54_NC_006273_2_mqc.tsv"], files

        lines = open(os.path.join(out, profiles[0])).read().splitlines()
        header_comments = [l for l in lines if l.startswith("#")]
        data = [l for l in lines if not l.startswith("#")]
        assert any("plot_type: 'linegraph'" in l for l in header_comments), lines[:12]
        assert any("parent_id: 'minmutfinder_coverage_profiles'" in l for l in header_comments)

        # first data row: empty first cell + x values
        assert data[0].startswith("\t"), "linegraph header row must have an empty first cell"
        xs = data[0].split("\t")[1:]
        assert len(xs) >= 1 and all(x.strip().isdigit() for x in xs), xs[:5]

        # one row per sample
        rows = {r.split("\t")[0]: r.split("\t")[1:] for r in data[1:]}
        assert sorted(rows) == ["S1", "S2"], rows.keys()
        assert len(rows["S1"]) == len(xs) and len(rows["S2"]) == len(xs)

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
        print("PASS: coverage_mqc writes linegraph profiles + breadth/depth heatmaps")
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
    test_profiles_and_heatmaps()
    test_no_coverage_writes_nothing()
    print("all coverage_mqc tests passed")
