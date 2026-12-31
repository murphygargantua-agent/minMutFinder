#!/usr/bin/env python3
"""Unit tests for bin/coverage_mqc.py (MultiQC coverage custom content).

coverage_mqc.py writes ONLY the heatmaps: one breadth heatmap per requested
threshold (``--breadth-thresholds``, default '10' -> ``coverage_breadth_10x_...``)
plus the mean-depth heatmap; the per-CDS depth profiles moved to
depth_profiles.py (Plotly HTML), so no coverage_profile_*.tsv linegraph files
may be produced here.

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


def _run(out_dir, sample_dirs, thresholds=None):
    cmd = [sys.executable, SCRIPT, "--out-dir", out_dir]
    if thresholds is not None:
        cmd += ["--breadth-thresholds", thresholds]
    return subprocess.run(cmd + sample_dirs, capture_output=True, text=True)


def _cells(path):
    """Return (header, {cds: [values...]}) from a heatmap TSV."""
    hlines = [l for l in open(path).read().splitlines() if not l.startswith("#")]
    assert hlines[0].startswith("\t"), hlines[0]
    vals = [float(x) for x in hlines[1].split("\t")[1:]]
    return hlines[0], vals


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

        # default threshold 10 -> breadth heatmap is per-threshold named
        for fname, expect_s1, expect_s2 in (
            ("coverage_breadth_10x_heatmap_mqc.tsv", 50.0, 0.0),
            ("coverage_depth_heatmap_mqc.tsv", 10.0, 5.0),
        ):
            assert fname in files, files
            header, vals = _cells(os.path.join(out, fname))
            assert header == "\tS1\tS2", header
            assert vals[0] is not None
            assert abs(vals[0] - expect_s1) < 0.01 and abs(vals[1] - expect_s2) < 0.01, (fname, vals, expect_s1, expect_s2)

        # the legacy single-threshold file/id must be gone
        assert "coverage_breadth_heatmap_mqc.tsv" not in files, files
        text = open(os.path.join(out, "coverage_breadth_10x_heatmap_mqc.tsv")).read()
        assert "# id: 'minmutfinder_coverage_breadth_10'" in text, text
        assert "# section_name: 'Coverage breadth at 10x (%) per CDS'" in text, text
        assert "# description: >-" in text, text
        assert "Percent of each CDS covered at >=10x depth." in text, text
        depth_text = open(os.path.join(out, "coverage_depth_heatmap_mqc.tsv")).read()
        assert "# id: 'minmutfinder_coverage_depth'" in depth_text, depth_text
        print("PASS: coverage_mqc writes breadth/depth heatmaps and no profile TSVs")
    finally:
        shutil.rmtree(tmp)


def test_multiple_thresholds():
    """--breadth-thresholds 1,10,20 -> three breadth heatmaps with distinct ids."""
    tmp = tempfile.mkdtemp(prefix="mm_covmqc_multi_")
    try:
        # S1: half the CDS at 20x -> 50% at 1x, 10x and 20x, mean depth 10.0
        # S2: 5x everywhere       -> 100% at 1x, 0% at 10x and 20x, mean depth 5.0
        _write_depth(tmp, "S1", CDS, [0] * 50 + [20] * 50)
        _write_depth(tmp, "S2", CDS, [5] * 100)
        out = os.path.join(tmp, "custom")
        p = _run(out, [os.path.join(tmp, "S1"), os.path.join(tmp, "S2")],
                 thresholds="1,10,20")
        assert p.returncode == 0, p.stderr

        files = sorted(os.listdir(out))
        for t, expect_s1, expect_s2 in ((1, 50.0, 100.0), (10, 50.0, 0.0),
                                        (20, 50.0, 0.0)):
            fname = "coverage_breadth_%dx_heatmap_mqc.tsv" % t
            assert fname in files, files
            header, vals = _cells(os.path.join(out, fname))
            assert header == "\tS1\tS2", header
            assert abs(vals[0] - expect_s1) < 0.01 and abs(vals[1] - expect_s2) < 0.01, (t, vals)
            text = open(os.path.join(out, fname)).read()
            assert ("# id: 'minmutfinder_coverage_breadth_%d'" % t) in text, text
            assert ("# section_name: 'Coverage breadth at %dx (%%) per CDS'" % t) in text, text

        # distinct values across thresholds (depth heatmap unchanged)
        assert "coverage_breadth_heatmap_mqc.tsv" not in files, files
        assert "coverage_depth_heatmap_mqc.tsv" in files, files

        # a second sample layout: [5]*100 everywhere -> 1x, 10x, 20x all 0% for
        # S2 above; use a depths case where all thresholds coincide instead:
        # [0]*50+[20]*50 gives 50.0 at every threshold (checked for S1 above).
        print("PASS: --breadth-thresholds 1,10,20 writes three breadth heatmaps")
    finally:
        shutil.rmtree(tmp)


def test_distinct_depths_per_threshold():
    """The spec's two depth patterns: [5]*100 -> 1x=100, 10x=0, 20x=0;
    [0]*50+[20]*50 -> 50.0 at all three thresholds."""
    tmp = tempfile.mkdtemp(prefix="mm_covmqc_distinct_")
    try:
        _write_depth(tmp, "S1", CDS, [5] * 100)
        out = os.path.join(tmp, "custom")
        p = _run(out, [os.path.join(tmp, "S1")], thresholds="1,10,20")
        assert p.returncode == 0, p.stderr
        expect = {1: 100.0, 10: 0.0, 20: 0.0}
        for t, v in expect.items():
            _header, vals = _cells(os.path.join(
                out, "coverage_breadth_%dx_heatmap_mqc.tsv" % t))
            assert abs(vals[0] - v) < 0.01, (t, vals, v)

        out2 = os.path.join(tmp, "custom2")
        shutil.rmtree(out)
        _write_depth(tmp, "S1", CDS, [0] * 50 + [20] * 50)
        p = _run(out2, [os.path.join(tmp, "S1")], thresholds="1,10,20")
        assert p.returncode == 0, p.stderr
        for t in (1, 10, 20):
            _header, vals = _cells(os.path.join(
                out2, "coverage_breadth_%dx_heatmap_mqc.tsv" % t))
            assert abs(vals[0] - 50.0) < 0.01, (t, vals)
        print("PASS: thresholds give distinct values for [5]*100 and [0]*50+[20]*50")
    finally:
        shutil.rmtree(tmp)


def test_invalid_thresholds_rejected():
    """Non-integer / non-positive thresholds must fail with a clear error."""
    tmp = tempfile.mkdtemp(prefix="mm_covmqc_bad_")
    try:
        _write_depth(tmp, "S1", CDS, [20] * 100)
        out = os.path.join(tmp, "custom")
        for bad in ("0", "abc"):
            p = _run(out, [os.path.join(tmp, "S1")], thresholds=bad)
            assert p.returncode != 0, ("expected failure for %r" % bad, p.stdout)
            assert "breadth-thresholds" in (p.stderr + p.stdout), (bad, p.stderr, p.stdout)
        assert not os.path.exists(out) or not [f for f in os.listdir(out)
                                               if f.startswith("coverage_breadth_")], \
            os.listdir(out)
        print("PASS: invalid --breadth-thresholds values are rejected")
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
    test_multiple_thresholds()
    test_distinct_depths_per_threshold()
    test_invalid_thresholds_rejected()
    test_no_coverage_writes_nothing()
    print("all coverage_mqc tests passed")
