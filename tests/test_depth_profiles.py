#!/usr/bin/env python3
"""Unit tests for bin/depth_profiles.py (per-CDS Plotly depth-profile HTML).

For every covered CDS the script writes exactly one
``depth_profile_<safe_id>.html`` containing a Plotly figure with one line
(trace) per sample at full per-position resolution: x = CDS position,
y = read depth. The embedded Plotly JSON (first argument of
``Plotly.newPlot``) is parsed so the assertion checks the real per-position
data arrays, not just substrings of the HTML.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
SCRIPT = os.path.join(BIN, "depth_profiles.py")
CDS = "UL54|NC_006273.2"
SAFE_CDS = "UL54_NC_006273_2"          # safe_id(CDS)
OUT_NAME = "depth_profile_%s.html" % SAFE_CDS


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


def _parse_plotly(html):
    """Return (traces, layout) parsed from the Plotly.newPlot JSON call."""
    i = html.find("Plotly.newPlot")
    assert i != -1, "no Plotly.newPlot call in HTML"
    start = html.find("[", i)
    decoder = json.JSONDecoder()
    traces, end = decoder.raw_decode(html[start:])
    lstart = html.find("{", start + end)
    layout, _ = decoder.raw_decode(html[lstart:])
    return traces, layout


def test_one_html_per_covered_cds():
    tmp = tempfile.mkdtemp(prefix="mm_dp_")
    try:
        # S1: 0x for the first half then flat 20x; S2B: ramp 1..100
        depths_s1 = [0] * 50 + [20] * 50
        depths_s2b = list(range(1, 101))
        _write_depth(tmp, "S1", CDS, depths_s1)
        _write_depth(tmp, "S2B", CDS, depths_s2b)
        out = os.path.join(tmp, "plots")
        p = _run(out, [os.path.join(tmp, "S1"), os.path.join(tmp, "S2B")])
        assert p.returncode == 0, p.stderr

        files = sorted(os.listdir(out))
        assert files == [OUT_NAME], files

        html = open(os.path.join(out, OUT_NAME)).read()

        # sample names and CDS title are present
        assert '"S1"' in html, "S1 missing from HTML"
        assert '"S2B"' in html, "S2B missing from HTML"
        assert "Depth profile - %s" % CDS in html, "CDS title missing"

        # full per-position data: parse the embedded Plotly JSON
        traces, layout = _parse_plotly(html)
        assert len(traces) == 2, [t.get("name") for t in traces]
        by_name = {t["name"]: t for t in traces}
        assert sorted(by_name) == ["S1", "S2B"], sorted(by_name)

        n = 100  # positions written per sample
        for name, expected in (("S1", depths_s1), ("S2B", depths_s2b)):
            x, y = by_name[name]["x"], by_name[name]["y"]
            assert len(x) == n, (name, "expected %d x values, got %d" % (n, len(x)))
            assert len(y) == n, (name, "expected %d y values, got %d" % (n, len(y)))
            assert x == list(range(1, n + 1)), (name, x[:5], x[-5:])
            assert y == expected, (name, y[:10])

        # distinctive depth values really made it into the data arrays
        assert by_name["S1"]["y"][50] == 20, by_name["S1"]["y"][45:55]
        assert by_name["S2B"]["y"][76] == 77, by_name["S2B"]["y"][76]

        assert layout.get("title", {}).get("text") == "Depth profile - %s" % CDS, layout.get("title")
        print("PASS: depth_profiles writes one full-resolution Plotly HTML per covered CDS")
    finally:
        shutil.rmtree(tmp)


def test_no_coverage_writes_nothing():
    """A sample with zero depth everywhere must produce no HTML files."""
    tmp = tempfile.mkdtemp(prefix="mm_dp_empty_")
    try:
        _write_depth(tmp, "S1", CDS, [0] * 100)
        out = os.path.join(tmp, "plots")
        p = _run(out, [os.path.join(tmp, "S1")])
        assert p.returncode == 0, p.stderr
        assert os.listdir(out) == [], os.listdir(out)
        print("PASS: depth_profiles writes nothing when no CDS has coverage")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_one_html_per_covered_cds()
    test_no_coverage_writes_nothing()
    print("all depth_profiles tests passed")
