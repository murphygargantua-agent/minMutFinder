#!/usr/bin/env python3
"""Cohort depth-profile figures: one Plotly line plot per covered CDS.

For every CDS with coverage (max depth > 0) in at least one sample,
writes ``<out-dir>/depth_profile_<cds>.html`` with one line per sample
directory: x = CDS position (bp), y = read depth at that position,
at full per-position resolution (no binning). Clicking a legend entry
isolates a sample; hovering shows sample, position and depth.

Replaces the binned MultiQC ``linegraph`` depth profiles previously
written by coverage_mqc.py, which crammed every sample onto one
MultiQC axis. The breadth/depth heatmaps in coverage_mqc.py are
unchanged.

Input: ``<sample_dir>/assembly/<cds>_depth.tsv`` (columns ref, pos,
depth) as written by by_protein_analysis.py from ``samtools depth
-a`` on the reference-mapped BAM.
"""
import argparse
import os

import plotly.graph_objects as go

from coverage_mqc import load, safe_id


def write_depth_profile(path, cds, per_sample):
    """per_sample: {sample: (positions, depths)} -> Plotly HTML file."""
    fig = go.Figure()
    for sample in sorted(per_sample):
        xs, ys = per_sample[sample]
        fig.add_trace(
            go.Scatter(
                x=xs, y=ys, mode="lines", name=sample,
                hovertemplate="%{text}<br>position %{x}<br>depth %{y}<extra></extra>",
                text=[sample] * len(xs),
            )
        )
    fig.update_layout(
        title_text="Depth profile - %s" % cds,
        annotations=[dict(
            text="One line per sample: x is position along the gene, y is read "
                 "depth at that position, at full resolution. Click a legend "
                 "entry to isolate a sample. Dips below 20x are the positions "
                 "masked to <code>N</code> in the consensus.",
            xref="paper", yref="paper", x=0, y=1.08, xanchor="left",
            showarrow=False, font=dict(size=12))],
        margin=dict(t=140),
        xaxis_title="CDS position (bp)",
        yaxis_title="Read depth",
        yaxis=dict(autorange=True),
        height=420,
        legend=dict(title_text="Sample"),
        hovermode="closest",
    )
    with open(path, "w") as fh:
        fh.write(fig.to_html(include_plotlyjs="cdn"))
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True,
                    help="directory for the depth_profile_*.html files")
    ap.add_argument("sample_dirs", nargs="+", help="per-sample output directories")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    data = load(args.sample_dirs)

    covered = sorted(
        c for c, per_sample in data.items()
        if any(max(ys) > 0 for _xs, ys in per_sample.values())
    )
    if not covered:
        print("depth_profiles: no CDS has coverage; nothing written")
        return

    for cds in covered:
        write_depth_profile(
            os.path.join(args.out_dir, "depth_profile_%s.html" % safe_id(cds)),
            cds, data[cds])
    print("depth_profiles: wrote %d per-CDS depth profiles to %s"
          % (len(covered), args.out_dir))


if __name__ == "__main__":
    main()
