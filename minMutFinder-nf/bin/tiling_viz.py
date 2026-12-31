#!/usr/bin/env python3
"""Per-sample target coverage plots for minMutFinder.

Produces three outputs under <out_dir>:

  plots/coverage_tracks.html   depth vs CDS position for every covered CDS (plotly)
  plots/read_tiling.html       read-level tiling per CDS, IGV-style (plotly)
  qc/<sample>_coverage_mqc.csv MultiQC custom-content coverage table (per CDS)

Inputs come from earlier pipeline stages:
  assembly/prot_names.txt            list of CDS names (one per line)
  assembly/<cds>_depth.tsv           samtools depth -a output (ref, pos, depth)
  assembly/<sample>_reads-mapped_to_prot.sam  reads mapped to the CDS reference

If no CDS has any coverage nothing is written (optional outputs), so the
MultiQC coverage section is simply absent for empty samples.
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

import plotly.graph_objects as go
from plotly.subplots import make_subplots

ALIGNED_OPS = set("M=X")


def parse_cigar_blocks(pos, cigar):
    """Return the aligned reference blocks of an alignment as (start, end) 1-based."""
    blocks = []
    cur = pos
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
            continue
        n = int(num) if num else 1
        num = ""
        if ch in ALIGNED_OPS:
            blocks.append((cur, cur + n - 1))
            cur += n
        elif ch in ("D", "N"):
            cur += n
        # I, S, H, P do not consume the reference
    return blocks


def read_depth(path):
    """Read a samtools depth TSV (ref, pos, depth) -> (positions, depths)."""
    xs, ys = [], []
    with open(path) as fh:
        first = fh.readline()
        # Header line is 'ref\tpos\tdepth'; tolerate header-less files too.
        try:
            int(first.split("\t")[1])
            fh.seek(0)
        except (IndexError, ValueError):
            pass
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            try:
                xs.append(int(parts[1]))
                ys.append(int(parts[2]))
            except ValueError:
                continue
    return xs, ys


def read_sam(sam_path, wanted_cds):
    """Collect primary aligned blocks per CDS from a SAM file."""
    reads = defaultdict(list)
    with open(sam_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            flag = int(f[1])
            if flag & 0x4 or flag & 0x100 or flag & 0x800:  # unmapped / secondary / supplementary
                continue
            rname = f[2]
            if rname not in wanted_cds:
                continue
            try:
                pos = int(f[3])
            except ValueError:
                continue
            cigar = f[5]
            if cigar in ("", "*"):
                continue
            blocks = parse_cigar_blocks(pos, cigar)
            if not blocks:
                continue
            reads[rname].append((blocks[0][0], blocks[-1][1], blocks, "-" if flag & 0x10 else "+"))
    return reads


def pack_rows(intervals):
    """Greedy interval packing: assign each interval a display row."""
    order = sorted(range(len(intervals)), key=lambda i: (intervals[i][0], intervals[i][1]))
    row_ends = []
    rows = [0] * len(intervals)
    for i in order:
        start, end = intervals[i][0], intervals[i][1]
        placed = False
        for r, last_end in enumerate(row_ends):
            if start > last_end:
                rows[i] = r
                row_ends[r] = end
                placed = True
                break
        if not placed:
            rows[i] = len(row_ends)
            row_ends.append(end)
    return rows, len(row_ends)


def coverage_figure(covered, depth):
    """Subplot grid: depth vs position for every covered CDS."""
    n = len(covered)
    cols = 2 if n > 1 else 1
    rows_n = (n + cols - 1) // cols
    fig = make_subplots(
        rows=rows_n, cols=cols,
        subplot_titles=covered,
        vertical_spacing=min(0.3 / max(rows_n, 1), 0.1),
        horizontal_spacing=0.08,
    )
    for i, cds in enumerate(covered):
        r, c = divmod(i, cols)
        xs, ys = depth[cds]
        fig.add_trace(
            go.Scatter(x=xs, y=ys, mode="lines", name=cds,
                       fill="tozeroy", line=dict(width=1, color="#2243f5"),
                       hovertemplate="%{x}<br>depth %{y}<extra>" + cds + "</extra>"),
            row=r + 1, col=c + 1,
        )
        fig.update_xaxes(title_text="CDS position (bp)", row=r + 1, col=c + 1,
                         rangeslider_visible=False)
        fig.update_yaxes(title_text="depth", row=r + 1, col=c + 1)
    fig.update_layout(title_text="Coverage tracks (mapped reads per CDS)", height=320 * rows_n,
                      showlegend=False)
    return fig.to_html(include_plotlyjs="cdn")


def tiling_figure(reads, max_per_cds=200):
    """Subplot grid: read-level tiling (each read = a segment across the CDS)."""
    cds_with_reads = sorted(reads)
    n = len(cds_with_reads)
    cols = 2 if n > 1 else 1
    rows_n = (n + cols - 1) // cols
    fig = make_subplots(
        rows=rows_n, cols=cols,
        subplot_titles=cds_with_reads,
        vertical_spacing=min(0.3 / max(rows_n, 1), 0.1),
        horizontal_spacing=0.08,
    )
    for i, cds in enumerate(cds_with_reads):
        r, c = divmod(i, cols)
        rs = reads[cds]
        # Deterministic subsample for very deep CDSs (keep coverage of the whole span).
        if len(rs) > max_per_cds:
            step = len(rs) / max_per_cds
            rs = [rs[int(i * step)] for i in range(max_per_cds)]
        rows_idx, n_rows = pack_rows(rs)
        xline, yline = [], []
        for idx, (start, end, blocks, strand) in enumerate(rs):
            row = rows_idx[idx]
            for bstart, bend in blocks:
                xline.extend([bstart, bend, None])
                yline.extend([row, row, None])
        fig.add_trace(
            go.Scatter(x=xline, y=yline, mode="lines", name=cds,
                       line=dict(width=1.5, color="#2243f5"),
                       hoverinfo="skip"),
            row=r + 1, col=c + 1,
        )
        fig.update_xaxes(title_text="CDS position (bp)", row=r + 1, col=c + 1)
        fig.update_yaxes(title_text="read", row=r + 1, col=c + 1,
                         showticklabels=False)
    fig.update_layout(title_text="Read tiling on target CDSs", height=320 * rows_n,
                      showlegend=False)
    return fig.to_html(include_plotlyjs="cdn")


def write_coverage_table(path, sample, covered, depth, reads):
    """MultiQC custom-content table: one row per sample|CDS."""
    def san(v):
        return str(v).replace(",", ";").replace("\n", " ").replace("\r", " ")

    with open(path, "w", newline="") as fh:
        fh.write("# id: minmutfinder_coverage\n")
        fh.write("# plot_type: table\n")
        fh.write("# section_name: Target coverage (per CDS)\n")
        # YAML folded scalar ('>-'): MultiQC 1.35 yaml.safe_loads the '#' header
        # block; duplicate 'description:' keys would collapse to the last line.
        fh.write("# description: >-\n")
        fh.write("#   One row per sample and gene. `Length` is the consensus CDS length, `Reads` counts primary alignments to the gene, `Mean_depth` is the average depth across all positions, and `Breadth_*_pct` is the percentage of positions at or above 1x, 10x, or 20x.\n")
        fh.write("#   `Max_depth` is the deepest single position. Genes with no coverage in a sample have no row.\n")
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["Sample | CDS", "CDS", "Length", "Reads", "Mean_depth",
                    "Breadth_1x_pct", "Breadth_10x_pct", "Breadth_20x_pct", "Max_depth"])
        for cds in covered:
            xs, ys = depth[cds]
            n = len(xs) or 1
            n_reads = len(reads.get(cds, []))
            mean_depth = sum(ys) / n
            b1 = 100.0 * sum(1 for y in ys if y >= 1) / n
            b10 = 100.0 * sum(1 for y in ys if y >= 10) / n
            b20 = 100.0 * sum(1 for y in ys if y >= 20) / n
            w.writerow([san("%s | %s" % (sample, cds)), san(cds), len(xs), n_reads,
                        round(mean_depth, 2), round(b1, 1), round(b10, 1),
                        round(b20, 1), max(ys) if ys else 0])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--sample", required=True)
    args = ap.parse_args()

    assembly = os.path.join(args.out_dir, "assembly")
    plots = os.path.join(args.out_dir, "plots")
    qc = os.path.join(args.out_dir, "qc")
    os.makedirs(plots, exist_ok=True)
    os.makedirs(qc, exist_ok=True)

    names_file = os.path.join(assembly, "prot_names.txt")
    cds_names = []
    if os.path.isfile(names_file):
        with open(names_file) as fh:
            cds_names = [ln.strip() for ln in fh if ln.strip()]

    depth = {}
    covered = []
    for cds in cds_names:
        p = os.path.join(assembly, cds + "_depth.tsv")
        if not os.path.isfile(p):
            continue
        xs, ys = read_depth(p)
        if not xs:
            continue
        depth[cds] = (xs, ys)
        if max(ys) > 0:
            covered.append(cds)

    sam_path = os.path.join(assembly, args.sample + "_reads-mapped_to_prot.sam")
    reads = read_sam(sam_path, set(cds_names)) if os.path.isfile(sam_path) else {}

    if not covered and not reads:
        print("tiling_viz: no reads mapped to any CDS; skipping coverage figures")
        return

    cov_html = os.path.join(plots, "coverage_tracks.html")
    with open(cov_html, "w") as fh:
        fh.write(coverage_figure(covered, depth))
    print("wrote", cov_html)

    if reads:
        til_html = os.path.join(plots, "read_tiling.html")
        with open(til_html, "w") as fh:
            fh.write(tiling_figure(reads))
        print("wrote", til_html)

    if covered:
        mqc_csv = os.path.join(qc, args.sample + "_coverage_mqc.csv")
        write_coverage_table(mqc_csv, args.sample, covered, depth, reads)
        print("wrote", mqc_csv)


if __name__ == "__main__":
    main()
