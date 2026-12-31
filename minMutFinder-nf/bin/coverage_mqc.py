#!/usr/bin/env python3
"""MultiQC custom-content coverage heatmaps generated from the per-CDS depth TSVs.

Reads ``<sample_dir>/assembly/<cds>_depth.tsv`` (columns ref, pos, depth) for every
sample and writes custom-content files that MultiQC renders as plots:

  coverage_breadth_heatmap_mqc.tsv heatmap: % of the CDS covered at >= 10x,
                                  one row per covered CDS, one column per sample.
  coverage_depth_heatmap_mqc.tsv   heatmap: mean read depth per covered CDS x sample.

Per-CDS depth profiles are no longer written here: depth_profiles.py
writes one full-resolution Plotly line plot per CDS instead (one line
per sample, x = CDS position, y = depth).

MultiQC custom-content formats used here (multiqc 1.35):
* heatmap: first row has an empty first cell plus the column (sample) names, the
  first column of every data row is the row (CDS) label, and the cells are numeric.

Only CDSs with coverage (max depth > 0) in at least one sample are written.
"""
import argparse
import glob
import os


def safe_id(name):
    """MultiQC ids must be simple: keep [A-Za-z0-9_]."""
    return "".join(c if (c.isalnum() or c == "_") else "_" for c in name)


def read_depth(path):
    """Read a depth TSV (ref, pos, depth) -> (positions, depths)."""
    xs, ys = [], []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            try:
                xs.append(int(parts[1]))
                ys.append(int(parts[2]))
            except ValueError:
                continue  # header line
    return xs, ys


def load(sample_dirs):
    """Return {cds: {sample: (xs, ys)}} for every sample dir that has depth TSVs."""
    data = {}
    for d in sample_dirs:
        sample = os.path.basename(os.path.normpath(d))
        for f in sorted(glob.glob(os.path.join(d, "assembly", "*_depth.tsv"))):
            cds = os.path.basename(f)[: -len("_depth.tsv")]
            xs, ys = read_depth(f)
            if xs:
                data.setdefault(cds, {})[sample] = (xs, ys)
    return data


def write_heatmap(path, sid, title, description, rows):
    """rows: {cds: {sample: value}} -> heatmap custom content TSV (CDS x sample)."""
    samples = sorted({s for row in rows.values() for s in row})
    with open(path, "w", newline="\n") as fh:
        fh.write("# id: '%s'\n" % sid)
        fh.write("# parent_id: 'minmutfinder_coverage_summary'\n")
        fh.write("# parent_name: 'Target coverage summary'\n")
        fh.write("# parent_description: 'Per-CDS breadth and mean depth across samples'\n")
        fh.write("# section_name: '%s'\n" % title)
        fh.write("# description: '%s'\n" % description)
        fh.write("# plot_type: 'heatmap'\n")
        fh.write("# pconfig:\n")
        fh.write("#     id: '%s_plot'\n" % sid)
        fh.write("#     title: '%s'\n" % title)
        fh.write("\t" + "\t".join(samples) + "\n")
        for cds in sorted(rows):
            vals = [str(rows[cds].get(s, 0)) for s in samples]
            fh.write(cds.replace("\t", " ") + "\t" + "\t".join(vals) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, help="directory for the *_mqc.tsv files")
    ap.add_argument("sample_dirs", nargs="+", help="per-sample output directories")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    data = load(args.sample_dirs)

    covered = sorted(c for c, per_sample in data.items()
                     if any(max(ys) > 0 for _xs, ys in per_sample.values()))
    if not covered:
        print("coverage_mqc: no CDS has coverage; nothing written")
        return

    breadth_rows = {}
    depth_rows = {}

    for cds in covered:
        breadth_rows[cds] = {}
        depth_rows[cds] = {}
        for sample, (_xs, ys) in data[cds].items():
            n = len(ys) or 1
            breadth = 100.0 * sum(1 for y in ys if y >= 10) / n
            breadth_rows[cds][sample] = round(breadth, 1)
            depth_rows[cds][sample] = round(sum(ys) / n, 2)

    write_heatmap(
        os.path.join(args.out_dir, "coverage_breadth_heatmap_mqc.tsv"),
        "minmutfinder_coverage_breadth",
        "Coverage breadth at 10x (%) per CDS",
        "Percent of each CDS covered at >=10x depth",
        breadth_rows)
    write_heatmap(
        os.path.join(args.out_dir, "coverage_depth_heatmap_mqc.tsv"),
        "minmutfinder_coverage_depth",
        "Mean read depth per CDS",
        "Mean read depth over each CDS",
        depth_rows)

    print("coverage_mqc: wrote 2 heatmaps (%d covered CDS) to %s"
          % (len(covered), args.out_dir))


if __name__ == "__main__":
    main()
