#!/usr/bin/env python3
"""MultiQC custom-content coverage visuals generated from the per-CDS depth TSVs.

Reads `<sample_dir>/assembly/<cds>_depth.tsv` (columns ref, pos, depth) for every
sample and writes custom-content files that MultiQC renders as plots:

  coverage_profile_<cds>_mqc.tsv  linegraph: mean read depth per ~200-bin profile
                                  along each covered CDS, one line per sample.
  coverage_breadth_heatmap_mqc.tsv heatmap: % of the CDS covered at >= 10x,
                                  one row per covered CDS, one column per sample.
  coverage_depth_heatmap_mqc.tsv   heatmap: mean read depth per covered CDS x sample.

MultiQC custom-content formats used here (multiqc 1.35):

* linegraph (multi-sample): first column = sample name, the remaining columns are
  the y values, and the first row has an EMPTY first cell plus the x values
  (positions). MultiQC turns that into {sample: {x: y}}.
* heatmap: first row has an empty first cell plus the column (sample) names, the
  first column of every data row is the row (CDS) label, and the cells are numeric.

Only CDSs with coverage (max depth > 0) in at least one sample are written.
"""
import argparse
import glob
import math
import os

MAX_BINS = 200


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


def bin_profile(ys, binsize):
    """Mean depth per bin -> list of floats (rounded)."""
    sums = {}
    counts = {}
    for i, y in enumerate(ys):
        b = i // binsize
        sums[b] = sums.get(b, 0) + y
        counts[b] = counts.get(b, 0) + 1
    out = []
    for b in range(max(sums) + 1 if sums else 0):
        n = counts.get(b, 0)
        out.append(round(sums.get(b, 0) / n, 1) if n else 0)
    return out


def write_profile(path, cds, profiles, binsize):
    """profiles: {sample: [depth per bin]} -> linegraph custom content TSV."""
    sid = "minmutfinder_depth_" + safe_id(cds)
    samples = sorted(profiles)
    nbins = max(len(v) for v in profiles.values()) if profiles else 0
    # x = bin midpoint (1-based positions)
    xs = [i * binsize + binsize // 2 + 1 for i in range(nbins)]
    with open(path, "w", newline="\n") as fh:
        fh.write("# id: '%s'\n" % sid)
        fh.write("# parent_id: 'minmutfinder_coverage_profiles'\n")
        fh.write("# parent_name: 'Target coverage profiles'\n")
        fh.write("# parent_description: 'Read depth along each CDS target (CDS-mapped reads)'\n")
        fh.write("# section_name: 'Depth profile - %s'\n" % cds.replace("'", ""))
        fh.write("# description: 'Mean read depth per ~%d bp bin along %s'\n" % (binsize, cds.replace("'", "")))
        fh.write("# plot_type: 'linegraph'\n")
        fh.write("# pconfig:\n")
        fh.write("#     id: '%s_plot'\n" % sid)
        fh.write("#     title: 'Depth profile - %s'\n" % cds.replace("'", ""))
        fh.write("#     xlab: 'CDS position (bp)'\n")
        fh.write("#     ylab: 'Read depth'\n")
        fh.write("#     ymin: 0\n")
        fh.write("\t" + "\t".join(str(x) for x in xs) + "\n")
        for s in samples:
            vals = profiles[s]
            vals = vals + [0] * (nbins - len(vals))
            fh.write(s + "\t" + "\t".join(str(v) for v in vals) + "\n")
    return sid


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
    n_profiles = 0

    for cds in covered:
        per_sample = data[cds]
        length = max(max(xs) for xs, _ys in per_sample.values())
        binsize = max(1, math.ceil(length / MAX_BINS))
        profiles = {}
        for sample, (_xs, ys) in per_sample.items():
            profiles[sample] = bin_profile(ys, binsize)
        write_profile(
            os.path.join(args.out_dir, "coverage_profile_%s_mqc.tsv" % safe_id(cds)),
            cds, profiles, binsize)
        n_profiles += 1

        breadth_rows[cds] = {}
        depth_rows[cds] = {}
        for sample, (_xs, ys) in per_sample.items():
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

    print("coverage_mqc: wrote %d CDS depth profiles + 2 heatmaps to %s"
          % (n_profiles, args.out_dir))


if __name__ == "__main__":
    main()
