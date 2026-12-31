#!/usr/bin/env python3
"""MultiQC custom-content coverage heatmaps generated from the per-CDS depth TSVs.

Reads ``<sample_dir>/assembly/<cds>_depth.tsv`` (columns ref, pos, depth) for every
sample and writes custom-content files that MultiQC renders as plots:

  coverage_breadth_<N>x_heatmap_mqc.tsv one heatmap per requested breadth
                                  threshold (``--breadth-thresholds``):
                                  % of the CDS covered at >= <N>x, one row per
                                  covered CDS, one column per sample.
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


def parse_thresholds(value):
    """Parse ``--breadth-thresholds``: comma-separated positive integers.

    Deduplicates while preserving the given order; raises SystemExit with a
    clear message on anything that is not a positive integer.
    """
    thresholds = []
    for part in str(value).split(","):
        part = part.strip()
        try:
            n = int(part)
        except ValueError:
            raise SystemExit(
                "coverage_mqc: invalid --breadth-thresholds value %r "
                "(expected comma-separated positive integers, e.g. '1,10,20')" % part)
        if n <= 0:
            raise SystemExit(
                "coverage_mqc: invalid --breadth-thresholds value %r "
                "(thresholds must be > 0)" % part)
        if n not in thresholds:
            thresholds.append(n)
    return thresholds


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


def write_heatmap(path, sid, title, description, rows, folded_desc=False):
    """rows: {cds: {sample: value}} -> heatmap custom content TSV (CDS x sample).

    When folded_desc is set the description is written as a YAML folded scalar
    ('>-'): MultiQC 1.35 parses the '#' header block with yaml.safe_load, so
    text containing ': ' sequences must not sit in a plain scalar and the key
    must not be repeated (only the last line would survive).
    """
    samples = sorted({s for row in rows.values() for s in row})
    with open(path, "w", newline="\n") as fh:
        fh.write("# id: '%s'\n" % sid)
        fh.write("# parent_id: 'minmutfinder_coverage_summary'\n")
        fh.write("# parent_name: 'Target coverage summary'\n")
        fh.write("# parent_description: 'Per-CDS breadth and mean depth across samples'\n")
        fh.write("# section_name: '%s'\n" % title)
        if folded_desc:
            fh.write("# description: >-\n")
            for line in description.split("\n"):
                fh.write("#   " + line + "\n")
        else:
            fh.write("# description: '%s'\n" % description)
        fh.write("# plot_type: 'heatmap'\n")
        fh.write("# pconfig:\n")
        fh.write("#     id: '%s_plot'\n" % sid)
        fh.write("#     title: '%s'\n" % title)
        fh.write("\t" + "\t".join(samples) + "\n")
        for cds in sorted(rows):
            vals = [str(rows[cds].get(s, 0)) for s in samples]
            fh.write(cds.replace("\t", " ") + "\t" + "\t".join(vals) + "\n")


def breadth_description(t):
    """Description for the breadth-at-<t>x heatmap, as folded-YAML lines."""
    return (
        "Percent of each CDS covered at >=%dx depth. Rows are genes, columns are samples.\n"
        "Each cell is the percentage of the gene covered at %dx depth or more. "
        "Darker cells mean more complete coverage.\n"
        "Use this to spot genes that drop out in specific samples." % (t, t)
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, help="directory for the *_mqc.tsv files")
    ap.add_argument("--breadth-thresholds", default="10",
                    help="comma-separated positive integers; one breadth heatmap "
                         "is written per threshold (default: 10)")
    ap.add_argument("sample_dirs", nargs="+", help="per-sample output directories")
    args = ap.parse_args()

    thresholds = parse_thresholds(args.breadth_thresholds)

    os.makedirs(args.out_dir, exist_ok=True)
    data = load(args.sample_dirs)

    covered = sorted(c for c, per_sample in data.items()
                     if any(max(ys) > 0 for _xs, ys in per_sample.values()))
    if not covered:
        print("coverage_mqc: no CDS has coverage; nothing written")
        return

    breadth_rows = {t: {} for t in thresholds}
    depth_rows = {}

    for cds in covered:
        depth_rows[cds] = {}
        for sample, (_xs, ys) in data[cds].items():
            n = len(ys) or 1
            for t in thresholds:
                breadth_rows[t].setdefault(cds, {})[sample] = round(
                    100.0 * sum(1 for y in ys if y >= t) / n, 1)
            depth_rows[cds][sample] = round(sum(ys) / n, 2)

    for t in thresholds:
        write_heatmap(
            os.path.join(args.out_dir, "coverage_breadth_%dx_heatmap_mqc.tsv" % t),
            "minmutfinder_coverage_breadth_%d" % t,
            "Coverage breadth at %dx (%%) per CDS" % t,
            breadth_description(t),
            breadth_rows[t],
            folded_desc=True)
    write_heatmap(
        os.path.join(args.out_dir, "coverage_depth_heatmap_mqc.tsv"),
        "minmutfinder_coverage_depth",
        "Mean read depth per CDS",
        "Mean read depth over each CDS",
        depth_rows)

    print("coverage_mqc: wrote %d breadth heatmap(s) + mean-depth heatmap "
          "(%d covered CDS) to %s"
          % (len(thresholds), len(covered), args.out_dir))


if __name__ == "__main__":
    main()
