#!/usr/bin/env python3
"""Verify the edge-case pipeline run (six synthetic failure-mode samples).

Usage: verify_edge_cases.py <run_dir>

Samples produced by minMutFinder-nf/generate_edge_case_data.py:
    normal, exact_ref, random_reads, bad_quality, low_coverage, no_reads

Checks:
  1. every sample dir exists and has qc/qc_metrics.csv + mutations/<s>_mutations.csv
     (header-only files are fine for the samples with no usable reads)
  2. all_qc_metrics.csv lists every sample; all_mutations.csv exists and is a
     valid CSV (covered samples contribute rows)
  3. covered samples have the coverage figures (plots/coverage_tracks.html,
     plots/read_tiling.html) and the coverage table qc/<s>_coverage_mqc.csv
  4. uncovered samples have NONE of those (tiling_viz must skip writing them:
     MultiQC aborts on a header-only custom-content CSV)
  5. the MultiQC report exists and carries the coverage sections
"""

import csv
import pathlib
import sys

SAMPLES = ['normal', 'exact_ref', 'random_reads', 'bad_quality', 'low_coverage', 'no_reads']
# Samples whose reads cannot yield any depth on the CDS reference.
UNCOVERED = {'random_reads', 'bad_quality', 'no_reads'}


def check_run(run_dir):
    problems = []
    run_dir = pathlib.Path(run_dir)

    for s in SAMPLES:
        sdir = run_dir / s
        if not sdir.is_dir():
            problems.append(f'{s}: missing sample dir')
            continue
        if not (sdir / 'qc' / 'qc_metrics.csv').exists():
            problems.append(f'{s}: missing qc/qc_metrics.csv')
        muts = sdir / 'mutations' / f'{s}_mutations.csv'
        if not muts.exists():
            problems.append(f'{s}: missing mutations/{s}_mutations.csv')

        cov_table = sdir / 'qc' / f'{s}_coverage_mqc.csv'
        cov_html = sdir / 'plots' / 'coverage_tracks.html'
        til_html = sdir / 'plots' / 'read_tiling.html'
        if s in UNCOVERED:
            for f in (cov_table, cov_html, til_html):
                if f.exists():
                    problems.append(f'{s}: unexpected coverage output {f.name} (no coverage expected)')
        else:
            for f in (cov_table, cov_html, til_html):
                if not f.exists() or f.stat().st_size == 0:
                    problems.append(f'{s}: missing/empty coverage output {f.name}')

    # merged tables
    qc_path = run_dir / 'all_qc_metrics.csv'
    if not qc_path.exists():
        problems.append('all_qc_metrics.csv: missing')
    else:
        with open(qc_path, newline='') as fh:
            rows = [r for r in csv.DictReader(fh) if r.get('sample')]
        found = {r['sample'] for r in rows}
        missing = [s for s in SAMPLES if s not in found]
        if missing:
            problems.append(f'all_qc_metrics.csv: samples {missing} not present')

    muts_path = run_dir / 'all_mutations.csv'
    if not muts_path.exists():
        problems.append('all_mutations.csv: missing')
    else:
        with open(muts_path, newline='') as fh:
            raw = list(csv.reader(fh))
        if not raw:
            problems.append('all_mutations.csv: empty file')
        else:
            header = raw[0]
            bad = [i for i, r in enumerate(raw[1:], start=2) if len(r) != len(header)]
            if bad:
                problems.append(f'all_mutations.csv: {len(bad)} row(s) with inconsistent column count')

    # multiqc report
    mc_dir = run_dir / 'multiqc_report'
    reports = list(mc_dir.glob('*.html'))
    if not reports:
        problems.append('multiqc report: missing')
    else:
        html = reports[0].read_text(errors='ignore')
        if 'minmutfinder_coverage_summary' not in html:
            problems.append('multiqc report: missing section minmutfinder_coverage_summary')
        if not list(run_dir.glob('plots/depth_profile_*.html')):
            problems.append('no per-CDS depth profile figures (plots/depth_profile_*.html)')

    return problems


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    problems = check_run(sys.argv[1])
    if problems:
        print('FAILURES:')
        for p in problems:
            print('  - ' + p)
        sys.exit(1)
    print('OK  edge cases:', ' '.join(SAMPLES))


if __name__ == '__main__':
    main()
