#!/usr/bin/env python3
"""Verify minMutFinder CI outputs for every run directory.

Usage: verify_outputs.py [--annotate] <run_dir1> <run_dir2> ...

--annotate: the run was executed with --annotate <tsv>; adds annotation-specific checks
            (annotated mutations CSV schema, all-mutations table in the MultiQC report).

Checks (regression tests):
  1. every sample produced a fastq/ dir with real QC reads
  2. every sample's fastp JSON reports the same number of R1/R2 reads
     and is *not* 0 (manifest/scan mode must stage real symlinks)
  3. no cross-wiring: the fastp JSON read count matches the QC FASTQ records
  4. all_mutations.csv and all_qc_metrics.csv exist, list every sample, have a
     consistent column count, and all_qc_metrics.csv keeps the read-level rows
     (reads_total / reads_filt_qc / reads_filt_qc_paired)
  5. per-sample coverage outputs exist: qc/<sample>_coverage_mqc.csv and the
     plots/coverage_tracks.html + plots/read_tiling.html figures
  6. the MultiQC report exists and carries the coverage heatmaps and the QC/
     coverage tables, plus the standalone per-CDS Plotly depth profile figures
     (plots/depth_profile_*.html)
  7. (--annotate) the mutations CSV has the annotated columns and the report
     carries the all-mutations table (minmutfinder_mutations), including at
     least one Annotated=yes row
"""

import csv
import json
import gzip
import pathlib
import sys


def read_fastq_gz(path):
    """Return the number of 4-line FASTQ records in a gzipped FASTQ."""
    with gzip.open(path, 'rt') as fh:
        return sum(1 for _ in fh) // 4


def check_run(run_dir, annotate=False):
    problems = []
    run_dir = pathlib.Path(run_dir)
    samples = ['Synth00', 'Synth01', 'Synth02']

    # 1. QC FASTQs populated, no cross-wiring
    for s in samples:
        qc_r1 = run_dir / s / 'fastq' / f'{s}_qc_R1.fastq.gz'
        qc_r2 = run_dir / s / 'fastq' / f'{s}_qc_R2.fastq.gz'
        if not qc_r1.exists():
            problems.append(f'{s}: missing {qc_r1.name}')
            continue
        n1 = read_fastq_gz(qc_r1)
        n2 = read_fastq_gz(qc_r2)
        if n1 == 0:
            problems.append(f'{s}: empty QC R1 (manifest staged a text file?)')
        if n2 == 0:
            problems.append(f'{s}: empty QC R2 (manifest staged a text file?)')

        # 2. fastp JSON has real counts
        fqr = run_dir / s / 'fastq' / f'{s}_fastp.json'
        if not fqr.exists():
            problems.append(f'{s}: missing {fqr.name}')
            continue
        with open(fqr) as fh:
            fp = json.load(fh)
        before = fp['summary']['before_filtering']
        after = fp['summary']['after_filtering']
        if before['total_reads'] == 0 or after['total_reads'] == 0:
            problems.append(f'{s}: fastp reported 0 reads (input not staged)')
        # fastp counts R1+R2 read ends that survived as pairs; each QC FASTQ holds
        # one read of the pair. The unpaired outputs are NOT in that count.
        if n1 * 2 != after['total_reads']:
            problems.append(f"{s}: fastp after_filtering {after['total_reads']} != 2 * QC R1 records {n1} (cross-wire?)")

        # Unpaired files must exist (fastp is asked to write them), but can be empty.
        for unpaired in (f'{s}_qc_R1_unpaired.fastq.gz', f'{s}_qc_R2_unpaired.fastq.gz'):
            if not (run_dir / s / 'fastq' / unpaired).exists():
                problems.append(f'{s}: missing {unpaired}')

        # 5. coverage outputs for this sample
        cov_csv = run_dir / s / 'qc' / f'{s}_coverage_mqc.csv'
        if not cov_csv.exists():
            problems.append(f'{s}: missing coverage table {cov_csv.name}')
        for fig in ('coverage_tracks.html', 'read_tiling.html'):
            f = run_dir / s / 'plots' / fig
            if not f.exists() or f.stat().st_size == 0:
                problems.append(f'{s}: missing/empty plots/{fig}')

    # 3. merged tables: every sample present + consistent columns
    for table in ['all_mutations.csv', 'all_qc_metrics.csv']:
        path = run_dir / table
        if not path.exists():
            problems.append(f'{table}: missing')
            continue
        with open(path, newline='') as fh:
            raw = list(csv.reader(fh))
        if not raw:
            problems.append(f'{table}: empty file')
            continue
        header = raw[0]
        if header and header[0].startswith('\ufeff'):
            header[0] = header[0].lstrip('\ufeff')
        bad = [i for i, r in enumerate(raw[1:], start=2) if len(r) != len(header)]
        if bad:
            problems.append(f'{table}: {len(bad)} row(s) with a column count != header ({len(header)}), first at line {bad[0]}')
        rows = [dict(zip(header, r)) for r in raw[1:]]
        key = 'SampleID' if table == 'all_mutations.csv' else 'sample'
        found = sorted({r[key] for r in rows})
        missing = [s for s in samples if s not in found]
        if missing:
            problems.append(f'{table}: samples {missing} not present')
        if table == 'all_mutations.csv' and annotate and 'Annotated' not in header:
            problems.append('all_mutations.csv: missing Annotated column (--annotate run)')

    # all_qc_metrics.csv must keep the read-level rows written by read_metrics.py
    # (regression: protein_analysis used to truncate them away)
    qc_path = run_dir / 'all_qc_metrics.csv'
    if qc_path.exists():
        with open(qc_path, newline='') as fh:
            qc_rows = list(csv.DictReader(fh))
        for s in samples:
            tests = {r.get('test') for r in qc_rows if r.get('sample') == s}
            for t in ('reads_total', 'reads_filt_qc', 'reads_filt_qc_paired'):
                if t not in tests:
                    problems.append(f'all_qc_metrics.csv: {s} missing read-level row {t}')

    # 4./6. multiqc report + its coverage visuals
    mc_dir = run_dir / 'multiqc_report'
    report = mc_dir / 'minMutFinder-QC-Report_multiqc_report.html'
    if not report.exists():
        problems.append('multiqc report: missing')
        return problems
    data_dirs = list(mc_dir.glob('*_data'))
    if not data_dirs:
        problems.append('multiqc report: missing *_data directory')
        return problems
    dd = data_dirs[0]
    for f in ('multiqc_minmutfinder_qc.txt', 'multiqc_minmutfinder_coverage.txt',
              'multiqc_minmutfinder_coverage_depth_plot.txt'):
        if not (dd / f).exists():
            problems.append(f'multiqc report: missing data file {f}')
    # One breadth heatmap per --breadth_thresholds value (default 10); require
    # at least one of the per-threshold plot data files.
    breadth_plots = sorted(dd.glob('multiqc_minmutfinder_coverage_breadth_*_plot.txt'))
    if not breadth_plots:
        problems.append('multiqc report: missing data file multiqc_minmutfinder_coverage_breadth_*_plot.txt')
    profiles = sorted(run_dir.glob('plots/depth_profile_*.html'))
    if not profiles:
        problems.append('no per-CDS depth profile figures (plots/depth_profile_*.html)')
    html = report.read_text(errors='ignore')
    for anchor in ('minmutfinder_coverage_summary',):
        if anchor not in html:
            problems.append(f'multiqc report: missing section {anchor}')

    # 7. --annotate: annotated mutations CSV + all-mutations table in the report
    if annotate:
        for s in samples:
            muts = run_dir / s / 'mutations' / f'{s}_mutations.csv'
            if muts.exists():
                with open(muts, newline='') as fh:
                    mh = next(csv.reader(fh), [])
                if 'Annotated' not in mh:
                    problems.append(f'{s}: mutations CSV missing Annotated column')
            else:
                problems.append(f'{s}: missing mutations CSV')
        mut_table = dd / 'multiqc_minmutfinder_mutations.txt'
        if not mut_table.exists():
            problems.append('multiqc report: missing mutations table (minmutfinder_mutations)')
        else:
            with open(mut_table, newline='') as fh:
                rows = list(csv.DictReader(fh, delimiter='\t'))
            if not rows:
                problems.append('multiqc report: mutations table has no data rows')
            elif 'Annotated' not in rows[0]:
                problems.append('multiqc report: mutations table missing Annotated column')
            elif not any(r.get('Annotated') == 'yes' for r in rows):
                problems.append('multiqc report: mutations table has no Annotated=yes row (--annotate)')
        if 'minmutfinder_mutations' not in html:
            problems.append('multiqc report: missing mutations section anchor')

    return problems


def main():
    args = sys.argv[1:]
    annotate = False
    if '--annotate' in args:
        annotate = True
        args = [a for a in args if a != '--annotate']
    if not args:
        print(__doc__)
        sys.exit(2)
    failures = []
    for run_dir in args:
        p = check_run(run_dir, annotate=annotate)
        if p:
            failures.extend([f'{run_dir}: {x}' for x in p])
        else:
            print(f'OK  {run_dir}')

    if failures:
        print('FAILURES:')
        for f in failures:
            print(f'  - {f}')
        sys.exit(1)
    print('all runs passed')


if __name__ == '__main__':
    main()
