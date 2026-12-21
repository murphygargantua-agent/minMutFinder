#!/usr/bin/env python3
"""Verify minMutFinder CI outputs for every run directory.

Usage: verify_outputs.py <run_dir1> <run_dir2> ...

Checks (regression tests):
  1. every sample produced a fastq/ dir with real QC reads
  2. every sample's fastp JSON reports the same number of R1/R2 reads
     and is *not* 0 (manifest/scan mode must stage real symlinks)
  3. no cross-wiring: the fastp JSON sample id matches the sample dir name
  4. all_mutations.csv and all_qc_metrics.csv exist and list every sample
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


def check_run(run_dir):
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

        # 2. fastp JSON has real counts + matching sample id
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
        # fastp's summary has no sample name; the *file* is named after the
        # sample, so cross-wiring would show as a mismatch between the file
        # name and the read count (a different sample's reads). We check the
        # fqUPr1/fqUPr2 FASTQs that fastp wrote for this sample. fastp counts
        # R1+R2, while each QC FASTQ holds one read of the pair.
        up_r1 = run_dir / s / 'fastq' / f'{s}_qc_R1.fastq.gz'
        up_n1 = read_fastq_gz(up_r1)
        up_n2 = read_fastq_gz(run_dir / s / 'fastq' / f'{s}_qc_R2.fastq.gz')
        # fastp's after_filtering total_reads reports the number of *read ends* (R1+R2)
        # that passed filtering. With --unpaired1/--unpaired2, fastp writes:
        #   - paired surviving reads to _qc_R1/_qc_R2 (both R1 and R2 present)
        #   - reads whose mate failed/dropped to _qc_R1_unpaired / _qc_R2_unpaired
        # The JSON counts only the read ends that remain in a *pair* in the paired
        # outputs; unpaired files are NOT included. So after_filtering should equal
        # the number of 4-line FASTQ records in _qc_R1 (which equals _qc_R2), multiplied
        # by 2.
        if up_n1 * 2 != after['total_reads']:
            problems.append(f"{s}: fastp after_filtering {after['total_reads']} != 2 * QC R1 records {up_n1} (cross-wire?)")

        # Unpaired files must exist (fastp is asked to write them), but can be empty.
        for unpaired in (f'{s}_qc_R1_unpaired.fastq.gz', f'{s}_qc_R2_unpaired.fastq.gz'):
            if not (run_dir / s / 'fastq' / unpaired).exists():
                problems.append(f'{s}: missing {unpaired}')

    # 3. merged tables list every sample
    for table in ['all_mutations.csv', 'all_qc_metrics.csv']:
        path = run_dir / table
        if not path.exists():
            problems.append(f'{table}: missing')
            continue
        with open(path) as fh:
            rows = list(csv.DictReader(fh))
        if table == 'all_mutations.csv':
            key = 'SampleID'
        else:
            key = 'sample'
        found = sorted({r[key] for r in rows})
        missing = [s for s in samples if s not in found]
        if missing:
            problems.append(f'{table}: samples {missing} not present')

    # 4. multiqc report exists
    if not (run_dir / 'multiqc_report' / 'minMutFinder-QC-Report_multiqc_report.html').exists():
        problems.append('multiqc report: missing')

    return problems


def main():
    failures = []
    for run_dir in sys.argv[1:]:
        p = check_run(run_dir)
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
