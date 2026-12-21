#!/usr/bin/env python3
"""Generate synthetic paired-end FASTQ files for edge-case pipeline testing.

Creates a small manifest-ready directory with samples representing common
failure modes so the full Nextflow pipeline can be exercised:

- normal:        reads from the reference with realistic SNVs (control)
- no_reads:      completely empty FASTQ files
- bad_quality:   reads where every base has Q2 (trimmed to nothing by fastp)
- random_reads:  random ACGT sequences that will not map to the CMV reference
- exact_ref:     reads identical to the reference (no variants)
- low_coverage:  very few reads (should assemble but with low depth)

Outputs are gzip-compressed FASTQ files and a CSV manifest.
"""

import gzip
import os
import random

random.seed(42)

BASES = "ACGT"
READ_LEN = 150
INSERT_SIZE = 400
READS_PER_SAMPLE = 500


def _read_fasta(fasta_path):
    """Return (header, sequence) for the first contig."""
    with open(fasta_path) as fh:
        header = ""
        seq_parts = []
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if not header:
                    header = line[1:]
                continue
            seq_parts.append(line)
        return header, "".join(seq_parts)


def _revcomp(s):
    comp = str.maketrans("ACGT", "TGCA")
    return s.translate(comp)[::-1]


def _write_fastq_pair(out_dir, sample, r1_reads, r2_reads):
    os.makedirs(out_dir, exist_ok=True)
    for suffix, reads in (("R1", r1_reads), ("R2", r2_reads)):
        path = os.path.join(out_dir, f"{sample}_{suffix}.fq.gz")
        with gzip.open(path, "wt") as fh:
            fh.writelines(reads)


def _normal_reads(ref_seq, positions, num_reads=READS_PER_SAMPLE):
    r1, r2 = [], []
    for j in range(num_reads):
        start = random.choice(positions)
        end = min(start + READ_LEN, len(ref_seq))
        seg = ref_seq[start:end]
        if len(seg) < READ_LEN:
            continue
        # SNV in the middle of ~15% of reads
        if random.random() < 0.15:
            seg = list(seg)
            seg[READ_LEN // 2] = random.choice([b for b in BASES if b != seg[READ_LEN // 2]])
            seg = "".join(seg)
        q = "I" * len(seg)
        r1.append(f"@read_{j}\n{seg}\n+\n{q}\n")
        r2_start = start + INSERT_SIZE - READ_LEN
        r2_end = r2_start + READ_LEN
        if r2_start < 0 or r2_end > len(ref_seq):
            continue
        rc = _revcomp(ref_seq[r2_start:r2_end])
        r2.append(f"@read_{j}\n{rc}\n+\n{q}\n")
    return r1, r2


def _exact_ref_reads(ref_seq, positions, num_reads=READS_PER_SAMPLE):
    """Reads identical to the reference (no variants)."""
    r1, r2 = [], []
    for j in range(num_reads):
        start = random.choice(positions)
        end = min(start + READ_LEN, len(ref_seq))
        seg = ref_seq[start:end]
        if len(seg) < READ_LEN:
            continue
        q = "I" * len(seg)
        r1.append(f"@read_{j}\n{seg}\n+\n{q}\n")
        r2_start = start + INSERT_SIZE - READ_LEN
        r2_end = r2_start + READ_LEN
        if r2_start < 0 or r2_end > len(ref_seq):
            continue
        rc = _revcomp(ref_seq[r2_start:r2_end])
        r2.append(f"@read_{j}\n{rc}\n+\n{q}\n")
    return r1, r2


def _random_reads(num_reads=READS_PER_SAMPLE):
    r1, r2 = [], []
    for j in range(num_reads):
        seq = "".join(random.choice(BASES) for _ in range(READ_LEN))
        q = "I" * READ_LEN
        r1.append(f"@read_{j}\n{seq}\n+\n{q}\n")
        r2.append(f"@read_{j}\n{_revcomp(seq)}\n+\n{q}\n")
    return r1, r2


def _bad_quality_reads(ref_seq, positions, num_reads=READS_PER_SAMPLE):
    """Reads with all Q2 quality scores — fastp will trim everything."""
    r1, r2 = [], []
    for j in range(num_reads):
        start = random.choice(positions)
        end = min(start + READ_LEN, len(ref_seq))
        seg = ref_seq[start:end]
        if len(seg) < READ_LEN:
            continue
        q = "#" * len(seg)  # Q2
        r1.append(f"@read_{j}\n{seg}\n+\n{q}\n")
        r2_start = start + INSERT_SIZE - READ_LEN
        r2_end = r2_start + READ_LEN
        if r2_start < 0 or r2_end > len(ref_seq):
            continue
        rc = _revcomp(ref_seq[r2_start:r2_end])
        r2.append(f"@read_{j}\n{rc}\n+\n{q}\n")
    return r1, r2


def _low_coverage_reads(ref_seq, positions, num_reads=20):
    """Very few reads to exercise low-depth / no-variant paths."""
    return _exact_ref_reads(ref_seq, positions, num_reads=num_reads)


def main(out_dir, ref_fasta, manifest_path):
    header, ref_seq = _read_fasta(ref_fasta)
    # Choose covered positions on the largest contig if multi-contig.
    positions = list(range(0, max(0, len(ref_seq) - READ_LEN - INSERT_SIZE), 200))
    if not positions:
        positions = [0]

    os.makedirs(out_dir, exist_ok=True)

    cases = {
        "normal": _normal_reads(ref_seq, positions),
        "exact_ref": _exact_ref_reads(ref_seq, positions),
        "random_reads": _random_reads(),
        "bad_quality": _bad_quality_reads(ref_seq, positions),
        "low_coverage": _low_coverage_reads(ref_seq, positions),
        "no_reads": ([], []),
    }

    rows = []
    for sample, (r1, r2) in cases.items():
        _write_fastq_pair(out_dir, sample, r1, r2)
        r1_path = os.path.join(out_dir, f"{sample}_R1.fq.gz")
        r2_path = os.path.join(out_dir, f"{sample}_R2.fq.gz")
        rows.append(f"{sample},{r1_path},{r2_path}")
        print(f"created {sample}: R1={len(r1)} R2={len(r2)}")

    with open(manifest_path, "w") as fh:
        fh.write("sample_name,r1,r2\n")
        fh.write("\n".join(rows))
        fh.write("\n")
    print(f"manifest written to {manifest_path}")


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 4:
        print("usage: generate_edge_case_data.py <out_dir> <ref_fasta> <manifest.csv>")
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
