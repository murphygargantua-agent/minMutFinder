#!/usr/bin/env python3
"""Generate small synthetic paired-end FASTQ files for CI testing.

Reads are derived from the actual CMV reference (resources/cmv_cds.fasta) via
its .fai index, so bwa-mem2 maps them properly. A fraction of reads carry SNVs
at selected positions so the variant-calling stage has real variants to find.

Writes 3 samples of ~800 reads each into <out_dir>/synth_data/.
FASTQ records are gzip-compressed to match real input expectations.
"""
import gzip
import os
import random

random.seed(42)

BASES = "ACGT"
READ_LEN = 150
INSERT_SIZE = 400  # fragment length for paired-end reads
NUM_SAMPLES = 3
READS_PER_SAMPLE = 800
VARIANT_RATE = 0.15  # fraction of reads carrying a SNV at a covered position
COVERED_POSITIONS = 25  # how many distinct reference positions to cover


def read_fasta_fai(fai_path):
    """Parse a .fai index into {contig: (length, offset, line_width, line_bytes)}."""
    faidx = {}
    with open(fai_path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if not fields or fields[0].startswith("#"):
                continue
            contig, length, offset, line_width, line_bytes = fields
            faidx[contig] = (int(length), int(offset), int(line_width), int(line_bytes))
    return faidx


def fetch_seq(fai_path, contig, start, end):
    """Extract a subsequence from a FASTA file given a .fai index (1-based coords)."""
    length, offset, line_width, line_bytes = fai[contig]
    if start < 0 or end > length:
        return None
    with open(fai_path, "rb") as fh:
        fh.seek(offset)
        data = fh.read(length * line_bytes)
    # Strip newlines and concatenate lines into a single block.
    block = b"".join(data.split(b"\n"))
    seq = block[start:end].decode()
    return seq


def make_read(seq):
    """Add realistic Illumina SNV errors + quality scores to a reference read."""
    q = random.choices(
        [20, 21, 22, 25, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40],
        weights=[1, 1, 1, 2, 3, 4, 5, 6, 8, 10, 8, 6, 4, 3, 2],
    )[0]
    qual = "".join(chr(q + 33) for _ in range(len(seq)))
    out = []
    for i, base in enumerate(seq):
        if random.random() < 0.01:  # ~1% Illumina error rate on the forward read
            alt = random.choice([b for b in BASES if b != base])
            out.append(alt)
        else:
            out.append(base)
    return "".join(out), qual


def revcomp(s):
    comp = str.maketrans("ACGT", "TGCA")
    return s.translate(comp)[::-1]


def main(out_dir):
    fai_path = os.path.join(os.path.dirname(__file__), "resources", "cmv_cds.fasta.fai")
    fasta_path = os.path.join(os.path.dirname(__file__), "resources", "cmv_cds.fasta")
    global fai
    fai = read_fasta_fai(fai_path)

    contigs = list(fai.keys())
    positions = []
    for _ in range(COVERED_POSITIONS):
        contig = random.choice(contigs)
        length, offset, line_width, line_bytes = fai[contig]
        start = random.randint(0, max(0, length - READ_LEN))
        positions.append((contig, start, start + READ_LEN))

    os.makedirs(os.path.join(out_dir, "synth_data"), exist_ok=True)
    for i in range(NUM_SAMPLES):
        sample = f"Synth{i:02d}"
        r1, r2 = [], []
        for j in range(READS_PER_SAMPLE):
            contig, start, end = random.choice(positions)
            ref_seq = fetch_seq(fasta_path, contig, start, end)
            if ref_seq is None:
                continue
            # Variant on a fraction of reads (creates AF >= 0.05 in VCF).
            variant_base = random.choice([b for b in BASES if b != ref_seq[READ_LEN // 2]])
            if random.random() < VARIANT_RATE:
                seq = list(ref_seq)
                seq[READ_LEN // 2] = variant_base
                ref_seq = "".join(seq)
            fwd, fwd_qual = make_read(ref_seq)
            # R2: reverse complement of a read offset by the insert size.
            r2_start = start + INSERT_SIZE - READ_LEN * 2
            r2_end = r2_start + READ_LEN
            rc_seq = fetch_seq(fasta_path, contig, r2_start, r2_end)
            if rc_seq is None:
                continue
            rc_seq, rc_qual = make_read(rc_seq)
            rc_seq = revcomp(rc_seq)
            r1.append(f"@read_{sample}_{j}\n{fwd}\n+\n{fwd_qual}\n")
            r2.append(f"@read_{sample}_{j}\n{rc_seq}\n+\n{rc_qual}\n")
        for suffix, reads in (("R1", r1), ("R2", r2)):
            path = os.path.join(out_dir, "synth_data", f"{sample}_{suffix}.fq.gz")
            with gzip.open(path, "wt") as fh:
                fh.writelines(reads)
        print(f"created {sample}: {len(r1)} reads over {len(positions)} reference positions")


if __name__ == "__main__":
    import sys

    main(sys.argv[1])
