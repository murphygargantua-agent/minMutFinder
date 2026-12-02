#!/usr/bin/env python3
"""Generate small synthetic paired-end FASTQ files for CI testing.

Writes 3 samples of 100 reads each into <out_dir>/synth_data/.
FASTQ records are gzip-compressed to match real input expectations.
"""
import gzip
import os
import random

random.seed(42)

BASES = "ACGT"


def make_read(length=150):
    seq = "".join(random.choice(BASES) for _ in range(length))
    qual = "".join(chr(random.randint(33, 62)) for _ in range(length))
    return f"@read_{seq[:8]}\n{seq}\n+\n{qual}\n"


def main(out_dir):
    os.makedirs(os.path.join(out_dir, "synth_data"), exist_ok=True)
    for i in range(3):
        sample = f"Synth{i:02d}"
        r1, r2 = [], []
        for j in range(100):
            read = make_read()
            # reverse complement for R2
            comp = str.maketrans("ACGT", "TGCA")
            rc = read[1:].translate(comp)[::-1]
            r1.append(read)
            r2.append(f"@read_{read.split()[0][1:]}_R2\n{rc}\n+\n" + read.splitlines()[3])
        for suffix, reads in (("R1", r1), ("R2", r2)):
            path = os.path.join(out_dir, "synth_data", f"{sample}_{suffix}.fq.gz")
            with gzip.open(path, "wt") as fh:
                fh.writelines(reads)
        print(f"created {sample}: 100 reads")


if __name__ == "__main__":
    import sys

    main(sys.argv[1])
