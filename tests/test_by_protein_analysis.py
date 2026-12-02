#!/usr/bin/env python3
"""Edge-case tests for bin/by_protein_analysis.py.

Tests the scenario where a CDS has no reads in the SAM (zero coverage) but still has
records in the VCF — the pipeline used to crash with KeyError: 0 at the df_sam build.
"""

import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
sys.path.insert(0, BIN)

REF_SEQ = "ATGCGTACGTAACGCCTAGCGTAGCTAGCTAGGCTAAGGATCGATCGATCGATCGATCGATCG"

# VCF: UL27 with 3 records (a SNP, an indel and a second SNP).
VCF_HEADER = "##fileformat=VCFv4.2\n##source=minMutFinder\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
VCF_RECORDS = (
    "UL27\t12\t.\tA\tG\t30\tPASS\tAF=0.5;DP=10\n"
    "UL27\t18\t.\tATC\tT\t30\tPASS\tAF=0.9;DP=10\n"
    "UL27\t24\t.\tG\tA\t30\tPASS\tAF=0.6;DP=10\n"
)

# SAM: only reads for UL26 and UL28 — none for UL27.
SAM_HEADER = "@HD\tVN:1.4\tSO:coordinate\n@SQ\tSN:UL26\tLN:50\n@SQ\tSN:UL27\tLN:50\n@SQ\tSN:UL28\tLN:50\n"
SAM_NO_READS = SAM_HEADER + (
    "read001\t99\tUL26\t1\t30\t10M\t=\t41\t120\tATGCGTACGT\tIIIIIIIIII\n"
    "read002\t99\tUL28\t1\t30\t10M\t=\t41\t120\tATGCGTACGT\tIIIIIIIIII\n"
)
# SAM: reads for UL27 too (the normal path).
SAM_WITH_READS = SAM_NO_READS + (
    "read003\t99\tUL27\t1\t30\t10M\t=\t41\t120\tATGCGTACGT\tIIIIIIIIII\n"
)


def setup(tmp, sample, reads):
    out_dir = os.path.join(tmp, "out", sample)
    for d in ("fastq", "assembly", "variant_calling", "mutations", "qc"):
        os.makedirs(os.path.join(out_dir, d))

    with open(os.path.join(tmp, "ref.fasta"), "w") as f:
        f.write(">UL27\n" + REF_SEQ + "\n")
    with open(os.path.join(out_dir, "assembly", f"{sample}_prot_variants_AF-0.05.fasta"), "w") as f:
        f.write(">UL27\n" + REF_SEQ + "\n")
    with open(os.path.join(out_dir, "variant_calling", f"{sample}_prot_variants_AF-0.05.vcf"), "w") as f:
        f.write(VCF_HEADER + VCF_RECORDS)
    with open(os.path.join(out_dir, "variant_calling", "samfile.sam"), "w") as f:
        f.write(reads)
    return out_dir


def run(sample, reads):
    tmp = tempfile.mkdtemp(prefix="mm_edge_")
    out_dir = setup(tmp, sample, reads)
    p = subprocess.run(
        [
            sys.executable, "by_protein_analysis.py",
            "--out-dir", out_dir,
            "--ref-seq", os.path.join(tmp, "ref.fasta"),
            "--sample", sample,
            "--prot", "UL27",
        ],
        cwd=BIN,
        capture_output=True,
        text=True,
    )
    return tmp, out_dir, p


def test_zero_reads_no_crash():
    """A CDS with zero SAM reads but VCF records must not crash on the df_sam build."""
    tmp, out_dir, p = run("S1", SAM_NO_READS)
    try:
        assert p.returncode == 0, f"script failed:\n{p.stdout}\n{p.stderr}"
        sam_file = os.path.join(out_dir, "variant_calling", "samfile_UL27.tsv")
        assert os.path.isfile(sam_file), "empty sam file missing"
        assert open(sam_file).read() == "", "sam file should be empty"
        for name in ("_alone_mutations.csv", "_indel_mutations.csv", "_fixed_mutations.csv", "_not_fixed_mutations.csv"):
            assert not os.path.isfile(os.path.join(out_dir, "mutations", f"S1_UL27{name}")), f"{name} should not exist"
        print("PASS: zero-read protein does not crash (empty sam + no mutation files)")
    finally:
        shutil.rmtree(tmp)


def test_nonzero_reads_still_works():
    """The normal path (reads for the protein) must be unchanged."""
    tmp, out_dir, p = run("S2", SAM_WITH_READS)
    try:
        assert p.returncode == 0, f"script failed:\n{p.stdout}\n{p.stderr}"
        sam_file = os.path.join(out_dir, "variant_calling", "samfile_UL27.tsv")
        assert os.path.isfile(sam_file), "sam file missing"
        assert open(sam_file).read().strip() != "", "sam file should not be empty"
        print("PASS: normal (non-zero reads) path still works")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_zero_reads_no_crash()
    test_nonzero_reads_still_works()
    print("all edge-case tests passed")
