#!/usr/bin/env python3
"""Edge-case tests for missing-file guards in Python analysis scripts.

These tests verify that by_protein_analysis.py, viz_no_annotate.py, and
annotate_and_viz.py fail gracefully when upstream processes do not produce
the expected files.  They do NOT run the full Nextflow pipeline — they invoke
the scripts directly with minimal stub directories.
"""

import gzip
import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
REF_SEQ = "ATGCGTACGTAACGCCTAGCGTAGCTAGCTAGGCTAAGGATCGATCGATCGATCGATCGATCG"


def _run_python(script_name, args, cwd=BIN):
    """Helper: run a Python script from the bin directory, return CompletedProcess."""
    return subprocess.run(
        [sys.executable, script_name] + args,
        cwd=cwd,
        capture_output=True,
        text=True,
    )


def _make_ref(tmp):
    ref = os.path.join(tmp, "ref.fasta")
    with open(ref, "w") as f:
        f.write(">UL27\n" + REF_SEQ + "\n")
    return ref


def test_by_protein_analysis_missing_consensus_fasta():
    """Missing consensus FASTA must fall back to reference, not crash."""
    tmp = tempfile.mkdtemp(prefix="mm_missing_consensus_")
    try:
        out_dir = os.path.join(tmp, "out", "S1")
        for d in ("assembly", "variant_calling", "mutations", "qc"):
            os.makedirs(os.path.join(out_dir, d))
        ref = _make_ref(tmp)
        # Provide VCF and SAM, but omit consensus FASTA.
        with open(os.path.join(out_dir, "variant_calling", "S1_prot_variants_AF-0.05.vcf"), "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        with open(os.path.join(out_dir, "variant_calling", "samfile.sam"), "w") as f:
            f.write("read001\t99\tUL27\t1\t30\t10M\t=\t41\t120\tATGCGTACGT\tIIIIIIIIII\n")

        p = _run_python(
            "by_protein_analysis.py",
            ["--out-dir", out_dir, "--ref-seq", ref, "--sample", "S1", "--prot", "UL27"],
        )
        assert p.returncode == 0, f"script crashed:\n{p.stdout}\n{p.stderr}"
        combined = p.stdout + p.stderr
        assert "WARNING: consensus FASTA not found" in combined
        print("PASS: missing consensus FASTA falls back to reference")
    finally:
        shutil.rmtree(tmp)


def test_by_protein_analysis_missing_samfile():
    """Missing samfile.sam must fall back to empty read list, not crash."""
    tmp = tempfile.mkdtemp(prefix="mm_missing_samfile_")
    try:
        out_dir = os.path.join(tmp, "out", "S2")
        for d in ("assembly", "variant_calling", "mutations", "qc"):
            os.makedirs(os.path.join(out_dir, d))
        ref = _make_ref(tmp)
        # Provide consensus FASTA and VCF, but omit samfile.sam.
        with open(os.path.join(out_dir, "assembly", "S2_prot_variants_AF-0.05.fasta"), "w") as f:
            f.write(">UL27\n" + REF_SEQ + "\n")
        with open(os.path.join(out_dir, "variant_calling", "S2_prot_variants_AF-0.05.vcf"), "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        p = _run_python(
            "by_protein_analysis.py",
            ["--out-dir", out_dir, "--ref-seq", ref, "--sample", "S2", "--prot", "UL27"],
        )
        assert p.returncode == 0, f"script crashed:\n{p.stdout}\n{p.stderr}"
        combined = p.stdout + p.stderr
        assert "WARNING: samfile.sam not found" in combined
        print("PASS: missing samfile.sam falls back to empty read list")
    finally:
        shutil.rmtree(tmp)


def test_by_protein_analysis_missing_vcf():
    """Missing VCF must skip mutation analysis gracefully."""
    tmp = tempfile.mkdtemp(prefix="mm_missing_vcf_")
    try:
        out_dir = os.path.join(tmp, "out", "S3")
        for d in ("assembly", "variant_calling", "mutations", "qc"):
            os.makedirs(os.path.join(out_dir, d))
        ref = _make_ref(tmp)
        with open(os.path.join(out_dir, "assembly", "S3_prot_variants_AF-0.05.fasta"), "w") as f:
            f.write(">UL27\n" + REF_SEQ + "\n")
        with open(os.path.join(out_dir, "variant_calling", "samfile.sam"), "w") as f:
            f.write("read001\t99\tUL27\t1\t30\t10M\t=\t41\t120\tATGCGTACGT\tIIIIIIIIII\n")

        p = _run_python(
            "by_protein_analysis.py",
            ["--out-dir", out_dir, "--ref-seq", ref, "--sample", "S3", "--prot", "UL27"],
        )
        assert p.returncode == 0, f"script crashed:\n{p.stdout}\n{p.stderr}"
        print("PASS: missing VCF skips mutation analysis")
    finally:
        shutil.rmtree(tmp)


def _make_viz_dirs(tmp, sample):
    out_dir = os.path.join(tmp, "out", sample)
    for d in ("assembly", "variant_calling", "mutations", "qc", "plots"):
        os.makedirs(os.path.join(out_dir, d))
    # visualizer.py reads the QC metrics CSV.
    with open(os.path.join(out_dir, "qc", "qc_metrics.csv"), "w") as f:
        f.write("sample,test,score\n")
    return out_dir


def _write_prot_names(out_dir):
    with open(os.path.join(out_dir, "assembly", "prot_names.txt"), "w") as f:
        f.write("UL27\n")


def test_viz_no_annotate_missing_mutations_csv():
    """Missing mutations CSV must fall back to empty DataFrame."""
    tmp = tempfile.mkdtemp(prefix="mm_missing_viz_muts_")
    try:
        out_dir = _make_viz_dirs(tmp, "S4")
        ref = _make_ref(tmp)
        _write_prot_names(out_dir)
        # No mutations CSV written.

        p = _run_python(
            "viz_no_annotate.py",
            ["--out-dir", out_dir, "--ref-seq", ref, "--prot-names",
             os.path.join(out_dir, "assembly", "prot_names.txt"), "--syn-muts", "no"],
        )
        assert p.returncode == 0, f"script crashed:\n{p.stdout}\n{p.stderr}"
        combined = p.stdout + p.stderr
        assert "WARNING: mutations CSV not found" in combined
        print("PASS: viz_no_annotate handles missing mutations CSV")
    finally:
        shutil.rmtree(tmp)


def test_annotate_and_viz_missing_mutations_csv():
    """Missing mutations CSV must fall back to empty DataFrame."""
    tmp = tempfile.mkdtemp(prefix="mm_missing_anno_muts_")
    try:
        out_dir = _make_viz_dirs(tmp, "S5")
        ref = _make_ref(tmp)
        _write_prot_names(out_dir)
        # Minimal annotation TSV required by annotate_and_viz.py
        with open(os.path.join(out_dir, "variant_calling", "S5_prot_variants_AF-0.05.vcf"), "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        annotate_tsv = os.path.join(tmp, "annotate.tsv")
        with open(annotate_tsv, "w") as f:
            f.write("name\tmutation\n")
            f.write("UL27\tT228R\n")

        p = _run_python(
            "annotate_and_viz.py",
            ["--out-dir", out_dir, "--ref-seq", ref, "--prot-names",
             os.path.join(out_dir, "assembly", "prot_names.txt"), "--syn-muts", "no",
             "--annotate", annotate_tsv],
        )
        assert p.returncode == 0, f"script crashed:\n{p.stdout}\n{p.stderr}"
        combined = p.stdout + p.stderr
        assert "WARNING: mutations CSV not found" in combined
        print("PASS: annotate_and_viz handles missing mutations CSV")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_by_protein_analysis_missing_consensus_fasta()
    test_by_protein_analysis_missing_samfile()
    test_by_protein_analysis_missing_vcf()
    test_viz_no_annotate_missing_mutations_csv()
    test_annotate_and_viz_missing_mutations_csv()
    print("all missing-file guard tests passed")
