#!/usr/bin/env python3
"""Unit tests for bin/annotate_and_viz.py --annotate behaviour.

Covers the regressions found when wiring the DRM table into MultiQC:
  * the annotation TSV must be matched (mutation -> sample row) and a
    <sample>_drms_mqc.csv custom-content table written (comma-free values,
    unique row key "sample | gene | mutation");
  * the mutations CSV is rewritten with the annotated columns
    (Type, Annotated_mutation, Annotated) and stays a valid 10-column CSV;
  * re-running on the already-annotated CSV must not crash (the normalise step)
    and must leave the file byte-identical (a rewrite with the same content
    would bump the mtime and bust Nextflow's -resume cache);
  * a sample with no matching DRM gets Annotated=no columns and no DRM table.
"""

import csv
import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
SCRIPT = os.path.join(BIN, "annotate_and_viz.py")
MUT_HEADER = ("SampleID,Gene,Mutation_type,Aa_change,Type_of_aa_change,"
              "Nt_mutation,Mutation_frequency\n")
MUT_ROW = 'S1,UL27,MUTATION,T228R,"No_Change, stayed Hydrophobic",C683G,0.5\n'


def _fixture(tmp, annotate_rows, mut_row=MUT_ROW):
    ref = os.path.join(tmp, "ref.fasta")
    with open(ref, "w") as fh:
        fh.write(">UL27\n" + "ATG" * 40 + "\n")
    out_dir = os.path.join(tmp, "S1")
    for d in ("mutations", "assembly", "qc", "plots"):
        os.makedirs(os.path.join(out_dir, d), exist_ok=True)
    with open(os.path.join(out_dir, "assembly", "prot_names.txt"), "w") as fh:
        fh.write("UL27\n")
    with open(os.path.join(out_dir, "qc", "qc_metrics.csv"), "w") as fh:
        fh.write("sample,test,score\nS1,reads_total,100\n")
    with open(os.path.join(out_dir, "mutations", "S1_mutations.csv"), "w") as fh:
        fh.write(MUT_HEADER + mut_row)
    annotate = os.path.join(tmp, "annotate.tsv")
    with open(annotate, "w") as fh:
        fh.write("name\tmutation\n")
        for name, mut in annotate_rows:
            fh.write("%s\t%s\n" % (name, mut))
    return out_dir, ref, annotate


def _run(out_dir, ref, annotate):
    return subprocess.run(
        [sys.executable, SCRIPT, "--out-dir", out_dir, "--ref-seq", ref,
         "--prot-names", os.path.join(out_dir, "assembly", "prot_names.txt"),
         "--syn-muts", "no", "--annotate", annotate],
        capture_output=True, text=True)


def test_drm_table_and_annotated_columns():
    tmp = tempfile.mkdtemp(prefix="mm_annot_")
    try:
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "T228R")])
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr

        drm_csv = os.path.join(out_dir, "qc", "S1_drms_mqc.csv")
        assert os.path.isfile(drm_csv), "DRM custom-content table not written"
        lines = open(drm_csv).read().splitlines()
        assert any("id: minmutfinder_drms" in l for l in lines)
        rows = [l for l in lines if not l.startswith("#")]
        assert rows[0].split(",")[0] == "Sample | Gene | Mutation", rows[0]
        fields = rows[1].split(",")
        assert len(fields) == 8, fields  # no commas leaking into values
        assert fields[0] == "S1 | UL27 | T228R", fields[0]
        assert "No_Change; stayed Hydrophobic" in fields, fields

        muts = os.path.join(out_dir, "mutations", "S1_mutations.csv")
        with open(muts, newline="") as fh:
            mrows = list(csv.reader(fh))
        assert "Annotated" in mrows[0], mrows[0]
        assert len(mrows[0]) == 10, mrows[0]
        assert len(mrows[1]) == 10, mrows[1]
        rec = dict(zip(mrows[0], mrows[1]))
        assert rec["Annotated"] == "yes" and rec["Annotated_mutation"] == "T228R", rec

        # Re-run on the annotated CSV: must not crash and must not rewrite the
        # file (identical bytes -> mtime unchanged, keeps -resume cache valid).
        before = os.stat(muts).st_mtime_ns
        before_bytes = open(muts, "rb").read()
        p2 = _run(out_dir, ref, annotate)
        assert p2.returncode == 0, p2.stdout + p2.stderr
        assert open(muts, "rb").read() == before_bytes
        assert os.stat(muts).st_mtime_ns == before, "mutations CSV rewritten with identical content"
        print("PASS: annotate_and_viz writes DRM table + annotated columns, re-run is a no-op")
    finally:
        shutil.rmtree(tmp)


def test_no_drm_match_no_table():
    tmp = tempfile.mkdtemp(prefix="mm_annot_nomatch_")
    try:
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "Z999Z")])
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr
        assert not os.path.exists(os.path.join(out_dir, "qc", "S1_drms_mqc.csv")), \
            "no DRM table should be written when nothing matches"
        muts = os.path.join(out_dir, "mutations", "S1_mutations.csv")
        with open(muts, newline="") as fh:
            mrows = list(csv.reader(fh))
        rec = dict(zip(mrows[0], mrows[1]))
        assert rec.get("Annotated") == "no", rec
        print("PASS: no matching DRM -> no DRM table, Annotated=no columns")
    finally:
        shutil.rmtree(tmp)


def test_contig_suffix_gene_matches_plain_annotation_name():
    """Annotation names are plain (`UL27`) while Gene carries `|NC_006273.2`."""
    tmp = tempfile.mkdtemp(prefix="mm_annot_contig_")
    try:
        mut_row = 'S1,UL27|NC_006273.2,MUTATION,T228R,"No_Change, stayed Hydrophobic",C683G,0.5\n'
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "T228R")], mut_row=mut_row)
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr
        drm_csv = os.path.join(out_dir, "qc", "S1_drms_mqc.csv")
        assert os.path.isfile(drm_csv), \
            "DRM table not written when annotation name is plain and Gene has |contig"
        rows = [l for l in open(drm_csv).read().splitlines() if not l.startswith("#")]
        assert rows[1].split(",")[0] == "S1 | UL27|NC_006273.2 | T228R", rows[1]
        muts = os.path.join(out_dir, "mutations", "S1_mutations.csv")
        with open(muts, newline="") as fh:
            mrows = list(csv.reader(fh))
        rec = dict(zip(mrows[0], mrows[1]))
        assert rec["Annotated"] == "yes", rec
        print("PASS: plain annotation gene name matches contig-suffixed Gene column")
    finally:
        shutil.rmtree(tmp)


def test_combined_annotation_requires_all_parts():
    """`A+B` annotations only match when every part is present in that gene."""
    tmp = tempfile.mkdtemp(prefix="mm_annot_plus_")
    try:
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "T228R+Z999Z")])
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr
        assert not os.path.exists(os.path.join(out_dir, "qc", "S1_drms_mqc.csv")), \
            "combined annotation should not match when a part is missing"
        print("PASS: combined annotation requires all mutation parts present")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_drm_table_and_annotated_columns()
    test_no_drm_match_no_table()
    test_contig_suffix_gene_matches_plain_annotation_name()
    test_combined_annotation_requires_all_parts()
    print("all annotate_and_viz tests passed")
