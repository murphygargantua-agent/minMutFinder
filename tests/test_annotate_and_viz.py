#!/usr/bin/env python3
"""Unit tests for bin/annotate_and_viz.py --annotate and bin/viz_no_annotate.py.

Covers the all-mutations MultiQC table (replacing the old DRM-only table):
  * the annotation TSV must be matched (mutation -> sample row) and a
    <sample>_mutations_mqc.csv custom-content table written (comma-free
    values, unique row key "sample | gene | aa | nt", Annotated=yes/no);
  * the DRM-only <sample>_drms_mqc.csv must no longer be written;
  * the mutations CSV is rewritten with the annotated columns
    (Type, Annotated_mutation, Annotated) and stays a valid 10-column CSV;
  * re-running on the already-annotated CSV must not crash (the normalise step)
    and must leave the files byte-identical (a rewrite with the same content
    would bump the mtime and bust Nextflow's -resume cache);
  * a sample with no matching DRM still gets a mutations table, all rows
    Annotated=no;
  * an empty (header-only) mutations CSV writes no _mutations_mqc.csv —
    MultiQC fails to parse a header-only custom-content CSV;
  * viz_no_annotate.py (no --annotate) writes the same table with
    Annotated=no on every row.
"""

import csv
import os
import shutil
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "minMutFinder-nf", "bin")
SCRIPT = os.path.join(BIN, "annotate_and_viz.py")
VIZ_SCRIPT = os.path.join(BIN, "viz_no_annotate.py")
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


def _run_no_annotate(out_dir, ref):
    """Run viz_no_annotate.py (no --annotate) on the same fixture layout."""
    return subprocess.run(
        [sys.executable, VIZ_SCRIPT, "--out-dir", out_dir, "--ref-seq", ref,
         "--prot-names", os.path.join(out_dir, "assembly", "prot_names.txt"),
         "--syn-muts", "no"],
        capture_output=True, text=True)


def _mqc_rows(mqc_path):
    """(header_comments, header, data_rows) of a custom-content table file."""
    lines = open(mqc_path).read().splitlines()
    comments = [l for l in lines if l.startswith("#")]
    rows = [l for l in lines if not l.startswith("#")]
    return comments, rows[0], rows[1:]


def test_drm_table_and_annotated_columns():
    tmp = tempfile.mkdtemp(prefix="mm_annot_")
    try:
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "T228R")])
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr

        mqc_csv = os.path.join(out_dir, "qc", "S1_mutations_mqc.csv")
        assert os.path.isfile(mqc_csv), "mutations custom-content table not written"
        assert not os.path.exists(os.path.join(out_dir, "qc", "S1_drms_mqc.csv")), \
            "old DRM-only table must not be written anymore"
        comments, header, data = _mqc_rows(mqc_csv)
        assert any("id: minmutfinder_mutations" in l for l in comments), comments
        assert any("section_name: Mutations" in l for l in comments), comments
        assert header.split(",")[0] == "Sample | Gene | Mutation | Nt", header
        assert len(data) == 1, data
        fields = data[0].split(",")
        assert len(fields) == 9, fields  # no commas leaking into values
        assert fields[0] == "S1 | UL27 | T228R | C683G", fields[0]
        assert fields[6] == "No_Change; stayed Hydrophobic", fields  # sanitised
        assert fields[7] == "yes", fields  # Annotated column
        assert fields[8] == "T228R", fields  # Annotated_mutation column

        muts = os.path.join(out_dir, "mutations", "S1_mutations.csv")
        with open(muts, newline="") as fh:
            mrows = list(csv.reader(fh))
        assert "Annotated" in mrows[0], mrows[0]
        assert len(mrows[0]) == 10, mrows[0]
        assert len(mrows[1]) == 10, mrows[1]
        rec = dict(zip(mrows[0], mrows[1]))
        assert rec["Annotated"] == "yes" and rec["Annotated_mutation"] == "T228R", rec

        # Re-run on the annotated CSV: must not crash and must not rewrite
        # either file (identical bytes -> mtime unchanged, keeps -resume cache
        # valid for annotateAndViz and the downstream runMultiQC).
        before = os.stat(muts).st_mtime_ns
        before_bytes = open(muts, "rb").read()
        before_mqc = os.stat(mqc_csv).st_mtime_ns
        before_mqc_bytes = open(mqc_csv, "rb").read()
        p2 = _run(out_dir, ref, annotate)
        assert p2.returncode == 0, p2.stdout + p2.stderr
        assert open(muts, "rb").read() == before_bytes
        assert os.stat(muts).st_mtime_ns == before, "mutations CSV rewritten with identical content"
        assert open(mqc_csv, "rb").read() == before_mqc_bytes
        assert os.stat(mqc_csv).st_mtime_ns == before_mqc, \
            "mutations mqc table rewritten with identical content"
        print("PASS: annotate_and_viz writes mutations table (Annotated=yes) + annotated columns, re-run is a no-op")
    finally:
        shutil.rmtree(tmp)


def test_no_drm_match_still_shows_mutations():
    tmp = tempfile.mkdtemp(prefix="mm_annot_nomatch_")
    try:
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "Z999Z")])
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr
        assert not os.path.exists(os.path.join(out_dir, "qc", "S1_drms_mqc.csv")), \
            "no DRM table should be written when nothing matches"
        # The all-mutations table must still exist so the MultiQC section
        # never disappears when nothing is annotated.
        mqc_csv = os.path.join(out_dir, "qc", "S1_mutations_mqc.csv")
        assert os.path.isfile(mqc_csv), "mutations table must exist even with no DRM match"
        comments, header, data = _mqc_rows(mqc_csv)
        assert any("id: minmutfinder_mutations" in l for l in comments), comments
        assert len(data) == 1, data
        fields = data[0].split(",")
        assert len(fields) == 9, fields
        assert fields[7] == "no", fields  # Annotated=no when nothing matched

        muts = os.path.join(out_dir, "mutations", "S1_mutations.csv")
        with open(muts, newline="") as fh:
            mrows = list(csv.reader(fh))
        rec = dict(zip(mrows[0], mrows[1]))
        assert rec.get("Annotated") == "no", rec
        print("PASS: no matching DRM -> mutations table still written with Annotated=no")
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
        mqc_csv = os.path.join(out_dir, "qc", "S1_mutations_mqc.csv")
        assert os.path.isfile(mqc_csv), \
            "mutations table not written when annotation name is plain and Gene has |contig"
        _, header, data = _mqc_rows(mqc_csv)
        assert data[0].split(",")[0] == "S1 | UL27|NC_006273.2 | T228R | C683G", data[0]
        assert data[0].split(",")[7] == "yes", data[0]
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
        # The mutations table still exists, but nothing is marked annotated.
        mqc_csv = os.path.join(out_dir, "qc", "S1_mutations_mqc.csv")
        assert os.path.isfile(mqc_csv), "mutations table must exist with partial match"
        _, header, data = _mqc_rows(mqc_csv)
        assert len(data) == 1, data
        fields = data[0].split(",")
        assert fields[7] == "no", fields
        assert not any(f.split(",")[7] == "yes" for f in data), data
        print("PASS: combined annotation requires all mutation parts present, table shows Annotated=no")
    finally:
        shutil.rmtree(tmp)


def test_header_only_mutations_csv_writes_no_table():
    """A header-only mutations CSV must produce no _mutations_mqc.csv.

    MultiQC fails to parse a header-only custom-content CSV (no data rows).
    """
    tmp = tempfile.mkdtemp(prefix="mm_annot_empty_")
    try:
        out_dir, ref, annotate = _fixture(tmp, [("UL27", "T228R")], mut_row="")
        p = _run(out_dir, ref, annotate)
        assert p.returncode == 0, p.stdout + p.stderr
        assert not os.path.exists(os.path.join(out_dir, "qc", "S1_mutations_mqc.csv")), \
            "no mutations table may be written for a header-only mutations CSV"
        print("PASS: header-only mutations CSV writes no _mutations_mqc.csv")
    finally:
        shutil.rmtree(tmp)


def test_viz_no_annotate_writes_mutations_table():
    """viz_no_annotate.py (no --annotate) writes the table with Annotated=no."""
    tmp = tempfile.mkdtemp(prefix="mm_viz_noannot_")
    try:
        out_dir, ref, _ = _fixture(tmp, [])
        p = _run_no_annotate(out_dir, ref)
        assert p.returncode == 0, p.stdout + p.stderr
        mqc_csv = os.path.join(out_dir, "qc", "S1_mutations_mqc.csv")
        assert os.path.isfile(mqc_csv), "mutations table not written by viz_no_annotate"
        comments, header, data = _mqc_rows(mqc_csv)
        assert any("id: minmutfinder_mutations" in l for l in comments), comments
        assert len(data) == 1, data
        fields = data[0].split(",")
        assert len(fields) == 9, fields
        assert fields[0] == "S1 | UL27 | T228R | C683G", fields[0]
        assert fields[6] == "No_Change; stayed Hydrophobic", fields  # sanitised
        assert fields[7] == "no", fields  # never annotated without --annotate
        assert not os.path.exists(os.path.join(out_dir, "qc", "S1_drms_mqc.csv"))
        print("PASS: viz_no_annotate writes mutations table with Annotated=no")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_drm_table_and_annotated_columns()
    test_no_drm_match_still_shows_mutations()
    test_contig_suffix_gene_matches_plain_annotation_name()
    test_combined_annotation_requires_all_parts()
    test_header_only_mutations_csv_writes_no_table()
    test_viz_no_annotate_writes_mutations_table()
    print("all annotate_and_viz tests passed")
