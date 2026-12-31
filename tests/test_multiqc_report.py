#!/usr/bin/env python3
"""End-to-end MultiQC report completeness test.

Builds two synthetic sample dirs (fastp JSON, samtools stats, bcftools stats,
per-CDS depth TSVs, QC/mutations custom-content CSVs via the real generators),
runs the REAL `multiqc --config multiqc_config.yaml` over them, and asserts
every expected report section is present:

  * General Statistics with exactly one clean row per sample (module suffixes
    collapsed by multiqc_config.yaml) and columns from all three tools;
  * the custom sections minmutfinder_qc, minmutfinder_coverage,
    minmutfinder_mutations, minmutfinder_coverage_breadth_<N>x,
    minmutfinder_coverage_depth (data exports + report anchors);
  * the helper descriptions rendered into the report;
  * the standalone per-CDS depth profile figures.

Skipped when `multiqc` is not on PATH (CI installs it in the units job).
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
BIN = os.path.join(ROOT, "minMutFinder-nf", "bin")
CONFIG = os.path.join(ROOT, "minMutFinder-nf", "multiqc_config.yaml")
sys.path.insert(0, BIN)

CDS = "UL54|NC_006273.2"

FASTP_JSON = {
    "command": "fastp -i SAMPLE_R1.fastq.gz -I SAMPLE_R2.fastq.gz "
               "-o SAMPLE_out_R1.fastq.gz -O SAMPLE_out_R2.fastq.gz "
               "-j SAMPLE_fastp.json -h SAMPLE_fastp.html",
    "summary": {
        "fastp_version": "1.4.0",
        "sequencing": "paired end (100 cycles + 100 cycles)",
        "before_filtering": {
            "total_reads": 4000, "total_bases": 400000,
            "q20_bases": 400000, "q30_bases": 209838,
            "q20_rate": 1, "q30_rate": 0.524595,
            "read1_mean_length": 100, "read2_mean_length": 100,
            "gc_content": 0.43697,
        },
        "after_filtering": {
            "total_reads": 118, "total_bases": 2720,
            "q20_bases": 2720, "q30_bases": 1905,
            "q20_rate": 1, "q30_rate": 0.700368,
            "read1_mean_length": 23, "read2_mean_length": 22,
            "gc_content": 0.494853,
        },
    },
    "filtering_result": {
        "passed_filter_reads": 118, "low_quality_reads": 0,
        "too_many_N_reads": 0, "adapter_dimer_reads": 0,
        "too_short_reads": 0, "too_long_reads": 0,
    },
    "read1_before_filtering": {"mean_length": 100, "median_length": 100},
    "read2_before_filtering": {"mean_length": 100, "median_length": 100},
    "read1_after_filtering": {"mean_length": 23, "median_length": 23},
    "read2_after_filtering": {"mean_length": 22, "median_length": 22},
}

SAMTOOLS_STATS = """# This file was produced by samtools stats (1.25+htslib-1.25) and can be plotted using plot-bamstats
# This file contains statistics for all reads.
SN\traw total sequences:\t30\t# excluding supplementary and secondary reads
SN\treads mapped:\t28\t# includes secondary alignments
SN\treads unmapped:\t2\t# includes supplementary alignments
SN\treads mapped and paired:\t26\t# paired-end technology bit set + both mates mapped
SN\treads properly paired:\t26\t# proper-pair bit set
SN\treads duplicated:\t4\t# PCR or optical duplicate bit set
SN\treads QC failed:\t0\t# QC failed bit set
SN\treads MQ0:\t0\t# reads mapped and MQ=0
SN\treads filtered:\t0\t# reads filtered out
SN\tbases mapped (cigar):\t2800\t# MAPQ>=0, quality-trimmed, bases in reads
SN\ttotal length:\t3000\t# total length of all reads (including trimmed bases)
SN\tmaximum length:\t100\t# maximum read length
SN\taverage length:\t100\t# average read length
SN\taverage quality:\t30\t# average quality
SN\tinsert size average:\t150\t# insert size average (absolute value)
SN\tinsert size standard deviation:\t10\t# insert size standard deviation
SN\tinward oriented pairs:\t14\t# forward paired and mapped reverse strand
SN\toutward oriented pairs:\t12\t# reverse paired and mapped forward strand
SN\tpairs on different chromosomes:\t0\t# pairs on different chromosomes
SN\tpairs with other orientation:\t0\t# pairs with other orientation
SN\terror rate:\t0.001\t# mismatch rate per base over all positions
"""

BCFTOOLS_STATS = """# This file was produced by bcftools stats (1.25+htslib-1.25) and can be plotted using plot-vcfstats.
# The command line:\tbcftools stats SAMPLE_prot_variants.vcf
#
# Definition of sets:
# ID\t[2]id\t[3]tab-separated file names
ID\t0\tSAMPLE_prot_variants.vcf
# SN, Summary numbers:
SN\t0\tnumber of records:\t10\t# number of data rows in the VCF
SN\t0\tnumber of no-N sites:\t9\t# number of rows without ambiguous allele codes
SN\t0\tnumber of SNs:\t8\t# number of singleton SNPs
SN\t0\tnumber of MNPs:\t1\t# number of MNPs
SN\t0\tnumber of indels:\t1\t# number of indels
SN\t0\tnumber of hom variations:\t6\t# number of homozygous variant genotypes
SN\t0\tnumber of het variations:\t4\t# number of heterozygous variant genotypes
SN\t0\tnumber of transitions:\t5\t# number of transitions
SN\t0\tnumber of transversions:\t3\t# number of transversions
"""


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def _write_depth(root, sample, depths):
    d = os.path.join(root, sample, "assembly")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, CDS + "_depth.tsv"), "w") as fh:
        fh.write("ref\tpos\tdepth\n")
        for i, dep in enumerate(depths, 1):
            fh.write("%s\t%d\t%d\n" % (CDS, i, dep))


def _build_samples(tmp):
    """Synthetic per-sample dirs with everything MultiQC auto-discovers."""
    for sample, depths in (("S1", [0] * 50 + [20] * 50), ("S2", [5] * 100)):
        d = os.path.join(tmp, sample)
        _write(os.path.join(d, "fastq", "%s_fastp.json" % sample),
               json.dumps(FASTP_JSON).replace("SAMPLE", sample))
        _write(os.path.join(d, "assembly", "%s_samtools_stats.txt" % sample),
               SAMTOOLS_STATS)
        _write(os.path.join(d, "variant_calling",
                             "%s_bcftools_stats.txt" % sample),
               BCFTOOLS_STATS.replace("SAMPLE", sample))
        _write(os.path.join(d, "assembly", "prot_names.txt"), CDS + "\n")
        _write_depth(tmp, sample, depths)
        # per-sample custom content via the real generators
        _write(os.path.join(d, "qc", "%s_qc_long.csv" % sample),
               "sample,test,score\n"
               "%s,reads_total,4000\n%s,reads_filt_qc,118\n"
               "%s,length_UL54,100\n" % (sample, sample, sample))
        p = subprocess.run(
            [sys.executable, os.path.join(BIN, "qc_metrics_mqc.py"),
             "--in", os.path.join(d, "qc", "%s_qc_long.csv" % sample),
             "--out", os.path.join(d, "qc", "%s_mqc.csv" % sample),
             "--sample", sample], capture_output=True, text=True)
        assert p.returncode == 0, p.stderr
        import pandas as pd
        import mutations_mqc
        df = pd.DataFrame([{
            "SampleID": sample, "Gene": "UL54", "Mutation_type": "SNV",
            "Aa_change": "D301N", "Type_of_aa_change": "missense",
            "Nt_mutation": "GAC>AAC", "Mutation_frequency": "0.12",
            "Annotated": "yes" if sample == "S1" else "no",
            "Annotated_mutation": "D301N",
        }])
        mutations_mqc.write_mutations_mqc(os.path.join(d, "qc"), sample, df)
        p = subprocess.run(
            [sys.executable, os.path.join(BIN, "tiling_viz.py"),
             "--out-dir", d, "--sample", sample], capture_output=True, text=True)
        assert p.returncode == 0, p.stderr


def _run_multiqc(tmp):
    out = os.path.join(tmp, "report")
    p = subprocess.run(
        ["multiqc", tmp, "--outdir", out, "--config", CONFIG, "--force"],
        capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    htmls = [f for f in os.listdir(out) if f.endswith(".html")]
    assert htmls, os.listdir(out)
    return out, htmls[0], os.path.join(out, htmls[0].replace(".html", "_data"))


def test_report_sections_present():
    multiqc = shutil.which("multiqc")
    if not multiqc:
        print("SKIP: multiqc not on PATH")
        return
    tmp = tempfile.mkdtemp(prefix="mm_mqc_report_")
    try:
        _build_samples(tmp)
        p = subprocess.run(
            [sys.executable, os.path.join(BIN, "coverage_mqc.py"),
             "--out-dir", os.path.join(tmp, "coverage_mqc"),
             os.path.join(tmp, "S1"), os.path.join(tmp, "S2")],
            capture_output=True, text=True)
        assert p.returncode == 0, p.stderr
        p = subprocess.run(
            [sys.executable, os.path.join(BIN, "depth_profiles.py"),
             "--out-dir", os.path.join(tmp, "plots"),
             os.path.join(tmp, "S1"), os.path.join(tmp, "S2")],
            capture_output=True, text=True)
        assert p.returncode == 0, p.stderr

        out, report, dd = _run_multiqc(tmp)
        html = open(os.path.join(out, report)).read()

        # every expected section id is anchored in the report
        for anchor in ("minmutfinder_qc", "minmutfinder_coverage",
                       "minmutfinder_mutations",
                       "minmutfinder_coverage_breadth_10",
                       "minmutfinder_coverage_depth"):
            assert anchor in html, "missing section anchor %s" % anchor

        # data exports for the custom tables/plots exist
        for fname in ("multiqc_minmutfinder_qc.txt",
                      "multiqc_minmutfinder_coverage.txt",
                      "multiqc_minmutfinder_mutations.txt",
                      "multiqc_minmutfinder_coverage_breadth_10_plot.txt",
                      "multiqc_minmutfinder_coverage_depth_plot.txt",
                      "multiqc_general_stats.txt"):
            assert os.path.exists(os.path.join(dd, fname)), \
                "missing export %s: %s" % (fname, sorted(os.listdir(dd)))

        # General Statistics: one clean row per sample, all three tools' columns
        rows = [r for r in open(os.path.join(dd, "multiqc_general_stats.txt"))
                .read().splitlines() if r and not r.startswith("#")]
        header = rows[0].split("\t")
        data = [r.split("\t") for r in rows[1:]]
        assert len(data) == 2, rows
        names = sorted(r[0] for r in data)
        assert names == ["S1", "S2"], names
        for suffix in ("_fastp", "_samtools_stats", "_prot_variants", "_S1"):
            assert not any(suffix in n for n in names), names
        cols = " ".join(header)
        for expect in ("fastp-", "samtools_stats-", "bcftools_stats-"):
            assert expect in cols, "no %s columns in General Stats: %s" % (expect, cols)

        # helper descriptions: heatmap text renders in the report HTML; table
        # descriptions live in the generated custom-content CSVs
        assert "Rows are genes, columns are samples" in html, \
            "heatmap helper text missing"
        mut_csv = os.path.join(tmp, "S1", "qc", "S1_mutations_mqc.csv")
        assert "Every called mutation" in open(mut_csv).read(), \
            "mutations helper text missing from generated CSV"

        # standalone depth profile figures
        prof = os.path.join(tmp, "plots", "depth_profile_UL54_NC_006273_2.html")
        assert os.path.exists(prof), os.listdir(os.path.join(tmp, "plots"))
        print("PASS: MultiQC report carries all expected sections and clean sample names")
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    test_report_sections_present()
    print("all multiqc report tests passed")
