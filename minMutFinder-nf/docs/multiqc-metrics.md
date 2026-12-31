# How the MultiQC values are calculated

This document traces every value in the MultiQC report to its source.
Values fall into three groups:

1. **Verbatim tool output** — the pipeline runs a tool and MultiQC
   parses its output file. Nothing is recomputed by this pipeline.
2. **MultiQC built-in** — MultiQC's own modules parse, aggregate and
   plot the tool output (e.g. General Statistics).
3. **Custom pipeline Python** — `minMutFinder-nf/bin/*.py` compute the
   values and write MultiQC custom-content files. These are described
   in detail below.

The report is produced by the `runMultiQC` process
(`minMutFinder-nf/modules/multiqc.nf`), which scans each sample's
output directory and runs:

```
multiqc <sample dirs> coverage_mqc --outdir <out>/multiqc_report --force --config minMutFinder-nf/multiqc_config.yaml
```

with conda `multiqc=1.35`, `fastp=1.4.0`, `samtools=1.25`,
`bcftools=1.25`, `plotly=7.3.0` (`multiqc.nf:21`). Sections whose values are not
computed by this pipeline are marked as such.

---

## 1. General Statistics

**MultiQC built-in, not computed by this pipeline.** MultiQC merges
the parsed metrics from the fastp, samtools stats and bcftools stats
modules into one row per sample.

The pipeline's only influence is sample-name cleaning
(`extra_fn_clean_exts` in `multiqc_config.yaml:20-32`). Those modules
derive sample names from log filenames, which carry module suffixes
(`<sample>_fastp.json`, `<sample>_samtools_stats.txt`,
`<sample>_bcftools_stats.txt`) and fastp names can also carry an
Illumina lane suffix (`<sample>_S2`). Regex rules scoped per module
strip `_fastp$` and `_S\d+$` (fastp), `_samtools_stats$`
(samtools_stats) and `_bcftools_stats$`/`_prot_variants$`
(bcftools_stats), collapsing what would be three rows per sample into
one. This is safe because the three modules contribute disjoint
metrics — no sample has the same metric from two modules (verified
against a real report: 48 rows → 16 samples, zero metric overlap).

## 2. fastp section

**Verbatim fastp JSON; parsing/plotting is MultiQC built-in.**

Generated earlier in the pipeline by the `fastp_qc` process
(`modules/from_fq_to_vcf.nf:78-83`), not by `runMultiQC`:

```
fastp -w 64 -i <R1> -I <R2> -o <sample>_qc_R1.fastq.gz -O <sample>_qc_R2.fastq.gz \
  --unpaired1 <sample>_qc_R1_unpaired.fastq.gz \
  --unpaired2 <sample>_qc_R2_unpaired.fastq.gz \
  --cut_front --cut_tail --cut_right -W 10 -M 30 \
  --json <fastq>/<sample>_fastp.json --html <sample>_fastp.html
```

The JSON lands in `<out>/fastq/<sample>_fastp.json`. The
`--cut_front/--cut_tail/--cut_right` flags with `-W 10` (sliding
window) and `-M 30` (mean-quality cut) define which reads survive
filtering; paired and unpaired outputs are both written. No
adapter-removal or length-limit flags are passed. Every number in
the fastp section (read counts, Q30 rates, GC, duplication,
surviving-read percentages) is fastp's own computation, presented
by MultiQC.

## 3. samtools stats section

**Verbatim `samtools stats` output; parsing is MultiQC built-in.**

Generated inside `runMultiQC` (`multiqc.nf:72-75`) from the
reference-mapped BAM:

```
samtools stats <sample_dir>/assembly/<sample>_reads-mapped_to_prot.bam \
    > <sample_dir>/assembly/<sample>_samtools_stats.txt
```

The BAM is the output of `map_to_reference` (`bwa-mem2 mem` against
`--ref_seq`, then `samtools sort`; `from_fq_to_vcf.nf:112-113`).
If the BAM is missing, a `WARN` is printed and the section simply
has no row for that sample. Note `2>&1` sends the tool's stderr into
the same file MultiQC parses.

## 4. bcftools stats section

**Verbatim `bcftools stats` output; parsing is MultiQC built-in.**

Generated inside `runMultiQC` (`multiqc.nf:81-84`):

```
bcftools stats <sample_dir>/variant_calling/<sample>_prot_variants.vcf \
    > <sample_dir>/variant_calling/<sample>_bcftools_stats.txt
```

Important: the input is the **raw, unfiltered** lofreq call
(`variant_calling`, `from_fq_to_vcf.nf:159`) — not the
`AF >= 0.05 & DP >= 20` filtered VCF used for consensus building.
So "number of records / SNPs / indels" here counts every lofreq
call, including low-frequency ones. Like samtools, `2>&1` merges
stderr into the parsed file.

## 5. minMutFinder QC metrics (`minmutfinder_qc`)

**Custom pipeline Python.** Values are collected in a long-format
`<out>/qc/qc_metrics.csv` (header `sample,test,score`, one row per
sample × test) by two stages, then converted to MultiQC
custom-content format by `bin/qc_metrics_mqc.py`
(`multiqc.nf:90-98`).

### 5.1 Read-level rows — `bin/read_metrics.py` + `bin/read_count.py`

`read_count` (`read_count.py:16`) counts FASTQ lines (`lines // 4`,
gzip-aware) and **sums both mates** — these are reads, not read
pairs. `read_metrics.py` writes three rows:

| test | formula | inputs |
|---|---|---|
| `reads_total` | `read_count(raw R1, raw R2)` | raw input FASTQs |
| `reads_filt_qc` | `reads_filt_qc_paired + reads_filt_qc_unpaired` | fastp paired + unpaired outputs |
| `reads_filt_qc_paired` | `read_count(<sample>_qc_R1, <sample>_qc_R2)` | fastp paired outputs |

(`reads_filt_qc_unpaired` is computed but deliberately not written
as its own row — it only enters the `reads_filt_qc` total.)

### 5.2 Per-protein rows — `bin/by_protein_analysis.py`

Runs once per CDS and appends rows to the same `qc_metrics.csv`
(`by_protein_analysis.py:166-175`). Inputs: the consensus CDS FASTA
(`<sample>_prot_variants_AF-0.05_<prot>.fasta`, built from the
`AF >= 0.05 & DP >= 20` filtered VCF) and the per-CDS depth table
`assembly/<prot>_depth.tsv`, derived from `samtools depth -a` on
the reference-mapped BAM (see §6), zero-filled for missing
positions. Consensus positions with depth **< 20 are replaced by
`N`** (`by_protein_analysis.py:136-137`) before these metrics are
computed.

| test | formula |
|---|---|
| `length_<prot>` | number of bases in the (masked) consensus CDS sequence |
| `n_percentage_<prot>` | `100 × count('N') / length`, rounded to 2 dp, with a literal `%` suffix in the score |
| `coverage_<prot>` | `100 × (non-N consensus bases) / (reference CDS length)`, rounded to 2 dp, with a literal `%` suffix — i.e. the fraction of the reference covered by non-`N` consensus |
| `median_<prot>` | pandas median (linear interpolation) of the per-position depth vector, zeros included |
| `Q1_<prot>` / `Q3_<prot>` | 25th / 75th percentile of the same depth vector |

Median/Q1/Q3 rows are written only when the depth file exists;
`length_` and `coverage_` are always written. (A per-protein side
file `qc/<sample>_<prot>_qc_metrics.csv` is also written, by
extracting rows containing the protein name as a substring — a
protein name that is a substring of another's rows would leak into
it; the MultiQC table does not use these side files.)

### 5.3 Conversion — `bin/qc_metrics_mqc.py`

Reads the long CSV, skips rows with an empty `sample`, and writes
`<dir>/qc/<sample>_mqc.csv` with a YAML header (`# id:
minmutfinder_qc`, `# plot_type: table`, …). Columns are the
distinct `test` values in first-appearance order; each column is
one row per sample carrying that test's raw score verbatim (missing
test → empty cell, duplicate test → last row wins). **No
filtering, renaming or rescaling** — including the literal `%`
inside `n_percentage_*`/`coverage_*` scores.

`multiqc_config.yaml:42-49` registers the `minmutfinder_qc`
custom-data section ("minMutFinder QC metrics").

## 6. Target coverage (`minmutfinder_coverage` and friends)

**Custom pipeline Python.** Two scripts consume the same per-CDS
depth tables and produce different views.

### 6.1 Depth tables — `samtools depth -a`

`consensus_depth` (`modules/from_fq_to_vcf.nf:311-312`) runs
`samtools depth -a` on the **reference-mapped** BAM
(`<sample>_reads-mapped_to_prot.bam`) with no quality filters,
appending `ref`, `pos`, `depth` rows for every reference position
(including zeros) to `assembly/<sample>_depth_consensus.tsv`.
(The process name is misleading: depth is *not* computed on the
consensus-mapped BAM.)

`by_protein_analysis.py:102-119` then extracts the rows for each
CDS header, zero-fills positions `1..len(consensus CDS)` that are
missing, and writes `assembly/<cds>_depth.tsv` — one row per
position of the AF≥0.05 consensus CDS. All coverage denominators
below are this consensus-CDS length.

### 6.2 Per-sample table — `bin/tiling_viz.py`

`qc/<sample>_coverage_mqc.csv` (only written if ≥ 1 CDS is covered
in the sample, i.e. max depth > 0). One row per covered CDS:

| column | formula |
|---|---|
| `Length` | number of depth rows (consensus CDS length) |
| `Reads` | reads in `<sample>_reads-mapped_to_prot.sam` mapped to that CDS, primary alignments only (unmapped `0x4`, secondary `0x100`, supplementary `0x800` dropped) |
| `Mean_depth` | `sum(depth) / n`, rounded to 2 dp |
| `Breadth_1x_pct` / `Breadth_10x_pct` / `Breadth_20x_pct` | `100 × count(depth ≥ 1 / 10 / 20) / n`, rounded to 1 dp |
| `Max_depth` | `max(depth)` |

### 6.3 Cohort heatmaps — `bin/coverage_mqc.py`

Run once over all sample directories by `runMultiQC`
(`multiqc.nf:105-106`), globbing `assembly/*_depth.tsv`:

- **Breadth heatmaps** (`coverage_breadth_<N>x_heatmap_mqc.tsv`, one per
  threshold given with `--breadth_thresholds`, comma-separated
  positive integers, default `10`): one value per sample × CDS —
  `100 × count(depth ≥ N) / n_positions`, rounded to 1 dp, for each
  requested threshold `N` (e.g. `--breadth_thresholds 1,10,20` →
  files `coverage_breadth_1x_…`, `coverage_breadth_10x_…`,
  `coverage_breadth_20x_…`, ids `minmutfinder_coverage_breadth_1`,
  `_10`, `_20`).
- **Depth heatmap** (`coverage_depth_heatmap_mqc.tsv`): mean depth
  `sum(depth) / n_positions`, rounded to 2 dp. No median.

### 6.4 Cohort depth profiles — `bin/depth_profiles.py`

Run once over all sample directories by `runMultiQC`, writing
standalone Plotly HTML to `<out>/plots/` (these are not MultiQC
custom content). One figure per covered CDS,
`depth_profile_<cds>.html`: a line plot with one line per sample
directory, **x = CDS position (bp), y = read depth at that
position**, at full per-position resolution (no binning).
Distinct colours per sample; clicking a legend entry isolates a
sample and hovering shows sample, position and depth. This
replaced the binned MultiQC `linegraph` depth profiles, which
crammed every sample onto one MultiQC axis.

CDSs are included if their max depth is > 0 in at least one sample;
a sample × CDS cell with no depth file counts as 0. The per-CDS
depth quantiles (`median_`/`Q1_`/`Q3_` in §5.2) and the
`<20×`-masking `coverage_<cds>` percentage (§5.2) belong to the
QC metrics section, not this one.

## 7. Mutations (`minmutfinder_mutations`)

**Custom pipeline Python.** Written by `bin/mutations_mqc.py` from
the per-sample `<out>/mutations/<sample>_mutations.csv`.

### 7.1 How mutations are called

1. `lofreq call-parallel --call-indels` produces the raw
   `<sample>_prot_variants.vcf` (`from_fq_to_vcf.nf:159`).
2. `bcftools filter -i "AF>=0.05 & DP>=20"` produces the filtered
   VCF used for consensus and mutation calling
   (`from_fq_to_vcf.nf:224`).
3. `by_protein_analysis.py` translates codons and classifies
   positions: a position is **fixed** if any alternate allele has
   **AF ≥ 0.99**; otherwise it is **non-fixed** and handled by
   read-level reassembly. Singleton positions go through the
   minority-mutation detector, indels through the indel detector.

### 7.2 Columns

| column | provenance |
|---|---|
| `Sample \| Gene \| Mutation \| Nt` | row key, built as `sample \| gene \| aa_change \| nt_mutation` |
| `Gene` | CDS name, including the `\|<contig>` suffix when present |
| `Aa_change` | `ref_aa + position + alt_aa` |
| `Nt_mutation` | `ref_base + position + alt_base` |
| `Mutation_frequency` | the VCF `AF` value, carried verbatim |
| `Mutation_type` | `MUTATION` if the translated amino acid changes, else `NO_MUTATION` (dropped unless `--syn_muts` keeps them) |
| `Type_of_aa_change` | amino-acid class transition from a fixed class table (e.g. `Hydrophobic --> Polar_non_charged`, or `No_Change, stayed X`) |
| `Annotated` | `yes` iff the `(gene, Aa_change)` pair matched a row in the `--annotate` TSV (gene matched before the `\|`); default `no` |
| `Annotated_mutation` | the matched annotation's mutation string (combined `A+B` form preserved), falling back to `Aa_change` |
| `--annotate_columns` extras | user-requested TSV columns, appended in flag order; values for a matched mutation are aggregated across **all** TSV rows for that `(gene, mutation)` as distinct non-empty values joined with `; ` (e.g. one mutation × GCV/CDV/FOS rows → `GCV; CDV; FOS`); empty for unmatched mutations |

### 7.3 Output rules (`bin/mutations_mqc.py`)

- Deduplicates on `(Gene, Aa_change, Nt_mutation)` when all three
  are present.
- Sanitises every cell: `,` → `;`, newlines → spaces (MultiQC
  splits custom-content CSVs on plain commas).
- Writes **no file** for an empty mutation set (and removes any
  stale one) — a header-only custom-content file breaks MultiQC
  parsing.
- Writes via a `.new` file plus byte-compare, so unchanged tables
  do not bust Nextflow `-resume` hashing.
- `visualizer.py` writes no MultiQC files at all; it only produces
  Plotly HTML plots under `plots/`.

## Caveats

- The samtools/bcftools stats commands in `runMultiQC` redirect
  stderr into the parsed file (`2>&1`); in practice the stats
  tools are quiet on success, but warnings would land in the file.
- `n_percentage_*` and `coverage_*` QC scores carry a literal `%`
  inside the value (e.g. `12.34%`), so those columns are text, not
  numbers, in the MultiQC table.
- `all_qc_metrics.csv` / `all_mutations.csv` (from `merge_qc` /
  `merge_mutations`) are merged reports for downstream use; MultiQC
  reads the per-sample files directly, not the merged ones.
