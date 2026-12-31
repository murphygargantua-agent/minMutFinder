#!/usr/bin/env nextflow

// This file is part of minMutFinder.
//
// minMutFinder is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// minMutFinder is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with minMutFinder. If not, see <https://www.gnu.org/licenses/>.

process runMultiQC {
    tag "${sample_dirs}"

    conda 'bioconda::multiqc=1.35 bioconda::fastp=1.4.0 bioconda::samtools=1.25 bioconda::bcftools=1.25 conda-forge::plotly=7.3.0'

    input:
    val sample_dirs
    val out_root
    // Annotation TSV path (or 'no' when --annotate was not given). Not used by the
    // script, but part of the task hash so that adding/changing --annotate re-runs
    // the report (the DRM table and annotated columns come from the annotation).
    val annotate_flag
    // Breadth heatmap thresholds (comma-separated positive ints, e.g. '1,10,20').
    // Part of the task hash so changing --breadth_thresholds re-runs the report.
    val breadth_thresholds
    // Data-dependent inputs: the script reads the per-sample mutation and QC tables
    // by directory path, so these staged copies exist only to make the task hash
    // depend on their contents (otherwise -resume keeps a stale report).
    path mut_csvs, stageAs: 'muts_*.csv'
    path qc_csvs, stageAs: 'qcm_*.csv'
    // Coverage-table text (per sample) so the task hash changes when the coverage
    // table changes (the *_coverage_mqc.csv only exists for covered samples).
    val coverage_sig

    output:
    path "stage/multiqc_report"

    script:
    """
    ln -sfn "${out_root}" stage
    export PYTHONPATH=;
    echo "annotate: ${annotate_flag}"
    echo "breadth thresholds: ${breadth_thresholds}"
    echo "coverage table chars: ${coverage_sig.length()}"
    mkdir -p ${out_root}/multiqc_report

    # Resolve every sample dir to an absolute path so the script keeps working
    # no matter which directory Nextflow sets as its working directory.
    # (bash arrays are not supported in Nextflow task scripts, so use a
    # space-separated string instead).
    abs_dirs=""
    for dir in ${sample_dirs}; do
        if [[ -d \$dir ]]; then
            abs_dirs="\$abs_dirs \$(cd \$dir && pwd -P)"
        else
            abs_dirs="\$abs_dirs \$dir"
        fi
    done

    # Generate QC logs that MultiQC's built-in modules consume, plus the
    # per-sample custom-content CSVs. Every command runs unconditionally and
    # errors are caught with || so a missing input for one sample does not
    # abort the whole report (bash globs can be unreliable inside Nextflow
    # task scripts, so no `if` guards here).
    for dir in \$abs_dirs; do
        sample=\$(basename "\$dir")

        # samtools stats on the mapped BAM -> log for the samtools module
        if [[ -f "\$dir/assembly/\${sample}_reads-mapped_to_prot.bam" ]]; then
            samtools stats "\$dir/assembly/\${sample}_reads-mapped_to_prot.bam" \
                > "\$dir/assembly/\${sample}_samtools_stats.txt" \
                2>&1 || echo "WARN: samtools stats failed for \$sample"
        else
            echo "WARN: no mapped BAM found for \$sample"
        fi

        # bcftools stats on the variant VCF -> log for the bcftools module
        if [[ -f "\$dir/variant_calling/\${sample}_prot_variants.vcf" ]]; then
            bcftools stats "\$dir/variant_calling/\${sample}_prot_variants.vcf" \
                > "\$dir/variant_calling/\${sample}_bcftools_stats.txt" \
                2>&1 || echo "WARN: bcftools stats failed for \$sample"
        else
            echo "WARN: no VCF found for \$sample"
        fi

        # Convert per-sample QC metrics CSV into MultiQC custom-content format
        if [[ -f "\$dir/qc/qc_metrics.csv" ]]; then
            python3 ${projectDir}/bin/qc_metrics_mqc.py \
                --in "\$dir/qc/qc_metrics.csv" \
                --out "\$dir/qc/\${sample}_mqc.csv" \
                --sample "\$sample" \
                2>&1 || echo "WARN: qc_metrics_mqc failed for \$sample"
        else
            echo "WARN: no qc_metrics.csv found for \$sample"
        fi
    done

    # Target coverage visuals as MultiQC custom content: one breadth heatmap per
    # requested threshold (--breadth_thresholds) plus a mean-depth heatmap per CDS.
    # The per-CDS depth TSVs live inside the sample dirs, whose absolute paths are
    # in the abs_dirs shell variable.
    mkdir -p coverage_mqc
    python3 ${projectDir}/bin/coverage_mqc.py --breadth-thresholds '${breadth_thresholds}' --out-dir coverage_mqc \$abs_dirs || echo "WARN: coverage_mqc.py failed - no coverage heatmaps in the report"

    # Cohort depth profiles as standalone Plotly figures: one per covered CDS,
    # one line per sample (x = CDS position, y = depth, full resolution).
    mkdir -p ${out_root}/plots
    python3 ${projectDir}/bin/depth_profiles.py --out-dir ${out_root}/plots \$abs_dirs || echo "WARN: depth_profiles.py failed - no depth profile figures"

    # Run MultiQC, scanning all per-sample output dirs and merging the results
    # into a single report under ${out_root}/multiqc_report.
    multiqc \$abs_dirs coverage_mqc --outdir ${out_root}/multiqc_report --force --config ${projectDir}/multiqc_config.yaml
    """
}
