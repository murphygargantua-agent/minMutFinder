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
//
// Copyright (C) 2024 Respiratory Viruses Unit, Microbiology Department, Vall d’Hebron Hospital Universitari, Vall d’Hebron Institut de Recerca (VHIR), Vall d’Hebron Barcelona Hospital Campus, Passeig Vall d’Hebron 119-129, 08035 Barcelona, Spain

process prot_names {
    input:
    val out_dir
    file indelqual_prot_bam
    file indelqual_prot_bam_indexed
    file prot_variants_vcf
    file indelqual_prot_sam
    file samfile
    file prot_variants_vcf_gz
    file prot_variants_vcf_gz_indexed
    file vcf_file
    file prot_variants_AF05_vcf_gz
    file prot_variants_AF05_vcf_gz_indexed
    file prot_variants_AF05_fasta


    output:
    tuple val(out_dir.tokenize('/')[-1]), path("stage/assembly/*_prot_name", optional: true)

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    SAMPLE=${out_dir.tokenize('/')[-1]}
    ASSEMBLY=${out_dir}/assembly
    grep "^>" ${prot_variants_AF05_fasta} | sed 's/^>//' | awk '{print \$1}' | uniq > ${out_dir}/assembly/prot_names.txt
    grep "^>" ${prot_variants_AF05_fasta} | sed 's/^>//' | awk -F "|" '{close(F); ID=\$0; gsub("^>", "", ID); F="'\${ASSEMBLY}/'"ID"_prot_name"} {print >> F}'
    """
}


process protein_analysis {
    conda 'conda-forge::python conda-forge::pandas conda-forge::numpy conda-forge::plotly conda-forge::biopython'

    input:
    val out_dir
    path ref_seq
    file protein
    file depth

    output:
    // All three outputs are keyed by sample name so the workflow can join them back
    // onto the sample bundle by key instead of pairing by channel index.
    tuple val(out_dir.tokenize('/')[-1]), path("stage/mutations/${out_dir.tokenize('/')[-1]}_mutations.csv", optional: true)
    tuple val(out_dir.tokenize('/')[-1]), path("stage/qc/*_qc_metrics.csv")
    tuple val(out_dir.tokenize('/')[-1]), path("stage/assembly/*_depth.tsv")

    script:
    """
    ln -sfn "${out_dir}" stage
    MUTATIONS=${out_dir}/mutations
    SAMPLE=${out_dir.tokenize('/')[-1]}

    # Reset the QC metrics file before the per-protein loop. `by_protein_analysis.py`
    # opens it in append mode, so a repeat run of this process would otherwise stack
    # duplicate rows from the previous run. Truncating here keeps each run idempotent
    # without blocking retries or re-runs (which the old guard did).
    mkdir -p "${out_dir}/qc" "${out_dir}/mutations"
    # Also reset the stopper file: it is appended to once per protein and
    # `wait_for_out_muts` compares its line count against prot_names.txt. After a
    # retry/resume the appended lines would double up and make the counts disagree,
    # which makes wait_for_out_muts write an EMPTY mutations table.
    : > "${out_dir}/mutations/stopper"
    # Reset the per-protein QC rows, but KEEP the read-level rows that read_metrics.py
    # (the qc_metrics process) already wrote — reads_total, reads_filt_qc,
    # reads_filt_qc_paired. Truncating the whole file to the header silently deletes
    # those three rows.
    if [ -f "${out_dir}/qc/qc_metrics.csv" ] && head -n 1 "${out_dir}/qc/qc_metrics.csv" | grep -q '^sample,test,score'; then
        head -n 1 "${out_dir}/qc/qc_metrics.csv" > "${out_dir}/qc/qc_metrics.keep"
        tail -n +2 "${out_dir}/qc/qc_metrics.csv" | awk -F, '\$2 !~ /^(length|n_percentage|coverage|median|Q1|Q3)_/' >> "${out_dir}/qc/qc_metrics.keep"
        mv "${out_dir}/qc/qc_metrics.keep" "${out_dir}/qc/qc_metrics.csv"
    else
        echo "sample,test,score" > "${out_dir}/qc/qc_metrics.csv"
    fi

    while IFS= read -r prot; do
        echo -e ""\$prot" is the protein fasta name"
    export PYTHONPATH=;
        python $projectDir/bin/by_protein_analysis.py --out-dir ${out_dir} --ref-seq ${ref_seq} --sample ${out_dir.tokenize('/')[-1]} --prot "\$prot"
        # A failed protein must abort the whole per-sample process instead of silently
        # skipping the `stopper` record — otherwise `wait_for_out_muts` never merges and
        # downstream processes die on a missing file.
        if [[ \$? -ne 0 ]]; then
            echo "ERROR: by_protein_analysis.py failed for protein \$prot" >&2
            exit 1
        fi
        echo \$prot >> ${out_dir}/mutations/stopper
    done < ${out_dir}/assembly/prot_names.txt

    # Merge the per-protein CSVs into a single sample-level table. This file is the
    # declared output, so `wait_for_out_muts` receives exactly ONE element per sample
    # (not one per CDS) — keeping Nextflow's element-wise input pairing aligned with
    # the per-sample channels instead of cross-wiring samples together. The glob here
    # only matches the per-protein CSVs because `<sample>_mutations.csv` does not exist
    # yet when it expands (and the explicit guard covers resume runs where it might).
    echo "SampleID,Gene,Mutation_type,Aa_change,Type_of_aa_change,Nt_mutation,Mutation_frequency" > ${out_dir}/mutations/\${SAMPLE}_mutations.csv
    shopt -s nullglob
    for file in \${MUTATIONS}/\${SAMPLE}_*_mutations.csv; do
        if [[ -f "\$file" && "\$file" != "${out_dir}/mutations/\${SAMPLE}_mutations.csv" ]]; then
            tail -n +2 "\$file" >> ${out_dir}/mutations/\${SAMPLE}_mutations.csv
            rm "\$file"
        fi
    done
    shopt -u nullglob
    """
}
