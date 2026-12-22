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

process wait_for_out_muts {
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
    file mutations
    file qc_metrics
    file depth

    output:
    tuple val(out_dir.tokenize('/')[-1]), path("stage/mutations/${out_dir.tokenize('/')[-1]}_mutations.csv", optional: true)

    script:
    """
    ln -sfn "${out_dir}" stage
    MUTS="${out_dir}/mutations/${out_dir.tokenize('/')[-1]}_mutations.csv"
#    if [[ \$(wc -l ${out_dir}/assembly/prot_names.txt | cut -d\$' ' -f1) == \$(wc -l ${out_dir}/mutations/stopper | cut -d\$' ' -f1) ]]; then
    if [ -f ${out_dir}/mutations/stopper ] && [[ \$(awk 'END {print NR}' ${out_dir}/assembly/prot_names.txt) == \$(awk 'END {print NR}' ${out_dir}/mutations/stopper) ]]; then
        # All proteins completed: the merged table (written by `protein_analysis`) is
        # already in place, so just drop the marker file.
        rm -f ${out_dir}/mutations/stopper
    fi

    # FINAL SAFETY NET: create the table only if it is missing or empty (header only).
    # Never clobber a populated table: the pass above deletes `stopper`, so a re-run
    # of this process (e.g. after annotate_and_viz.py rewrote the CSV) would otherwise
    # see no stopper and wipe the results with an empty header-only table.
    if [ ! -s "\$MUTS" ] || [ \$(wc -l < "\$MUTS") -le 1 ]; then
        echo "SampleID,Gene,Mutation_type,Aa_change,Type_of_aa_change,Nt_mutation,Mutation_frequency" > "\$MUTS"
    fi
    """
}

process visualize_no_annotate {
    conda 'conda-forge::python conda-forge::pandas conda-forge::numpy conda-forge::plotly conda-forge::biopython'

    input:
    val out_dir
    path ref_seq
    file muts
    val syn_muts

    output:
    tuple val(out_dir.tokenize('/')[-1]), stdout

    script:
    """
    export PYTHONPATH=;
    python3 $projectDir/bin/viz_no_annotate.py --out-dir ${out_dir} --ref-seq ${ref_seq} --prot-names ${out_dir}/assembly/prot_names.txt --syn-muts ${params.syn_muts}
    """
}

process annotateAndViz {
    conda 'conda-forge::python conda-forge::pandas conda-forge::numpy conda-forge::plotly conda-forge::biopython'

    input:
    val out_dir
    path ref_seq
    // `path` (not `file`): the annotate value is a String path, and a `file` input
    // would stage the string itself as a text file instead of the TSV (Nextflow's
    // `file` qualifier writes String values to a file; `path` resolves them).
    path annotate
    file muts
    val syn_muts

    output:
    tuple val(out_dir.tokenize('/')[-1]), stdout

    script:
    """
    export PYTHONPATH=;
    python3 $projectDir/bin/annotate_and_viz.py --out-dir ${out_dir} --annotate ${annotate} --ref-seq ${ref_seq} --prot-names ${out_dir}/assembly/prot_names.txt --syn-muts ${params.syn_muts}
    """
}

process tiling_viz {
    conda 'conda-forge::python conda-forge::pandas conda-forge::numpy conda-forge::plotly conda-forge::biopython'

    input:
    val out_dir
    file sam

    output:
    tuple val(out_dir.tokenize('/')[-1]), stdout

    script:
    """
    export PYTHONPATH=;
    python3 $projectDir/bin/tiling_viz.py --out-dir ${out_dir} --sample ${out_dir.tokenize('/')[-1]}
    """
}
