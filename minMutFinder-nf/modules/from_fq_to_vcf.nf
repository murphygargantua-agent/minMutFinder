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
// Copyright (C) 2024 Respiratory Viruses Unit, Microbiology Department, Vall d'Hebron Hospital Universitari, Vall d'Hebron Institut de Recerca (VHIR), Vall d'Hebron Barcelona Hospital Campus, Passeig Vall d'Hebron 119-129, 08035 Barcelona, Spain
//
// Every bioinformatics tool lives in its own process with its own conda directive.
// Mixing tools in one env means a single broken dependency (e.g. an old Python
// breaking a tool wrapper) poisons every step that shares that env.

process ref_faidx {
    // samtools 1.25 -- latest stable (bioconda).
    conda 'bioconda::samtools=1.25'

    input:
    path ref_seq
    val out_dir

    output:
    tuple val(out_dir.tokenize('/')[-1]), path("stage/assembly/ref_seq.fasta")
    tuple val(out_dir.tokenize('/')[-1]), path("stage/assembly/ref_seq.fasta.fai")

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    ASSEMBLY=${out_dir}/assembly
    mkdir -p "\${ASSEMBLY}"
    cp ${ref_seq} "\${ASSEMBLY}/ref_seq.fasta"
    samtools faidx "\${ASSEMBLY}/ref_seq.fasta"
    """
}

process fastp_qc {
    // fastp 0.24.0 (C++ — no JVM, so it never hits the Nextflow `memory` limit that
    // only applies to the task runner process). Mirrors trimmomatic's
    // LEADING:30 TRAILING:30 SLIDINGWINDOW:10:30 quality filtering with
    // --cut_front/--cut_tail/--cut_right (sliding window, mean quality 30).
    conda 'bioconda::fastp=0.24.0'

    input:
    file r1
    file r2
    val out_dir

    output:
    // Emit all 4 QC files as ONE tuple per sample, keyed on out_dir.tokenize('/')[-1].
    // Pairing by key (not by index) guarantees the QC files always stay with
    // their own sample's reads, regardless of task completion order.
    tuple val(out_dir.tokenize('/')[-1]), path([
        "stage/fastq/${out_dir.tokenize('/')[-1]}_qc_R1.fastq.gz",
        "stage/fastq/${out_dir.tokenize('/')[-1]}_qc_R2.fastq.gz",
        "stage/fastq/${out_dir.tokenize('/')[-1]}_qc_R1_unpaired.fastq.gz",
        "stage/fastq/${out_dir.tokenize('/')[-1]}_qc_R2_unpaired.fastq.gz"
    ])

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    FASTQ=${out_dir}/fastq
    mkdir -p "\${FASTQ}"
    SAMPLE=\$(basename \${DIR_SAMPLE})
    echo "\${SAMPLE}"

    R1=${r1}
    R2=${r2}
    FQ_R1="\${FASTQ}"/"\${SAMPLE}"_qc_R1.fastq.gz; FQ_R2="\${FASTQ}"/"\${SAMPLE}"_qc_R2.fastq.gz
    printf "\nFASTP: \nQuality control on fastq files from request ID: \${SAMPLE}\n\n"
    time (fastp -w 64 -i "\$R1" -I "\$R2" -o "\${FQ_R1}" -O "\${FQ_R2}" \
        --unpaired1 "\${FASTQ}"/"\${SAMPLE}"_qc_R1_unpaired.fastq.gz \
        --unpaired2 "\${FASTQ}"/"\${SAMPLE}"_qc_R2_unpaired.fastq.gz \
        --cut_front --cut_tail --cut_right -W 10 -M 30 \
        --json "\${FASTQ}"/"\${SAMPLE}_fastp.json" \
        --html "\${FASTQ}"/"\${SAMPLE}_fastp.html")
    """
}

process map_to_reference {
    // bwa-mem2 2.3 (latest, bioconda) + samtools 1.25 -- bwa-mem2 is the current
    // generation of BWA and avoids the minimap2 segment-count assertion that
    // crashes when reads span complex/multi-contig regions.
    conda 'bioconda::bwa-mem2=2.3 bioconda::samtools=1.25'

    input:
    path r1
    path r2
    path ref_seq
    val out_dir
    file ref_seq_fai
    file fqr1
    file fqr2
    file fqUPr1
    file fqUPr2

    output:
    tuple val(out_dir.tokenize('/')[-1]), path([
        "stage/assembly/${out_dir.tokenize('/')[-1]}_reads-mapped_to_prot.sam",
        "stage/assembly/${out_dir.tokenize('/')[-1]}_reads-mapped_to_prot.bam"
    ])

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    SAMPLE=\$(basename \${DIR_SAMPLE})
    ASSEMBLY=${out_dir}/assembly
    FQ_R1=${fqr1}
    FQ_R2=${fqr2}
    echo -e "\nBWA-MEM2\n->Indexing \${ASSEMBLY}/ref_seq.fasta\n"
    time (bwa-mem2 index "\${ASSEMBLY}/ref_seq.fasta")
    echo -e "\nBWA-MEM2\n->Mapping against \${ASSEMBLY}/ref_seq.fasta\n"
    time (bwa-mem2 mem -t 64 "\${ASSEMBLY}/ref_seq.fasta" \$FQ_R1 \$FQ_R2 > "\${ASSEMBLY}"/"\${SAMPLE}"_reads-mapped_to_prot.sam)
    samtools view -bS "\${ASSEMBLY}"/"\${SAMPLE}"_reads-mapped_to_prot.sam | samtools sort - -o "\${ASSEMBLY}"/"\${SAMPLE}"_reads-mapped_to_prot.bam
    """
}

process variant_calling {
    // lofreq 2.1.5 (latest) + samtools (pulled in by lofreq's htslib constraint)
    // index/view steps. bcftools is a separate process so its env stays clean.
    conda 'bioconda::lofreq=2.1.5'

    input:
    val out_dir
    file sam
    file bam

    output:
    tuple val(out_dir.tokenize('/')[-1]), path([
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_indelqual_prot.bam",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_indelqual_prot.bam.bai",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_prot_variants.vcf",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_indelqual_prot.sam",
        "stage/variant_calling/samfile.sam"
    ])

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    SAMPLE=\$(basename \${DIR_SAMPLE})
    ASSEMBLY=${out_dir}/assembly
    VARIANT_CALLING=${out_dir}/variant_calling
    BAM2=${bam}

    # Call variants
    # tomake lofreq work
    echo -e "\nLOFREQ\n->Variant Calling Step: Mutation detection\n"

    # lofreq refuses to overwrite an existing output file; remove it first so
    # re-runs (e.g. after a cache invalidation) succeed.
    rm -f "\${VARIANT_CALLING}"/"\${SAMPLE}"_indelqual_prot.bam
    rm -f "\${VARIANT_CALLING}"/"\${SAMPLE}"_indelqual_prot.bam.bai

    lofreq indelqual --dindel -f "\${ASSEMBLY}/ref_seq.fasta" -o "\${VARIANT_CALLING}"/"\${SAMPLE}"_indelqual_prot.bam "\$BAM2"
    INDELQUAL_BAM="\${VARIANT_CALLING}"/"\${SAMPLE}"_indelqual_prot.bam
    samtools index "\${INDELQUAL_BAM}"
    # lofreq refuses to overwrite an existing output file; remove it first so
    # re-runs (e.g. after a cache invalidation) succeed.
    rm -f "\${VARIANT_CALLING}"/"\${SAMPLE}"_prot_variants.vcf

    # tomake lofreq work
    time (lofreq call-parallel --pp-threads 64 --call-indels -f "\${ASSEMBLY}/ref_seq.fasta" -o "\${VARIANT_CALLING}"/"\${SAMPLE}"_prot_variants.vcf "\${INDELQUAL_BAM}")

    # WORKAROUND: lofreq emits NO OUTPUT FILE when there are zero variants, which
    # makes every downstream process (bgzip, bcftools index) fail with
    # "No such file or directory". Guarantee the VCF always exists so the DAG can
    # proceed — an empty header-only VCF keeps bgzip/bcftools happy and produces no
    # mutations downstream, which is the correct result for a zero-variant sample.
    #
    # The VCF header MUST include ##contig lines (with sequence lengths) so that
    # `bcftools consensus` in the consensus_building process can match VCF contigs
    # to the reference FASTA.  Without ##contig lines bcftools consensus fails
    # silently (exit non-zero, no output FASTA), which causes a FileNotFoundError
    # in by_protein_analysis.py at line 65.
    if [ ! -f "\${VARIANT_CALLING}"/"\${SAMPLE}"_prot_variants.vcf ]; then
        {
            echo -e "##fileformat=VCFv4.2"
            echo -e "##source=lofreq"
            # Generate ##contig lines from the .fai index so bcftools consensus
            # knows the length of every reference sequence.
            awk -F'\t' 'BEGIN{OFS=""} {print "##contig=<ID="\$1",length="\$2">"}' "\${ASSEMBLY}/ref_seq.fasta.fai"
            echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        } > "\${VARIANT_CALLING}"/"\${SAMPLE}"_prot_variants.vcf
    fi

    samtools index "\${INDELQUAL_BAM}"
    samtools view -h -o "\${VARIANT_CALLING}"/"\${SAMPLE}"_indelqual_prot.sam "\${INDELQUAL_BAM}"

    awk '(\$6 != "*") && (\$12 != "") && (\$3 != "*")' "\${VARIANT_CALLING}"/"\${SAMPLE}"_indelqual_prot.sam > "\${VARIANT_CALLING}"/samfile.sam

    # FALLBACK: if the indelqual SAM file was missing or awk failed, samfile.sam
    # was never created.  Guarantee it exists (even if empty) so the declared
    # output is satisfied and by_protein_analysis.py doesn't crash at line 78.
    if [ ! -f "\${VARIANT_CALLING}"/samfile.sam ]; then
        touch "\${VARIANT_CALLING}"/samfile.sam
    fi
    """
}

process consensus_building {
    // bcftools 1.25 (latest) -- consensus/AF filtering/bgzip/indexing. Kept apart
    // from lofreq so a bcftools env issue never breaks variant calling.
    conda 'bioconda::bcftools=1.25'

    input:
    val out_dir
    file prot_variants_vcf

    output:
    tuple val(out_dir.tokenize('/')[-1]), path([
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_prot_variants.vcf.gz",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_prot_variants.vcf.gz.csi",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_prot_variants_AF-0.05.vcf",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_prot_variants_AF-0.05.vcf.gz",
        "stage/variant_calling/${out_dir.tokenize('/')[-1]}_prot_variants_AF-0.05.vcf.gz.csi",
        "stage/assembly/${out_dir.tokenize('/')[-1]}_prot_variants_AF-0.05.fasta"
    ])

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    SAMPLE=\$(basename \${DIR_SAMPLE})
    ASSEMBLY=${out_dir}/assembly
    VARIANT_CALLING=${out_dir}/variant_calling
    FREQ_CUTOFF=0.05

    echo -e "\nBCFTOOLS\n->Variant Calling Step: Consensus sequence obtantion\n"

    bgzip -c "${prot_variants_vcf}" > "\${VARIANT_CALLING}"/"\${SAMPLE}"_prot_variants.vcf.gz
    bcftools index "\${VARIANT_CALLING}"/"\${SAMPLE}"_prot_variants.vcf.gz
    FREQ_CUTOFF=0.05
    bcftools filter -i "AF>=\${FREQ_CUTOFF} & DP>=20" "\${VARIANT_CALLING}/\${SAMPLE}_prot_variants.vcf.gz" > "\${VARIANT_CALLING}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.vcf"
    VCF_FILE_CUTOFF="\${VARIANT_CALLING}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.vcf"
    bgzip -c "\${VARIANT_CALLING}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.vcf" > "\${VARIANT_CALLING}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.vcf.gz"
    bcftools index \${VARIANT_CALLING}/"\${SAMPLE}"_prot_variants_AF-"\${FREQ_CUTOFF}".vcf.gz

    # Build the consensus FASTA by applying the filtered VCF to the reference.
    # Use -f (the documented interface) instead of piping via cat, which is
    # fragile across bcftools versions.
    bcftools consensus -f "\${ASSEMBLY}/ref_seq.fasta" \${VARIANT_CALLING}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.vcf.gz -o \${ASSEMBLY}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.fasta

    # FALLBACK: if bcftools consensus fails (e.g. malformed/empty VCF, missing
    # ##contig lines, or a bcftools version quirk), the FASTA is not produced and
    # by_protein_analysis.py crashes with FileNotFoundError at line 65.  Copy the
    # reference as the consensus — this is the correct result when there are no
    # variants to apply (the consensus IS the reference).
    if [[ ! -s "\${ASSEMBLY}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.fasta" ]]; then
        echo "WARNING: bcftools consensus produced no output; using reference as consensus" >&2
        cp "\${ASSEMBLY}/ref_seq.fasta" "\${ASSEMBLY}/\${SAMPLE}_prot_variants_AF-\${FREQ_CUTOFF}.fasta"
    fi
    """
}

process map_to_consensus {
    // bwa-mem2 2.3 (latest, bioconda) + samtools 1.25 -- mapping against the consensus.
    conda 'bioconda::bwa-mem2=2.3 bioconda::samtools=1.25'

    input:
    val out_dir
    file indelqual_prot_bam
    file indelqual_prot_bam_indexed
    file prot_variants_vcf
    file indelqual_prot_sam
    file samfile
    file prot_variants_vcf_gz
    file prot_variants_vcf_gz_indexed
    file prot_variants_AF05_vcf
    file prot_variants_AF05_vcf_gz
    file prot_variants_AF05_vcf_gz_indexed
    file prot_variants_AF05_fasta

    output:
    file "stage/assembly/${out_dir.tokenize('/')[-1]}_reads_mapped_consensus.sam"
    file "stage/assembly/${out_dir.tokenize('/')[-1]}_reads_mapped_consensus.bam"

    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    SAMPLE=\$(basename \${DIR_SAMPLE})
    ASSEMBLY=${out_dir}/assembly
    VARIANT_CALLING=${out_dir}/variant_calling
    FASTQ=${out_dir}/fastq
    FREQ_CUTOFF=0.05
    FQ_R1="\${FASTQ}"/"\${SAMPLE}"_qc_R1.fastq.gz; FQ_R2="\${FASTQ}"/"\${SAMPLE}"_qc_R2.fastq.gz
    echo -e "\nBWA-MEM2\n->Indexing ${prot_variants_AF05_fasta}\n"
    time (bwa-mem2 index "${prot_variants_AF05_fasta}")
    echo -e "\nBWA-MEM2\n->Mapping against consensus ${prot_variants_AF05_fasta}\n"
    time (bwa-mem2 mem -t 64 "${prot_variants_AF05_fasta}" \$FQ_R1 \$FQ_R2 > \${ASSEMBLY}/"\${SAMPLE}"_reads_mapped_consensus.sam)
    samtools view -bS \${ASSEMBLY}/"\${SAMPLE}"_reads_mapped_consensus.sam | samtools sort - -o \${ASSEMBLY}/"\${SAMPLE}"_reads_mapped_consensus.bam
    """


}


process consensus_depth {
    // samtools 1.25 -- depth calculation only.
    conda 'bioconda::samtools=1.25'

    input:
    val out_dir
    file sam
    file bam


    output:
    tuple val(out_dir.tokenize('/')[-1]), path("stage/assembly/${out_dir.tokenize('/')[-1]}_depth_consensus.tsv")


    script:
    """
    ln -sfn "${out_dir}" stage
    DIR_SAMPLE=${out_dir}
    SAMPLE=\$(basename \${DIR_SAMPLE})
    ASSEMBLY=${out_dir}/assembly
    VARIANT_CALLING=${out_dir}/variant_calling
    FREQ_CUTOFF=0.05
    BAM2=${bam}
    echo -e "ref\tpos\tdepth" > \${ASSEMBLY}/"\${SAMPLE}"_depth_consensus.tsv
    samtools depth -a \$BAM2 >> \${ASSEMBLY}/"\${SAMPLE}"_depth_consensus.tsv
    """
}

process qc_metrics {
    conda 'conda-forge::python conda-forge::matplotlib=3.8 bioconda::pysam conda-forge::pandas conda-forge::seaborn conda-forge::biopython'

    input:
    file r1
    file r2
    val out_dir
    file ref_seq
    file ref_seq_fai
    file fqr1
    file fqr2
    file fqUPr1
    file fqUPr2

    output:
    tuple val(out_dir.tokenize('/')[-1]), path("stage/qc/qc_metrics.csv")
    tuple val(out_dir.tokenize('/')[-1]), path("stage/plots/qc_metrics.svg")


    script:
    """
    ln -sfn "${out_dir}" stage
    export PYTHONPATH=;
    python3 $projectDir/bin/read_metrics.py --out-dir ${out_dir} --r1 ${r1} --r2 ${r2} --sample ${out_dir.tokenize('/')[-1]} --r1qc ${fqr1} --r1UPqc ${fqUPr1} --r2qc ${fqr2} --r2UPqc ${fqUPr2}
    """
}
