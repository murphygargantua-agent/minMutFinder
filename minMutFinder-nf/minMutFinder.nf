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

include { create_dirs; check_ref } from './modules/initialization'
include { ref_faidx; fastp_qc; map_to_reference; variant_calling; consensus_building; consensus_depth; map_to_consensus; qc_metrics } from './modules/from_fq_to_vcf'
include { protein_analysis; prot_names } from './modules/by_protein'
include { wait_for_out_muts; visualize_no_annotate; annotateAndViz } from './modules/viz_and_annotate'
include { runMultiQC } from './modules/multiqc'
include { merge_mutations; merge_qc } from './modules/merge'



def versionMessage() 
{
	log.info"""
	
	MINORITY MUTATION FINDER (minMutFinder) - Version: ${workflow.manifest.version} 
	""".stripIndent()
}

// Check that all required Python helper scripts are present. The original minMutFinder
// ships these in `bin/`; if they are missing the pipeline would fail with a cryptic
// "No such file or directory" error from inside a process, which gives no clue about
// what is actually wrong. This makes the failure explicit and tells the user where to
// get the files.
def checkScripts() {
    def scripts = [
        'bin/ref_check.py',
        'bin/read_metrics.py',
        'bin/by_protein_analysis.py',
        'bin/viz_no_annotate.py',
        'bin/annotate_and_viz.py'
    ]
    def missing = scripts.findAll { script -> !file("$projectDir/$script").exists() }
    return missing
}

def validateInputs() {
    def missingScripts = checkScripts()
    if (!missingScripts.isEmpty()) {
        exit 1, """
        minMutFinder is missing required Python helper scripts: ${missingScripts.join(', ')}

        These files are not shipped with this repository. They come from the original
        minMutFinder (Prats-Méndez I., VHIR) and must be placed in the `bin/` directory
        of this project:

            $projectDir/bin/ref_check.py
            $projectDir/bin/read_metrics.py
            $projectDir/bin/by_protein_analysis.py
            $projectDir/bin/viz_no_annotate.py
            $projectDir/bin/annotate_and_viz.py

        Until they are present, the pipeline cannot run.
        """.stripIndent()
    }
}

def helpMessage()
{
	// Full documentation lives in README.md; this keeps `--help` working without
	// duplicating 180 lines of usage text inside the pipeline file.
	log.info"""
    minMutFinder v1.0.0 under GPL-3.0 license

    Author: Ignasi Prats-Méndez
    Institution: HUVH & VHIR

    Full usage documentation is in README.md (Table of Contents: Overview,
    Features, Prerequisites, Installation, How to Run, Arguments, License,
    Citing, Future Work, Get in Touch).

    Quick example:
      nextflow run minMutFinder-nf/minMutFinder.nf \\
        --manifest samples.csv \\
        --ref_seq minMutFinder-nf/resources/cmv_cds.fasta \\
        --annotate mutations.tsv \\
        --out_path out/manifest-test
"""
}

// ---------------------------------------------------------------------------
// Sample input: three mutually exclusive modes. Returns a channel of
// [sample_name, r1, r2] tuples — one element per sample. The per-sample output dir
// (out_path/<sample_name>) and the resolved reference are attached downstream in the
// workflow so multi-sample runs produce one subdir per sample instead of colliding
// on shared file names.
// ---------------------------------------------------------------------------
def build_sample_channel(params, out_path, ref_seq) {
    def r1 = params.r1 && !params.r1.equals(false) ? new File(params.r1).toPath() : null
    def r2 = params.r2 && !params.r2.equals(false) ? new File(params.r2).toPath() : null

    if (params.manifest) {
        // Manifest mode: read the CSV; each row becomes a [sample_name, r1, r2] tuple of
        // File objects so Nextflow stages them as real file inputs (symlinks into the work
        // dir) rather than text files containing the path.
        return channel.fromPath(params.manifest).splitCsv(header: true, quote: '"')
            .map { row -> [row.sample_name, new File(row.r1).toPath(), new File(row.r2).toPath()] }
    }

    if (params.inputReads) {
        // Scan mode: auto-pair forward/reverse FASTQ files by name.
        // The default pairing convention mirrors run_multi.sh's find_pair():
        //   *_R1.* + *_R2.* (any extension: .fastq, .fq, .fq.gz)
        // Custom ERE patterns can be provided with --r1_pattern / --r2_pattern,
        // e.g. '^.+_R1_001\.fastq$' for files with an underscore suffix.
        def inputReads = new File(params.inputReads).getCanonicalPath()
        def r1_pattern = params.r1_pattern ? params.r1_pattern : '.*_R1\\..*'
        def r2_pattern = params.r2_pattern ? params.r2_pattern : '.*_R2\\..*'

        // Brace expansion {*,*/*} finds files directly in --inputReads or one level
        // down inside per-sample dirs (e.g. samples/S1/synth_R1.fq).
        // Sample id: filename prefix before the R1/R2 marker (flat layout), or the
        // parent directory name (one level down inside a sample dir).
        // Note: the suffix must be stripped regardless of what follows it (e.g.
        // SampleA_R1_001.fastq -> SampleA, not SampleA_R1_001.fastq), otherwise
        // the R1/R2 join never matches and the channel ends up empty.
        def r1_files = channel.fromPath("$inputReads/{*,*/*}")
            .filter { file -> file.getName().matches(r1_pattern) }
            .map { file -> [
                file.getParent().toString() == inputReads ?
                    file.getName().replaceAll(/(_R1|_R2|_R1_|_R2_).*/, '') : // flat: prefix as sample id
                    file.getParent().getName(),                            // nested: dir name
                file                        // Path object — stages as a real symlink
              ]
            }
        def r2_files = channel.fromPath("$inputReads/{*,*/*}")
            .filter { file -> file.getName().matches(r2_pattern) }
            .map { file -> [
                file.getParent().toString() == inputReads ?
                    file.getName().replaceAll(/(_R1|_R2|_R1_|_R2_).*/, '') : // flat: prefix as sample id
                    file.getParent().getName(),                            // nested: dir name
                file                        // Path object — stages as a real symlink
              ]
            }

        // Join R1/R2 files by sample id.
        return r1_files.join(r2_files)
    }

    // Legacy single-sample mode: out_dir is the user-supplied out_path so the
    // per-sample naming behaviour (out_path.baseName) is preserved. Use 'sample' as
    // the default name when none is supplied, otherwise `new File(out_path, null)`
    // throws an ambiguous-argument error.
    return channel.of(['sample', r1, r2])
}

workflow {
    if (params.version || params.v) {
        versionMessage()
        exit 0
    }

    if (params.help || params.h || params.isEmpty()) {
        helpMessage()
        exit 0
    }

    // Fail fast with a helpful message when the required Python helper scripts are
    // missing, instead of dying later with an opaque "No such file or directory"
    // from inside a process script.
    validateInputs()

    // Header log info
    log.info """---------------------------------------------
MINORITY MUTATION FINDER (minMutFinder)
---------------------------------------------

Beginning of analysis:

"""

    println "${params}"

    // Resolve relative input paths to absolute canonical paths so that
    // scripts running in isolated work directories can always find the files.
    def out_path = new File(params.out_path).getCanonicalPath()
    def ref_seq = new File(params.ref_seq).getCanonicalPath()
    def annotate = params.annotate ? new File(params.annotate).getCanonicalPath() : null

    // Creates working dir
    def workingpath = params.out_path
    def workingdir = file(workingpath)
    if( !workingdir.exists() ) {
        if( !workingdir.mkdirs() ) {
            exit 1, "Cannot create working directory: $workingpath"
        }
    }

    // ---------------------------------------------------------------------------
    // Sample input: two mutually exclusive modes.
    //   1. Manifest mode  --manifest samples.csv  → CSV with explicit r1/r2 paths
    //   2. Scan mode    --inputReads <dir>        → auto-pair *_R1.* / *_R2.* FASTQ
    // Falls back to the legacy single-sample --r1/--r2 when neither is given.
    // ---------------------------------------------------------------------------
    def ch_samples = build_sample_channel(params, out_path, ref_seq)

    // Attach the per-sample output dir (out_path/<sample_name>) and the resolved reference
    // to every sample. Nextflow zips the fields of the channel element-wise so each
    // instance of the chain below gets one complete sample.
    ch_samples.map { name, r1, r2 ->
        // All input modes must use a per-sample dir under out_path: if all samples
        // share one directory (scan/legacy mode), their outputs collide on the same
        // file names and overwrite each other. Manifest mode already did this; extend
        // it to every mode so multi-sample runs produce one subdir per sample.
        def out_dir = new File(out_path, name).getCanonicalPath()
        // Pre-create the per-sample dir: Nextflow symlinks path inputs into the work dir,
        // and process scripts can only mkdir through a symlink whose target exists.
        new File(out_dir).mkdirs()
        [name, r1, r2, ref_seq, out_dir]
    }.set { ch }

    // Split the sample tuple into individual channels; Nextflow pairs them element-wise
    // (the `ref_seq` field is broadcast to every instance).
    def ch_r1 = ch.map { e -> e[1] }
    def ch_r2 = ch.map { e -> e[2] }
    def ch_ref_seq = ch.map { e -> e[3] }
    // The per-sample output dirs are reused by the MultiQC step at the end of the
    // workflow, so assign them to a value channel that can be subscribed to more
    // than once by the processes below.
    def ch_out_dir = ch.map { e -> e[4] }

    // Create the per-sample output directories.
    create_dirs(ch_out_dir)
    check_ref(ref_seq)

    // ---------------------------------------------------------------------------
    // Per-sample pipeline chain. Nextflow fans out each process once per sample
    // (one DAG instance per channel element), then joins the channels again.
    // ---------------------------------------------------------------------------
    // Reference indexing (samtools env) and fastp QC (conda bioconda::fastp=0.24.0) are
    // now separate processes: a failure in one env never breaks the other.
    def (rfasta, rfasta_fai) = ref_faidx(ch_ref_seq, ch_out_dir)

    // fastp_qc now emits one tuple per sample: [sample_name, [fqr1, fqr2, fqUPr1, fqUPr2]],
    // keyed on out_dir.baseName. .join() aligns both channels by that key so QC files
    // always stay with their own sample's reads regardless of task completion order.
    def fastp_out = fastp_qc(ch_r1, ch_r2, ch_out_dir)

    def per_sample = ch.map { e -> [e[0], e] }.join(fastp_out)
    // Result: [sample_name, [name, r1, r2, ref_seq, out_dir], [fqr1, fqr2, fqUPr1, fqUPr2]]

    def p_r1      = per_sample.map { e -> e[1][1] }
    def p_r2      = per_sample.map { e -> e[1][2] }
    def p_ref_seq = per_sample.map { e -> e[1][3] }
    def p_out_dir = per_sample.map { e -> e[1][4] }
    def p_fqr1    = per_sample.map { e -> e[2][0] }
    def p_fqr2    = per_sample.map { e -> e[2][1] }
    def p_fqUPr1  = per_sample.map { e -> e[2][2] }
    def p_fqUPr2  = per_sample.map { e -> e[2][3] }

    qc_metrics(p_r1, p_r2, p_out_dir, p_ref_seq, rfasta_fai, p_fqr1, p_fqr2, p_fqUPr1, p_fqUPr2)

    def map_out = map_to_reference(p_r1, p_r2, p_ref_seq, p_out_dir, rfasta_fai, p_fqr1, p_fqr2, p_fqUPr1, p_fqUPr2)

    // ---------------------------------------------------------------------------
    // ALIGNMENT FIX (CRITICAL): process-output channels emit values in *completion
    // order*, which is NOT the same as the value channel above. Nextflow pairs paired
    // channels element-wise by index, so a mismatch silently cross-wires whole samples.
    // The processes now emit [sample_name, path] tuples (keyed on out_dir.baseName), so
    // .join() aligns them by sample: one tuple per sample with every value in the same
    // slot. Splitting back into individual channels guarantees alignment — no sorting
    // required.
    // ---------------------------------------------------------------------------

    // map_to_reference outputs are [sample_name, [sam_path, bam_path]] tuples keyed on
    // out_dir.baseName. .join() aligns both channels by that key so the out_dir always
    // stays with its own SAM/BAM regardless of task completion order.
    def aligned1 = ch_out_dir.map { e -> [e.tokenize('/').last(), e] }.join(map_out)
    def a_out_dir = aligned1.map { e -> e[1] }
    def a_map_sam = aligned1.map { e -> e[2][0] }
    def a_map_bam = aligned1.map { e -> e[2][1] }

    def variant_calling_out = variant_calling(a_out_dir, a_map_sam, a_map_bam)

    // Stage 2: join lofreq outputs (one tuple with all 5 paths per sample) with the
    // out_dir channel. .join() aligns by key so the VCF always stays with its own sample.
    def base = ch_out_dir.map { e -> [e.tokenize('/').last(), e] }
    def aligned_lofreq = base.join(variant_calling_out)

    // consensus_building receives BOTH values from the same channel (aligned_lofreq), so
    // the VCF and BAM always stay paired for the same sample. Its output is joined with
    // `base` by key, keeping each sample's files together.
    def cons_out_dir = aligned_lofreq.map { e -> e[1] }
    def a_v_vcf      = aligned_lofreq.map { e -> e[2][2] }
    def a_v_bam      = aligned_lofreq.map { e -> e[2][0] }
    def a_v_bam_bai  = aligned_lofreq.map { e -> e[2][1] }
    def a_v_sam      = aligned_lofreq.map { e -> e[2][3] }
    def a_v_samfile  = aligned_lofreq.map { e -> e[2][4] }

    def consensus_building_out = consensus_building(cons_out_dir, a_v_vcf)

    // Stage 3: join bcftools outputs (now one tuple with all 6 paths per sample) with
    // the base channel. .join() aligns by key so each sample's files stay together.
    def aligned_bcftools = base.join(consensus_building_out)

    def a_v_vcf_gz   = aligned_bcftools.map { e -> e[2][0] }
    def a_v_vcf_gz_csi = aligned_bcftools.map { e -> e[2][1] }
    def a_v_af05_vcf   = aligned_bcftools.map { e -> e[2][2] }
    def a_v_af05_vcf_gz   = aligned_bcftools.map { e -> e[2][3] }
    def a_v_af05_vcf_gz_csi = aligned_bcftools.map { e -> e[2][4] }
    def a_v_af05_fasta = aligned_bcftools.map { e -> e[2][5] }

    def depth_tsv = consensus_depth(a_out_dir, a_map_sam, a_map_bam)

    def proteins = prot_names(
        a_out_dir, a_v_bam, a_v_bam_bai, a_v_vcf, a_v_sam, a_v_samfile, a_v_vcf_gz, a_v_vcf_gz_csi,
        a_v_af05_vcf, a_v_af05_vcf_gz, a_v_af05_vcf_gz_csi, a_v_af05_fasta)

    def (mut_csv, per_qc, per_depth) = protein_analysis(
        a_out_dir, ch_ref_seq, proteins, depth_tsv)

    // ---------------------------------------------------------------------------
    // CRITICAL FIX: Nextflow pairs process inputs element-wise by INDEX, not by
    // sample. A sample with 3 per-protein CSVs emitted 3 elements from the glob
    // output while `a_out_dir` had one element per *sample* — pairing by index
    // silently cross-wired samples (out_dir from X, mutations from Y). The merge
    // of per-protein CSVs now happens inside `protein_analysis`, which emits the
    // single merged `<sample>_mutations.csv`, so every channel has exactly one
    // element per sample and pairing is correct.
    // ---------------------------------------------------------------------------
    def final_muts = wait_for_out_muts(
        a_out_dir, a_v_bam, a_v_bam_bai, a_v_vcf, a_v_sam, a_v_samfile, a_v_vcf_gz, a_v_vcf_gz_csi,
        a_v_af05_vcf, a_v_af05_vcf_gz, a_v_af05_vcf_gz_csi, a_v_af05_fasta,
        mut_csv, per_qc, per_depth)

    if ( annotate ){
        annotateAndViz(ch_out_dir, ch_ref_seq, annotate, final_muts, params.syn_muts)
    } else {
        visualize_no_annotate(ch_out_dir, ch_ref_seq, final_muts, params.syn_muts)
    }

    // ---------------------------------------------------------------------------
    // Merge per-sample results into master tables under out_path.
    // The `.collect()` call reduces each channel to a single list of paths so the
    // merge process is executed once with every sample (rather than once per
    // sample), which is what the bash orchestrator did before.
    // ---------------------------------------------------------------------------
    def all_muts = final_muts.collect()
    def all_qc = per_qc.collect()
    // Collect from `per_qc` (produced by `protein_analysis`) so runMultiQC waits
    // for every per-sample process to finish before it starts. `per_qc` emits a
    // list per CDS; some CDSs produce no output, so filter nulls and map each QC
    // metrics file path back to its per-sample dir, then dedupe.
    def all_dirs = per_qc.filter { item -> item != null }.map { qc ->
        def f = qc instanceof List ? qc[0] : qc
        f == null ? null : f.getParent().getParent()
    }.filter { item -> item != null }.unique().collect()

    if (all_muts) { merge_mutations(all_muts, out_path) }
    if (all_qc) { merge_qc(all_qc, out_path) }
    // Aggregate the per-sample QC logs and metrics into a single MultiQC report.
    if (all_dirs) { runMultiQC(all_dirs, out_path) }
}
