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
include { wait_for_out_muts; visualize_no_annotate; annotateAndViz; tiling_viz } from './modules/viz_and_annotate'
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

    // ---------------------------------------------------------------------------
    // Per-sample tuple record: [sample, out_dir, r1, r2, ref_seq].
    //
    // Each process takes ONE tuple channel and returns the same tuple extended
    // with its own outputs, so the sample's files always travel with the sample:
    // no channel joins by key, no cross-channel index pairing, and no separate
    // per-field channels that must be kept in the same element order.
    // ---------------------------------------------------------------------------
    def ref_path = file(ref_seq)
    def t0 = ch.map { name, r1, r2, _ref, dir -> [name, dir, r1, r2, ref_path] }

    create_dirs(ch.map { _name, _r1, _r2, _ref, dir -> dir })
    check_ref(ref_seq)

    def t1 = ref_faidx(t0)
    def t2 = fastp_qc(t1)
    def t3 = qc_metrics(t2)
    def t4 = map_to_reference(t3)
    def t5 = variant_calling(t4)
    def t6 = consensus_building(t5)
    def t7 = consensus_depth(t6)
    def t8 = prot_names(t7)
    def t9 = protein_analysis(t8)
    def t10 = wait_for_out_muts(t9)

    // Visualization / annotation. The annotate path and the requested extra
    // MultiQC columns are appended to the tuple only for the annotate branch.
    def t11
    if ( annotate ) {
        t11 = annotateAndViz(t10.map { t -> t + [annotate, params.annotate_columns] })
    } else {
        t11 = visualize_no_annotate(t10)
    }

    // Target coverage figures + MultiQC coverage table (needs the CDS-mapped SAM
    // and the per-CDS depth tables; both are already in the tuple at this point).
    def t12 = tiling_viz(t11)

    // ---------------------------------------------------------------------------
    // Cross-sample aggregation.
    //
    // Channel emission order is task-completion order, so the collected list is
    // ordered by sample name (the first tuple field) once here — otherwise the
    // merge / MultiQC tasks would see a different input order (and therefore a
    // different task hash) on every run and never hit the cache on -resume.
    // Each tuple field is: 0 sample, 1 out_dir, 2 ref_seq, 3 map_sam, 4 final
    // mutations CSV.
    // ---------------------------------------------------------------------------
    def final_tuples = t12.toSortedList { a, b -> a[0] <=> b[0] }

    def all_muts = final_tuples.map { ts -> ts.collect { t -> t[4] } }
    // Merge the sample-level qc_metrics.csv (read-level rows + per-protein rows),
    // which is what run_multi.sh merges too. It is referenced by path (not carried
    // through the tuple) because protein_analysis appends to it after qc_metrics
    // wrote it — carrying it through the chain would change its hash on every run.
    def all_qc = final_tuples.map { ts -> ts.collect { t -> file("${t[1]}/qc/qc_metrics.csv") } }
    def all_dirs = final_tuples.map { ts -> ts.collect { t -> t[1] }.join(' ') }
    // Coverage table text as a val: the coverage mqc file only exists for covered
    // samples, and its content must invalidate runMultiQC when it changes.
    def cov_tables = final_tuples.map { ts ->
        ts.collect { t ->
            def f = file("${t[1]}/qc/${t[0]}_coverage_mqc.csv")
            f.exists() ? f.text : ''
        }.join('\n')
    }

    if (all_muts) { merge_mutations(all_muts, out_path) }
    if (all_qc) { merge_qc(all_qc, out_path) }

    // The annotate flag is passed too so the report is re-run when --annotate
    // changes (annotate_and_viz.py writes the DRM table that MultiQC renders).
    // The columns string rides along: the *_mutations_mqc.csv is read by path
    // (not hashed), so changing only --annotate_columns must also bust this cache.
    def annotate_flag = annotate ? "${annotate}|${params.annotate_columns}" : 'no'
    if (all_dirs) {
        runMultiQC(all_dirs, out_path, annotate_flag, params.breadth_thresholds, all_muts, all_qc, cov_tables)
    }
}