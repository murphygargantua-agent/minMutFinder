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

    // Per-sample sample bundle: one map per sample holding every value the processes
    // need. Channels are joined back onto this bundle by sample name, so no two
    // channels are ever paired by channel index. Nextflow emits process outputs in
    // completion order; index pairing both cross-wires samples and makes each task's
    // hash (and therefore `-resume`) depend on scheduling order.
    def samples = ch.map { e -> [name: e[0], r1: e[1], r2: e[2], ref_seq: e[3], out_dir: e[4]] }

    // Create the per-sample output directories.
    create_dirs(samples.map { s -> s.out_dir })
    check_ref(ref_seq)

    // Reference indexing and fastp QC emit [sample, ...] keyed tuples.
    def (ref_fasta_out, ref_fai_out) = ref_faidx(samples.map { s -> s.ref_seq }, samples.map { s -> s.out_dir })
    def fastp_out = fastp_qc(
        samples.map { s -> s.r1 }, samples.map { s -> s.r2 }, samples.map { s -> s.out_dir })

    // Join the keyed outputs onto the sample bundle. Every channel downstream is a
    // map of THIS bundle, so all of them share one element order.
    def b1 = samples.map { s -> [s.name, s] }
        .join(ref_fasta_out)
        .join(ref_fai_out)
        .join(fastp_out)
        .map { _k, s, fasta, fai, fq -> s + [fasta: fasta, fai: fai,
                                             fqr1: fq[0], fqr2: fq[1], fqUPr1: fq[2], fqUPr2: fq[3]] }

    def (qc_csv_out, _qc_plot_out) = qc_metrics(
        b1.map { s -> s.r1 }, b1.map { s -> s.r2 }, b1.map { s -> s.out_dir },
        b1.map { s -> s.ref_seq }, b1.map { s -> s.fai },
        b1.map { s -> s.fqr1 }, b1.map { s -> s.fqr2 },
        b1.map { s -> s.fqUPr1 }, b1.map { s -> s.fqUPr2 })

    // Fold the qc_metrics output into the bundle before anything downstream runs.
    // `protein_analysis` rewrites qc/qc_metrics.csv (keeping the read-level rows), so
    // it must only start after read_metrics.py has written them.
    def b1q = b1.map { s -> [s.name, s] }
        .join(qc_csv_out)
        .map { _k, s, q -> s + [qc_csv: q] }

    def map_out = map_to_reference(
        b1q.map { s -> s.r1 }, b1q.map { s -> s.r2 }, b1q.map { s -> s.ref_seq },
        b1q.map { s -> s.out_dir }, b1q.map { s -> s.fai },
        b1q.map { s -> s.fqr1 }, b1q.map { s -> s.fqr2 },
        b1q.map { s -> s.fqUPr1 }, b1q.map { s -> s.fqUPr2 })

    def b2 = b1q.map { s -> [s.name, s] }
        .join(map_out)
        .map { _k, s, m -> s + [map_sam: m[0], map_bam: m[1]] }

    def variant_calling_out = variant_calling(
        b2.map { s -> s.out_dir }, b2.map { s -> s.map_sam }, b2.map { s -> s.map_bam })

    def b3 = b2.map { s -> [s.name, s] }
        .join(variant_calling_out)
        .map { _k, s, v -> s + [v_bam: v[0], v_bam_bai: v[1], v_vcf: v[2],
                               v_sam: v[3], v_samfile: v[4]] }

    def consensus_building_out = consensus_building(
        b3.map { s -> s.out_dir }, b3.map { s -> s.v_vcf })

    def b4 = b3.map { s -> [s.name, s] }
        .join(consensus_building_out)
        .map { _k, s, c -> s + [v_vcf_gz: c[0], v_vcf_gz_csi: c[1], v_af05_vcf: c[2],
                               v_af05_vcf_gz: c[3], v_af05_vcf_gz_csi: c[4], v_af05_fasta: c[5]] }

    def depth_out = consensus_depth(
        b4.map { s -> s.out_dir }, b4.map { s -> s.map_sam }, b4.map { s -> s.map_bam })

    def b5 = b4.map { s -> [s.name, s] }
        .join(depth_out)
        .map { _k, s, d -> s + [depth: d] }

    def prot_out = prot_names(
        b5.map { s -> s.out_dir }, b5.map { s -> s.v_bam }, b5.map { s -> s.v_bam_bai },
        b5.map { s -> s.v_vcf }, b5.map { s -> s.v_sam }, b5.map { s -> s.v_samfile },
        b5.map { s -> s.v_vcf_gz }, b5.map { s -> s.v_vcf_gz_csi }, b5.map { s -> s.v_af05_vcf },
        b5.map { s -> s.v_af05_vcf_gz }, b5.map { s -> s.v_af05_vcf_gz_csi },
        b5.map { s -> s.v_af05_fasta })

    def b6 = b5.map { s -> [s.name, s] }
        .join(prot_out)
        .map { _k, s, p -> s + [proteins: p] }

    // protein_analysis emits three keyed outputs: merged mutations CSV, per-protein
    // QC CSV files, per-protein depth tables.
    def (mut_csv, per_qc, per_depth) = protein_analysis(
        b6.map { s -> s.out_dir }, b6.map { s -> s.ref_seq },
        b6.map { s -> s.proteins }, b6.map { s -> s.depth })

    def b7 = b6.map { s -> [s.name, s] }
        .join(mut_csv).map { _k, s, m -> s + [mut_csv: m] }
        .map { s -> [s.name, s] }
        .join(per_qc).map { _k, s, q -> s + [per_qc: q] }
        .map { s -> [s.name, s] }
        .join(per_depth).map { _k, s, d -> s + [per_depth: d] }

    def final_muts_out = wait_for_out_muts(
        b7.map { s -> s.out_dir },
        b7.map { s -> s.v_bam }, b7.map { s -> s.v_bam_bai }, b7.map { s -> s.v_vcf },
        b7.map { s -> s.v_sam }, b7.map { s -> s.v_samfile }, b7.map { s -> s.v_vcf_gz },
        b7.map { s -> s.v_vcf_gz_csi }, b7.map { s -> s.v_af05_vcf },
        b7.map { s -> s.v_af05_vcf_gz }, b7.map { s -> s.v_af05_vcf_gz_csi },
        b7.map { s -> s.v_af05_fasta },
        b7.map { s -> s.mut_csv }, b7.map { s -> s.per_qc }, b7.map { s -> s.per_depth })

    def b8 = b7.map { s -> [s.name, s] }
        .join(final_muts_out)
        .map { _k, s, m -> s + [final_muts: m] }

    def viz_out
    if ( annotate ) {
        viz_out = annotateAndViz(
            b8.map { s -> s.out_dir }, b8.map { s -> s.ref_seq },
            b8.map { _s -> annotate }, b8.map { s -> s.final_muts }, params.syn_muts)
    } else {
        viz_out = visualize_no_annotate(
            b8.map { s -> s.out_dir }, b8.map { s -> s.ref_seq },
            b8.map { s -> s.final_muts }, params.syn_muts)
    }

    // ---------------------------------------------------------------------------
    // Merge per-sample results into master tables under out_path.
    // The `.collect()` call reduces each channel to a single list so the merge
    // process is executed once with every sample.
    // ---------------------------------------------------------------------------
    // Channel element order is not stable across runs (joins emit in completion
    // order), so sort collected path lists by name: otherwise merge_mutations /
    // merge_qc / runMultiQC get a different input order each run, change task hash
    // and re-run on every -resume.
    def all_muts = b8.map { s -> s.final_muts }.collect()
        .map { xs -> xs.sort { a, b -> a.toString() <=> b.toString() } }
    // Merge the sample-level qc_metrics.csv (read-level rows + per-protein rows),
    // which is what run_multi.sh merges too. `per_qc` only holds the per-protein
    // QC CSVs and would leave out reads_total / reads_filt_qc / reads_filt_qc_paired.
    def all_qc = b7.map { s -> s.qc_csv }.collect()
        .map { xs -> xs.sort { a, b -> a.toString() <=> b.toString() } }
    // Per-sample target coverage / read tiling figures + MultiQC coverage table.
    // Runs after protein_analysis (per-CDS depth TSVs exist) using the CDS-mapped SAM.
    def tiling_out = tiling_viz(b7.map { s -> s.out_dir }, b7.map { s -> s.map_sam })

    // Wait for the per-sample viz/annotate and tiling steps before starting MultiQC:
    // annotate_and_viz.py writes the DRM custom-content table and tiling_viz.py the
    // coverage table that MultiQC renders as report sections.
    def viz_joined = b8.map { s -> [s.name, s] }.join(viz_out).join(tiling_out)
    def all_dirs = viz_joined.map { _k, s, _v, _t -> s.out_dir }.unique().collect()
    // File inputs for MultiQC so its task hash depends on the mutation and QC tables
    // (collected AFTER annotate/viz so the annotated mutations CSV is final).
    def all_mut_files = viz_joined.map { _k, s, _v, _t -> s.final_muts }.collect()
        .map { xs -> xs.sort { a, b -> a.toString() <=> b.toString() } }
    def all_qc_files = viz_joined.map { _k, s, _v, _t -> s.qc_csv }.collect()
        .map { xs -> xs.sort { a, b -> a.toString() <=> b.toString() } }
    // Coverage table text as a val: the coverage mqc file only exists for covered
    // samples, and its content must invalidate runMultiQC when it changes.
    def cov_tables = viz_joined.map { _k, s, _v, _t ->
        def f = file("${s.out_dir}/qc/${s.name}_coverage_mqc.csv")
        f.exists() ? f.text : ''
    }.collect().map { xs -> xs.sort().join('\n') }

    if (all_muts) { merge_mutations(all_muts, out_path) }
    if (all_qc) { merge_qc(all_qc, out_path) }
    // `all_dirs` is a collected list of per-sample directories; join it into a sorted
    // space-separated String so the process input is a plain `val` (directory path
    // inputs are hashed by their full recursive contents, which changes every run and
    // defeats -resume) and the value is order-independent.
    // The annotate flag is passed too so the report is re-run when --annotate changes
    // (annotate_and_viz.py writes the DRM table that MultiQC renders).
    def annotate_flag = annotate ? annotate : 'no'
    if (all_dirs) {
        runMultiQC(
            all_dirs.map { dirs -> dirs.sort().join(' ') },
            out_path,
            annotate_flag,
            all_mut_files,
            all_qc_files,
            cov_tables)
    }
}
