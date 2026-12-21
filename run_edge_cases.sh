#!/usr/bin/env bash
# Run the minMutFinder pipeline against a set of edge-case synthetic FASTQs.
#
# Generates test data representing common failure modes and runs the full
# Nextflow pipeline.  The goal is NOT to produce biologically meaningful
# outputs for every edge case, but to ensure the pipeline does not crash with
# FileNotFoundError when upstream stages produce empty/missing files.
#
# Usage:
#   ./run_edge_cases.sh [nextflow_args]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NF_DIR="${SCRIPT_DIR}/minMutFinder-nf"
EDGE_DIR="${SCRIPT_DIR}/edge_case_data"
OUT_DIR="${SCRIPT_DIR}/edge_case_out"
MANIFEST="${SCRIPT_DIR}/edge_case_manifest.csv"

# Generate edge-case FASTQs + manifest
rm -rf "${EDGE_DIR}"
python3 "${NF_DIR}/generate_edge_case_data.py" \
    "${EDGE_DIR}" \
    "${NF_DIR}/resources/cmv_cds.fasta" \
    "${MANIFEST}"

# Run pipeline in manifest mode
rm -rf "${OUT_DIR}"
nextflow run "${NF_DIR}/minMutFinder.nf" \
    --manifest "${MANIFEST}" \
    --ref_seq "${NF_DIR}/resources/cmv_cds.fasta" \
    --out_path "${OUT_DIR}" \
    --syn_muts yes \
    "$@"

echo ""
echo "Edge-case run complete. Outputs in ${OUT_DIR}"
echo "Expected: all samples complete (possibly with empty mutation tables)."
