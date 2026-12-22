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

process merge_mutations {
    input:
    path muts_csv
    val out_root

    output:
    path "stage/all_mutations.csv"

    script:
    """
    ln -sfn "${out_root}" stage
    # Take the header from the first per-sample table: with --annotate the mutation
    # CSVs carry extra annotation columns (Type, Annotated_mutation, Annotated), so a
    # hardcoded 7-column header would not match the merged rows.
    : > ${out_root}/all_mutations.csv
    for f in ${muts_csv}; do
        if [[ -f "\$f" ]]; then
            if [ ! -s ${out_root}/all_mutations.csv ]; then
                head -n 1 "\$f" >> ${out_root}/all_mutations.csv
            fi
            tail -n +2 "\$f" >> ${out_root}/all_mutations.csv
        fi
    done
    """
}

process merge_qc {
    input:
    // Every sample's file is named qc_metrics.csv, so stage them under unique names
    // (Nextflow rejects duplicate staged file names otherwise).
    path qc_csv, stageAs: 'qc_*.csv'
    val out_root

    output:
    path "stage/all_qc_metrics.csv"

    script:
    """
    ln -sfn "${out_root}" stage
    echo "sample,test,score" > ${out_root}/all_qc_metrics.csv
    for f in ${qc_csv}; do
        if [[ -f "\$f" ]]; then
            tail -n +2 "\$f" >> ${out_root}/all_qc_metrics.csv
        fi
    done
    """
}
