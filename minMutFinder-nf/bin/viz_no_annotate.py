#!/usr/bin/env python3

# This file is part of minMutFinder.
#
# minMutFinder is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# minMutFinder is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with minMutFinder. If not, see <https://www.gnu.org/licenses/>.
#
# Copyright (C) 2024 Respiratory Viruses Unit, Microbiology Department, Vall d’Hebron Hospital Universitari, Vall d’Hebron Institut de Recerca (VHIR), Vall d’Hebron Barcelona Hospital Campus, Passeig Vall d’Hebron 119-129, 08035 Barcelona, Spain

import os
import pandas as pd
import sys
from visualizer import visualizer
from seq_reader import seq_reader
from mutations_mqc import write_mutations_mqc

_MUT_COLS = ["SampleID", "Gene", "Mutation_type", "Aa_change",
             "Type_of_aa_change", "Nt_mutation", "Mutation_frequency"]


def _normalise_muts(df):
    """Keep only the 7 base columns, in canonical order.

    annotate_and_viz.py rewrites the per-sample mutations CSV with extra annotation
    columns (Type, Annotated, Annotated_mutation). A re-run (retry / -resume) reads
    that file back, and `visualizer()` assigns exactly 7 column names, so the extra
    columns must be dropped first (otherwise pandas raises
    "Length mismatch: Expected axis has 10 elements, new values have 7 elements").
    """
    if all(c in df.columns for c in _MUT_COLS):
        return df[_MUT_COLS].copy()
    return df


for i in range(len(sys.argv)):
    if sys.argv[i] == '--out-dir':
        out_dir = sys.argv[i + 1]
    elif sys.argv[i] == '--ref-seq':
        ref_seq = sys.argv[i + 1]
    elif sys.argv[i] == '--prot-names':
        names = sys.argv[i + 1]
    elif sys.argv[i] == '--syn-muts':
        syn_muts = sys.argv[i + 1]

SAMPLE = out_dir.split('/')[len(out_dir.split('/'))-1]
MUTATIONS = out_dir + '/mutations'
ASSEMBLY = out_dir + '/assembly'
QC_DIR = out_dir + '/qc'
qc_metrics_file = QC_DIR + '/qc_metrics.csv'
PLOTS = out_dir + '/plots'
NAMES = pd.read_csv(names,header=None)
names_list = list(NAMES[0])
PROT_REF = seq_reader(ref_seq)
lengths = []
c_row=1
for index in NAMES.index:
    if len(PROT_REF[NAMES.iloc[index].item()]) %3 == 0:
        end=len(PROT_REF[NAMES.iloc[index].item()])//3
    else:
        end=(len(PROT_REF[NAMES.iloc[index].item()])//3)+1

    lengths.append(list([NAMES.iloc[index].item(), c_row, 0, end]))
    c_row += 1

lengths_df = pd.DataFrame(lengths,columns=['ref','row','init','end'])

if os.path.isfile(ASSEMBLY + '/' + SAMPLE + '_depth_consensus.tsv'):
    df_depth_check = True
    # df_depth = pd.read_csv(ASSEMBLY + '/' + SAMPLE + '_depth_consensus.tsv', sep='\t')
else:
    df_depth_check = False
    # df_depth = False

annotate_df = pd.DataFrame()
_muts_csv = MUTATIONS + '/' + SAMPLE + '_mutations.csv'
if os.path.isfile(_muts_csv):
    df_muts_ALL = _normalise_muts(pd.read_csv(_muts_csv, sep=','))
else:
    print('WARNING: mutations CSV not found at '+_muts_csv+
          '; using empty DataFrame as fallback')
    df_muts_ALL = pd.DataFrame(columns=[
        "SampleID","Gene","Mutation_type","Aa_change",
        "Type_of_aa_change","Nt_mutation","Mutation_frequency"])

if syn_muts == 'no':
    df_muts_ALL = df_muts_ALL[df_muts_ALL.Mutation_type != "NO_MUTATION"]

# MultiQC custom-content table of ALL mutations found. Without --annotate
# nothing is drug-resistance annotated, so every row is Annotated=no — but the
# table must still exist, otherwise MultiQC shows no Mutations section at all.
_noannot_df = df_muts_ALL.copy()
_noannot_df['Annotated'] = 'no'
_noannot_df['Annotated_mutation'] = (_noannot_df['Aa_change']
                                     if 'Aa_change' in _noannot_df.columns
                                     else '')
write_mutations_mqc(QC_DIR, SAMPLE, _noannot_df)

# visualizer(df_depth_check, df_depth, qc_metrics_file, df_muts_ALL, PLOTS, PROT_REF.keys(), annotate_df)
visualizer(df_depth_check, qc_metrics_file, df_muts_ALL, PLOTS, MUTATIONS, names_list, annotate_df, SAMPLE, syn_muts, lengths_df)
