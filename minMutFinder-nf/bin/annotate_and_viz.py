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
import csv
import pandas as pd
import sys
from visualizer import visualizer
from seq_reader import seq_reader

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
    elif sys.argv[i] == '--annotate':
        r_file = sys.argv[i + 1]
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
PROT_REF = seq_reader(ref_seq)
NAMES = pd.read_csv(names,header=None)
names_list = list(NAMES[0])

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
#     df_depth = pd.read_csv(ASSEMBLY + '/' + SAMPLE + '_depth_consensus.tsv', sep='\t')
else:
    df_depth_check = False
#     df_depth = False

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


annotate = pd.read_csv(r_file, sep='\t')
resistant_df = pd.DataFrame()
resistant_df['Resistant'] = ''
resistant_df['Resistant_mutation'] = ''
more_than_one = []
one = []
for index in annotate.index:
    row = annotate.iloc[index].str.split('\t')
    dfr = pd.DataFrame(row)
    dfr = dfr.T
    dfr.columns = annotate.columns
    muts = dfr['mutation']
    if len(str(muts).split('+')) > 1:
        more_than_one.append(list(annotate.iloc[index].T))
    else:
        one.append(list(annotate.iloc[index].T))

if (one):
    one = pd.DataFrame(one)
    one.columns = annotate.columns
    print(one)
    for index in one.index:
        print(df_muts_ALL.Gene)
        if (
            df_muts_ALL.Gene[df_muts_ALL.Gene == str(one.name[index])].shape[0] > 0
        ) and (
            df_muts_ALL[df_muts_ALL.Aa_change == str(one.mutation[index])].shape[0] > 0
        ):
            row = df_muts_ALL[df_muts_ALL.Aa_change == str(one.mutation[index])].reset_index(drop=True)
            row.columns = df_muts_ALL.columns
            row['Resistant'] = ['yes']
            row['Resistant_mutation'] = [str(one.mutation[index])]
            if resistant_df.size > 0:
                resistant_df = pd.concat([resistant_df, row])
            else:
                resistant_df = row

if (more_than_one):
    more_than_one = pd.DataFrame(more_than_one)
    more_than_one.columns = annotate.columns
    for index in more_than_one.index:
        all_muts = False
        for muts in more_than_one.mutation[index].split('+'):
            if (
                df_muts_ALL.Gene[df_muts_ALL.Gene == more_than_one.name[index]].shape[0] > 0
            ) and (
                df_muts_ALL[df_muts_ALL.Aa_change == muts].shape[0] > 0
            ):
                all_muts = True
            else:
                all_muts = False
                continue

        if (all_muts):
            for muts in more_than_one.mutation[index].split('+'):
                if (
                    df_muts_ALL.Gene[df_muts_ALL.Gene == more_than_one.name[index]].shape[0] > 0
                ) and (
                    df_muts_ALL[df_muts_ALL.Aa_change == muts].shape[0] > 0
                ):
                    row = df_muts_ALL[df_muts_ALL.Aa_change == muts].reset_index(drop=True)
                    row.columns = df_muts_ALL.columns
                    row['Resistant'] = ['yes']
                    row['Resistant_mutation'] = more_than_one.mutation[index]
                    if resistant_df.size > 0:
                        resistant_df = pd.concat([resistant_df, row])
                    else:
                        resistant_df = row

resistant_df = resistant_df.reset_index(drop=True)
print('Resistant mutations found:')
print(resistant_df)

# ---------------------------------------------------------------------------
# MultiQC custom-content table of annotated (drug-resistance) mutations.
# `runMultiQC` picks up every *_mqc.csv found under the sample dirs and merges
# files that share the same `id` into one section. MultiQC table rows are keyed
# by the first column, so the row label combines sample + gene + mutation to
# keep it unique (duplicate labels are collapsed by MultiQC).
# ---------------------------------------------------------------------------
_drms_mqc = QC_DIR + '/' + SAMPLE + '_drms_mqc.csv'
if len(resistant_df) > 0 and 'Aa_change' in resistant_df.columns:
    _drms = resistant_df.drop_duplicates(subset=['Gene', 'Aa_change']).copy()

    def _san(v):
        # MultiQC parses custom-content CSVs with a plain comma split (quoted fields
        # break its column count check), so strip commas/newlines from values.
        return str(v).replace(',', ';').replace('\n', ' ').replace('\r', ' ')

    with open(_drms_mqc, 'w', newline='') as fh:
        fh.write('# id: minmutfinder_drms\n')
        fh.write('# plot_type: table\n')
        fh.write('# section_name: Drug-resistance mutations (DRMs)\n')
        fh.write('# description: Resistance mutations matched to the annotation table\n')
        w = csv.writer(fh, lineterminator='\n')
        w.writerow(['Sample | Gene | Mutation', 'Gene', 'Aa_change', 'Nt_mutation',
                    'Mutation_frequency', 'Mutation_type', 'Type_of_aa_change',
                    'Annotated_mutation'])
        for _, r in _drms.iterrows():
            w.writerow([_san('%s | %s | %s' % (SAMPLE, r['Gene'], r['Aa_change'])),
                        _san(r['Gene']), _san(r['Aa_change']), _san(r['Nt_mutation']),
                        _san(r['Mutation_frequency']), _san(r['Mutation_type']),
                        _san(r['Type_of_aa_change']), _san(r.get('Resistant_mutation', ''))])
elif os.path.isfile(_drms_mqc):
    # Leave no stale table behind when a sample has no DRMs.
    os.remove(_drms_mqc)

# PLOTS
# visualizer(df_depth_check, df_depth, qc_metrics_file, df_muts_ALL, PLOTS, PROT_REF.keys(), resistant_df)
visualizer(df_depth_check, qc_metrics_file, df_muts_ALL, PLOTS, MUTATIONS, names_list, resistant_df, SAMPLE,syn_muts, lengths_df)

# When no DRM matched, `visualizer()` takes its non-annotated branch and leaves the
# mutations CSV with the 7 base columns. Under --annotate we still want the annotated
# schema (Annotated = no) on every sample, otherwise the merged all_mutations.csv mixes
# 7-column and 10-column rows.
_muts_csv_path = MUTATIONS + '/' + SAMPLE + '_mutations.csv'
if os.path.isfile(_muts_csv_path):
    _df = pd.read_csv(_muts_csv_path, sep=',')
    if 'Annotated' not in _df.columns:
        _df['Type'] = _df['Mutation_type'].map(
            lambda t: 'Non Synonymous Mutation' if t == 'MUTATION' else 'Synonymous Mutation')
        _df['Annotated_mutation'] = _df['Aa_change']
        _df['Annotated'] = 'no'
        _df = _df[['SampleID', 'Gene', 'Mutation_type', 'Aa_change', 'Type_of_aa_change',
                   'Nt_mutation', 'Mutation_frequency', 'Type', 'Annotated_mutation', 'Annotated']]
        _tmp = _muts_csv_path + '.new'
        _df.to_csv(_tmp, sep=',', index=False)
        if open(_muts_csv_path, 'rb').read() == open(_tmp, 'rb').read():
            os.remove(_tmp)
        else:
            os.replace(_tmp, _muts_csv_path)

