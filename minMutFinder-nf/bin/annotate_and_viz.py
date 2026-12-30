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


def _gene_key(value):
    """Gene key used to match the annotation table: the CDS name without `|<contig>`.

    `resources/cmv_cds.fasta` headers look like `>UL54|NC_006273.2`, so the
    mutation table's Gene column carries `UL54|NC_006273.2`, while annotation
    tables (e.g. HerpesDRG-derived) usually list plain gene names (`UL54`).
    Comparing only the part before `|` (whitespace stripped) on both sides lets
    either convention match.
    """
    return str(value).split('|')[0].strip()


def _matching_rows(df_muts, gene, mutation):
    """Rows of df_muts matching an annotation (gene, mutation) pair."""
    if 'Gene' not in df_muts.columns or 'Aa_change' not in df_muts.columns:
        return df_muts.iloc[0:0]
    gene_mask = df_muts['Gene'].map(_gene_key) == _gene_key(gene)
    mut_mask = df_muts['Aa_change'].astype(str).str.strip() == str(mutation).strip()
    return df_muts[gene_mask & mut_mask]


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


def _parse_extra_columns(arg):
    """`--annotate-columns` value -> ordered, deduped list of column names.

    Comma-separated (e.g. `short_name_antiviral,EC50_fold_increase`); entries are
    stripped and empties dropped, so an absent/empty flag yields [] and the script
    behaves exactly as without the flag.
    """
    cols = []
    seen = set()
    for c in arg.split(','):
        c = c.strip()
        if c and c not in seen:
            seen.add(c)
            cols.append(c)
    return cols


def _validate_extra_columns(extra_columns, available):
    """Fail fast when a requested column cannot be carried to the MultiQC table."""
    problems = []
    for c in extra_columns:
        if c in ('name', 'mutation'):
            problems.append("column '%s' is reserved (key column of the annotate TSV)" % c)
        elif c not in available:
            problems.append("column '%s' not found in the annotate TSV" % c)
    if problems:
        sys.exit("ERROR: invalid --annotate-columns: " + "; ".join(problems) +
                 ". Available TSV columns: " + ", ".join(str(c) for c in available))


def _build_extras_map(annotate_tsv_path, extra_columns):
    """(gene_key, mutation) -> {column: [distinct non-empty values, TSV order]}.

    The TSV is re-read with `dtype=str` so values keep their literal text ('3'
    does not become '3.0'); missing cells come back as NaN and are skipped.

    Single-mutation rows aggregate across ALL TSV rows matching the same
    (gene, mutation) pair: CHARMD-style files list one row per mutation x drug,
    so e.g. UL54 D301N appears once per drug and the MultiQC cell becomes
    'GCV; CDV; FOS'. Combined 'A+B' rows take their extra values from the
    combined row itself only (the row whose mutation string is 'A+B'), keyed by
    each part (gene, part) — simpler and deterministic; if a part also appears
    as a standalone row, its distinct values merge in TSV order.
    """
    txt = pd.read_csv(annotate_tsv_path, sep='\t', dtype=str)
    extras_map = {}
    for index in txt.index:
        muts = txt['mutation'].iloc[index]
        if pd.isna(muts):
            continue
        gene = _gene_key(txt['name'].iloc[index])
        parts = [p.strip() for p in str(muts).split('+') if p.strip()]
        for part in parts:
            slot = extras_map.setdefault((gene, part),
                                         {c: [] for c in extra_columns})
            for c in extra_columns:
                v = txt[c].iloc[index]
                if pd.isna(v):
                    continue
                v = str(v).strip()
                if v and v not in slot[c]:
                    slot[c].append(v)
    return extras_map


annotate_columns_arg = ''
for i in range(len(sys.argv)):
    if sys.argv[i] == '--out-dir':
        out_dir = sys.argv[i + 1]
    elif sys.argv[i] == '--annotate':
        r_file = sys.argv[i + 1]
    elif sys.argv[i] == '--annotate-columns':
        annotate_columns_arg = sys.argv[i + 1]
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

# --- Extra MultiQC columns (--annotate-columns): parse + validate against the
# TSV header before anything else touches the table; fail fast with the list of
# available columns so a typo is reported clearly.
extra_columns = _parse_extra_columns(annotate_columns_arg)
if extra_columns:
    _validate_extra_columns(extra_columns, list(annotate.columns))
extras_map = _build_extras_map(r_file, extra_columns) if extra_columns else {}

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
        matched = _matching_rows(df_muts_ALL, one.name[index], one.mutation[index])
        if len(matched) > 0:
            row = matched.reset_index(drop=True)
            row['Resistant'] = 'yes'
            row['Resistant_mutation'] = str(one.mutation[index])
            if resistant_df.size > 0:
                resistant_df = pd.concat([resistant_df, row])
            else:
                resistant_df = row

if (more_than_one):
    more_than_one = pd.DataFrame(more_than_one)
    more_than_one.columns = annotate.columns
    for index in more_than_one.index:
        parts = [m.strip() for m in str(more_than_one.mutation[index]).split('+') if m.strip()]
        matched_parts = []
        all_muts = len(parts) > 0
        for muts in parts:
            matched = _matching_rows(df_muts_ALL, more_than_one.name[index], muts)
            if len(matched) == 0:
                all_muts = False
                break
            matched_parts.append(matched)

        if (all_muts):
            for matched in matched_parts:
                row = matched.reset_index(drop=True)
                row['Resistant'] = 'yes'
                row['Resistant_mutation'] = more_than_one.mutation[index]
                if resistant_df.size > 0:
                    resistant_df = pd.concat([resistant_df, row])
                else:
                    resistant_df = row

resistant_df = resistant_df.reset_index(drop=True)
print('Resistant mutations found:')
print(resistant_df)

# ---------------------------------------------------------------------------
# MultiQC custom-content table of ALL mutations found, with their annotation
# status (Annotated yes/no). `runMultiQC` picks up every *_mqc.csv found under
# the sample dirs and merges files that share the same `id` into one section.
# MultiQC table rows are keyed by the first column, so the row label combines
# sample + gene + mutation + nt change to keep it unique (duplicate labels are
# collapsed by MultiQC). The old DRM-only table vanished when nothing matched;
# this one always lists every mutation.
# ---------------------------------------------------------------------------
annotated_df = df_muts_ALL.copy()
annotated_df['Annotated'] = 'no'
annotated_df['Annotated_mutation'] = (annotated_df['Aa_change']
                                      if 'Aa_change' in annotated_df.columns
                                      else '')
if extra_columns:
    # MultiQC-only columns: unmatched rows stay '' ; matched rows get the
    # aggregated values below. visualizer.py / the per-sample CSV never see them.
    for c in extra_columns:
        annotated_df[c] = ''
if len(resistant_df) > 0 and 'Gene' in resistant_df.columns \
        and 'Aa_change' in resistant_df.columns:
    for _, r_row in resistant_df.iterrows():
        # Match on the (Gene, Aa_change) PAIR — Aa_change alone would mark the
        # same amino-acid change in other genes. resistant_df rows are copies
        # of df_muts_ALL rows, so their Gene values are identical strings.
        pair_mask = ((annotated_df['Gene'].astype(str) == str(r_row['Gene'])) &
                     (annotated_df['Aa_change'].astype(str).str.strip()
                      == str(r_row['Aa_change']).strip()))
        if not pair_mask.any():
            continue
        resistant_mutation = r_row.get('Resistant_mutation', '')
        if resistant_mutation is None or str(resistant_mutation).strip() == '' \
                or str(resistant_mutation) == 'nan':
            resistant_mutation = r_row['Aa_change']
        annotated_df.loc[pair_mask, 'Annotated'] = 'yes'
        annotated_df.loc[pair_mask, 'Annotated_mutation'] = str(resistant_mutation)
        if extra_columns:
            _extras = extras_map.get((_gene_key(r_row['Gene']),
                                      str(r_row['Aa_change']).strip()), {})
            for c in extra_columns:
                annotated_df.loc[pair_mask, c] = '; '.join(_extras.get(c, []))

write_mutations_mqc(QC_DIR, SAMPLE, annotated_df, extra_columns)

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

