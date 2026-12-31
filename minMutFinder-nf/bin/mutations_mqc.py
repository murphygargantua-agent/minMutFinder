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

"""MultiQC custom-content table of ALL mutations found (with annotation status).

Shared by annotate_and_viz.py (--annotate) and viz_no_annotate.py: every
mutation gets a row whose ``Annotated`` column says whether it matched the
drug-resistance annotation table (yes/no), so the MultiQC section never
disappears when nothing matches (the old DRM-only table did).

Writes ``<qc_dir>/<sample>_mutations_mqc.csv`` as a MultiQC custom-content
table (``# id: minmutfinder_mutations``); ``runMultiQC`` auto-discovers
``*_mqc.csv`` under the sample dirs and merges files sharing the same ``id``
into one section.

MultiQC constraints honoured here:
  * values must not contain commas or newlines — MultiQC splits custom-content
    CSVs on plain commas and a quoted field breaks its column-count check, so
    commas are replaced with ';' and newlines with spaces;
  * table rows are keyed by the first column and duplicate keys are collapsed,
    so the row label combines sample + gene + aa change + nt change and the
    frame is de-duplicated on (Gene, Aa_change, Nt_mutation);
  * a header-only CSV (no data rows) makes MultiQC fail to parse, so an empty
    frame writes nothing and removes any stale file instead;
  * identical content must not be rewritten (Nextflow hashes input files
    including mtime), so output goes through '<path>.new' + byte comparison.
"""

import csv
import os

_MQC_HEADER = [
    'Sample | Gene | Mutation | Nt',
    'Gene',
    'Aa_change',
    'Nt_mutation',
    'Mutation_frequency',
    'Mutation_type',
    'Type_of_aa_change',
    'Annotated',
    'Annotated_mutation',
]


def _san(value):
    """Sanitise a value for MultiQC's plain-comma CSV parsing."""
    return str(value).replace(',', ';').replace('\n', ' ').replace('\r', ' ')


def write_mutations_mqc(qc_dir, sample, df, extra_columns=None):
    """Write qc_dir/<sample>_mutations_mqc.csv from `df` (all mutations found).

    `df` columns: SampleID, Gene, Mutation_type, Aa_change, Type_of_aa_change,
    Nt_mutation, Mutation_frequency, Annotated, Annotated_mutation. Missing
    Annotated/Annotated_mutation columns default to 'no' / the Aa_change.
    Nothing is written (and a stale file is removed) when `df` is empty.

    `extra_columns` (optional, e.g. from --annotate-columns): column names
    appended to the 9-column header in the requested order, each row taking
    `_san(df[col])` ('' when the column is missing/empty). With extra_columns
    None/empty the output is byte-identical to the base 9-column table.
    """
    path = os.path.join(qc_dir, sample + '_mutations_mqc.csv')

    if df is None or len(df) == 0:
        # No header-only file: MultiQC fails to parse it. Drop any stale table.
        if os.path.isfile(path):
            os.remove(path)
        return

    if 'Annotated' not in df.columns or 'Annotated_mutation' not in df.columns:
        df = df.copy()
        if 'Annotated' not in df.columns:
            df['Annotated'] = 'no'
        if 'Annotated_mutation' not in df.columns:
            df['Annotated_mutation'] = (df['Aa_change'] if 'Aa_change' in df.columns
                                        else '')

    dedupe = [c for c in ('Gene', 'Aa_change', 'Nt_mutation') if c in df.columns]
    if len(dedupe) == 3:
        df = df.drop_duplicates(subset=dedupe)

    extra = [str(c) for c in extra_columns] if extra_columns else []

    tmp = path + '.new'
    with open(tmp, 'w', newline='') as fh:
        fh.write('# id: minmutfinder_mutations\n')
        fh.write('# plot_type: table\n')
        fh.write('# section_name: Mutations\n')
        # YAML folded scalar ('>-'): MultiQC 1.35 yaml.safe_loads the '#' header
        # block, and duplicate 'description:' keys would collapse to the last
        # line only, so consecutive lines must be folded, not repeated keys.
        fh.write('# description: >-\n')
        fh.write('#   Every called mutation (allele frequency >= 5%, depth >= 20x), not just drug-resistance matches.\n')
        fh.write('#   `Annotated` is `yes` only when the gene and amino-acid change matched a row in the `--annotate` TSV. `Mutation_frequency` is the allele frequency from the variant caller.\n')
        fh.write('#   Extra columns requested with `--annotate_columns` are aggregated across all matching annotation rows.\n')
        w = csv.writer(fh, lineterminator='\n')
        w.writerow(_MQC_HEADER + extra)
        for _, r in df.iterrows():
            gene = r.get('Gene', '')
            aa = r.get('Aa_change', '')
            nt = r.get('Nt_mutation', '')
            annotated_mutation = r.get('Annotated_mutation', aa)
            if annotated_mutation is None:
                annotated_mutation = aa
            row = [
                _san('%s | %s | %s | %s' % (sample, gene, aa, nt)),
                _san(gene),
                _san(aa),
                _san(nt),
                _san(r.get('Mutation_frequency', '')),
                _san(r.get('Mutation_type', '')),
                _san(r.get('Type_of_aa_change', '')),
                _san(r.get('Annotated', 'no')),
                _san(annotated_mutation),
            ]
            for c in extra:
                v = r.get(c, '')
                row.append(_san('' if v is None else v))
            w.writerow(row)

    # Only replace the file when its content actually changes: Nextflow hashes
    # file inputs including mtime, and rewriting identical bytes would bust
    # the -resume cache for the downstream runMultiQC task.
    if os.path.isfile(path) and open(path, 'rb').read() == open(tmp, 'rb').read():
        os.remove(tmp)
    else:
        os.replace(tmp, path)
