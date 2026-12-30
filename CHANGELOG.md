# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Releases are cut automatically by [semantic-release](https://semantic-release.gitbook.io/)
from [Conventional Commits](https://www.conventionalcommits.org/) on `main`;
this file is hand-curated with the design narrative.

## [Unreleased]

## [0.1.0] - 2026-12-30

Initial semantic-release baseline. The pipeline itself is unchanged from
the previous `1.0.0` surfaces; the version is seeded at `0.1.0` to start
conventional-commit-driven releases from a known-good state.

### Added

- MultiQC `minmutfinder_mutations` table listing **all** found mutations
  with their annotation status (`Annotated` yes/no), replacing the
  DRM-only table that disappeared when no drug-resistance match was found.
- `--annotate_columns` argument: carry extra columns from the `--annotate`
  TSV (e.g. `short_name_antiviral`, `EC50_fold_increase`) into the MultiQC
  mutations table, aggregated across all rows for a mutation.
- Manual `workflow_dispatch` trigger for CI re-dispatch.

### Fixed

- Annotation matching now keys on the `(Gene, Aa_change)` pair instead of
  `Aa_change` alone, avoiding cross-gene collisions.
- `wait_for_out_muts` threads per-sample data as a single tuple channel
  instead of a multi-channel keyed join.
- QC metrics header is preserved when per-protein rows are appended.
