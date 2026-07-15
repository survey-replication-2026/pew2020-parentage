# Reproducibility materials: reported Jewish parentage in Pew 2020

This anonymous review snapshot accompanies the manuscript **“One Jewish
Parent or Two? Reported Parentage, Identification, and Belonging in Pew
2020.”** It contains the analysis code, synthetic tests, generated aggregate
tables, figure code, and an independent R reproduction of the journal
estimands. It contains no respondent-level microdata and no development
history.

The analysis is descriptive. The dated coding document was an internal
pre-analysis protocol, not an externally registered preregistration. The
parent-configuration redesign, construct correction, and saturated age
analysis were added later. Historic artifact labels using
"post-registration" mean after that internal protocol; they do not denote an
external registration. The addendum identifies the resulting analyses as
descriptive or post hoc in `docs/descriptive-analysis-addendum.md`.

## Contents

- `src/naso/`: Python classification, weighting, jackknife, replication-gate,
  and journal-table code.
- `tests/`: synthetic tests; no Pew records or record-derived fixtures.
- `replication/targets.yaml`: published Pew toplines used as implementation
  checks before novel estimates are written.
- `findings/tables/`: generated aggregate tables with point estimates, 95%
  jackknife confidence intervals, and release-status metadata.
- `validation/` and `findings/validation/`: independent R implementation and
  the complete 139-cell Python/R comparison surface, plus a 100-suffix
  Screening/Extended replicate-alignment audit.
- `docs/figures/`: figure-generation code and rendered manuscript figures.
- `docs/coding-rules.md` and `docs/descriptive-analysis-addendum.md`: dated
  decision record, with signer identity withheld for double-anonymous review.

## Data setup

Follow `DATA_AVAILABILITY.md`. The required Pew files must be downloaded by
the reviewer directly and placed under the gitignored `data/raw/` directory.
This repository cannot and does not redistribute them.

## Python reproduction

Python 3.11 or later and `uv` are required.

```sh
uv sync --extra dev
uv run pytest -q
uv run python -m naso.replication
uv run python scripts/reproduce_journal.py
uv run python validation/export_python_journal_estimates.py
uv run python docs/figures/make_journal_figures.py
```

The tests use synthetic data and run without the Pew files. The remaining
commands require the registered public-use files in `data/raw/`. The journal
wrapper runs the fail-closed replicate-alignment audit before writing any table
that contains a cross-file product.

## Independent R reproduction

The validated environment used R 4.6.1 with `survey` 4.5 and `haven` 2.5.5.
After placing the Stata files in `data/raw/`:

```sh
Rscript -e 'install.packages(c("survey", "haven"), repos="https://cloud.r-project.org")'
Rscript validation/validate_journal_cis.R
```

The R implementation reads Pew's Stata files; the production Python path
reads the separately distributed SPSS files. At this snapshot, all 139
journal cells pass the independent comparison. Among released cells, the
maximum absolute Python/R difference is `1.57e-13` for standard errors,
`1.71e-13` for omnibus F statistics, and `2.33e-15` for p-values. This checks
implementation agreement, not external confidence-interval coverage. The
linked-record deletion/doubling/correlation audit also confirms the same
ordering of all 100 Screening and Extended replicate suffixes without
asserting literal zero-pattern equality after Extended-weight reraking.

## Source acknowledgement

The Pew Research Center Religion & Public Life project is the source of the
survey data. Pew Research Center bears no responsibility for the
interpretations presented or conclusions reached in this analysis.

This repository is a single anonymous review snapshot. If the article is
accepted, the reviewed materials will be archived with a persistent
identifier and the author metadata appropriate for publication.
