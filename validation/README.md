# Independent R confidence-interval validation

This validation reproduces every cell returned by
`naso.estimates.build_journal_tables` in a separate R implementation. R reads
Pew's Stata files while the production Python path reads the separately shipped
SPSS files. The Python exporter supplies final comparison values only; R
restates the classifications, denominators, item-validity rules, cross-file
products, and contrasts from the signed analysis documents.

The methodological-review surface also includes replicate-specific saturated
direct-standardized margins, eight age-specific paired contrasts, and two
omnibus father-only-by-AGE4CAT tests. Python forms each omnibus Wald statistic
from the supplied replicate-coefficient covariance and obtains its F-tail
probability from SciPy. R independently fits `survey::svyglm` and calls
`survey::regTermTest(method = "Wald")`; the validation compares F statistics,
both degrees of freedom, and p-values explicitly.

A separate linked-record audit verifies the suffix pairing used for cross-file
products. For each Screening suffix it identifies the deleted and doubled-like
case-group signatures, then requires the same-numbered Extended suffix to be
the unique best match on deleted-set mean, doubled-set mean, and linked-record
replicate-factor correlation. All 100 suffixes must pass. This is not a
zero-pattern-equality test: Extended weights are reraked and need not retain
literal zero weights.

## One-time setup

R 4.6.1 was installed with Homebrew, followed by CRAN `survey` 4.5 and `haven`
2.5.5:

```sh
brew install r
Rscript -e 'install.packages(c("survey", "haven"), repos="https://cloud.r-project.org")'
```

On this Mac, CRAN's source builds initially could not find the Command Line
Tools C++ headers. If that recurs, set the existing SDK header path for the
package-install command:

```sh
CPLUS_INCLUDE_PATH=/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 \
  Rscript -e 'install.packages(c("survey", "haven"), repos="https://cloud.r-project.org")'
```

The registered Pew files must remain in `data/raw/`; that directory is
gitignored.

## Reproduce

Run from the repository root:

```sh
uv run python validation/audit_replicate_alignment.py
uv run python validation/export_python_journal_estimates.py
Rscript validation/validate_journal_cis.R
```

The R command fails nonzero on a missing cell, metadata disagreement, or any
numeric difference above `1e-8`. Detailed R/comparison CSVs are published only
after the full comparison passes; a failed run removes them rather than leaving
stale or partially validated detail behind. The PASS report is published last,
after both CSVs are atomically renamed into place. A successful run writes:

- `findings/validation/r-ci-validation.md`: concise methods and result report;
- `findings/validation/r-ci-comparison.csv`: released-cell Python/R comparison;
- `findings/validation/python-journal-estimates.csv` and
  `r-journal-estimates.csv`: the two inputs to that comparison.
- `findings/validation/replicate-index-alignment.csv`: aggregate suffix-level
  alignment results with no record keys or respondent-level weights;
- `findings/validation/replicate-index-alignment.md`: concise audit summary.

Suppressed rows retain only their structural key, unit, and suppression status.
Their counts, numeric estimates, and test statistics are blank in every
validation CSV.

This validates the implementation across languages and source-file formats. It
does not supply an external benchmark for Pew's unpublished margins of error or
identify an undocumented multiplier.
