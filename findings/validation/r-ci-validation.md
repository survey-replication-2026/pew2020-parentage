# Independent R validation of journal confidence intervals

**Result: PASS**

Validated 139 journal-table cells: 122 released interval estimates, 2 released design-based tests, 1 released non-CI bound, and 14 suppressed cells checked structurally without exporting their counts or estimates.

## Independent implementation

- R 4.6.1; survey 4.5; haven 2.5.5.
- R read Pew's Stata `.dta` files; the Python production path reads the independently shipped `.sav` files.
- Standard totals and ratios used `survey::svrepdesign(type = "other")` with the 100 supplied replicate weights, combined weights, scale 99/100, replicate scales 1, and `mse = FALSE` (replicate-mean centering).
- Cross-file products paired SCRWEIGHTi with EXTWEIGHTi by replicate index. A linked-record deletion/doubling/correlation audit independently confirmed the same suffix ordering for all 100 replicates; the Python/R alignment-score maximum difference was below 1e-8.
- Three no-covariance product diagnostics used the first-order independent delta variance; they are sensitivity analyses, not conservative bounds.
- Saturated age margins recomputed all eight parentage-by-age rates and the pooled age distribution under every supplied replicate. Age-specific contrasts were paired by replicate.
- Omnibus interactions used survey::svyglm followed by survey::regTermTest(method = "Wald"); their 92 denominator df equal 99 design df minus seven non-intercept model df.
- Two-sided intervals use 99 design degrees of freedom and the production implementation's rounded critical value 1.9842.
- R restates all selection rules directly; the Python export supplies only final comparison values, never masks or replicate estimates.

## Maximum absolute Python-R differences

| Field | Maximum absolute difference | Pass at 1e-8 |
|---|---:|:---:|
| point | 2.13163e-13 | yes |
| se | 1.57208e-13 | yes |
| ci_low | 3.97904e-13 | yes |
| ci_high | 2.70006e-13 | yes |
| bound_low | 6.66134e-16 | yes |
| bound_high | 9.99201e-16 | yes |
| statistic | 1.7053e-13 | yes |
| numerator_df | 0e+00 | yes |
| denominator_df | 0e+00 | yes |
| p_value | 2.33147e-15 | yes |

Metadata agreement (kind, release status, unit, released n/base): exact.

## Scope

Pew describes grouped JK2 with case doubling. A conventional scale-1 normalization would increase the production standard errors by sqrt(100/99), approximately 0.5%. The analysis retains the public codebook's executable Stata specification and disclosed 99/100 operational multiplier.

This is an independent software/file-format reproduction of the signed variance implementation. It does not create an external benchmark for Pew's unpublished margins of error or adjudicate that small normalization ambiguity.

Full released-cell comparisons are in `r-ci-comparison.csv`. Suppressed rows contain no protected counts, estimates, intervals, or test statistics.
