## Screener-based nonidentifying father-only population sizing

Coding rules: v0.1 — SIGNED

**POST-REGISTRATION DESCRIPTIVE ANALYSIS: rules and audit amendments documented in docs/descriptive-analysis-addendum.md; not a prospective preregistration and not a causal analysis.**

| | estimate |
|---|---|
| BG-N pool (screener, SCRWEIGHT) | 1.18M [1.01, 1.35]M (n=489) |
| Father-only share among all JEWISHCAT=3 (signed primary) | 42.4% [38.1, 46.7] (n=300/802) |
| Nonidentifying father-only population, signed primary (BG-N x JEWISHCAT=3 share) | 0.50M [0.41, 0.59]M (n=300) |
| Post-review no-covariance diagnostic: signed primary product | 0.50M [0.41, 0.59]M (n=300) |
| Post-registration sensitivity: father-only share among linked exact-BG-N completers | 42.7% [36.9, 48.5] (n=131/330) |
| Post-registration sensitivity: population under linked exact-BG-N share | 0.50M [0.40, 0.60]M (n=131) |
| Post-review no-covariance diagnostic: linked exact-BG-N product | 0.50M [0.40, 0.60]M (n=131) |
| Sensitivity (i): share among JEWISHCAT in {3,4} | 28.0% [24.6, 31.4] (n=300/1163) |
| Sensitivity (i): population under that share | 0.33M [0.26, 0.40]M (n=300) |
| Post-review no-covariance diagnostic: JEWISHCAT in {3,4} product | 0.33M [0.27, 0.39]M (n=300) |
| Sensitivity (ii): population under prespecified share bound | [0.38, 0.62]M bounds — point +/- 10pp (n=300) |
| Post-registration worst-case noncompletion bound: lower endpoint | 0.27M [0.20, 0.35]M (n=131) |
| Post-registration worst-case noncompletion bound: upper endpoint | 0.78M [0.64, 0.92]M (n=290) |
| Post-registration diagnostic: BG-N pool excluding missing/not-answered RELIGMOD | suppressed (complement of a hidden cell) |
| Post-registration diagnostic: primary population under that BG-N pool | suppressed (complement of a hidden cell) |
| Sensitivity (iii): household triangulation (adults RAISE=1 & JEWISHCAT=5, HHWEIGHT) | suppressed (n < 30) |
| Sensitivity (iii) analogue — DEVIATION, not pre-registered (adults RAISE=1 & household JEWISHCAT=3, HHWEIGHT) | 1.44M [1.30, 1.58]M (n=541) |

Notes:
- BG-N per coding-rules §2.3: cleaned RELIGMOD != 5 and RELCONSIDER_A = 2 and RELRAISED_A = 1; ELIGTYPE is a cross-check only.
- The signed primary uses the father-only share among all JEWISHCAT=3 Extended respondents, as specified in coding-rules §2.3. The exact-BG-N linkage remains a post-registration sensitivity.
- The exact sensitivity links Screening and Extended records one-to-one on QKEY and requires the Screening EXTCOMP=1 keys to equal the Extended QKEY set. Missing, duplicate, unmatched, or noncompleter keys are hard errors.
- Linkage improves construct matching but does not make Extended completers representative of BG-N noncompleters. That strong selection assumption must be stated wherever the population estimate appears.
- The screener item conflates 'raised Jewish' with 'had a Jewish parent' and does not distinguish mother vs father, so BG-N sizes the total non-identifying background pool, not PN directly.
- The signed RELIGMOD != 5 rule includes missing and code 99 (not answered). The post-registration diagnostic excludes both without changing the signed primary definition. The diagnostic total and its derived product are complementary suppressions because their difference from the signed rows falls below the release threshold.
- Sensitivity (ii) is centered on the signed JEWISHCAT=3 primary. Its +/-10pp alternative is prespecified but empirically uncalibrated; the resulting bound is not a confidence interval.
- The post-registration worst-case noncompletion bounds retain observed father-only status for BG-N completers, assign every BG-N noncompleter to not-father-only (lower) or father-only (upper), and report a sampling CI for each endpoint.
- Product CIs pair SCRWEIGHTi with EXTWEIGHTi replicate-by-replicate. The post-review no-covariance rows use the first-order independent delta variance and are diagnostics, not conservative bounds.
- For product rows, the displayed n is the unweighted father-only numerator in the apportionment sample; the Screening pool n and the apportionment denominator appear in the component rows.
- Sensitivity (iii) falls below the release threshold in the signed coding-rules §2.3 form. The analogue row deviates from coding-rules §2.3; the signer accepted it as a labeled deviation, not as a replacement for the suppressed row.
- Suppression (coding-rules §4.1/§4.2): cell n < 30 suppressed (PJ/PN/ZR-by-cohort cells only after the §4.2 pooling ladder is exhausted); 30 <= n < 100 flagged; the lone hidden (suppressed or pooled) cell of an exhaustive group takes its smallest remaining complement with it.
