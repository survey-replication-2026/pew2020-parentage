# Descriptive Analysis Addendum — Parent Configuration, Connection, and Selection Sensitivity

**Version:** 0.3
**Date:** 2026-07-14
**Status:** POST-REGISTRATION CONSTRUCT-CORRECTION AND METHODOLOGICAL-REVIEW ADDENDUM

This addendum freezes the rules for additional descriptive tables requested
after the first complete manuscript review. It supplements, but does not
replace, signed `docs/coding-rules.md` version 0.1. The original MJ/PJ/PN/ZR
classification, weights, jackknife variance method, and 30/100
suppression-and-flag thresholds remain unchanged.

Version 0.2 corrects a construct label in the original protocol without
rewriting its history. Signed coding-rules version 0.1 called
`JEWISHCAT in {1, 2}` current Jewish identification. Pew uses that rule for
its net-Jewish population boundary, but it is not equivalent to any current
Jewish self-identification. All version-0.2 outputs therefore call the old
flag **inclusion in Pew's net-Jewish categories** and report affirmative
self-identification as a separate post-registration outcome.

This is not represented as a preregistration. The need to separate
mother-only from both-parent respondents, the availability of exact BG-N
extended completers, and unweighted feasibility counts for those completers
were known before this addendum was written. The connection and participation
outcome values had not been inspected. All tables governed by this addendum
must be labeled post-registration and descriptive; no causal language or
confirmatory hypothesis-test language is permitted.

## 1. Parent-configuration categories

The new tables use `JPARENTS` directly, without changing the signed lineage
classes:

| Label | Rule | Reading |
|---|---|---|
| Mother only | `JPARENTS = 1` | Respondent reports a Jewish mother but not a Jewish father. |
| Father only | `JPARENTS = 2` | Respondent reports a Jewish father but not a Jewish mother. |
| Both parents | `JPARENTS = 3` | Respondent reports both parents as Jewish; Pew notes that this can include one biological parent plus one step/adoptive parent volunteered as Jewish. |
| Remote family connection | `JPARENTS = 11` | Respondent volunteered Jewish grandparents, other ancestors, or relatives. This is not called a zera-Yisrael count because line, degree, and even direct descent are not observed. |
| Unclear or other parentage | `JPARENTS in {10, 50, 99}` | Step/adoptive/unclear parent, other, or no answer. |
| Neither parent/no volunteered remote connection | `JPARENTS = 4` | Neither parent reported Jewish and no remote connection volunteered through `JPARENTS`. |

The journal manuscript's parent-sex comparison is restricted to the
exactly-one-reported-Jewish-parent categories (`JPARENTS in {1, 2}`). This
prevents the previous MJ-versus-PJ comparison from confounding parent sex
with one versus two reported Jewish parents.

## 2. Parent configuration, self-identification, and net classification

The released Extended file does not contain the questionnaire's internal
`JBR` and `JASIDE` routing flags. It does contain final backcoded religion,
aside-from-religion identification, and Pew's final category. A literal
`RELIGMOD = 5 or RELCONSIDER_A = 1` would miss Jewish-plus-other-religion
backcodes whose aside response is system-missing and would fail to reproduce
Pew's published statement that all Jewish-affinity respondents identify as
Jewish in some way.

The affirmative self-identification outcome is therefore frozen as:

`JEWISHCAT in {1, 2, 4} or (JEWISHCAT = 3 and (RELCONSIDER_A = 1 or RELIGMOD in {14, 15, 16}))`.

This treats all net-Jewish and Jewish-affinity respondents as current Jewish
self-identifiers and counts Jewish-background respondents when they either
identify aside from religion or carry a Jewish-plus-other-religion backcode.
`RELIGMOD = 17` occurs in category 2 and is already included. The outcome is
called **any current Jewish self-identification**. The separate net-Jewish
outcome remains exactly `JEWISHCAT in {1, 2}`.

The following table families are authorized:

1. Weighted population totals and shares of the Extended-survey universe for
   the six parent-configuration categories, with both identity outcomes.
2. Each identity outcome within mother-only, father-only, both-parent, and
   remote-family-connection respondents, overall and by `AGE4CAT`.
3. A father-only decomposition into (a) inside Pew's net-Jewish categories,
   (b) outside the net categories but affirmatively self-identifying, and
   (c) outside both affirmative boundaries. The three rows must be computed
   directly with replicate-weight intervals; arithmetic from rounded table
   values is not a finding.

Age results are called age patterns or age gradients, never cohort replacement
or within-person change. A father-only minus mother-only percentage-point
contrast may be reported with a replicate-weight confidence interval. It is a
descriptive contrast, not a causal effect.

### 2.1 Age-standardized comparison — superseded by version 0.3

> **Historical specification retained for audit only.** Version 0.3 section 7
> supersedes the additive production method below with saturated direct
> standardization. Do not implement this subsection as the current estimand.

Among `JPARENTS in {1, 2}` respondents with `AGE4CAT in {1, 2, 3, 4}`, fit a
replicate-weighted linear probability model separately for each identity
outcome. The predictors are father-only status and categorical `AGE4CAT` main
effects. Report predicted mother-only and father-only percentages standardized
to the pooled `EXTWEIGHT` age distribution of the exactly-one-parent analytic
base, recomputing the common age distribution and model under every replicate
weight. Report the standardized father-minus-mother risk difference and its
paired replicate-weight confidence interval. Exclude `AGE4CAT = 999` and state
the exclusion. This is descriptive standardization, not a causal adjustment.

## 3. Connection outcomes among net-Jewish respondents

The denominator is Extended respondents with `JEWISHCAT in {1, 2}` in each of
the mother-only, father-only, and both-parent categories. Item-specific missing,
refused, or undesignated values are excluded from that item's denominator.
These respondents are described as being inside Pew's net-Jewish categories,
not as exhausting everyone who currently self-identifies as Jewish.

Primary descriptive outcomes:

- **Belonging:** `BELONG in {1, 2}` (a great deal or some).
- **Future Jewish continuity:** `FUTUREJS_A in {1, 2}` (very or somewhat
  important that imagined grandchildren are Jewish).
- **Reported exclusion:** either `PARTLESS_F = 1` (does not feel welcome) or
  `PARTLESS_I = 1` (people treat respondent as though they do not belong),
  among respondents with valid answers to both items. This is a conditional
  item universe about reasons for not attending services more often, not a
  population-wide discrimination measure.

Secondary descriptive participation outcomes:

- `ATTEND1 in {1, 2, 3, 4}` (services at least a few times a year);
- `MEMSYN1 = 1` (someone in the household is a congregation member);
- `RITUAL = 1` (observed a Jewish life-cycle ritual in the prior year).

Every outcome is reported as a weighted percentage with a 95% jackknife
confidence interval and unweighted numerator/base. No composite score,
multiple-testing-adjusted significance claim, or regression-adjusted causal
interpretation is authorized by this addendum.

## 4. Exact-BG-N completer sensitivity

Signed coding-rules section 2.3 retains the original primary and broader
apportionments. This addendum authorizes a post-registration sensitivity that
uses the exact cleaned BG-N definition in both files:

`RELIGMOD != 5 and RELCONSIDER_A = 2 and RELRAISED_A = 1`.

Screening and Extended records are linked one-to-one on `QKEY`. Before any
estimate, the implementation must reject missing or duplicate keys, require
every Extended key to occur in Screening, and verify that the linked Extended
denominator consists exactly of completers whose Screening record meets BG-N.

The sensitivity reports:

1. the father-only share (`JPARENTS = 2`) among linked exact-BG-N Extended
   completers, using `EXTWEIGHT` and its replicate weights;
2. the resulting product of the screener BG-N total and that share, pairing
   `SCRWEIGHTi` with `EXTWEIGHTi` replicate by replicate; and
3. the original `JEWISHCAT = 3` and `JEWISHCAT in {3, 4}` apportionments
   alongside it.

The exact-completer estimate does not solve nonresponse or selection into the
Extended interview. It is a closer construct match, not a claim that
completers represent noncompleters. Demographic calibration or propensity
adjustment requires a separate signed method because `EXTWEIGHT` already
contains Pew's Extended-survey weighting adjustments and an additional
calibration could double-adjust them.

## 5. Reporting and suppression

- Points use `EXTWEIGHT` or `SCRWEIGHT` as appropriate; variance uses the
  corresponding 100 replicate weights.
- Signed coding-rules section 4 suppression applies unchanged. A binary
  outcome with an unweighted numerator below 30 is suppressed; 30–99 is
  flagged as a small base.
- Thin age-by-configuration results are suppressed, not pooled across parent
  configurations. The signed lineage pooling ladder does not authorize
  treating mother-only, father-only, and both-parent categories as
  interchangeable.
- Complementary suppression is retained because it is part of signed
  coding-rules version 0.1. In this public-use analysis it is not a claim of
  respondent confidentiality; it prevents a numerator deliberately withheld
  as statistically unstable from being reconstructed and circulated as an
  estimate. Removing it would require a new signed coding-rules version.
- All generated artifacts name this addendum and state that the analysis is
  post-registration and descriptive.

## 6. Methods-audit amendment (2026-07-09)

This section was added after the weighted outcome tables had been generated.
It records audit repairs and diagnostics; it is not part of the earlier frozen
outcome basket.

- The supplied-codebook Stata command omits the optional `mse` setting.
  Jackknife variance therefore uses replicate-mean centering. Correcting the
  earlier full-sample-centering implementation changes confidence-interval
  endpoints but no point estimates.
- A separate R implementation reads Pew's Stata files, restates the journal
  estimands directly, and reproduces all released jackknife estimates. The
  maximum absolute Python–R standard-error difference is 1.57 × 10^-13. This
  validates the implementation across software and file formats but is not an
  external benchmark for interval coverage; full results are in
  `findings/validation/r-ci-validation.md`.
- A disclosure audit found that exact below-threshold counts appeared in
  rendered suppression labels and failed pooling-rung logs, and that the lone
  hidden Remote-family identifier cell could be reconstructed from an
  exhaustive count/weight partition. Suppressed labels and failed pooling
  rungs now show thresholds rather than exact counts. The Unclear/other
  net-Jewish cell is additionally suppressed as the smallest complement. No
  weighted point or confidence interval changes; the repair only withholds
  disclosive fields.
- The signed rule begins, "For any reported cell." The audit applies
  complement suppression to those reported estimand cells and their immediate
  exhaustive row, column, or named diagnostic partitions. It does not
  manufacture new estimand cells from every arithmetic difference between
  otherwise releasable valid-base counts, age totals, or nested definitions.
  This interpretation is post-registration and is an analytic reliability
  rule for public-use data, not formal statistical disclosure control; the
  signed 30/100 thresholds are unchanged.
- The linkage invariant is made literal: the set of Screening `EXTCOMP = 1`
  keys must equal the Extended `QKEY` set before any estimate is calculated.
- The signed `JEWISHCAT = 3` apportionment remains primary. Exact BG-N linkage
  remains a post-registration sensitivity, as section 4 already states, and
  the signed ±10-percentage-point scenario remains centered on the primary.
- Because the signed `RELIGMOD != 5` rule includes missing and code 99 (not
  answered), the sizing table adds a post-registration diagnostic that
  excludes those codes. The diagnostic total and its derived product are
  complementary suppressions because their difference from the signed rows
  falls below the release threshold. The diagnostic does not redefine BG-N or
  replace the signed primary.
- To expose noncompletion selection without asserting an unmeasured
  ±10-percentage-point plausibility range, the sizing table also adds
  worst-case missing-parentage endpoints. The lower endpoint retains observed
  father-only completers and assigns no BG-N noncompleter to father only; the
  upper endpoint assigns every BG-N noncompleter to father only. Each endpoint
  receives its own Screening replicate-weight confidence interval.

## 7. Methodological-review amendment (2026-07-14; version 0.3)

This amendment was written in response to methodological review after the
age-specific outcome values and the version-0.2 additive age-standardized
results had been inspected. It is therefore explicitly exploratory and post
hoc. It does not convert the age analysis into a confirmatory test, and it does
not rewrite the version-0.2 decision history. It supersedes only the production
method specified in section 2.1 and adds the diagnostics documented below.

The additive main-effects model frozen in section 2.1 estimates a common
father-only risk difference across all four AGE4CAT bands. Because the observed
age-specific affirmative-self-identification contrasts changed direction, the
version-0.3 production estimate supersedes that additive implementation with
**saturated direct standardization**. For each outcome and each point or
replicate weight, the implementation:

1. estimates the outcome rate separately in all eight cells formed by
   mother-only/father-only parentage and the four AGE4CAT bands;
2. calculates the pooled age distribution among all exactly-one-parent
   respondents under that same point or replicate weight; and
3. averages each parentage group's four age-specific rates over that common
   age distribution.

The common age distribution and all eight cell rates must be recomputed for
every replicate. AGE4CAT=999 remains excluded. The released table retains the
standardized mother-only and father-only estimates and their paired
father-minus-mother contrast, each with replicate-mean JK1 variance and the
protocol-specified two-sided t(99) interval.

Version 0.3 also authorizes four age-specific father-minus-mother contrasts for
each of the two identity outcomes, for eight contrasts total. Each contrast is
computed directly under every replicate weight and receives a t(99) confidence
interval. Signed version-0.1 suppression applies to the constituent positive
counts; no suppressed component may be recovered from a released contrast.

Finally, version 0.3 authorizes an exploratory survey-design omnibus
father-only-by-AGE4CAT interaction test for each identity outcome. The
saturated replicate-weighted linear probability model contains an intercept,
father-only status, three AGE4CAT indicators, and three father-by-age
interactions. A design-based Wald F test jointly tests the three interaction
coefficients. The supplied 100-replicate design has 99 design degrees of
freedom. Following R `survey::svyglm` and `survey::regTermTest`, the omnibus
test has denominator df 92: 99 design df minus the model's seven non-intercept
degrees of freedom. This does not conflict with the t(99) confidence intervals:
the intervals use the replicate design df for individual estimates under the
signed protocol, while the multivariable omnibus test uses the fitted model's
residual design df.

Neither heterogeneous age-specific contrasts nor an omnibus interaction can
distinguish age, birth cohort, recall, mortality, selection, or other
mechanisms in this cross-sectional survey. The tests are descriptive
diagnostics added after inspection, not causal evidence or preregistered
hypothesis tests.

## 8. Changelog

- **0.3 (2026-07-14):** documented that age-specific values had been inspected;
  replaced the version-0.2 additive age-standardization implementation with
  replicate-specific saturated direct standardization; authorized eight
  age-specific identity contrasts and two explicitly exploratory, post-hoc
  design-based omnibus father-by-age interaction tests; recorded why their
  F(3,92) denominator differs from the t(99) interval df.
- **0.2 (2026-07-10):** separated affirmative Jewish self-identification from
  Pew's net-Jewish classification; froze the backcode-aware affirmative
  self-identification outcome;
  authorized a father-only identity decomposition and replicate-weighted age
  standardization; corrected connection-denominator terminology; retained the
  signed v0.1 suppression and sizing provenance.
- **0.1 (2026-07-09):** froze the parent-configuration redesign, connection
  outcomes, linked BG-N sensitivity, and methods-audit repairs.
