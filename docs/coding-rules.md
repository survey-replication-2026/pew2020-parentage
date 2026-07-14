# Coding Rules — Patrilineal Operationalization, Weights, and Suppression

**Version:** 0.1
**Date:** 2026-07-06
**Status:** SIGNED 2026-07-06 — internal pre-analysis document (signature at §5)

> **Binding rule:** No microdata analysis producing citable estimates may run
> until a human has signed this document. Any estimate produced under an
> unsigned or superseded version of this document is **non-citable**: it may
> not appear in the writeup, in figures, or in any communicated finding. It
> may be used only for pipeline debugging and the replication gate dry-runs,
> and must be labeled `NONCITABLE` in any output artifact.

This document records rules fixed internally before analysis of the Pew
Research Center 2019–2020 Survey of U.S. Jews microdata. It was not deposited
in an external registry. The exact variable-level rules cover:

1. classifying respondents by descent lineage and Jewish identification
   (MJ / PJ / PN / ZR);
2. sizing patrilineal non-identifiers from the Screening dataset;
3. weighting and variance estimation per dataset;
4. small-cell suppression and pooling.

All variable names below are taken from *Jewish Americans in 2020 —
Background and Codebook* (Pew Research Center; distributed with the public-use
files, "the Codebook"). Page references are to that PDF. Nothing in this document
has been checked against the actual microdata files; every claim about what
the data contain is a claim about what the Codebook says, and must be
verified at ingest (see §6, Open Questions).

> **Post-registration construct notice (2026-07-10; this does not rewrite
> the signed protocol):** Section 1.1 named `JEWISHCAT in {1, 2}` “current
> Jewish identification.” That label is too broad. The rule is Pew's
> **net-Jewish population classification**, while some respondents outside it
> still self-identify as Jewish. Version 0.1 remains here as the historical
> signed protocol; later journal outputs relabel this flag as net-Jewish
> inclusion and report direct self-identification separately under
> `docs/descriptive-analysis-addendum.md` version 0.2. The PJ/PN computation
> is unchanged and must not be reinterpreted as a direct yes/no identity split.

---

## 0. Datasets and scope

Per the Codebook (p. 1), there are three datasets:

| Dataset   | Rows (per Codebook)               | Unit                          | Role here |
|-----------|-----------------------------------|-------------------------------|-----------|
| Screening | 68,398                            | one row per screened adult    | sizing the non-identifier descent pool (PN sizing) |
| Extended  | 5,881                             | one row per extended-survey respondent | primary MJ/PJ/PN/ZR classification |
| Household | 13,526 (11,098 adults + 2,428 children in the 5,881 households) | one row per household member | population sizing, age/sex structure only |

The extended dataset covers only respondents who qualified for and completed
the extended interview (Screening `EXTCOMP = 1`, p. 3): people who identify
as Jews by religion, Jews of no religion, or are of Jewish background or
Jewish affinity. Non-identifiers who declined or were subsampled out are
absent from it; this is why PN *sizing* must come from the screener (§2).

---

## 1. Descent-and-identification classification (Extended dataset)

### 1.1 Building blocks (exact variables)

All from the Codebook's Extended-dataset section unless noted:

- `JEWISHCAT` (p. 11) — Pew's created Jewish-status variable:
  1 = Jews by religion, 2 = Jews of no religion, 3 = Jewish background,
  4 = Jewish affinity. Created by Pew from `RELIGMOD`, `RELCONSIDER_A`,
  `CHRELIGMOD`, `RJASIDE`, and `JPARENTS`.
- `JPARENTS` (p. 39) — "Which, if either, of your parents was Jewish?"
  1 = Mother; 2 = Father; 3 = Both (incl. one biological + one
  stepparent/adoptive parent volunteered as Jewish); 4 = Neither;
  10 = Had at least one Jewish parent — other (Jewish stepparent, Jewish
  adoptive parent, or Jewish parent but unclear whether mother or father);
  11 = Grandparents or other ancestors/relatives were Jewish; 50 = Other;
  99 = No answer.
- `RELIGMOD` (p. 15) — present religion (5 = Jewish; 14–17 = volunteered
  Jewish combinations, e.g. 14 = Jewish and Christian – Messianic Jew).
- `RELCONSIDER_A` (p. 16) — considers self Jewish aside from religion
  (1 = yes; not asked if `RELIGMOD = 5`).
- `CHRELIGMOD` (p. 38) — childhood religion (5 = Jewish; 15–18 =
  volunteered Jewish combinations).
- `RJASIDE` (p. 38) — raised Jewish aside from religion (1 = yes; asked
  only if `CHRELIGMOD ≠ 5`).
- Auxiliary (not used for class assignment, retained for later analysis):
  `CHDENOM1`/`CHDENOM2` (raised denomination, p. 39), `MITZVAH` (p. 40),
  `SCHOOL_A/B/C` (p. 40), `ETHGRP` (p. 45), spouse variables `SPRELIG`,
  `SPASIDE`, `SPRAISED`, `SPJEWISHCAT` (pp. 41–42), child-raising summary
  `RCHILDSUM` (p. 50).

**Derived flags (defined here, not in the data):**

- `IDENT_J` (currently identifies as Jewish, Pew-consistent):
  `IDENT_J = 1` iff `JEWISHCAT ∈ {1, 2}`; `IDENT_J = 0` iff
  `JEWISHCAT ∈ {3, 4}`. We deliberately reuse Pew's `JEWISHCAT` rather
  than re-deriving identification from `RELIGMOD`/`RELCONSIDER_A`, so that
  our "identifies" boundary matches the published report exactly
  (Codebook p. 1 recommends `JEWISHCAT` for exactly this purpose).
- `RAISEDJ` (raised Jewish in any way):
  `RAISEDJ = 1` iff `CHRELIGMOD = 5` or `CHRELIGMOD ∈ {15, 16, 17, 18}`
  or `RJASIDE = 1`. Used for transmission analyses and screener
  cross-walks, **not** for MJ/PJ/PN/ZR assignment.

### 1.2 Class definitions (assignment rules, evaluated in order)

Classification is a function of (`JPARENTS`, `JEWISHCAT`) only. Rules are
evaluated top-to-bottom; first match wins.

| # | Class | Rule (Extended dataset) | Reading |
|---|-------|--------------------------|---------|
| 1 | **MJ** — matrilineal Jew | `JPARENTS ∈ {1, 3}` | Reported Jewish mother (alone or with Jewish father). Includes both identifiers and non-identifiers; see §1.3(a). |
| 2 | **PJ** — patrilineal-identifying | `JPARENTS = 2` and `JEWISHCAT ∈ {1, 2}` | Jewish father only; currently identifies as Jewish (by religion or of no religion). |
| 3 | **PN** — patrilineal-non-identifying | `JPARENTS = 2` and `JEWISHCAT ∈ {3, 4}` | Jewish father only; does not currently identify as Jewish under Pew's net-Jewish definition. |
| 4 | **ZR** — further zera-Yisrael descent | `JPARENTS = 11` | No reported Jewish parent, but Jewish grandparents / other ancestors volunteered. Identification sub-flag `IDENT_J` retained. |
| 5 | **UL** — unclear lineage (residual, reported but not a finding class) | `JPARENTS ∈ {10, 50, 99}` | Jewish parent of unclear line, step/adoptive-parent cases, other, or no answer. |
| 6 | **NZ** — no reported Jewish descent | `JPARENTS = 4` | Neither parent Jewish and no ancestor volunteered. Mostly converts and Jewish-affinity respondents; out of scope for lineage estimates. |

Every classified extract must carry the unweighted n of each class,
including UL and NZ, so that the discarded remainder is always visible.

### 1.3 Where the Codebook under-determines the classes (explicit)

The Codebook's variables measure *reported, sociological* parent
Jewishness, not halachic status. The following gaps are acknowledged and
the chosen rules stated:

**(a) MJ includes non-identifiers.** The four-class scheme splits
patrilineal respondents by identification but not matrilineal ones,
because halachic status under matrilineal descent does not depend on
identification. **Chosen rule:** MJ is defined by descent alone
(`JPARENTS ∈ {1, 3}`); a sub-flag `MJ-I` / `MJ-N` (via `IDENT_J`) is
computed and reported wherever MJ appears, so the identifying/
non-identifying split is never lost. *Alternative considered:* restricting
MJ to identifiers and adding a fifth class "MN"; rejected as
double-counting the identification axis, but the sub-flag preserves the
information. The signer may reverse this.

**(b) "Jewish mother" is respondent-reported, not halachically verified.**
A respondent whose mother is a non-halachic convert, or conversely whose
mother is halachically Jewish but was reported "not Jewish" (e.g., an
unbroken maternal line with no Jewish identification for two generations),
is misclassified relative to a halachic standard. The data cannot detect
either case. **Chosen rule:** report all classes explicitly as
"reported-lineage" categories; the writeup must not describe MJ as
"halachically Jewish" without this qualifier. No imputation attempted.

**(c) ZR is a lower bound, and its lineage is unknown.** `JPARENTS = 11`
is a volunteered code: respondents with no Jewish parent who did *not*
volunteer Jewish grandparents are coded 4 and invisible to us. Also, code
11 does not say *which* grandparent line (a mother's-mother line would be
halachically transmissive; a father's-father line would not). **Chosen
rule:** ZR = `JPARENTS = 11` as a single undifferentiated
grandparental/ancestral class, explicitly labeled a lower-bound estimate
of further zera-Yisrael descent among extended-survey-eligible adults.
*Alternatives considered:* (i) supplementing with `THINKJFINAL_1/_2 = 2`
("Had Jewish grandparents/great-grandparents," p. 20) — rejected as a
primary rule because that item is asked only of a narrow universe
(`RELIGMOD ≠ 5` and `RELCONSIDER_A = 1`, web mode), but it will be
tabulated as a consistency check; (ii) treating ZR as unmeasurable and
dropping it — rejected because a bounded, clearly-labeled estimate is more
useful than silence.

**(d) `JPARENTS = 10` cannot be split into MJ vs PJ.** Code 10 pools
Jewish stepparents, Jewish adoptive parents, and "Jewish parent but
unclear if mother or father." **Chosen rule:** assign to UL; report its
unweighted n and weighted share alongside every MJ/PJ/PN table; as a
sensitivity analysis, reallocate UL proportionally to the observed MJ:PJ
split and report the change in estimates. *Alternative considered:*
counting biological-unclear cases as a fractional split by default —
rejected because the fraction is unidentifiable from the Codebook's
categories.

**(e) `JPARENTS` universe is not stated in the Codebook.** Unlike many
items, `JPARENTS` (p. 39) carries no universe note, suggesting it was
asked of all extended respondents, but the published questionnaire must be
checked. If it turns out to be filtered (e.g., only asked of those not
raised Jewish), the rules in §1.2 must be re-issued as a new version.
Flagged in §6.

**(f) Intermarriage-era measurement caveat.** Reported "Jewish father"
(JPARENTS = 2) plausibly under- or over-counts patrilineal descent in
older cohorts (recall, deceased parents, step-family complexity). No
correction is attempted; uncertainty language is mandatory whenever
cohort trends in PJ/PN are described.

### 1.4 Cohorts

The public files contain no continuous age or birth-year variable per the
Codebook. Cohort = `AGE4CAT` (18–29, 30–49, 50–64, 65+; Screening p. 6,
Extended p. 15). Note the Extended section lists `AGE4CAT` value codes as
5–8 while the Screening section lists 1–4 — likely a StatTransfer/labeling
artifact, but the actual coded values in each `.sav`/`.dta` file must be
verified at ingest before any cross-dataset comparison (§6). All cohort
statements inherit the coarseness of these four bands; finer birth-cohort
claims are not supportable from these files.

---

## 2. Screener-based PN sizing (Screening dataset)

### 2.1 Why the screener

Extended-survey participation conditions on eligibility *and* completion
(`EXTCOMP = 1`); patrilineal non-identifiers appear in the extended data
only if they cooperated with a long survey about a group they do not
identify with. The screener (68,398 adults) is the only place where
non-identifiers of Jewish parentage/upbringing are observed with a
population-representative weight, because screener eligibility explicitly
included them: `ELIGTYPE = 3` = "Yes in RELRAISED_A" (p. 3).

### 2.2 Screener variables (exact)

- `RELIGMOD` (p. 7) — present religion (5 = Jewish; 14–17 Jewish combos).
- `RELCONSIDER_A` (p. 8) — Jewish aside from religion (1 = yes; battery
  not asked if `RELIGMOD = 5`).
- `RELRAISED_A` (pp. 8–9) — "raised in this tradition **or had a parent
  from this background**" — Jewish (1 = yes; not asked if `RELIGMOD = 5`
  or `RELCONSIDER_A = 1`). Note: the Codebook itself misspells this once
  as "RELRAISDE_A" (p. 8); the canonical name appears as `RELRAISED_A`
  elsewhere (pp. 3, 33, 53). Verify the exact variable name in the data
  files at ingest, since Stata names may be truncated (Codebook p. 3).
- `ELIGTYPE` (p. 3) — eligibility summary (1 = Jewish in RELIGMOD;
  2 = Yes in RELCONSIDER_A; 3 = Yes in RELRAISED_A; 4 = analyst review;
  5 = not eligible). Caution per Codebook: `ELIGTYPE` reflects answers
  *before cleaning* and may not match the cleaned screener variables.
- `EXTCOMP` (p. 3) — whether the case reached the extended dataset.
- Demographics: `AGE4CAT`, `SEXASK`, `EDUC4CAT`, `RACETHN` (pp. 4–7).

### 2.3 Sizing rule

**Target screener quantity (`BG-N`, background non-identifiers):** adults
who (i) do not identify as Jewish by religion — cleaned `RELIGMOD ≠ 5` —
and (ii) do not consider themselves Jewish aside from religion —
`RELCONSIDER_A = 2` — and (iii) were raised Jewish or had a Jewish parent —
`RELRAISED_A = 1`. `ELIGTYPE = 3` is used only as a cross-check
tabulation against this cleaned-variable definition, per the Codebook's
warning.

**Limitation (explicit):** the screener's `RELRAISED_A` conflates "raised
Jewish" with "had a Jewish parent" in a single item and does **not**
distinguish mother vs father. The screener therefore sizes the *total*
non-identifying Jewish-background-by-descent/upbringing pool, not PN
directly.

**Chosen PN-sizing rule:** PN population size = (weighted BG-N count from
the screener, using `SCRWEIGHT`) × (estimated patrilineal share among
comparable non-identifiers), where the patrilineal share is the
`EXTWEIGHT`-weighted share of `JPARENTS = 2` among extended-dataset
respondents with `JEWISHCAT = 3` (Jewish background) — the extended class
that most closely corresponds to BG-N. This carries the **strong,
untestable-within-these-data assumption** that extended completers are
representative of screener BG-N adults with respect to parent lineage.
This assumption must be stated wherever the PN size estimate appears.
*Sensitivity analyses (required):* (i) recompute the share including
`JEWISHCAT = 4` respondents with `JPARENTS = 2`; (ii) bound the estimate
by plausible extreme shares (e.g., ±10 percentage points around the point
share, or the observed share's replicate-weight CI, whichever is wider);
(iii) compare the screener BG-N total against the household-dataset count
of adults with `RAISE = 1` and `JEWISHCAT (household) = 5` (pp. 53–54) as
an independent triangulation. All three go in the writeup's limitations
discussion.

**Weights for all screener quantities:** `SCRWEIGHT` for points;
`SCRWEIGHT1`–`SCRWEIGHT100` jackknife replicates for variance (p. 10).
Unweighted screener counts are never reported as estimates.

---

## 3. Weights and variance estimation (all datasets)

Per Codebook pp. 2, 10, 51, 56. An unweighted estimate is a bug, full stop
(survey-methodology skill, landmine 1). Every reported estimate =
weighted point + replicate-weight CI + unweighted n + the version of this
document.

| Dataset   | Point-estimate weight | Replicate weights (variance/CIs) | Sanctioned use |
|-----------|----------------------|----------------------------------|----------------|
| Extended  | `EXTWEIGHT`          | `EXTWEIGHT1`–`EXTWEIGHT100` (jackknife) | Characteristics of extended respondents; all MJ/PJ/PN/ZR classification tables (§1). |
| Household | `HHWEIGHT`           | `HHWEIGHT1`–`HHWEIGHT100` (jackknife)  | Population size and age/sex/Jewish-status of all household members only (Codebook p. 2 item 3, p. 52); never respondent attitudes/characteristics. |
| Screening | `SCRWEIGHT`          | `SCRWEIGHT1`–`SCRWEIGHT100` (jackknife) | Screener items only; BG-N sizing (§2). |

Variance method: jackknife over the 100 replicate weights, following the
Codebook's Stata specification (p. 2), e.g. for the extended file:
`svyset [pweight = EXTWEIGHT], vce(jackknife) jkrweight(EXTWEIGHT1-EXTWEIGHT100)`
(analogously `HHWEIGHT*`, `SCRWEIGHT*`). Implementation may be Stata, R
(`survey`/`svrep` with JK replicate weights), SAS, WesVar, or SUDAAN — the
Codebook (p. 2) notes SPSS Base cannot compute these variances, so SPSS
Base is prohibited for CIs. The Codebook does not print the jackknife
multiplier/coefficient; the replication gate (reproduce
≥ 5 published toplines *with their margins of error where published*) is
the check that our jackknife settings match Pew's. If published MOEs
cannot be matched to within rounding, the pipeline — including these
settings — is presumed wrong and analysis blocks.

CIs are 95% unless stated otherwise. Design df for jackknife CIs: use the
software default for JK replicate designs (typically number of replicates
minus 1 = 99) unless replication-gate results indicate otherwise; record
the choice in the analysis log.

---

## 4. Suppression and pooling

### 4.1 Thresholds

For any reported cell (table cell, plotted point, or in-text number):

- **Unweighted n < 30: suppress.** The cell value is not reported in any
  output, including intermediate artifacts that could leak it (row/column
  complements must be checked: if a suppressed cell is recoverable by
  subtraction from published margins, a second cell is suppressed).
- **30 ≤ unweighted n < 100: flag.** Report, but mark "interpret with
  caution — small unweighted base" and show the (wide) replicate-weight CI
  prominently; such cells may not be the sole basis for a headline claim.
- **Unweighted n ≥ 100: report normally** (still with CI and n).

*Justification:* n < 30 is a widely used floor for survey subgroup
reporting (e.g., NCHS/federal statistical practice treats denominators
under ~30 as unreliable; jackknife variance estimates themselves degrade
in very small cells), and Pew's own published subgroup reporting for this
study generally avoids bases far below ~100. The 30/100 pair implements
"suppress the indefensible, flag the fragile" without pretending to more
precision than a pre-registered rule can carry. These are conventions,
not statistical theorems; they are chosen here so they cannot be chosen
later in view of results.

> **Implementation note — clarification, NOT a rule change
> (2026-07-06; reviewed before signature).**
> For a reported *share*, the unweighted n that drives the thresholds
> above is the **numerator** count — the thin subgroup cell itself
> (e.g. the PN-by-cohort count), which is what could be disclosive or
> unreliable — not the denominator base. The denominator's unweighted n
> is still reported alongside every share as the estimate's base, and a
> lone hidden numerator that would be recoverable from an exhaustive
> group's 100% margin is protected by the complement rule above. This
> records existing pipeline behavior (`naso.estimates.Cell.n_suppress`)
> for the signer's review; it does not alter §4.1's thresholds.

### 4.2 Pooling rules for small patrilineal × cohort cells

Patrilineal × `AGE4CAT` cells (especially PN × cohort and ZR × cohort)
are expected to be thin. When a cell fails the n ≥ 30 rule:

1. **Pool adjacent cohorts first**, and only adjacent ones:
   18–29 with 30–49; 50–64 with 65+. (Second stage if still under
   threshold: 18–49 with 50+ collapses to a single "all adults" row.)
2. **Then pool identification within lineage:** PJ + PN → "P (all
   patrilineal-descent)". ZR may be pooled with P into "non-matrilineal
   zera Yisrael" only as a labeled last resort.
3. **Never pool across the matrilineal/patrilineal boundary** (MJ must not
   be merged with PJ/PN/ZR); that boundary is the object of study.
4. **Pooling decisions are made on unweighted n only, before weighted
   results for the affected cells are inspected**, and each pooling
   decision is recorded in the analysis log with the triggering n.
5. Pooled cells are labeled as pooled in every output; original
   (suppressed) granularity is never recoverable from published margins.

---

## 5. Versioning, signature, changelog

- This document is versioned (`MAJOR.MINOR[-draft]`). Any change to §§1–4
  after signature requires a version bump, a changelog entry, and a fresh
  signature; estimates produced under the superseded version must be
  re-run or explicitly retired.
- Estimates produced while the current version is unsigned are
  **non-citable** (see banner). The analysis pipeline must stamp every
  output artifact with the version string and signature status.
- The signature below had to be applied by the author; the protocol was not
  binding and its outputs were not citable until that signature was present.

**Signed: Author (identity withheld for review)  Date: 2026-07-06**

> Review-copy note: the author approved the §2.3 sensitivity-(iii) decision
> and applied the human signature above. Identity and private workflow history
> are withheld for double-anonymous review; the substantive decision record is
> unchanged.

### Changelog

| Version   | Date       | Author | Change |
|-----------|------------|--------|--------|
| 0.1-draft | 2026-07-06 | internal draft | Initial draft: MJ/PJ/PN/ZR rules from Codebook variables; screener PN sizing; weights per dataset; 30/100 suppression; pooling rules. Unsigned. |
| 0.1-draft | 2026-07-06 | internal draft | Recorded author approval and §2.3 deviation acceptance; signature line intentionally left blank for the author to fill. |
| 0.1 | 2026-07-06 | Author (identity withheld for review) | Human signature applied; accepted the labeled §2.3 household analogue deviation. |

---

## 6. Signer review record

The following questions were presented before signature and were accepted with
version 0.1. They are retained as the review record, not as evidence that the
signed status is pending. Item 6 remains an explicitly reported external
validation limitation; any future change to the signed variance method still
requires a version bump and fresh signature.

1. **`JPARENTS` universe.** The Codebook shows no universe note (p. 39);
   confirm from the published questionnaire whether it was asked of all
   5,881 extended respondents. If filtered, §1.2 is invalid as written.
2. **MJ split (§1.3a).** Accept MJ-by-descent with an `MJ-I`/`MJ-N`
   sub-flag, or require identification-split top-level classes?
3. **`AGE4CAT` value codes.** Codebook lists 1–4 (screening) vs 5–8
   (extended); verify actual values/labels in both files at ingest before
   any cross-dataset cohort work. Same check for `EDUC4CAT`, `RACECMB`,
   `RACETHN`, `AFROHISP`, whose printed codes also differ across sections.
4. **`RELRAISED_A` name/coding in the shipped files** (Codebook's own
   typos "RELRAISDE_A"/"RELRAIED_C", and Stata name truncation warning,
   p. 3): confirm exact names in the `.sav` and `.dta` files.
5. **PN apportionment assumption (§2.3):** accept the
   `JEWISHCAT = 3`-based patrilineal share as the primary apportionment,
   with the listed sensitivity analyses, or require a different primary?
6. **Jackknife settings:** confirm during the replication gate that the
   default JK replicate-weight variance (99 df) reproduces published MOEs;
   if Pew's methodology statement (external to this Codebook) specifies a
   multiplier, adopt it and bump this document.
7. **Suppression constants:** confirm 30 (suppress) / 100 (flag) or
   substitute preferred thresholds before signing.
8. **Messianic and Jewish-combination codes:** we inherit Pew's treatment
   via `JEWISHCAT` (e.g., `RELIGMOD = 14`, Messianic, is not
   `JEWISHCAT ∈ {1,2}` unless Pew coded it so). Confirm no override is
   desired; any override would require re-deriving `IDENT_J` from raw
   variables and a version bump.
