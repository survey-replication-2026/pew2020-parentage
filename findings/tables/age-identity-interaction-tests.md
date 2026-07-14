## Exploratory father-only by AGE4CAT identity interaction tests

Coding rules: v0.1 — SIGNED

**POST-REGISTRATION DESCRIPTIVE ANALYSIS: rules and audit amendments documented in docs/descriptive-analysis-addendum.md; not a prospective preregistration and not a causal analysis.**

| | design-based omnibus Wald test |
|---|---|
| Any current Jewish self-identification | F(3, 92)=14.02, p=1.33e-07 (n=1150) (interpret with caution — small constituent positive count) |
| Inside Pew net-Jewish categories | F(3, 92)=0.73, p=.538 (n=1150) (interpret with caution — small constituent positive count) |

Notes:
- Replicate-weighted saturated linear probability models include father-only status, categorical AGE4CAT, and their three interaction terms. The displayed F test jointly tests those three interaction coefficients.
- The 100-replicate design has 99 design degrees of freedom. The omnibus model denominator has 92 df: 99 minus the model's seven non-intercept degrees of freedom. Individual replicate-weight confidence intervals elsewhere retain the protocol-specified t(99) critical value.
- The outcomes and age-specific values were inspected before these tests were added. The tests are exploratory and post hoc; they do not identify age, cohort, or causal effects.
- Small-cell release status uses the smallest constituent unweighted positive count. Counts in mother/father AGE4CAT order: Any current Jewish self-identification: mother AGE4CAT 1-4 (87, 200, 79, 78); father AGE4CAT 1-4 (101, 204, 92, 81) | Inside Pew net-Jewish categories: mother AGE4CAT 1-4 (78, 160, 43, 45); father AGE4CAT 1-4 (71, 157, 45, 46).
- Suppression (coding-rules §4.1/§4.2): cell n < 30 suppressed (PJ/PN/ZR-by-cohort cells only after the §4.2 pooling ladder is exhausted); 30 <= n < 100 flagged; the lone hidden (suppressed or pooled) cell of an exhaustive group takes its smallest remaining complement with it.
