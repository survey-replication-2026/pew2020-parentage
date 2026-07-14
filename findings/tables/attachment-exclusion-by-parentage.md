## Connection and conditional exclusion among respondents inside Pew's net-Jewish categories

Coding rules: v0.1 — SIGNED

**POST-REGISTRATION DESCRIPTIVE ANALYSIS: rules and audit amendments documented in docs/descriptive-analysis-addendum.md; not a prospective preregistration and not a causal analysis.**

| | belonging: at least some | importance that grandchildren be Jewish: at least somewhat | either exclusion reason |
|---|---|---|---|
| Mother only | 74.2% [67.4, 81.0] (n=231/322) | 38.4% [32.0, 44.8] (n=134/328) | 13.4% [7.5, 19.3] (n=40/293) (interpret with caution — small unweighted base) |
| Father only | 66.0% [57.8, 74.2] (n=216/320) | 30.7% [24.4, 37.0] (n=98/320) (interpret with caution — small unweighted base) | 9.7% [5.5, 13.9] (n=40/292) (interpret with caution — small unweighted base) |
| Both parents | 91.1% [89.5, 92.7] (n=3543/3820) | 73.2% [70.8, 75.6] (n=2936/3836) | 8.6% [7.0, 10.2] (n=238/2699) |

Notes:
- Percentages are weighted. n values are unweighted counts; where shown as n/base, they are positive cases/valid bases and need not reproduce the displayed weighted percentage.
- Base: respondents inside Pew's net-Jewish categories (JEWISHCAT in {1, 2}) in each reported parent-configuration row. This is not the same as any current Jewish self-identification.
- The exclusion item is conditional on valid answers to both PARTLESS_F and PARTLESS_I in the battery asking why the respondent does not attend services more often. It is not a population-wide discrimination estimate.
- Item-specific missing/refused/undesignated values are excluded from that item's denominator.
- Suppression (coding-rules §4.1/§4.2): cell n < 30 suppressed (PJ/PN/ZR-by-cohort cells only after the §4.2 pooling ladder is exhausted); 30 <= n < 100 flagged; the lone hidden (suppressed or pooled) cell of an exhaustive group takes its smallest remaining complement with it.
