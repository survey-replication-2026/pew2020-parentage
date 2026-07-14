## Reported parent configuration, affirmative Jewish self-identification, and Pew net-Jewish classification

Coding rules: v0.1 — SIGNED

**POST-REGISTRATION DESCRIPTIVE ANALYSIS: rules and audit amendments documented in docs/descriptive-analysis-addendum.md; not a prospective preregistration and not a causal analysis.**

| | weighted population | share of Extended universe | any current Jewish self-identification | inside Pew net-Jewish categories |
|---|---|---|---|---|
| Mother only | 1.64M [1.51, 1.78]M (n=540) | 16.5% [15.1, 17.8] (n=540/5881) | 75.5% [70.3, 80.6] (n=450/540) | 45.7% [40.7, 50.7] (n=329/540) |
| Father only | 1.82M [1.66, 1.98]M (n=622) | 18.3% [16.7, 19.9] (n=622/5881) | 70.9% [66.0, 75.7] (n=481/622) | 35.6% [30.7, 40.5] (n=322/622) |
| Both parents | 4.42M [4.25, 4.59]M (n=4096) | 44.4% [42.6, 46.1] (n=4096/5881) | 96.5% [95.6, 97.5] (n=4009/4096) | 90.7% [89.4, 92.0] (n=3876/4096) |
| Remote family connection | 0.22M [0.18, 0.26]M (n=65) (interpret with caution — small unweighted base) | 2.2% [1.8, 2.6] (n=65/5881) (interpret with caution — small unweighted base) | 92.9% [89.3, 96.6] (n=62/65) (interpret with caution — small unweighted base) | suppressed (n < 30) |
| Unclear or other parentage | 0.36M [0.28, 0.44]M (n=112) | 3.6% [2.8, 4.4] (n=112/5881) | 71.4% [62.1, 80.7] (n=85/112) (interpret with caution — small unweighted base) | suppressed (complement of a hidden cell) |
| Neither parent/no volunteered remote connection | 1.50M [1.33, 1.67]M (n=446) | 15.1% [13.4, 16.8] (n=446/5881) | 95.3% [91.7, 98.9] (n=435/446) | 17.4% [13.9, 20.8] (n=143/446) |

Notes:
- Percentages are weighted. n values are unweighted counts; where shown as n/base, they are positive cases/valid bases and need not reproduce the displayed weighted percentage.
- Parent-configuration rules are in docs/descriptive-analysis-addendum.md §1 and use JPARENTS without embedding current identification.
- The Extended universe includes net-Jewish, Jewish-background, and Jewish-affinity adults; population totals inherit that survey frame.
- 'Both parents' is Pew's reported category and can include one biological parent plus one step/adoptive parent volunteered as Jewish; it is not verified biological parentage.
- 'Remote family connection' can include grandparents, other ancestors, or relatives; it is not a direct-descent count.
- Any current Jewish self-identification is reconstructed from Pew's released final variables as documented in addendum v0.2; it includes Jewish-plus-other-religion backcodes and all Jewish-affinity respondents. Pew net-Jewish classification is JEWISHCAT in {1, 2}; it is a population boundary, not a synonym for any Jewish self-identification.
- Positive counts for each identity outcome form an exhaustive parent-configuration partition. Under the signed rule, a lone hidden count takes the smallest remaining cell as a complementary suppression.
- Suppression (coding-rules §4.1/§4.2): cell n < 30 suppressed (PJ/PN/ZR-by-cohort cells only after the §4.2 pooling ladder is exhausted); 30 <= n < 100 flagged; the lone hidden (suppressed or pooled) cell of an exhaustive group takes its smallest remaining complement with it.
