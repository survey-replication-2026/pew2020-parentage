# Data availability and local file layout

This study uses the public-use Screening, Extended, and Household files from
the Pew Research Center 2019–2020 Survey of U.S. Jews.

Download the files directly from Pew Research Center:

<https://www.pewresearch.org/religion/dataset/jewish-americans-in-2020/>

Pew requires a free account and agreement to its applicable terms. Those
terms limit republication of the survey data, so this repository excludes the
entire `data/` tree and all respondent-level records. The repository contains
only code, synthetic tests, and derived aggregate outputs.

Create `data/raw/` and place the six files below there without renaming them:

| Local filename | SHA-256 |
|---|---|
| `Jewish Americans in 2020 Screening Dataset.sav` | `48b77612d6acc756e2f1be2b6ee8423bd3e44562d116a3034bf877a1a7d5adc0` |
| `Jewish Americans in 2020 Extended Dataset.sav` | `7c06c95f692a7061463918de8b1a545fbe952e34c549190c67988a22223a3f23` |
| `Jewish Americans in 2020 Household Dataset.sav` | `39715f77a05966d48cb4e5afe7a21b46f0d7af3e3b73ef9350be7dd295e1555e` |
| `Jewish Americans in 2020 Screening Dataset.dta` | `f0b9f715a055d16db8467c8aeb39c1abc6da9e1f0b227cb64b4585b74470521b` |
| `Jewish Americans in 2020 Extended Dataset.dta` | `e0b78c4f4c0883ac911f88b10d58ee38f198c7732c4ac69931609a095f5daa21` |
| `Jewish Americans in 2020 Household Dataset.dta` | `a8e6ddf682d23b1d6461025fd3a67feb73c3f98ccb555708ea039aab130fe10e` |

Python reads the SPSS files. The independent R implementation reads the Stata
files so that agreement is checked across both software and source-file
formats. The loader verifies expected row counts, required variables, weight
columns, replicate columns, and the exact Screening-to-Extended key linkage
before calculating estimates.

The Pew Research Center Religion & Public Life project is the source of the
data. Pew Research Center bears no responsibility for the interpretations
presented or conclusions reached in this analysis.
