"""Ingest layer for the Pew "Jewish Americans in 2020" microdata.

Implements docs/coding-rules.md v0.1 and the post-registration descriptive
addendum: per-dataset
loaders with weight validation (§3), the MJ/PJ/PN/ZR/UL/NZ lineage
classification from JPARENTS x JEWISHCAT (§1.2, with the MJ-I/MJ-N sub-flag
of §1.3a), a separate reported-parentage axis that does not embed current
identification, a direct current-self-identification outcome reconstructed
from the questionnaire's JBR/JASIDE routing, the screener BG-N pool (§2.3),
and a jackknife
replicate-weight CI helper (§3). Raw microdata lives OUTSIDE the repo (data/
is gitignored) and is never committed.

Ingest-time verification notes (coding-rules §6, checked against the
shipped .sav files on 2026-07-06):
  * `RELRAISED_A` is spelled exactly so in both the Screening and Extended
    files — the Codebook's "RELRAISDE_A" is a typo in the Codebook only.
  * `AGE4CAT` is coded 1-4 ("18-29".."65+", 999 = No answer) in BOTH the
    Screening and Extended files; the Codebook's 5-8 listing for the
    Extended section is a labeling artifact.
  * Extended `JEWISHCAT` carries a value label for 5 ("Respondent not
    Jewish in any way") but no rows use it; the classification below
    accepts only 1-4 per coding-rules §1.1 and raises otherwise.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace
from pathlib import Path

import pandas as pd
import pyreadstat

DEFAULT_DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "raw"

N_REPLICATES = 100

#: Two-sided 95% Student-t critical value at df = 99 (coding-rules §3:
#: jackknife df = number of replicates - 1 unless the replication gate
#: indicates otherwise).
T_CRIT_95_DF99 = 1.9842

_DATASETS: dict[str, tuple[str, str, int]] = {
    # key -> (filename, point-estimate weight, expected rows per Codebook p.1)
    "screening": ("Jewish Americans in 2020 Screening Dataset.sav", "SCRWEIGHT", 68398),
    "extended": ("Jewish Americans in 2020 Extended Dataset.sav", "EXTWEIGHT", 5881),
    "household": ("Jewish Americans in 2020 Household Dataset.sav", "HHWEIGHT", 13526),
}


class IngestError(RuntimeError):
    """The microdata files do not match what coding-rules.md assumes."""


def replicate_columns(weight: str, n_replicates: int = N_REPLICATES) -> list[str]:
    """Names of the jackknife replicate-weight columns for a base weight."""
    return [f"{weight}{i}" for i in range(1, n_replicates + 1)]


def validate_weights(
    df: pd.DataFrame, weight: str, n_replicates: int = N_REPLICATES
) -> None:
    """Require the point weight and all replicate weights to be present."""
    missing = [c for c in [weight, *replicate_columns(weight, n_replicates)]
               if c not in df.columns]
    if missing:
        raise IngestError(
            f"weight columns missing for {weight!r}: {missing[:5]}"
            f"{'...' if len(missing) > 5 else ''} ({len(missing)} total)"
        )


def _load(key: str, data_dir: Path | str | None) -> tuple[pd.DataFrame, object]:
    filename, weight, expected_rows = _DATASETS[key]
    path = Path(data_dir) if data_dir is not None else DEFAULT_DATA_DIR
    path = path / filename
    if not path.exists():
        raise IngestError(
            f"{path} not found — microdata is human-acquired and gitignored; "
            "see DATA_AVAILABILITY.md"
        )
    df, meta = pyreadstat.read_sav(str(path))
    if len(df) != expected_rows:
        raise IngestError(
            f"{filename}: {len(df)} rows, Codebook says {expected_rows}"
        )
    validate_weights(df, weight)
    return df, meta


def load_screening(data_dir: Path | str | None = None):
    """Screening dataset (one row per screened adult; SCRWEIGHT)."""
    return _load("screening", data_dir)


def load_extended(data_dir: Path | str | None = None):
    """Extended dataset (one row per extended respondent; EXTWEIGHT)."""
    return _load("extended", data_dir)


def load_household(data_dir: Path | str | None = None):
    """Household dataset (one row per household member; HHWEIGHT)."""
    return _load("household", data_dir)


# ---------------------------------------------------------------------------
# Lineage classification (coding-rules §1.2, Extended dataset)
# ---------------------------------------------------------------------------

MJ, PJ, PN, ZR, UL, NZ = "MJ", "PJ", "PN", "ZR", "UL", "NZ"
LINEAGE_CLASSES = (MJ, PJ, PN, ZR, UL, NZ)

M_ONLY = "Mother only"
F_ONLY = "Father only"
BOTH = "Both parents"
REMOTE = "Remote family connection"
UNCLEAR_PARENTAGE = "Unclear or other parentage"
NONE_REPORTED = "Neither parent/no volunteered remote connection"
PARENTAGE_CLASSES = (
    M_ONLY,
    F_ONLY,
    BOTH,
    REMOTE,
    UNCLEAR_PARENTAGE,
    NONE_REPORTED,
)

_VALID_JPARENTS = frozenset({1, 2, 3, 4, 10, 11, 50, 99})
_VALID_JEWISHCAT = frozenset({1, 2, 3, 4})


def ident_j(jewishcat: int) -> bool:
    """Historical ``IDENT_J`` flag: Pew net-Jewish classification.

    The signed v0.1 rules named this flag too broadly.  Its operational rule
    remains ``JEWISHCAT in {1, 2}``, but post-registration journal analyses
    describe it as inclusion in Pew's net-Jewish categories, not as any
    current Jewish self-identification.  See descriptive-analysis-addendum
    v0.2.
    """
    if jewishcat not in _VALID_JEWISHCAT:
        raise IngestError(
            f"JEWISHCAT={jewishcat!r} outside {{1,2,3,4}}; coding-rules §1.1 "
            "does not define IDENT_J for this value"
        )
    return jewishcat in (1, 2)


def jewish_self_identification_flags(
    df: pd.DataFrame,
    relig_col: str = "RELIGMOD",
    aside_col: str = "RELCONSIDER_A",
    jewishcat_col: str = "JEWISHCAT",
) -> pd.DataFrame:
    """Construct any current Jewish self-identification from released fields.

    The questionnaire's internal JBR/JASIDE routing flags are not released.
    The public file instead contains final backcoded religion values, including
    Jewish-plus-other-religion codes 14--17 whose aside response is normally
    system-missing.  A literal ``RELIGMOD == 5 or RELCONSIDER_A == 1`` would
    therefore undercount the dual-religion identifiers whom Pew places in the
    Jewish-background category and would contradict Pew's definition of every
    Jewish-affinity respondent as identifying Jewish aside from religion.

    The category-assisted reconstruction follows those published definitions:
    all JEWISHCAT 1, 2, and 4 respondents self-identify; JEWISHCAT 3 respondents
    self-identify when RELCONSIDER_A is yes or final RELIGMOD is one of the
    Jewish dual-religion codes 14--16.  RELIGMOD 17 occurs in category 2 and is
    already included there.  This outcome is deliberately distinct from
    ``ident_j()``, which represents Pew's narrower net-population boundary.
    """
    missing = [
        column
        for column in (relig_col, aside_col, jewishcat_col)
        if column not in df
    ]
    if missing:
        raise IngestError(
            "direct Jewish self-identification needs columns: "
            + ", ".join(missing)
        )
    religious_jewish = df[relig_col].isin([5, 14, 15, 16, 17])
    aside_jewish = df[aside_col].eq(1)
    jewishcat = df[jewishcat_col]
    any_self_identifies = jewishcat.isin([1, 2, 4]) | (
        jewishcat.eq(3)
        & (aside_jewish | df[relig_col].isin([14, 15, 16]))
    )
    return pd.DataFrame(
        {
            "religious_jewish_identification": religious_jewish,
            "aside_jewish_identification": aside_jewish,
            "any_self_identifies": any_self_identifies,
        },
        index=df.index,
    )


def classify_parentage(jparents: int) -> str:
    """Classify reported parent configuration without using identification.

    This is the post-registration descriptive-addendum axis. It deliberately
    keeps mother-only separate from both-parent reports and uses a neutral
    label for JPARENTS=11 because that code can include ancestors or other
    relatives, not only direct descent.
    """
    if jparents not in _VALID_JPARENTS:
        raise IngestError(
            f"JPARENTS={jparents!r} outside the Codebook code set "
            "{1,2,3,4,10,11,50,99}"
        )
    if jparents == 1:
        return M_ONLY
    if jparents == 2:
        return F_ONLY
    if jparents == 3:
        return BOTH
    if jparents == 11:
        return REMOTE
    if jparents in (10, 50, 99):
        return UNCLEAR_PARENTAGE
    return NONE_REPORTED


def classify_lineage(jparents: int, jewishcat: int) -> tuple[str, str | None]:
    """Classify one respondent per coding-rules §1.2 (first match wins).

    Returns (lineage_class, mj_subflag) where mj_subflag is "MJ-I"/"MJ-N"
    for MJ rows (§1.3a) and None otherwise. Raises IngestError on any
    (JPARENTS, JEWISHCAT) value the rules do not cover.
    """
    identifies = ident_j(jewishcat)  # validates JEWISHCAT
    if jparents not in _VALID_JPARENTS:
        raise IngestError(
            f"JPARENTS={jparents!r} outside the Codebook code set "
            "{1,2,3,4,10,11,50,99}"
        )
    if jparents in (1, 3):  # rule 1
        return MJ, ("MJ-I" if identifies else "MJ-N")
    if jparents == 2:  # rules 2-3
        return (PJ if identifies else PN), None
    if jparents == 11:  # rule 4
        return ZR, None
    if jparents in (10, 50, 99):  # rule 5
        return UL, None
    return NZ, None  # rule 6: jparents == 4


def classify_frame(
    df: pd.DataFrame,
    jparents_col: str = "JPARENTS",
    jewishcat_col: str = "JEWISHCAT",
) -> pd.DataFrame:
    """Classify an Extended-dataset frame; returns a frame indexed like df.

    Columns: `lineage_class` (MJ/PJ/PN/ZR/UL/NZ), `parentage_class`
    (descriptive-addendum axis), `ident_j` (bool, §1.1), and `mj_subflag`
    ("MJ-I"/"MJ-N"/None, §1.3a). NaN or out-of-rule values in either input
    column raise IngestError — the rules cover every extended respondent or
    they are wrong.
    """
    for col in (jparents_col, jewishcat_col):
        if df[col].isna().any():
            raise IngestError(f"{col} has missing values; §1.2 covers none")
    pairs = [
        classify_lineage(int(jp), int(jc))
        for jp, jc in zip(df[jparents_col], df[jewishcat_col])
    ]
    return pd.DataFrame(
        {
            "lineage_class": [p[0] for p in pairs],
            "parentage_class": [
                classify_parentage(int(jp)) for jp in df[jparents_col]
            ],
            "ident_j": [ident_j(int(jc)) for jc in df[jewishcat_col]],
            # object dtype so non-MJ rows stay None (not NaN/str coercion)
            "mj_subflag": pd.Series(
                [p[1] for p in pairs], index=df.index, dtype=object
            ),
        },
        index=df.index,
    )


def unweighted_class_counts(classified: pd.DataFrame) -> dict[str, int]:
    """Unweighted n per class, all six classes always present (§1.2:
    'Every classified extract must carry the unweighted n of each class,
    including UL and NZ, so that the discarded remainder is always
    visible.')"""
    counts = classified["lineage_class"].value_counts()
    return {cls: int(counts.get(cls, 0)) for cls in LINEAGE_CLASSES}


# ---------------------------------------------------------------------------
# Screener BG-N pool (coding-rules §2.3)
# ---------------------------------------------------------------------------


def screener_bgn_mask(df: pd.DataFrame) -> pd.Series:
    """BG-N (background non-identifiers) per coding-rules §2.3:

    (i) cleaned RELIGMOD != 5, (ii) RELCONSIDER_A == 2, and
    (iii) RELRAISED_A == 1. Missing/refused values fail the == conditions,
    so skip-pattern NaNs (RELCONSIDER_A not asked when RELIGMOD == 5;
    RELRAISED_A not asked when RELIGMOD == 5 or RELCONSIDER_A == 1) are
    excluded by construction. Note: the shipped files spell the raised
    variable `RELRAISED_A`; the Codebook's "RELRAISDE_A" is its own typo.
    """
    return (
        df["RELIGMOD"].ne(5)
        & df["RELCONSIDER_A"].eq(2)
        & df["RELRAISED_A"].eq(1)
    )


def bgn_eligtype_crosscheck(df: pd.DataFrame) -> pd.DataFrame:
    """Cross-tabulate the cleaned-variable BG-N mask against ELIGTYPE == 3.

    Per §2.2/§2.3, ELIGTYPE reflects pre-cleaning answers and is used only
    as a cross-check tabulation, never as the sizing rule.
    """
    return pd.crosstab(
        screener_bgn_mask(df).rename("bgn_cleaned"),
        df["ELIGTYPE"].eq(3).rename("eligtype_3"),
        dropna=False,
    )


# ---------------------------------------------------------------------------
# Jackknife replicate-weight variance (coding-rules §3)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class JackknifeEstimate:
    """Weighted point + replicate-weight CI + unweighted n (§3)."""

    point: float
    se: float
    ci_low: float
    ci_high: float
    n_unweighted: int
    n_replicates: int

    def scaled(self, k: float) -> "JackknifeEstimate":
        """Unit change (e.g. proportion -> percent, count -> millions)."""
        return replace(
            self,
            point=self.point * k,
            se=self.se * k,
            ci_low=self.ci_low * k,
            ci_high=self.ci_high * k,
        )


def jackknife_se(
    point: float,
    replicates: list[float],
    multiplier: float | None = None,
    *,
    mse: bool = False,
) -> float:
    """SE from supplied jackknife replicate estimates.

    Default multiplier is (R-1)/R, the JK1/Stata `jkrweight` default for
    the Codebook's `svyset ... vce(jackknife) jkrweight(...)` specification
    (p. 2). That Stata command omits `mse`, so its default centers replicate
    deviations on their mean. Set ``mse=True`` only to request Stata's
    optional MSE form, which centers on the full-sample point.

    The Codebook does not print Pew's multiplier. The point-estimate
    replication gate therefore does not independently validate standard
    errors; that remaining limitation is reported in the manuscript.
    """
    r = len(replicates)
    if r == 0:
        raise IngestError("jackknife_se needs at least one replicate")
    if multiplier is None:
        multiplier = (r - 1) / r
    center = point if mse else sum(replicates) / r
    return math.sqrt(multiplier * sum((x - center) ** 2 for x in replicates))


def _jackknife(
    point: float,
    replicate_points: list[float],
    n_unweighted: int,
    t_crit: float,
) -> JackknifeEstimate:
    se = jackknife_se(point, replicate_points)
    return JackknifeEstimate(
        point=point,
        se=se,
        ci_low=point - t_crit * se,
        ci_high=point + t_crit * se,
        n_unweighted=n_unweighted,
        n_replicates=len(replicate_points),
    )


def weighted_total(
    df: pd.DataFrame,
    mask: pd.Series,
    weight: str,
    n_replicates: int = N_REPLICATES,
    t_crit: float = T_CRIT_95_DF99,
) -> JackknifeEstimate:
    """Weighted population total of the rows in `mask`, with jackknife CI."""
    validate_weights(df, weight, n_replicates)
    point = float(df.loc[mask, weight].sum())
    reps = [
        float(df.loc[mask, c].sum())
        for c in replicate_columns(weight, n_replicates)
    ]
    return _jackknife(point, reps, int(mask.sum()), t_crit)


def weighted_share(
    df: pd.DataFrame,
    numerator: pd.Series,
    weight: str,
    denominator: pd.Series | None = None,
    n_replicates: int = N_REPLICATES,
    t_crit: float = T_CRIT_95_DF99,
) -> JackknifeEstimate:
    """Weighted proportion numerator/denominator with jackknife CI.

    `denominator` defaults to all rows; `numerator` must be a subset of it.
    The unweighted n reported is the denominator's (the estimate's base).
    """
    validate_weights(df, weight, n_replicates)
    if denominator is None:
        denominator = pd.Series(True, index=df.index)
    if (numerator & ~denominator).any():
        raise IngestError("numerator rows fall outside the denominator")

    def share(col: str) -> float:
        denom = float(df.loc[denominator, col].sum())
        if denom == 0:
            raise IngestError(f"zero weighted denominator for {col}")
        return float(df.loc[numerator, col].sum()) / denom

    point = share(weight)
    reps = [share(c) for c in replicate_columns(weight, n_replicates)]
    return _jackknife(point, reps, int(denominator.sum()), t_crit)
