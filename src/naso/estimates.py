"""Estimates layer: the paper's central tables.

Every cell ships as weighted point + jackknife replicate-weight CI +
unweighted n (coding-rules §3), with §4.1 suppression applied
mechanically: unweighted cell n < 30 suppressed, 30 <= n < 100 flagged
"interpret with caution — small unweighted base", and the complement of a
lone hidden (suppressed or pooled) cell in an exhaustive share group
suppressed too (a lone gap is recoverable from the group's 100% margin).
Every table is stamped with the coding-rules version and signature status.

Thin patrilineal-side cells do NOT suppress immediately: coding-rules
§4.2 pre-registers a pooling ladder for PJ/PN/ZR x AGE4CAT cells that
fail the n >= 30 rule — adjacent cohorts first (18-29 + 30-49;
50-64 + 65+), then collapse to the all-adults row, then identification
pooling PJ + PN -> "P (all patrilineal-descent)", then P + ZR as a
labeled last resort. MJ never pools with the patrilineal side (§4.2
rule 3: that boundary is the object of study). Pooling decisions consume
UNWEIGHTED n only and are all finalized before any weighted value is
computed (§4.2 rule 4): `composition_by_cohort` runs a decision phase
(`decide_pooling`, counts only) to completion, and only then a
computation phase that touches EXTWEIGHT. Every decision is recorded in
the table's pooling log with the triggering n; pooled cells carry their
pooled label in every output.

Citability: while docs/coding-rules.md is UNSIGNED, `python -m
naso.estimates` prints the journal tables to STDOUT ONLY, wrapped in NONCITABLE
banners, and refuses to write any file (`write_tables` raises
CitabilityError). Once the author signs the rules, the same command writes
the thirteen paper-facing files under findings/tables/.

What the data support (verified against the shipped .sav files):

* Composition "among net-Jewish adults" is structurally degenerate for PN
  and MJ-N: both require JEWISHCAT in {3, 4} (coding-rules §1.2) while
  net-Jewish is JEWISHCAT in {1, 2}. Two bases are therefore produced:
  the full extended universe (net-Jewish + Jewish-background +
  Jewish-affinity adults), where PN and the MJ-I/MJ-N split are
  meaningful, and the net-Jewish base, where they are not.
* Transmission is supported at the PARENT level only: extended
  respondents' RCHILDSUM by the respondent's lineage class, EXTWEIGHT
  weighted. A child-level raised-Jewish-by-parent-lineage table is NOT
  supported: the household file (the only child-level file) carries no
  parent-lineage variable, and HHWEIGHT is sanctioned for household-member
  status only (coding-rules §3).
* RCHILDSUM codes verified in the shipped Extended .sav (universe:
  respondents with children in the household; missing otherwise):
  1 all children raised Jewish by religion; 2 all raised partly Jewish by
  religion; 3 all raised Jewish but not by religion; 4 all raised Jewish,
  mixed modes; 5 some raised Jewish, some not; 6 none raised Jewish.
* Extended AGE4CAT is coded 1-4 plus 999 = "No answer"; no-answer rows
  count in the "All adults" row only.
* Coding-rules §2.3 sensitivity (iii) as pre-registered — household
  adults with RAISE = 1 and household JEWISHCAT = 5 — falls below the
  release threshold in the shipped files. The table reports the
  pre-registered rule as suppressed alongside the closest supported
  analogue (RAISE = 1 and household JEWISHCAT = 3), explicitly labeled
  a deviation for the signer to accept or reject (coding-rules §6).
"""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f as f_distribution

from naso.ingest import (
    BOTH,
    F_ONLY,
    MJ,
    M_ONLY,
    N_REPLICATES,
    NZ,
    PARENTAGE_CLASSES,
    PJ,
    PN,
    REMOTE,
    T_CRIT_95_DF99,
    UL,
    ZR,
    IngestError,
    JackknifeEstimate,
    classify_frame,
    jackknife_se,
    jewish_self_identification_flags,
    replicate_columns,
    screener_bgn_mask,
    validate_weights,
    weighted_share,
    weighted_total,
)
from naso.replication import RULES_PATH, Frames, rules_signed

_ROOT = Path(__file__).resolve().parents[2]
TABLES_DIR = _ROOT / "findings" / "tables"

POST_REGISTRATION_PREAMBLE = (
    "POST-REGISTRATION DESCRIPTIVE ANALYSIS: rules and audit amendments "
    "documented in docs/descriptive-analysis-addendum.md; not a prospective "
    "preregistration and not a causal analysis."
)

WEIGHTED_N_NOTE = (
    "Percentages are weighted. n values are unweighted counts; where shown "
    "as n/base, they are positive cases/valid bases and need not reproduce "
    "the displayed weighted percentage."
)

SUPPRESS_N = 30  # coding-rules §4.1: unweighted n < 30 -> suppress
FLAG_N = 100  # coding-rules §4.1: 30 <= n < 100 -> flag

OK = "ok"
FLAG = "flag"
SUPPRESSED = "suppressed"
COMPLEMENT = "suppressed-complement"

FLAG_TEXT = "interpret with caution — small unweighted base"
CONSTITUENT_FLAG_TEXT = (
    "interpret with caution — small constituent positive count"
)

UNSIGNED_ESTIMATES_BANNER = (
    "=" * 72
    + "\n!!  CODING-RULES UNSIGNED — ESTIMATES NONCITABLE; STDOUT ONLY,"
    + " NO FILES  !!\n"
    + "=" * 72
)

COHORTS: tuple[tuple[int, str], ...] = (
    (1, "18-29"),
    (2, "30-49"),
    (3, "50-64"),
    (4, "65+"),
)

CHRISTIAN_LINKED_RELIGMOD = frozenset({1, 2, 3, 4, 13, 14, 15, 22, 97})


class CitabilityError(RuntimeError):
    """A citable-output path was reached while coding-rules is unsigned."""


def rules_version(path: Path | str = RULES_PATH) -> str:
    """The coding-rules version string (e.g. "0.1-draft"), or "unknown"."""
    doc = Path(path)
    if not doc.exists():
        return "unknown"
    match = re.search(r"\*\*Version:\*\*\s*([^\s*]+)", doc.read_text())
    return match.group(1) if match else "unknown"


# ---------------------------------------------------------------------------
# Cells, suppression, tables
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Bounds:
    """A pre-registered bound pair (coding-rules §2.3 sensitivity ii),
    reported as a range, never as a CI."""

    low: float
    high: float
    n_unweighted: int
    basis: str


@dataclass(frozen=True)
class SurveyFTest:
    """One design-based Wald F test from the supplied replicate weights."""

    statistic: float
    numerator_df: int
    denominator_df: int
    p_value: float
    n_unweighted: int
    n_replicates: int


@dataclass(frozen=True)
class Cell:
    """One reportable table cell.

    `n_suppress` is the unweighted n that governs §4.1 suppression: for a
    share it is the NUMERATOR count (the thin patrilineal-by-cohort cell
    itself); the estimate's own n_unweighted stays the reporting base
    (documented as an implementation note in coding-rules §4.1).
    `value` is None only for cells whose base is empty or that were
    suppressed after the §4.2 ladder without computing a weighted value.
    `pool_label` is non-empty iff the cell is a §4.2 pooled cell; it names
    the pooled span (e.g. "50-64 + 65+") and the cell's value/CI/n are
    those of the pooled cell, not the original granularity.
    """

    value: JackknifeEstimate | Bounds | SurveyFTest | None
    unit: str  # "%", "pp", "M", or "F"
    n_suppress: int
    status: str
    note: str = ""
    pool_label: str = ""
    n_display: int | None = None

    @property
    def hidden(self) -> bool:
        """True iff the cell's ORIGINAL-granularity value is unpublished
        (suppressed outright, or replaced by a §4.2 pooled value)."""
        return self.status in (SUPPRESSED, COMPLEMENT) or bool(
            self.pool_label
        )


def suppression_status(n_unweighted: int) -> str:
    """Mechanical §4.1 thresholds: <30 suppress, 30-99 flag, >=100 ok."""
    if n_unweighted < SUPPRESS_N:
        return SUPPRESSED
    if n_unweighted < FLAG_N:
        return FLAG
    return OK


def make_cell(
    value: JackknifeEstimate | Bounds | SurveyFTest | None,
    unit: str,
    n_suppress: int,
    note: str = "",
    pool_label: str = "",
    n_display: int | None = None,
) -> Cell:
    return Cell(
        value, unit, n_suppress, suppression_status(n_suppress), note,
        pool_label, n_display,
    )


def apply_complement(cells: list[Cell]) -> list[Cell]:
    """Complement suppression for an EXHAUSTIVE group (§4.1/§4.2.5).

    The cells must expose additive components of a known margin. The usual
    case is a common-base share partition summing to 100%. A second case is
    positive counts/weighted numerators partitioned across exhaustive outer
    categories when their overall total is released elsewhere. In either
    case, a single hidden cell — suppressed, or pooled under §4.2 — is
    recoverable by subtraction. Mechanically: if exactly one cell is hidden,
    additionally suppress the smallest-n remaining cell (first such cell on
    ties, chosen before any weighted value is inspected). Cells across
    unrelated bases are not additive and must not be grouped here.
    """
    hidden = [c for c in cells if c.hidden]
    if len(hidden) != 1:
        return list(cells)
    others = [c for c in cells if not c.hidden]
    if not others:
        return list(cells)
    victim = min(others, key=lambda c: c.n_suppress)
    return [
        replace(c, status=COMPLEMENT) if c is victim else c for c in cells
    ]


@dataclass(frozen=True)
class Row:
    label: str
    cells: tuple[Cell, ...]


@dataclass(frozen=True)
class Table:
    table_id: str
    title: str
    columns: tuple[str, ...]
    rows: tuple[Row, ...]
    preamble: tuple[str, ...] = ()
    notes: tuple[str, ...] = ()
    #: §4.2 rule 4 analysis log: one line per pooling-ladder step, with
    #: the triggering unweighted n. Rendered with the table.
    pooling_log: tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# §4.2 pooling ladder for thin patrilineal x cohort cells
# ---------------------------------------------------------------------------

#: Classes eligible for the §4.2 ladder ("patrilineal x AGE4CAT cells,
#: especially PN x cohort and ZR x cohort"). MJ is EXCLUDED by §4.2 rule 3
#: and UL/NZ are not lineage-side classes; all three keep plain §4.1.
POOLABLE_CLASSES = (PJ, PN, ZR)

#: §4.2 rule 1: adjacent cohorts only — 18-29 with 30-49; 50-64 with 65+.
_ADJACENT_POOLS: dict[int, tuple[int, ...]] = {
    1: (1, 2), 2: (1, 2), 3: (3, 4), 4: (3, 4),
}

_COHORT_LABELS = dict(COHORTS)

ALL_ADULTS = "All adults"


@dataclass(frozen=True)
class LadderRung:
    """One §4.2 pooling target: which classes and cohorts pool together.

    `cohort_codes` is None for the all-adults base (the table's
    "All adults" row base, including AGE4CAT no-answer respondents —
    §4.2.1's "collapses to a single 'all adults' row").
    """

    label: str
    classes: tuple[str, ...]
    cohort_codes: tuple[int, ...] | None


def pooling_ladder(
    cls: str, cohort_code: int | None
) -> tuple[LadderRung, ...]:
    """The pre-registered §4.2 pooling sequence for one thin cell.

    In order: (1) adjacent cohorts only (18-29 + 30-49; 50-64 + 65+);
    (1, second stage) collapse to the all-adults row; (2) identification
    pooling within lineage, PJ + PN -> "P (all patrilineal-descent)";
    then P + ZR ("non-matrilineal zera Yisrael") as a labeled last
    resort. `cohort_code` is None for a cell already on the all-adults
    row (cohort rungs are then vacuous and skipped). §4.2 rule 3: MJ is
    rejected outright and appears in no rung — the matrilineal/
    patrilineal boundary is never pooled across.
    """
    if cls not in POOLABLE_CLASSES:
        raise ValueError(
            f"§4.2 pooling is defined only for {POOLABLE_CLASSES}; got "
            f"{cls!r} (MJ must never cross the matrilineal/patrilineal "
            "boundary — §4.2 rule 3; UL/NZ keep plain §4.1 suppression)"
        )
    rungs: list[LadderRung] = []
    if cohort_code is not None:
        codes = _ADJACENT_POOLS[cohort_code]
        rungs.append(
            LadderRung(
                " + ".join(_COHORT_LABELS[c] for c in codes),
                (cls,),
                codes,
            )
        )
        rungs.append(LadderRung("all adults", (cls,), None))
    if cls in (PJ, PN):
        rungs.append(
            LadderRung(
                "PJ + PN (P, all patrilineal-descent), all adults",
                (PJ, PN),
                None,
            )
        )
    rungs.append(
        LadderRung(
            "PJ + PN + ZR (non-matrilineal zera Yisrael), all adults — "
            "last resort",
            (PJ, PN, ZR),
            None,
        )
    )
    for rung in rungs:
        assert MJ not in rung.classes  # §4.2 rule 3, belt and braces
    return tuple(rungs)


@dataclass(frozen=True)
class PoolingDecision:
    """The §4.2 outcome for one (class, cohort) cell, decided BLIND to
    weighted values: `decide_pooling` sees only an unweighted-count
    callable, never a weight column.

    rung is None when no pooling was needed (cell passed at original
    granularity) AND when the full ladder was exhausted (suppressed=True
    distinguishes the two). `n_original` is the triggering cell n;
    `n_final` is the n at the accepted rung (== n_original if unpooled).
    """

    cell_class: str
    cohort_label: str
    n_original: int
    rung: LadderRung | None
    n_final: int
    suppressed: bool
    log: tuple[str, ...]


def decide_pooling(
    cls: str,
    cohort_code: int | None,
    cohort_label: str,
    count,
) -> PoolingDecision:
    """Walk the §4.2 ladder for one cell on UNWEIGHTED counts only.

    `count(classes, cohort_codes) -> int` must return the unweighted
    numerator n for the pooled cell; it is the ONLY view of the data this
    decision procedure gets (§4.2 rule 4: pooling is decided before
    weighted results for the affected cells exist). Every step is logged
    with its triggering n.
    """
    own_codes = None if cohort_code is None else (cohort_code,)
    n_original = int(count((cls,), own_codes))
    if n_original >= SUPPRESS_N:
        return PoolingDecision(
            cls, cohort_label, n_original, None, n_original, False, ()
        )
    log = [
        f"{cls} x {cohort_label}: n < {SUPPRESS_N} — "
        "§4.2 pooling ladder engaged"
    ]
    for rung in pooling_ladder(cls, cohort_code):
        n = int(count(rung.classes, rung.cohort_codes))
        if n >= SUPPRESS_N:
            log.append(
                f"  pooled to '{rung.label}': n={n} >= {SUPPRESS_N} — "
                "report pooled"
            )
            return PoolingDecision(
                cls, cohort_label, n_original, rung, n, False, tuple(log)
            )
        log.append(f"  '{rung.label}': n < {SUPPRESS_N} — continue")
    log.append(
        f"  ladder exhausted — suppress (original n < {SUPPRESS_N})"
    )
    return PoolingDecision(
        cls, cohort_label, n_original, None, n_original, True, tuple(log)
    )


# ---------------------------------------------------------------------------
# Table (a): lineage composition by AGE4CAT cohort (Extended, EXTWEIGHT)
# ---------------------------------------------------------------------------


def _share_cell(
    df: pd.DataFrame,
    numer: pd.Series,
    denom: pd.Series,
    weight: str,
    n_replicates: int,
) -> Cell:
    n_numer = int(numer.sum())
    if int(denom.sum()) == 0:
        return make_cell(None, "%", 0)
    est = weighted_share(
        df, numer, weight, denom, n_replicates=n_replicates
    ).scaled(100)
    return make_cell(est, "%", n_numer)


def _mean_cell(
    df: pd.DataFrame,
    value_col: str,
    denom: pd.Series,
    weight: str,
    n_replicates: int,
    invalid_values: tuple[int, ...] = (),
    note: str = "",
) -> Cell:
    """Weighted mean for a numeric item, with the same JK CI cell shape."""
    validate_weights(df, weight, n_replicates)
    valid = denom & df[value_col].notna()
    if invalid_values:
        valid &= ~df[value_col].isin(invalid_values)
    n_valid = int(valid.sum())
    if n_valid == 0:
        return make_cell(None, "", 0, note=note)

    values = df[value_col].astype(float)

    def mean(col: str) -> float:
        denom_w = float(df.loc[valid, col].sum())
        if denom_w == 0:
            raise IngestError(f"zero weighted denominator for {col}")
        return float((values.loc[valid] * df.loc[valid, col]).sum()) / denom_w

    point = mean(weight)
    reps = [mean(c) for c in replicate_columns(weight, n_replicates)]
    se = jackknife_se(point, reps)
    est = JackknifeEstimate(
        point=point,
        se=se,
        ci_low=point - T_CRIT_95_DF99 * se,
        ci_high=point + T_CRIT_95_DF99 * se,
        n_unweighted=n_valid,
        n_replicates=n_replicates,
    )
    return make_cell(est, "", n_valid, note=note)


def composition_by_cohort(
    ext: pd.DataFrame,
    base: str = "extended",
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Weighted lineage-class shares per AGE4CAT cohort (coding-rules §1).

    base="extended": all extended respondents (net-Jewish + background +
    affinity adults); classes MJ (with MJ-I/MJ-N sub-split), PJ, PN, ZR,
    UL, NZ. base="net_jewish": JEWISHCAT in {1, 2} only; PN and MJ-N are
    excluded by construction (both require JEWISHCAT in {3, 4}), so the
    columns are MJ, PJ, ZR, UL, NZ.
    """
    classes = classify_frame(ext)
    lineage = classes["lineage_class"]
    subflag = classes["mj_subflag"]

    if base == "extended":
        base_mask = pd.Series(True, index=ext.index)
        base_note = (
            "Base: all extended-survey respondents (net-Jewish, "
            "Jewish-background and Jewish-affinity adults), EXTWEIGHT."
        )
        table_id = "composition-by-cohort"
    elif base == "net_jewish":
        base_mask = ext["JEWISHCAT"].isin([1, 2])
        base_note = (
            "Base: net-Jewish adults (JEWISHCAT in {1, 2}), EXTWEIGHT. "
            "PN and MJ-N require JEWISHCAT in {3, 4} (coding-rules §1.2) "
            "and are structurally absent from this base; see the "
            "companion all-extended-respondents table."
        )
        table_id = "composition-by-cohort-net-jewish"
    else:
        raise ValueError(f"unknown base {base!r}")

    main_classes = (MJ, PJ, PN, ZR, UL, NZ) if base == "extended" else (
        MJ, PJ, ZR, UL, NZ
    )

    age = ext["AGE4CAT"]

    def cohort_mask(codes: tuple[int, ...] | None) -> pd.Series:
        if codes is None:
            return base_mask
        return base_mask & age.isin(codes)

    row_specs: list[tuple[str, int | None]] = [(ALL_ADULTS, None)] + [
        (label, code) for code, label in COHORTS
    ]

    # --- Phase 1 (§4.2 rule 4): ALL pooling decisions, on unweighted n
    # only. `count` never touches a weight column; no weighted value for
    # any affected cell exists until every decision below is final.
    def count(classes: tuple[str, ...], codes: tuple[int, ...] | None) -> int:
        return int((lineage.isin(classes) & cohort_mask(codes)).sum())

    decisions: dict[tuple[str, int | None], PoolingDecision] = {}
    pooling_log: list[str] = []
    for label, code in row_specs:
        for cls in main_classes:
            if cls not in POOLABLE_CLASSES:
                continue
            decision = decide_pooling(cls, code, label, count)
            decisions[(cls, code)] = decision
            pooling_log.extend(decision.log)

    # --- Phase 2: weighted estimates (first EXTWEIGHT access).
    def class_cell(cls: str, code: int | None, denom: pd.Series) -> Cell:
        decision = decisions.get((cls, code))
        if decision is not None and decision.suppressed:
            # Ladder exhausted: suppress WITHOUT computing the weighted
            # value (§4.1: not even intermediate artifacts may carry it).
            return make_cell(
                None, "%", decision.n_original,
                note="§4.2 pooling ladder exhausted",
            )
        if decision is not None and decision.rung is not None:
            rung = decision.rung
            pooled_denom = cohort_mask(rung.cohort_codes)
            pooled = _share_cell(
                ext, pooled_denom & lineage.isin(rung.classes),
                pooled_denom, "EXTWEIGHT", n_replicates,
            )
            return replace(pooled, pool_label=rung.label)
        return _share_cell(
            ext, denom & lineage.eq(cls), denom, "EXTWEIGHT", n_replicates
        )

    def build_row(label: str, code: int | None) -> Row:
        denom = cohort_mask(None if code is None else (code,))
        main = apply_complement(
            [class_cell(cls, code, denom) for cls in main_classes]
        )
        by_class = dict(zip(main_classes, main, strict=True))
        cells: list[Cell] = []
        for cls in main_classes:
            cells.append(by_class[cls])
            if cls == MJ and base == "extended":
                pair = apply_complement(
                    [
                        _share_cell(
                            ext, denom & subflag.eq(flag), denom,
                            "EXTWEIGHT", n_replicates,
                        )
                        for flag in ("MJ-I", "MJ-N")
                    ]
                )
                cells.extend(pair)
        return Row(label, tuple(cells))

    columns: list[str] = []
    for cls in main_classes:
        columns.append(cls)
        if cls == MJ and base == "extended":
            columns.extend(["MJ-I", "MJ-N"])

    rows = [build_row(label, code) for label, code in row_specs]

    return Table(
        table_id=table_id,
        title="Lineage composition by age cohort (Pew 2020 Extended)",
        columns=tuple(columns),
        rows=tuple(rows),
        notes=(
            base_note,
            "Classes per coding-rules §1.2 are REPORTED-lineage "
            "categories, not verified halachic status (§1.3b).",
            "MJ-I/MJ-N are the §1.3a identification sub-split of MJ and "
            "partition MJ, not the row base.",
            'AGE4CAT "No answer" respondents are included in the '
            '"All adults" row only.',
            "Shares within a row sum to 100% across the main classes; "
            "each cell shows weighted % [95% jackknife CI] "
            "(cell n / base n).",
            "Thin PJ/PN/ZR cells (n < 30) take the pre-registered §4.2 "
            "pooling ladder before suppressing; a pooled cell reports "
            "the pooled span's share of the pooled base (so it does not "
            "enter its row's 100% margin) and is labeled 'pooled'. "
            "Pooling was decided on unweighted n only, before any "
            "weighted value was computed (§4.2 rule 4); see the pooling "
            "log. MJ never pools across the matrilineal/patrilineal "
            "boundary (§4.2 rule 3); UL/NZ keep plain §4.1 suppression.",
        ),
        pooling_log=tuple(pooling_log),
    )


# ---------------------------------------------------------------------------
# Post-registration descriptive addendum: reported parent configuration
# ---------------------------------------------------------------------------


def parentage_population(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
    scale: float = 1e-6,
) -> Table:
    """Reported parent configuration, kept separate from identification.

    This table fixes the central comparability problem in the original draft:
    mother-only reports no longer share a category with both-parent reports
    when compared with father-only reports.
    """
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    all_adults = pd.Series(True, index=ext.index)
    unit = "M" if scale == 1e-6 else ""

    rows: list[Row] = []
    for label in PARENTAGE_CLASSES:
        mask = parentage.eq(label)
        total = weighted_total(
            ext, mask, "EXTWEIGHT", n_replicates=n_replicates
        ).scaled(scale)
        rows.append(
            Row(
                label,
                (
                    make_cell(total, unit, int(mask.sum())),
                    _share_cell(
                        ext, mask, all_adults, "EXTWEIGHT", n_replicates
                    ),
                    _share_cell(
                        ext,
                        mask & self_identifies,
                        mask,
                        "EXTWEIGHT",
                        n_replicates,
                    ),
                    _share_cell(
                        ext,
                        mask & net_jewish,
                        mask,
                        "EXTWEIGHT",
                        n_replicates,
                    ),
                ),
            )
        )

    # The configuration shares partition the Extended universe. If exactly
    # one is hidden, suppress the smallest remaining share as its complement
    # so the hidden value cannot be recovered from the 100% margin.
    original_shares = [row.cells[1] for row in rows]
    protected_shares = apply_complement(original_shares)

    # Both identity outcomes partition their respective positive totals over
    # the exhaustive parentage rows. Protect a lone hidden positive cell under
    # the signed complementary-suppression rule.
    original_self_identification = [row.cells[2] for row in rows]
    protected_self_identification = apply_complement(
        original_self_identification
    )
    original_net_jewish = [row.cells[3] for row in rows]
    protected_net_jewish = apply_complement(original_net_jewish)
    rows = [
        Row(
            row.label,
            (
                replace(row.cells[0], status=COMPLEMENT)
                if (
                    protected_shares[i].status == COMPLEMENT
                    and original_shares[i].status != COMPLEMENT
                )
                else row.cells[0],
                protected_shares[i],
                protected_self_identification[i],
                protected_net_jewish[i],
            ),
        )
        for i, row in enumerate(rows)
    ]

    return Table(
        table_id="parentage-population",
        title=(
            "Reported parent configuration, affirmative Jewish self-"
            "identification, and Pew net-Jewish classification"
        ),
        columns=(
            "weighted population",
            "share of Extended universe",
            "any current Jewish self-identification",
            "inside Pew net-Jewish categories",
        ),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Parent-configuration rules are in "
            "docs/descriptive-analysis-addendum.md §1 and use JPARENTS "
            "without embedding current identification.",
            "The Extended universe includes net-Jewish, Jewish-background, "
            "and Jewish-affinity adults; population totals inherit that "
            "survey frame.",
            "'Both parents' is Pew's reported category and can include one "
            "biological parent plus one step/adoptive parent volunteered "
            "as Jewish; it is not verified biological parentage.",
            "'Remote family connection' can include grandparents, other "
            "ancestors, or relatives; it is not a direct-descent count.",
            "Any current Jewish self-identification is reconstructed from "
            "Pew's released final variables as documented in addendum v0.2; "
            "it includes Jewish-plus-other-religion backcodes and all "
            "Jewish-affinity respondents. Pew net-Jewish classification is "
            "JEWISHCAT in {1, 2}; it is a population boundary, not a synonym "
            "for any Jewish self-identification.",
            "Positive counts for each identity outcome form an exhaustive "
            "parent-configuration partition. Under the signed rule, a lone "
            "hidden count takes the smallest remaining cell as a "
            "complementary suppression.",
        ),
    )


def father_only_share_exactly_one_by_age(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Father-only share among exactly-one-reported-Jewish-parent adults."""
    parentage = classify_frame(ext)["parentage_class"]
    age = ext["AGE4CAT"]
    row_specs: list[tuple[str, int | None]] = [(ALL_ADULTS, None)] + [
        (label, code) for code, label in COHORTS
    ]
    rows: list[Row] = []
    for label, code in row_specs:
        age_mask = (
            pd.Series(True, index=ext.index)
            if code is None
            else age.eq(code)
        )
        denominator = age_mask & parentage.isin([M_ONLY, F_ONLY])
        numerator = denominator & parentage.eq(F_ONLY)
        rows.append(
            Row(
                label,
                (
                    _share_cell(
                        ext,
                        numerator,
                        denominator,
                        "EXTWEIGHT",
                        n_replicates,
                    ),
                ),
            )
        )
    return Table(
        table_id="father-only-share-exactly-one-parent",
        title=(
            "Father-only share among adults reporting exactly one Jewish "
            "parent"
        ),
        columns=("father only",),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "The denominator is JPARENTS in {1, 2}: mother only or father "
            "only. Both-parent reports are excluded so parent sex is not "
            "confounded with one versus two reported Jewish parents.",
            "AGE4CAT rows are cross-sectional age patterns, not cohort "
            "replacement or within-person change.",
            "AGE4CAT=999 (no answer) is included in All adults but omitted "
            "from the four named age rows.",
        ),
    )


def identification_by_parentage_and_age(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Any current Jewish self-identification by parentage and age."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    age = ext["AGE4CAT"]
    shown = (M_ONLY, F_ONLY, BOTH, REMOTE)
    row_specs: list[tuple[str, int | None]] = [(ALL_ADULTS, None)] + [
        (label, code) for code, label in COHORTS
    ]
    rows: list[Row] = []
    for label, code in row_specs:
        age_mask = (
            pd.Series(True, index=ext.index)
            if code is None
            else age.eq(code)
        )
        cells: list[Cell] = []
        for config in shown:
            denominator = age_mask & parentage.eq(config)
            cells.append(
                _share_cell(
                    ext,
                    denominator & identifies,
                    denominator,
                    "EXTWEIGHT",
                    n_replicates,
                )
            )
        rows.append(Row(label, tuple(cells)))
    return Table(
        table_id="identification-by-parentage-and-age",
        title=(
            "Any current Jewish self-identification by reported parent "
            "configuration and age"
        ),
        columns=shown,
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Any current Jewish self-identification is the category-assisted "
            "reconstruction in descriptive-analysis-addendum v0.2. Every "
            "percentage is within the named parent-configuration and age "
            "denominator.",
            "Thin results are suppressed rather than pooled across parent "
            "configurations.",
            "AGE4CAT rows are cross-sectional age patterns, not cohort "
            "replacement or within-person change.",
            "AGE4CAT=999 (no answer) is included in All adults but omitted "
            "from the four named age rows.",
        ),
    )


def net_jewish_by_parentage_and_age(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Inclusion in Pew's net-Jewish categories by parentage and age."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    age = ext["AGE4CAT"]
    shown = (M_ONLY, F_ONLY, BOTH, REMOTE)
    row_specs: list[tuple[str, int | None]] = [(ALL_ADULTS, None)] + [
        (label, code) for code, label in COHORTS
    ]
    rows: list[Row] = []
    for label, code in row_specs:
        age_mask = (
            pd.Series(True, index=ext.index)
            if code is None
            else age.eq(code)
        )
        cells: list[Cell] = []
        for config in shown:
            denominator = age_mask & parentage.eq(config)
            cells.append(
                _share_cell(
                    ext,
                    denominator & net_jewish,
                    denominator,
                    "EXTWEIGHT",
                    n_replicates,
                )
            )
        rows.append(Row(label, tuple(cells)))
    return Table(
        table_id="net-jewish-by-parentage-and-age",
        title=(
            "Inclusion in Pew's net-Jewish categories by reported parent "
            "configuration and age"
        ),
        columns=shown,
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Pew net-Jewish classification means JEWISHCAT in {1, 2}; "
            "it is reported separately from affirmative Jewish self-"
            "identification.",
            "Thin results are suppressed rather than pooled across parent "
            "configurations.",
            "AGE4CAT rows are cross-sectional age patterns, not cohort "
            "replacement or within-person change.",
            "AGE4CAT=999 (no answer) is included in All adults but omitted "
            "from the four named age rows.",
        ),
    )


def _binary_item_cell(
    ext: pd.DataFrame,
    base: pd.Series,
    valid: pd.Series,
    positive: pd.Series,
    n_replicates: int,
) -> Cell:
    denominator = base & valid
    return _share_cell(
        ext,
        denominator & positive,
        denominator,
        "EXTWEIGHT",
        n_replicates,
    )


def _share_difference_cell(
    ext: pd.DataFrame,
    first_numer: pd.Series,
    first_denom: pd.Series,
    second_numer: pd.Series,
    second_denom: pd.Series,
    n_replicates: int,
) -> Cell:
    """First-minus-second weighted share difference in percentage points."""
    validate_weights(ext, "EXTWEIGHT", n_replicates)
    if (first_numer & ~first_denom).any() or (
        second_numer & ~second_denom
    ).any():
        raise IngestError("contrast numerator falls outside its denominator")
    if int(first_denom.sum()) == 0 or int(second_denom.sum()) == 0:
        return make_cell(None, "pp", 0)

    first_positive_n = int(first_numer.sum())
    second_positive_n = int(second_numer.sum())
    constituent_note = (
        "constituent positive/base counts: first "
        f"{first_positive_n}/{int(first_denom.sum())}; second "
        f"{second_positive_n}/{int(second_denom.sum())}"
    )
    release_n = min(first_positive_n, second_positive_n)
    if release_n < SUPPRESS_N:
        return make_cell(
            None,
            "pp",
            release_n,
            note=(
                "at least one constituent positive cell is suppressed; "
                + constituent_note
            ),
        )

    def difference(weight: str) -> float:
        first_total = float(ext.loc[first_denom, weight].sum())
        second_total = float(ext.loc[second_denom, weight].sum())
        if first_total == 0 or second_total == 0:
            raise IngestError(f"zero weighted contrast denominator for {weight}")
        first_share = float(ext.loc[first_numer, weight].sum()) / first_total
        second_share = float(ext.loc[second_numer, weight].sum()) / second_total
        return (first_share - second_share) * 100

    point = difference("EXTWEIGHT")
    reps = [
        difference(column)
        for column in replicate_columns("EXTWEIGHT", n_replicates)
    ]
    se = jackknife_se(point, reps)
    estimate = JackknifeEstimate(
        point=point,
        se=se,
        ci_low=point - T_CRIT_95_DF99 * se,
        ci_high=point + T_CRIT_95_DF99 * se,
        n_unweighted=int(first_denom.sum() + second_denom.sum()),
        n_replicates=n_replicates,
    )
    return make_cell(estimate, "pp", release_n, note=constituent_note)


def father_minus_mother_contrasts(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Father-only minus mother-only descriptive risk differences."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    father_all = parentage.eq(F_ONLY)
    mother_all = parentage.eq(M_ONLY)
    father_self = father_all & self_identifies
    mother_self = mother_all & self_identifies
    father_net = father_all & net_jewish
    mother_net = mother_all & net_jewish

    def item_masks(
        base: pd.Series,
        valid: pd.Series,
        positive: pd.Series,
    ) -> tuple[pd.Series, pd.Series]:
        denominator = base & valid
        return denominator & positive, denominator

    father_belong = item_masks(
        father_net,
        ext["BELONG"].isin([1, 2, 3, 4]),
        ext["BELONG"].isin([1, 2]),
    )
    mother_belong = item_masks(
        mother_net,
        ext["BELONG"].isin([1, 2, 3, 4]),
        ext["BELONG"].isin([1, 2]),
    )
    father_future = item_masks(
        father_net,
        ext["FUTUREJS_A"].isin([1, 2, 3, 4]),
        ext["FUTUREJS_A"].isin([1, 2]),
    )
    mother_future = item_masks(
        mother_net,
        ext["FUTUREJS_A"].isin([1, 2, 3, 4]),
        ext["FUTUREJS_A"].isin([1, 2]),
    )
    exclusion_valid = (
        ext["PARTLESS_F"].isin([1, 2])
        & ext["PARTLESS_I"].isin([1, 2])
    )
    exclusion_positive = (
        ext["PARTLESS_F"].eq(1) | ext["PARTLESS_I"].eq(1)
    )
    father_exclusion = item_masks(
        father_net, exclusion_valid, exclusion_positive
    )
    mother_exclusion = item_masks(
        mother_net, exclusion_valid, exclusion_positive
    )

    cells = (
        _share_difference_cell(
            ext,
            father_self,
            father_all,
            mother_self,
            mother_all,
            n_replicates,
        ),
        _share_difference_cell(
            ext,
            father_net,
            father_all,
            mother_net,
            mother_all,
            n_replicates,
        ),
        _share_difference_cell(
            ext,
            *father_belong,
            *mother_belong,
            n_replicates,
        ),
        _share_difference_cell(
            ext,
            *father_future,
            *mother_future,
            n_replicates,
        ),
        _share_difference_cell(
            ext,
            *father_exclusion,
            *mother_exclusion,
            n_replicates,
        ),
    )
    constituent_counts_note = (
        "Constituent unweighted positive/base counts (father only; mother "
        "only): any current Jewish self-identification "
        f"{int(father_self.sum())}/{int(father_all.sum())}; "
        f"{int(mother_self.sum())}/{int(mother_all.sum())}; Pew net-Jewish "
        f"classification {int(father_net.sum())}/{int(father_all.sum())}; "
        f"{int(mother_net.sum())}/{int(mother_all.sum())}; belonging "
        f"{int(father_belong[0].sum())}/{int(father_belong[1].sum())}; "
        f"{int(mother_belong[0].sum())}/{int(mother_belong[1].sum())}; "
        "future continuity "
        f"{int(father_future[0].sum())}/{int(father_future[1].sum())}; "
        f"{int(mother_future[0].sum())}/{int(mother_future[1].sum())}; "
        "conditional exclusion "
        f"{int(father_exclusion[0].sum())}/{int(father_exclusion[1].sum())}; "
        f"{int(mother_exclusion[0].sum())}/{int(mother_exclusion[1].sum())}."
    )
    return Table(
        table_id="father-minus-mother-contrasts",
        title=(
            "Father-only minus mother-only descriptive contrasts"
        ),
        columns=(
            "any current Jewish self-identification",
            "inside Pew net-Jewish categories",
            "belonging: at least some",
            "importance that grandchildren be Jewish: at least somewhat",
            "either exclusion reason",
        ),
        rows=(Row("Father only minus mother only", cells),),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Values are percentage-point differences with 95% jackknife "
            "confidence intervals. Negative values mean the father-only "
            "estimate is lower.",
            "The two identity/classification denominators are all mother-"
            "only or father-only respondents. The other denominators are "
            "respondents inside Pew's net-Jewish categories with valid item "
            "responses.",
            "A contrast is suppressed if either constituent positive cell "
            "has unweighted n < 30. These are descriptive differences, not "
            "causal effects or multiplicity-adjusted tests.",
            constituent_counts_note,
        ),
    )


def attachment_exclusion_by_parentage(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Attachment and conditional exclusion among net-Jewish respondents."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    shown = (M_ONLY, F_ONLY, BOTH)
    rows: list[Row] = []
    for config in shown:
        base = net_jewish & parentage.eq(config)
        belong_valid = ext["BELONG"].isin([1, 2, 3, 4])
        future_valid = ext["FUTUREJS_A"].isin([1, 2, 3, 4])
        exclusion_valid = (
            ext["PARTLESS_F"].isin([1, 2])
            & ext["PARTLESS_I"].isin([1, 2])
        )
        exclusion_positive = (
            ext["PARTLESS_F"].eq(1) | ext["PARTLESS_I"].eq(1)
        )
        rows.append(
            Row(
                config,
                (
                    _binary_item_cell(
                        ext,
                        base,
                        belong_valid,
                        ext["BELONG"].isin([1, 2]),
                        n_replicates,
                    ),
                    _binary_item_cell(
                        ext,
                        base,
                        future_valid,
                        ext["FUTUREJS_A"].isin([1, 2]),
                        n_replicates,
                    ),
                    _binary_item_cell(
                        ext,
                        base,
                        exclusion_valid,
                        exclusion_positive,
                        n_replicates,
                    ),
                ),
            )
        )
    return Table(
        table_id="attachment-exclusion-by-parentage",
        title=(
            "Connection and conditional exclusion among respondents inside "
            "Pew's net-Jewish categories"
        ),
        columns=(
            "belonging: at least some",
            "importance that grandchildren be Jewish: at least somewhat",
            "either exclusion reason",
        ),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Base: respondents inside Pew's net-Jewish categories "
            "(JEWISHCAT in {1, 2}) in each reported parent-configuration "
            "row. This is not the same as any current Jewish self-"
            "identification.",
            "The exclusion item is conditional on valid answers to both "
            "PARTLESS_F and PARTLESS_I in the battery asking why the "
            "respondent does not attend services more often. It is not a "
            "population-wide discrimination estimate.",
            "Item-specific missing/refused/undesignated values are excluded "
            "from that item's denominator.",
        ),
    )


def participation_by_parentage(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Secondary participation outcomes among net-Jewish respondents."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    shown = (M_ONLY, F_ONLY, BOTH)
    rows: list[Row] = []
    for config in shown:
        base = net_jewish & parentage.eq(config)
        rows.append(
            Row(
                config,
                (
                    _binary_item_cell(
                        ext,
                        base,
                        ext["ATTEND1"].isin([1, 2, 3, 4, 5, 6]),
                        ext["ATTEND1"].isin([1, 2, 3, 4]),
                        n_replicates,
                    ),
                    _binary_item_cell(
                        ext,
                        base,
                        ext["MEMSYN1"].isin([1, 2]),
                        ext["MEMSYN1"].eq(1),
                        n_replicates,
                    ),
                    _binary_item_cell(
                        ext,
                        base,
                        ext["RITUAL"].isin([1, 2]),
                        ext["RITUAL"].eq(1),
                        n_replicates,
                    ),
                ),
            )
        )
    return Table(
        table_id="participation-by-parentage",
        title=(
            "Selected participation measures among respondents inside "
            "Pew's net-Jewish categories"
        ),
        columns=(
            "services at least a few times yearly",
            "household congregation member",
            "Jewish life-cycle ritual in prior year",
        ),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Base: respondents inside Pew's net-Jewish categories "
            "(JEWISHCAT in {1, 2}) in each reported parent-configuration "
            "row. This is not the same as any current Jewish self-"
            "identification.",
            "These are secondary post-registration descriptive outcomes. "
            "They are not a scale and are not interpreted causally.",
            "Item-specific missing/refused values are excluded from that "
            "item's denominator.",
        ),
    )


# ---------------------------------------------------------------------------
# Post-registration identity decomposition and age standardization
# ---------------------------------------------------------------------------


def father_only_identity_decomposition(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
    scale: float = 1e-6,
) -> Table:
    """Decompose father-only adults by self-ID and Pew's net boundary."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    father_only = parentage.eq(F_ONLY)
    unit = "M" if scale == 1e-6 else ""

    partition = (
        ("Inside Pew net-Jewish categories", father_only & net_jewish),
        (
            "Outside net-Jewish categories but meets affirmative "
            "reconstruction",
            father_only & ~net_jewish & self_identifies,
        ),
        (
            "Outside both the net-Jewish boundary and affirmative current "
            "self-identification",
            father_only & ~net_jewish & ~self_identifies,
        ),
    )

    total_estimate = weighted_total(
        ext, father_only, "EXTWEIGHT", n_replicates=n_replicates
    ).scaled(scale)
    rows: list[Row] = [
        Row(
            "All father-only respondents",
            (
                make_cell(total_estimate, unit, int(father_only.sum())),
                _share_cell(
                    ext,
                    father_only,
                    father_only,
                    "EXTWEIGHT",
                    n_replicates,
                ),
            ),
        )
    ]
    outside_net = father_only & ~net_jewish
    outside_total = weighted_total(
        ext, outside_net, "EXTWEIGHT", n_replicates=n_replicates
    ).scaled(scale)
    rows.append(
        Row(
            "Outside Pew net-Jewish categories (subtotal)",
            (
                make_cell(outside_total, unit, int(outside_net.sum())),
                _share_cell(
                    ext,
                    outside_net,
                    father_only,
                    "EXTWEIGHT",
                    n_replicates,
                ),
            ),
        )
    )
    for label, mask in partition:
        total = weighted_total(
            ext, mask, "EXTWEIGHT", n_replicates=n_replicates
        ).scaled(scale)
        rows.append(
            Row(
                label,
                (
                    make_cell(total, unit, int(mask.sum())),
                    _share_cell(
                        ext,
                        mask,
                        father_only,
                        "EXTWEIGHT",
                        n_replicates,
                    ),
                ),
            )
        )

    protected = apply_complement([row.cells[1] for row in rows[2:]])
    rows = [
        rows[0],
        rows[1],
        *[
            Row(
                row.label,
                (
                    replace(row.cells[0], status=COMPLEMENT)
                    if protected[i].status == COMPLEMENT
                    else row.cells[0],
                    protected[i],
                ),
            )
            for i, row in enumerate(rows[2:])
        ],
    ]

    return Table(
        table_id="father-only-identity-decomposition",
        title=(
            "Father-only adults across affirmative self-identification and "
            "Pew's net-Jewish boundary"
        ),
        columns=("weighted population", "share of father-only group"),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "The subtotal is the complement of the inside-net row. The "
            "three substantive partition rows (inside net and the two "
            "components beneath the outside-net subtotal) partition all "
            "father-only "
            "respondents. The first of those rows is inside JEWISHCAT {1,2}; "
            "the second is outside that boundary but meets the released-"
            "variable affirmative reconstruction; the third has no "
            "affirmative current Jewish self-identification under that "
            "reconstruction.",
            "The last row is broader than the screener BG-N definition: "
            "BG-N additionally requires an explicit aside-from-religion no "
            "and Jewish upbringing or parentage. It therefore need not equal "
            "the conditional BG-N apportionment exactly.",
        ),
    )


def father_only_current_religion(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
    scale: float = 1e-6,
) -> Table:
    """Current-religion composition of the father-only headline cell.

    Version-0.4 referee-response analysis. The two branches exhaust
    father-only respondents who are outside Pew's net-Jewish categories but
    meet the released-variable affirmative reconstruction. Finer route and
    religion-family splits fail the signed release rule.
    """
    classified = classify_frame(ext)
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    base = (
        classified["parentage_class"].eq(F_ONLY)
        & ~classified["ident_j"]
        & self_identifies
    )
    christian = base & ext["RELIGMOD"].isin(CHRISTIAN_LINKED_RELIGMOD)
    other = base & ~ext["RELIGMOD"].isin(CHRISTIAN_LINKED_RELIGMOD)
    if not (christian | other).equals(base) or (christian & other).any():
        raise IngestError("current-religion branches do not partition base")

    unit = "M" if scale == 1e-6 else ""
    row_specs = (
        ("Explicitly Christian-linked present-religion code", christian),
        (
            "All other present-religion codes (exhaustive residual)",
            other,
        ),
    )
    rows = []
    for label, mask in row_specs:
        rows.append(
            Row(
                label,
                (
                    make_cell(
                        weighted_total(
                            ext,
                            mask,
                            "EXTWEIGHT",
                            n_replicates=n_replicates,
                        ).scaled(scale),
                        unit,
                        int(mask.sum()),
                    ),
                    _share_cell(
                        ext,
                        mask,
                        base,
                        "EXTWEIGHT",
                        n_replicates,
                    ),
                ),
            )
        )

    protected = apply_complement([row.cells[1] for row in rows])
    rows = [
        Row(
            row.label,
            (
                replace(row.cells[0], status=COMPLEMENT)
                if protected[i].status == COMPLEMENT
                else row.cells[0],
                protected[i],
            ),
        )
        for i, row in enumerate(rows)
    ]
    return Table(
        table_id="father-only-current-religion",
        title=(
            "Present-religion composition of father-only respondents "
            "outside the net-Jewish boundary who meet the affirmative rule"
        ),
        columns=("weighted population", "share of headline cell"),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Base: JPARENTS=2 respondents outside JEWISHCAT {1,2} who "
            "meet the released-variable affirmative reconstruction.",
            "Christian-linked RELIGMOD codes are 1, 2, 3, 4, 13, 14, 15, "
            "22, and 97, following the public-use codebook labels. The "
            "second row is their exhaustive complement, not a homogeneous "
            "religion category; its possible code domain spans non-Christian, "
            "no-religion, and unascertained values.",
            "Finer backcode/aside, religion-family, and analogous mother-only "
            "splits are not released because the signed suppression and "
            "complement rules withhold their thin branches.",
        ),
    )


def _age_standardized_pair(
    ext: pd.DataFrame,
    outcome: pd.Series,
    n_replicates: int,
) -> tuple[
    JackknifeEstimate,
    JackknifeEstimate,
    JackknifeEstimate,
    tuple[int, int],
    tuple[int, ...],
]:
    """Saturated direct-standardized mother/father identity estimates.

    Within each replicate, calculate all eight parentage-by-age outcome
    rates, then average each parentage group's four rates over the replicate's
    pooled age distribution.  This is algebraically equivalent to margins
    from a fully interacted ``father * AGE4CAT`` weighted LPM but avoids
    imposing the additive model's common father-only risk difference.
    """
    validate_weights(ext, "EXTWEIGHT", n_replicates)
    parentage = classify_frame(ext)["parentage_class"]
    age = ext["AGE4CAT"]
    base = parentage.isin([M_ONLY, F_ONLY]) & age.isin([1, 2, 3, 4])
    if int(base.sum()) == 0:
        raise IngestError("age standardization has an empty analytic base")

    group = parentage.loc[base]
    age_values = age.loc[base].astype(int)
    y = outcome.loc[base].astype(float)

    def one(weight: str) -> np.ndarray:
        weights = ext.loc[base, weight].astype(float)
        if not np.isfinite(weights).all() or float(weights.sum()) <= 0:
            raise IngestError(f"invalid weights for age standardization: {weight}")
        age_distribution = np.array(
            [
                float(weights.loc[age_values.eq(code)].sum())
                / float(weights.sum())
                for code in (1, 2, 3, 4)
            ]
        )
        predictions: list[float] = []
        for parent_label in (M_ONLY, F_ONLY):
            rates: list[float] = []
            for code in (1, 2, 3, 4):
                cell = group.eq(parent_label) & age_values.eq(code)
                denominator = float(weights.loc[cell].sum())
                if denominator <= 0:
                    raise IngestError(
                        "age standardization has an empty weighted "
                        f"{parent_label} x AGE4CAT={code} cell for {weight}"
                    )
                rates.append(
                    float((weights.loc[cell] * y.loc[cell]).sum())
                    / denominator
                )
            predictions.append(float(age_distribution @ np.asarray(rates)))
        mother_prediction, father_prediction = predictions
        return np.array(
            [
                mother_prediction,
                father_prediction,
                father_prediction - mother_prediction,
            ]
        )

    point = one("EXTWEIGHT")
    replicates = np.stack(
        [one(column) for column in replicate_columns("EXTWEIGHT", n_replicates)]
    )
    group_bases = (
        int((base & parentage.eq(M_ONLY)).sum()),
        int((base & parentage.eq(F_ONLY)).sum()),
        int(base.sum()),
    )
    estimates: list[JackknifeEstimate] = []
    for index, n_unweighted in enumerate(group_bases):
        se = jackknife_se(point[index], replicates[:, index].tolist())
        estimates.append(
            JackknifeEstimate(
                point=float(point[index]),
                se=se,
                ci_low=float(point[index] - T_CRIT_95_DF99 * se),
                ci_high=float(point[index] + T_CRIT_95_DF99 * se),
                n_unweighted=n_unweighted,
                n_replicates=n_replicates,
            )
        )
    positive_counts = (
        int((base & parentage.eq(M_ONLY) & outcome).sum()),
        int((base & parentage.eq(F_ONLY) & outcome).sum()),
    )
    constituent_positive_counts = tuple(
        int((base & parentage.eq(parent) & age.eq(code) & outcome).sum())
        for parent in (M_ONLY, F_ONLY)
        for code in (1, 2, 3, 4)
    )
    return (*estimates, positive_counts, constituent_positive_counts)


def age_specific_identity_contrasts(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Father-only minus mother-only contrasts within each AGE4CAT band."""
    classified = classify_frame(ext)
    parentage = classified["parentage_class"]
    net_jewish = classified["ident_j"]
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    row_specs = (
        ("Any current Jewish self-identification", self_identifies),
        ("Inside Pew net-Jewish categories", net_jewish),
    )
    rows: list[Row] = []
    count_notes: list[str] = []
    for code, age_label in COHORTS:
        father = parentage.eq(F_ONLY) & ext["AGE4CAT"].eq(code)
        mother = parentage.eq(M_ONLY) & ext["AGE4CAT"].eq(code)
        cells: list[Cell] = []
        row_counts: list[str] = []
        for label, outcome in row_specs:
            father_positive = father & outcome
            mother_positive = mother & outcome
            cell = _share_difference_cell(
                ext,
                father_positive,
                father,
                mother_positive,
                mother,
                n_replicates,
            )
            cells.append(cell)
            if cell.hidden:
                row_counts.append(f"{label}: counts withheld")
            else:
                row_counts.append(
                    f"{label}: father {int(father_positive.sum())}/"
                    f"{int(father.sum())}, mother "
                    f"{int(mother_positive.sum())}/{int(mother.sum())}"
                )
        rows.append(Row(age_label, tuple(cells)))
        count_notes.append(f"{age_label} — " + "; ".join(row_counts))
    return Table(
        table_id="age-specific-identity-contrasts",
        title=(
            "Age-specific father-only minus mother-only identity contrasts"
        ),
        columns=tuple(label for label, _ in row_specs),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Values are percentage-point differences with paired 95% "
            "jackknife confidence intervals using 99 design degrees of "
            "freedom. Negative values mean the father-only estimate is "
            "lower.",
            "These age-specific contrasts were added after the age-pattern "
            "values had been inspected. They are exploratory, descriptive, "
            "and do not identify age, cohort, or causal effects.",
            "Constituent unweighted positive/base counts: "
            + " | ".join(count_notes)
            + ".",
        ),
    )


def _age_interaction_test(
    ext: pd.DataFrame,
    outcome: pd.Series,
    n_replicates: int,
) -> tuple[SurveyFTest, int, tuple[int, ...]]:
    """Design-based Wald test of three father-by-AGE4CAT coefficients."""
    validate_weights(ext, "EXTWEIGHT", n_replicates)
    parentage = classify_frame(ext)["parentage_class"]
    age = ext["AGE4CAT"]
    base = parentage.isin([M_ONLY, F_ONLY]) & age.isin([1, 2, 3, 4])
    father = parentage.eq(F_ONLY)
    age_values = age.loc[base].astype(int).to_numpy()
    father_values = father.loc[base].astype(float).to_numpy()
    age_indicators = np.column_stack(
        [(age_values == code).astype(float) for code in (2, 3, 4)]
    )
    design = np.column_stack(
        (
            np.ones(int(base.sum())),
            father_values,
            age_indicators,
            father_values[:, None] * age_indicators,
        )
    )
    rank = int(np.linalg.matrix_rank(design))
    if rank != design.shape[1]:
        raise IngestError("age-interaction design matrix is rank deficient")
    denominator_df = (n_replicates - 1) - (rank - 1)
    if denominator_df <= 0:
        raise IngestError(
            "age-interaction test has no residual design degrees of freedom: "
            f"{n_replicates - 1} design df minus {rank - 1} "
            "non-intercept model df"
        )
    y = outcome.loc[base].astype(float).to_numpy()

    def coefficients(weight: str) -> np.ndarray:
        weights = ext.loc[base, weight].astype(float).to_numpy()
        if not np.isfinite(weights).all() or float(weights.sum()) <= 0:
            raise IngestError(f"invalid weights for age interaction: {weight}")
        root = np.sqrt(weights)
        return np.linalg.lstsq(
            design * root[:, None], y * root, rcond=None
        )[0]

    point = coefficients("EXTWEIGHT")
    replicates = np.stack(
        [
            coefficients(column)
            for column in replicate_columns("EXTWEIGHT", n_replicates)
        ]
    )
    centered = replicates - replicates.mean(axis=0)
    covariance = ((n_replicates - 1) / n_replicates) * (
        centered.T @ centered
    )
    interaction = point[-3:]
    interaction_covariance = covariance[-3:, -3:]
    if np.linalg.matrix_rank(interaction_covariance) != 3:
        raise IngestError(
            "age-interaction replicate covariance is rank deficient"
        )
    statistic = float(
        interaction @ np.linalg.solve(interaction_covariance, interaction) / 3
    )
    p_value = float(f_distribution.sf(statistic, 3, denominator_df))
    if not np.isfinite(statistic) or not 0 <= p_value <= 1:
        raise IngestError("invalid age-interaction Wald test result")

    positive_counts = tuple(
        int((base & parentage.eq(parent) & age.eq(code) & outcome).sum())
        for parent in (M_ONLY, F_ONLY)
        for code in (1, 2, 3, 4)
    )
    return (
        SurveyFTest(
            statistic=statistic,
            numerator_df=3,
            denominator_df=denominator_df,
            p_value=p_value,
            n_unweighted=int(base.sum()),
            n_replicates=n_replicates,
        ),
        min(positive_counts),
        positive_counts,
    )


def age_identity_interaction_tests(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Exploratory father-only by AGE4CAT omnibus interaction tests."""
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    net_jewish = classify_frame(ext)["ident_j"]
    row_specs = (
        ("Any current Jewish self-identification", self_identifies),
        ("Inside Pew net-Jewish categories", net_jewish),
    )
    rows: list[Row] = []
    count_notes: list[str] = []
    for label, outcome in row_specs:
        test, release_n, counts = _age_interaction_test(
            ext, outcome, n_replicates
        )
        cell = make_cell(test, "F", release_n)
        rows.append(Row(label, (cell,)))
        if cell.hidden:
            count_notes.append(f"{label}: counts withheld")
        else:
            count_notes.append(
                f"{label}: mother AGE4CAT 1-4 {counts[0:4]}; father "
                f"AGE4CAT 1-4 {counts[4:8]}"
            )
    return Table(
        table_id="age-identity-interaction-tests",
        title=(
            "Exploratory father-only by AGE4CAT identity interaction tests"
        ),
        columns=("design-based omnibus Wald test",),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            "Replicate-weighted saturated linear probability models include "
            "father-only status, categorical AGE4CAT, and their three "
            "interaction terms. The displayed F test jointly tests those "
            "three interaction coefficients.",
            "The 100-replicate design has 99 design degrees of freedom. The "
            "omnibus model denominator has 92 df: 99 minus the model's seven "
            "non-intercept degrees of freedom. Individual replicate-weight "
            "confidence intervals elsewhere retain the protocol-specified "
            "t(99) critical value.",
            "The outcomes and age-specific values were inspected before "
            "these tests were added. The tests are exploratory and post hoc; "
            "they do not identify age, cohort, or causal effects.",
            "Small-cell release status uses the smallest constituent "
            "unweighted positive count. Counts in mother/father AGE4CAT "
            "order: "
            + " | ".join(count_notes)
            + ".",
        ),
    )


def age_standardized_identity_by_parentage(
    ext: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
) -> Table:
    """Age-standardized mother-only/father-only identity comparisons."""
    self_identifies = jewish_self_identification_flags(ext)[
        "any_self_identifies"
    ]
    net_jewish = classify_frame(ext)["ident_j"]
    row_specs = (
        ("Any current Jewish self-identification", self_identifies),
        ("Inside Pew net-Jewish categories", net_jewish),
    )
    rows: list[Row] = []
    counts: list[str] = []
    for label, outcome in row_specs:
        mother, father, difference, positive, constituents = (
            _age_standardized_pair(ext, outcome, n_replicates)
        )
        mother_release_n = min(constituents[:4])
        father_release_n = min(constituents[4:])
        release_n = min(constituents)
        mother_cell = make_cell(
            mother.scaled(100), "%", mother_release_n,
            n_display=positive[0],
        )
        father_cell = make_cell(
            father.scaled(100), "%", father_release_n,
            n_display=positive[1],
        )
        difference_cell = make_cell(
            difference.scaled(100), "pp", release_n
        )
        rows.append(
            Row(
                label,
                (mother_cell, father_cell, difference_cell),
            )
        )
        mother_count = (
            "withheld"
            if mother_cell.hidden
            else f"{positive[0]}/{mother.n_unweighted}"
        )
        father_count = (
            "withheld"
            if father_cell.hidden
            else f"{positive[1]}/{father.n_unweighted}"
        )
        counts.append(
            f"{label}: mother {mother_count}; father {father_count}"
        )
    return Table(
        table_id="age-standardized-identity-by-parentage",
        title=(
            "Age-standardized affirmative self-identification and Pew "
            "net-Jewish classification among exactly-one-parent respondents"
        ),
        columns=(
            "mother only: standardized %",
            "father only: standardized %",
            "father only minus mother only",
        ),
        rows=tuple(rows),
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            WEIGHTED_N_NOTE,
            "Saturated direct standardization first estimates each outcome "
            "within all eight parentage-by-AGE4CAT cells, then averages the "
            "four rates for each parentage group over the pooled EXTWEIGHT "
            "age distribution of mother-only and father-only respondents. "
            "Cell rates and the pooled distribution are recomputed for every "
            "replicate.",
            "AGE4CAT=999 is excluded. The standardized risk differences are "
            "descriptive and do not identify a causal parent-sex effect.",
            "Suppression and caution status use the smallest age-specific "
            "positive count contributing to each margin or contrast; the "
            "displayed n/base for a released margin remains the corresponding "
            "parentage group's total positive/base count.",
            "Unweighted group-total positive/base counts (withheld when the "
            "corresponding margin is suppressed): "
            + "; ".join(counts)
            + ".",
        ),
    )


# ---------------------------------------------------------------------------
# Table (b): screener-based PN sizing (coding-rules §2.3)
# ---------------------------------------------------------------------------


def _product_estimate(
    scr: pd.DataFrame,
    bgn_mask: pd.Series,
    ext: pd.DataFrame,
    numer: pd.Series,
    denom: pd.Series,
    n_replicates: int,
    t_crit: float = T_CRIT_95_DF99,
) -> JackknifeEstimate:
    """(SCRWEIGHT total of bgn_mask) x (EXTWEIGHT share numer/denom),
    with the jackknife run replicate-by-replicate across both files (the
    replicate weights come from the same panel design; cf.
    replication._pct_of_us_adults)."""
    validate_weights(scr, "SCRWEIGHT", n_replicates)
    validate_weights(ext, "EXTWEIGHT", n_replicates)
    if (numer & ~denom).any():
        raise IngestError("numerator rows fall outside the denominator")

    def one(scr_w: str, ext_w: str) -> float:
        denom_w = float(ext.loc[denom, ext_w].sum())
        if denom_w == 0:
            raise IngestError(f"zero weighted denominator for {ext_w}")
        share = float(ext.loc[numer, ext_w].sum()) / denom_w
        return float(scr.loc[bgn_mask, scr_w].sum()) * share

    point = one("SCRWEIGHT", "EXTWEIGHT")
    reps = [
        one(f"SCRWEIGHT{i}", f"EXTWEIGHT{i}")
        for i in range(1, n_replicates + 1)
    ]
    se = jackknife_se(point, reps)
    return JackknifeEstimate(
        point=point,
        se=se,
        ci_low=point - t_crit * se,
        ci_high=point + t_crit * se,
        n_unweighted=int(numer.sum()),
        n_replicates=n_replicates,
    )


def _independent_product_estimate(
    scr: pd.DataFrame,
    bgn_mask: pd.Series,
    ext: pd.DataFrame,
    numer: pd.Series,
    denom: pd.Series,
    n_replicates: int,
    t_crit: float = T_CRIT_95_DF99,
) -> JackknifeEstimate:
    """First-order product variance with cross-file covariance set to zero."""
    total = weighted_total(
        scr, bgn_mask, "SCRWEIGHT", n_replicates=n_replicates
    )
    share = weighted_share(
        ext, numer, "EXTWEIGHT", denom, n_replicates=n_replicates
    )
    point = total.point * share.point
    variance = (
        share.point**2 * total.se**2
        + total.point**2 * share.se**2
    )
    se = float(np.sqrt(variance))
    return JackknifeEstimate(
        point=point,
        se=se,
        ci_low=point - t_crit * se,
        ci_high=point + t_crit * se,
        n_unweighted=int(numer.sum()),
        n_replicates=n_replicates,
    )


def _linked_bgn_completer_mask(
    scr: pd.DataFrame,
    ext: pd.DataFrame,
) -> pd.Series:
    """Extended rows whose one-to-one Screening record meets exact BG-N."""
    for name, frame in (("Screening", scr), ("Extended", ext)):
        if "QKEY" not in frame.columns:
            raise IngestError(f"{name} frame has no QKEY linkage field")
        if frame["QKEY"].isna().any():
            raise IngestError(f"{name} QKEY contains missing values")
        if frame["QKEY"].duplicated().any():
            raise IngestError(f"{name} QKEY is not unique")

    if "EXTCOMP" not in scr.columns:
        raise IngestError("Screening frame has no EXTCOMP completer field")

    screening_keys = set(scr["QKEY"])
    extended_keys = set(ext["QKEY"])
    missing = extended_keys - screening_keys
    if missing:
        raise IngestError(
            f"{len(missing)} Extended QKEY values are absent from Screening"
        )

    completed_keys = set(scr.loc[scr["EXTCOMP"].eq(1), "QKEY"])
    if completed_keys != extended_keys:
        missing_completed = completed_keys - extended_keys
        noncompleted_extended = extended_keys - completed_keys
        raise IngestError(
            "Screening EXTCOMP=1 keys and Extended QKEY values differ "
            f"({len(missing_completed)} completers absent from Extended; "
            f"{len(noncompleted_extended)} Extended rows not EXTCOMP=1)"
        )

    bgn_keys = set(
        scr.loc[screener_bgn_mask(scr) & scr["EXTCOMP"].eq(1), "QKEY"]
    )
    return ext["QKEY"].isin(bgn_keys)


def pn_sizing(
    scr: pd.DataFrame,
    ext: pd.DataFrame,
    hh: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
    scale: float = 1e-6,
) -> Table:
    """Father-only nonidentifier sizing plus post-registration construct match.

    Totals are scaled by `scale` (default: millions). The signed §2.3
    variants remain visible alongside the linked exact-BG-N sensitivity.
    """
    bgn_mask = screener_bgn_mask(scr)
    # The addendum requires linkage/completer invariants to pass before any
    # estimate is calculated, even though exact linkage is only a sensitivity.
    exact_denom = _linked_bgn_completer_mask(scr, ext)
    if not ext.loc[exact_denom, "JEWISHCAT"].eq(3).all():
        raise IngestError(
            "linked exact-BG-N denominator is not nested in JEWISHCAT=3"
        )
    bgn = weighted_total(
        scr, bgn_mask, "SCRWEIGHT", n_replicates=n_replicates
    ).scaled(scale)

    exact_numer = exact_denom & ext["JPARENTS"].eq(2)
    exact_share = weighted_share(
        ext,
        exact_numer,
        "EXTWEIGHT",
        exact_denom,
        n_replicates=n_replicates,
    )
    pn_exact = _product_estimate(
        scr,
        bgn_mask,
        ext,
        exact_numer,
        exact_denom,
        n_replicates,
    ).scaled(scale)
    pn_exact_independent = _independent_product_estimate(
        scr,
        bgn_mask,
        ext,
        exact_numer,
        exact_denom,
        n_replicates,
    ).scaled(scale)

    # Post-registration worst-case missing-parentage bounds. Parentage is
    # observed for BG-N completers and missing for BG-N noncompleters. The
    # lower endpoint assigns no noncompleter father-only status; the upper
    # assigns father-only status to every noncompleter. Each endpoint carries
    # its own Screening replicate-weight CI.
    father_only_completed_keys = set(ext.loc[ext["JPARENTS"].eq(2), "QKEY"])
    observed_father_only_bgn = (
        bgn_mask
        & scr["EXTCOMP"].eq(1)
        & scr["QKEY"].isin(father_only_completed_keys)
    )
    bgn_noncompleter = bgn_mask & ~scr["EXTCOMP"].eq(1)
    selection_lower = weighted_total(
        scr,
        observed_father_only_bgn,
        "SCRWEIGHT",
        n_replicates=n_replicates,
    ).scaled(scale)
    selection_upper = weighted_total(
        scr,
        observed_father_only_bgn | bgn_noncompleter,
        "SCRWEIGHT",
        n_replicates=n_replicates,
    ).scaled(scale)

    denom3 = ext["JEWISHCAT"].eq(3)
    numer3 = denom3 & ext["JPARENTS"].eq(2)
    share3 = weighted_share(
        ext, numer3, "EXTWEIGHT", denom3, n_replicates=n_replicates
    )
    pn_primary = _product_estimate(
        scr, bgn_mask, ext, numer3, denom3, n_replicates
    ).scaled(scale)
    pn_primary_independent = _independent_product_estimate(
        scr,
        bgn_mask,
        ext,
        numer3,
        denom3,
        n_replicates,
    ).scaled(scale)

    denom34 = ext["JEWISHCAT"].isin([3, 4])
    numer34 = denom34 & ext["JPARENTS"].eq(2)
    share34 = weighted_share(
        ext, numer34, "EXTWEIGHT", denom34, n_replicates=n_replicates
    )
    pn_variant = _product_estimate(
        scr, bgn_mask, ext, numer34, denom34, n_replicates
    ).scaled(scale)
    pn_variant_independent = _independent_product_estimate(
        scr,
        bgn_mask,
        ext,
        numer34,
        denom34,
        n_replicates,
    ).scaled(scale)

    # Signed coding-rules sensitivity (ii): the wider of point +/- 10pp and
    # the primary JEWISHCAT=3 share's 95% jackknife CI, propagated through the
    # BG-N point total. The +/-10pp choice is prespecified but not empirically
    # calibrated; it is a selection scenario, not a confidence interval.
    pp10 = (share3.point - 0.10, share3.point + 0.10)
    ci = (share3.ci_low, share3.ci_high)
    lo, hi = pp10 if (pp10[1] - pp10[0]) >= (ci[1] - ci[0]) else ci
    basis = (
        "point +/- 10pp" if (pp10[1] - pp10[0]) >= (ci[1] - ci[0])
        else "95% jackknife CI on the share (wider than +/- 10pp)"
    )
    lo, hi = max(0.0, lo), min(1.0, hi)
    bounds = Bounds(
        low=bgn.point * lo,
        high=bgn.point * hi,
        n_unweighted=int(numer3.sum()),
        basis=basis,
    )

    # Post-registration diagnostic: the signed RELIGMOD != 5 rule includes
    # missing/not-answered religion codes. Show the effect of excluding them
    # without silently changing the signed primary definition.
    bgn_answered_religion = (
        bgn_mask & scr["RELIGMOD"].notna() & ~scr["RELIGMOD"].eq(99)
    )
    bgn_unanswered_religion = bgn_mask & ~bgn_answered_religion
    bgn_answered = weighted_total(
        scr,
        bgn_answered_religion,
        "SCRWEIGHT",
        n_replicates=n_replicates,
    ).scaled(scale)
    pn_answered = _product_estimate(
        scr,
        bgn_answered_religion,
        ext,
        numer3,
        denom3,
        n_replicates,
    ).scaled(scale)

    answered_total_cell = make_cell(
        bgn_answered,
        "M" if scale == 1e-6 else "",
        int(bgn_answered_religion.sum()),
    )
    answered_product_cell = make_cell(
        pn_answered,
        "M" if scale == 1e-6 else "",
        int(numer3.sum()),
    )
    difference_n = int(bgn_unanswered_religion.sum())
    answered_total_cell = apply_complement(
        [answered_total_cell, make_cell(None, answered_total_cell.unit, difference_n)]
    )[0]
    answered_product_cell = apply_complement(
        [
            answered_product_cell,
            make_cell(None, answered_product_cell.unit, difference_n),
        ]
    )[0]

    # Sensitivity (iii): household-file triangulation of the BG-N total.
    # The pre-registered RAISE=1 & JEWISHCAT=5 cell falls below the release
    # threshold; the closest supported analogue is labeled a deviation.
    tri_mask = hh["RAISE"].eq(1) & hh["JEWISHCAT"].eq(5)
    tri = weighted_total(
        hh, tri_mask, "HHWEIGHT", n_replicates=n_replicates
    ).scaled(scale)
    tri3_mask = hh["RAISE"].eq(1) & hh["JEWISHCAT"].eq(3)
    tri3 = weighted_total(
        hh, tri3_mask, "HHWEIGHT", n_replicates=n_replicates
    ).scaled(scale)

    unit = "M" if scale == 1e-6 else ""
    rows = (
        Row(
            "BG-N pool (screener, SCRWEIGHT)",
            (make_cell(bgn, unit, int(bgn_mask.sum())),),
        ),
        Row(
            "Father-only share among all JEWISHCAT=3 (signed primary)",
            (make_cell(share3.scaled(100), "%", int(numer3.sum())),),
        ),
        Row(
            "Nonidentifying father-only population, signed primary "
            "(BG-N x JEWISHCAT=3 share)",
            (make_cell(pn_primary, unit, int(numer3.sum())),),
        ),
        Row(
            "Post-review no-covariance diagnostic: signed primary product",
            (
                make_cell(
                    pn_primary_independent, unit, int(numer3.sum())
                ),
            ),
        ),
        Row(
            "Post-registration sensitivity: father-only share among linked "
            "exact-BG-N completers",
            (
                make_cell(
                    exact_share.scaled(100), "%", int(exact_numer.sum())
                ),
            ),
        ),
        Row(
            "Post-registration sensitivity: population under linked "
            "exact-BG-N share",
            (make_cell(pn_exact, unit, int(exact_numer.sum())),),
        ),
        Row(
            "Post-review no-covariance diagnostic: linked exact-BG-N product",
            (
                make_cell(
                    pn_exact_independent, unit, int(exact_numer.sum())
                ),
            ),
        ),
        Row(
            "Sensitivity (i): share among JEWISHCAT in {3,4}",
            (make_cell(share34.scaled(100), "%", int(numer34.sum())),),
        ),
        Row(
            "Sensitivity (i): population under that share",
            (make_cell(pn_variant, unit, int(numer34.sum())),),
        ),
        Row(
            "Post-review no-covariance diagnostic: JEWISHCAT in {3,4} "
            "product",
            (
                make_cell(
                    pn_variant_independent, unit, int(numer34.sum())
                ),
            ),
        ),
        Row(
            "Sensitivity (ii): population under prespecified share bound",
            (make_cell(bounds, unit, bounds.n_unweighted),),
        ),
        Row(
            "Post-registration worst-case noncompletion bound: lower endpoint",
            (
                make_cell(
                    selection_lower,
                    unit,
                    int(observed_father_only_bgn.sum()),
                ),
            ),
        ),
        Row(
            "Post-registration worst-case noncompletion bound: upper endpoint",
            (
                make_cell(
                    selection_upper,
                    unit,
                    int((observed_father_only_bgn | bgn_noncompleter).sum()),
                ),
            ),
        ),
        Row(
            "Post-registration diagnostic: BG-N pool excluding missing/"
            "not-answered RELIGMOD",
            (answered_total_cell,),
        ),
        Row(
            "Post-registration diagnostic: primary population under that "
            "BG-N pool",
            (answered_product_cell,),
        ),
        Row(
            "Sensitivity (iii): household triangulation "
            "(adults RAISE=1 & JEWISHCAT=5, HHWEIGHT)",
            (make_cell(tri, unit, int(tri_mask.sum())),),
        ),
        Row(
            "Sensitivity (iii) analogue — DEVIATION, not pre-registered "
            "(adults RAISE=1 & household JEWISHCAT=3, HHWEIGHT)",
            (make_cell(tri3, unit, int(tri3_mask.sum())),),
        ),
    )
    return Table(
        table_id="pn-sizing",
        title="Screener-based nonidentifying father-only population sizing",
        columns=("estimate",),
        rows=rows,
        preamble=(POST_REGISTRATION_PREAMBLE,),
        notes=(
            "BG-N per coding-rules §2.3: cleaned RELIGMOD != 5 and "
            "RELCONSIDER_A = 2 and RELRAISED_A = 1; ELIGTYPE is a "
            "cross-check only.",
            "The signed primary uses the father-only share among all "
            "JEWISHCAT=3 Extended respondents, as specified in coding-rules "
            "§2.3. The exact-BG-N linkage remains a post-registration "
            "sensitivity.",
            "The exact sensitivity links Screening and Extended records "
            "one-to-one on QKEY and requires the Screening EXTCOMP=1 keys "
            "to equal the Extended QKEY set. Missing, duplicate, unmatched, "
            "or noncompleter keys are hard errors.",
            "Linkage improves construct matching but does not make Extended "
            "completers representative of BG-N noncompleters. That strong "
            "selection assumption must be stated wherever the population "
            "estimate appears.",
            "The screener item conflates 'raised Jewish' with 'had a "
            "Jewish parent' and does not distinguish mother vs father, so "
            "BG-N sizes the total non-identifying background pool, not PN "
            "directly.",
            "The signed RELIGMOD != 5 rule includes missing and code 99 "
            "(not answered). The post-registration diagnostic excludes both "
            "without changing the signed primary definition. The diagnostic "
            "total and its derived product are complementary suppressions "
            "because their difference from the signed rows falls below the "
            "release threshold.",
            "Sensitivity (ii) is centered on the signed JEWISHCAT=3 primary. "
            "Its +/-10pp alternative is prespecified but empirically "
            "uncalibrated; the resulting bound is not a confidence interval.",
            "The post-registration worst-case noncompletion bounds retain "
            "observed father-only status for BG-N completers, assign every "
            "BG-N noncompleter to not-father-only (lower) or father-only "
            "(upper), and report a sampling CI for each endpoint.",
            "Product CIs pair SCRWEIGHTi with EXTWEIGHTi "
            "replicate-by-replicate. The post-review no-covariance rows use "
            "the first-order independent delta variance and are diagnostics, "
            "not conservative bounds.",
            "For product rows, the displayed n is the unweighted father-only "
            "numerator in the apportionment sample; the Screening pool n and "
            "the apportionment denominator appear in the component rows.",
            "Sensitivity (iii) falls below the release threshold in the "
            "signed coding-rules §2.3 form. The analogue row deviates from "
            "coding-rules §2.3; the signer accepted it as a labeled "
            "deviation, not as a replacement for the suppressed row.",
        ),
    )


# ---------------------------------------------------------------------------
# Table (c): parent-level transmission (RCHILDSUM by lineage class)
# ---------------------------------------------------------------------------

RCHILD_ALL_JEWISH = (1, 2, 3, 4)
RCHILD_ALL_JBR = (1,)
RCHILD_ALL_OTHER_MODES = (2, 3, 4)
RCHILD_SOME = (5,)
RCHILD_NONE = (6,)

_TRANSMISSION_ROWS: tuple[tuple[str, str], ...] = (
    # (row label, selector) — selector is a lineage class or MJ sub-flag
    ("All parents", "*"),
    (MJ, MJ),
    ("MJ-I", "MJ-I"),
    ("MJ-N", "MJ-N"),
    (PJ, PJ),
    (PN, PN),
    (ZR, ZR),
    (UL, UL),
    (NZ, NZ),
)


def transmission_by_lineage(
    ext: pd.DataFrame, n_replicates: int = N_REPLICATES
) -> Table:
    """How extended respondents with children in the household are raising
    them, by the respondent's lineage class (parent-level; see module
    docstring for why a child-level table is unsupported)."""
    classes = classify_frame(ext)
    lineage = classes["lineage_class"]
    subflag = classes["mj_subflag"]
    parents = ext["RCHILDSUM"].notna()

    def build_row(label: str, selector: str) -> Row:
        if selector == "*":
            denom = parents
        elif selector in ("MJ-I", "MJ-N"):
            denom = parents & subflag.eq(selector)
        else:
            denom = parents & lineage.eq(selector)
        main = apply_complement(
            [
                _share_cell(
                    ext, denom & ext["RCHILDSUM"].isin(codes), denom,
                    "EXTWEIGHT", n_replicates,
                )
                for codes in (RCHILD_ALL_JEWISH, RCHILD_SOME, RCHILD_NONE)
            ]
        )
        pair = apply_complement(
            [
                _share_cell(
                    ext, denom & ext["RCHILDSUM"].isin(codes), denom,
                    "EXTWEIGHT", n_replicates,
                )
                for codes in (RCHILD_ALL_JBR, RCHILD_ALL_OTHER_MODES)
            ]
        )
        return Row(label, (main[0], pair[0], pair[1], main[1], main[2]))

    rows = tuple(
        build_row(label, selector) for label, selector in _TRANSMISSION_ROWS
    )
    return Table(
        table_id="transmission-by-lineage",
        title=(
            "Child-raising (RCHILDSUM) by parent's lineage class "
            "(parent-level, Pew 2020 Extended)"
        ),
        columns=(
            "all children raised Jewish (any mode)",
            "· all Jewish by religion",
            "· all Jewish, partly/not-by-religion/mixed",
            "some Jewish, some not",
            "none raised Jewish",
        ),
        rows=rows,
        notes=(
            "Unit is the PARENT (extended respondent with children in the "
            "household, RCHILDSUM non-missing), EXTWEIGHT. This is not a "
            "child count: the files do not support "
            "children-by-parent-lineage (see naso.estimates docstring).",
            "RCHILDSUM codes verified at ingest: 1 all Jewish by religion; "
            "2 all partly JBR; 3 all Jewish not by religion; 4 all Jewish, "
            "mixed modes; 5 some Jewish, some not; 6 none raised Jewish.",
            "The two '·' columns partition 'all children raised Jewish'; "
            "the three unmarked columns partition each row's base.",
            "MJ-I/MJ-N rows are the §1.3a sub-split of the MJ row.",
        ),
    )


# ---------------------------------------------------------------------------
# Table (d): spouse pairing by respondent lineage (Extended, EXTWEIGHT)
# ---------------------------------------------------------------------------

SPOUSE_CATEGORIES: tuple[tuple[int, str], ...] = (
    (1, "Jewish by religion"),
    (2, "Jewish no religion"),
    (3, "Jewish background"),
    (4, "Jewish affinity"),
    (5, "not Jewish"),
)

PAIRING_RULES_COVERAGE_FLAG = (
    "Rules-coverage note: this table uses the signed respondent-lineage "
    "classification (coding-rules §1.2), sanctioned Extended weights and "
    "jackknife variance (§3), and standard suppression/pooling (§4.1/§4.2). "
    "It is a NEW table type not explicitly pre-registered in coding-rules "
    "v0.1, so it is flagged for the signer as an addendum item."
)

_PAIRING_ROWS: tuple[tuple[str, str], ...] = (
    (MJ, MJ),
    ("MJ-I", "MJ-I"),
    ("MJ-N", "MJ-N"),
    (PJ, PJ),
    (PN, PN),
    (ZR, ZR),
    (UL, UL),
    (NZ, NZ),
)

SEXASK_CATEGORIES: tuple[tuple[int, str], ...] = (
    (1, "Male"),
    (2, "Female"),
)


def pairing_base(ext: pd.DataFrame) -> pd.Series:
    """Currently married net-Jewish + background extended respondents.

    Reuses the intermarriage recipe's marital/spouse-valid filters
    (MARITAL = 1 and non-missing SPJEWISHCAT; see replication.py) while
    adding Jewish-background respondents to the net-Jewish base so the
    PN lineage row is observable.
    """
    return (
        ext["JEWISHCAT"].isin([1, 2, 3])
        & ext["MARITAL"].eq(1)
        & ext["SPJEWISHCAT"].notna()
    )


def pairing_by_lineage(
    ext: pd.DataFrame, n_replicates: int = N_REPLICATES
) -> Table:
    """Spouse SPJEWISHCAT distribution by respondent lineage class.

    PJ/PN/ZR cells use the same all-adults end of the §4.2 pooling ladder
    as composition cells: if a spouse-category cell is too thin in its
    own lineage row, pool PJ+PN, then PJ+PN+ZR, before suppressing.
    """
    classes = classify_frame(ext)
    lineage = classes["lineage_class"]
    subflag = classes["mj_subflag"]
    base = pairing_base(ext)

    def row_mask(selector: str, selectors: tuple[str, ...] | None = None):
        if selectors is not None:
            return base & lineage.isin(selectors)
        if selector in ("MJ-I", "MJ-N"):
            return base & subflag.eq(selector)
        return base & lineage.eq(selector)

    def cell_for(label: str, selector: str, spouse_code: int) -> Cell:
        denom = row_mask(selector)
        numer = denom & ext["SPJEWISHCAT"].eq(spouse_code)
        if selector not in POOLABLE_CLASSES:
            return _share_cell(
                ext, numer, denom, "EXTWEIGHT", n_replicates
            )

        def count(classes, _codes) -> int:
            pooled = row_mask(selector, classes)
            return int((pooled & ext["SPJEWISHCAT"].eq(spouse_code)).sum())

        decision = decide_pooling(selector, None, label, count)
        if decision.suppressed:
            return make_cell(
                None, "%", decision.n_original,
                note="§4.2 pooling ladder exhausted",
            )
        if decision.rung is not None:
            pooled_denom = row_mask(selector, decision.rung.classes)
            pooled = _share_cell(
                ext,
                pooled_denom & ext["SPJEWISHCAT"].eq(spouse_code),
                pooled_denom,
                "EXTWEIGHT",
                n_replicates,
            )
            return replace(pooled, pool_label=decision.rung.label)
        return _share_cell(ext, numer, denom, "EXTWEIGHT", n_replicates)

    rows: list[Row] = []
    pooling_log: list[str] = []
    for label, selector in _PAIRING_ROWS:
        cells = apply_complement(
            [cell_for(label, selector, code) for code, _ in SPOUSE_CATEGORIES]
        )
        rows.append(Row(label, tuple(cells)))
        if selector in POOLABLE_CLASSES:
            for code, column in SPOUSE_CATEGORIES:
                def count(classes, _codes, spouse_code=code) -> int:
                    pooled = row_mask(selector, classes)
                    return int(
                        (pooled & ext["SPJEWISHCAT"].eq(spouse_code)).sum()
                    )

                pooling_log.extend(
                    decide_pooling(selector, None, column, count).log
                )

    return Table(
        table_id="pairing-by-lineage",
        title=(
            "Spouse Jewish-status pairing by respondent lineage "
            "(Pew 2020 Extended)"
        ),
        columns=tuple(label for _, label in SPOUSE_CATEGORIES),
        rows=tuple(rows),
        preamble=(PAIRING_RULES_COVERAGE_FLAG,),
        notes=(
            "Base: currently married net-Jewish plus Jewish-background "
            "extended respondents (JEWISHCAT in {1, 2, 3}) with "
            "SPJEWISHCAT non-missing and MARITAL = 1, EXTWEIGHT. The "
            "MARITAL/SPJEWISHCAT filters reuse the intermarriage recipe "
            "documented in replication.py; Jewish background is included "
            "so PN rows are observable.",
            "Rows are respondent reported-lineage categories from "
            "coding-rules §1.2; MJ-I/MJ-N are the §1.3a identification "
            "sub-split of MJ.",
            "Columns are Pew spouse categories from SPJEWISHCAT: 1 Jewish "
            "by religion, 2 Jewish no religion, 3 Jewish background, "
            "4 Jewish affinity, 5 not Jewish.",
            "Columns partition each row's base; each cell shows weighted "
            "% [95% jackknife CI] (cell n / row base n).",
            "Thin PJ/PN/ZR spouse-category cells (n < 30) take the "
            "standard §4.2 pooling ladder before suppressing; a pooled "
            "cell reports the pooled lineage span's spouse-category share "
            "of the pooled base and is labeled 'pooled'.",
        ),
        pooling_log=tuple(pooling_log),
    )


def pairing_by_lineage_and_sex(
    ext: pd.DataFrame, n_replicates: int = N_REPLICATES
) -> Table:
    """Spouse SPJEWISHCAT distribution by respondent lineage and SEXASK.

    This is the sex-split addendum to ``pairing_by_lineage``. It keeps the
    same pairing base and suppression machinery, with SEXASK=1/2 rows only;
    SEXASK=99/no-answer rows are excluded from the split table.
    """
    classes = classify_frame(ext)
    lineage = classes["lineage_class"]
    subflag = classes["mj_subflag"]
    base = pairing_base(ext)

    def row_mask(
        sex_code: int, selector: str, selectors: tuple[str, ...] | None = None
    ) -> pd.Series:
        sex_base = base & ext["SEXASK"].eq(sex_code)
        if selectors is not None:
            return sex_base & lineage.isin(selectors)
        if selector in ("MJ-I", "MJ-N"):
            return sex_base & subflag.eq(selector)
        return sex_base & lineage.eq(selector)

    def cell_for(
        sex_code: int, row_label: str, selector: str, spouse_code: int
    ) -> Cell:
        denom = row_mask(sex_code, selector)
        numer = denom & ext["SPJEWISHCAT"].eq(spouse_code)
        if selector not in POOLABLE_CLASSES:
            return _share_cell(
                ext, numer, denom, "EXTWEIGHT", n_replicates
            )

        def count(classes, _codes) -> int:
            pooled = row_mask(sex_code, selector, classes)
            return int((pooled & ext["SPJEWISHCAT"].eq(spouse_code)).sum())

        decision = decide_pooling(selector, None, row_label, count)
        if decision.suppressed:
            return make_cell(
                None, "%", decision.n_original,
                note="§4.2 pooling ladder exhausted",
            )
        if decision.rung is not None:
            pooled_denom = row_mask(sex_code, selector, decision.rung.classes)
            pooled = _share_cell(
                ext,
                pooled_denom & ext["SPJEWISHCAT"].eq(spouse_code),
                pooled_denom,
                "EXTWEIGHT",
                n_replicates,
            )
            return replace(pooled, pool_label=decision.rung.label)
        return _share_cell(ext, numer, denom, "EXTWEIGHT", n_replicates)

    rows: list[Row] = []
    pooling_log: list[str] = []
    for sex_code, sex_label in SEXASK_CATEGORIES:
        for lineage_label, selector in _PAIRING_ROWS:
            row_label = f"{sex_label} {lineage_label}"
            cells = apply_complement(
                [
                    cell_for(sex_code, row_label, selector, code)
                    for code, _ in SPOUSE_CATEGORIES
                ]
            )
            rows.append(Row(row_label, tuple(cells)))
            if selector in POOLABLE_CLASSES:
                for code, column in SPOUSE_CATEGORIES:
                    def count(classes, _codes, spouse_code=code) -> int:
                        pooled = row_mask(sex_code, selector, classes)
                        return int(
                            (pooled & ext["SPJEWISHCAT"].eq(spouse_code)).sum()
                        )

                    pooling_log.extend(
                        decide_pooling(selector, None, row_label, count).log
                    )

    return Table(
        table_id="pairing-by-lineage-and-sex",
        title=(
            "Spouse Jewish-status pairing by respondent lineage and sex "
            "(Pew 2020 Extended)"
        ),
        columns=tuple(label for _, label in SPOUSE_CATEGORIES),
        rows=tuple(rows),
        preamble=(
            PAIRING_RULES_COVERAGE_FLAG,
            "Stated-deviation note: this table is the sex-stratified "
            "version of pairing-by-lineage.md. SEXASK stratification is "
            "not explicitly pre-registered in coding-rules v0.1, so this "
            "artifact is flagged as an addendum item while retaining the "
            "same signed lineage, weight, CI, and suppression rules.",
        ),
        notes=(
            "Base: currently married net-Jewish plus Jewish-background "
            "extended respondents (JEWISHCAT in {1, 2, 3}) with "
            "SPJEWISHCAT non-missing, MARITAL = 1, and SEXASK in {1, 2}; "
            "EXTWEIGHT. SEXASK=99/no-answer rows are excluded from this "
            "sex-split table.",
            "Sex rows use SEXASK: 1 Male, 2 Female. Rows are respondent "
            "reported-lineage categories from coding-rules §1.2; "
            "MJ-I/MJ-N are the §1.3a identification sub-split of MJ.",
            "Columns are Pew spouse categories from SPJEWISHCAT: 1 Jewish "
            "by religion, 2 Jewish no religion, 3 Jewish background, "
            "4 Jewish affinity, 5 not Jewish.",
            "Columns partition each row's sex-specific base; each cell "
            "shows weighted % [95% jackknife CI] (cell n / row base n).",
            "Thin PJ/PN/ZR spouse-category cells (n < 30) take the "
            "standard §4.2 pooling ladder within the same SEXASK stratum "
            "before suppressing.",
        ),
        pooling_log=tuple(pooling_log),
    )


# ---------------------------------------------------------------------------
# Table (f): haredi-compartment profile (Extended, EXTWEIGHT)
# ---------------------------------------------------------------------------

ORTHODOX_DETAIL_VARIABLE = "ORTHTYPE"
HAREDI_ORTHTYPE_CODES = (2, 3)  # Hasidic/Chabad; Yeshivish/Litvish/Agudah
MODERN_ORTHODOX_ORTHTYPE_CODE = 1
ORTHODOX_BRANCH_CODE = 2

HAREDI_PROFILE_RULES_COVERAGE_FLAG = (
    "Rules-coverage note: this table uses the signed respondent-lineage "
    "classification (coding-rules §1.2), sanctioned Extended weights and "
    "jackknife variance (§3), and standard suppression (§4.1). It is a "
    "POST-REGISTRATION table type for the haredi-compartment model variant: "
    "ORTHTYPE compartmenting, Jewish-spouse status, and FERT "
    "children-per-adult means are not explicitly pre-registered in "
    "coding-rules v0.1, so the artifact is flagged for the signer as an "
    "addendum item. PN and MJ-N are structurally absent from the net-Jewish "
    "base under the signed lineage rules."
)


def haredi_profile(
    ext: pd.DataFrame, n_replicates: int = N_REPLICATES
) -> Table:
    """Profile net-Jewish adults by Orthodox-detail compartment.

    ``ORTHTYPE`` is the Extended-file Orthodox-detail variable:
    1 Modern/Centrist Orthodox, 2 Hasidic/Chabad, and
    3 Yeshivish/Litvish/Agudah. The first four lineage columns use the
    signed model-lineage base (MJ/PJ/PN/ZR only) within each compartment;
    UL/NZ are intentionally not model states and are not folded into
    "non-Orthodox".
    """
    classes = classify_frame(ext)
    lineage = classes["lineage_class"]
    subflag = classes["mj_subflag"]
    net = ext["JEWISHCAT"].isin([1, 2])

    row_specs: tuple[tuple[str, pd.Series], ...] = (
        (
            "Haredi (Hasidic + Yeshivish)",
            net & ext[ORTHODOX_DETAIL_VARIABLE].isin(HAREDI_ORTHTYPE_CODES),
        ),
        (
            "Modern Orthodox",
            net & ext[ORTHODOX_DETAIL_VARIABLE].eq(
                MODERN_ORTHODOX_ORTHTYPE_CODE
            ),
        ),
        (
            "non-Orthodox",
            net & ~ext["BRANCH"].eq(ORTHODOX_BRANCH_CODE),
        ),
        ("All net-Jewish adults", net),
    )

    def lineage_cell(row_base: pd.Series, cls: str) -> Cell:
        model_base = row_base & lineage.isin([MJ, PJ, PN, ZR])
        note = ""
        if cls == PN:
            note = "PN requires JEWISHCAT in {3, 4}; net-Jewish base"
        if int(model_base.sum()) == 0:
            return make_cell(None, "%", 0, note=note)
        cell = _share_cell(
            ext,
            model_base & lineage.eq(cls),
            model_base,
            "EXTWEIGHT",
            n_replicates,
        )
        if note and cell.status == SUPPRESSED:
            return replace(cell, note=note)
        return cell

    def mji_cell(row_base: pd.Series) -> Cell:
        mj_base = row_base & lineage.eq(MJ)
        if int(mj_base.sum()) == 0:
            return make_cell(None, "%", 0)
        return _share_cell(
            ext,
            mj_base & subflag.eq("MJ-I"),
            mj_base,
            "EXTWEIGHT",
            n_replicates,
        )

    def build_row(label: str, row_base: pd.Series) -> Row:
        married_jewish_spouse = (
            row_base & ext["MARITAL"].eq(1) & ext["SPJEWISHCAT"].isin([1, 2])
        )
        cells = [
            *apply_complement(
                [lineage_cell(row_base, cls) for cls in (MJ, PJ, PN, ZR)]
            ),
            mji_cell(row_base),
            _share_cell(
                ext,
                married_jewish_spouse,
                row_base,
                "EXTWEIGHT",
                n_replicates,
            ),
            _mean_cell(
                ext,
                "FERT",
                row_base,
                "EXTWEIGHT",
                n_replicates,
                invalid_values=(99,),
                note="FERT 10 is top-coded as 10+ and used as 10",
            ),
            _share_cell(ext, row_base, net, "EXTWEIGHT", n_replicates),
        ]
        return Row(label, tuple(cells))

    rows = tuple(build_row(label, mask) for label, mask in row_specs)
    return Table(
        table_id="haredi-profile",
        title=(
            "Haredi-compartment profile among net-Jewish adults "
            "(Pew 2020 Extended)"
        ),
        columns=(
            "MJ",
            "PJ",
            "PN",
            "ZR",
            "MJ-I within MJ",
            "currently married with Jewish spouse",
            "children per adult",
            "share of net-Jewish adults",
        ),
        rows=rows,
        preamble=(HAREDI_PROFILE_RULES_COVERAGE_FLAG,),
        notes=(
            "Orthodox-detail variable found in the Extended file: ORTHTYPE "
            "(1 Modern or Centrist Orthodox; 2 Hasidic or Chabad; "
            "3 Yeshivish, Litvish or Agudah; 97 Just Orthodox; 98 Other; "
            "99 Don't know/refused). Haredi combines codes 2 and 3.",
            "Rows are net-Jewish adults (JEWISHCAT in {1, 2}). "
            "non-Orthodox is BRANCH != 2. The small ORTHTYPE residual "
            "among Orthodox respondents (97/98/99) is included in the All "
            "row but not relabeled as non-Orthodox.",
            "MJ/PJ/PN/ZR columns use the signed model-lineage base within "
            "each row: rows classified UL or NZ are excluded from those "
            "four composition denominators, not reassigned.",
            "MJ-I within MJ is structurally 100% in this net-Jewish table "
            "when it survives, because MJ-N requires JEWISHCAT in {3, 4}.",
            "The Jewish-spouse column is the share of the row base that is "
            "currently married (MARITAL = 1) with SPJEWISHCAT in {1, 2}.",
            "Children per adult is the EXTWEIGHT-weighted mean of FERT "
            "among valid FERT responses in the row; FERT 99 is excluded, "
            "and FERT 10 ('10+') is used as the lower-coded value 10.",
            "The share-of-net-Jewish-adults column uses all net-Jewish "
            "adults as denominator; the named compartment rows are not "
            "exhaustive because the Orthodox-detail residual is not shown "
            "as a separate row.",
        ),
    )


# ---------------------------------------------------------------------------
# Rendering, citability, CLI
# ---------------------------------------------------------------------------


def format_cell(cell: Cell) -> str:
    """Render one cell; a suppressed cell's weighted value NEVER appears,
    and a pooled cell always carries its pooled label (§4.2 rule 5)."""
    if cell.status == SUPPRESSED:
        # Neither the protected count nor notes that may encode constituent
        # counts may leave the suppression boundary.
        return f"suppressed (n < {SUPPRESS_N})"
    if cell.status == COMPLEMENT:
        return "suppressed (complement of a hidden cell)"
    value = cell.value
    if isinstance(value, SurveyFTest):
        p_text = (
            f"{value.p_value:.2e}"
            if value.p_value < 0.001
            else f"{value.p_value:.3f}".lstrip("0")
        )
        body = (
            f"F({value.numerator_df}, {value.denominator_df})="
            f"{value.statistic:.2f}, p={p_text} "
            f"(n={value.n_unweighted})"
        )
    elif isinstance(value, Bounds):
        body = (
            f"[{value.low:.2f}, {value.high:.2f}]{cell.unit} bounds — "
            f"{value.basis} (n={value.n_unweighted})"
        )
    elif cell.unit == "%":
        display_n = (
            cell.n_suppress if cell.n_display is None else cell.n_display
        )
        body = (
            f"{value.point:.1f}% [{value.ci_low:.1f}, {value.ci_high:.1f}] "
            f"(n={display_n}/{value.n_unweighted})"
        )
    elif cell.unit == "pp":
        body = (
            f"{value.point:.1f}pp "
            f"[{value.ci_low:.1f}, {value.ci_high:.1f}]pp "
            f"(n={value.n_unweighted})"
        )
    else:
        body = (
            f"{value.point:.2f}{cell.unit} "
            f"[{value.ci_low:.2f}, {value.ci_high:.2f}]{cell.unit} "
            f"(n={value.n_unweighted})"
        )
    if cell.pool_label:
        body = f"pooled [{cell.pool_label}] {body}"
    if cell.status == FLAG:
        caution = (
            CONSTITUENT_FLAG_TEXT
            if cell.unit in {"pp", "F"}
            or (
                cell.n_display is not None
                and cell.n_display != cell.n_suppress
            )
            else FLAG_TEXT
        )
        body += f" ({caution})"
    return body


def render_table(table: Table, version: str, signed: bool) -> str:
    status = "SIGNED" if signed else "UNSIGNED DRAFT — NONCITABLE"
    lines = [
        f"## {table.title}",
        "",
        f"Coding rules: v{version} — {status}",
        "",
    ]
    for note in table.preamble:
        lines += [f"**{note}**", ""]
    if not signed:
        lines += [
            "**NONCITABLE**: produced under an unsigned coding-rules "
            "draft; pipeline debugging only (coding-rules binding rule).",
            "",
        ]
    header = "| | " + " | ".join(table.columns) + " |"
    sep = "|---" * (len(table.columns) + 1) + "|"
    lines += [header, sep]
    for row in table.rows:
        cells = " | ".join(format_cell(c) for c in row.cells)
        lines.append(f"| {row.label} | {cells} |")
    lines.append("")
    lines.append("Notes:")
    for note in table.notes:
        lines.append(f"- {note}")
    lines.append(
        f"- Suppression (coding-rules §4.1/§4.2): cell n < {SUPPRESS_N} "
        "suppressed (PJ/PN/ZR-by-cohort cells only after the §4.2 "
        f"pooling ladder is exhausted); {SUPPRESS_N} <= n < {FLAG_N} "
        "flagged; the lone hidden (suppressed or pooled) cell of an "
        "exhaustive group takes its smallest remaining complement with it."
    )
    if table.pooling_log:
        lines.append("")
        lines.append(
            "Pooling log (coding-rules §4.2 rule 4 — decisions on "
            "unweighted n only; failed rungs report only n below the "
            "release threshold, while a passing pooled rung reports its "
            "released n):"
        )
        for entry in table.pooling_log:
            lines.append(f"- {entry}")
    return "\n".join(lines)


def build_journal_tables(
    frames: Frames, n_replicates: int = N_REPLICATES
) -> list[Table]:
    """Post-review descriptive tables used by the journal manuscript."""
    ext = frames.extended
    return [
        parentage_population(ext, n_replicates),
        father_only_share_exactly_one_by_age(ext, n_replicates),
        identification_by_parentage_and_age(ext, n_replicates),
        net_jewish_by_parentage_and_age(ext, n_replicates),
        age_standardized_identity_by_parentage(ext, n_replicates),
        age_specific_identity_contrasts(ext, n_replicates),
        age_identity_interaction_tests(ext, n_replicates),
        father_only_identity_decomposition(ext, n_replicates),
        father_only_current_religion(ext, n_replicates),
        attachment_exclusion_by_parentage(ext, n_replicates),
        father_minus_mother_contrasts(ext, n_replicates),
        participation_by_parentage(ext, n_replicates),
        pn_sizing(frames.screening, ext, frames.household, n_replicates),
    ]


def build_tables(
    frames: Frames, n_replicates: int = N_REPLICATES
) -> list[Table]:
    ext = frames.extended
    journal = build_journal_tables(frames, n_replicates)
    legacy = [
        composition_by_cohort(ext, "extended", n_replicates),
        composition_by_cohort(ext, "net_jewish", n_replicates),
        transmission_by_lineage(ext, n_replicates),
        pairing_by_lineage(ext, n_replicates),
        pairing_by_lineage_and_sex(ext, n_replicates),
        haredi_profile(ext, n_replicates),
    ]
    return journal + legacy


def write_tables(
    tables: list[Table],
    out_dir: Path | str = TABLES_DIR,
    rules_path: Path | str = RULES_PATH,
) -> list[Path]:
    """Write findings/tables/*.md — ONLY under a signed coding-rules doc.

    Checks the signature itself (never trusts the caller): under an
    unsigned doc it raises CitabilityError before touching the filesystem.
    """
    if not rules_signed(rules_path):
        raise CitabilityError(
            "docs/coding-rules.md is unsigned — estimates are NONCITABLE; "
            "refusing to write files (stdout only)"
        )
    version = rules_version(rules_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for table in tables:
        path = out_dir / f"{table.table_id}.md"
        path.write_text(render_table(table, version, signed=True) + "\n")
        paths.append(path)
    return paths


def main() -> int:
    signed = rules_signed()
    version = rules_version()
    tables = build_tables(Frames())
    if signed:
        paths = write_tables(tables)
        print(f"coding-rules v{version} SIGNED — wrote {len(paths)} tables:")
        for path in paths:
            print(f"  {path}")
    else:
        print(UNSIGNED_ESTIMATES_BANNER)
        for table in tables:
            print()
            print(render_table(table, version, signed=False))
        print()
        print(UNSIGNED_ESTIMATES_BANNER)
        print("No files written: docs/coding-rules.md is unsigned.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
