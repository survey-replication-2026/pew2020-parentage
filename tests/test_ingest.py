"""Ingest-layer tests. NO microdata: synthetic fixtures only."""
from __future__ import annotations

import math

import pandas as pd
import pytest

from naso.ingest import (
    BOTH,
    F_ONLY,
    MJ,
    M_ONLY,
    NONE_REPORTED,
    NZ,
    PJ,
    PN,
    REMOTE,
    UL,
    UNCLEAR_PARENTAGE,
    ZR,
    IngestError,
    JackknifeEstimate,
    classify_frame,
    classify_lineage,
    classify_parentage,
    ident_j,
    jewish_self_identification_flags,
    jackknife_se,
    replicate_columns,
    screener_bgn_mask,
    unweighted_class_counts,
    validate_weights,
    weighted_share,
    weighted_total,
)

JPARENTS_CODES = (1, 2, 3, 4, 10, 11, 50, 99)
IDENTIFYING = (1, 2)  # JEWISHCAT: Jews by religion / of no religion
NON_IDENTIFYING = (3, 4)  # Jewish background / affinity


def expected_class(jparents: int, jewishcat: int) -> tuple[str, str | None]:
    """Truth table transcribed independently from coding-rules §1.2/§1.3a."""
    if jparents in (1, 3):
        return MJ, ("MJ-I" if jewishcat in IDENTIFYING else "MJ-N")
    if jparents == 2:
        return (PJ, None) if jewishcat in IDENTIFYING else (PN, None)
    if jparents == 11:
        return ZR, None
    if jparents in (10, 50, 99):
        return UL, None
    return NZ, None  # jparents == 4


class TestClassification:
    @pytest.mark.parametrize("jparents", JPARENTS_CODES)
    @pytest.mark.parametrize("jewishcat", IDENTIFYING + NON_IDENTIFYING)
    def test_truth_table_every_combo(self, jparents, jewishcat):
        assert classify_lineage(jparents, jewishcat) == expected_class(
            jparents, jewishcat
        )

    @pytest.mark.parametrize("jewishcat", [0, 5, 99])
    def test_jewishcat_outside_rules_raises(self, jewishcat):
        # Extended value labels include 5 = "not Jewish in any way", but
        # coding-rules §1.1 defines IDENT_J only for 1-4.
        with pytest.raises(IngestError):
            classify_lineage(1, jewishcat)

    @pytest.mark.parametrize("jparents", [0, 5, 12, 98])
    def test_jparents_outside_codebook_raises(self, jparents):
        with pytest.raises(IngestError):
            classify_lineage(jparents, 1)

    def test_ident_j(self):
        assert [ident_j(c) for c in (1, 2, 3, 4)] == [True, True, False, False]

    def test_direct_self_identification_reconstructs_questionnaire_flags(self):
        df = pd.DataFrame(
            {
                "RELIGMOD": [5, 12, 14, 14, 99, None],
                "RELCONSIDER_A": [None, 1, 1, 2, 99, None],
                "JEWISHCAT": [1, 2, 3, 3, 4, 3],
            }
        )
        out = jewish_self_identification_flags(df)
        assert list(out["religious_jewish_identification"]) == [
            True,
            False,
            True,
            True,
            False,
            False,
        ]
        assert list(out["aside_jewish_identification"]) == [
            False,
            True,
            True,
            False,
            False,
            False,
        ]
        assert list(out["any_self_identifies"]) == [
            True,
            True,
            True,
            True,
            True,
            False,
        ]

    def test_direct_self_identification_requires_both_source_columns(self):
        with pytest.raises(IngestError, match="needs columns"):
            jewish_self_identification_flags(pd.DataFrame({"RELIGMOD": [5]}))

    @pytest.mark.parametrize(
        ("jparents", "expected"),
        [
            (1, M_ONLY),
            (2, F_ONLY),
            (3, BOTH),
            (11, REMOTE),
            (10, UNCLEAR_PARENTAGE),
            (50, UNCLEAR_PARENTAGE),
            (99, UNCLEAR_PARENTAGE),
            (4, NONE_REPORTED),
        ],
    )
    def test_parentage_truth_table(self, jparents, expected):
        assert classify_parentage(jparents) == expected

    def test_parentage_does_not_embed_identification(self):
        assert classify_parentage(2) == F_ONLY
        assert classify_lineage(2, 1)[0] == PJ
        assert classify_lineage(2, 3)[0] == PN

    def test_classify_frame(self):
        df = pd.DataFrame(
            {
                "JPARENTS": [1, 3, 2, 2, 11, 10, 4, 99],
                "JEWISHCAT": [1, 4, 2, 3, 1, 2, 4, 1],
            }
        )
        out = classify_frame(df)
        assert list(out["lineage_class"]) == [MJ, MJ, PJ, PN, ZR, UL, NZ, UL]
        assert list(out["parentage_class"]) == [
            M_ONLY,
            BOTH,
            F_ONLY,
            F_ONLY,
            REMOTE,
            UNCLEAR_PARENTAGE,
            NONE_REPORTED,
            UNCLEAR_PARENTAGE,
        ]
        assert list(out["mj_subflag"])[:2] == ["MJ-I", "MJ-N"]
        assert list(out["mj_subflag"])[2:] == [None] * 6
        assert list(out["ident_j"]) == [
            True, False, True, False, True, True, False, True,
        ]

    def test_classify_frame_rejects_missing(self):
        df = pd.DataFrame({"JPARENTS": [1, None], "JEWISHCAT": [1, 2]})
        with pytest.raises(IngestError, match="missing"):
            classify_frame(df)

    def test_unweighted_class_counts_include_empty_classes(self):
        df = pd.DataFrame({"JPARENTS": [1, 2, 2], "JEWISHCAT": [1, 1, 3]})
        counts = unweighted_class_counts(classify_frame(df))
        assert counts == {MJ: 1, PJ: 1, PN: 1, ZR: 0, UL: 0, NZ: 0}


class TestScreenerBgn:
    def test_bgn_pool_rules(self):
        df = pd.DataFrame(
            {
                #           in   relig=5  considers  raised=2  raised NaN  refused
                "RELIGMOD": [12, 5, 12, 2, 1, 2, None],
                "RELCONSIDER_A": [2, None, 1, 2, 2, 2, 2],
                "RELRAISED_A": [1, None, None, 2, None, 99, 1],
            }
        )
        assert list(screener_bgn_mask(df)) == [
            True,   # cleaned non-Jewish religion, not considering, raised/parent
            False,  # Jewish by religion (skip pattern)
            False,  # considers self Jewish aside from religion
            False,  # not raised / no Jewish parent
            False,  # RELRAISED_A missing
            False,  # RELRAISED_A refused
            True,   # RELIGMOD missing still satisfies != 5
        ]

    def test_jewish_combination_codes_count_as_not_jewish_by_religion(self):
        # §2.3(i) is exactly "cleaned RELIGMOD != 5": volunteered Jewish
        # combinations (14-17) are NOT excluded by the sizing rule.
        df = pd.DataFrame(
            {"RELIGMOD": [14], "RELCONSIDER_A": [2], "RELRAISED_A": [1]}
        )
        assert list(screener_bgn_mask(df)) == [True]


def _frame_with_replicates(values, weights, replicate_deltas):
    """Tiny frame with a base weight W and len(replicate_deltas) replicates."""
    df = pd.DataFrame({"x": values, "W": weights})
    for i, delta in enumerate(replicate_deltas, start=1):
        df[f"W{i}"] = [w + delta for w in weights]
    return df


class TestJackknife:
    def test_replicate_columns(self):
        assert replicate_columns("W", 3) == ["W1", "W2", "W3"]

    def test_validate_weights_raises_on_missing_replicate(self):
        df = pd.DataFrame({"W": [1.0], "W1": [1.0]})
        with pytest.raises(IngestError, match="missing"):
            validate_weights(df, "W", n_replicates=2)

    def test_jackknife_se_known_answer(self):
        # R=4, default multiplier (R-1)/R = 0.75; deviations +-0.1 each:
        # var = 0.75 * 4 * 0.01 = 0.03
        se = jackknife_se(0.5, [0.4, 0.6, 0.4, 0.6])
        assert se == pytest.approx(math.sqrt(0.03))

    def test_jackknife_se_explicit_multiplier(self):
        se = jackknife_se(1.0, [2.0, 0.0], multiplier=1.0)
        assert se == pytest.approx(math.sqrt(2.0))

    def test_jackknife_se_defaults_to_replicate_mean_centering(self):
        # The Pew codebook's Stata command omits `mse`, so the default center
        # is the replicate mean (1.5), not the deliberately different point 0.
        se = jackknife_se(0.0, [1.0, 2.0], multiplier=1.0)
        assert se == pytest.approx(math.sqrt(0.5))

    def test_jackknife_se_mse_form_is_explicit_opt_in(self):
        se = jackknife_se(0.0, [1.0, 2.0], multiplier=1.0, mse=True)
        assert se == pytest.approx(math.sqrt(5.0))

    def test_jackknife_se_requires_replicates(self):
        with pytest.raises(IngestError):
            jackknife_se(0.5, [])

    def test_weighted_total_point_and_ci(self):
        df = _frame_with_replicates(
            values=[1, 1, 0], weights=[2.0, 3.0, 5.0], replicate_deltas=[0.5, -0.5]
        )
        mask = df["x"].eq(1)
        est = weighted_total(df, mask, "W", n_replicates=2, t_crit=2.0)
        assert est.point == pytest.approx(5.0)
        # replicates: 6.0 and 4.0 -> var = 1/2 * (1 + 1) = 1, se = 1
        assert est.se == pytest.approx(1.0)
        assert (est.ci_low, est.ci_high) == (pytest.approx(3.0), pytest.approx(7.0))
        assert est.n_unweighted == 2
        assert est.n_replicates == 2

    def test_weighted_share_point(self):
        df = _frame_with_replicates(
            values=[1, 0, 0], weights=[1.0, 1.0, 2.0], replicate_deltas=[0.0, 0.0]
        )
        est = weighted_share(df, df["x"].eq(1), "W", n_replicates=2)
        assert est.point == pytest.approx(0.25)
        assert est.se == pytest.approx(0.0)
        assert est.n_unweighted == 3

    def test_weighted_share_with_denominator_mask(self):
        df = _frame_with_replicates(
            values=[1, 0, 2], weights=[1.0, 3.0, 6.0], replicate_deltas=[0.0]
        )
        denom = df["x"].isin([0, 1])
        est = weighted_share(df, df["x"].eq(1), "W", denom, n_replicates=1)
        assert est.point == pytest.approx(0.25)
        assert est.n_unweighted == 2

    def test_weighted_share_numerator_outside_denominator_raises(self):
        df = _frame_with_replicates([1, 0], [1.0, 1.0], [0.0])
        with pytest.raises(IngestError, match="outside"):
            weighted_share(df, df["x"].eq(1), "W", df["x"].eq(0), n_replicates=1)

    def test_scaled(self):
        est = JackknifeEstimate(
            point=0.5, se=0.1, ci_low=0.3, ci_high=0.7,
            n_unweighted=10, n_replicates=2,
        )
        pct = est.scaled(100)
        assert (pct.point, pct.se, pct.ci_low, pct.ci_high) == (50, 10, 30, 70)
        assert pct.n_unweighted == 10  # n never rescales
