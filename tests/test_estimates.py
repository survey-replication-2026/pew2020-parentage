"""Estimates-layer tests. NO microdata: synthetic Extended-like frames."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import f as f_distribution

from naso.estimates import (
    COMPLEMENT,
    FLAG,
    FLAG_TEXT,
    OK,
    POOLABLE_CLASSES,
    SUPPRESSED,
    Bounds,
    Cell,
    CitabilityError,
    Row,
    SurveyFTest,
    Table,
    _age_interaction_test,
    age_identity_interaction_tests,
    age_specific_identity_contrasts,
    age_standardized_identity_by_parentage,
    apply_complement,
    attachment_exclusion_by_parentage,
    composition_by_cohort,
    decide_pooling,
    father_minus_mother_contrasts,
    father_only_share_exactly_one_by_age,
    father_only_identity_decomposition,
    father_only_current_religion,
    format_cell,
    haredi_profile,
    identification_by_parentage_and_age,
    make_cell,
    net_jewish_by_parentage_and_age,
    pairing_by_lineage,
    pairing_by_lineage_and_sex,
    parentage_population,
    participation_by_parentage,
    pn_sizing,
    pooling_ladder,
    render_table,
    rules_version,
    suppression_status,
    transmission_by_lineage,
    write_tables,
)
from naso.ingest import (
    BOTH,
    F_ONLY,
    M_ONLY,
    IngestError,
    JackknifeEstimate,
    MJ,
    NZ,
    PJ,
    PN,
    REMOTE,
    UL,
    ZR,
)

N_REPS = 2


def _with_replicates(df: pd.DataFrame, weight: str) -> pd.DataFrame:
    """Zero-variance replicate weights: CIs collapse onto the point."""
    for i in range(1, N_REPS + 1):
        df[f"{weight}{i}"] = df[weight]
    return df


def ext_frame(*blocks: tuple[int, dict]) -> pd.DataFrame:
    """Build a synthetic Extended-like frame from (count, row-dict) blocks."""
    rows = []
    for count, row in blocks:
        rows.extend([dict(row)] * count)
    df = pd.DataFrame(rows)
    if "RELIGMOD" not in df:
        df["RELIGMOD"] = df["JEWISHCAT"].map(
            {1: 5, 2: 17, 3: 12, 4: 12}
        )
    if "RELCONSIDER_A" not in df:
        df["RELCONSIDER_A"] = df["JEWISHCAT"].map(
            {1: None, 2: None, 3: 2, 4: 1}
        )
    df["EXTWEIGHT"] = 1.0
    return _with_replicates(df, "EXTWEIGHT")


def _estimate(point: float, n: int = 500) -> JackknifeEstimate:
    return JackknifeEstimate(
        point=point, se=0.0, ci_low=point, ci_high=point,
        n_unweighted=n, n_replicates=N_REPS,
    )


class TestSuppressionMechanics:
    @pytest.mark.parametrize(
        ("n", "status"),
        [(0, SUPPRESSED), (29, SUPPRESSED), (30, FLAG), (99, FLAG),
         (100, OK), (5000, OK)],
    )
    def test_thresholds(self, n, status):
        assert suppression_status(n) == status
        assert make_cell(_estimate(1.0), "%", n).status == status

    def test_lone_suppressed_cell_takes_a_complement(self):
        cells = [
            make_cell(_estimate(0.5), "%", 120),
            make_cell(_estimate(0.2), "%", 10),   # suppressed
            make_cell(_estimate(0.2), "%", 31),   # smallest survivor
            make_cell(_estimate(0.1), "%", 40),
        ]
        out = apply_complement(cells)
        assert [c.status for c in out] == [OK, SUPPRESSED, COMPLEMENT, FLAG]

    def test_two_suppressed_cells_need_no_complement(self):
        cells = [
            make_cell(_estimate(0.5), "%", 120),
            make_cell(_estimate(0.2), "%", 10),
            make_cell(_estimate(0.2), "%", 5),
        ]
        assert [c.status for c in apply_complement(cells)] == [
            OK, SUPPRESSED, SUPPRESSED,
        ]

    def test_no_suppressed_cells_no_complement(self):
        cells = [make_cell(_estimate(0.5), "%", 120)] * 3
        assert all(c.status == OK for c in apply_complement(cells))

    def test_suppressed_value_never_rendered(self):
        cell = make_cell(_estimate(43.21), "%", 12)
        text = format_cell(cell)
        assert "43.2" not in text
        assert text == "suppressed (n < 30)"
        assert "12" not in text

    def test_suppressed_note_cannot_leak_constituent_counts(self):
        cell = make_cell(
            _estimate(43.21), "%", 12, note="first 12/50; second 20/60"
        )
        assert format_cell(cell) == "suppressed (n < 30)"

    def test_flagged_cell_carries_caution_text(self):
        assert FLAG_TEXT in format_cell(make_cell(_estimate(50.0), "%", 45))

    def test_ok_cell_shows_point_ci_and_n(self):
        cell = make_cell(_estimate(50.0, n=400), "%", 200)
        assert format_cell(cell) == "50.0% [50.0, 50.0] (n=200/400)"

    def test_f_test_cell_shows_test_df_p_and_base(self):
        test = SurveyFTest(
            statistic=14.02,
            numerator_df=3,
            denominator_df=92,
            p_value=1.3301e-7,
            n_unweighted=1046,
            n_replicates=100,
        )
        assert format_cell(make_cell(test, "F", 120)) == (
            "F(3, 92)=14.02, p=1.33e-07 (n=1046)"
        )


# A synthetic frame engineered so that, in cohort 1:
#   MJ = 120 (100 MJ-I + 20 MJ-N), PJ = 40, PN = 10 (suppressed),
#   ZR = 31 (complement victim), UL = 32, NZ = 33.
COHORT1 = (
    (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1)),   # MJ-I
    (20, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1)),    # MJ-N
    (40, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1)),    # PJ
    (10, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1)),    # PN
    (31, dict(JPARENTS=11, JEWISHCAT=2, AGE4CAT=1)),   # ZR
    (32, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1)),   # UL
    (33, dict(JPARENTS=4, JEWISHCAT=1, AGE4CAT=1)),    # NZ
)
COHORT_REST = tuple(
    (120, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=age)) for age in (2, 3, 4)
)


class TestCompositionByCohort:
    @pytest.fixture
    def ext(self):
        return ext_frame(*COHORT1, *COHORT_REST)

    def test_columns_and_rows(self, ext):
        table = composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        assert table.columns == (
            "MJ", "MJ-I", "MJ-N", "PJ", "PN", "ZR", "UL", "NZ",
        )
        assert [r.label for r in table.rows] == [
            "All adults", "18-29", "30-49", "50-64", "65+",
        ]

    def test_cohort_shares_and_ns(self, ext):
        table = composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        row = dict(zip(table.columns, table.rows[1].cells, strict=True))
        assert row["MJ"].value.point == pytest.approx(100 * 120 / 266)
        assert row["MJ"].n_suppress == 120
        assert row["MJ"].value.n_unweighted == 266  # reporting base
        assert row["PJ"].value.point == pytest.approx(100 * 40 / 266)

    def test_cohort_suppression_and_complement(self, ext):
        table = composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        row = dict(zip(table.columns, table.rows[1].cells, strict=True))
        # PN (n=10) no longer suppresses outright: the §4.2 ladder pools
        # it (adjacent cohorts and all-adults still thin, then PJ + PN
        # passes at n=50). The pooled cell hides PN's own row share, so
        # it still takes the smallest survivor (ZR) as complement.
        assert row["PN"].pool_label == (
            "PJ + PN (P, all patrilineal-descent), all adults"
        )
        assert row["PN"].n_suppress == 50           # pooled n
        assert row["PN"].status == FLAG             # 30 <= 50 < 100
        assert row["ZR"].status == COMPLEMENT       # smallest survivor, n=31
        assert row["UL"].status == FLAG             # n=32
        assert row["MJ"].status == OK

    def test_mj_subsplit_pair_complement(self, ext):
        # MJ-N (n=20) suppressed; its pair partner MJ-I must go with it,
        # or MJ-N is recoverable from the published MJ margin.
        table = composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        row = dict(zip(table.columns, table.rows[1].cells, strict=True))
        assert row["MJ-N"].status == SUPPRESSED
        assert row["MJ-I"].status == COMPLEMENT

    def test_net_jewish_base_excludes_pn_and_split(self, ext):
        table = composition_by_cohort(ext, "net_jewish", n_replicates=N_REPS)
        assert table.columns == ("MJ", "PJ", "ZR", "UL", "NZ")
        # cohort-1 net-Jewish base: 100 MJ-I + 40 PJ + 31 ZR + 32 UL + 33 NZ
        row = dict(zip(table.columns, table.rows[1].cells, strict=True))
        assert row["MJ"].value.point == pytest.approx(100 * 100 / 236)
        assert any("structurally absent" in n for n in table.notes)

    def test_unknown_base_rejected(self, ext):
        with pytest.raises(ValueError, match="base"):
            composition_by_cohort(ext, "bogus", n_replicates=N_REPS)

    def test_age_no_answer_counts_in_all_adults_only(self):
        ext = ext_frame(
            (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1)),
            (50, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=999)),
        )
        table = composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        all_row = dict(zip(table.columns, table.rows[0].cells, strict=True))
        cohort1 = dict(zip(table.columns, table.rows[1].cells, strict=True))
        assert all_row["PJ"].value.point == pytest.approx(100 * 50 / 150)
        assert cohort1["MJ"].value.point == pytest.approx(100.0)
        # PJ x 18-29 is empty (n=0): the §4.2 ladder collapses it to the
        # all-adults base — which, like the All-adults row, includes the
        # AGE4CAT no-answer respondents (n=50, base 150).
        assert cohort1["PJ"].pool_label == "all adults"
        assert cohort1["PJ"].n_suppress == 50
        assert cohort1["PJ"].value.point == pytest.approx(100 * 50 / 150)
        assert cohort1["PJ"].value.n_unweighted == 150


class TestPoolingLadderSequence:
    """The §4.2 ladder itself: rung order, adjacency, the MJ boundary."""

    def test_cohort_cell_ladder_order(self):
        rungs = pooling_ladder(PN, 3)
        assert [r.label for r in rungs] == [
            "50-64 + 65+",
            "all adults",
            "PJ + PN (P, all patrilineal-descent), all adults",
            "PJ + PN + ZR (non-matrilineal zera Yisrael), all adults "
            "— last resort",
        ]
        assert rungs[0].classes == (PN,)
        assert rungs[0].cohort_codes == (3, 4)
        assert rungs[1].cohort_codes is None
        assert rungs[2].classes == (PJ, PN)
        assert rungs[3].classes == (PJ, PN, ZR)

    @pytest.mark.parametrize(
        ("cohort", "codes"),
        [(1, (1, 2)), (2, (1, 2)), (3, (3, 4)), (4, (3, 4))],
    )
    def test_only_adjacent_cohorts_pool(self, cohort, codes):
        assert pooling_ladder(PJ, cohort)[0].cohort_codes == codes

    def test_zr_pools_with_p_only_as_last_resort(self):
        rungs = pooling_ladder(ZR, 1)
        assert [r.classes for r in rungs] == [
            (ZR,), (ZR,), (PJ, PN, ZR),
        ]
        assert "last resort" in rungs[-1].label

    def test_all_adults_cell_skips_cohort_rungs(self):
        assert [r.classes for r in pooling_ladder(PN, None)] == [
            (PJ, PN), (PJ, PN, ZR),
        ]

    def test_matrilineal_patrilineal_boundary_never_crossed(self):
        with pytest.raises(ValueError, match="MJ"):
            pooling_ladder(MJ, 1)
        for cls in POOLABLE_CLASSES:
            for cohort in (None, 1, 2, 3, 4):
                for rung in pooling_ladder(cls, cohort):
                    assert MJ not in rung.classes

    @pytest.mark.parametrize("cls", [UL, NZ])
    def test_non_lineage_classes_are_not_poolable(self, cls):
        with pytest.raises(ValueError, match="4.2"):
            pooling_ladder(cls, 1)


class TestDecidePooling:
    """§4.2 rule 4: decisions on unweighted n only, logged with the
    triggering n. `decide_pooling` only ever sees a count callable."""

    def test_walks_full_ladder_on_counts_alone_in_order(self):
        counts = {
            ((PN,), (3,)): 10,
            ((PN,), (3, 4)): 15,
            ((PN,), None): 20,
            ((PJ, PN), None): 25,
            ((PJ, PN, ZR), None): 31,
        }
        calls: list[tuple] = []

        def count(classes, codes):
            calls.append((classes, codes))
            return counts[(classes, codes)]

        decision = decide_pooling(PN, 3, "50-64", count)
        assert calls == list(counts)  # exact pre-registered order
        assert not decision.suppressed
        assert decision.rung.classes == (PJ, PN, ZR)
        assert decision.n_original == 10
        assert decision.n_final == 31
        assert any("n < 30" in line for line in decision.log)
        assert all("n=10" not in line for line in decision.log)
        assert any("n=31 >= 30" in line for line in decision.log)

    def test_stops_at_first_passing_rung(self):
        def count(classes, codes):
            return {((PN,), (1,)): 12, ((PN,), (1, 2)): 30}[(classes, codes)]

        decision = decide_pooling(PN, 1, "18-29", count)
        assert decision.rung.label == "18-29 + 30-49"
        assert decision.n_final == 30
        assert not decision.suppressed

    def test_no_pooling_when_cell_passes_outright(self):
        decision = decide_pooling(PN, 1, "18-29", lambda classes, codes: 30)
        assert decision.rung is None
        assert not decision.suppressed
        assert decision.log == ()

    def test_exhausted_ladder_suppresses(self):
        decision = decide_pooling(ZR, 2, "30-49", lambda classes, codes: 5)
        assert decision.suppressed
        assert decision.rung is None
        assert decision.n_original == 5
        assert any("ladder exhausted" in line for line in decision.log)


def _pool_ext_frame(pn_by_age: dict[int, int]) -> pd.DataFrame:
    """Per cohort: MJ-I 100, PJ 60, ZR 40, UL 40, NZ 40 + PN as given."""
    blocks = []
    for age in (1, 2, 3, 4):
        blocks += [
            (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=age)),
            (60, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=age)),
            (pn_by_age[age], dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=age)),
            (40, dict(JPARENTS=11, JEWISHCAT=2, AGE4CAT=age)),
            (40, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=age)),
            (40, dict(JPARENTS=4, JEWISHCAT=1, AGE4CAT=age)),
        ]
    return ext_frame(*blocks)


class TestCompositionPooling:
    """The ladder wired into composition_by_cohort on synthetic frames."""

    @pytest.fixture
    def ext(self):
        # PN thin in 50-64 (20) and 65+ (15); adjacent pool passes at 35.
        return _pool_ext_frame({1: 35, 2: 35, 3: 20, 4: 15})

    def _rows(self, table: Table) -> dict[str, dict[str, Cell]]:
        return {
            r.label: dict(zip(table.columns, r.cells, strict=True))
            for r in table.rows
        }

    def test_thin_cell_pools_with_neighbor_and_passes(self, ext):
        rows = self._rows(
            composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        )
        for label in ("50-64", "65+"):
            cell = rows[label]["PN"]
            assert cell.pool_label == "50-64 + 65+"
            assert cell.n_suppress == 35            # pooled numerator n
            assert cell.status == FLAG              # 30 <= 35 < 100
            # pooled share of the POOLED base (280 + PN per cohort):
            assert cell.value.point == pytest.approx(100 * 35 / 595)
            assert cell.value.n_unweighted == 595
        # untouched cells stay at original granularity
        assert rows["18-29"]["PN"].pool_label == ""
        assert rows["All adults"]["PN"].status == OK  # n=105

    def test_pooled_cell_takes_a_row_complement(self, ext):
        # A pooled cell hides its own row-level share, which would
        # otherwise be recoverable from the row's 100% margin (§4.2.5).
        rows = self._rows(
            composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        )
        row = rows["50-64"]
        assert row["PN"].pool_label
        assert row["ZR"].status == COMPLEMENT  # smallest survivor, n=40

    def test_pooling_log_hides_subthreshold_counts(self, ext):
        table = composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        log = "\n".join(table.pooling_log)
        assert "PN x 50-64: n < 30" in log
        assert "PN x 65+: n < 30" in log
        assert "n=20" not in log
        assert "n=15" not in log
        assert "pooled to '50-64 + 65+': n=35 >= 30" in log
        rendered = render_table(table, "0.1-draft", signed=False)
        assert "Pooling log" in rendered
        assert "PN x 50-64: n < 30" in rendered

    def test_exhausted_ladder_suppresses_without_weighted_value(self):
        # PJ/PN/ZR are 2 per cohort: every rung fails, including the
        # last resort (PJ + PN + ZR = 24 < 30 over all adults).
        blocks = []
        for age in (1, 2, 3, 4):
            blocks += [
                (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=age)),
                (2, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=age)),   # PJ
                (2, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=age)),   # PN
                (2, dict(JPARENTS=11, JEWISHCAT=2, AGE4CAT=age)),  # ZR
                (100, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=age)),
                (100, dict(JPARENTS=4, JEWISHCAT=1, AGE4CAT=age)),
            ]
        table = composition_by_cohort(
            ext_frame(*blocks), "extended", n_replicates=N_REPS
        )
        rows = self._rows(table)
        for cls in (PJ, PN, ZR):
            cell = rows["18-29"][cls]
            assert cell.status == SUPPRESSED
            assert cell.value is None       # weighted value never computed
            assert cell.n_suppress == 2     # the original cell's n
            assert cell.pool_label == ""
            assert "§4.2" in cell.note
        assert any(
            "last resort" in line and "n < 30" in line
            for line in table.pooling_log
        )
        assert any(
            "ladder exhausted — suppress" in line
            for line in table.pooling_log
        )

    def test_pooling_decided_before_any_weighted_computation(
        self, ext, monkeypatch
    ):
        # §4.2 rule 4 sentinel: every decide_pooling call must complete
        # before the FIRST weighted_share call — weighted values do not
        # exist while pooling is being decided.
        import naso.estimates as est

        events: list[str] = []
        real_share, real_decide = est.weighted_share, est.decide_pooling
        monkeypatch.setattr(
            est,
            "weighted_share",
            lambda *a, **k: events.append("weighted")
            or real_share(*a, **k),
        )
        monkeypatch.setattr(
            est,
            "decide_pooling",
            lambda *a, **k: events.append("decide")
            or real_decide(*a, **k),
        )
        est.composition_by_cohort(ext, "extended", n_replicates=N_REPS)
        assert "decide" in events and "weighted" in events
        last_decide = max(i for i, e in enumerate(events) if e == "decide")
        first_weighted = min(
            i for i, e in enumerate(events) if e == "weighted"
        )
        assert last_decide < first_weighted

    def test_pooled_cell_label_formatting(self):
        cell = make_cell(
            _estimate(12.5, n=600), "%", 45, pool_label="50-64 + 65+"
        )
        text = format_cell(cell)
        assert text.startswith(
            "pooled [50-64 + 65+] 12.5% [12.5, 12.5] (n=45/600)"
        )
        assert FLAG_TEXT in text  # pooled n in [30, 100) still flags


class TestPostRegistrationParentageTables:
    @pytest.fixture
    def ext(self):
        def row(jparents, jewishcat, positive):
            return dict(
                JPARENTS=jparents,
                JEWISHCAT=jewishcat,
                AGE4CAT=1,
                BELONG=1 if positive else 4,
                FUTUREJS_A=1 if positive else 4,
                PARTLESS_F=1 if positive else 2,
                PARTLESS_I=2,
                ATTEND1=4 if positive else 6,
                MEMSYN1=1 if positive else 2,
                RITUAL=1 if positive else 2,
            )

        return ext_frame(
            (60, row(1, 1, True)),
            (40, row(1, 1, False)),
            (100, row(1, 3, False)),
            (50, row(2, 1, True)),
            (50, row(2, 1, False)),
            (100, row(2, 3, False)),
            (90, row(3, 1, True)),
            (10, row(3, 1, False)),
            (50, row(3, 3, False)),
            (40, row(11, 1, True)),
            (60, row(11, 3, False)),
        )

    @staticmethod
    def _rows(table: Table) -> dict[str, tuple[Cell, ...]]:
        return {row.label: row.cells for row in table.rows}

    def test_parentage_keeps_mother_only_and_both_separate(self, ext):
        rows = self._rows(
            parentage_population(ext, n_replicates=N_REPS, scale=1.0)
        )
        assert rows[M_ONLY][0].value.point == pytest.approx(200.0)
        assert rows[F_ONLY][0].value.point == pytest.approx(200.0)
        assert rows[BOTH][0].value.point == pytest.approx(150.0)
        assert rows[M_ONLY][2].value.point == pytest.approx(50.0)
        assert rows[F_ONLY][2].value.point == pytest.approx(50.0)
        assert rows[BOTH][2].value.point == pytest.approx(100 / 150 * 100)
        assert rows[M_ONLY][3].value.point == pytest.approx(50.0)
        assert rows[F_ONLY][3].value.point == pytest.approx(50.0)

    def test_parentage_shares_apply_complement_suppression(self):
        ext = ext_frame(
            (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1)),
            (100, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1)),
            (100, dict(JPARENTS=3, JEWISHCAT=1, AGE4CAT=1)),
            (10, dict(JPARENTS=11, JEWISHCAT=1, AGE4CAT=1)),
            (100, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1)),
            (100, dict(JPARENTS=4, JEWISHCAT=1, AGE4CAT=1)),
        )
        rows = self._rows(
            parentage_population(ext, n_replicates=N_REPS, scale=1.0)
        )
        assert rows[REMOTE][1].status == SUPPRESSED
        assert rows[M_ONLY][1].status == COMPLEMENT
        assert rows[M_ONLY][0].status == COMPLEMENT
        assert rows[REMOTE][2].status == SUPPRESSED
        assert rows[M_ONLY][2].status == COMPLEMENT
        assert rows[REMOTE][3].status == SUPPRESSED
        assert rows[M_ONLY][3].status == COMPLEMENT

    def test_exactly_one_parent_share_uses_only_mother_and_father(self, ext):
        table = father_only_share_exactly_one_by_age(
            ext, n_replicates=N_REPS
        )
        assert table.rows[0].cells[0].value.point == pytest.approx(50.0)

    def test_identification_is_within_parentage_denominator(self, ext):
        table = identification_by_parentage_and_age(
            ext, n_replicates=N_REPS
        )
        all_adults = table.rows[0].cells
        assert all_adults[0].value.point == pytest.approx(50.0)
        assert all_adults[1].value.point == pytest.approx(50.0)
        assert all_adults[2].value.point == pytest.approx(100 / 150 * 100)

        net_table = net_jewish_by_parentage_and_age(
            ext, n_replicates=N_REPS
        )
        net_all = net_table.rows[0].cells
        assert net_all[0].value.point == pytest.approx(50.0)
        assert net_all[1].value.point == pytest.approx(50.0)

    def test_outcome_universes_are_current_identifiers(self, ext):
        attachment = self._rows(
            attachment_exclusion_by_parentage(ext, n_replicates=N_REPS)
        )
        participation = self._rows(
            participation_by_parentage(ext, n_replicates=N_REPS)
        )
        assert attachment[M_ONLY][0].value.point == pytest.approx(60.0)
        assert attachment[F_ONLY][0].value.point == pytest.approx(50.0)
        assert attachment[BOTH][0].value.point == pytest.approx(90.0)
        assert attachment[M_ONLY][2].value.point == pytest.approx(60.0)
        assert participation[F_ONLY][0].value.point == pytest.approx(50.0)

    def test_father_minus_mother_contrasts(self, ext):
        table = father_minus_mother_contrasts(ext, n_replicates=N_REPS)
        cells = table.rows[0].cells
        assert cells[0].value.point == pytest.approx(0.0)
        assert cells[1].value.point == pytest.approx(0.0)
        assert cells[2].value.point == pytest.approx(-10.0)
        assert cells[3].value.point == pytest.approx(-10.0)
        assert cells[4].value.point == pytest.approx(-10.0)
        assert "first 50/100; second 60/100" in cells[2].note

    def test_father_only_decomposition_partitions_group(self, ext):
        table = father_only_identity_decomposition(
            ext, n_replicates=N_REPS, scale=1.0
        )
        rows = self._rows(table)
        assert rows["All father-only respondents"][0].value.point == 200.0
        assert rows[
            "Outside Pew net-Jewish categories (subtotal)"
        ][0].value.point == 100.0
        assert rows["Inside Pew net-Jewish categories"][0].value.point == 100.0
        assert rows[
            "Outside net-Jewish categories but meets affirmative "
            "reconstruction"
        ][0].value.point == 0.0
        assert rows[
            "Outside both the net-Jewish boundary and affirmative current "
            "self-identification"
        ][0].value.point == 100.0

    def test_father_only_current_religion_is_exhaustive(self):
        ext = ext_frame(
            (
                60,
                dict(
                    JPARENTS=2,
                    JEWISHCAT=3,
                    RELIGMOD=1,
                    RELCONSIDER_A=1,
                    AGE4CAT=1,
                ),
            ),
            (
                40,
                dict(
                    JPARENTS=2,
                    JEWISHCAT=3,
                    RELIGMOD=6,
                    RELCONSIDER_A=1,
                    AGE4CAT=1,
                ),
            ),
            (100, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1)),
        )
        rows = self._rows(
            father_only_current_religion(
                ext, n_replicates=N_REPS, scale=1.0
            )
        )
        christian = rows[
            "Explicitly Christian-linked present-religion code"
        ]
        residual = rows[
            "All other present-religion codes (exhaustive residual)"
        ]
        assert christian[0].value.point == pytest.approx(60.0)
        assert christian[1].value.point == pytest.approx(60.0)
        assert residual[0].value.point == pytest.approx(40.0)
        assert residual[1].value.point == pytest.approx(40.0)

    def test_father_only_current_religion_applies_complement_rule(self):
        ext = ext_frame(
            (
                20,
                dict(
                    JPARENTS=2,
                    JEWISHCAT=3,
                    RELIGMOD=1,
                    RELCONSIDER_A=1,
                    AGE4CAT=1,
                ),
            ),
            (
                80,
                dict(
                    JPARENTS=2,
                    JEWISHCAT=3,
                    RELIGMOD=6,
                    RELCONSIDER_A=1,
                    AGE4CAT=1,
                ),
            ),
        )
        rows = self._rows(
            father_only_current_religion(
                ext, n_replicates=N_REPS, scale=1.0
            )
        )
        statuses = [cell.status for row in rows.values() for cell in row]
        assert statuses == [SUPPRESSED, SUPPRESSED, COMPLEMENT, COMPLEMENT]

    def test_age_standardization_reports_both_identity_constructs(self):
        blocks = []
        for age in (1, 2, 3, 4):
            blocks.extend(
                [
                    (
                        40,
                        dict(
                            JPARENTS=1,
                            JEWISHCAT=1,
                            RELIGMOD=5,
                            RELCONSIDER_A=None,
                            AGE4CAT=age,
                        ),
                    ),
                    (
                        40,
                        dict(
                            JPARENTS=2,
                            JEWISHCAT=3,
                            RELIGMOD=12,
                            RELCONSIDER_A=1,
                            AGE4CAT=age,
                        ),
                    ),
                ]
            )
        table = age_standardized_identity_by_parentage(
            ext_frame(*blocks), n_replicates=N_REPS
        )
        direct, net = table.rows
        assert direct.cells[0].value.point == pytest.approx(100.0)
        assert direct.cells[1].value.point == pytest.approx(100.0)
        assert direct.cells[2].value.point == pytest.approx(0.0)
        assert net.cells[0].value.point == pytest.approx(100.0)
        assert net.cells[1].value.point == pytest.approx(0.0)
        assert net.cells[2].value.point == pytest.approx(-100.0)


def heterogeneous_age_frame(n_replicates: int = N_REPS) -> pd.DataFrame:
    """Eight fully observed cells with deliberately heterogeneous effects."""
    cell_specs = (
        # parent, age, base n, affirmative/net-positive n
        (1, 1, 200, 40),
        (1, 2, 200, 160),
        (1, 3, 100, 40),
        (1, 4, 100, 60),
        (2, 1, 300, 270),
        (2, 2, 300, 30),
        (2, 3, 100, 50),
        (2, 4, 100, 70),
    )
    blocks: list[tuple[int, dict]] = []
    for parent, age, base, positive in cell_specs:
        blocks.extend(
            [
                (
                    positive,
                    dict(JPARENTS=parent, JEWISHCAT=1, AGE4CAT=age),
                ),
                (
                    base - positive,
                    dict(JPARENTS=parent, JEWISHCAT=3, AGE4CAT=age),
                ),
            ]
        )
    frame = ext_frame(*blocks).drop(
        columns=[f"EXTWEIGHT{i}" for i in range(1, N_REPS + 1)]
    )
    replicates = pd.DataFrame(
        {
            f"EXTWEIGHT{i}": frame["EXTWEIGHT"]
            for i in range(1, n_replicates + 1)
        },
        index=frame.index,
    )
    return pd.concat([frame, replicates], axis=1)


def make_mother_age1_positive_cell_thin(frame: pd.DataFrame) -> pd.DataFrame:
    """Reduce the mother-only age-1 positive cell from 40 to 29."""
    out = frame.copy()
    candidates = out.index[
        out["JPARENTS"].eq(1)
        & out["AGE4CAT"].eq(1)
        & out["JEWISHCAT"].eq(1)
    ][:11]
    out.loc[candidates, "JEWISHCAT"] = 3
    out.loc[candidates, "RELIGMOD"] = 12
    out.loc[candidates, "RELCONSIDER_A"] = 2
    return out


class TestAgeHeterogeneityAnalysis:
    def test_saturated_standardization_averages_age_specific_rates(self):
        table = age_standardized_identity_by_parentage(
            heterogeneous_age_frame(), n_replicates=N_REPS
        )
        direct, net = table.rows
        # Pooled age weights are (5, 5, 2, 2) / 14. Saturated margins are
        # therefore 50.0% for mother only and 52.857...% for father only.
        for row in (direct, net):
            assert row.cells[0].value.point == pytest.approx(50.0)
            assert row.cells[1].value.point == pytest.approx(52.8571428571)
            assert row.cells[2].value.point == pytest.approx(2.8571428571)
        assert "Saturated direct standardization" in table.notes[1]

    def test_age_specific_contrasts_preserve_direction_changes(self):
        table = age_specific_identity_contrasts(
            heterogeneous_age_frame(), n_replicates=N_REPS
        )
        expected = [70.0, -70.0, 10.0, 10.0]
        assert [row.label for row in table.rows] == [
            "18-29", "30-49", "50-64", "65+",
        ]
        for row, difference in zip(table.rows, expected, strict=True):
            assert row.cells[0].value.point == pytest.approx(difference)
            assert row.cells[1].value.point == pytest.approx(difference)
            assert row.cells[0].value.ci_low == pytest.approx(difference)
            assert row.cells[0].status in (OK, FLAG)

    @staticmethod
    def _varied_replicates(n_replicates: int) -> pd.DataFrame:
        frame = heterogeneous_age_frame(n_replicates).drop(
            columns=[f"EXTWEIGHT{i}" for i in range(1, n_replicates + 1)]
        )
        rng = np.random.default_rng(20260714)
        replicates = pd.DataFrame(
            {
                f"EXTWEIGHT{i}": np.exp(
                    rng.normal(0.0, 0.08, size=len(frame))
                )
                for i in range(1, n_replicates + 1)
            },
            index=frame.index,
        )
        return pd.concat([frame, replicates], axis=1)

    def test_interaction_wald_covariance_df_and_f_tail(self):
        n_replicates = 12
        frame = self._varied_replicates(n_replicates)
        outcome = frame["JEWISHCAT"].isin([1, 2])
        test, release_n, counts = _age_interaction_test(
            frame, outcome, n_replicates
        )
        assert test.numerator_df == 3
        assert test.denominator_df == 4  # 11 design df - 7 model df
        assert test.n_replicates == n_replicates
        assert test.p_value == pytest.approx(
            f_distribution.sf(test.statistic, 3, 4)
        )
        assert release_n == min(counts) == 30

    def test_interaction_uses_92_denominator_df_for_100_replicates(self):
        frame = self._varied_replicates(100)
        outcome = frame["JEWISHCAT"].isin([1, 2])
        test, _, _ = _age_interaction_test(frame, outcome, 100)
        assert test.denominator_df == 92  # 99 design df - 7 model df

    def test_interaction_rejects_rank_deficient_replicate_covariance(self):
        frame = heterogeneous_age_frame(12)
        outcome = frame["JEWISHCAT"].isin([1, 2])
        with pytest.raises(IngestError, match="replicate covariance"):
            _age_interaction_test(frame, outcome, 12)

    def test_interaction_rejects_insufficient_residual_design_df(self):
        frame = heterogeneous_age_frame(7)
        outcome = frame["JEWISHCAT"].isin([1, 2])
        with pytest.raises(IngestError, match="no residual design"):
            _age_interaction_test(frame, outcome, 7)

    def test_interaction_table_marks_tests_as_exploratory(self):
        table = age_identity_interaction_tests(
            self._varied_replicates(12), n_replicates=12
        )
        assert all(
            isinstance(row.cells[0].value, SurveyFTest) for row in table.rows
        )
        assert any("exploratory and post hoc" in note for note in table.notes)

    def test_standardized_release_uses_thinnest_constituent_but_displays_total(self):
        frame = make_mother_age1_positive_cell_thin(
            heterogeneous_age_frame()
        )
        table = age_standardized_identity_by_parentage(
            frame, n_replicates=N_REPS
        )
        for row in table.rows:
            mother, father, difference = row.cells
            assert mother.n_suppress == 29
            assert mother.n_display == 289
            assert mother.status == SUPPRESSED
            assert father.n_suppress == 30
            assert father.n_display == 420
            assert difference.n_suppress == 29
            assert difference.status == SUPPRESSED
            assert "420/800" in format_cell(father)

        rendered = render_table(table, version="0.1", signed=True)
        assert "mother withheld; father 420/800" in rendered
        assert "mother 289/600" not in rendered
        assert "29/" not in rendered

    def test_suppressed_age_contrast_notes_withhold_constituent_counts(self):
        frame = make_mother_age1_positive_cell_thin(
            heterogeneous_age_frame()
        )
        table = age_specific_identity_contrasts(
            frame, n_replicates=N_REPS
        )
        assert all(cell.status == SUPPRESSED for cell in table.rows[0].cells)
        rendered = render_table(table, version="0.1", signed=True)
        assert "18-29 — Any current Jewish self-identification: counts withheld" in rendered
        assert "29/" not in rendered

    def test_suppressed_interaction_notes_withhold_constituent_counts(self):
        frame = make_mother_age1_positive_cell_thin(
            self._varied_replicates(12)
        )
        table = age_identity_interaction_tests(frame, n_replicates=12)
        assert all(row.cells[0].status == SUPPRESSED for row in table.rows)
        rendered = render_table(table, version="0.1", signed=True)
        assert "Any current Jewish self-identification: counts withheld" in rendered
        assert "29" not in rendered


def scr_frame(n_bgn: int, n_other: int, weight: float = 2.0) -> pd.DataFrame:
    rows = [dict(RELIGMOD=12, RELCONSIDER_A=2, RELRAISED_A=1)] * n_bgn
    rows += [dict(RELIGMOD=5, RELCONSIDER_A=None, RELRAISED_A=None)] * n_other
    df = pd.DataFrame(rows)
    df["QKEY"] = range(len(df))
    df["EXTCOMP"] = 1
    df["SCRWEIGHT"] = weight
    return _with_replicates(df, "SCRWEIGHT")


def hh_frame(n_tri: int, n_other: int, n_analogue: int = 0) -> pd.DataFrame:
    rows = [dict(RAISE=1, JEWISHCAT=5)] * n_tri
    rows += [dict(RAISE=1, JEWISHCAT=3)] * n_analogue
    rows += [dict(RAISE=1, JEWISHCAT=1)] * (n_other // 2)
    rows += [dict(RAISE=2, JEWISHCAT=5)] * (n_other - n_other // 2)
    df = pd.DataFrame(rows)
    df["HHWEIGHT"] = 1.0
    return _with_replicates(df, "HHWEIGHT")


class TestPnSizing:
    @pytest.fixture
    def frames(self):
        # BG-N: 100 linked rows x weight 1 = 100 weighted.
        scr = scr_frame(n_bgn=100, n_other=50, weight=1.0)
        # JEWISHCAT=3: 40 patrilineal of 100 -> share .4
        # JEWISHCAT=4: 50 patrilineal of 50 -> combined share 90/150 = .6
        ext = ext_frame(
            (40, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1)),
            (60, dict(JPARENTS=1, JEWISHCAT=3, AGE4CAT=1)),
            (50, dict(JPARENTS=2, JEWISHCAT=4, AGE4CAT=1)),
        )
        ext["QKEY"] = range(len(ext))
        hh = hh_frame(n_tri=35, n_other=20, n_analogue=50)
        return scr, ext, hh

    def _cells(self, table: Table) -> dict[str, Cell]:
        return {row.label: row.cells[0] for row in table.rows}

    def test_signed_primary_and_exact_link_sensitivity(self, frames):
        table = pn_sizing(*frames, n_replicates=N_REPS, scale=1.0)
        cells = self._cells(table)
        bgn = cells["BG-N pool (screener, SCRWEIGHT)"]
        assert bgn.value.point == pytest.approx(100.0)
        assert bgn.n_suppress == 100
        share = cells["Father-only share among all JEWISHCAT=3 (signed primary)"]
        assert share.value.point == pytest.approx(40.0)
        assert share.n_suppress == 40
        primary = cells[
            "Nonidentifying father-only population, signed primary "
            "(BG-N x JEWISHCAT=3 share)"
        ]
        assert primary.value.point == pytest.approx(40.0)
        exact = cells[
            "Post-registration sensitivity: population under linked "
            "exact-BG-N share"
        ]
        assert exact.value.point == pytest.approx(40.0)

    def test_variant_i_uses_jewishcat_3_and_4(self, frames):
        table = pn_sizing(*frames, n_replicates=N_REPS, scale=1.0)
        cells = self._cells(table)
        share = cells["Sensitivity (i): share among JEWISHCAT in {3,4}"]
        assert share.value.point == pytest.approx(60.0)
        variant = cells["Sensitivity (i): population under that share"]
        assert variant.value.point == pytest.approx(60.0)
        assert variant.n_suppress == 90

    def test_answered_religion_diagnostic_is_complement_suppressed(
        self, frames
    ):
        cells = self._cells(
            pn_sizing(*frames, n_replicates=N_REPS, scale=1.0)
        )
        total = cells[
            "Post-registration diagnostic: BG-N pool excluding missing/"
            "not-answered RELIGMOD"
        ]
        product = cells[
            "Post-registration diagnostic: primary population under that "
            "BG-N pool"
        ]
        assert total.status == COMPLEMENT
        assert product.status == COMPLEMENT
        assert "suppressed" in format_cell(total)
        assert "100" not in format_cell(total)

    def test_answered_religion_complement_status_is_data_driven(
        self, frames
    ):
        scr, ext, hh = frames
        scr = scr.copy()
        # Thirty protocol-pool rows have unascertained religion. The
        # difference is therefore releasable and must not trigger an
        # unconditional complement status.
        scr.loc[:29, "RELIGMOD"] = np.nan
        cells = self._cells(
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)
        )
        total = cells[
            "Post-registration diagnostic: BG-N pool excluding missing/"
            "not-answered RELIGMOD"
        ]
        product = cells[
            "Post-registration diagnostic: primary population under that "
            "BG-N pool"
        ]
        assert total.status == FLAG
        assert product.status == FLAG

    def test_exact_bgn_denominator_must_be_nested_in_category_3(
        self, frames
    ):
        scr, ext, hh = frames
        ext = ext.copy()
        ext.loc[0, "JEWISHCAT"] = 4
        with pytest.raises(IngestError, match="not nested in JEWISHCAT=3"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_no_covariance_product_uses_independent_delta_variance(self):
        scr = scr_frame(n_bgn=100, n_other=0, weight=1.0)
        ext = ext_frame(
            (40, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1)),
            (60, dict(JPARENTS=1, JEWISHCAT=3, AGE4CAT=1)),
        )
        ext["QKEY"] = range(len(ext))
        # Give the two components nonzero, intentionally different replicate
        # spreads so the independent formula can be checked directly.
        scr["SCRWEIGHT1"] = 1.2
        ext.loc[ext["JPARENTS"].eq(2), "EXTWEIGHT2"] = 1.5
        hh = hh_frame(n_tri=35, n_other=0)
        cells = self._cells(
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)
        )
        paired = cells[
            "Nonidentifying father-only population, signed primary "
            "(BG-N x JEWISHCAT=3 share)"
        ].value
        independent = cells[
            "Post-review no-covariance diagnostic: signed primary product"
        ].value
        assert independent.point == pytest.approx(paired.point)
        assert independent.se != pytest.approx(paired.se)

    def test_variant_ii_bounds_use_wider_of_pp10_and_ci(self, frames):
        # Zero-variance replicates: CI width 0 < 20pp -> +/-10pp wins.
        table = pn_sizing(*frames, n_replicates=N_REPS, scale=1.0)
        bounds = self._cells(table)[
            "Sensitivity (ii): population under prespecified share bound"
        ].value
        assert isinstance(bounds, Bounds)
        assert bounds.low == pytest.approx(100 * 0.30)
        assert bounds.high == pytest.approx(100 * 0.50)
        assert "10pp" in bounds.basis

    def test_variant_ii_prefers_wider_ci(self):
        # Make the share's replicate spread huge so its CI beats +/-10pp.
        scr = scr_frame(n_bgn=100, n_other=0, weight=1.0)
        ext = ext_frame(
            (40, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1)),
            (60, dict(JPARENTS=1, JEWISHCAT=3, AGE4CAT=1)),
        )
        ext["QKEY"] = range(len(ext))
        ext.loc[ext["JPARENTS"].eq(2), "EXTWEIGHT1"] = 25.0  # spread rep 1
        hh = hh_frame(n_tri=35, n_other=0)
        table = pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)
        bounds = self._cells(table)[
            "Sensitivity (ii): population under prespecified share bound"
        ].value
        assert "CI" in bounds.basis
        assert bounds.high - bounds.low > 100 * 0.20

    def test_variant_iv_household_triangulation(self, frames):
        table = pn_sizing(*frames, n_replicates=N_REPS, scale=1.0)
        tri = self._cells(table)[
            "Sensitivity (iii): household triangulation "
            "(adults RAISE=1 & JEWISHCAT=5, HHWEIGHT)"
        ]
        assert tri.value.point == pytest.approx(35.0)  # RAISE=1 AND cat 5 only
        assert tri.n_suppress == 35
        analogue = self._cells(table)[
            "Sensitivity (iii) analogue — DEVIATION, not pre-registered "
            "(adults RAISE=1 & household JEWISHCAT=3, HHWEIGHT)"
        ]
        assert analogue.value.point == pytest.approx(50.0)
        assert analogue.n_suppress == 50

    def test_duplicate_link_key_rejected(self, frames):
        scr, ext, hh = frames
        ext = ext.copy()
        ext.loc[1, "QKEY"] = ext.loc[0, "QKEY"]
        with pytest.raises(IngestError, match="QKEY is not unique"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_duplicate_screening_link_key_rejected(self, frames):
        scr, ext, hh = frames
        scr = scr.copy()
        scr.loc[1, "QKEY"] = scr.loc[0, "QKEY"]
        with pytest.raises(IngestError, match="QKEY is not unique"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_missing_link_key_rejected(self, frames):
        scr, ext, hh = frames
        ext = ext.copy()
        ext.loc[0, "QKEY"] = None
        with pytest.raises(IngestError, match="QKEY contains missing"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_extended_key_must_be_screening_completer(self, frames):
        scr, ext, hh = frames
        scr = scr.copy()
        scr.loc[scr["QKEY"].eq(ext.loc[0, "QKEY"]), "EXTCOMP"] = 2
        with pytest.raises(IngestError, match="EXTCOMP=1 keys"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_unmatched_extended_key_rejected(self, frames):
        scr, ext, hh = frames
        ext = ext.copy()
        ext.loc[0, "QKEY"] = 999_999
        with pytest.raises(IngestError, match="absent from Screening"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_every_screening_completer_must_appear_in_extended(self, frames):
        scr, ext, hh = frames
        ext = ext.iloc[:-1].copy()
        with pytest.raises(IngestError, match="completers absent from Extended"):
            pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)

    def test_screening_requires_extcomp(self, frames):
        scr, ext, hh = frames
        with pytest.raises(IngestError, match="no EXTCOMP"):
            pn_sizing(
                scr.drop(columns="EXTCOMP"),
                ext,
                hh,
                n_replicates=N_REPS,
                scale=1.0,
            )

    def test_bgn_noncompleter_is_not_in_exact_link_denominator(self, frames):
        scr, ext, hh = frames
        extra = scr.iloc[[0]].copy()
        extra["QKEY"] = 999_999
        extra["EXTCOMP"] = 2
        scr = pd.concat([scr, extra], ignore_index=True)
        table = pn_sizing(scr, ext, hh, n_replicates=N_REPS, scale=1.0)
        exact = self._cells(table)[
            "Post-registration sensitivity: father-only share among linked "
            "exact-BG-N completers"
        ]
        assert exact.value.n_unweighted == 100
        assert exact.value.point == pytest.approx(40.0)
        cells = self._cells(table)
        lower = cells[
            "Post-registration worst-case noncompletion bound: lower endpoint"
        ]
        upper = cells[
            "Post-registration worst-case noncompletion bound: upper endpoint"
        ]
        assert lower.value.point == pytest.approx(40.0)
        assert upper.value.point == pytest.approx(41.0)


class TestTransmissionByLineage:
    @pytest.fixture
    def ext(self):
        # MJ parents: 80 all-JBR, 30 partly, 40 none -> some-Jewish column
        # is the lone suppressed cell (n=0) and "none" (n=40) its complement.
        return ext_frame(
            (80, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, RCHILDSUM=1)),
            (30, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, RCHILDSUM=2)),
            (40, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, RCHILDSUM=6)),
            (25, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, RCHILDSUM=None)),
            (10, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, RCHILDSUM=1)),
        )

    def test_universe_excludes_non_parents(self, ext):
        table = transmission_by_lineage(ext, n_replicates=N_REPS)
        all_row = dict(zip(table.columns, table.rows[0].cells, strict=True))
        cell = all_row["all children raised Jewish (any mode)"]
        assert cell.value.n_unweighted == 160  # 185 rows - 25 non-parents
        assert cell.value.point == pytest.approx(100 * 120 / 160)

    def test_mj_row_grouping_and_complement(self, ext):
        table = transmission_by_lineage(ext, n_replicates=N_REPS)
        mj_row = next(r for r in table.rows if r.label == "MJ")
        mj = dict(zip(table.columns, mj_row.cells, strict=True))
        assert mj["all children raised Jewish (any mode)"].value.point == (
            pytest.approx(100 * 110 / 150)
        )
        assert mj["· all Jewish by religion"].n_suppress == 80
        assert mj["some Jewish, some not"].status == SUPPRESSED  # n=0
        assert mj["none raised Jewish"].status == COMPLEMENT
        assert mj["· all Jewish, partly/not-by-religion/mixed"].status == FLAG

    def test_thin_lineage_rows_fully_suppressed(self, ext):
        table = transmission_by_lineage(ext, n_replicates=N_REPS)
        pj = [r for r in table.rows if r.label == "PJ"][0]
        assert all(
            c.status in (SUPPRESSED, COMPLEMENT) for c in pj.cells
        )  # base n=10

    def test_empty_class_row_is_all_suppressed_without_error(self, ext):
        table = transmission_by_lineage(ext, n_replicates=N_REPS)
        zr = [r for r in table.rows if r.label == "ZR"][0]
        assert all(c.status == SUPPRESSED for c in zr.cells)
        assert all(c.value is None for c in zr.cells)


class TestPairingByLineage:
    def _rows(self, table: Table) -> dict[str, dict[str, Cell]]:
        return {
            r.label: dict(zip(table.columns, r.cells, strict=True))
            for r in table.rows
        }

    def test_spouse_distribution_math_and_base(self):
        ext = ext_frame(
            (40, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (35, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=2)),
            (30, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=3)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=4)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=5)),
            # Excluded from the pairing base: affinity respondent.
            (100, dict(JPARENTS=1, JEWISHCAT=4, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            # Excluded from the pairing base: not currently married.
            (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=2, SPJEWISHCAT=1)),
        )
        rows = self._rows(pairing_by_lineage(ext, n_replicates=N_REPS))

        mj = rows[MJ]
        assert mj["Jewish by religion"].value.point == pytest.approx(100 * 40 / 165)
        assert mj["Jewish by religion"].value.n_unweighted == 165
        assert mj["Jewish by religion"].n_suppress == 40
        assert mj["not Jewish"].value.point == pytest.approx(100 * 30 / 165)

    def test_mj_subrows_partition_mj(self):
        ext = ext_frame(
            (80, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (40, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=5)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=5)),
        )
        rows = self._rows(pairing_by_lineage(ext, n_replicates=N_REPS))

        assert rows["MJ-I"]["Jewish by religion"].value.n_unweighted == 120
        assert rows["MJ-N"]["Jewish by religion"].value.n_unweighted == 60
        assert rows[MJ]["Jewish by religion"].value.n_unweighted == 180
        assert rows["MJ-I"]["Jewish by religion"].value.point == pytest.approx(
            100 * 80 / 120
        )
        assert rows["MJ-N"]["not Jewish"].value.point == pytest.approx(50.0)

    def test_suppression_and_complement_on_spouse_columns(self):
        ext = ext_frame(
            (100, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (20, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=2)),
            (30, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=3)),
            (40, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=4)),
            (50, dict(JPARENTS=10, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=5)),
        )
        ul = self._rows(pairing_by_lineage(ext, n_replicates=N_REPS))[UL]

        assert ul["Jewish no religion"].status == SUPPRESSED
        assert ul["Jewish background"].status == COMPLEMENT
        assert ul["Jewish by religion"].status == OK

    def test_thin_pn_cell_uses_pooling_ladder(self):
        ext = ext_frame(
            (25, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (100, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=2)),
            (10, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (100, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=2)),
            (5, dict(JPARENTS=11, JEWISHCAT=2, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
            (100, dict(JPARENTS=11, JEWISHCAT=2, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=2)),
        )
        table = pairing_by_lineage(ext, n_replicates=N_REPS)
        pn = self._rows(table)[PN]

        cell = pn["Jewish by religion"]
        assert cell.pool_label == "PJ + PN (P, all patrilineal-descent), all adults"
        assert cell.status == FLAG
        assert cell.n_suppress == 35
        assert cell.value.point == pytest.approx(100 * 35 / 235)
        assert any("PN x Jewish by religion: n < 30" in line for line in table.pooling_log)
        assert all("n=10" not in line for line in table.pooling_log)

    def test_render_places_addendum_flag_above_grid(self):
        text = render_table(
            pairing_by_lineage(
                ext_frame(
                    (40, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, MARITAL=1, SPJEWISHCAT=1)),
                ),
                n_replicates=N_REPS,
            ),
            "1.0",
            signed=True,
        )
        assert "NEW table type not explicitly pre-registered" in text
        assert text.index("NEW table type") < text.index("| | Jewish by religion")


class TestPairingByLineageAndSex:
    def _rows(self, table: Table) -> dict[str, dict[str, Cell]]:
        return {
            r.label: dict(zip(table.columns, r.cells, strict=True))
            for r in table.rows
        }

    def test_sex_split_spouse_distribution_math_and_base(self):
        ext = ext_frame(
            (30, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=1)),
            (70, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=5)),
            (80, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=1)),
            (20, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=5)),
            # Excluded from the split table: SEXASK no answer.
            (100, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=99, MARITAL=1, SPJEWISHCAT=1)),
        )
        rows = self._rows(pairing_by_lineage_and_sex(ext, n_replicates=N_REPS))

        male = rows["Male MJ"]
        female = rows["Female MJ"]
        assert male["Jewish by religion"].value.point == pytest.approx(30.0)
        assert male["Jewish by religion"].value.n_unweighted == 100
        assert male["not Jewish"].value.point == pytest.approx(70.0)
        assert female["Jewish by religion"].value.point == pytest.approx(80.0)
        assert female["Jewish by religion"].value.n_unweighted == 100

    def test_mj_subrows_survive_by_sex_when_cells_pass_thresholds(self):
        ext = ext_frame(
            (80, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=1)),
            (40, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=5)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=1)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=5)),
            (60, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=1)),
            (40, dict(JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=5)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=1)),
            (30, dict(JPARENTS=3, JEWISHCAT=3, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=5)),
        )
        rows = self._rows(pairing_by_lineage_and_sex(ext, n_replicates=N_REPS))

        assert rows["Male MJ-I"]["Jewish by religion"].value.n_unweighted == 120
        assert rows["Male MJ-N"]["not Jewish"].value.n_unweighted == 60
        assert rows["Female MJ-I"]["Jewish by religion"].value.n_unweighted == 100
        assert rows["Female MJ-N"]["not Jewish"].value.n_unweighted == 60
        assert rows["Male MJ-I"]["Jewish by religion"].status == FLAG
        assert rows["Female MJ-N"]["not Jewish"].status == FLAG

    def test_thin_patrilineal_sex_cell_uses_same_sex_pooling_ladder(self):
        ext = ext_frame(
            (25, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=1)),
            (100, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=2)),
            (10, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=1)),
            (100, dict(JPARENTS=2, JEWISHCAT=3, AGE4CAT=1, SEXASK=1, MARITAL=1, SPJEWISHCAT=2)),
            # Opposite-sex rows must not help male pooling.
            (100, dict(JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, SEXASK=2, MARITAL=1, SPJEWISHCAT=1)),
        )
        table = pairing_by_lineage_and_sex(ext, n_replicates=N_REPS)
        pn = self._rows(table)["Male PN"]

        cell = pn["Jewish by religion"]
        assert cell.pool_label == "PJ + PN (P, all patrilineal-descent), all adults"
        assert cell.status == FLAG
        assert cell.n_suppress == 35
        assert cell.value.point == pytest.approx(100 * 35 / 235)
        assert any(
            "PN x Male PN: n < 30" in line
            for line in table.pooling_log
        )


class TestHarediProfile:
    def _rows(self, table: Table) -> dict[str, dict[str, Cell]]:
        return {
            r.label: dict(zip(table.columns, r.cells, strict=True))
            for r in table.rows
        }

    def test_compartment_rows_lineage_and_net_jewish_share(self):
        ext = ext_frame(
            # Haredi: all signed model-lineage rows are MJ; UL is excluded
            # from model-lineage composition but stays in row-base metrics.
            (
                50,
                dict(
                    JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, BRANCH=2,
                    ORTHTYPE=2, MARITAL=1, SPJEWISHCAT=1, FERT=4,
                ),
            ),
            (
                5,
                dict(
                    JPARENTS=10, JEWISHCAT=1, AGE4CAT=1, BRANCH=2,
                    ORTHTYPE=3, MARITAL=2, SPJEWISHCAT=None, FERT=2,
                ),
            ),
            # Modern Orthodox: a thin PJ cell is suppressed.
            (
                40,
                dict(
                    JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, BRANCH=2,
                    ORTHTYPE=1, MARITAL=1, SPJEWISHCAT=2, FERT=2,
                ),
            ),
            (
                3,
                dict(
                    JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, BRANCH=2,
                    ORTHTYPE=1, MARITAL=1, SPJEWISHCAT=5, FERT=1,
                ),
            ),
            # Residual Orthodox detail: included in All, not non-Orthodox.
            (
                7,
                dict(
                    JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, BRANCH=2,
                    ORTHTYPE=97, MARITAL=1, SPJEWISHCAT=1, FERT=3,
                ),
            ),
            # non-Orthodox net-Jewish adults.
            (
                80,
                dict(
                    JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, BRANCH=3,
                    ORTHTYPE=None, MARITAL=1, SPJEWISHCAT=1, FERT=1,
                ),
            ),
            (
                35,
                dict(
                    JPARENTS=2, JEWISHCAT=1, AGE4CAT=1, BRANCH=3,
                    ORTHTYPE=None, MARITAL=1, SPJEWISHCAT=5, FERT=2,
                ),
            ),
            (
                5,
                dict(
                    JPARENTS=11, JEWISHCAT=2, AGE4CAT=1, BRANCH=3,
                    ORTHTYPE=None, MARITAL=2, SPJEWISHCAT=None, FERT=99,
                ),
            ),
            # PN exists only outside the net-Jewish table base.
            (
                25,
                dict(
                    JPARENTS=2, JEWISHCAT=3, AGE4CAT=1, BRANCH=3,
                    ORTHTYPE=None, MARITAL=1, SPJEWISHCAT=1, FERT=2,
                ),
            ),
        )
        rows = self._rows(haredi_profile(ext, n_replicates=N_REPS))

        haredi = rows["Haredi (Hasidic + Yeshivish)"]
        assert haredi["MJ"].value.point == pytest.approx(100.0)
        assert haredi["MJ"].value.n_unweighted == 50
        assert haredi["PJ"].status == SUPPRESSED
        assert haredi["PN"].status == SUPPRESSED
        assert "PN requires" in haredi["PN"].note
        assert haredi["MJ-I within MJ"].value.point == pytest.approx(100.0)
        assert haredi["currently married with Jewish spouse"].value.point == (
            pytest.approx(100 * 50 / 55)
        )
        assert haredi["children per adult"].value.point == pytest.approx(
            ((50 * 4) + (5 * 2)) / 55
        )

        modern = rows["Modern Orthodox"]
        assert modern["PJ"].status == SUPPRESSED
        assert modern["MJ"].value.point == pytest.approx(100 * 40 / 43)

        non_orth = rows["non-Orthodox"]
        assert non_orth["share of net-Jewish adults"].value.n_unweighted == 225
        assert non_orth["share of net-Jewish adults"].n_suppress == 120

        all_row = rows["All net-Jewish adults"]
        assert all_row["share of net-Jewish adults"].value.point == (
            pytest.approx(100.0)
        )
        assert all_row["share of net-Jewish adults"].n_suppress == 225
        assert all_row["PN"].status == SUPPRESSED
        assert "PN requires" in all_row["PN"].note

    def test_render_flags_post_registration_table_type(self):
        ext = ext_frame(
            (
                40,
                dict(
                    JPARENTS=1, JEWISHCAT=1, AGE4CAT=1, BRANCH=2,
                    ORTHTYPE=2, MARITAL=1, SPJEWISHCAT=1, FERT=3,
                ),
            ),
        )
        text = render_table(
            haredi_profile(ext, n_replicates=N_REPS),
            "1.0",
            signed=True,
        )
        assert "POST-REGISTRATION table type" in text
        assert "Orthodox-detail variable found" in text
        assert "ORTHTYPE" in text


SIGNED_RULES = (
    "# Coding Rules\n\n**Version:** 1.0\n\n"
    "**Signed: A. Human  Date: 2026-07-10**\n"
)
UNSIGNED_RULES = (
    "# Coding Rules\n\n**Version:** 0.1-draft\n\n"
    "**Signed: ______________________  Date: ______________**\n"
)


def _tiny_table() -> Table:
    return Table(
        table_id="tiny",
        title="Tiny",
        columns=("estimate",),
        rows=(Row("thing", (make_cell(_estimate(12.3, n=400), "%", 400),)),),
        notes=("a note",),
    )


class TestCitability:
    def test_rules_version_parses(self, tmp_path):
        doc = tmp_path / "rules.md"
        doc.write_text(UNSIGNED_RULES)
        assert rules_version(doc) == "0.1-draft"
        doc.write_text(SIGNED_RULES)
        assert rules_version(doc) == "1.0"
        assert rules_version(tmp_path / "absent.md") == "unknown"

    def test_repo_rules_are_version_stamped(self):
        assert rules_version() == "0.1"

    def test_unsigned_refuses_to_write_any_file(self, tmp_path):
        rules = tmp_path / "rules.md"
        rules.write_text(UNSIGNED_RULES)
        out = tmp_path / "tables"
        with pytest.raises(CitabilityError, match="NONCITABLE"):
            write_tables([_tiny_table()], out_dir=out, rules_path=rules)
        assert not out.exists()
        assert list(tmp_path.iterdir()) == [rules]

    def test_signed_writes_stamped_files(self, tmp_path):
        rules = tmp_path / "rules.md"
        rules.write_text(SIGNED_RULES)
        out = tmp_path / "tables"
        paths = write_tables([_tiny_table()], out_dir=out, rules_path=rules)
        assert [p.name for p in paths] == ["tiny.md"]
        text = paths[0].read_text()
        assert "v1.0" in text and "SIGNED" in text
        assert "NONCITABLE" not in text
        assert "12.3%" in text

    def test_unsigned_render_carries_noncitable_stamp(self):
        text = render_table(_tiny_table(), "0.1-draft", signed=False)
        assert "NONCITABLE" in text
        assert "v0.1-draft" in text
        assert "UNSIGNED" in text

    def test_render_never_leaks_suppressed_values(self):
        table = Table(
            table_id="t",
            title="T",
            columns=("estimate",),
            rows=(
                Row("thin", (make_cell(_estimate(77.7, n=12), "%", 12),)),
            ),
        )
        text = render_table(table, "1.0", signed=True)
        assert "77.7" not in text
        assert "suppressed" in text
