"""Replication-gate tests. NO microdata: synthetic targets and metrics."""
from __future__ import annotations

import pytest

from naso.ingest import JackknifeEstimate
from naso.replication import (
    METRICS,
    TARGETS_PATH,
    UNSIGNED_BANNER,
    GateRow,
    Target,
    load_targets,
    render_report,
    rules_signed,
    run_gate,
)


def _estimate(point: float) -> JackknifeEstimate:
    return JackknifeEstimate(
        point=point, se=0.1, ci_low=point - 0.2, ci_high=point + 0.2,
        n_unweighted=500, n_replicates=100,
    )


def _target(published: float, tolerance: float) -> Target:
    return Target(
        id="t", metric="m", published=published, unit="percent",
        tolerance=tolerance, source="test", dataset="extended", weight="W",
    )


class TestComparison:
    @pytest.mark.parametrize(
        ("computed", "published", "tolerance", "passed"),
        [
            (42.0, 42.0, 1.0, True),   # exact
            (42.9, 42.0, 1.0, True),   # inside tolerance
            (43.0, 42.0, 1.0, True),   # boundary counts as pass
            (43.01, 42.0, 1.0, False), # just outside
            (40.9, 42.0, 1.0, False),  # outside, low side
            (41.1, 42.0, 1.0, True),   # inside, low side
        ],
    )
    def test_pass_fail_tolerance(self, computed, published, tolerance, passed):
        row = GateRow(_target(published, tolerance), _estimate(computed))
        assert row.passed is passed
        assert row.delta == pytest.approx(computed - published)

    def test_run_gate_uses_metric_registry(self):
        targets = [_target(10.0, 0.5)]
        rows = run_gate(targets, frames=None, metrics={"m": lambda fr: _estimate(10.2)})
        assert len(rows) == 1 and rows[0].passed

    def test_render_report_table_and_verdicts(self):
        rows = [
            GateRow(_target(10.0, 0.5), _estimate(10.2)),
            GateRow(_target(10.0, 0.5), _estimate(11.2)),
        ]
        report = render_report(rows, signed=True)
        assert "PASS" in report and "FAIL" in report
        assert "1/2 targets reproduced" in report
        assert "GATE FAIL" in report
        assert UNSIGNED_BANNER not in report


class TestUnsignedBanner:
    def test_draft_signature_line_is_unsigned(self, tmp_path):
        doc = tmp_path / "rules.md"
        doc.write_text("**Signed: ______________  Date: ______________**\n")
        assert rules_signed(doc) is False

    def test_human_signature_is_signed(self, tmp_path):
        doc = tmp_path / "rules.md"
        doc.write_text("**Signed: R. Someone  Date: 2026-07-08**\n")
        assert rules_signed(doc) is True

    def test_missing_doc_or_line_is_unsigned(self, tmp_path):
        assert rules_signed(tmp_path / "absent.md") is False
        doc = tmp_path / "rules.md"
        doc.write_text("no signature line here\n")
        assert rules_signed(doc) is False

    def test_unsigned_report_carries_banner_and_noncitable(self):
        rows = [GateRow(_target(10.0, 0.5), _estimate(10.0))]
        report = render_report(rows, signed=False)
        assert UNSIGNED_BANNER in report
        assert "CODING-RULES UNSIGNED — RESULTS NON-CITABLE, GATE DRY-RUN" in report
        assert "NONCITABLE" in report

    def test_repo_coding_rules_currently_signed(self):
        # Current repo state has a filled human signature line.
        assert rules_signed() is True


class TestTargetsFile:
    def test_committed_targets_load_and_have_metrics(self):
        targets = load_targets(TARGETS_PATH)
        assert len(targets) >= 6  # gate requires >= 5 reproduced toplines
        for t in targets:
            assert t.metric in METRICS
            assert t.tolerance > 0
            assert t.source and t.dataset and t.weight

    def test_unknown_metric_rejected(self, tmp_path):
        bad = tmp_path / "targets.yaml"
        bad.write_text(
            "targets:\n"
            "  - id: bogus\n    metric: not_a_metric\n    published: 1\n"
            "    unit: percent\n    tolerance: 1\n    source: s\n"
            "    dataset: extended\n    weight: W\n"
        )
        with pytest.raises(KeyError, match="bogus"):
            load_targets(bad)
