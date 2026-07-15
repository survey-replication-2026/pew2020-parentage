"""Synthetic tests for the cross-file replicate-index alignment audit."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

from naso.ingest import IngestError

_MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "validation"
    / "audit_replicate_alignment.py"
)
_SPEC = importlib.util.spec_from_file_location("naso_alignment_audit", _MODULE_PATH)
assert _SPEC is not None and _SPEC.loader is not None
alignment = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = alignment
_SPEC.loader.exec_module(alignment)


def synthetic_frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    n = 18
    n_replicates = 3
    qkey = np.arange(n)
    scr = pd.DataFrame(
        {"QKEY": qkey, "EXTCOMP": 1, "SCRWEIGHT": 1.0}
    )
    ext = pd.DataFrame({"QKEY": qkey, "EXTWEIGHT": 1.0})
    for i in range(n_replicates):
        deleted = np.arange(i * 3, i * 3 + 3)
        doubled = np.arange(9 + i * 3, 9 + i * 3 + 3)
        scr_factor = np.ones(n)
        scr_factor[deleted] = 0.0
        scr_factor[doubled] = 2.0
        ext_factor = np.ones(n)
        ext_factor[deleted] = 0.25
        ext_factor[doubled] = 1.75
        ext_factor += np.linspace(-0.02, 0.02, n)
        scr[f"SCRWEIGHT{i + 1}"] = scr_factor
        ext[f"EXTWEIGHT{i + 1}"] = ext_factor
    return scr, ext


def test_same_suffix_signatures_pass():
    scr, ext = synthetic_frames()
    audit = alignment.audit_alignment(scr, ext, n_replicates=3)
    assert audit.passed
    assert [row["deleted_best_suffix"] for row in audit.rows] == [1, 2, 3]
    assert [row["doubled_best_suffix"] for row in audit.rows] == [1, 2, 3]
    assert [row["correlation_best_suffix"] for row in audit.rows] == [1, 2, 3]


def test_swapped_extended_suffixes_fail_closed():
    scr, ext = synthetic_frames()
    ext = ext.rename(
        columns={"EXTWEIGHT1": "swap", "EXTWEIGHT2": "EXTWEIGHT1"}
    ).rename(columns={"swap": "EXTWEIGHT2"})
    with pytest.raises(IngestError, match="alignment failed"):
        alignment.audit_alignment(scr, ext, n_replicates=3)


def test_artifact_contains_no_record_keys_or_thin_group_counts(tmp_path):
    scr, ext = synthetic_frames()
    audit = alignment.audit_alignment(scr, ext, n_replicates=3)
    csv_path = tmp_path / "alignment.csv"
    report_path = tmp_path / "alignment.md"
    alignment.write_artifacts(audit, csv_path, report_path)
    csv_text = csv_path.read_text()
    assert "QKEY" not in csv_text
    assert "deleted_n" not in csv_text
    assert "doubled_n" not in csv_text
    assert "no QKEY values" in report_path.read_text()


def test_artifact_writer_refuses_failed_audit_and_removes_stale_outputs(tmp_path):
    scr, ext = synthetic_frames()
    passed = alignment.audit_alignment(scr, ext, n_replicates=3)
    rows = [dict(row) for row in passed.rows]
    rows[0]["pass"] = False
    failed = alignment.AlignmentAudit(
        rows=tuple(rows),
        linked_n=passed.linked_n,
        ordinary_max_ratio=passed.ordinary_max_ratio,
        doubled_min_ratio=passed.doubled_min_ratio,
    )
    csv_path = tmp_path / "alignment.csv"
    report_path = tmp_path / "alignment.md"
    csv_path.write_text("stale pass")
    report_path.write_text("stale pass")

    with pytest.raises(IngestError, match="refusing to publish a failed"):
        alignment.write_artifacts(failed, csv_path, report_path)
    assert not csv_path.exists()
    assert not report_path.exists()


def test_main_removes_stale_pass_artifacts_before_loading(monkeypatch, tmp_path):
    csv_path = tmp_path / "alignment.csv"
    report_path = tmp_path / "alignment.md"
    csv_path.write_text("stale pass")
    report_path.write_text("stale pass")

    class BrokenFrames:
        def __init__(self):
            raise IngestError("current input failed")

    monkeypatch.setattr(alignment, "Frames", BrokenFrames)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "audit_replicate_alignment.py",
            "--csv",
            str(csv_path),
            "--report",
            str(report_path),
        ],
    )
    with pytest.raises(IngestError, match="current input failed"):
        alignment.main()
    assert not csv_path.exists()
    assert not report_path.exists()
