"""Fail-closed publication tests for the Python-to-R validation surface."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest


_MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "validation"
    / "export_python_journal_estimates.py"
)
_SPEC = importlib.util.spec_from_file_location(
    "naso_validation_export", _MODULE_PATH
)
assert _SPEC is not None and _SPEC.loader is not None
validation_export = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(validation_export)


def test_failed_export_removes_stale_and_temporary_files(tmp_path, monkeypatch):
    out = tmp_path / "python-journal-estimates.csv"
    temporary = out.with_name(out.name + ".tmp")
    out.write_text("stale reference")
    temporary.write_text("stale partial")

    def fail():
        raise RuntimeError("synthetic export failure")

    monkeypatch.setattr(validation_export, "export_rows", fail)
    with pytest.raises(RuntimeError, match="synthetic export failure"):
        validation_export.write_export(out)

    assert not out.exists()
    assert not temporary.exists()


def test_successful_export_atomically_replaces_temporary_file(
    tmp_path, monkeypatch
):
    out = tmp_path / "python-journal-estimates.csv"
    row = {field: "" for field in validation_export.FIELDS}
    row["key"] = "table::row::column"
    monkeypatch.setattr(validation_export, "export_rows", lambda: [row])

    assert validation_export.write_export(out) == 1
    assert out.exists()
    assert not out.with_name(out.name + ".tmp").exists()
    assert "table::row::column" in out.read_text()
