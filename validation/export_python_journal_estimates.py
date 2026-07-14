"""Export the live Python journal-table cells for independent R comparison.

This is deliberately a thin serializer over ``build_journal_tables``.  It does
not supply masks, replicate estimates, or any other computational input to the
R implementation.  Suppressed cell values are blanked before the CSV leaves
Python so the validation artifact cannot leak a protected complement.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from naso.estimates import (
    COMPLEMENT,
    SUPPRESSED,
    Bounds,
    JackknifeEstimate,
    SurveyFTest,
    build_journal_tables,
)
from naso.replication import Frames

FIELDS = (
    "key",
    "table_id",
    "row",
    "column",
    "kind",
    "status",
    "unit",
    "n_release",
    "n_base",
    "point",
    "se",
    "ci_low",
    "ci_high",
    "bound_low",
    "bound_high",
    "statistic",
    "numerator_df",
    "denominator_df",
    "p_value",
)


def _blank_row(table_id: str, row: str, column: str, cell) -> dict[str, object]:
    return {
        "key": f"{table_id}::{row}::{column}",
        "table_id": table_id,
        "row": row,
        "column": column,
        "kind": "suppressed",
        "status": cell.status,
        "unit": cell.unit,
        # Do not copy the exact protected numerator into a validation file.
        # The public Markdown renderer has its own historical policy; this
        # cross-language artifact takes the stricter no-hidden-count route.
        "n_release": "",
        "n_base": "",
        "point": "",
        "se": "",
        "ci_low": "",
        "ci_high": "",
        "bound_low": "",
        "bound_high": "",
        "statistic": "",
        "numerator_df": "",
        "denominator_df": "",
        "p_value": "",
    }


def export_rows() -> list[dict[str, object]]:
    """Return all 132 journal cells in stable table/row/column order."""
    rows: list[dict[str, object]] = []
    hidden = {SUPPRESSED, COMPLEMENT}
    for table in build_journal_tables(Frames()):
        for table_row in table.rows:
            for column, cell in zip(table.columns, table_row.cells, strict=True):
                if cell.status in hidden or cell.value is None:
                    rows.append(
                        _blank_row(table.table_id, table_row.label, column, cell)
                    )
                    continue

                common: dict[str, object] = {
                    "key": f"{table.table_id}::{table_row.label}::{column}",
                    "table_id": table.table_id,
                    "row": table_row.label,
                    "column": column,
                    "status": cell.status,
                    "unit": cell.unit,
                    "n_release": cell.n_suppress,
                }
                if isinstance(cell.value, JackknifeEstimate):
                    rows.append(
                        {
                            **common,
                            "kind": "estimate",
                            "n_base": cell.value.n_unweighted,
                            "point": cell.value.point,
                            "se": cell.value.se,
                            "ci_low": cell.value.ci_low,
                            "ci_high": cell.value.ci_high,
                            "bound_low": "",
                            "bound_high": "",
                            "statistic": "",
                            "numerator_df": "",
                            "denominator_df": "",
                            "p_value": "",
                        }
                    )
                elif isinstance(cell.value, Bounds):
                    rows.append(
                        {
                            **common,
                            "kind": "bound",
                            "n_base": cell.value.n_unweighted,
                            "point": "",
                            "se": "",
                            "ci_low": "",
                            "ci_high": "",
                            "bound_low": cell.value.low,
                            "bound_high": cell.value.high,
                            "statistic": "",
                            "numerator_df": "",
                            "denominator_df": "",
                            "p_value": "",
                        }
                    )
                elif isinstance(cell.value, SurveyFTest):
                    rows.append(
                        {
                            **common,
                            "kind": "test",
                            "n_base": cell.value.n_unweighted,
                            "point": "",
                            "se": "",
                            "ci_low": "",
                            "ci_high": "",
                            "bound_low": "",
                            "bound_high": "",
                            "statistic": cell.value.statistic,
                            "numerator_df": cell.value.numerator_df,
                            "denominator_df": cell.value.denominator_df,
                            "p_value": cell.value.p_value,
                        }
                    )
                else:  # pragma: no cover - guards future table-value types
                    raise TypeError(
                        f"unsupported cell value {type(cell.value)!r} at "
                        f"{common['key']}"
                    )
    if len(rows) != 132:
        raise RuntimeError(
            f"journal surface changed: expected 132 cells, got {len(rows)}"
        )
    return rows


def write_export(out: Path) -> int:
    """Fail closed: publish only a complete freshly generated CSV."""
    out.parent.mkdir(parents=True, exist_ok=True)
    temporary = out.with_name(out.name + ".tmp")
    # A failed computation must not leave an older reference that R could
    # mistake for the current analysis surface.
    out.unlink(missing_ok=True)
    temporary.unlink(missing_ok=True)
    try:
        rows = export_rows()
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        temporary.replace(out)
    except BaseException:
        temporary.unlink(missing_ok=True)
        out.unlink(missing_ok=True)
        raise
    return len(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("findings/validation/python-journal-estimates.csv"),
    )
    args = parser.parse_args()
    count = write_export(args.out)
    print(f"wrote {count} Python reference cells to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
