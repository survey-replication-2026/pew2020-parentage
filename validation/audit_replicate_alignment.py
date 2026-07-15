"""Audit Screening/Extended replicate-index alignment on linked records.

The public-use Extended replicate weights are reraked and do not preserve the
Screening zero pattern literally. Instead, each Screening suffix defines a
deleted set and a doubled-like set. The corresponding Extended suffix must
carry the strongest matching low/high weight signatures and the strongest
linked-record factor correlation. Only suffix-level aggregate scores are
written; QKEY values and record-level weights never leave memory.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from naso.ingest import IngestError, replicate_columns, validate_weights
from naso.replication import Frames

N_REPLICATES = 100
DOUBLED_RATIO_CUTOFF = 1.5

FIELDS = (
    "replicate_index",
    "deleted_best_suffix",
    "deleted_margin",
    "doubled_best_suffix",
    "doubled_margin",
    "correlation_best_suffix",
    "same_suffix_correlation",
    "correlation_margin",
    "pass",
)


@dataclass(frozen=True)
class AlignmentAudit:
    rows: tuple[dict[str, object], ...]
    linked_n: int
    ordinary_max_ratio: float
    doubled_min_ratio: float

    @property
    def passed(self) -> bool:
        return all(bool(row["pass"]) for row in self.rows)


def _linked_weight_factors(
    screening: pd.DataFrame,
    extended: pd.DataFrame,
    n_replicates: int,
) -> tuple[np.ndarray, np.ndarray]:
    for name, frame in (("Screening", screening), ("Extended", extended)):
        if "QKEY" not in frame:
            raise IngestError(f"{name} frame has no QKEY linkage field")
        if frame["QKEY"].isna().any() or frame["QKEY"].duplicated().any():
            raise IngestError(f"{name} QKEY must be nonmissing and unique")
    if "EXTCOMP" not in screening:
        raise IngestError("Screening frame has no EXTCOMP completer field")

    validate_weights(screening, "SCRWEIGHT", n_replicates)
    validate_weights(extended, "EXTWEIGHT", n_replicates)
    completed = screening.loc[screening["EXTCOMP"].eq(1)].copy()
    if set(completed["QKEY"]) != set(extended["QKEY"]):
        raise IngestError(
            "Screening EXTCOMP=1 keys and Extended QKEY values differ"
        )
    linked = completed.merge(
        extended,
        on="QKEY",
        how="inner",
        validate="one_to_one",
        suffixes=("_scr", "_ext"),
    )
    if len(linked) != len(extended):
        raise IngestError("linked completer count differs from Extended rows")
    if (linked["SCRWEIGHT"] <= 0).any() or (linked["EXTWEIGHT"] <= 0).any():
        raise IngestError("point weights must be positive for ratio audit")

    scr_reps = linked[replicate_columns("SCRWEIGHT", n_replicates)].to_numpy(
        dtype=float
    )
    ext_reps = linked[replicate_columns("EXTWEIGHT", n_replicates)].to_numpy(
        dtype=float
    )
    if (scr_reps < 0).any() or (ext_reps < 0).any():
        raise IngestError("replicate weights must be nonnegative")
    scr_factor = scr_reps / linked["SCRWEIGHT"].to_numpy(dtype=float)[:, None]
    ext_factor = ext_reps / linked["EXTWEIGHT"].to_numpy(dtype=float)[:, None]
    return scr_factor, ext_factor


def audit_alignment(
    screening: pd.DataFrame,
    extended: pd.DataFrame,
    n_replicates: int = N_REPLICATES,
    doubled_cutoff: float = DOUBLED_RATIO_CUTOFF,
) -> AlignmentAudit:
    """Return suffix-level aggregate scores; raise if alignment fails."""
    scr_factor, ext_factor = _linked_weight_factors(
        screening, extended, n_replicates
    )
    ordinary = scr_factor[(scr_factor > 0) & (scr_factor <= doubled_cutoff)]
    doubled = scr_factor[scr_factor > doubled_cutoff]
    if ordinary.size == 0 or doubled.size == 0:
        raise IngestError("replicate factors do not define both audit groups")
    ordinary_max = float(ordinary.max())
    doubled_min = float(doubled.min())
    if not ordinary_max < doubled_cutoff < doubled_min:
        raise IngestError("doubled-like cutoff is not in a clean observed gap")

    rows: list[dict[str, object]] = []
    for i in range(n_replicates):
        deleted_mask = scr_factor[:, i] == 0
        doubled_mask = scr_factor[:, i] > doubled_cutoff
        if not deleted_mask.any() or not doubled_mask.any():
            raise IngestError(f"replicate {i + 1} has an empty audit group")

        deleted_means = ext_factor[deleted_mask].mean(axis=0)
        deleted_order = np.argsort(deleted_means)
        deleted_best, deleted_runner = int(deleted_order[0]), int(deleted_order[1])
        deleted_margin = float(
            deleted_means[deleted_runner] - deleted_means[deleted_best]
        )

        doubled_means = ext_factor[doubled_mask].mean(axis=0)
        doubled_order = np.argsort(-doubled_means)
        doubled_best, doubled_runner = int(doubled_order[0]), int(doubled_order[1])
        doubled_margin = float(
            doubled_means[doubled_best] - doubled_means[doubled_runner]
        )

        correlations = np.array(
            [
                np.corrcoef(scr_factor[:, i], ext_factor[:, j])[0, 1]
                for j in range(n_replicates)
            ]
        )
        if np.isnan(correlations).any():
            raise IngestError(f"replicate {i + 1} has undefined correlation")
        correlation_order = np.argsort(-correlations)
        correlation_best = int(correlation_order[0])
        correlation_runner = int(correlation_order[1])
        correlation_margin = float(
            correlations[correlation_best] - correlations[correlation_runner]
        )

        passed = (
            deleted_best == i
            and doubled_best == i
            and correlation_best == i
            and deleted_margin > 0
            and doubled_margin > 0
            and correlation_margin > 0
        )
        rows.append(
            {
                "replicate_index": i + 1,
                "deleted_best_suffix": deleted_best + 1,
                "deleted_margin": deleted_margin,
                "doubled_best_suffix": doubled_best + 1,
                "doubled_margin": doubled_margin,
                "correlation_best_suffix": correlation_best + 1,
                "same_suffix_correlation": float(correlations[i]),
                "correlation_margin": correlation_margin,
                "pass": passed,
            }
        )

    result = AlignmentAudit(
        rows=tuple(rows),
        linked_n=len(scr_factor),
        ordinary_max_ratio=ordinary_max,
        doubled_min_ratio=doubled_min,
    )
    if not result.passed:
        failures = [
            str(row["replicate_index"]) for row in result.rows if not row["pass"]
        ]
        raise IngestError(
            "replicate-index alignment failed for suffixes " + ", ".join(failures)
        )
    return result


def write_artifacts(
    audit: AlignmentAudit,
    csv_path: Path,
    report_path: Path,
) -> None:
    """Atomically publish a complete PASS artifact, removing stale outputs."""
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    csv_tmp = csv_path.with_name(csv_path.name + ".tmp")
    report_tmp = report_path.with_name(report_path.name + ".tmp")
    for path in (csv_path, report_path, csv_tmp, report_tmp):
        path.unlink(missing_ok=True)
    try:
        if not audit.passed:
            raise IngestError(
                "refusing to publish a failed replicate-alignment audit"
            )
        with csv_tmp.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(audit.rows)
        minimum_deleted = min(float(row["deleted_margin"]) for row in audit.rows)
        minimum_doubled = min(float(row["doubled_margin"]) for row in audit.rows)
        minimum_correlation = min(
            float(row["correlation_margin"]) for row in audit.rows
        )
        correlations = [
            float(row["same_suffix_correlation"]) for row in audit.rows
        ]
        report = (
            "# Cross-file replicate-index alignment audit\n\n"
            "**Result: PASS**\n\n"
            f"- Linked Extended completers: {audit.linked_n}.\n"
            f"- Same suffix uniquely minimized the deleted-set mean: "
            f"{len(audit.rows)}/{len(audit.rows)}.\n"
            f"- Same suffix uniquely maximized the doubled-like-set mean: "
            f"{len(audit.rows)}/{len(audit.rows)}.\n"
            f"- Same suffix uniquely maximized the linked-record factor "
            f"correlation: {len(audit.rows)}/{len(audit.rows)}.\n"
            f"- Screening ordinary nonzero factor maximum: "
            f"{audit.ordinary_max_ratio:.6f}; doubled-like minimum: "
            f"{audit.doubled_min_ratio:.6f}; fixed cutoff: "
            f"{DOUBLED_RATIO_CUTOFF:.1f}.\n"
            f"- Minimum winning margins: deleted {minimum_deleted:.6f}; "
            f"doubled-like {minimum_doubled:.6f}; correlation "
            f"{minimum_correlation:.6f}.\n"
            f"- Same-suffix correlations ranged from {min(correlations):.6f} "
            f"to {max(correlations):.6f}.\n\n"
            "The CSV contains suffix-level aggregate scores only. It contains "
            "no QKEY values, record-level weights, or thin design-set counts.\n"
        )
        report_tmp.write_text(report)
        csv_tmp.replace(csv_path)
        report_tmp.replace(report_path)
    except BaseException:
        for path in (csv_path, report_path, csv_tmp, report_tmp):
            path.unlink(missing_ok=True)
        raise


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--csv",
        type=Path,
        default=Path("findings/validation/replicate-index-alignment.csv"),
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("findings/validation/replicate-index-alignment.md"),
    )
    args = parser.parse_args()
    # Remove any earlier PASS artifact before touching the current files. If
    # linkage or alignment fails, no stale success output may survive.
    args.csv.unlink(missing_ok=True)
    args.report.unlink(missing_ok=True)
    frames = Frames()
    audit = audit_alignment(frames.screening, frames.extended)
    write_artifacts(audit, args.csv, args.report)
    print(f"PASS - {len(audit.rows)}/{len(audit.rows)} suffixes aligned")
    print(f"wrote {args.csv}")
    print(f"wrote {args.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
