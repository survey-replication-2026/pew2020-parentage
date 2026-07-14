"""Replication gate for published Pew toplines.

Reproduces published Pew "Jewish Americans in 2020" toplines from the
microdata and compares each against its page-cited target in
replication/targets.yaml, within that target's stated tolerance. Before
ANY novel estimate ships, >= 5 published toplines must reproduce; a
failure means the pipeline is wrong, not the report.

While docs/coding-rules.md is unsigned, every run prints a loud
NONCITABLE banner and the gate is a dry-run: reproducing already-published
numbers for engineering validation only.

Run: `uv run python -m naso.replication` (exits nonzero on any failure).
"""
from __future__ import annotations

import re
import sys
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import pandas as pd
import yaml

from naso.ingest import (
    T_CRIT_95_DF99,
    JackknifeEstimate,
    jackknife_se,
    load_extended,
    load_household,
    load_screening,
    weighted_share,
    weighted_total,
)

_ROOT = Path(__file__).resolve().parents[2]
TARGETS_PATH = _ROOT / "replication" / "targets.yaml"
RULES_PATH = _ROOT / "docs" / "coding-rules.md"

UNSIGNED_BANNER = (
    "=" * 72
    + "\n!!  CODING-RULES UNSIGNED — RESULTS NON-CITABLE, GATE DRY-RUN  !!\n"
    + "=" * 72
)


def rules_signed(path: Path | str = RULES_PATH) -> bool:
    """True iff the coding-rules doc's `Signed:` field is filled in.

    The draft ships as `**Signed: ______  Date: ______**`; it counts as
    signed only when a human has replaced the underscores with a name
    (any character other than underscores/whitespace/markdown asterisks
    between "Signed:" and "Date:"/end of line). A missing doc or missing
    Signed line is treated as unsigned.
    """
    doc = Path(path)
    if not doc.exists():
        return False
    match = re.search(r"Signed:([^\n]*)", doc.read_text())
    if not match:
        return False
    field = match.group(1).split("Date:")[0]
    return bool(re.search(r"[^\s_*]", field))


@dataclass(frozen=True)
class Target:
    id: str
    metric: str
    published: float
    unit: str
    tolerance: float
    source: str
    dataset: str
    weight: str
    recipe: str = ""


def load_targets(path: Path | str = TARGETS_PATH) -> list[Target]:
    raw = yaml.safe_load(Path(path).read_text())
    targets = [Target(**t) for t in raw["targets"]]
    unknown = [t.id for t in targets if t.metric not in METRICS]
    if unknown:
        raise KeyError(f"targets with unregistered metrics: {unknown}")
    return targets


class Frames:
    """Lazy, cached access to the three microdata frames."""

    def __init__(self, data_dir: Path | str | None = None):
        self._data_dir = data_dir

    @cached_property
    def extended(self) -> pd.DataFrame:
        return load_extended(self._data_dir)[0]

    @cached_property
    def household(self) -> pd.DataFrame:
        return load_household(self._data_dir)[0]

    @cached_property
    def screening(self) -> pd.DataFrame:
        return load_screening(self._data_dir)[0]


# ---------------------------------------------------------------------------
# Metric recipes. Each returns a JackknifeEstimate in the target's unit.
# ---------------------------------------------------------------------------

MetricFn = Callable[[Frames], JackknifeEstimate]
METRICS: dict[str, MetricFn] = {}


def metric(name: str) -> Callable[[MetricFn], MetricFn]:
    def register(fn: MetricFn) -> MetricFn:
        METRICS[name] = fn
        return fn

    return register


def _net_jewish(ext: pd.DataFrame) -> pd.Series:
    return ext["JEWISHCAT"].isin([1, 2])


def _jewish_household_children(hh: pd.DataFrame) -> pd.Series:
    """Child rows in households with >= 1 net-Jewish adult."""
    jewish_hh = hh.loc[hh["JEWISHCAT"].isin([1, 2]), "QKEY"].unique()
    return hh["JEWISHCATCHILD"].notna() & hh["QKEY"].isin(jewish_hh)


def _raised_jewish_children(hh: pd.DataFrame) -> pd.Series:
    return _jewish_household_children(hh) & hh["JEWISHCATCHILD"].isin([1, 2, 3])


@metric("jewish_adults_millions")
def _jewish_adults(fr: Frames) -> JackknifeEstimate:
    ext = fr.extended
    return weighted_total(ext, _net_jewish(ext), "EXTWEIGHT").scaled(1e-6)


@metric("total_jewish_population_millions")
def _total_population(fr: Frames) -> JackknifeEstimate:
    hh = fr.household
    counted = hh["JEWISHCAT"].isin([1, 2]) | _raised_jewish_children(hh)
    return weighted_total(hh, counted, "HHWEIGHT").scaled(1e-6)


@metric("children_raised_jewish_millions")
def _children_raised(fr: Frames) -> JackknifeEstimate:
    hh = fr.household
    return weighted_total(hh, _raised_jewish_children(hh), "HHWEIGHT").scaled(1e-6)


@metric("children_in_jewish_households_millions")
def _children_in_jhh(fr: Frames) -> JackknifeEstimate:
    hh = fr.household
    return weighted_total(hh, _jewish_household_children(hh), "HHWEIGHT").scaled(1e-6)


def _pct_of_us_adults(fr: Frames, jewishcats: list[int]) -> JackknifeEstimate:
    """Extended-weighted total of `jewishcats` over the screener-weighted
    U.S. adult total, replicate-by-replicate across both files."""
    ext, scr = fr.extended, fr.screening
    mask = ext["JEWISHCAT"].isin(jewishcats)
    numer = weighted_total(ext, mask, "EXTWEIGHT")
    denom = float(scr["SCRWEIGHT"].sum())
    point = numer.point / denom
    reps = [
        float(ext.loc[mask, f"EXTWEIGHT{i}"].sum())
        / float(scr[f"SCRWEIGHT{i}"].sum())
        for i in range(1, numer.n_replicates + 1)
    ]
    se = jackknife_se(point, reps)
    return JackknifeEstimate(
        point=point,
        se=se,
        ci_low=point - T_CRIT_95_DF99 * se,
        ci_high=point + T_CRIT_95_DF99 * se,
        n_unweighted=numer.n_unweighted,
        n_replicates=numer.n_replicates,
    ).scaled(100)


@metric("pct_us_adults_jewish")
def _pct_us_jewish(fr: Frames) -> JackknifeEstimate:
    return _pct_of_us_adults(fr, [1, 2])


@metric("pct_us_adults_jewish_by_religion")
def _pct_us_jbr(fr: Frames) -> JackknifeEstimate:
    return _pct_of_us_adults(fr, [1])


@metric("pct_us_adults_jews_no_religion")
def _pct_us_jnr(fr: Frames) -> JackknifeEstimate:
    return _pct_of_us_adults(fr, [2])


@metric("pct_jews_of_no_religion")
def _pct_jnr(fr: Frames) -> JackknifeEstimate:
    ext = fr.extended
    return weighted_share(
        ext, ext["JEWISHCAT"].eq(2), "EXTWEIGHT", _net_jewish(ext)
    ).scaled(100)


def _branch_share(fr: Frames, branch_code: int) -> JackknifeEstimate:
    ext = fr.extended
    jews = _net_jewish(ext)
    return weighted_share(
        ext, jews & ext["BRANCH"].eq(branch_code), "EXTWEIGHT", jews
    ).scaled(100)


@metric("pct_orthodox")
def _pct_orthodox(fr: Frames) -> JackknifeEstimate:
    return _branch_share(fr, 2)


@metric("pct_reform")
def _pct_reform(fr: Frames) -> JackknifeEstimate:
    return _branch_share(fr, 3)


@metric("pct_conservative")
def _pct_conservative(fr: Frames) -> JackknifeEstimate:
    return _branch_share(fr, 1)


def _intermarried(fr: Frames, base_extra: pd.Series | None = None) -> JackknifeEstimate:
    ext = fr.extended
    base = _net_jewish(ext) & ext["MARITAL"].eq(1) & ext["SPJEWISHCAT"].notna()
    if base_extra is not None:
        base &= base_extra
    non_jewish_spouse = ext["SPJEWISHCAT"].isin([3, 4, 5])
    return weighted_share(ext, base & non_jewish_spouse, "EXTWEIGHT", base).scaled(100)


@metric("pct_intermarried_all")
def _pct_intermarried(fr: Frames) -> JackknifeEstimate:
    return _intermarried(fr)


@metric("pct_intermarried_since_2010")
def _pct_intermarried_2010s(fr: Frames) -> JackknifeEstimate:
    return _intermarried(fr, fr.extended["MYEAR"].eq(5))


@metric("pct_intermarried_nonorthodox_since_2010")
def _pct_intermarried_nonorth(fr: Frames) -> JackknifeEstimate:
    ext = fr.extended
    return _intermarried(fr, ext["MYEAR"].eq(5) & ~ext["BRANCH"].eq(2))


# ---------------------------------------------------------------------------
# Gate runner
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class GateRow:
    target: Target
    estimate: JackknifeEstimate

    @property
    def delta(self) -> float:
        return self.estimate.point - self.target.published

    @property
    def passed(self) -> bool:
        return abs(self.delta) <= self.target.tolerance


def run_gate(
    targets: Iterable[Target],
    frames: Frames,
    metrics: dict[str, MetricFn] | None = None,
) -> list[GateRow]:
    metrics = METRICS if metrics is None else metrics
    return [GateRow(t, metrics[t.metric](frames)) for t in targets]


def render_report(rows: list[GateRow], signed: bool) -> str:
    lines: list[str] = []
    if not signed:
        lines += [UNSIGNED_BANNER, ""]
    status = "" if signed else "  [NONCITABLE: coding-rules v0.1-draft unsigned]"
    header = (
        f"{'target':<42} {'published':>9} {'reproduced':>10} "
        f"{'delta':>7} {'tol':>5}  {'95% CI (jackknife)':<20} {'n':>6}  verdict"
    )
    lines += [f"Replication gate — Pew Jewish Americans in 2020{status}", header,
              "-" * len(header)]
    for row in rows:
        est, t = row.estimate, row.target
        lines.append(
            f"{t.id:<42} {t.published:>9.2f} {est.point:>10.2f} "
            f"{row.delta:>+7.2f} {t.tolerance:>5.2f}  "
            f"[{est.ci_low:.2f}, {est.ci_high:.2f}]{'':<6} "
            f"{est.n_unweighted:>5}  {'PASS' if row.passed else 'FAIL'}"
        )
    n_pass = sum(r.passed for r in rows)
    lines.append("-" * len(header))
    lines.append(
        f"{n_pass}/{len(rows)} targets reproduced "
        f"(gate policy: ALL {len(rows)} listed targets must pass — "
        "conservative superset of the pre-registered >= 5 floor; "
        f"{'GATE PASS' if n_pass == len(rows) else 'GATE FAIL'})"
    )
    if not signed:
        lines += ["", UNSIGNED_BANNER]
    return "\n".join(lines)


def main() -> int:
    signed = rules_signed()
    targets = load_targets()
    rows = run_gate(targets, Frames())
    print(render_report(rows, signed))
    return 0 if all(r.passed for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
