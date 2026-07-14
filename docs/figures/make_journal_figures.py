"""Figures for the Contemporary Jewry descriptive manuscript.

Unlike the legacy projection figures, these are generated directly from the
same table objects that write findings/tables/*.md, so plotted values cannot
drift from the signed-weight/replicate-weight calculations.

Run from the repository root:
uv run python docs/figures/make_journal_figures.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from naso.estimates import build_journal_tables
from naso.ingest import BOTH, F_ONLY, M_ONLY
from naso.replication import Frames

BLUE, AQUA, VIOLET = "#2a78d6", "#1baf7a", "#4a3aa7"
INK, MUTED, GRID = "#333333", "#6b6a63", "#e6e5df"
OUT = Path(__file__).resolve().parent
MANUSCRIPT_OUT = OUT.parents[1] / "manuscript"
MANUSCRIPT_OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "text.color": INK,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 200,
        "savefig.dpi": 600,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.facecolor": "white",
    }
)


def horizontal_interval(ax, y, value, low, high, color, marker="o"):
    ax.plot(
        [low, high],
        [y, y],
        color=color,
        lw=2,
        solid_capstyle="round",
        zorder=3,
    )
    ax.plot(
        [value],
        [y],
        marker,
        color=color,
        ms=7,
        zorder=4,
        markeredgecolor="white",
        markeredgewidth=1.2,
    )


tables = {table.table_id: table for table in build_journal_tables(Frames())}

# Figure 1: the revised paper's central construct correction.
parentage = tables["parentage-population"]
parentage_rows = {row.label: row.cells for row in parentage.rows}
configs = (M_ONLY, F_ONLY, BOTH)
colors = {M_ONLY: BLUE, F_ONLY: AQUA, BOTH: VIOLET}

fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.15), sharey=True)
for y, config in enumerate(reversed(configs)):
    share = parentage_rows[config][1].value
    self_identification = parentage_rows[config][2].value
    net_jewish = parentage_rows[config][3].value
    horizontal_interval(
        axes[0], y, share.point, share.ci_low, share.ci_high, colors[config]
    )
    horizontal_interval(
        axes[1],
        y + 0.11,
        self_identification.point,
        self_identification.ci_low,
        self_identification.ci_high,
        colors[config],
        marker="o",
    )
    horizontal_interval(
        axes[1],
        y - 0.11,
        net_jewish.point,
        net_jewish.ci_low,
        net_jewish.ci_high,
        colors[config],
        marker="s",
    )
axes[0].set_yticks(range(3), list(reversed(configs)))
axes[0].set_xlim(0, 50)
axes[0].set_xlabel("share of Extended universe (%)")
axes[0].set_title("Reported parent configuration", loc="left", fontsize=10)
axes[1].set_xlim(0, 100)
axes[1].set_xlabel("weighted percentage within configuration")
axes[1].set_title("Two current-identity boundaries", loc="left", fontsize=10)
axes[1].plot(
    [],
    [],
    marker="o",
    linestyle="None",
    color=INK,
    label="Any Jewish self-identification",
)
axes[1].plot(
    [],
    [],
    marker="s",
    linestyle="None",
    color=INK,
    label="Inside Pew net-Jewish categories",
)
axes[1].legend(
    frameon=False,
    fontsize=7.5,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.24),
)
fig.text(
    0.01,
    0.01,
    "Not plotted: remote family connection; unclear or other parentage; "
    "neither parent/no volunteered remote connection.",
    ha="left",
    va="bottom",
    fontsize=7,
    color=MUTED,
)
fig.subplots_adjust(bottom=0.31, wspace=0.22)
fig.savefig(OUT / "fig1-parentage-identification.png")
fig.savefig(
    MANUSCRIPT_OUT / "Fig1.pdf",
    metadata={"Title": "", "Author": "", "Subject": "", "Keywords": ""},
)
plt.close(fig)

# Figure 2: father-only and mother-only identifiers on comparable outcomes.
attachment = {
    row.label: row.cells
    for row in tables["attachment-exclusion-by-parentage"].rows
}
participation = {
    row.label: row.cells for row in tables["participation-by-parentage"].rows
}
outcomes = (
    ("Belonging\n(at least some)", 0, "attachment"),
    (
        "Importance that grandchildren be Jewish\n(at least somewhat)",
        1,
        "attachment",
    ),
    ("Either exclusion reason\n(conditional item universe)", 2, "attachment"),
    ("Services at least\na few times yearly", 0, "participation"),
    ("Life-cycle ritual\nin prior year", 2, "participation"),
)
fig, ax = plt.subplots(figsize=(8.4, 4.4))
offset = {M_ONLY: 0.12, F_ONLY: -0.12}
markers = {M_ONLY: "o", F_ONLY: "s"}
linestyles = {M_ONLY: "-", F_ONLY: "--"}
for x, (_, index, source) in enumerate(outcomes):
    rows = attachment if source == "attachment" else participation
    for config in (M_ONLY, F_ONLY):
        estimate = rows[config][index].value
        horizontal_y = x + offset[config]
        ax.plot(
            [estimate.ci_low, estimate.ci_high],
            [horizontal_y, horizontal_y],
            color=colors[config],
            lw=2,
            linestyle=linestyles[config],
            solid_capstyle="round",
            zorder=3,
        )
        ax.plot(
            [estimate.point],
            [horizontal_y],
            marker=markers[config],
            linestyle="None",
            color=colors[config],
            ms=6,
            markeredgecolor="white",
            markeredgewidth=1.1,
            label=config if x == 0 else None,
            zorder=4,
        )
ax.set_yticks(range(len(outcomes)), [item[0] for item in outcomes], fontsize=8.5)
ax.invert_yaxis()
ax.set_xlim(0, 90)
ax.set_xlabel("weighted percentage (95% jackknife CI)")
ax.set_title(
    "Selected outcomes among respondents inside Pew's net-Jewish categories",
    loc="left",
    fontsize=10,
)
ax.legend(frameon=False, loc="lower right")
fig.savefig(OUT / "fig2-one-parent-connection.png")
fig.savefig(
    MANUSCRIPT_OUT / "Fig2.pdf",
    metadata={"Title": "", "Author": "", "Subject": "", "Keywords": ""},
)
plt.close(fig)

print("wrote 2 high-resolution PNGs and 2 vector manuscript PDFs")
