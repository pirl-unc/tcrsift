#!/usr/bin/env python3
"""Generate Figure 1: Minimalist quantitative overview of the 15 public benchmark cohorts.

Encodes ground-truth tier, species, T-cell lineage, antigen class (matching Figure 2),
negative comparator type, and evaluated positive vs. comparator clonotype counts on a
log10 scale without text-heavy table clutter (full metadata live in Table S1).

Writes:
  - docs/assets/technical-report/figures/public_datasets_ground_truth.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
OUT_SVG = ROOT / "docs" / "assets" / "technical-report" / "figures" / "public_datasets_ground_truth.svg"

INK = "#161616"
INK2 = "#4a4f55"
GRID = "#eaecef"
SPINE = "#222222"
POS_COL = "#2b5c8f"
NEG_COL = "#b4bcc4"
CTRL_COL = "#c84b31"
DEF_COL = "#2a827a"

# Exact antigen-class palette shared with Figure 2 (ColorBrewer/NPG)
ANTIGEN_COLORS = {
    "tumor": ("Tumor / neoantigen", "#c84b31"),
    "oncovir": ("Oncovirus", "#d17a22"),
    "self": ("Autoimmune / self", "#756bb1"),
    "pathogen": ("Vaccine / pathogen", "#2b5c8f"),
    "state": ("Tissue / lineage state", "#6b7785"),
}

# (tier, label, species, lineage, antigen_key, defined_neg, n_pos, n_neg, count_note)
# Exact clone counts from benchmarks/prism_evaluation/results/ & benchmarks/public_mouse/results/
COHORTS = [
    # Tier 1: Cloned TCR functional assay (4)
    (1, "Meng 2023 · PDAC TIL", "Hu", "CD8", "tumor", True, 94, 55, "94 / 55"),
    (1, "Chiffelle 2024 · Melanoma TIL", "Hu", "CD8", "tumor", True, 72, 94, "72 / 94"),
    (1, "Caushi 2021 · NSCLC TIL", "Hu", "CD8", "tumor", True, 18, 13, "18 / 13"),
    (1, "Veatch 2022 · Melanoma CD4", "Hu", "CD4", "tumor", False, 28, 646, "28 / 646 (non-Treg)"),
    # Tier 2: pMHC multimer / tetramer / dextramer (6)
    (2, "Eberhardt 2021 · HPV+ HNSCC", "Hu", "CD8", "oncovir", False, 56, 710, "56 / 710"),
    (2, "Pulliam 2024 · MCC blood & TIL", "Hu", "CD8", "oncovir", True, 32, 14, "32 / 14 blood; 5 / 53 TIL"),
    (2, "10x Genomics · Healthy blood", "Hu", "CD8", "pathogen", True, 2157, 161, "2,157 / 161"),
    (2, "Minervina 2022 · SARS-CoV-2", "Hu", "CD8", "pathogen", True, 46, 603, "46 / 603"),
    (2, "Kasmani 2022 · NOD islet/spleen", "Mo", "CD8", "self", True, 59, 75, "59 / 75"),
    (2, "Khatun 2021 · LCMV spleen CD4", "Mo", "CD4", "pathogen", True, 693, 0, "693 GP66+"),
    # Tier 3: Paired ex vivo restimulation (1)
    (3, "Fischer 2021 · 16 h Spike restim", "Hu", "CD8/4", "pathogen", True, 121, 99, "121 / 99"),
    # Tier 4: Tissue / lineage state controls (4)
    (4, "Oh 2020 · Bladder CD4 Treg", "Hu", "CD4", "state", True, 163, 163, "163 / 163"),
    (4, "Bhatt 2021 · MC38 multi-organ", "Mo", "CD8", "state", False, 368, 99, "368 / 99"),
    (4, "Boland 2020 · Colon TRM & UC", "Hu", "CD8", "self", True, 164, 159, "164 / 159"),
    (4, "Ramaswamy 2021 · MIS-C blood", "Hu", "CD8", "pathogen", True, 163, 218, "163 / 218"),
]

TIER_LABELS = {
    1: "Functional\nTCR",
    2: "pMHC\nMultimer",
    3: "Ex vivo\nRestim",
    4: "State /\nTissue",
}


def make_figure(out_svg: Path) -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "text.color": INK,
        }
    )

    n = len(COHORTS)
    # Assign y positions with subtle visual gaps between ground-truth tiers
    y_pos: list[float] = []
    cur_y = 0.0
    prev_tier = COHORTS[0][0]
    for row in COHORTS:
        if row[0] != prev_tier:
            cur_y += 0.55
            prev_tier = row[0]
        y_pos.append(cur_y)
        cur_y += 1.0
    y = np.array(y_pos)
    y_max = y[-1]

    fig = plt.figure(figsize=(9.2, 5.45))
    gs = fig.add_gridspec(
        1,
        2,
        width_ratios=[1.12, 1.48],
        wspace=0.05,
        left=0.30,
        right=0.98,
        top=0.885,
        bottom=0.145,
    )
    ax_meta = fig.add_subplot(gs[0, 0])
    ax_bar = fig.add_subplot(gs[0, 1], sharey=ax_meta)

    # ---- Left axis: clean categorical matrix (Species, Lineage, Antigen class, Comparator) ----
    ax_meta.set_xlim(-0.5, 3.6)
    ax_meta.set_ylim(y_max + 0.65, -0.75)
    for sp in ax_meta.spines.values():
        sp.set_visible(False)
    ax_meta.tick_params(axis="both", length=0)
    ax_meta.set_xticks([0.0, 1.0, 2.0, 3.0])
    ax_meta.set_xticklabels(["Species", "Lineage", "Antigen", "Control"], fontsize=8.3, fontweight="bold", color=INK)
    ax_meta.xaxis.tick_top()

    ax_meta.set_yticks(y)
    ax_meta.set_yticklabels([c[1] for c in COHORTS], fontsize=8.4, color=INK)

    # Tier brackets on the far left of cohort labels
    for tier in (1, 2, 3, 4):
        idxs = [i for i, c in enumerate(COHORTS) if c[0] == tier]
        y0, y1 = y[idxs[0]] - 0.34, y[idxs[-1]] + 0.34
        ymid = 0.5 * (y0 + y1)
        # Bracket line in axes-fraction x coordinates to the left of y-tick labels
        ax_meta.plot(
            [-0.86, -0.86],
            [y0, y1],
            color="#8A949E",
            lw=1.1,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )
        ax_meta.plot(
            [-0.86, -0.83],
            [y0, y0],
            color="#8A949E",
            lw=1.1,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )
        ax_meta.plot(
            [-0.86, -0.83],
            [y1, y1],
            color="#8A949E",
            lw=1.1,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )
        ax_meta.text(
            -0.89,
            ymid,
            TIER_LABELS[tier],
            ha="right",
            va="center",
            fontsize=7.4,
            fontweight="bold",
            color=INK2,
            linespacing=1.12,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )

    # Subtle horizontal dividers between tiers spanning both subplots
    for i in range(1, n):
        if COHORTS[i][0] != COHORTS[i - 1][0]:
            y_sep = 0.5 * (y[i - 1] + y[i])
            ax_meta.axhline(y_sep, color=GRID, lw=0.9, zorder=0)
            ax_bar.axhline(y_sep, color=GRID, lw=0.9, zorder=0)

    # Populate minimal categorical glyphs
    for yi, (_, _, sp, lin, ag_key, def_neg, _, _, _) in zip(y, COHORTS):
        # Species: filled dark circle = Human, open dark circle = Mouse
        if sp == "Hu":
            ax_meta.scatter(0.0, yi, s=42, color=INK, edgecolors=INK, linewidths=0.9, zorder=3)
        else:
            ax_meta.scatter(0.0, yi, s=42, color="white", edgecolors=INK, linewidths=1.2, zorder=3)

        # Lineage: crisp text token
        lin_col = POS_COL if lin == "CD8" else ("#756bb1" if lin == "CD4" else INK2)
        ax_meta.text(1.0, yi, lin, ha="center", va="center", fontsize=7.8, fontweight="bold", color=lin_col)

        # Antigen class: single crisp square swatch matching Figure 2
        ag_col = ANTIGEN_COLORS[ag_key][1]
        ax_meta.scatter(2.0, yi, s=68, marker="s", color=ag_col, edgecolors="white", linewidths=0.4, zorder=3)

        # Negative comparator: filled diamond = defined negative/control; open = unlabeled background
        if def_neg:
            ax_meta.scatter(3.0, yi, s=38, marker="D", color=DEF_COL, edgecolors=DEF_COL, linewidths=0.9, zorder=3)
        else:
            ax_meta.scatter(3.0, yi, s=38, marker="D", color="white", edgecolors=CTRL_COL, linewidths=1.2, zorder=3)

    # ---- Right axis: quantitative log10 horizontal bars of evaluated positive & comparator clones ----
    bar_h = 0.34
    for yi, (_, _, _, _, _, _, n_pos, n_neg, note) in zip(y, COHORTS):
        if n_neg > 0:
            ax_bar.barh(yi - bar_h / 2 - 0.02, n_pos, height=bar_h, color=POS_COL, edgecolor="none", zorder=3)
            ax_bar.barh(yi + bar_h / 2 + 0.02, n_neg, height=bar_h, color=NEG_COL, edgecolor="none", zorder=3)
            xmax = max(n_pos, n_neg)
        else:
            ax_bar.barh(yi, n_pos, height=bar_h * 1.15, color=POS_COL, edgecolor="none", zorder=3)
            xmax = n_pos
        ax_bar.text(xmax * 1.16, yi, note, ha="left", va="center", fontsize=7.5, color=INK2)

    ax_bar.set_xscale("log")
    ax_bar.set_xlim(1, 22000)
    ax_bar.set_xticks([10, 100, 1000, 10000])
    ax_bar.set_xticklabels(["10", "100", "1,000", "10,000"], fontsize=8.0, color=INK2)
    ax_bar.xaxis.tick_top()
    ax_bar.xaxis.set_label_position("top")
    ax_bar.set_xlabel("Evaluated clonotypes (positive / comparator, log scale)", fontsize=8.3, fontweight="bold", color=INK, labelpad=6)

    ax_bar.grid(axis="x", color=GRID, lw=0.7, zorder=0)
    ax_bar.set_axisbelow(True)
    ax_bar.spines["top"].set_color(SPINE)
    ax_bar.spines["left"].set_color(SPINE)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.spines["bottom"].set_visible(False)
    ax_bar.tick_params(axis="y", left=False, labelleft=False)
    ax_bar.tick_params(axis="x", length=3, color=SPINE)

    # ---- Clean two-row bottom legend ----
    row1_handles = [
        Patch(facecolor=POS_COL, label="Positive / target clones"),
        Patch(facecolor=NEG_COL, label="Comparator / negative clones"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=5.5, color=INK, label="Human"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=5.5, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.2, label="Mouse"),
        Line2D([0], [0], marker="D", linestyle="none", markersize=5.2, color=DEF_COL, label="Defined negative / control"),
        Line2D([0], [0], marker="D", linestyle="none", markersize=5.2, markerfacecolor="white", markeredgecolor=CTRL_COL, markeredgewidth=1.2, label="Unlabeled background"),
    ]
    row2_handles = [
        Line2D([0], [0], marker="s", linestyle="none", markersize=6.2, color=col, label=lbl)
        for lbl, col in ANTIGEN_COLORS.values()
    ]

    leg1 = fig.legend(
        handles=row1_handles,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.055),
        ncol=6,
        frameon=False,
        fontsize=7.4,
        handletextpad=0.45,
        columnspacing=1.0,
    )
    fig.add_artist(leg1)
    fig.legend(
        handles=row2_handles,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.012),
        ncol=5,
        frameon=False,
        fontsize=7.4,
        handletextpad=0.45,
        columnspacing=1.15,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def main() -> None:
    make_figure(OUT_SVG)
    print(f"Wrote {OUT_SVG}")


if __name__ == "__main__":
    main()
