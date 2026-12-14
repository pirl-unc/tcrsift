#!/usr/bin/env python3
"""Generate Figure 2: Minimalist quantitative overview of the 15 public benchmark cohorts.

Encodes ground-truth assay tier (left brackets), species (self-labeling pills),
T-cell lineage (CD4/CD8/CD4/8), antigen class (self-labeling pills matching
Figure 3's ribbon), and evaluated positive vs. comparator clonotype counts on a
log10 scale, with solid vs. hatched comparator bars distinguishing known/tested
negatives from untested TIL backgrounds (matching Figure 4).

Writes:
  - docs/assets/technical-report/figures/public_datasets_ground_truth.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[2]
OUT_SVG = ROOT / "docs" / "assets" / "technical-report" / "figures" / "public_datasets_ground_truth.svg"

INK = "#161616"
INK2 = "#4a4f55"
GRID = "#eaecef"
SPINE = "#222222"
POS_COL = "#2b5c8f"
NEG_COL = "#b4bcc4"
UNLAB_EDGE = "#c84b31"
UNLAB_FILL = "#fdf3f1"

# Exact antigen-class palette shared with Figure 3 (ColorBrewer/NPG)
ANTIGEN_SPECS: dict[str, tuple[str, str]] = {
    "tumor": ("Tumor", "#c84b31"),
    "oncovir": ("Oncovirus", "#d17a22"),
    "self": ("Self / Auto", "#756bb1"),
    "pathogen": ("Pathogen", "#2b5c8f"),
    "state": ("State / Treg", "#6b7785"),
}

SPECIES_STYLE: dict[str, tuple[str, str, str]] = {
    "Human": ("#e8eef5", "#1e3a5f", "#b9cbe0"),
    "Mouse": ("#fbf0e4", "#9a4d16", "#e4c39f"),
}

# (tier, label, species, lineage, antigen_key, defined_neg, n_pos, n_neg, count_note)
# Uniform numeric pos / neg labels; cohort-specific caveats live in Table S1 & caption.
COHORTS = [
    # Tier 1: Cloned TCR functional assay (4)
    (1, "Meng 2023 · PDAC TIL", "Human", "CD8", "tumor", True, 94, 55, "94 / 55"),
    (1, "Chiffelle 2024 · Melanoma TIL", "Human", "CD8", "tumor", True, 72, 94, "72 / 94"),
    (1, "Caushi 2021 · NSCLC TIL", "Human", "CD8", "tumor", True, 18, 13, "18 / 13"),
    (1, "Veatch 2022 · Melanoma CD4", "Human", "CD4", "tumor", False, 28, 646, "28 / 646"),
    # Tier 2: pMHC multimer / tetramer / dextramer (6)
    (2, "Eberhardt 2021 · HPV+ HNSCC", "Human", "CD8", "oncovir", False, 56, 710, "56 / 710"),
    (2, "Pulliam 2024 · MCC blood & TIL", "Human", "CD8", "oncovir", True, 32, 14, "32 / 14"),
    (2, "10x Genomics · Healthy blood", "Human", "CD8", "pathogen", True, 2157, 161, "2,157 / 161"),
    (2, "Minervina 2022 · SARS-CoV-2", "Human", "CD8", "pathogen", True, 46, 603, "46 / 603"),
    (2, "Kasmani 2022 · NOD islet/spleen", "Mouse", "CD8", "self", True, 59, 75, "59 / 75"),
    (2, "Khatun 2021 · LCMV spleen CD4", "Mouse", "CD4", "pathogen", True, 693, 0, "693"),
    # Tier 3: Paired ex vivo restimulation (1)
    (3, "Fischer 2021 · 16 h Spike restim", "Human", "CD4/8", "pathogen", True, 121, 99, "121 / 99"),
    # Tier 4: Tissue / lineage state controls (4)
    (4, "Oh 2020 · Bladder CD4 Treg", "Human", "CD4", "state", True, 163, 163, "163 / 163"),
    (4, "Bhatt 2021 · MC38 multi-organ", "Mouse", "CD8", "state", False, 368, 99, "368 / 99"),
    (4, "Boland 2020 · Colon TRM & UC", "Human", "CD8", "self", True, 164, 159, "164 / 159"),
    (4, "Ramaswamy 2021 · MIS-C blood", "Human", "CD8", "pathogen", True, 163, 218, "163 / 218"),
]

TIER_LABELS = {
    1: "Functional\nTCR",
    2: "pMHC\nMultimer",
    3: "Ex vivo\nRestim",
    4: "State /\nTissue",
}


def _draw_pill(
    ax,
    cx: float,
    cy: float,
    w: float,
    h: float,
    text: str,
    *,
    facecolor: str,
    textcolor: str,
    edgecolor: str = "none",
    lw: float = 0.6,
    fontsize: float = 7.0,
) -> None:
    pill = FancyBboxPatch(
        (cx - w / 2.0, cy - h / 2.0),
        w,
        h,
        boxstyle="round,pad=0.0,rounding_size=0.14",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=3,
    )
    ax.add_patch(pill)
    ax.text(
        cx,
        cy,
        text,
        ha="center",
        va="center",
        fontsize=fontsize,
        fontweight="bold",
        color=textcolor,
        zorder=4,
    )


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

    fig = plt.figure(figsize=(9.5, 5.45))
    gs = fig.add_gridspec(
        1,
        2,
        width_ratios=[1.22, 1.42],
        wspace=0.06,
        left=0.295,
        right=0.985,
        top=0.89,
        bottom=0.105,
    )
    ax_meta = fig.add_subplot(gs[0, 0])
    ax_bar = fig.add_subplot(gs[0, 1], sharey=ax_meta)

    # ---- Left axis: self-labeling categorical pills (Species, Lineage, Antigen) ----
    # Column centers chosen so pill widths never crowd each other
    col_x = [0.0, 1.08, 2.38]
    ax_meta.set_xlim(-0.68, 3.25)
    ax_meta.set_ylim(y_max + 0.65, -0.75)
    for sp in ax_meta.spines.values():
        sp.set_visible(False)
    ax_meta.tick_params(axis="both", length=0)
    ax_meta.set_xticks(col_x)
    ax_meta.set_xticklabels(
        ["Species", "Lineage", "Antigen class"],
        fontsize=8.3,
        fontweight="bold",
        color=INK,
    )
    ax_meta.xaxis.tick_top()

    ax_meta.set_yticks(y)
    ax_meta.set_yticklabels([c[1] for c in COHORTS], fontsize=8.4, color=INK)

    # Tier brackets on the far left of cohort labels
    for tier in (1, 2, 3, 4):
        idxs = [i for i, c in enumerate(COHORTS) if c[0] == tier]
        y0, y1 = y[idxs[0]] - 0.34, y[idxs[-1]] + 0.34
        ymid = 0.5 * (y0 + y1)
        ax_meta.plot(
            [-0.81, -0.81],
            [y0, y1],
            color="#8A949E",
            lw=1.1,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )
        ax_meta.plot(
            [-0.81, -0.78],
            [y0, y0],
            color="#8A949E",
            lw=1.1,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )
        ax_meta.plot(
            [-0.81, -0.78],
            [y1, y1],
            color="#8A949E",
            lw=1.1,
            transform=ax_meta.get_yaxis_transform(),
            clip_on=False,
        )
        ax_meta.text(
            -0.84,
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

    # Subtle horizontal dividers between assay tiers spanning both subplots
    for i in range(1, n):
        if COHORTS[i][0] != COHORTS[i - 1][0]:
            y_sep = 0.5 * (y[i - 1] + y[i])
            ax_meta.axhline(y_sep, color=GRID, lw=0.9, zorder=0)
            ax_bar.axhline(y_sep, color=GRID, lw=0.9, zorder=0)

    # Populate self-labeling categorical badges
    for yi, (_, _, sp, lin, ag_key, _, _, _, _) in zip(y, COHORTS):
        # Species pill: Human vs. Mouse
        sp_bg, sp_fg, sp_ed = SPECIES_STYLE[sp]
        _draw_pill(
            ax_meta,
            col_x[0],
            yi,
            w=1.08,
            h=0.60,
            text=sp,
            facecolor=sp_bg,
            textcolor=sp_fg,
            edgecolor=sp_ed,
            lw=0.7,
            fontsize=7.0,
        )

        # Lineage token (CD8, CD4, CD4/8)
        lin_col = POS_COL if lin == "CD8" else ("#756bb1" if lin == "CD4" else INK2)
        ax_meta.text(
            col_x[1],
            yi,
            lin,
            ha="center",
            va="center",
            fontsize=7.8,
            fontweight="bold",
            color=lin_col,
        )

        # Antigen class semantic pill matching Figure 3's ribbon palette
        ag_lbl, ag_col = ANTIGEN_SPECS[ag_key]
        _draw_pill(
            ax_meta,
            col_x[2],
            yi,
            w=1.48,
            h=0.60,
            text=ag_lbl,
            facecolor=ag_col,
            textcolor="white",
            edgecolor="white",
            lw=0.5,
            fontsize=6.9,
        )

    # ---- Right axis: quantitative log10 horizontal bars of evaluated positive & comparator clones ----
    bar_h = 0.34
    for yi, (_, _, _, _, _, def_neg, n_pos, n_neg, note) in zip(y, COHORTS):
        if n_neg > 0:
            ax_bar.barh(
                yi - bar_h / 2 - 0.02,
                n_pos,
                height=bar_h,
                color=POS_COL,
                edgecolor="none",
                zorder=3,
            )
            if def_neg:
                ax_bar.barh(
                    yi + bar_h / 2 + 0.02,
                    n_neg,
                    height=bar_h,
                    color=NEG_COL,
                    edgecolor="none",
                    zorder=3,
                )
            else:
                ax_bar.barh(
                    yi + bar_h / 2 + 0.02,
                    n_neg,
                    height=bar_h,
                    facecolor=UNLAB_FILL,
                    edgecolor=UNLAB_EDGE,
                    linewidth=0.9,
                    hatch="////",
                    zorder=3,
                )
            xmax = max(n_pos, n_neg)
        else:
            ax_bar.barh(
                yi,
                n_pos,
                height=bar_h * 1.15,
                color=POS_COL,
                edgecolor="none",
                zorder=3,
            )
            xmax = n_pos
        ax_bar.text(xmax * 1.18, yi, note, ha="left", va="center", fontsize=7.6, color=INK2)

    ax_bar.set_xscale("log")
    ax_bar.set_xlim(1, 14000)
    ax_bar.set_xticks([10, 100, 1000, 10000])
    ax_bar.set_xticklabels(["10", "100", "1,000", "10,000"], fontsize=8.0, color=INK2)
    ax_bar.xaxis.tick_top()
    ax_bar.xaxis.set_label_position("top")
    ax_bar.set_xlabel(
        "Evaluated clonotypes (positive / comparator, log scale)",
        fontsize=8.3,
        fontweight="bold",
        color=INK,
        labelpad=6,
    )

    ax_bar.grid(axis="x", color=GRID, lw=0.7, zorder=0)
    ax_bar.set_axisbelow(True)
    ax_bar.spines["top"].set_color(SPINE)
    ax_bar.spines["left"].set_color(SPINE)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.spines["bottom"].set_visible(False)
    ax_bar.tick_params(axis="y", left=False, labelleft=False)
    ax_bar.tick_params(axis="x", length=3, color=SPINE)

    # ---- Clean single-row bottom legend (only bar encodings needed; pills are self-labeling) ----
    legend_handles = [
        Patch(facecolor=POS_COL, edgecolor="none", label="Positive / target clones"),
        Patch(facecolor=NEG_COL, edgecolor="none", label="Known / tested negative clones"),
        Patch(
            facecolor=UNLAB_FILL,
            edgecolor=UNLAB_EDGE,
            linewidth=0.9,
            hatch="////",
            label="Untested TIL background (contains unmeasured reactive clones)",
        ),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.56, 0.015),
        ncol=3,
        frameon=False,
        fontsize=7.6,
        handlelength=1.4,
        handletextpad=0.55,
        columnspacing=1.5,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def main() -> None:
    make_figure(OUT_SVG)
    print(f"Wrote {OUT_SVG}")


if __name__ == "__main__":
    main()
