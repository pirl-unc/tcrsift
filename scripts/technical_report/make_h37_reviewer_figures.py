#!/usr/bin/env python3
"""Generate vector SVG figures for Appendix E (J. Immunol. reviewer responses).

Writes:
  - docs/assets/technical-report/figures/appendix_e1_filtering_flow.svg
  - docs/assets/technical-report/figures/appendix_e2_tcr26_cd4_cd8.svg
  - docs/assets/technical-report/figures/appendix_e3_h37_qc_metrics.svg
  - docs/assets/technical-report/figures/appendix_e4_per_culture_cd4_cd8.svg
  - docs/assets/technical-report/figures/appendix_e5_study_overview_and_causes.svg
  - docs/assets/technical-report/figures/appendix_e6_signature_benchmark.svg
  - docs/assets/technical-report/figures/appendix_e7_round2_comparison.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "docs" / "assets" / "technical-report" / "figures"
SCRATCH_OUT = Path(
    "/Users/iskander/.gemini/antigravity-cli/brain/61450ab9-2661-481a-a44c-ef2a382168e0/scratch/h37_audit_out"
)

SURFACE = "#ffffff"
MPL_INK = "#161616"
MPL_INK2 = "#52514e"
MPL_GRID = "#e6e5e1"
MPL_NAVY = "#183145"
MPL_TEAL = "#205867"
MPL_BLUE = "#2a78d6"
MPL_AQUA = "#1baf7a"
MPL_ORANGE = "#d95f2a"
MPL_RED = "#c0392b"
MPL_NEUTRAL = "#b9b8b2"

plt.rcParams.update({
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "font.family": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8.8,
    "text.color": MPL_INK,
    "axes.edgecolor": MPL_NEUTRAL,
    "axes.labelcolor": MPL_INK2,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": MPL_INK2,
    "ytick.color": MPL_INK2,
    "grid.color": MPL_GRID,
})

# Exact verified Round 1 audit rows using ONLY droplet-QC-passing single-beta cells (2-8% MT, CD3, UMIs, genes)
# Columns: (tcr_id, peptide_label, p_cd4, b_cd4, p_cd8, b_cd8, dualb_cd8, failqc_b, outcome, filter_group, note)
# filter_group: "F1" (multi-chain expansion order), "F2" (QC on beta-only), "F3" (paired majority vote), "KEEP" (retained CD8+)
TCR26_AUDIT = [
    # Step 1: Removed by expanding multi-chain CTaa before calling lineage (6 TCRs)
    ("TCR-9",  "P10 DYNC1H1", 33, 0,  0,  0, 1,   1, "MHC-II hit",   "F1", "1 dual-β doublet overrode 33 paired CD4+"),
    ("TCR-1",  "P1 EPG5",     23, 1,  0,  0, 1,   0, "Non-reactive", "F1", "1 dual-β doublet overrode 23 paired CD4+ (+1 β-only)"),
    ("TCR-7",  "P7 TECPR1",   22, 1,  1,  0, 0,   0, "Non-reactive", "F1", "1 dual-α CD8+ cell overrode 22 paired CD4+ (+1 β-only)"),
    ("TCR-8",  "P7 TECPR1",   31, 0,  1,  0, 1,   0, "Non-reactive", "F1", "1 dual-β doublet overrode 31 paired CD4+ (vs 1 CD8+)"),
    ("TCR-13", "P12 NR2F2",   16, 0,  1,  0, 1,   0, "Non-reactive", "F1", "1 dual-β doublet overrode 16 paired CD4+ (vs 1 CD8+)"),
    ("TCR-14", "P12 NR2F2",   30, 2,  0,  0, 1,   1, "Non-reactive", "F1", "1 dual-β doublet overrode 30 paired CD4+ (+2 β-only)"),
    # Step 2: Removed by applying droplet QC (2-8% MT) to beta-only cells (1 TCR)
    ("TCR-24", "P15 EXOC4",    0, 0,  0,  0, 1,   6, "MHC-II hit",   "F2", "0 QC-pass single-β (6 dying >8% MT β-only: 4 CD4+)"),
    # Step 3: Removed by clone-level paired CD4/CD8 majority voting excl. dual-beta doublets (3 TCRs)
    ("TCR-25", "P15 EXOC4",    2, 5,  2,  9, 0,  30, "MHC-II hit",   "F3", "Paired tied 2 vs 2 (no CD8+ maj.; +9 CD8 / 5 CD4 β-only)"),
    ("TCR-26", "P15 EXOC4",    1, 1,  0,  0, 1,  27, "MHC-II hit",   "F3", "Paired 0 CD8 vs 1 CD4 (+1 β-only, 1 doublet; CD4+ TIL)"),
    ("TCR-17", "P15 EXOC4",    0, 8,  0, 11, 1, 117, "Non-reactive", "F3", "0 paired single-β (+11 CD8 / 8 CD4 β-only; 1 doublet)"),
    # Retained in CD8+ shortlist after all 3 filters (16 TCRs; wet-lab: 2 peptide-independent EBV-LCL, 14 non-reactive, 0 vaccine-epitope hits)
    ("TCR-15", "P13 CUL9",     0, 0, 53,  0, 0,   1, "Non-reactive", "KEEP", "53 paired CD8+ (non-reactive)"),
    ("TCR-5",  "P5 MYO15B",    0, 0, 39,  0, 2,   0, "Non-reactive", "KEEP", "39 paired CD8+, dual-α (non-reactive)"),
    ("TCR-6",  "P5 MYO15B",    0, 0, 38,  0, 2,   0, "Non-reactive", "KEEP", "38 paired CD8+, dual-α (non-reactive)"),
    ("TCR-11", "P11 MYO9A",    0, 0, 19,  0, 0,   1, "Non-reactive", "KEEP", "19 paired CD8+ (non-reactive)"),
    ("TCR-12", "P12 NR2F2",    0, 0, 12,  7, 0,   1, "Non-reactive", "KEEP", "12 paired + 7 β-only CD8+ (non-reactive)"),
    ("TCR-10", "P11 MYO9A",    0, 0, 18,  0, 0,   0, "EBV-LCL hit",  "KEEP", "18 paired CD8+"),
    ("TCR-4",  "P5 MYO15B",    0, 0,  9,  0, 0,   1, "EBV-LCL hit",  "KEEP", "9 paired CD8+"),
    ("TCR-19", "P15 EXOC4",    0, 0,  1,  8, 0,   4, "Non-reactive", "KEEP", "1 paired + 8 β-only CD8+ (non-reactive)"),
    ("TCR-16", "P15 EXOC4",    0, 1,  1,  7, 0,  72, "Non-reactive", "KEEP", "Paired 1 CD8 vs 0 CD4 (+7/1 β-only; 72 >8% MT excl.)"),
    ("TCR-2",  "P2 KIF1C",     0, 0,  6,  0, 0,   0, "Non-reactive", "KEEP", "6 paired CD8+ (non-reactive)"),
    ("TCR-22", "P15 EXOC4",    0, 0,  3,  1, 0,   0, "Non-reactive", "KEEP", "3 paired + 1 β-only CD8+ (non-reactive)"),
    ("TCR-20", "P15 EXOC4",    0, 0,  3,  0, 0,   0, "Non-reactive", "KEEP", "3 paired CD8+ (non-reactive)"),
    ("TCR-23", "P15 EXOC4",    0, 0,  2,  1, 3,   4, "Non-reactive", "KEEP", "2 paired + 1 β-only CD8+ (non-reactive)"),
    ("TCR-3",  "P3 KDM3B",     0, 1,  1,  2, 0,   7, "Non-reactive", "KEEP", "Paired 1 CD8 vs 0 CD4 (+2/1 β-only; non-reactive)"),
    ("TCR-21", "P15 EXOC4",    0, 0,  1,  1, 0,   3, "Non-reactive", "KEEP", "1 paired + 1 β-only CD8+ (non-reactive)"),
    ("TCR-18", "P15 EXOC4",    0, 2,  1,  1, 0,  13, "Non-reactive", "KEEP", "Borderline: paired 1 CD8 vs 0 CD4 (+1/2 β-only)"),
]

# Exact verified per-culture summary across all 15 cultures (from all-cells.csv & clones_db)
PER_CULTURE = [
    # (pep, label, seq, qc_pass, conf_cd8_cells, conf_cd4_cells, cd4_excl_ge3, cd8_excl_ge3)
    ("P1",  "P1 EPG5",      4693, 3299, 1183,  433, 12, 3),
    ("P2",  "P2 KIF1C",     4345, 3207,  983,  841, 21, 5),
    ("P3",  "P3 KDM3B",     8123,  497,   59,   36,  1, 0),
    ("P4",  "P4 BTD",       2917, 2084,  733,  353, 11, 2),
    ("P5",  "P5 MYO15B",    7581, 5195, 1943,  506, 13, 6),
    ("P6",  "P6 SLC25A12",  5691, 4057, 1465,  503, 14, 3),
    ("P7",  "P7 TECPR1.C2", 7727, 5460, 2046,  624, 21, 6),
    ("P8",  "P8 TECPR1.C1", 3253, 2466,  857,  453, 11, 3),
    ("P9",  "P9 MAP2",      5498, 4188, 1414, 1129, 28, 3),
    ("P10", "P10 DYNC1H1",  4157, 2993, 1115,  643, 14, 3),
    ("P11", "P11 MYO9A",    3821, 2731, 1037,  439, 11, 5),
    ("P12", "P12 NR2F2",   11636, 7983, 3098,  922, 16, 6),
    ("P13", "P13 CUL9",     5192, 3259, 1207,  479, 10, 4),
    ("P14", "P14 ADGRF5",   9252, 4949, 1560,  901, 13, 3),
    ("P15", "P15 EXOC4",    7607, 1023,  159,   58,  1, 2),
]


def make_fig_e1_filtering_flow(out_svg: Path) -> None:
    """Figure E1: Dedicated diagram of the 3 lineage/QC filtering rules and clone counts on both sides."""
    from matplotlib.patches import FancyBboxPatch

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(10.6, 5.15), gridspec_kw={"height_ratios": [1.35, 1.0]}, constrained_layout=True
    )

    # --- Panel A: Step-by-step cascade across the 26 Round 1 picks ---
    ax_top.set_xlim(0, 100)
    ax_top.set_ylim(0, 10.5)
    ax_top.axis("off")
    ax_top.set_title("A. Step-by-step lineage & QC filtering cascade across the 26 Round 1 CD8+ picks", fontsize=10.2, pad=4)

    boxes = [
        (0.5,  3.8, 20.5, 5.8, "#eef4f6", MPL_NAVY,
         "Original Round 1 list",
         "26 TCRs selected",
         "Wet-lab ELISpot:\n4 MHC-II vaccine hits · 0 MHC-I\n2 EBV-LCL (DMSO+) · 20 neg/unex."),
        (26.5, 3.8, 21.5, 5.8, "#f7f9fa", MPL_TEAL,
         "1. Expand multi-chain first",
         "20 kept  |  −6 removed",
         "Removed: TCR-1, 7, 8, 9★, 13, 14\n(1 multi-chain CD8 cell overrode\n16–33 CD4+ cells)"),
        (53.5, 3.8, 21.5, 5.8, "#f7f9fa", MPL_TEAL,
         "2. Droplet QC on β-only",
         "19 orig + 1 new  |  −1",
         "Removed: TCR-24★\n(0 QC-pass cells; 6 dying >8% MT)\nAdmitted: +1 untested P15 clone"),
        (80.5, 3.8, 19.0, 5.8, "#eaf5f0", MPL_NAVY,
         "3. Paired majority vote",
         "16 orig + 1 new  |  −3",
         "Removed: TCR-17, 25★, 26★\nRetained: 16 orig. (0 MHC-I hits,\n2 EBV-LCL DMSO+, 14 non-react.)"),
    ]
    for x, y0, w, h, bg, ec, title, headline, sub in boxes:
        patch = FancyBboxPatch(
            (x, y0), w, h, boxstyle="round,pad=0.3,rounding_size=0.6",
            facecolor=bg, edgecolor=ec, lw=1.25,
        )
        ax_top.add_patch(patch)
        ax_top.text(x + w / 2, y0 + h - 0.55, title, ha="center", va="top", fontsize=7.8, fontweight="bold", color=MPL_NAVY)
        ax_top.text(x + w / 2, y0 + h - 1.85, headline, ha="center", va="top", fontsize=7.9, fontweight="bold", color=MPL_RED if "−" in headline else MPL_TEAL)
        ax_top.text(x + w / 2, y0 + 0.45, sub, ha="center", va="bottom", fontsize=6.7, color=MPL_INK2, linespacing=1.28)

    for x_start, x_end in [(21.4, 26.1), (48.4, 53.1), (75.4, 80.1)]:
        ax_top.annotate(
            "", xy=(x_end, 6.7), xytext=(x_start, 6.7),
            arrowprops={"arrowstyle": "-|>", "color": MPL_NAVY, "lw": 1.4},
        )

    ax_top.text(
        0.5, 1.35,
        "★ Wet-lab validated MHC-II vaccine hits (TCR-9, 24, 25, 26): all 4 are reclassified out of CD8+ (TCR-1, 7, 9★, and 26★ qualify on the CD4+ list).\n"
        "Wet-lab validated minimal MHC-I vaccine-epitope hits: 0/26 in Round 1; 2/10 in Round 2 (TCR-32 & TCR-34, MAP2 GRVVPFTKA / HLA-B*27:05, both 0 droplets in Round 1).",
        ha="left", va="center", fontsize=7.0, color=MPL_INK2, linespacing=1.35,
        bbox={"facecolor": "#fafbfc", "edgecolor": "#d8e2e5", "pad": 4.2},
    )

    # --- Panel B: Repertoire-wide clone/cell counts on each side of the two primary filters ---
    ax_bot.set_title("B. Repertoire-wide scope across all 91,493 H37004 droplets (counts on each side of each filter)", fontsize=10.2, pad=6)
    cats = [
        "Paired αβ clones (n = 37,589)\nscRNA lineage call",
        "CD4-majority paired clones\n(n = 13,308) — Step 1 risk",
        "α-dropout (β-only) droplets\n(n = 17,678) — Step 2 filter",
    ]
    y = np.arange(len(cats))[::-1]
    # Stacked percentage bars with exact raw counts labeled inside
    # Row 0: 9,958 CD8-maj (26.5%) | 13,308 CD4-maj (35.4%) | 14,323 tie/no-corec (38.1%)
    # Row 1: 143 with >=1 dual-beta CD8 doublet (1.1%, drawn visible at min width or annotated) | 13,165 clean CD4-maj (98.9%)
    # Row 2: 11,049 pass droplet QC 2-8% MT (62.5%) | 6,629 fail droplet QC >8% MT (37.5%)
    ax_bot.barh(y[0], 26.5, height=0.52, color=MPL_BLUE)
    ax_bot.barh(y[0], 35.4, left=26.5, height=0.52, color=MPL_AQUA)
    ax_bot.barh(y[0], 38.1, left=61.9, height=0.52, color="#d7dfe3")
    ax_bot.text(13.25, y[0], "9,958 CD8-maj\n(26.5%)", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white")
    ax_bot.text(26.5 + 17.7, y[0], "13,308 CD4-maj\n(35.4%)", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white")
    ax_bot.text(61.9 + 19.05, y[0], "14,323 tie / no coreceptor\n(38.1%)", ha="center", va="center", fontsize=7.3, color=MPL_INK)

    ax_bot.barh(y[1], 1.1, height=0.52, color=MPL_RED)
    ax_bot.barh(y[1], 98.9, left=1.1, height=0.52, color="#d8efe8")
    ax_bot.text(4.5, y[1], "← 143 clones (1.1%) carry ≥1 dual-β CD8+ doublet (vulnerable to pre-expansion override)", ha="left", va="center", fontsize=7.4, fontweight="bold", color=MPL_RED)
    ax_bot.text(98.5, y[1], "13,165 clean CD4-maj (98.9%)", ha="right", va="center", fontsize=7.3, color=MPL_TEAL)

    ax_bot.barh(y[2], 62.5, height=0.52, color=MPL_TEAL)
    ax_bot.barh(y[2], 37.5, left=62.5, height=0.52, color=MPL_ORANGE)
    ax_bot.text(31.25, y[2], "11,049 pass droplet QC 2–8% MT (62.5%)", ha="center", va="center", fontsize=7.4, fontweight="bold", color="white")
    ax_bot.text(62.5 + 18.75, y[2], "6,629 fail droplet QC (37.5%)\n(mostly >8% MT in P3/P15)", ha="center", va="center", fontsize=7.3, fontweight="bold", color="white")

    ax_bot.set_yticks(y, cats, fontsize=7.8)
    ax_bot.set_xlim(0, 100)
    ax_bot.set_xlabel("Share of repertoire subset (%)", fontsize=8.3)
    ax_bot.tick_params(axis="y", length=0)
    ax_bot.spines["left"].set_visible(False)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def make_fig_e2_tcr26_lineage(out_svg: Path) -> None:
    """Figure E2: Dedicated diverging stacked bar chart of paired vs beta-only QC-passing CD4+ vs CD8+ counts."""
    fig, ax = plt.subplots(figsize=(10.8, 6.75), constrained_layout=True)

    gap_small = 1.25
    gap_big = 1.65
    y_keep = np.arange(0, 16)[::-1].astype(float)
    cur_y = 16.0 - 1.0 + gap_big
    y_f3 = np.arange(cur_y + 0.5, cur_y + 0.5 + 3)[::-1]
    cur_y = float(y_f3[0]) + gap_small
    y_f2 = np.array([cur_y + 0.5])
    cur_y = float(y_f2[0]) + gap_small
    y_f1 = np.arange(cur_y + 0.5, cur_y + 0.5 + 6)[::-1]
    y = np.concatenate([y_f1, y_f2, y_f3, y_keep])

    p_cd4 = np.array([r[2] for r in TCR26_AUDIT], dtype=float)
    b_cd4 = np.array([r[3] for r in TCR26_AUDIT], dtype=float)
    p_cd8 = np.array([r[4] for r in TCR26_AUDIT], dtype=float)
    b_cd8 = np.array([r[5] for r in TCR26_AUDIT], dtype=float)

    ax.barh(y, -p_cd4, height=0.68, color="#159968", label="Paired αβ CD4+ (QC-pass)")
    ax.barh(y, -b_cd4, left=-p_cd4, height=0.68, color="#8cd9bc", label="β-only α-dropout CD4+ (QC-pass)")
    ax.barh(y, p_cd8, height=0.68, color="#1f66c1", label="Paired αβ CD8+ (QC-pass)")
    ax.barh(y, b_cd8, left=p_cd8, height=0.68, color="#8cb8eb", label="β-only α-dropout CD8+ (QC-pass)")

    for idx, row in enumerate(TCR26_AUDIT):
        yi = y[idx]
        tcr_id, pep, pc4, bc4, pc8, bc8, db8, fail_b, outcome, grp, note = row
        tot4 = pc4 + bc4
        tot8 = pc8 + bc8
        if outcome == "MHC-II hit":
            ax.axhspan(yi - 0.43, yi + 0.43, color="#fdf0ea", zorder=0)
        if tot4 > 0:
            lbl4 = f"{pc4}+{bc4}" if bc4 > 0 else str(pc4)
            ax.text(
                -tot4 - 0.9, yi, lbl4, va="center", ha="right", fontsize=7.1,
                color=MPL_TEAL, fontweight="bold" if outcome == "MHC-II hit" else "normal",
            )
        if tot8 > 0:
            lbl8 = f"{pc8}+{bc8}" if bc8 > 0 else str(pc8)
            ax.text(tot8 + 0.9, yi, lbl8, va="center", ha="left", fontsize=7.1, color=MPL_BLUE)
        if tot4 == 0 and tot8 == 0:
            ax.text(0.9, yi, "0", va="center", ha="left", fontsize=7.2, fontweight="bold", color=MPL_RED)

        if outcome == "MHC-II hit":
            badge_col = MPL_RED
            tag = f"★ Validated MHC-II vaccine hit — {note}"
            fw = "bold"
        elif outcome == "EBV-LCL hit":
            badge_col = MPL_ORANGE
            tag = f"Peptide-independent EBV-LCL (DMSO+; non-vaccine) — {note}"
            fw = "bold"
        else:
            badge_col = MPL_INK2
            tag = note
            fw = "normal"
        ax.text(59.5, yi, tag, va="center", ha="left", fontsize=6.95, color=badge_col, fontweight=fw)

    sep_f1_f2 = 0.5 * (float(y_f1[-1]) + float(y_f2[0]))
    sep_f2_f3 = 0.5 * (float(y_f2[-1]) + float(y_f3[0]))
    sep_f3_keep = 0.5 * (float(y_f3[-1]) + float(y_keep[0]))

    for sy, txt, col in [
        (sep_f1_f2, "Step 1 (above): removed by expanding multi-chain CTaa before lineage (6 TCRs)   |   Step 2 (below): QC on β-only (1 TCR)", MPL_TEAL),
        (sep_f2_f3, "Step 3 (below): removed by paired αβ CD4/CD8 majority voting excl. dual-β doublets (3 TCRs)", MPL_TEAL),
        (sep_f3_keep, "↓ Retained in CD8+ shortlist after all 3 filters (16 orig. TCRs: 0 minimal MHC-I vaccine hits, 2 peptide-independent EBV-LCL, 14 non-reactive)", MPL_NAVY),
    ]:
        ax.axhline(sy, color=col, lw=0.95, ls="--", alpha=0.65)
        ax.text(
            -40.5, sy + 0.08, txt, ha="left", va="bottom", fontsize=6.85, fontweight="bold", color=col,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.88, "pad": 0.8},
        )

    ax.axvline(0, color=MPL_INK, lw=0.9)
    ylabels = [f"{r[0]}  ({r[1]})" for r in TCR26_AUDIT]
    ax.set_yticks(y, ylabels, fontsize=7.6)
    for tick_lbl, row in zip(ax.get_yticklabels(), TCR26_AUDIT):
        if row[8] == "MHC-II hit":
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color(MPL_RED)
        elif row[8] == "EBV-LCL hit":
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color(MPL_ORANGE)

    ax.set_xlim(-42, 148)
    ax.set_ylim(-0.9, float(y_f1[0]) + 1.0)
    ax.set_xticks([-30, -20, -10, 0, 10, 20, 30, 40, 50])
    ax.set_xticklabels(["30", "20", "10", "0", "10", "20", "30", "40", "50"])
    ax.set_xlabel("← Droplet-QC-passing CD4+ cells (paired + β-only)    |    Droplet-QC-passing CD8+ cells (paired + β-only) →", fontsize=8.3)
    ax.set_title("Droplet-QC-passing (2–8% MT) scRNA-seq CD4+ vs. CD8+ support across all 26 Round 1 TCRs (paired + β-only)", fontsize=9.8, pad=26)
    ax.legend(frameon=False, fontsize=7.3, loc="upper left", bbox_to_anchor=(-0.01, 1.055), ncol=4, columnspacing=1.0, handlelength=1.2)
    ax.grid(axis="x", lw=0.45)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def make_fig_e2_cultures_and_logistic(out_svg: Path) -> None:
    """Figure E2: Per-culture CD4 vs CD8 expansion + revised Supp Fig 2A logistic selection plot."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [1.05, 1.15]}, constrained_layout=True)

    # --- Panel A: Per-culture single-well non-viral expanded clones (>=3 complete cells, >=99% excl) ---
    dom_path = SCRATCH_OUT / "h37_dominant_clones_all.csv"
    if dom_path.exists():
        dom = pd.read_csv(dom_path)
        cd4_c = dom[(dom["Tcell_type"] == "CD4+") & (~dom["is_viral"]) & (dom["cells_complete"] >= 3) & (dom["exclusivity"] >= 0.99)]
        cd8_c = dom[(dom["Tcell_type"] == "CD8+") & (~dom["is_viral"]) & (dom["cells_complete"] >= 3) & (dom["exclusivity"] >= 0.99)]
        cd4_counts = [int((cd4_c["Peptide_Number"] == r[0]).sum()) for r in PER_CULTURE]
        cd8_counts = [int((cd8_c["Peptide_Number"] == r[0]).sum()) for r in PER_CULTURE]
    else:
        cd4_counts = [r[6] for r in PER_CULTURE]
        cd8_counts = [r[7] for r in PER_CULTURE]

    labels = [r[1] for r in PER_CULTURE]
    y = np.arange(len(labels))[::-1]
    h = 0.36
    ax1.barh(y + h / 2, cd4_counts, height=h, color=MPL_AQUA, label=f"CD4+ exclusive clones (n={sum(cd4_counts)})")
    ax1.barh(y - h / 2, cd8_counts, height=h, color=MPL_BLUE, label=f"CD8+ exclusive clones (n={sum(cd8_counts)})")
    for yi, c4, c8 in zip(y, cd4_counts, cd8_counts):
        if c4 > 0:
            ax1.text(c4 + 0.4, yi + h / 2, str(c4), va="center", ha="left", fontsize=7.0, color=MPL_TEAL)
        if c8 > 0:
            ax1.text(c8 + 0.4, yi - h / 2, str(c8), va="center", ha="left", fontsize=7.0, color=MPL_BLUE)
    ax1.set_yticks(y, labels, fontsize=7.6)
    ax1.set_xlim(0, max(cd4_counts) + 5)
    ax1.set_xlabel("Single-culture exclusive clones (≥3 complete cells, ≥99%)", fontsize=8.2)
    ax1.set_title("A. Long-peptide IVS expanded 3.6× more CD4+ clones", fontsize=9.8, pad=6)
    ax1.legend(frameon=False, fontsize=7.6, loc="lower right")
    ax1.grid(axis="x", lw=0.5)
    ax1.set_axisbelow(True)
    ax1.tick_params(axis="y", length=0)
    ax1.spines["left"].set_visible(False)

    # --- Panel B: Revised Supp Fig 2A (CD8+ peak frequency vs single-culture exclusivity, all colors labeled + selected overlaid) ---
    if dom_path.exists():
        dom = pd.read_csv(dom_path)
        cd8_all = dom[dom["Tcell_type"] == "CD8+"].copy()
        cd8_all["freq_pct"] = cd8_all["freq"] * 100.0
        # Categories:
        # 1. Single-culture non-viral (grey/navy)
        # 2. Multi-culture bystander (<0.99, blue)
        # 3. Viral-matched in VDJdb/IEDB (green)
        cat_multi = cd8_all[(~cd8_all["is_viral"]) & (cd8_all["exclusivity"] < 0.99)]
        cat_vir = cd8_all[cd8_all["is_viral"]]
        cat_single = cd8_all[(~cd8_all["is_viral"]) & (cd8_all["exclusivity"] >= 0.99)]

        rng = np.random.default_rng(42)
        def jitter_y(arr):
            return np.clip(arr + rng.uniform(-0.014, 0.014, size=len(arr)), 0.0, 1.015)

        ax2.scatter(cat_single["freq_pct"], jitter_y(cat_single["exclusivity"].to_numpy()),
                    s=10, color="#c5ced4", alpha=0.45, lw=0, label=f"Single-culture non-viral (n={len(cat_single):,})", zorder=1)
        ax2.scatter(cat_multi["freq_pct"], jitter_y(cat_multi["exclusivity"].to_numpy()),
                    s=14, color=MPL_BLUE, alpha=0.55, lw=0, label=f"Multi-culture bystander <99% (n={len(cat_multi):,})", zorder=2)
        ax2.scatter(cat_vir["freq_pct"], jitter_y(cat_vir["exclusivity"].to_numpy()),
                    s=18, color=MPL_AQUA, alpha=0.80, edgecolor="white", lw=0.3, label=f"VDJdb/IEDB viral β match (n={len(cat_vir):,})", zorder=3)

        # Highlight the 1 non-patient-HLA viral-excluded clone above 0.333% (P14 ADGRF5, HLA-A*02:01 CMV)
        v_p14 = cat_vir[cat_vir["CTaa"] == "CALSELTGGGNKLTF_CASSPSDYGYTF"]
        if len(v_p14):
            ax2.scatter(v_p14["freq_pct"], [1.0], s=60, facecolors="none", edgecolors=MPL_TEAL, lw=1.6, zorder=5)
            ax2.annotate("1 non-patient-HLA\nCMV clone (0 TIL/R2)", (float(v_p14["freq_pct"].iloc[0]), 1.0),
                         xytext=(0.70, 0.72), textcoords="data", fontsize=6.9, color=MPL_TEAL,
                         arrowprops={"arrowstyle": "->", "color": MPL_TEAL, "lw": 0.9})

        # Overlay the selected TCRs present in complete CD8+ dom, split by outcome
        m26 = pd.read_csv(SCRATCH_OUT / "round1_26_master_table.csv")
        m26["CTaa"] = m26["CDR3ab"].str.replace("/", "_", regex=False)
        cd8_idx = cd8_all.set_index("CTaa")
        pts_mhc2_x, pts_mhc2_y = [], []
        pts_ebv_x, pts_ebv_y = [], []
        pts_neg_x, pts_neg_y = [], []
        for _, r in m26.iterrows():
            c = r["CTaa"]
            if c not in cd8_idx.index:
                continue
            fx = float(cd8_idx.loc[c, "freq_pct"])
            fy = float(cd8_idx.loc[c, "exclusivity"])
            if r["TCR_ID"] in {"TCR-9", "TCR-24", "TCR-25", "TCR-26"}:
                pts_mhc2_x.append(fx)
                pts_mhc2_y.append(fy)
            elif r["TCR_ID"] in {"TCR-4", "TCR-10"}:
                pts_ebv_x.append(fx)
                pts_ebv_y.append(fy)
            else:
                pts_neg_x.append(fx)
                pts_neg_y.append(fy)

        ax2.scatter(pts_neg_x, pts_neg_y, s=38, color=MPL_NAVY, marker="o", edgecolor="white", lw=0.7,
                    label=f"Selected, non-reactive (n={len(pts_neg_x)})", zorder=4)
        ax2.scatter(pts_ebv_x, pts_ebv_y, s=55, color=MPL_ORANGE, marker="D", edgecolor="white", lw=0.8,
                    label=f"Selected, EBV-LCL DMSO+ (n={len(pts_ebv_x)})", zorder=5)
        ax2.scatter(pts_mhc2_x, pts_mhc2_y, s=95, color=MPL_RED, marker="*", edgecolor="white", lw=0.6,
                    label="Selected, MHC-II hit (TCR-9/25*)", zorder=6)

        # Logistic cutoff line (0.333%) & 99% exclusivity line
        ax2.axvline(0.333, color=MPL_RED, lw=1.1, ls="--", alpha=0.8)
        ax2.axhline(0.99, color=MPL_NAVY, lw=0.9, ls=":", alpha=0.6)
        ax2.text(
            0.37,
            0.22,
            "0.333% logistic\nFDR cutoff",
            fontsize=7.0,
            color=MPL_RED,
            fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.5},
        )
        ax2.text(0.032, 0.945, "99% exclusivity floor", fontsize=6.8, color=MPL_NAVY)

        ax2.set_xscale("log")
        ax2.set_xlim(0.025, 8.0)
        ax2.set_ylim(0.05, 1.07)
        ax2.set_xlabel("Peak within-culture CD8+ clonotype frequency (%, log scale)", fontsize=8.2)
        ax2.set_ylabel("Single-culture exclusivity (f_max / Σf)", fontsize=8.2)
        ax2.set_title("B. Revised Supp Fig 2A: all clone classes & tested TCRs", fontsize=9.8, pad=6)
        ax2.legend(frameon=True, facecolor="white", edgecolor="#e0e5e8", fontsize=6.6, loc="lower left", ncol=1)
        ax2.grid(lw=0.45, alpha=0.7)
        ax2.set_axisbelow(True)

    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


# Exact verified per-culture QC summary across all 15 cultures (from all-cells.csv, n=91,493)
# (pep, label, n_cells, mt_med, mt_q25, mt_q75, fail_mt_pct, fail_tcr_pct, pass_all_pct, genes_med, umi_med)
PER_CULTURE_QC = [
    ("P1",  "P1 EPG5",      4693,  4.67, 3.64,  6.18, 15.2, 17.4, 70.3, 2295, 6413),
    ("P2",  "P2 KIF1C",     4345,  4.77, 3.76,  6.15, 14.5, 14.5, 73.8, 2520, 7001),
    ("P3",  "P3 KDM3B",     8123, 12.29, 9.97, 15.33, 91.2, 40.6,  6.1,  764, 1398),
    ("P4",  "P4 BTD",       2917,  4.86, 3.78,  6.31, 13.8, 16.7, 71.4, 2353, 6601),
    ("P5",  "P5 MYO15B",    7581,  4.26, 3.31,  5.59, 13.3, 21.0, 68.5, 1995, 5429),
    ("P6",  "P6 SLC25A12",  5691,  4.49, 3.48,  5.88, 14.4, 17.3, 71.3, 2173, 5968),
    ("P7",  "P7 TECPR1.C2", 7727,  4.18, 3.23,  5.59, 15.0, 17.2, 70.7, 2244, 6243),
    ("P8",  "P8 TECPR1.C1", 3253,  4.40, 3.39,  5.69, 14.3, 12.4, 75.8, 2616, 7410),
    ("P9",  "P9 MAP2",      5498,  4.61, 3.72,  5.79, 11.5, 14.2, 76.2, 3068, 9112),
    ("P10", "P10 DYNC1H1",  4157,  4.57, 3.48,  5.93, 16.3, 14.7, 72.0, 2893, 8434),
    ("P11", "P11 MYO9A",    3821,  4.48, 3.42,  5.98, 16.3, 15.2, 71.5, 2531, 7084),
    ("P12", "P12 NR2F2",   11636,  4.16, 3.27,  5.34, 11.5, 22.9, 68.6, 2250, 6412),
    ("P13", "P13 CUL9",     5192,  4.50, 3.30,  5.99, 20.0, 22.0, 62.8, 2489, 7190),
    ("P14", "P14 ADGRF5",   9252,  5.64, 4.15,  7.94, 26.0, 28.7, 53.5, 2234, 6165),
    ("P15", "P15 EXOC4",    7607,  9.61, 7.93, 11.59, 74.8, 52.1, 13.4, 1295, 2707),
]


def make_fig_e3_qc_metrics(out_svg: Path) -> None:
    """Figure E3: Per-culture H37004 QC metrics (MT%, detected genes, and filter failure breakdown)."""
    npz_path = SCRATCH_OUT / "h37_qc_arrays.npz"
    npz = np.load(npz_path) if npz_path.exists() else None

    fig, (ax1, ax2, ax3) = plt.subplots(
        1,
        3,
        figsize=(12.2, 4.7),
        gridspec_kw={"width_ratios": [1.18, 0.92, 1.15]},
        constrained_layout=True,
    )

    peps = [r[0] for r in PER_CULTURE_QC]
    labels = [r[1] for r in PER_CULTURE_QC]
    y = np.arange(len(peps))[::-1]
    stressed = {"P3", "P15"}

    # --- Panel A: Per-culture mitochondrial transcript % (violin + IQR + median) ---
    ax1.axvspan(2.0, 8.0, color="#e6f4f1", alpha=0.85, zorder=0, label="2–8% MT window")
    ax1.axvline(2.0, color=MPL_TEAL, lw=0.9, ls="--", alpha=0.85, zorder=1)
    ax1.axvline(8.0, color=MPL_RED, lw=1.1, ls="--", alpha=0.90, zorder=1)

    if npz is not None:
        mt_data = [np.clip(npz[f"mt_{p}"], 0.0, 25.0) for p in peps]
        vp = ax1.violinplot(mt_data, positions=y, orientation="horizontal", widths=0.72, showextrema=False)
        for body, p in zip(vp["bodies"], peps):
            col = MPL_RED if p in stressed else (MPL_ORANGE if p == "P14" else MPL_BLUE)
            body.set_facecolor(col)
            body.set_edgecolor("none")
            body.set_alpha(0.45 if p not in stressed else 0.58)

    pill = {"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.0}
    for yi, row in zip(y, PER_CULTURE_QC):
        p, _, _, med, q25, q75, fail_mt, _, _, _, _ = row
        col = MPL_RED if p in stressed else (MPL_ORANGE if p == "P14" else MPL_NAVY)
        ax1.plot([q25, q75], [yi, yi], color=col, lw=2.2, solid_capstyle="round", zorder=3)
        ax1.scatter([med], [yi], s=20, color=col, edgecolor="white", lw=0.5, zorder=4)
        if p in stressed:
            ax1.text(
                q75 + 0.55,
                yi,
                f"{med:.1f}%",
                va="center",
                ha="left",
                fontsize=7.2,
                fontweight="bold",
                color=MPL_RED,
                bbox=pill,
                zorder=5,
            )

    ax1.set_yticks(y, labels, fontsize=7.6)
    for tick_lbl, p in zip(ax1.get_yticklabels(), peps):
        if p in stressed:
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color(MPL_RED)
    ax1.set_xlim(0, 22.5)
    ax1.set_xlabel("Mitochondrial transcripts (% MT)", fontsize=8.2)
    ax1.set_title("A. Mitochondrial shift in P3 & P15", fontsize=9.6, pad=6)
    ax1.text(5.0, len(peps) - 0.15, "2–8% pass", ha="center", va="bottom", fontsize=6.9, color=MPL_TEAL, fontweight="bold")
    ax1.grid(axis="x", lw=0.45)
    ax1.set_axisbelow(True)
    ax1.tick_params(axis="y", length=0)
    ax1.spines["left"].set_visible(False)

    # --- Panel B: Per-culture detected genes (nFeature_RNA) ---
    ax2.axvline(250, color=MPL_NAVY, lw=0.9, ls=":", alpha=0.7)
    if npz is not None:
        g_data = [np.clip(npz[f"genes_{p}"], 0.0, 6000.0) for p in peps]
        vp2 = ax2.violinplot(g_data, positions=y, orientation="horizontal", widths=0.72, showextrema=False)
        for body, p in zip(vp2["bodies"], peps):
            col = MPL_RED if p in stressed else (MPL_ORANGE if p == "P14" else MPL_TEAL)
            body.set_facecolor(col)
            body.set_edgecolor("none")
            body.set_alpha(0.45 if p not in stressed else 0.58)
        for yi, p, arr in zip(y, peps, g_data):
            q25, med, q75 = np.percentile(arr, [25, 50, 75])
            col = MPL_RED if p in stressed else (MPL_ORANGE if p == "P14" else MPL_NAVY)
            ax2.plot([q25, q75], [yi, yi], color=col, lw=2.0, solid_capstyle="round", zorder=3)
            ax2.scatter([med], [yi], s=18, color=col, edgecolor="white", lw=0.5, zorder=4)
            if p in stressed:
                ax2.text(
                    q75 + 160,
                    yi,
                    f"{int(round(med)):,}",
                    va="center",
                    ha="left",
                    fontsize=7.1,
                    fontweight="bold",
                    color=MPL_RED,
                    bbox=pill,
                    zorder=5,
                )
    else:
        g_meds = [r[9] for r in PER_CULTURE_QC]
        cols_b = [MPL_RED if p in stressed else MPL_TEAL for p in peps]
        ax2.barh(y, g_meds, height=0.6, color=cols_b, alpha=0.8)

    ax2.set_yticks(y, [""] * len(peps))
    ax2.set_xlim(0, 5600)
    ax2.set_xlabel("Detected genes per droplet (nFeature)", fontsize=8.2)
    ax2.set_title("B. Library complexity drop", fontsize=9.6, pad=6)
    ax2.grid(axis="x", lw=0.45)
    ax2.set_axisbelow(True)
    ax2.tick_params(axis="y", length=0)
    ax2.spines["left"].set_visible(False)

    # --- Panel C: Per-filter failure rates vs overall retention ---
    h = 0.28
    fail_mt = np.array([r[6] for r in PER_CULTURE_QC])
    fail_tcr = np.array([r[7] for r in PER_CULTURE_QC])
    pass_all = np.array([r[8] for r in PER_CULTURE_QC])

    ax3.barh(y + h, fail_mt, height=h, color=MPL_RED, alpha=0.88, label="Fail 2–8% MT")
    ax3.barh(y, fail_tcr, height=h, color=MPL_ORANGE, alpha=0.85, label="Fail paired αβ TCR")
    ax3.barh(y - h, pass_all, height=h, color=MPL_AQUA, alpha=0.90, label="Retained (QC + paired)")

    for yi, p, fm, ft, pa in zip(y, peps, fail_mt, fail_tcr, pass_all):
        if p in stressed:
            ax3.text(fm + 1.2, yi + h, f"{fm:.1f}%", va="center", ha="left", fontsize=6.8, fontweight="bold", color=MPL_RED)
            ax3.text(ft + 1.2, yi, f"{ft:.1f}%", va="center", ha="left", fontsize=6.8, color=MPL_ORANGE)
            ax3.text(pa + 1.2, yi - h, f"{pa:.1f}%", va="center", ha="left", fontsize=6.8, fontweight="bold", color=MPL_TEAL)

    ax3.set_yticks(y, [""] * len(peps))
    ax3.set_xlim(0, 108)
    ax3.set_xlabel("Share of sequenced droplets (%)", fontsize=8.2)
    ax3.set_title("C. Per-filter attrition & retention", fontsize=9.6, pad=18)
    ax3.legend(
        frameon=False,
        fontsize=6.8,
        loc="upper left",
        bbox_to_anchor=(-0.02, 1.055),
        ncol=3,
        handlelength=1.2,
        columnspacing=0.9,
    )
    ax3.grid(axis="x", lw=0.45)
    ax3.set_axisbelow(True)
    ax3.tick_params(axis="y", length=0)
    ax3.spines["left"].set_visible(False)

    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def make_fig_e5_study_overview(out_svg: Path) -> None:
    """Figure E5: End-to-end Round 1 + Round 2 cause breakdown and reviewer question map."""
    from matplotlib.patches import FancyBboxPatch

    fig = plt.figure(figsize=(11.0, 7.65), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.18, 1.02], hspace=0.14)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1])

    # --- Panel A: Unified Round 1 (n=26) + Round 2 (n=10) outcome & cause map ---
    ax_top.set_xlim(0, 100)
    ax_top.set_ylim(0, 11.4)
    ax_top.axis("off")
    ax_top.set_title(
        "A. End-to-end H37004 discovery map: Round 1 (n = 26) & Round 2 (n = 10) root-cause and outcome breakdown",
        fontsize=10.0,
        pad=4,
    )

    # Left origin box: Patient H37004 vaccine peptides
    origin = FancyBboxPatch(
        (0.4, 2.0), 14.2, 7.8, boxstyle="round,pad=0.25,rounding_size=0.55",
        facecolor="#eef4f6", edgecolor=MPL_NAVY, lw=1.3,
    )
    ax_top.add_patch(origin)
    ax_top.text(7.5, 9.0, "Patient H37004", ha="center", va="top", fontsize=8.3, fontweight="bold", color=MPL_NAVY)
    ax_top.text(
        7.5, 7.75,
        "15 personalized\nneoantigen\nlong peptides\n(SNVs + frameshifts)\n\nPost-vaccine\nELISpot #1–#3:\n• P9 MAP2 (481)\n• P10 DYNC1H1 (196)\n• P15 EXOC4 (177)",
        ha="center", va="top", fontsize=6.65, color=MPL_INK2, linespacing=1.28,
    )

    # Connector arrows to Round 1 and Round 2 tracks
    ax_top.annotate("", xy=(18.0, 8.1), xytext=(14.9, 7.4), arrowprops={"arrowstyle": "-|>", "color": MPL_NAVY, "lw": 1.35})
    ax_top.annotate("", xy=(18.0, 3.1), xytext=(14.9, 3.8), arrowprops={"arrowstyle": "-|>", "color": MPL_BLUE, "lw": 1.35})

    # --- Round 1 track (n = 26) ---
    ax_top.text(
        18.2, 10.65,
        "Round 1 — Whole PBMC + 15 individual long peptides (91,493 droplets → 26 tested TCRs; 0 MHC-I hits, 4 MHC-II SNV hits)",
        ha="left", va="center", fontsize=7.9, fontweight="bold", color=MPL_NAVY,
    )

    r1_segs = [
        (4, MPL_AQUA,  "4 MHC-II SNV hits\nTCR-9,24,25,26",         "below", 0.0),
        (5, MPL_RED,   "5 Pre-exp. CD4+ override\nTCR-1,7,8,13,14", "above", 0.0),
        (6, MPL_ORANGE,"6 P3/P15 dying β-only\nTCR-3,16–19,21",     "below", 0.0),
        (3, "#e39b2d", "3 P15 tiny-denom.\nTCR-20,22,23",           "above", -1.2),
        (2, "#8b6cb8", "2 Dual-α dup.\nTCR-5,6",                    "below", -1.6),
        (2, "#6c7f8c", "2 ELISpot neg/low\nTCR-12,15",              "above", 0.0),
        (2, "#357ca5", "2 EBV-LCL DMSO+\nTCR-4,10",                 "below", 0.6),
        (2, "#a7b4bc", "2 CD8+ bystanders\nTCR-2,11",               "above", 1.5),
    ]
    x0, total_w = 18.2, 81.2
    bar_y, bar_h = 7.45, 1.35
    cur_x = x0
    for cnt, col, lbl, pos, x_nudge in r1_segs:
        w = total_w * (cnt / 26.0)
        rect = FancyBboxPatch(
            (cur_x + 0.12, bar_y), w - 0.24, bar_h,
            boxstyle="round,pad=0.0,rounding_size=0.18",
            facecolor=col, edgecolor="white", lw=0.8,
        )
        ax_top.add_patch(rect)
        cx = cur_x + w / 2.0
        txt_col = "white" if col != "#a7b4bc" else MPL_INK
        ax_top.text(cx, bar_y + bar_h / 2.0, str(cnt), ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_col)

        tx = min(99.3, max(18.5, cx + x_nudge))
        ha = "right" if tx >= 97.5 else ("left" if tx <= 19.0 else "center")
        if pos == "above":
            ax_top.plot([cx, tx], [bar_y + bar_h + 0.06, bar_y + bar_h + 0.42], color=col, lw=0.85)
            ax_top.text(tx, bar_y + bar_h + 0.48, lbl, ha=ha, va="bottom", fontsize=6.45,
                        fontweight="bold" if cnt in (4, 5, 6) else "normal", color=MPL_INK, linespacing=1.18)
        else:
            ax_top.plot([cx, tx], [bar_y - 0.06, bar_y - 0.42], color=col, lw=0.85)
            ax_top.text(tx, bar_y - 0.48, lbl, ha=ha, va="top", fontsize=6.45,
                        fontweight="bold" if cnt in (4, 5, 6) else "normal",
                        color=MPL_TEAL if cnt == 4 else MPL_INK, linespacing=1.18)
        cur_x += w

    ax_top.text(
        18.2, 5.55,
        "16/22 non-vaccine picks were preventable QC/lineage/dual-α artifacts · All 4 hits were MHC-II SNVs (DYNC1H1, EXOC4; 1 of 20 neg. did not express)",
        ha="left", va="center", fontsize=6.85, style="italic", color=MPL_INK2,
    )

    # --- Round 2 track (n = 10) ---
    ax_top.text(
        18.2, 4.45,
        "Round 2 — Isolated CD8+ + autologous DCs (9 picks) & PBMC + α-MHC-II (1 pick) · 3×5 peptide pools → 10 tested TCRs",
        ha="left", va="center", fontsize=7.9, fontweight="bold", color=MPL_BLUE,
    )

    r2_segs = [
        (2, MPL_BLUE,  "2 MAP2 frameshift MHC-I hits\nTCR-32 & 34 · GRVVPFTKA\nHLA-B*27:05 · 0 cells in R1", "white"),
        (4, "#7e95a3", "4 R1-overlapping non-reactive\nTCR-27, 31, 33 (multi-well in R1)\n+ 1 clone at 0.01% in R1", "white"),
        (4, "#c9d4db", "4 R2-only non-reactive bystanders\n3 from isolated CD8+ + DC pools\n+ 1 from PBMC + α-MHC-II blockade", MPL_INK),
    ]
    bar2_y, bar2_h = 2.05, 1.85
    cur_x = x0
    for cnt, col, lbl, txt_col in r2_segs:
        w = total_w * (cnt / 10.0)
        rect = FancyBboxPatch(
            (cur_x + 0.14, bar2_y), w - 0.28, bar2_h,
            boxstyle="round,pad=0.0,rounding_size=0.25",
            facecolor=col, edgecolor="white", lw=0.9,
        )
        ax_top.add_patch(rect)
        cx = cur_x + w / 2.0
        ax_top.text(
            cx, bar2_y + bar2_h / 2.0, lbl, ha="center", va="center",
            fontsize=6.55 if cnt == 2 else 6.8,
            fontweight="bold" if cnt == 2 else "normal",
            color=txt_col, linespacing=1.24,
        )
        cur_x += w

    ax_top.text(
        18.2, 1.25,
        "CD8+ + autologous DCs unlocked the 2 MAP2 frameshift MHC-I hits (2/10 = 20% by clone size alone; ranked #1–#2 by gene signatures → Fig. E7)",
        ha="left", va="center", fontsize=6.85, style="italic", color=MPL_NAVY,
    )

    # --- Panel B: Reviewer Question -> Quantitative Resolution Grid ---
    ax_bot.set_xlim(0, 100)
    ax_bot.set_ylim(0, 10.0)
    ax_bot.axis("off")
    ax_bot.set_title(
        "B. How each peer-review question maps onto the H37004 data and computational audit",
        fontsize=10.0,
        pad=4,
    )

    cards = [
        ("R1 Major 3c", "Why did 4 MHC-II TCRs enter a CD8+ pipeline?",
         "TCR-9 (multi-chain doublet override), TCR-24 (unfiltered >8% MT β-only),\nTCR-26 (doublet + dying β-only), TCR-25 (Confident-only 2v2 tie in P15).\nAll 4 exit CD8+ under corrected lineage/QC filters (Figs E1–E2).",
         MPL_RED, "#fdf5f3"),
        ("R1 Pipeline #1", "Per-culture QC, clonotypes & CD4/CD8 clarity?",
         "91,493 droplets → 53,391 QC+paired; 13 healthy wells (4.2–5.6% MT)\nvs. stressed P3 (93.9% excl.) & P15 (86.6% excl.). Within QC+paired cells,\n96.7% separate cleanly into CD8+ vs. CD4+ (Fig E3 & Table).",
         MPL_TEAL, "#f4f8f9"),
        ("R1 Major 3b & P4", "Parallel CD4+ expansion & Supp Fig 2A legend?",
         "Long-peptide whole-PBMC IVS expanded 3.6× more CD4+ clones (197 vs. 54\nsingle-culture clones ≥3 cells), explaining why ELISpot tracked CD4+.\nRevised Supp Fig 2A labels all classes & tested TCR outcomes (Fig E4).",
         MPL_AQUA, "#f2faf7"),
        ("R1 Pipeline #2–3", "HLA-agnostic viral exclusion & no seq'd DMSO?",
         "Only 1 non-patient-HLA clone (HLA-A*02:01 CMV in P14) was excluded\nabove the 0.333% cutoff (0 cells in follow-up). The other 14 heterologous\npeptide wells served as internal controls (≥99% exclusivity; §4–§5).",
         MPL_NAVY, "#f4f6f8"),
        ("R1 Major 1–2 / R2", "Why 0 MHC-I hits in R1 vs. 2 frameshift hits in R2?",
         "Whole-PBMC long-peptide IVS never expanded MAP2 clones TCR-32/34\n(0 droplets across 91,493 R1 cells). Switching to isolated CD8+ + DCs\nprovided the cross-presentation required to recover both hits (Fig E5, E6A).",
         MPL_BLUE, "#f2f7fc"),
        ("Precision / Signatures", "Can transcriptional signatures outperform clone size?",
         "Yes: AIM (4-1BB/OX40) + FOXP3 < 50% lifts R1 AUROC to 0.844 (drops 6\nnon-hits incl. Tregs TCR-7/8). In R2 CD8+DC, NeoTCR8/MANAscore/\nexhaustion-activation rank TCR-32 & TCR-34 #1–#2 (1.00 vs. 0.44; Fig E7).",
         MPL_ORANGE, "#fdf7f2"),
    ]
    cw, ch = 48.4, 2.85
    xs = [0.4, 51.2]
    ys = [6.75, 3.55, 0.35]
    for i, (badge, q, ans, col, bg) in enumerate(cards):
        cx0 = xs[i % 2]
        cy0 = ys[i // 2]
        card = FancyBboxPatch(
            (cx0, cy0), cw, ch, boxstyle="round,pad=0.18,rounding_size=0.4",
            facecolor=bg, edgecolor=col, lw=1.0,
        )
        ax_bot.add_patch(card)
        pill = FancyBboxPatch(
            (cx0 + 0.55, cy0 + ch - 0.82), 12.2, 0.58,
            boxstyle="round,pad=0.06,rounding_size=0.22",
            facecolor=col, edgecolor="none",
        )
        ax_bot.add_patch(pill)
        ax_bot.text(cx0 + 6.65, cy0 + ch - 0.53, badge, ha="center", va="center", fontsize=6.6, fontweight="bold", color="white")
        ax_bot.text(cx0 + 13.5, cy0 + ch - 0.53, q, ha="left", va="center", fontsize=7.25, fontweight="bold", color=MPL_NAVY)
        ax_bot.text(cx0 + 0.75, cy0 + ch - 1.05, ans, ha="left", va="top", fontsize=6.55, color=MPL_INK2, linespacing=1.28)

    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def make_fig_e6_signature_benchmark(out_svg: Path) -> None:
    """Figure E6: Retrospective transcriptional signature & Treg-filter benchmark across Round 1 and Round 2."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.0, 4.75), gridspec_kw={"width_ratios": [1.22, 1.0]}, constrained_layout=True
    )

    # --- Panel A: Round 1 (n=26: 4 MHC-II SNV hits vs 22 non-hits; FOXP3 < 50% -> n=20) ---
    r1_rows = [
        ("log(CD4) − log(CD8) ratio",       0.830, 0.859),
        ("AIM (TNFRSF9 + TNFRSF4)",         0.750, 0.844),
        ("Effector − Naive contrast",       0.716, 0.656),
        ("NeoTCR4 (Lowery et al.)",         0.693, 0.734),
        ("Clone size (within-culture)",     0.682, 0.695),
        ("NeoTCR8 (Lowery et al.)",         0.470, None),
        ("4-1BB + Ki67 (acute activation)", 0.449, 0.539),
        ("Seq. rarity + activation",        0.449, 0.445),
        ("MANAscore (Caushi et al.)",       0.340, None),
    ]
    y1 = np.arange(len(r1_rows))[::-1]
    ax1.axvline(0.50, color=MPL_NEUTRAL, lw=1.0, ls="--", zorder=1)
    for idx, (lbl, a_all, a_treg) in enumerate(r1_rows):
        yi = y1[idx]
        if a_treg is not None:
            col_line = MPL_TEAL if a_treg >= a_all else "#b08a6d"
            ax1.plot([a_all, a_treg], [yi, yi], color=col_line, lw=2.2, zorder=2)
            ax1.scatter(a_all, yi, s=44, facecolor="white", edgecolor=MPL_NAVY, lw=1.35, zorder=3,
                        label="All 26 tested TCRs" if idx == 0 else None)
            ax1.scatter(a_treg, yi, s=54, color=MPL_TEAL if a_treg >= 0.80 else MPL_BLUE, zorder=4,
                        label="After FOXP3 < 50% Treg filter (n = 20)" if idx == 0 else None)
            if abs(a_treg - a_all) < 0.01:
                ax1.text(max(a_all, a_treg) + 0.018, yi, f"{a_all:.2f}", ha="left", va="center", fontsize=7.0, color=MPL_INK2)
            elif a_treg >= a_all:
                ax1.text(a_all - 0.018, yi, f"{a_all:.2f}", ha="right", va="center", fontsize=7.0, color=MPL_INK2)
                delta = f" (+{a_treg - a_all:.2f})" if lbl.startswith("AIM") else ""
                ax1.text(a_treg + 0.018, yi, f"{a_treg:.2f}{delta}", ha="left", va="center", fontsize=7.3,
                         fontweight="bold" if a_treg >= 0.80 else "normal",
                         color=MPL_TEAL if a_treg >= 0.80 else MPL_NAVY)
            else:
                ax1.text(a_treg - 0.018, yi, f"{a_treg:.2f}", ha="right", va="center", fontsize=7.0, color=MPL_INK2)
                ax1.text(a_all + 0.018, yi, f"{a_all:.2f}", ha="left", va="center", fontsize=7.0, color=MPL_INK2)
        else:
            ax1.scatter(a_all, yi, s=44, facecolor="white", edgecolor=MPL_ORANGE, lw=1.35, zorder=3)
            ax1.text(a_all + 0.018, yi, f"{a_all:.2f}", ha="left", va="center", fontsize=7.0, color=MPL_ORANGE)

    ax1.set_yticks(y1, [r[0] for r in r1_rows], fontsize=7.7)
    ax1.set_xlim(0.24, 1.07)
    ax1.set_ylim(-0.7, len(r1_rows) - 0.3)
    ax1.set_xlabel("AUROC (4 MHC-II SNV hits vs. 22 non-hits)", fontsize=8.3)
    ax1.set_title("A. Round 1 whole-PBMC cultures (n = 26)", fontsize=9.8, pad=22)
    ax1.legend(frameon=False, fontsize=7.3, loc="upper left", bbox_to_anchor=(-0.02, 1.06), ncol=2, columnspacing=0.9)
    ax1.grid(axis="x", lw=0.45)
    ax1.set_axisbelow(True)
    ax1.tick_params(axis="y", length=0)
    ax1.spines["left"].set_visible(False)
    ax1.text(
        0.60, 0.15,
        "FOXP3 < 50% trims 6/22 non-hits\n(incl. Tregs TCR-7 & TCR-8) with\n0 hits lost (AIM p = 0.042).\nChronic CD8 TIL panels sit ≤ 0.50.",
        fontsize=6.7, color=MPL_INK2, va="bottom", ha="left", linespacing=1.28,
        bbox={"facecolor": "#f7f9fa", "edgecolor": "#d8e2e5", "pad": 4.0},
    )

    # --- Panel B: Round 2 isolated CD8+ + autologous DC cultures (n=10: 2 MAP2 hits vs 8 non-hits) ---
    r2_rows = [
        ("Exhaustion / activation\n(CXCL13/CD39/PD1/4-1BB)", 1.00, MPL_TEAL,   "1.00  (#1–#2)"),
        ("NeoTCR8\n(Lowery et al.)",                          1.00, MPL_TEAL,   "1.00  (#1–#2)"),
        ("MANAscore\n(Caushi et al.)",                        1.00, MPL_TEAL,   "1.00  (#1–#2)"),
        ("Seq. rarity + activation\n− naive composite",       0.97, MPL_BLUE,   "0.97"),
        ("Clone size alone\n(original Round 2 rule)",         0.44, MPL_ORANGE, "0.44  (2/10 prec.)"),
    ]
    y2 = np.arange(len(r2_rows))[::-1]
    ax2.axvline(0.50, color=MPL_NEUTRAL, lw=1.0, ls="--", zorder=1)
    for idx, (lbl, val, col, vtxt) in enumerate(r2_rows):
        yi = y2[idx]
        ax2.barh(yi, val, height=0.52, color=col, alpha=0.9, zorder=2)
        ax2.text(
            val + 0.02, yi, vtxt, va="center", ha="left", fontsize=7.5,
            fontweight="bold" if val >= 0.95 or val < 0.50 else "normal",
            color=col,
        )

    ax2.set_yticks(y2, [r[0] for r in r2_rows], fontsize=7.7)
    ax2.set_xlim(0.0, 1.34)
    ax2.set_ylim(-1.35, len(r2_rows) - 0.3)
    ax2.set_xlabel("AUROC (2 MAP2 frameshift MHC-I hits vs. 8 non-hits)", fontsize=8.3)
    ax2.set_title("B. Round 2 isolated CD8+ + DC cultures (n = 10)", fontsize=9.8, pad=22)
    ax2.grid(axis="x", lw=0.45)
    ax2.set_axisbelow(True)
    ax2.tick_params(axis="y", length=0)
    ax2.spines["left"].set_visible(False)
    ax2.text(
        0.02, -1.20,
        "Small-sample note: n = 2 hits (TCR-32 & TCR-34) vs. 8 non-hits in one patient.\n"
        "CD8+ + DC enabled expansion; gene programs cleanly separated hits from bystanders.",
        fontsize=6.65, color=MPL_INK2, va="bottom", ha="left", linespacing=1.28,
        bbox={"facecolor": "#f7f9fa", "edgecolor": "#d8e2e5", "pad": 4.0},
    )

    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def make_fig_e7_round2_comparison(out_svg: Path) -> None:
    """Figure E7: Round 2 (TCR-27..36) CD4/CD8 count audit + Round 1 vs Round 2 marker comparison."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.4, 5.25), gridspec_kw={"width_ratios": [1.32, 1.0]}, constrained_layout=True
    )

    # Verified Round 2 rows from Supplemental Table 1 + v8__merged-tcrs.csv
    # (tcr_id, pool, cd4_tot, dc_cd8, pbmc_cd8, blcl_cd8, r1_tot, is_hit, note)
    r2_rows = [
        ("TCR-32", "Pool 2", 0,    1, 0, 475, 0, True,  "★ MAP2 MHC-I hit — 1 DC + 475 BLCL (0 in R1)"),
        ("TCR-34", "Pool 2", 0,   36, 0,   4, 0, True,  "★ MAP2 MHC-I hit — 36 DC + 4 BLCL (0 in R1)"),
        ("TCR-27", "Pool 3", 1, 1311, 0,   2, 8, False, "1,311 DC + 2 BLCL (8 in R1 multi-well; 1 CD4+)"),
        ("TCR-28", "Pool 3", 0,    1, 0, 183, 1, False, "1 DC + 183 BLCL (1 in R1: 0.01%)"),
        ("TCR-33", "Pool 2", 0,    0, 1, 159, 6, False, "1 PBMC+αMHCII + 159 BLCL (6 in R1 multi-well)"),
        ("TCR-31", "Pool 3", 0,    1, 0,  98, 3, False, "1 DC + 98 BLCL (3 in R1 multi-well)"),
        ("TCR-29", "Pool 3", 0,    1, 0,  96, 0, False, "1 DC + 96 BLCL (0 in R1)"),
        ("TCR-30", "Pool 3", 0,   53, 0,   0, 0, False, "53 DC (0 in R1)"),
        ("TCR-36", "Pool 1", 0,   46, 0,   0, 0, False, "46 DC (0 in R1)"),
        ("TCR-35", "Pool 2", 0,   31, 0,   0, 0, False, "31 DC (0 in R1)"),
    ]

    # --- Panel A: Round 2 CD4+ vs CD8+ counts (log10(n+1) diverging mirror of Figure E2) ---
    y = np.arange(len(r2_rows))[::-1].astype(float)
    for idx, (tid, pool, c4, dc8, pb8, bl8, _r1, hit, note) in enumerate(r2_rows):
        yi = y[idx]
        if hit:
            ax1.axhspan(yi - 0.44, yi + 0.44, color="#eaf3fc", zorder=0)
        tot_cd8 = dc8 + pb8 + bl8
        unc_cd8 = dc8 + pb8
        w_tot = np.log10(tot_cd8 + 1.0)
        w_unc = w_tot * (unc_cd8 / tot_cd8) if tot_cd8 > 0 else 0.0
        w_bl = w_tot - w_unc
        if c4 > 0:
            w4 = np.log10(c4 + 1.0)
            ax1.barh(yi, -w4, height=0.62, color=MPL_AQUA, zorder=2, label="CD4+ cells" if idx == 2 else None)
            ax1.text(-w4 - 0.08, yi, str(c4), va="center", ha="right", fontsize=6.9, color=MPL_TEAL)
        if w_unc > 0:
            ax1.barh(yi, w_unc, height=0.62, color=MPL_NAVY, zorder=2,
                     label="UNC CD8+DC / PBMC+αMHC-II CD8+" if idx == 1 else None)
        if w_bl > 0:
            ax1.barh(yi, w_bl, left=w_unc, height=0.62, color="#6aa4de", zorder=2,
                     label="Parallel BLCL pool CD8+" if idx == 0 else None)
        ax1.text(w_tot + 0.09, yi, f"{tot_cd8:,}", va="center", ha="left", fontsize=7.0,
                 fontweight="bold" if hit else "normal", color=MPL_BLUE if hit else MPL_NAVY)
        ax1.text(4.10, yi, note, va="center", ha="left", fontsize=6.6,
                 fontweight="bold" if hit else "normal", color=MPL_BLUE if hit else MPL_INK2)

    ax1.axvline(0, color=MPL_INK, lw=0.9)
    ax1.set_yticks(y, [f"{r[0]} ({r[1]})" for r in r2_rows], fontsize=7.5)
    for tl, r in zip(ax1.get_yticklabels(), r2_rows):
        if r[7]:
            tl.set_fontweight("bold")
            tl.set_color(MPL_BLUE)
    ax1.set_xlim(-0.85, 9.45)
    ax1.set_ylim(-0.85, len(r2_rows) - 0.25)
    tick_vals = [0, 10, 100, 1000]
    ax1.set_xticks([-np.log10(2), 0] + [np.log10(v + 1) for v in tick_vals[1:]])
    ax1.set_xticklabels(["1", "0", "10", "100", "1,000"], fontsize=7.3)
    ax1.set_xlabel("← CD4+ cells   |   CD8+ cells (log scale) →", fontsize=8.1)
    ax1.set_title("A. Round 2 (TCR-27–36): 10/10 pure CD8+ lineage & origin", fontsize=9.6, pad=30)
    ax1.legend(frameon=False, fontsize=6.8, loc="upper left", bbox_to_anchor=(-0.02, 1.09), ncol=2, columnspacing=0.8)
    ax1.grid(axis="x", lw=0.45)
    ax1.set_axisbelow(True)
    ax1.tick_params(axis="y", length=0)
    ax1.spines["left"].set_visible(False)

    # --- Panel B: Mean GEX marker heatmap across Round 2 clones vs Round 1 groups ---
    # Markers from v8__merged-tcrs.csv (primary expanded pool for each Round 2 clone; Round 1 medians/means)
    # Columns: CD8, CD4, PDCD1, GZMB, PRF1, IFNG
    hm_rows = [
        # Round 2 clones (primary expanded pool: UNC DC for DC-expanded, PFO BLCL for BLCL-expanded)
        ("TCR-32 ★ (R2 BLCL)",  6.49, 0.00, 0.04, 1.99, 3.61, 0.12),
        ("TCR-34 ★ (R2 DC)",   15.51, 0.54, 1.89, 1.76, 4.95, 0.43),
        ("TCR-27 (R2 DC)",     14.76, 0.04, 0.28, 0.20, 4.38, 0.55),
        ("TCR-28 (R2 BLCL)",    6.59, 0.01, 0.07, 9.29, 2.82, 0.34),
        ("TCR-33 (R2 BLCL)",    4.31, 0.00, 0.01, 3.28, 2.16, 0.15),
        ("TCR-31 (R2 BLCL)",    5.66, 0.00, 0.14, 7.54, 3.44, 0.00),
        ("TCR-29 (R2 BLCL)",    3.70, 0.00, 0.04, 0.33, 0.74, 0.03),
        ("TCR-30 (R2 DC)",     19.92, 0.00, 0.06, 0.42, 1.58, 0.21),
        ("TCR-36 (R2 DC)",     14.54, 0.00, 0.04, 0.39, 2.28, 0.00),
        ("TCR-35 (R2 DC)",     11.95, 0.00, 0.23, 1.00, 4.13, 0.00),
        # Round 1 group summaries (exact medians across clones in each Round 1 outcome/cause group)
        ("R1 MHC-II hits (4)",    0.49, 1.33, 0.43, 0.99, 0.31, 0.05),
        ("R1 CD4+ overrides (5)", 0.35, 2.67, 0.14, 0.53, 0.82, 0.02),
        ("R1 EBV-LCL CD8+ (2)",   7.51, 0.15, 0.09, 3.03, 2.43, 0.00),
        ("R1 Neg. CD8+ (14)",     3.74, 0.00, 0.00, 0.30, 0.96, 0.00),
    ]
    raw_mat = np.array([r[1:] for r in hm_rows], dtype=float)
    # Column-normalized log1p intensity for visual color scaling, printing exact raw mean UMIs
    log_mat = np.log1p(raw_mat)
    col_max = np.maximum(log_mat.max(axis=0, keepdims=True), 1e-6)
    norm_mat = log_mat / col_max

    # Use the warm sequential upper half of Figure 10's RdBu_r colormap (neutral cream at 0 -> crimson at peak)
    from matplotlib.colors import ListedColormap

    rdbu_warm = ListedColormap(plt.get_cmap("RdBu_r")(np.linspace(0.50, 0.96, 256)))
    ax2.imshow(norm_mat, cmap=rdbu_warm, vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(raw_mat.shape[0]):
        for j in range(raw_mat.shape[1]):
            v = raw_mat[i, j]
            nv = norm_mat[i, j]
            txt_col = "white" if nv >= 0.56 else MPL_INK
            fw = "bold" if (i in (0, 1, 10) and nv >= 0.42) else "normal"
            ax2.text(j, i, f"{v:.2f}" if v < 10 else f"{v:.1f}", ha="center", va="center",
                     fontsize=6.6, color=txt_col, fontweight=fw)

    # Crisp Figure-10-style white cell borders + dashed separator between Round 2 and Round 1
    ax2.set_xticks(np.arange(-0.5, 6, 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, len(hm_rows), 1), minor=True)
    ax2.grid(which="minor", color=SURFACE, lw=1.2)
    ax2.tick_params(which="minor", bottom=False, left=False)
    ax2.axhline(9.5, color=SURFACE, lw=3.2, zorder=3)
    ax2.axhline(9.5, color=MPL_NAVY, lw=1.0, ls="--", zorder=4)

    ax2.set_xticks(range(6), ["CD8", "CD4", "PDCD1", "GZMB", "PRF1", "IFNG"], fontsize=7.5, fontweight="bold")
    ax2.set_yticks(range(len(hm_rows)), [r[0] for r in hm_rows], fontsize=7.0)
    for i, tl in enumerate(ax2.get_yticklabels()):
        if i in (0, 1):
            tl.set_fontweight("bold")
            tl.set_color(MPL_BLUE)
        elif i == 10:
            tl.set_fontweight("bold")
            tl.set_color(MPL_RED)
    ax2.set_title("B. Mean UMI markers: Round 2 vs. Round 1 groups", fontsize=9.6, pad=30)
    ax2.set_xlabel("Mean UMI / cell (shaded by column-scaled log1p)", fontsize=7.8)
    ax2.tick_params(length=0)
    for sp in ax2.spines.values():
        sp.set_visible(False)

    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    e1 = FIG_DIR / "appendix_e1_filtering_flow.svg"
    e2 = FIG_DIR / "appendix_e2_tcr26_cd4_cd8.svg"
    e3 = FIG_DIR / "appendix_e3_h37_qc_metrics.svg"
    e4 = FIG_DIR / "appendix_e4_per_culture_cd4_cd8.svg"
    e5 = FIG_DIR / "appendix_e5_study_overview_and_causes.svg"
    e6 = FIG_DIR / "appendix_e6_signature_benchmark.svg"
    e7 = FIG_DIR / "appendix_e7_round2_comparison.svg"
    make_fig_e1_filtering_flow(e1)
    make_fig_e2_tcr26_lineage(e2)
    make_fig_e3_qc_metrics(e3)
    make_fig_e2_cultures_and_logistic(e4)
    make_fig_e5_study_overview(e5)
    make_fig_e6_signature_benchmark(e6)
    make_fig_e7_round2_comparison(e7)
    print(f"Wrote {e1}, {e2}, {e3}, {e4}, {e5}, {e6}, and {e7}")


if __name__ == "__main__":
    main()
