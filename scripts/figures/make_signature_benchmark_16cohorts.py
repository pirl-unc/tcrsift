#!/usr/bin/env python3
"""Render the 16-cohort x 21-signature AUROC benchmark heatmap SVG.

Reads live benchmark outputs from:
  - benchmarks/prism_evaluation/results/all_cohorts_signature_prism_auroc.csv
  - benchmarks/prism_evaluation/results/trm_and_blood_cohorts_auroc.csv

Writes:
  - docs/assets/figures/signature_benchmark_16cohorts.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = ROOT / "benchmarks" / "prism_evaluation" / "results"
OUT_SVG = ROOT / "docs" / "assets" / "figures" / "signature_benchmark_16cohorts.svg"

MPL_NAVY = "#161616"
MPL_TEAL = "#2a827a"
MPL_INK = "#161616"
MPL_INK2 = "#4a4f55"
SURFACE = "#ffffff"

# Antigen class per column (matching Figure 1 & ColorBrewer/NPG palette)
ANTIGEN_PALETTE: dict[str, tuple[str, str]] = {
    "tumor":    ("#c84b31", "Tumor / neoantigen"),
    "oncovir":  ("#d17a22", "Oncovirus tumor antigen"),
    "self":     ("#756bb1", "Autoimmune / aberrant self"),
    "pathogen": ("#2b5c8f", "Vaccine / pathogen"),
    "state":    ("#6b7785", "Tissue / lineage state"),
}

COHORT_SPECS: list[tuple[str, str, str, str]] = [
    # (csv_key, x_tick_label, antigen_class_key, short_ribbon_code)
    # 0..3: Chronic solid-tumor TILs (antigen-validated)
    ("Meng PDAC",                "Meng\nPDAC TIL\nReact. vs Neg",       "tumor",    "Tumor"),
    ("Chiffelle Melanoma",       "Chiffelle\nMelanoma\nReact. vs Neg",   "tumor",    "Tumor"),
    ("Caushi Lung",              "Caushi\nNSCLC TIL\nMANA vs Vir",       "tumor",    "NeoAg"),
    ("Veatch CD4 TIL",           "Veatch\nMel. CD4\nNeo vs Unl",         "tumor",    "NeoAg"),
    # 4..7: Chronic non-tumor tissue / TRM & autoimmunity
    ("Boland Colon TRM/Blood",   "Boland\nColon TRM\nvs. Blood",         "state",    "TRM"),
    ("Boland UC vs Healthy TRM", "Boland\nUlc. Colitis\nvs. Healthy",    "self",     "Colitis"),
    ("Caushi Normal/LN",         "Caushi\nNorm./LN\nMANA vs Vir",        "tumor",    "NeoAg"),
    ("Kasmani Islet/Spl.",       "Kasmani\nMouse Islet\nvs. Spleen",     "self",     "Self"),
    # 8..11: Active blood (cancer blood, vaccine recall, acute infection) & 16h stim
    ("Pulliam MCC Blood",        "Pulliam\nMCC Blood\nMCPyV vs Vir",     "oncovir",  "Oncovirus"),
    ("Minervina Vax Recall",     "Minervina\nVax Recall\nvs. Conval.",   "pathogen", "Vaccine"),
    ("Ramaswamy MIS-C Blood",    "Ramaswamy\nAcute MIS-C\nvs. Healthy",  "pathogen", "Viral"),
    ("Fischer 16h Stim",         "Fischer\n16h Spike\nvs. Unstim",       "pathogen", "Viral"),
    # 12: Steady-state healthy resting blood (memory vs. naive baseline)
    ("10x Blood Mem/MART1*",     "10x Blood\nViral Mem.\nvs. MART-1",    "pathogen", "Viral"),
    # 13..14: Oncovirus TILs (PD-1+ pre-sorted / unlabeled TIL background)
    ("Eberhardt HPV+ HN",        "Eberhardt\nHPV+ PD-1+\nTet+ vs Unl",   "oncovir",  "Oncovirus"),
    ("Pulliam MCC",              "Pulliam\nMCC TIL\nMCPyV vs Unl",       "oncovir",  "Oncovirus"),
    # 15: Intratumoral Treg (Treg vs. CD4 effector; flipped so red = fires on Treg)
    ("Oh CD4 vs Treg",           "Oh Bladder\nCD4 TIL\nTreg vs. Eff.",   "state",    "Treg"),
]

# Rows grouped by empirical functional axis: (csv_key, bold_name, compact muted_detail_below)
SIG_SPECS: list[tuple[str, str, str]] = [
    # Family 1 (0..5): Pure exhaustion / TRM-selective TIL panels (low leak in resting blood)
    ("TRTpred", "TRTpred", "90+/89− · Pétremand '25"),
    ("NeoTCR4", "NeoTCR4", "40+ · Lowery '22"),
    ("MANAscore", "MANAscore", "2+/1− · Zeng '25\n+CXCL13, ENTPD1 / −IL7R"),
    ("Oliveira_TumorSpecific", "Oliveira", "72+/26− · Nature '21"),
    (
        "VanDerLeun_TRT",
        "VanDerLeun_TRT",
        "9+ · CXCL13, TNFRSF9, LAG3,\nPDCD1, HAVCR2, ITGAE, …",
    ),
    ("Duhen_CD39_CD103", "Duhen", "2+: ENTPD1, ITGAE\nNat Commun '18"),
    # Family 2 (6..9): Mixed exhaustion + effector-memory TIL panels (also fire on resting viral blood)
    (
        "TumorReactive",
        "TumorReactive",
        "9+ · CXCL13, ENTPD1, PDCD1,\nLAG3, HAVCR2, TIGIT, TOX, …",
    ),
    ("Hanada_CD8", "Hanada_CD8", "27+/5− · Cancer Cell '22"),
    ("Meng_TR30", "Meng_TR30", "30+ · Sci Transl Med '23"),
    ("NeoTCR8", "NeoTCR8", "243+ · Lowery '22"),
    # Family 3 (10..12): TCR-activation / 4-1BB–OX40 panels (strong Treg signal; survive PD-1+ sort)
    ("AIM", "AIM", "2+: TNFRSF9, TNFRSF4"),
    ("AIMBroad", "AIMBroad", "5+: TNFRSF9, TNFRSF4,\nCD69, IL2RA, CD40LG"),
    ("AcuteActivation", "AcuteActivation", "2+: TNFRSF9, MKI67"),
    # Family 4 (13..17): Circulating effector / cytolytic / blood panels (avoid Tregs; lead in blood)
    ("NeoTCR_PBL", "NeoTCR_PBL", "151+ blood · Yossef '23"),
    ("Cytolytic", "Cytolytic", "2+: PRF1, GZMB"),
    (
        "Differentiated",
        "Differentiated",
        "5+/4−: +IFNG, GZMB, PRF1,\nGNLY, NKG7 / −TCF7, LEF1, …",
    ),
    ("AntigenExperienced", "AntigenExperienced", "5+: IFNG, GZMB, PRF1,\nGNLY, NKG7"),
    ("CirculatingMemory", "CirculatingMemory", "2+/1−: +GZMK, IL7R / −CCR7"),
    # Family 5 (18..20): Sequence publicness & clonal expansion baselines
    ("PRISM_legacy_4term", "PRISM legacy", "4-term: −Ppost, +Acute, −Naive"),
    ("PRISM_ppost_only", "PRISM (−Ppost)", "α/β sequence rarity only"),
    ("clone_size", "Clone size", "cell count baseline"),
]


def make_figure(out_svg: Path = OUT_SVG) -> None:
    a = pd.read_csv(RESULTS_DIR / "all_cohorts_signature_prism_auroc.csv")
    b = pd.read_csv(RESULTS_DIR / "trm_and_blood_cohorts_auroc.csv")
    df = pd.concat([a, b], ignore_index=True)

    col_keys = [c[0] for c in COHORT_SPECS]
    col_labels = [c[1] for c in COHORT_SPECS]
    col_antigens = [c[2] for c in COHORT_SPECS]
    col_ribbons = [c[3] for c in COHORT_SPECS]
    row_keys = [s[0] for s in SIG_SPECS]
    row_names = [s[1] for s in SIG_SPECS]
    row_details = [s[2] for s in SIG_SPECS]

    mat = (
        df.pivot(index="signature", columns="cohort_label", values="auroc_raw")
        .reindex(index=row_keys, columns=col_keys)
        .to_numpy(dtype=float)
    )
    # Orient Oh Bladder as Treg vs. CD4 effector (1 - AUROC) so red = fires on Treg,
    # matching every other confounder/non-tumor column in the figure.
    oh_col_idx = col_keys.index("Oh CD4 vs Treg")
    mat[:, oh_col_idx] = 1.0 - mat[:, oh_col_idx]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#D8E2E5",
        "axes.labelcolor": MPL_INK,
        "text.color": MPL_INK,
    })

    # Wide aspect ratio maximizing horizontal heatmap area (horizontal colorbar below)
    fig, ax = plt.subplots(figsize=(15.0, 10.6), constrained_layout=False)
    fig.subplots_adjust(left=0.165, right=0.915, top=0.84, bottom=0.11)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#ECEFF1")
    masked = np.ma.masked_invalid(mat)
    im = ax.imshow(masked, cmap=cmap, vmin=0.15, vmax=0.95, aspect="auto")

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if not np.isfinite(v):
                ax.text(j, i, "—", ha="center", va="center", fontsize=8.4, color="#7A8691")
                continue
            txt_col = "white" if (v >= 0.76 or v <= 0.30) else MPL_INK
            weight = "bold" if (v >= 0.75 or v <= 0.25) else "normal"
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8.8, color=txt_col, fontweight=weight)

    ax.set_xticks(range(len(col_labels)), col_labels, fontsize=7.0)
    ax.set_yticks(range(len(row_keys)), [""] * len(row_keys))
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # Custom two-tier left row labels: bold signature name on top, compact wrapped details below
    for i, (r_name, r_det) in enumerate(zip(row_names, row_details)):
        is_multiline_det = "\n" in r_det
        y_name = i - (0.24 if is_multiline_det else 0.14)
        y_det = i + (0.18 if is_multiline_det else 0.21)
        ax.text(
            -0.60, y_name, r_name,
            ha="right", va="center", fontsize=8.4, fontweight="bold",
            color=MPL_NAVY, clip_on=False,
        )
        ax.text(
            -0.60, y_det, r_det,
            ha="right", va="center", fontsize=6.1 if is_multiline_det else 6.5,
            color="#5A646E", clip_on=False, linespacing=1.10,
        )

    # Fine cell grid
    ax.set_xticks(np.arange(-0.5, len(col_labels), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(row_keys), 1), minor=True)
    ax.grid(which="minor", color=SURFACE, lw=1.4)
    ax.tick_params(which="minor", bottom=False, left=False)

    # Vertical regime dividers (clipped strictly to heatmap height)
    for split_x in (3.5, 7.5, 11.5, 12.5, 14.5):
        ax.plot([split_x, split_x], [-0.5, len(row_keys) - 0.5], color=SURFACE, lw=4.0, zorder=3)
        ax.plot([split_x, split_x], [-0.5, len(row_keys) - 0.5], color=MPL_NAVY, lw=0.9, ls=(0, (2, 2)), alpha=0.55, zorder=4)

    # Horizontal signature-family dividers:
    #   0..5   Exhaustion/TRM-selective TIL
    #   6..9   Mixed exhaustion + effector-memory TIL
    #   10..12 TCR activation / 4-1BB–OX40 (Treg-prone)
    #   13..17 Circulating effector / cytolytic / blood
    #   18..20 PRISM & clone-size baselines
    for split_y, ls_y in ((5.5, ":"), (9.5, "-"), (12.5, "-"), (17.5, "-")):
        ax.plot([-0.5, len(col_labels) - 0.5], [split_y, split_y], color=SURFACE, lw=3.8, zorder=3)
        ax.plot([-0.5, len(col_labels) - 0.5], [split_y, split_y], color=MPL_NAVY, lw=0.95, ls=ls_y, alpha=0.52, zorder=4)

    # Per-column Antigen Category color ribbon immediately above row 0
    ax.text(-0.60, -0.92, "Antigen class", ha="right", va="center", fontsize=7.8, fontweight="bold",
            color=MPL_NAVY, clip_on=False)
    for j, (ag_key, r_lbl) in enumerate(zip(col_antigens, col_ribbons)):
        ag_col = ANTIGEN_PALETTE[ag_key][0]
        pill = FancyBboxPatch(
            (j - 0.45, -1.20), 0.90, 0.56,
            boxstyle="round,pad=0.0,rounding_size=0.13",
            facecolor=ag_col, edgecolor="white", lw=0.7, clip_on=False,
        )
        ax.add_patch(pill)
        ax.text(j, -0.92, r_lbl, ha="center", va="center",
                fontsize=5.8 if len(r_lbl) >= 8 else 6.5, fontweight="bold",
                color="white", clip_on=False)

    # Top biological regime brackets (above antigen ribbon)
    groups = [
        (0, 3, "Chronic solid-tumor TILs", "antigen-validated TILs"),
        (4, 7, "Chronic non-tumor tissue / TRM", "colon TRM, colitis, normal lung, islets"),
        (8, 11, "Active blood & 16h stim", "cancer blood, vax recall, MIS-C, Spike"),
        (12, 12, "Resting", "healthy"),
        (13, 14, "Oncovirus TILs", "PD-1+ / unlab. bg"),
        (15, 15, "Treg", "Treg vs. Eff."),
    ]
    for x0, x1, title_g, hint_g in groups:
        xm = 0.5 * (x0 + x1)
        ax.plot([x0 - 0.38, x1 + 0.38], [-1.42, -1.42], color=MPL_TEAL, lw=1.45, clip_on=False)
        ax.text(xm, -2.06, title_g, ha="center", va="bottom", fontsize=7.9 if x0 == x1 else 8.2, fontweight="bold",
                color=MPL_NAVY, clip_on=False)
        ax.text(xm, -1.56, hint_g, ha="center", va="bottom", fontsize=6.4 if x0 == x1 else 6.8, style="italic",
                color=MPL_TEAL, clip_on=False)

    # Right-side functional row-family brackets (between col 15 and colorbar)
    row_families = [
        (0, 5, "Exhaustion / TRM\nselective"),
        (6, 9, "Exhaustion +\nmemory"),
        (10, 12, "TCR activation\n(AIM / Treg)"),
        (13, 17, "Circulating\neffector / blood"),
        (18, 20, "Sequence &\nclone size"),
    ]
    bx = len(col_labels) - 0.30
    for y0, y1, fam_lbl in row_families:
        ym = 0.5 * (y0 + y1)
        ax.plot([bx, bx], [y0 - 0.32, y1 + 0.32], color=MPL_TEAL, lw=1.35, clip_on=False)
        ax.text(
            bx + 0.16, ym, fam_lbl,
            ha="left", va="center", fontsize=6.9, fontweight="bold",
            color=MPL_NAVY, clip_on=False, linespacing=1.18,
        )

    # Antigen class legend & main figure title in shared data coordinates (exact vertical order)
    handles = [Patch(facecolor=col, edgecolor="none", label=lbl) for col, lbl in ANTIGEN_PALETTE.values()]
    ax.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(7.5, -3.12),
        bbox_transform=ax.transData,
        ncol=5,
        frameon=False,
        fontsize=7.6,
        handlelength=1.15,
        columnspacing=1.2,
    )

    # Horizontal colorbar cleanly tucked below x-tick labels so heatmap claims full width
    cax = fig.add_axes([0.36, 0.030, 0.36, 0.015])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label("Clone-level AUROC (0.50 = chance; — = N/A)", fontsize=8.4, color=MPL_INK2, labelpad=3)
    cbar.ax.tick_params(labelsize=8.0)

    ax.text(
        7.5, -3.72,
        "21 scoring rules across 16 public cohorts (5 functional axes × 6 biological regimes)",
        ha="center", va="bottom", fontsize=11.6, fontweight="bold",
        color=MPL_NAVY, clip_on=False,
    )
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)
    print(f"Wrote {out_svg}")


if __name__ == "__main__":
    make_figure()
