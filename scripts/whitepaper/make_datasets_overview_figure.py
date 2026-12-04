#!/usr/bin/env python3
"""Generate Figure 1: Public benchmark data sources, biological conditions, and antigen-labeling taxonomy.

Writes:
  - docs/assets/whitepaper/figures/public_datasets_ground_truth.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[2]
OUT_SVG = ROOT / "docs" / "assets" / "whitepaper" / "figures" / "public_datasets_ground_truth.svg"

SURFACE = "#ffffff"
INK = "#161616"
INK2 = "#4f4e4a"
NAVY = "#183145"

TIER_STYLES = {
    1: ("Tier 1 · Direct wet-lab TCR cloning / functional peptide reactivity (4 datasets)", "#1a7a68", "#eef8f5"),
    2: ("Tier 2 · Direct pMHC multimer / tetramer / dextramer binding (6 datasets)", "#2368b8", "#eff5fc"),
    3: ("Tier 3 · Direct ex vivo peptide restimulation (1 dataset)", "#6f52a8", "#f5f2fb"),
    4: ("Tier 4 · Compartment / disease / state controls — not cloned antigen specificity (4 datasets)", "#b56b2a", "#fcf6ef"),
}

# Unified antigen-class palette (exact match with Figure 2)
ANTIGEN_BADGES = {
    "tumor":    ("Tumor / Neo", "#b83227", "#fdf0ee"),
    "oncovir":  ("Oncovirus",   "#d96b27", "#fdf4ec"),
    "self":     ("Auto / Self", "#7c4dab", "#f5effb"),
    "pathogen": ("Vax / Path.", "#2470c4", "#eef5fd"),
    "state":    ("Tissue / State", "#667580", "#f1f4f6"),
    "self_st":  ("Self + TRM",  "#7c4dab", "#f5effb"),
}

# Columns: (tier, study, deposit, species, antigen_key, context, pos_label, neg_comparator, flag)
DATASETS = [
    (1, "Meng 2023", "GSE254250", "Hu", "tumor",
     "PDAC CD8+ TILs\n(9 patients)",
     "Cloned TCRs + autologous\nPDAC organoids / tumor lines",
     "Tested non-reactive\n(94 TR vs. 55 NTR)", ""),
    (1, "Chiffelle 2024", "GSE222448", "Hu", "tumor",
     "Melanoma CD8+ TILs\nT0 & T30 ACT (11 pts)",
     "Cloned TCRs + autologous\nmelanoma (4-1BB / IFN-γ)",
     "Tested non-reactive\n(72 TR vs. 94 NTR at T0)", ""),
    (1, "Veatch 2022", "GSE198265", "Hu", "tumor",
     "Melanoma CD4+ TILs\n(4 pts; 397-gene panel)",
     "Cloned CD4 TCRs + APC/TMG\n& peptides (IFN-γ ELISpot)",
     "Untested CD4 TILs & FOXP3+ Tregs", "397-gene"),
    (1, "Caushi 2021", "GSE176021", "Hu", "tumor",
     "NSCLC tumor, LN &\nnormal lung CD8+ (8 pts)",
     "MANAFEST 10-d peptide\nTCRβ expansion (74 MANA)",
     "Validated Flu/EBV/CMV (82 viral)", "MANAscore circular"),

    (2, "Eberhardt 2021", "GSE180268", "Hu", "oncovir",
     "HPV+ HNSCC primary &\nLN PD-1+ sorted CD8+ (3 pts)",
     "FACS HLA-A*01:01 HPV16 E2\ntetramer-sorted VDJ libraries",
     "Unlabeled ≥2-cell PD-1+ TILs", "PD-1+ sort · no negs"),
    (2, "Pulliam 2024", "GSE227708", "Hu", "oncovir",
     "Merkel cell carcinoma\nblood & tumor CD8+ (4 pts)",
     "DNA-barcoded + fluorescent\nMCPyV pMHC-I multimers",
     "CMV/EBV/Flu (blood) or\nunlabeled TILs (tumor)", ""),
    (2, "10x Healthy Blood", "Donors 1–2", "Hu", "pathogen",
     "Resting healthy PBMC\nCD8+ (2 donors)",
     "50 DNA-barcoded dCODE\nMHC-I dextramers + CITE-seq",
     "Naive MART-1 & 6 NC multimers", "VDJdb holdout"),
    (2, "Minervina 2022", "Zenodo 6232103", "Hu", "pathogen",
     "Longitudinal SARS-CoV-2\nblood CD8+ (recall/rest)",
     "FACS + 18 HLA-I Spike &\nnon-Spike dextramers",
     "Acute post-dose-2 vs. convalescent", "VDJdb holdout"),
    (2, "Kasmani 2022", "GSE200608", "Mo", "self",
     "NOD autoimmune diabetes\nislet & spleen CD8+",
     "FACS H-2Kd IGRP (KYNKANVFL)\nMHC-I tetramer sorting",
     "Same IGRP+ TCRs in spleen & Tet−", "VDJdb holdout"),
    (2, "Khatun 2021", "GSE158896", "Mo", "pathogen",
     "Day-10 acute LCMV\nsplenic CD4+ (5 mice)",
     "FACS I-Ab GP66-77 MHC-II\ntetramer sorting (CD44hi)",
     "Th1 vs. Tfh/AIM clonal state &\ncross-mouse public sharing", ""),

    (3, "Fischer 2021", "GSE171037", "Hu", "pathogen",
     "Hospitalized COVID-19\nPBMCs (2 donors)",
     "Paired 16 h SARS-CoV-2\nSpike peptide pool well",
     "Parallel unstimulated well\n(same persistent CDR3β clones)", ""),

    (4, "Oh 2020", "GSE149652", "Hu", "state",
     "FACS-sorted bladder\ntumor & normal CD4+ (7 pts)",
     "Intratumoral FOXP3+ Tregs\n(Treg vs. CD4 effector)",
     "CD4 effectors (CXCL13 / GZMB)", "Treg · 88.5% CD4 drop"),
    (4, "MC38 Multi-Organ", "GSE168944", "Mo", "state",
     "Syngeneic C57BL/6 tumor,\nblood, dLN, spleen (2 mice)",
     "Tumor-exclusive expanded\npaired CDR3αβ (≥5 cells)",
     "Lymphoid-shared non-enriched", "Tissue proxy"),
    (4, "Boland 2020", "GSE125527", "Hu", "self_st",
     "Rectal colon TRM vs. PBMC\n& UC vs. healthy CD8+",
     "Non-malignant colon TRM &\nUC inflamed colon TRM",
     "Matched PBMC & healthy colon TRM", "Non-tumor ctrl"),
    (4, "Ramaswamy 2021", "GSE166489", "Hu", "pathogen",
     "Pediatric SARS-CoV-2\nacute MIS-C blood CD8+",
     "Acute hyperinflammatory\nMIS-C peripheral blood",
     "Recovered & healthy pediatric PBMC", "Blood ctrl"),
]


def make_figure(out_svg: Path) -> None:
    plt.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": ["Helvetica", "Arial", "DejaVu Sans"],
        "text.color": INK,
    })

    fig, ax = plt.subplots(figsize=(11.5, 7.85))
    fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # Title & subtitle
    ax.text(
        0.4, 99.1,
        "Public benchmark data sources, antigen classes, biological conditions, and labeling assays (15 datasets)",
        fontsize=10.1, fontweight="bold", color=NAVY, va="top", ha="left",
    )
    ax.text(
        0.4, 96.3,
        "Ordered by experimental ground-truth tier (Tiers 1–4) with explicit antigen-class badges matching Figure 2 (tumor/neoantigen, oncoviral, autoimmune/self, vaccine/pathogen, or tissue/state).",
        fontsize=7.0, color=INK2, va="top", ha="left",
    )

    # Top proportional summary bar of tiers (4, 6, 1, 4 = 15)
    bar_y, bar_h = 91.0, 3.15
    cur_x = 0.4
    total_w = 99.2
    tier_counts = [
        (1, 4, "Tier 1: 4 Functional TCR"),
        (2, 6, "Tier 2: 6 pMHC Multimer"),
        (3, 1, "1 Stim"),
        (4, 4, "Tier 4: 4 State / Tissue Ctrl"),
    ]
    for tid, cnt, short_lbl in tier_counts:
        w = total_w * (cnt / 15.0)
        col = TIER_STYLES[tid][1]
        patch = FancyBboxPatch(
            (cur_x + 0.15, bar_y), w - 0.3, bar_h,
            boxstyle="round,pad=0.0,rounding_size=0.4",
            facecolor=col, edgecolor="white", lw=0.8,
        )
        ax.add_patch(patch)
        ax.text(cur_x + w / 2.0, bar_y + bar_h / 2.0, short_lbl, ha="center", va="center",
                fontsize=6.95, fontweight="bold", color="white")
        cur_x += w

    # Column headers (now includes explicit Antigen class column!)
    col_x = {
        "study": 1.5,
        "sp": 14.5,
        "ag": 17.6,
        "ctx": 26.8,
        "pos": 50.0,
        "neg": 74.2,
    }
    hdr_y = 87.6
    ax.add_patch(FancyBboxPatch(
        (0.4, hdr_y - 1.1), 99.2, 2.65,
        boxstyle="round,pad=0.0,rounding_size=0.25",
        facecolor=NAVY, edgecolor="none",
    ))
    for key, title in [
        ("study", "Dataset & deposit"),
        ("sp", "Sp."),
        ("ag", "Antigen class"),
        ("ctx", "Biological condition & lineage"),
        ("pos", "How antigen positivity is labeled"),
        ("neg", "Negative / comparator & caveat"),
    ]:
        ax.text(col_x[key], hdr_y + 0.22, title, ha="left", va="center", fontsize=7.0, fontweight="bold", color="white")

    # Compute exact row y-positions across 4 tiers + 15 dataset rows
    y_cursor = 85.4
    tier_hdr_h = 2.6
    row_h = 4.48
    tier_gap = 0.85

    current_tier = None
    row_in_tier = 0
    for tier, study, deposit, sp, ag_key, ctx, pos_lbl, neg_lbl, flag in DATASETS:
        if tier != current_tier:
            if current_tier is not None:
                y_cursor -= tier_gap
            current_tier = tier
            row_in_tier = 0
            t_title, t_col, t_bg = TIER_STYLES[tier]
            ax.add_patch(FancyBboxPatch(
                (0.4, y_cursor - tier_hdr_h), 99.2, tier_hdr_h,
                boxstyle="round,pad=0.0,rounding_size=0.2",
                facecolor=t_bg, edgecolor=t_col, lw=0.75,
            ))
            ax.add_patch(FancyBboxPatch(
                (0.4, y_cursor - tier_hdr_h), 0.72, tier_hdr_h,
                boxstyle="square,pad=0.0",
                facecolor=t_col, edgecolor="none",
            ))
            ax.text(1.75, y_cursor - tier_hdr_h / 2.0, t_title, ha="left", va="center",
                    fontsize=7.2, fontweight="bold", color=t_col)
            y_cursor -= (tier_hdr_h + 0.28)

        t_col = TIER_STYLES[tier][1]
        bg = "#ffffff" if row_in_tier % 2 == 0 else "#f7f8fa"
        y_top = y_cursor
        y_mid = y_top - row_h / 2.0
        ax.add_patch(FancyBboxPatch(
            (0.4, y_top - row_h), 99.2, row_h,
            boxstyle="square,pad=0.0",
            facecolor=bg, edgecolor="#e5e8ec", lw=0.45,
        ))
        ax.add_patch(FancyBboxPatch(
            (0.4, y_top - row_h), 0.55, row_h,
            boxstyle="square,pad=0.0",
            facecolor=t_col, edgecolor="none", alpha=0.85,
        ))

        # Study + deposit
        ax.text(col_x["study"], y_mid + 0.85, study, ha="left", va="center", fontsize=7.0, fontweight="bold", color=NAVY)
        ax.text(col_x["study"], y_mid - 0.88, deposit, ha="left", va="center", fontsize=6.15, color=INK2)

        # Species pill
        sp_col = "#205867" if sp == "Hu" else "#6f52a8"
        sp_bg = "#e8f2f4" if sp == "Hu" else "#f0ebf9"
        ax.add_patch(FancyBboxPatch(
            (col_x["sp"], y_mid - 0.92), 2.35, 1.84,
            boxstyle="round,pad=0.04,rounding_size=0.3",
            facecolor=sp_bg, edgecolor=sp_col, lw=0.6,
        ))
        ax.text(col_x["sp"] + 1.175, y_mid, sp, ha="center", va="center", fontsize=6.15, fontweight="bold", color=sp_col)

        # Antigen class pill (matching Figure 10 palette)
        ag_lbl, ag_col, ag_bg = ANTIGEN_BADGES[ag_key]
        ax.add_patch(FancyBboxPatch(
            (col_x["ag"], y_mid - 0.96), 8.2, 1.92,
            boxstyle="round,pad=0.04,rounding_size=0.32",
            facecolor=ag_bg, edgecolor=ag_col, lw=0.7,
        ))
        ax.text(col_x["ag"] + 4.1, y_mid, ag_lbl, ha="center", va="center", fontsize=6.15, fontweight="bold", color=ag_col)

        # Context
        ax.text(col_x["ctx"], y_mid, ctx, ha="left", va="center", fontsize=6.55, color=INK, linespacing=1.22)

        # Positive labeling assay
        ax.text(col_x["pos"], y_mid, pos_lbl, ha="left", va="center", fontsize=6.55, color=INK, linespacing=1.22)

        # Negative / comparator + optional caveat pill
        if flag:
            ax.text(col_x["neg"], y_mid + 0.85, neg_lbl, ha="left", va="center", fontsize=6.4, color=INK2)
            f_col = "#b53c2a" if ("circ" in flag or "No tested" in flag) else ("#205867" if "VDJdb" in flag else "#8c5a20")
            f_bg = "#fdf0ee" if ("circ" in flag or "No tested" in flag) else ("#eaf4f6" if "VDJdb" in flag else "#fbf3e8")
            ax.text(
                col_x["neg"] + 0.12, y_mid - 0.92, f" {flag} ", ha="left", va="center",
                fontsize=5.75, fontweight="bold", color=f_col,
                bbox={"facecolor": f_bg, "edgecolor": f_col, "boxstyle": "round,pad=0.14", "lw": 0.55},
            )
        else:
            ax.text(col_x["neg"], y_mid, neg_lbl, ha="left", va="center", fontsize=6.45, color=INK2, linespacing=1.22)

        y_cursor -= row_h
        row_in_tier += 1

    # Wrapped 2-line footer strictly inside x=0.4..99.6
    ax.text(
        0.4, max(0.3, y_cursor - 0.8),
        "Note: Pulliam (tumor & blood), Chiffelle (T0 & T30 ACT), Caushi (tumor & normal/LN), and Boland (TRM/blood & UC/healthy) contribute multiple contrasts across benchmark suites.\n"
        "Whenever an evaluated dataset is already ingested into VDJdb (10x, Minervina, Kasmani), all records from that study are held out prior to database-matching benchmarks.",
        fontsize=6.35, color=INK2, va="top", ha="left", linespacing=1.28,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    make_figure(OUT_SVG)
    print(f"Wrote {OUT_SVG}")
