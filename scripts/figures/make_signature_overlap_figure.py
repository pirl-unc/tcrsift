#!/usr/bin/env python3
"""Render standalone companion figures for Figure 3 showing signature gene composition
(+ / - gene counts and exact symbols for compact panels) and pairwise gene overlap
across all 18 transcriptional scoring panels in TCRsift.

Reads live gene sets directly from ``tcrsift.signature_methods`` so figures never
drift from the package definitions.

Writes two independent single-panel SVGs:
  - docs/assets/figures/signature_gene_counts.svg
  - docs/assets/figures/signature_gene_overlap.svg
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tcrsift.signature_methods import NEOANTIGEN_SIGNATURES, SIGNATURES  # noqa: E402

OUT_DIR = ROOT / "docs" / "assets" / "figures"
OUT_COUNTS = OUT_DIR / "signature_gene_counts.svg"
OUT_OVERLAP = OUT_DIR / "signature_gene_overlap.svg"

INK = "#161616"
INK2 = "#4a4f55"
TEAL = "#2a827a"
UP_COL = "#2b5c8f"
DOWN_COL = "#c84b31"
GRID = "#eaecef"
SURFACE = "#ffffff"

# Exact row order matching Figure 3's 4 transcriptional functional families (18 panels)
PANEL_SPECS: list[tuple[str, str, str]] = [
    # Family 1 (0..5): Exhaustion / TRM-selective TIL
    ("TRTpred", "TRTpred", "Pétremand '25"),
    ("NeoTCR4", "NeoTCR4", "Lowery '22"),
    ("MANAscore", "MANAscore", "Zeng '25"),
    ("Oliveira_TumorSpecific", "Oliveira", "Oliveira '21"),
    ("VanDerLeun_TRT", "VanDerLeun_TRT", "van der Leun '20"),
    ("Duhen_CD39_CD103", "Duhen", "Duhen '18"),
    # Family 2 (6..9): Exhaustion + memory TIL
    ("TumorReactive", "TumorReactive", "TCRsift core"),
    ("Hanada_CD8", "Hanada_CD8", "Hanada '22"),
    ("Meng_TR30", "Meng_TR30", "Meng '23"),
    ("NeoTCR8", "NeoTCR8", "Lowery '22"),
    # Family 3 (10..12): TCR activation / AIM (Treg-prone)
    ("AIM", "AIM", "TCRsift core"),
    ("AIMBroad", "AIMBroad", "TCRsift core"),
    ("AcuteActivation", "AcuteActivation", "TCRsift core"),
    # Family 4 (13..17): Circulating effector / cytolytic / blood
    ("NeoTCR_PBL", "NeoTCR_PBL", "Yossef '23"),
    ("Cytolytic", "Cytolytic", "TCRsift core"),
    ("Differentiated", "Differentiated", "TCRsift core"),
    ("AntigenExperienced", "AntigenExperienced", "TCRsift core"),
    ("CirculatingMemory", "CirculatingMemory", "TCRsift core"),
]

FAMILY_BRACKETS = [
    (0, 5, "Exhaustion / TRM\nselective"),
    (6, 9, "Exhaustion +\nmemory"),
    (10, 12, "TCR activation\n(AIM / Treg)"),
    (13, 17, "Circulating\neffector / blood"),
]

FAMILY_SPLITS = (5.5, 9.5, 12.5)


def _load_signatures():
    reg = {**SIGNATURES, **NEOANTIGEN_SIGNATURES}
    resolved = []
    for key, label, source in PANEL_SPECS:
        sig = reg[key]
        up = tuple(str(g).upper() for g in sig.genes_up)
        down = tuple(str(g).upper() for g in sig.genes_down)
        resolved.append((key, label, source, sig.method, up, down))
    return resolved


def _signed_sqrt(x: float) -> float:
    return float(np.sign(x) * np.sqrt(abs(x)))


def _format_gene_callout(up: tuple[str, ...], down: tuple[str, ...], method: str) -> str:
    n_up, n_dn = len(up), len(down)
    total = n_up + n_dn
    if total <= 12:
        up_str = ", ".join(up)
        if down:
            dn_str = ", ".join(down)
            return f"+{up_str}  /  −{dn_str}"
        return f"+{up_str}"
    # Large published panels: counts are already printed on bars; show method & top markers
    top_up = ", ".join(up[:4])
    if down:
        top_dn = ", ".join(down[:2])
        return f"{method} · +{top_up}, … / −{top_dn}, …"
    return f"{method} · +{top_up}, …"


def make_gene_counts_figure(out_svg: Path = OUT_COUNTS) -> None:
    """Diverging +/− gene-count chart with exact gene lists for compact panels."""
    sigs = _load_signatures()
    n = len(sigs)
    y = np.arange(n)

    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "text.color": INK,
        }
    )

    fig, ax = plt.subplots(figsize=(11.4, 7.1))
    fig.subplots_adjust(left=0.20, right=0.985, top=0.86, bottom=0.12)

    up_vals = np.array([_signed_sqrt(len(s[4])) for s in sigs])
    dn_vals = np.array([_signed_sqrt(-len(s[5])) for s in sigs])

    ax.barh(y, up_vals, height=0.60, color=UP_COL, edgecolor="none", zorder=3, label="Up-regulated genes (+)")
    ax.barh(y, dn_vals, height=0.60, color=DOWN_COL, edgecolor="none", zorder=3, label="Down-regulated genes (−)")
    ax.axvline(0.0, color=INK, lw=0.95, zorder=4)

    # Family dividers
    for split_y in FAMILY_SPLITS:
        ls = ":" if split_y == 5.5 else "-"
        ax.axhline(split_y, color="#9aa4ae", lw=0.85, ls=ls, alpha=0.65, zorder=1)

    # Count labels on the bars + clean gene lists aligned well to the right of +243
    callout_x = _signed_sqrt(250) + 3.8
    for i, (_, label, source, method, up, down) in enumerate(sigs):
        n_up, n_dn = len(up), len(down)
        if n_up > 0:
            ax.text(
                up_vals[i] + 0.35,
                i,
                f"+{n_up}",
                ha="left",
                va="center",
                fontsize=7.3,
                fontweight="bold",
                color=UP_COL,
            )
        if n_dn > 0:
            ax.text(
                dn_vals[i] - 0.35,
                i,
                f"−{n_dn}",
                ha="right",
                va="center",
                fontsize=7.3,
                fontweight="bold",
                color=DOWN_COL,
            )
        ax.text(
            callout_x,
            i,
            _format_gene_callout(up, down, method),
            ha="left",
            va="center",
            fontsize=7.15,
            color=INK2,
        )

    # Custom left labels: bold signature name + citation
    ax.set_yticks(y)
    ax.set_yticklabels([""] * n)
    x_left_lim = _signed_sqrt(-135)
    for i, (_, label, source, _, _, _) in enumerate(sigs):
        ax.text(
            x_left_lim - 0.6,
            i - 0.13,
            label,
            ha="right",
            va="center",
            fontsize=8.2,
            fontweight="bold",
            color=INK,
            clip_on=False,
        )
        ax.text(
            x_left_lim - 0.6,
            i + 0.21,
            source,
            ha="right",
            va="center",
            fontsize=6.7,
            color="#5A646E",
            clip_on=False,
        )

    tick_raw = [-100, -30, -10, 0, 10, 30, 100, 250]
    tick_pos = [_signed_sqrt(v) for v in tick_raw]
    tick_lbl = [f"−{abs(v)}" if v < 0 else (f"+{v}" if v > 0 else "0") for v in tick_raw]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_lbl, fontsize=7.8, color=INK2)
    ax.set_xlim(x_left_lim, callout_x + 29.0)
    ax.set_ylim(n - 0.45, -0.65)
    ax.spines["bottom"].set_bounds(tick_pos[0], tick_pos[-1])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=3, color=INK2)
    for tp in tick_pos:
        if tp != 0.0:
            ax.axvline(tp, color=GRID, lw=0.65, zorder=0)

    ax.text(
        0.5 * (tick_pos[0] + tick_pos[-1]),
        n + 0.55,
        "Gene count (signed square-root scale)",
        ha="center",
        va="top",
        fontsize=8.3,
        fontweight="bold",
        color=INK,
    )
    ax.text(
        callout_x,
        -0.95,
        "Complete gene set (≤ 12 genes) or scoring method & representative markers",
        ha="left",
        va="bottom",
        fontsize=8.1,
        fontweight="bold",
        color=INK,
    )
    ax.set_title(
        "Gene counts (+/−) and marker composition of all 18 transcriptional panels",
        fontsize=10.6,
        fontweight="bold",
        color=INK,
        loc="left",
        pad=32,
    )

    handles = [
        Patch(facecolor=UP_COL, label="Up-regulated genes (+)"),
        Patch(facecolor=DOWN_COL, label="Down-regulated genes (−)"),
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 1.095),
        ncol=2,
        frameon=False,
        fontsize=7.9,
        columnspacing=1.4,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.08, metadata={"Date": None})
    plt.close(fig)
    print(f"Wrote {out_svg}")


def make_gene_overlap_figure(out_svg: Path = OUT_OVERLAP) -> None:
    """Lower-triangular pairwise overlap matrix across the 18 transcriptional panels."""
    sigs = _load_signatures()
    n = len(sigs)
    labels = [s[1] for s in sigs]
    gene_sets = [set(s[4]) | set(s[5]) for s in sigs]
    sizes = [len(gs) for gs in gene_sets]

    overlap_coef = np.full((n, n), np.nan, dtype=float)
    shared_cnt = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1):
            inter = len(gene_sets[i] & gene_sets[j])
            shared_cnt[i, j] = inter
            if i == j:
                overlap_coef[i, j] = np.nan  # render diagonal distinctly with total panel size
            else:
                denom = min(sizes[i], sizes[j])
                overlap_coef[i, j] = inter / denom if denom > 0 else 0.0

    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "text.color": INK,
        }
    )

    fig, ax = plt.subplots(figsize=(9.2, 8.2))
    fig.subplots_adjust(left=0.22, right=0.86, top=0.90, bottom=0.19)

    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_bad(color=SURFACE)
    im = ax.imshow(np.ma.masked_invalid(overlap_coef), cmap=cmap, vmin=0.0, vmax=1.0, aspect="equal")

    # Shade diagonal cells with subtle neutral slate showing each signature's total gene count
    for i in range(n):
        ax.add_patch(
            plt.Rectangle(
                (i - 0.5, i - 0.5),
                1.0,
                1.0,
                facecolor="#EDF1F5",
                edgecolor=SURFACE,
                linewidth=1.2,
                zorder=2,
            )
        )
        ax.text(
            i,
            i,
            str(sizes[i]),
            ha="center",
            va="center",
            fontsize=7.3,
            fontweight="bold",
            color="#3B4856",
            zorder=3,
        )

    # Annotate lower triangle with exact shared gene counts
    for i in range(n):
        for j in range(i):
            cnt = shared_cnt[i, j]
            val = overlap_coef[i, j]
            if cnt == 0:
                ax.text(j, i, "·", ha="center", va="center", fontsize=8.0, color="#C5CDD4", zorder=3)
            else:
                txt_col = "white" if val >= 0.58 else INK
                wt = "bold" if val >= 0.50 else "normal"
                ax.text(j, i, str(cnt), ha="center", va="center", fontsize=7.6, fontweight=wt, color=txt_col, zorder=3)

    # Grid lines inside lower triangle only
    for k in range(n + 1):
        ax.plot([-0.5, k - 0.5], [k - 0.5, k - 0.5], color=SURFACE, lw=1.1, zorder=4)
        ax.plot([k - 0.5, k - 0.5], [k - 0.5, n - 0.5], color=SURFACE, lw=1.1, zorder=4)

    # Family dividers inside lower triangle
    for split in FAMILY_SPLITS:
        ls = ":" if split == 5.5 else "-"
        ax.plot([-0.5, split], [split, split], color=INK, lw=1.0, ls=ls, alpha=0.55, zorder=5)
        ax.plot([split, split], [split, n - 0.5], color=INK, lw=1.0, ls=ls, alpha=0.55, zorder=5)

    ax.set_xticks(range(n))
    ax.set_xticklabels(labels, rotation=42, ha="right", fontsize=8.0, color=INK)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, fontsize=8.2, fontweight="bold", color=INK)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # Right-side family brackets (matching Figure 3)
    for y0, y1, fam_lbl in FAMILY_BRACKETS:
        ym = 0.5 * (y0 + y1)
        bx = n - 0.22
        ax.plot([bx, bx], [y0 - 0.30, y1 + 0.30], color=TEAL, lw=1.3, clip_on=False)
        ax.text(
            bx + 0.25,
            ym,
            fam_lbl,
            ha="left",
            va="center",
            fontsize=7.3,
            fontweight="bold",
            color=INK,
            linespacing=1.15,
            clip_on=False,
        )

    # Compact colorbar tucked cleanly in the empty upper-right triangle!
    cax = ax.inset_axes([0.56, 0.72, 0.36, 0.042])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label(
        "Overlap coefficient  |A ∩ B| / min(|A|, |B|)",
        fontsize=7.7,
        color=INK2,
        labelpad=4,
    )
    cbar.set_ticks([0.0, 0.25, 0.5, 0.75, 1.0])
    cbar.ax.tick_params(labelsize=7.3)

    ax.text(
        0.56,
        0.61,
        "Cell numbers: shared genes\nDiagonal (shaded): total genes in panel",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.4,
        color=INK2,
        linespacing=1.35,
    )

    ax.set_title(
        "Pairwise gene overlap across the 18 transcriptional panels",
        fontsize=10.8,
        fontweight="bold",
        color=INK,
        loc="left",
        pad=12,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.08, metadata={"Date": None})
    plt.close(fig)
    print(f"Wrote {out_svg}")


def main() -> None:
    make_gene_counts_figure()
    make_gene_overlap_figure()


if __name__ == "__main__":
    main()
