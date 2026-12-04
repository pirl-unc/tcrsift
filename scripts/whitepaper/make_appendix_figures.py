#!/usr/bin/env python3
"""Generate vector SVG figures for the TCRsift whitepaper Appendices A and B.

Writes:
  - docs/assets/whitepaper/figures/appendix_h37_funnel.svg
  - docs/assets/whitepaper/figures/appendix_mart1_trav12_2.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "docs" / "assets" / "whitepaper" / "figures"

SURFACE = "#ffffff"
MPL_INK = "#161616"
MPL_INK2 = "#52514e"
MPL_GRID = "#e6e5e1"
MPL_NAVY = "#183145"
MPL_TEAL = "#205867"
MPL_BLUE = "#2a78d6"
MPL_AQUA = "#1baf7a"
MPL_ORANGE = "#d95f2a"
MPL_NEUTRAL = "#b9b8b2"

plt.rcParams.update({
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "font.family": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9.5,
    "text.color": MPL_INK,
    "axes.edgecolor": MPL_NEUTRAL,
    "axes.labelcolor": MPL_INK2,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": MPL_INK2,
    "ytick.color": MPL_INK2,
    "grid.color": MPL_GRID,
})


def make_h37_funnel(out_svg: Path) -> None:
    """H37004 / PFO004 selection funnel (CD8+ and CD4+ paths)."""
    stages = [
        "1. Sequenced 10x cells",
        "2. Pass droplet QC (2–8% MT)",
        "3. Complete paired αβ TCR",
        "4. Confident CD3+ T cell (3× ratio)",
        "5. Unique paired clones",
        "6. No VDJdb/IEDB pathogen β match",
        "7. Clone size ≥ 3 cells",
        "8. ≥ 99% single-culture specific",
        "9. Pass logistic FDR (final TCRs)",
    ]
    cd8 = [91493, 66440, 53391, 27179, 11859, 11260, 846, 132, 26]
    cd4 = [91493, 66440, 53391, 27179, 5467, 5250, 497, 308, 56]

    fig, ax = plt.subplots(figsize=(9.2, 3.85), constrained_layout=True)
    y = np.arange(len(stages))[::-1]
    h = 0.34

    for idx, yi in enumerate(y):
        if idx < 4:
            ax.barh(yi, cd8[idx], height=0.52, color=MPL_NAVY, label="Shared cell-level QC" if idx == 0 else None)
            ax.text(cd8[idx] * 1.15, yi, f"{cd8[idx]:,}", va="center", ha="left", fontsize=8.3, color=MPL_INK)
        else:
            ax.barh(yi + h / 2, cd8[idx], height=h, color=MPL_BLUE, label="CD8+ lineage" if idx == 4 else None)
            ax.barh(yi - h / 2, cd4[idx], height=h, color=MPL_AQUA, label="CD4+ lineage" if idx == 4 else None)
            ax.text(
                cd8[idx] * 1.15,
                yi + h / 2,
                f"{cd8[idx]:,}",
                va="center",
                ha="left",
                fontsize=8.0,
                color=MPL_BLUE,
                fontweight="bold" if idx == 8 else "normal",
            )
            ax.text(
                cd4[idx] * 1.15,
                yi - h / 2,
                f"{cd4[idx]:,}",
                va="center",
                ha="left",
                fontsize=8.0,
                color=MPL_TEAL,
                fontweight="bold" if idx == 8 else "normal",
            )

    ax.set_xscale("log")
    ax.set_xlim(10, 450000)
    ax.set_yticks(y, stages, fontsize=8.6)
    ax.set_xlabel("Cells (stages 1–4) or distinct clonotypes (stages 5–9), log scale", fontsize=8.8)
    ax.set_title("H37004 / PFO004 reduced 91,493 cells to 26 CD8+ and 56 CD4+ candidates", pad=8)
    ax.legend(frameon=False, fontsize=8.4, loc="lower right")
    ax.grid(axis="x", lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.08, metadata={"Date": None})
    plt.close(fig)


def make_mart1_public_pool(out_svg: Path) -> None:
    """Stacked bar of TRAV12-2 public-clone share across MART-1 donors."""
    donors = [
        "Donor B1-2\n(6,574 CD8+ clones)",
        "Donor B1-3\n(4,696 CD8+ clones)",
        "Donor B1-4\n(8,017 CD8+ clones)",
    ]
    t122 = np.array([1112, 2185, 3633])
    total = np.array([6574, 4696, 8017])
    pct = t122 / total * 100.0

    fig, ax = plt.subplots(figsize=(9.0, 2.95), constrained_layout=True)
    y = np.arange(len(donors))[::-1]
    ax.barh(y, pct, height=0.50, color=MPL_ORANGE, label="Public TRAV12-2 clones")
    ax.barh(y, 100.0 - pct, left=pct, height=0.50, color="#dbe4e7", label="All other Vα families")

    for yi, p, n_pub in zip(y, pct, t122):
        ax.text(
            p / 2,
            yi,
            f"{p:.1f}%\n({n_pub:,})",
            ha="center",
            va="center",
            fontsize=8.6,
            fontweight="bold",
            color="white",
        )
        ax.text(
            p + (100 - p) / 2,
            yi,
            f"{100 - p:.1f}%",
            ha="center",
            va="center",
            fontsize=8.6,
            color=MPL_INK2,
        )

    ax.set_yticks(y, donors, fontsize=8.8)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of distinct CD8+ clonotypes (%)", fontsize=8.8)
    ax.set_title("Germline-encoded TRAV12-2 clones made up 17% to 47% of the MART-1 repertoire", pad=8)
    ax.legend(frameon=False, fontsize=8.6, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.08, metadata={"Date": None})
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    h37_svg = FIG_DIR / "appendix_h37_funnel.svg"
    m1_svg = FIG_DIR / "appendix_mart1_trav12_2.svg"
    make_h37_funnel(h37_svg)
    make_mart1_public_pool(m1_svg)
    print(f"Wrote {h37_svg} and {m1_svg}")


if __name__ == "__main__":
    main()
