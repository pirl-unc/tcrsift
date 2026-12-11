#!/usr/bin/env python3
"""Render a minimalist pre-2023 Nature/eLife pipeline overview figure for TCRsift.

Writes:
  - docs/assets/figures/tcrsift_pipeline_overview.svg
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[2]
OUT_SVG = ROOT / "docs" / "assets" / "figures" / "tcrsift_pipeline_overview.svg"

INK = "#161616"
INK2 = "#4A4F55"
RULE = "#C8CFD6"
SURFACE = "#FFFFFF"
TINT = "#F7F9FB"
BLUE = "#2B5C8F"
TEAL = "#2A827A"
ORANGE = "#C84B31"
PURPLE = "#756BB1"


def _box(
    ax,
    x: float,
    y: float,
    w: float,
    h: float,
    *,
    title: str,
    lines: list[str],
    accent: str,
    step_num: str | None = None,
    fill: str = SURFACE,
) -> None:
    rect = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.0,rounding_size=0.08",
        facecolor=fill,
        edgecolor=RULE,
        linewidth=1.0,
        zorder=2,
    )
    ax.add_patch(rect)
    # Subtle top accent bar
    bar = FancyBboxPatch(
        (x, y + h - 0.14),
        w,
        0.14,
        boxstyle="round,pad=0.0,rounding_size=0.04",
        facecolor=accent,
        edgecolor="none",
        zorder=3,
    )
    ax.add_patch(bar)
    # Mask bottom corners of accent bar cleanly
    ax.add_patch(
        plt.Rectangle((x, y + h - 0.14), w, 0.06, facecolor=accent, edgecolor="none", zorder=3)
    )
    title_y = y + h - 0.34
    if step_num:
        ax.text(
            x + 0.12,
            title_y,
            step_num,
            ha="left",
            va="center",
            fontsize=7.2,
            fontweight="bold",
            color=accent,
            zorder=4,
        )
        ax.text(
            x + 0.36,
            title_y,
            title,
            ha="left",
            va="center",
            fontsize=8.3,
            fontweight="bold",
            color=INK,
            zorder=4,
        )
    else:
        ax.text(
            x + 0.12,
            title_y,
            title,
            ha="left",
            va="center",
            fontsize=8.3,
            fontweight="bold",
            color=INK,
            zorder=4,
        )
    for idx, line in enumerate(lines):
        ax.text(
            x + 0.12,
            y + h - 0.66 - idx * 0.27,
            line,
            ha="left",
            va="center",
            fontsize=7.3,
            color=INK2,
            zorder=4,
        )


def _arrow(ax, x0: float, y0: float, x1: float, y1: float, color: str = "#6B747E") -> None:
    arr = FancyArrowPatch(
        (x0, y0),
        (x1, y1),
        arrowstyle="-|>,head_length=5,head_width=3.2",
        color=color,
        linewidth=1.15,
        zorder=5,
    )
    ax.add_patch(arr)


def make_figure(out_svg: Path = OUT_SVG) -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig, ax = plt.subplots(figsize=(11.4, 4.35), constrained_layout=False)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.97, bottom=0.03)
    ax.set_xlim(0, 12.6)
    ax.set_ylim(0, 4.75)
    ax.axis("off")

    # Subtle header
    ax.text(
        0.15,
        4.52,
        "TCRsift end-to-end single-cell clonotype prioritization and construct assembly",
        ha="left",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color=INK,
    )

    # Row 1: 3-stage top track (left -> right)
    w, h = 3.72, 1.65
    xs = [0.15, 4.44, 8.73]
    y_top = 2.48
    y_bot = 0.34

    _box(
        ax,
        xs[0],
        y_top,
        w,
        h,
        step_num="1",
        title="Input, QC & Lineage",
        accent=BLUE,
        lines=[
            "• Paired 10x GEX + V(D)J contigs",
            "• Droplet QC (genes, UMIs, mito%)",
            "• Coreceptor voting + presorted CD4 rescue",
            "• Donor-scoped paired CDR3αβ clonotypes",
        ],
    )
    _box(
        ax,
        xs[1],
        y_top,
        w,
        h,
        step_num="2",
        title="Context-Matched Scoring",
        accent=BLUE,
        lines=[
            "• Within-(donor, sample, lineage) CP10K",
            "• Tissue presets: solid TIL, cancer blood,",
            "  resting blood, 16 h restim, expansion",
            "• External ML ingestion (TFiT, PredicTCR)",
        ],
    )
    _box(
        ax,
        xs[2],
        y_top,
        w,
        h,
        step_num="3",
        title="Size-Matched Empirical Nulls",
        accent=TEAL,
        lines=[
            "• Exact or 2,000-draw n-cell random nulls",
            "• Mean route: score > 99th-pct null floor",
            "• Subset route: hypergeometric high-cell tail",
            "• Eliminates tiny-clone variance inflation",
        ],
    )

    # Horizontal arrows top row
    _arrow(ax, xs[0] + w + 0.06, y_top + h / 2, xs[1] - 0.06, y_top + h / 2)
    _arrow(ax, xs[1] + w + 0.06, y_top + h / 2, xs[2] - 0.06, y_top + h / 2)

    # Turn-around connector from Step 3 (top right) -> Step 4 (bottom left) via clean right-to-left guide
    # Better: serpentine right-to-left OR clean vertical drop into 3 bottom stages (left -> right) with a clean routing line!
    # Clean left->right reading order on BOTH rows with a crisp step-down routing line between rows:
    mid_y = 2.24
    ax.plot(
        [xs[2] + w / 2, xs[2] + w / 2, xs[0] + w / 2],
        [y_top - 0.02, mid_y, mid_y],
        color="#6B747E",
        linewidth=1.15,
        zorder=4,
    )
    _arrow(ax, xs[0] + w / 2, mid_y, xs[0] + w / 2, y_bot + h + 0.04)

    # Row 2: 3-stage bottom track (left -> right)
    _box(
        ax,
        xs[0],
        y_bot,
        w,
        h,
        step_num="4",
        title="Confounder & Specificity Audits",
        accent=ORANGE,
        lines=[
            "• Treg exclusion: FOXP3 + IL2RA/RTKN2/IKZF2",
            "• Abundance-weighted chain exclusivity",
            "• Held-out VDJdb/IEDB/CEDAR + native TCRdist",
            "• Clonal multimer concordance + k-mer Ppost",
        ],
    )
    _box(
        ax,
        xs[1],
        y_bot,
        w,
        h,
        step_num="5",
        title="Tiered Slot Budgeting",
        accent=PURPLE,
        lines=[
            "• Tier-1 disease reactivity (e.g., TRTpred,",
            "  TumorReactive, MANAscore, NeoTCR, ML)",
            "• Tier-2 activation backfill (tissue-matched)",
            "• Round-robin across donors + repertoire QC",
        ],
    )
    _box(
        ax,
        xs[2],
        y_bot,
        w,
        h,
        step_num="6",
        title="Native Construct Assembly",
        accent=TEAL,
        fill=TINT,
        lines=[
            "• Full-length β–T2A–α from donor V(D)J contigs",
            "• Preserves donor polymorphisms & leaders",
            "• IMGT germline rescue for 5′-truncated ends",
            "• Focal codon edits (97.8% native kept)",
        ],
    )

    _arrow(ax, xs[0] + w + 0.06, y_bot + h / 2, xs[1] - 0.06, y_bot + h / 2)
    _arrow(ax, xs[1] + w + 0.06, y_bot + h / 2, xs[2] - 0.06, y_bot + h / 2)

    # Subtle bottom footer tag
    ax.text(
        0.15,
        0.10,
        "Auditable outputs:  all_scored_clones.csv  ·  candidate_clones.csv  ·  repertoire_summary.csv  ·  candidate_constructs.fasta / .csv  ·  prioritization.json",
        ha="left",
        va="center",
        fontsize=7.2,
        style="italic",
        color=INK2,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.06, metadata={"Date": None})
    plt.close(fig)
    print(f"Wrote {out_svg}")


if __name__ == "__main__":
    make_figure()
