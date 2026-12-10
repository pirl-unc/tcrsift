#!/usr/bin/env python3
"""Regenerate the explanatory figures used in the documentation.

    python scripts/figures/make_figures.py

Every panel here is drawn from SIMULATED per-cell scores (fixed seed). The
figures illustrate how the selection rule works; they are not measurements of
performance on real samples. The background floors are computed with the same
helper the ``prioritize`` command uses (``signature_background._background_means``)
and the subset tail with the same hypergeometric survival function, so the
pictures track the implementation rather than a re-description of it.
"""

from __future__ import annotations

from collections import deque
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import hypergeom

from tcrsift.signature_background import _background_means

OUT = Path(__file__).resolve().parents[2] / "docs" / "assets" / "figures"

# Classic pre-2023 Nature / eLife / ColorBrewer publication style (pure white ground)
SURFACE = "#ffffff"
INK = "#161616"
INK2 = "#4a4f55"
GRID = "#eaecef"
SPINE = "#222222"
NEUTRAL = "#9aa3ab"
BLUE, ORANGE, AQUA = "#2b5c8f", "#c84b31", "#2a827a"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9.5, "text.color": INK,
    "axes.edgecolor": SPINE, "axes.linewidth": 0.75, "axes.labelcolor": INK,
    "axes.titlesize": 10.2, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": INK, "ytick.color": INK,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 0.75, "ytick.major.width": 0.75,
    "xtick.major.size": 3.2, "ytick.major.size": 3.2,
    "grid.color": GRID, "grid.linewidth": 0.55,
    "svg.fonttype": "none", "svg.hashsalt": "tcrsift-docs",
})


def simulated_cell_scores(n=3000, seed=0):
    """A right-skewed score population: most cells low, a minority high."""
    rng = np.random.default_rng(seed)
    high = rng.random(n) < 0.12
    return np.where(high, rng.normal(1.1, 0.45, n), rng.normal(-0.15, 0.3, n))


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight", pad_inches=0.08, metadata={"Date": None})
    plt.close(fig)


def background_floor():
    """Mean route: the floor a clone must exceed depends on its cell count."""
    cells = simulated_cell_scores()
    matrix = cells[:, None]
    sizes = [2, 3, 5, 8, 12, 20, 35, 60]
    nulls = {n: _background_means(matrix, n, 2000, seed=n)[0][:, 0] for n in sizes}
    floors = {n: float(np.quantile(nulls[n], 0.99, method="higher")) for n in sizes}

    fig1, ax1 = plt.subplots(figsize=(6.4, 3.9), constrained_layout=True)
    fig2, ax2 = plt.subplots(figsize=(6.4, 3.9), constrained_layout=True)
    bins = np.linspace(-1.0, 2.4, 70)
    ax1.hist(cells, bins=bins, color=NEUTRAL, density=True, label="single cells")
    for n, color in ((2, BLUE), (20, ORANGE)):
        ax1.hist(nulls[n], bins=bins, density=True, histtype="step", lw=2, color=color,
                 label=f"means of random {n}-cell groups")
        ax1.axvline(floors[n], color=color, lw=1.2, ls=(0, (4, 3)))
        ax1.text(floors[n] + 0.04, ax1.get_ylim()[1] * (0.42 if n == 2 else 0.6),
                 f"99th pct.\n(n={n})", color=INK2, fontsize=8.5, va="top")
    ax1.set(title="Size-matched empirical null distributions",
            xlabel="Signature score (simulated)", ylabel="Density")
    ax1.set_ylim(0, ax1.get_ylim()[1] * 1.05)
    ax1.legend(frameon=False, fontsize=8.5, loc="upper right")

    ax2.plot(sizes, [floors[n] for n in sizes], color=INK2, lw=2, marker="o", ms=4,
             label="background floor (99th pct.)")
    ax2.fill_between(sizes, [floors[n] for n in sizes], -0.2, color=GRID, lw=0)
    examples = [(2, 1.30, "A"), (5, 0.42, "B"), (20, 0.42, "C"), (60, 0.08, "D")]
    for n, mean, tag in examples:
        passes = mean > floors[n]
        ax2.scatter([n], [mean], s=70, color=AQUA if passes else SURFACE,
                    edgecolor=AQUA if passes else INK2, linewidth=1.8, zorder=3)
        ax2.annotate(f"{tag}: {'above' if passes else 'below'} floor", (n, mean),
                     textcoords="offset points", xytext=(8, 5) if passes else (8, -14),
                     fontsize=8.5, color=INK)
    ax2.set_xscale("log")
    ax2.set_xticks(sizes, [str(n) for n in sizes])
    ax2.minorticks_off()
    ax2.set_ylim(-0.2, 1.45)
    ax2.set(title="99th-percentile mean-route threshold by clone size",
            xlabel="Cells in clone (n)", ylabel="Clone mean score")
    ax2.grid(axis="y", lw=0.6)
    ax2.legend(frameon=False, fontsize=8.5, loc="upper right")
    save(fig1, "background_reference")
    save(fig2, "background_floor")


def subset_evidence():
    """Subset route: 10 of 25 cells high even though the clone mean is ordinary."""
    cells = simulated_cell_scores()
    threshold = float(np.quantile(cells, 0.90, method="higher"))
    total, total_high = len(cells), int((cells > threshold).sum())
    rng = np.random.default_rng(3)
    clone = np.concatenate([rng.normal(1.25, 0.2, 10).clip(threshold + 0.05),
                            rng.normal(-0.45, 0.15, 15)])
    n, k = len(clone), int((clone > threshold).sum())
    floor = float(np.quantile(_background_means(cells[:, None], n, 2000, seed=1)[0][:, 0],
                              0.99, method="higher"))
    tail = hypergeom.sf(k - 1, total, total_high, n)

    fig1, ax1 = plt.subplots(figsize=(6.4, 3.9), constrained_layout=True)
    fig2, ax2 = plt.subplots(figsize=(6.4, 3.9), constrained_layout=True)
    jitter = rng.uniform(-0.28, 0.28, n)
    high = clone > threshold
    ax1.scatter(clone[~high], jitter[~high], s=42, color=NEUTRAL, edgecolor=SURFACE,
                label=f"other cells ({n - k})")
    ax1.scatter(clone[high], jitter[high], s=42, color=BLUE, edgecolor=SURFACE,
                label=f"high-scoring cells ({k})")
    ymax = 0.62
    ax1.axvline(threshold, color=INK2, lw=1.2, ls=(0, (4, 3)))
    ax1.text(threshold + 0.03, ymax, "sample's 90th-pct.\ncell score", fontsize=8.5,
             color=INK2, va="top")
    ax1.axvline(clone.mean(), color=ORANGE, lw=2)
    ax1.text(clone.mean() - 0.03, ymax, f"clone mean\n{clone.mean():.2f}", fontsize=8.5,
             color=INK, va="top", ha="right")
    ax1.axvline(floor, color=INK2, lw=1.2)
    ax1.text(floor + 0.03, -ymax, f"mean-route floor\n(n={n}): {floor:.2f}", fontsize=8.5,
             color=INK2, va="bottom")
    ax1.set_ylim(-0.68, 0.68)
    ax1.set_yticks([])
    ax1.spines["left"].set_visible(False)
    ax1.set(title="Within-clone score distribution (minority-subset route)",
            xlabel="Signature score (simulated)")
    ax1.legend(frameon=False, fontsize=8.5, loc="lower center", ncol=2,
               bbox_to_anchor=(0.5, -0.3))

    ks = np.arange(0, 13)
    pmf = hypergeom.pmf(ks, total, total_high, n)
    ax2.bar(ks, pmf, width=0.72, color=[BLUE if x >= k else NEUTRAL for x in ks])
    ax2.annotate(f"observed k = {k}\nP(X ≥ {k}) = {tail:.1e}", (k, pmf[k]),
                 xytext=(k - 0.4, 0.14), fontsize=9, color=INK, ha="center",
                 arrowprops={"arrowstyle": "-", "color": INK2, "lw": 1})
    ax2.set_xticks(ks)
    ax2.set(title=f"Hypergeometric null distribution of high-scoring cells (n = {n})",
            xlabel=f"High-scoring cells among {n}", ylabel="Probability")
    ax2.grid(axis="y", lw=0.6)
    ax2.set_axisbelow(True)
    save(fig1, "subset_cells")
    save(fig2, "subset_probability")


def round_robin():
    """Priority-tiered budget: horizontal ranked queues feeding a deduplicated shortlist."""
    lists = [
        ("NeoTCR8 mean", ["c1", "c2", "c3", "c4", "c5"], 1),
        ("NeoTCR8 subset", ["c6", "c1"], 1),
        ("MANAscore mean", ["c2", "c7", "c8"], 1),
        ("Proliferation mean", ["c9", "c3", "c10", "c11"], 2),
    ]
    budget = 9
    queues = [deque(clones) for _, clones, _ in lists]
    picked: dict[str, tuple[int, int]] = {}  # clone -> (slot_idx, tier)
    order: dict[tuple[int, str], int] = {}
    shortlist: list[tuple[int, str, int]] = []  # (slot_idx, clone, tier)

    for tier_target in (1, 2):
        idxs = [j for j, (_, _, t) in enumerate(lists) if t == tier_target]
        while len(shortlist) < budget:
            before = len(shortlist)
            for j in idxs:
                q = queues[j]
                while q and q[0] in picked:
                    q.popleft()
                if not q:
                    continue
                clone = q.popleft()
                slot = len(shortlist) + 1
                picked[clone] = (slot, tier_target)
                order[(j, clone)] = slot
                shortlist.append((slot, clone, tier_target))
                if len(shortlist) == budget:
                    break
            if len(shortlist) == before:
                break

    fig, ax = plt.subplots(figsize=(7.6, 3.85), constrained_layout=True)

    # Top: 4 horizontal ranked queues (left = highest ranked)
    row_ys = [3.6, 2.75, 1.9, 0.85]
    # Tier brackets on the far left
    ax.plot([-1.92, -1.92], [1.65, 3.85], color=BLUE, lw=1.2)
    ax.text(-2.02, 2.75, "Tier 1\nreactivity", ha="right", va="center", fontsize=8.0,
            fontweight="bold", color=BLUE, linespacing=1.15)
    ax.plot([-1.92, -1.92], [0.60, 1.10], color=AQUA, lw=1.2)
    ax.text(-2.02, 0.85, "Tier 2\nbackfill", ha="right", va="center", fontsize=8.0,
            fontweight="bold", color=AQUA, linespacing=1.15)

    ax.text(0.0, 4.22, "Rank within qualifying queue (best →)", ha="left", va="bottom",
            fontsize=8.3, color=INK2)

    tile_w, tile_h = 0.72, 0.56
    for j, ((name, clones, tier), ry) in enumerate(zip(lists, row_ys)):
        ax.text(-0.18, ry, name, ha="right", va="center", fontsize=8.6, color=INK)
        for i, clone in enumerate(clones):
            cx = i * 0.92 + 0.36
            slot = order.get((j, clone))
            dup = slot is None and clone in picked
            if slot is not None:
                face = BLUE if tier == 1 else AQUA
                edge = face
                ls = "-"
                txt_col = SURFACE
            elif dup:
                face = SURFACE
                edge = NEUTRAL
                ls = (0, (3, 2))
                txt_col = INK2
            else:
                face = GRID
                edge = GRID
                ls = "-"
                txt_col = INK2

            ax.add_patch(
                plt.Rectangle(
                    (cx - tile_w / 2, ry - tile_h / 2),
                    tile_w,
                    tile_h,
                    facecolor=face,
                    edgecolor=edge,
                    lw=1.2,
                    ls=ls,
                )
            )
            ax.text(cx, ry, clone, ha="center", va="center", fontsize=8.6,
                    fontweight="bold" if slot is not None else "normal", color=txt_col)
            if slot is not None:
                ax.text(cx + tile_w / 2 - 0.05, ry + tile_h / 2 - 0.05, str(slot),
                        ha="right", va="top", fontsize=6.6, color=SURFACE, alpha=0.92)

    # Subtle separator + resulting 9-slot shortlist ribbon at the bottom
    ax.axhline(0.25, xmin=0.04, xmax=0.98, color=GRID, lw=0.9)
    ax.text(-0.18, -0.35, "Final shortlist\n(9 slots)", ha="right", va="center",
            fontsize=8.4, fontweight="bold", color=INK, linespacing=1.15)
    sw, sh = 0.52, 0.50
    for idx, (slot, clone, tier) in enumerate(shortlist):
        sx = idx * 0.58 + 0.26
        face = BLUE if tier == 1 else AQUA
        ax.add_patch(
            plt.Rectangle((sx - sw / 2, -0.35 - sh / 2), sw, sh, facecolor=face, edgecolor="none")
        )
        ax.text(sx, -0.35, clone, ha="center", va="center", fontsize=8.0, fontweight="bold", color=SURFACE)
        ax.text(sx, -0.76, str(slot), ha="center", va="top", fontsize=7.2, color=INK2)

    # Compact legend at bottom
    import matplotlib.patches as mpatches
    handles = [
        mpatches.Patch(facecolor=BLUE, edgecolor="none", label="Selected (Tier 1)"),
        mpatches.Patch(facecolor=AQUA, edgecolor="none", label="Selected (Tier 2 backfill)"),
        mpatches.Patch(facecolor=SURFACE, edgecolor=NEUTRAL, lw=1.2, ls=(0, (3, 2)), label="Skipped (duplicate)"),
        mpatches.Patch(facecolor=GRID, edgecolor=GRID, label="Over budget"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=7.8, loc="lower center",
              bbox_to_anchor=(0.56, -0.14), ncol=4, handlelength=1.2, columnspacing=1.0)

    ax.set_xlim(-2.65, 5.45)
    ax.set_ylim(-1.15, 4.55)
    ax.axis("off")
    ax.set_title("Priority-tiered round-robin slot allocation", pad=6)
    save(fig, "round_robin")


if __name__ == "__main__":
    background_floor()
    subset_evidence()
    round_robin()
    print(f"wrote figures to {OUT}")
