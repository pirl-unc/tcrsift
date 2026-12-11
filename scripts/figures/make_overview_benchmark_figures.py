#!/usr/bin/env python3
"""Draw the head-to-head comparison SVG figures from ``benchmarks/head_to_head/results``.

    python scripts/figures/make_overview_benchmark_figures.py

Produces eight single-panel SVGs in ``docs/assets/figures/``:
1. ``h2h_prioritize_auroc.svg`` — clone-level AUROC across 5 human ex vivo cohorts (incl. ``pyucell``).
2. ``h2h_prioritize_cd4_treg.svg`` — CD4 shortlist Treg fraction on Veatch 2022 and Oh 2020.
3. ``h2h_assembly_stitchr.svg`` — construct assembly completion vs ``stitchr`` / ``thimble 1.3.1``.
4. ``h2h_codon_opt_dnachisel.svg`` — synthesis codon optimization & donor codon preservation vs ``DNAChisel 3.2``.
5. ``h2h_db_matching_scirpy.svg`` — held-out VDJdb matching precision, recall, and speed vs ``scirpy 0.22.5``.
6. ``h2h_pgen_olga.svg`` — cross-donor public sharing AUROC and speed vs ``OLGA 1.3.0`` & ``soNNia 0.4.0``.
7. ``h2h_multimer_counts.svg`` — sticky ``KLGGALQAK`` / HIV Gag FPs vs canonical viral clones (incl. ``muon`` DSB).
8. ``h2h_multimer_precision.svg`` — cognate epitope precision on 10x-held-out ``strict_ab`` VDJdb.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from make_figures import AQUA, BLUE, INK, INK2, NEUTRAL, ORANGE, OUT, SURFACE

H2H_RESULTS = Path(__file__).resolve().parents[2] / "benchmarks" / "head_to_head" / "results"


def save_tight(fig, name: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        OUT / f"{name}.svg",
        bbox_inches="tight",
        pad_inches=0.08,
        metadata={"Date": None},
    )
    plt.close(fig)


def percent_axis(ax, axis: str = "x", decimals: int = 0) -> None:
    getattr(ax, f"{axis}axis").set_major_formatter(
        matplotlib.ticker.PercentFormatter(1.0, decimals=decimals)
    )


def h2h_prioritize_figures() -> None:
    """Single-panel AUROC and CD4 Treg shortlist figures across 5 ex vivo cohorts."""
    df = pd.read_csv(H2H_RESULTS / "h2h_prioritize_baselines.csv")

    cohort_order = [
        ("meng_pdac_cd8", "Meng 2023\nPDAC CD8 TIL"),
        ("chiffelle_melanoma_cd8", "Chiffelle 2024\nMelanoma CD8 TIL"),
        ("pulliam_mcc_blood_cd8", "Pulliam 2024\nMCC Blood CD8"),
        ("veatch_melanoma_cd4", "Veatch 2022\nMelanoma CD4 TIL"),
        ("oh_bladder_cd4", "Oh 2020\nBladder CD4 TIL"),
    ]
    method_specs = [
        ("clone_size", "Clone size", NEUTRAL),
        ("raw_CXCL13", "Single-gene CXCL13", ORANGE),
        ("scanpy_score_genes_NeoTCR", "Scanpy score_genes (NeoTCR)", AQUA),
        ("pyucell_NeoTCR", "pyucell UCell (NeoTCR)", "#756bb1"),
        ("scanpy_composite_topk", "Scanpy composite top-K", INK2),
        ("tcrsift", "TCRsift (context preset)", BLUE),
    ]

    # Figure 1: Grouped horizontal bars of AUROC across the 5 cohorts
    fig1, ax1 = plt.subplots(figsize=(7.8, 5.5), constrained_layout=True)
    y_centers = np.arange(len(cohort_order))[::-1]
    bar_h = 0.125
    offsets = np.linspace(2.5 * bar_h, -2.5 * bar_h, len(method_specs))

    for m_idx, (m_key, m_label, color) in enumerate(method_specs):
        vals = []
        ys = []
        for c_idx, (c_key, _) in enumerate(cohort_order):
            sub = df[df["cohort"].eq(c_key)]
            if m_key == "tcrsift":
                row = sub[sub["method"].str.startswith("tcrsift")].iloc[0]
            else:
                row = sub[sub["method"].eq(m_key)].iloc[0]
            vals.append(float(row["auroc"]))
            ys.append(y_centers[c_idx] + offsets[m_idx])
        ax1.barh(
            ys,
            vals,
            height=bar_h * 0.88,
            color=color,
            edgecolor=SURFACE,
            linewidth=0.6,
            label=m_label,
        )
        if m_key == "tcrsift":
            for yv, v in zip(ys, vals):
                ax1.text(
                    v + 0.012,
                    yv,
                    f"{v:.2f}",
                    va="center",
                    ha="left",
                    fontsize=8.3,
                    fontweight="bold",
                    color=BLUE,
                )

    ax1.axvline(0.5, color=INK2, lw=1.0, ls=(0, (4, 3)))
    ax1.set_yticks(y_centers, [lbl for _, lbl in cohort_order])
    ax1.set_xlim(0.0, 0.98)
    ax1.set_xlabel("Clone-level AUROC")
    ax1.set_title("Ex vivo ranking AUROC: raw gene sets vs TCRsift context presets", fontsize=10.0)
    ax1.grid(axis="x", lw=0.6)
    ax1.set_axisbelow(True)
    ax1.spines["left"].set_visible(False)
    ax1.tick_params(axis="y", length=0)
    ax1.legend(
        frameon=False,
        fontsize=8.1,
        loc="upper center",
        bbox_to_anchor=(0.45, -0.14),
        ncol=2,
    )
    save_tight(fig1, "h2h_prioritize_auroc")

    # Figure 2: CD4 Treg shortlist contamination on Veatch 2022 & Oh 2020
    fig2, ax2 = plt.subplots(figsize=(6.8, 4.4), constrained_layout=True)
    cd4_cohorts = [
        ("veatch_melanoma_cd4", "Veatch 2022\nMelanoma CD4 (FOXP3+ Treg)"),
        ("oh_bladder_cd4", "Oh 2020\nBladder CD4 (CD4IL2RAHI Treg)"),
    ]
    xs = np.arange(len(cd4_cohorts))
    bw = 0.13
    b_offsets = np.linspace(-2.5 * bw, 2.5 * bw, len(method_specs))
    ymax = 0.0
    for m_idx, (m_key, m_label, color) in enumerate(method_specs):
        treg_fracs = []
        for c_key, _ in cd4_cohorts:
            sub = df[df["cohort"].eq(c_key)]
            if m_key == "tcrsift":
                row = sub[sub["method"].str.startswith("tcrsift")].iloc[0]
            else:
                row = sub[sub["method"].eq(m_key)].iloc[0]
            tf = float(row["treg_shortlist_fraction"])
            treg_fracs.append(tf)
            ymax = max(ymax, tf)
        ax2.bar(
            xs + b_offsets[m_idx],
            treg_fracs,
            width=bw * 0.9,
            color=color,
            edgecolor=SURFACE,
            linewidth=0.6,
            label=m_label,
        )
        for xv, tf in zip(xs + b_offsets[m_idx], treg_fracs):
            ax2.text(
                xv,
                tf + 0.012,
                f"{tf:.0%}",
                ha="center",
                va="bottom",
                fontsize=8.2,
                fontweight="bold" if m_key == "tcrsift" else "normal",
                color=BLUE if m_key == "tcrsift" else INK,
            )

    percent_axis(ax2, "y", decimals=0)
    ax2.set_xticks(xs, [lbl for _, lbl in cd4_cohorts])
    ax2.set_ylim(0, max(ymax * 1.28, 0.35))
    ax2.set_ylabel("Treg fraction in top-K shortlist (lower is better)")
    ax2.set_title("CD4 shortlist Treg fraction: uncalibrated top-K vs TCRsift --exclude-treg", fontsize=9.8)
    ax2.grid(axis="y", lw=0.6)
    ax2.set_axisbelow(True)
    ax2.legend(frameon=False, fontsize=8.2, loc="upper right")
    save_tight(fig2, "h2h_prioritize_cd4_treg")


def h2h_assembly_and_pgen_figures() -> None:
    """Single-panel construct assembly vs stitchr 1.3.1 and Pgen/Ppost vs OLGA 1.3.0."""
    asm = pd.read_csv(H2H_RESULTS / "h2h_assembly_vs_stitchr.csv")
    pgen = pd.read_csv(H2H_RESULTS / "h2h_pgen_vs_olga.csv")

    # Figure 3: Construct assembly completion rate & variant/error annotations
    fig1, ax1 = plt.subplots(figsize=(7.8, 4.9), constrained_layout=True)
    asm_bars = [
        ("minervina_2022_human_cr6_vdj", "tcrsift_assemble_default", "Minervina CR6\nTCRsift default (donor contig)", BLUE),
        ("minervina_2022_human_cr6_vdj", "stitchr_thimble_v1.3.1", "Minervina CR6\nstitchr 1.3.1 (*01)", NEUTRAL),
        ("fischer_2021_5prime_truncated_human", "tcrsift_assemble_default", "Fischer 5'-trunc\nTCRsift default (auto-rescue)", BLUE),
        ("fischer_2021_5prime_truncated_human", "tcrsift_strict_contig_only", "Fischer 5'-trunc\nTCRsift --no-germline-vdj-fallback", INK2),
        ("fischer_2021_5prime_truncated_human", "stitchr_thimble_v1.3.1", "Fischer 5'-trunc\nstitchr 1.3.1", NEUTRAL),
        ("mouse_cellranger_101_mc38_khatun", "tcrsift_assemble_default_mouse", "Mouse CR\nTCRsift --species mouse", BLUE),
        ("mouse_cellranger_101_mc38_khatun", "stitchr_thimble_v1.3.1_default", "Mouse CR\nstitchr default", ORANGE),
        ("mouse_cellranger_101_mc38_khatun", "stitchr_thimble_v1.3.1_skip_c_checks", "Mouse CR\nstitchr -sc (skip C check)", NEUTRAL),
    ]
    ys = np.arange(len(asm_bars))[::-1]
    rates = []
    notes = []
    colors = []
    labels = []
    for cohort, tool, lbl, col in asm_bars:
        r = asm[asm["cohort"].eq(cohort) & asm["tool"].eq(tool)].iloc[0]
        rate = float(r["complete_rate"])
        rates.append(rate)
        colors.append(col)
        n_tot = int(r["n_clones"])
        head, tail = lbl.split("\n", 1)
        labels.append(f"{head} (n={n_tot})\n{tail}")
        poly = int(r["donor_vdj_polymorphic_clones_preserved"])
        misc = int(r["mismatched_trbc_shipped"])
        if cohort == "minervina_2022_human_cr6_vdj" and tool == "tcrsift_assemble_default" and poly > 0:
            notes.append(f"{rate:.1%} ({poly} donor V-variants kept)")
        elif cohort == "fischer_2021_5prime_truncated_human" and tool == "tcrsift_assemble_default" and poly > 0:
            notes.append(f"{rate:.1%} ({int(r['n_complete'])}/{int(r['n_clones'])}; {poly} V-variants)")
        elif misc > 0:
            notes.append(f"{rate:.1%} ({misc} Trbj/Trbc mismatches)")
        else:
            notes.append(f"{rate:.1%} ({int(r['n_complete'])}/{int(r['n_clones'])})")

    ax1.barh(ys, rates, height=0.64, color=colors, edgecolor=SURFACE, linewidth=0.8)
    for yv, rv, txt, col in zip(ys, rates, notes, colors):
        ax1.text(
            min(rv + 0.015, 1.02),
            yv,
            txt,
            va="center",
            ha="left",
            fontsize=8.2,
            fontweight="bold" if col == BLUE else "normal",
            color=ORANGE if "mismatches" in txt else INK,
        )
    percent_axis(ax1, "x", decimals=0)
    ax1.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax1.set_yticks(ys, labels, fontsize=8.4)
    ax1.set_xlim(0, 1.58)
    ax1.spines["bottom"].set_bounds(0.0, 1.0)
    ax1.set_xlabel("Complete single-chain constructs built")
    ax1.set_title("Construct assembly: TCRsift vs stitchr (thimble 1.3.1)", fontsize=10.2)
    ax1.grid(axis="x", lw=0.6)
    ax1.set_axisbelow(True)
    ax1.spines["left"].set_visible(False)
    ax1.tick_params(axis="y", length=0)
    save_tight(fig1, "h2h_assembly_stitchr")

    # Figure 4: Cross-donor public sharing AUROC & throughput vs OLGA 1.3.0 and soNNia 0.4.0
    fig2, ax2 = plt.subplots(figsize=(7.6, 4.7), constrained_layout=True)
    pgen_cohorts = [
        ("human_blood_donors_1500", "Human blood\n(n=1,500 clones)"),
        ("mouse_khatun_gp66_1781", "Mouse GP66 CD4\n(n=1,781 clones)"),
    ]
    models = [
        ("tcrsift_kmer_pgen_beta", "TCRsift k-mer Pgen", AQUA),
        ("tcrsift_kmer_ppost_beta", "TCRsift k-mer Ppost", BLUE),
        ("olga_exact_vdj_pgen_beta", "OLGA 1.3.0 exact Pgen", NEUTRAL),
        ("sonia_v0.4_ppost_beta", "soNNia 0.4.0 Ppost", ORANGE),
    ]
    xs = np.arange(len(pgen_cohorts))
    bw = 0.19
    offs = [-1.5 * bw, -0.5 * bw, 0.5 * bw, 1.5 * bw]
    for m_idx, (m_key, m_lbl, col) in enumerate(models):
        aucs = []
        spds = []
        r_vals = []
        for c_key, _ in pgen_cohorts:
            r = pgen[pgen["cohort"].eq(c_key) & pgen["model"].eq(m_key)].iloc[0]
            aucs.append(float(r["public_sharing_auroc"]))
            spds.append(float(r["clones_per_sec"]))
            r_vals.append(r["pearson_r_vs_olga_beta"])
        ax2.bar(
            xs + offs[m_idx],
            aucs,
            width=bw * 0.9,
            color=col,
            edgecolor=SURFACE,
            linewidth=0.8,
            label=m_lbl,
        )
        for xv, av, sp, rv in zip(xs + offs[m_idx], aucs, spds, r_vals):
            spd_txt = f"{sp / 1000:.0f}k/s" if sp >= 1000 else f"{sp:.0f}/s"
            extra = f"\n(r={float(rv):.2f})" if m_key == "tcrsift_kmer_pgen_beta" and pd.notna(rv) else ""
            ax2.text(
                xv,
                av + 0.012,
                f"{av:.2f}\n{spd_txt}{extra}",
                ha="center",
                va="bottom",
                fontsize=7.8,
                color=INK,
                linespacing=1.15,
            )

    ax2.axhline(0.5, color=INK2, lw=1.0, ls=(0, (4, 3)))
    ax2.set_xticks(xs, [lbl for _, lbl in pgen_cohorts])
    ax2.set_ylim(0.4, 1.06)
    ax2.set_ylabel("Cross-donor public sharing AUROC")
    ax2.set_title("Publicness AUROC & throughput: TCRsift k-mer vs OLGA 1.3.0 & soNNia 0.4.0", fontsize=9.8)
    ax2.grid(axis="y", lw=0.6)
    ax2.set_axisbelow(True)
    ax2.legend(
        frameon=False,
        fontsize=8.2,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        ncol=2,
    )
    save_tight(fig2, "h2h_pgen_olga")


def h2h_multimer_figures() -> None:
    """Single-panel pMHC multimer clone count and VDJdb precision figures on 10x Donors 1 & 2."""
    df = pd.read_csv(H2H_RESULTS / "h2h_multimer_callers.csv").set_index("caller")
    caller_order = [
        ("10x_per_cell_threshold", "10x per-cell\nthreshold", NEUTRAL),
        ("clr_z3_per_cell", "CLR z >= 3\nper-cell", INK2),
        ("muon_dsb_per_cell", "muon DSB\nper-cell", "#756bb1"),
        ("gmm_bimodal_per_cell", "2-comp GMM\nper-cell", AQUA),
        ("tcrsift_clonal_concordance", "TCRsift clonal\nconcordance", BLUE),
    ]

    xs = np.arange(len(caller_order))
    sticky = [int(df.loc[k, "sticky_KLGGALQAK_fp_clones"]) for k, _, _ in caller_order]
    hiv = [int(df.loc[k, "hiv_gag_fp_clones"]) for k, _, _ in caller_order]
    canon = [int(df.loc[k, "canonical_flu_ebv_cmv_clones"]) for k, _, _ in caller_order]
    precs = [float(df.loc[k, "vdjdb_cognate_precision"]) for k, _, _ in caller_order]

    # Figure 5: Sticky KLGGALQAK / HIV Gag FPs vs canonical viral clones
    fig1, ax1 = plt.subplots(figsize=(7.2, 4.4), constrained_layout=True)
    w = 0.36
    ax1.bar(
        xs - w / 2,
        sticky,
        width=w,
        color=ORANGE,
        edgecolor=SURFACE,
        label="Sticky CMV KLGGALQAK + HIV Gag FPs",
    )
    ax1.bar(xs - w / 2, hiv, bottom=sticky, width=w, color="#8c2d19", edgecolor=SURFACE)
    ax1.bar(
        xs + w / 2,
        canon,
        width=w,
        color=BLUE,
        edgecolor=SURFACE,
        label="Canonical Flu / EBV / CMV clones",
    )
    for x, s, h, c in zip(xs, sticky, hiv, canon):
        tot_fp = s + h
        ax1.text(
            x - w / 2,
            tot_fp + 18,
            f"{tot_fp:,}",
            ha="center",
            va="bottom",
            fontsize=8.4,
            fontweight="bold",
            color=ORANGE,
        )
        ax1.text(x + w / 2, c + 18, f"{c:,}", ha="center", va="bottom", fontsize=8.4, color=BLUE)

    ax1.set_xticks(xs, [lbl for _, lbl, _ in caller_order])
    ax1.set_ylim(0, max(max(s + h for s, h in zip(sticky, hiv)), max(canon)) * 1.18)
    ax1.set_ylabel("Called expanded clones (>=2 cells, Donors 1 + 2)")
    ax1.set_title("Sticky KLGGALQAK / HIV Gag false positives vs canonical viral clones", fontsize=10.0)
    ax1.grid(axis="y", lw=0.6)
    ax1.set_axisbelow(True)
    ax1.legend(frameon=False, fontsize=8.4, loc="upper right")
    save_tight(fig1, "h2h_multimer_counts")

    # Figure 6: Independent cognate precision on 10x-held-out strict_ab VDJdb
    fig2, ax2 = plt.subplots(figsize=(6.8, 4.3), constrained_layout=True)
    bars = ax2.bar(
        xs,
        precs,
        width=0.52,
        color=[col for _, _, col in caller_order],
        edgecolor=SURFACE,
        linewidth=0.9,
    )
    for rect, (k, _, col), pv in zip(bars, caller_order, precs):
        n_ok = int(df.loc[k, "vdjdb_cognate_epitope_concordant"])
        n_m = int(df.loc[k, "vdjdb_strict_matched_clones"])
        exact_p = (n_ok / n_m) if n_m > 0 else pv
        ax2.text(
            rect.get_x() + rect.get_width() / 2,
            pv + 0.015,
            f"{exact_p:.1%}\n({n_ok}/{n_m})",
            ha="center",
            va="bottom",
            fontsize=8.4,
            fontweight="bold" if col == BLUE else "normal",
            color=BLUE if col == BLUE else INK,
        )
    percent_axis(ax2, "y", decimals=0)
    ax2.set_xticks(xs, [lbl for _, lbl, _ in caller_order])
    ax2.set_ylim(0, 1.16)
    ax2.set_ylabel("Cognate epitope precision vs held-out VDJdb")
    ax2.set_title("Cognate precision on 10x-held-out strict_ab VDJdb", fontsize=10.2)
    ax2.grid(axis="y", lw=0.6)
    ax2.set_axisbelow(True)
    save_tight(fig2, "h2h_multimer_precision")


def h2h_db_and_codon_figures() -> None:
    """Single-panel held-out VDJdb matching vs scirpy and codon opt vs DNAChisel."""
    db = pd.read_csv(H2H_RESULTS / "h2h_db_matching_vs_scirpy.csv")
    opt = pd.read_csv(H2H_RESULTS / "h2h_codon_opt_vs_dnachisel.csv")

    # Figure 7: Held-out VDJdb precision & matched clones (Minervina SARS-CoV-2 & 10x Donor 1)
    fig1, ax1 = plt.subplots(figsize=(8.6, 4.7), constrained_layout=True)
    cohorts = [
        ("minervina_2022_sars_cov2_heldout", "Minervina SARS-CoV-2\n(n=4,212 verified clones)"),
        ("tenx_donor1_canonical_viral_heldout", "10x Donor 1 canonical viral\n(n=246 expanded clones)"),
    ]
    methods = [
        ("tcrsift_strict_ab_exact", "TCRsift strict_ab exact", AQUA),
        ("tcrsift_strict_ab_lev1", "TCRsift strict_ab Lev-1", "#5e8ab4"),
        ("scirpy_v0.26_lev1_paired", "scirpy 0.22.5 paired Lev-1", "#756bb1"),
        ("tcrsift_strict_ab_tcrdist_r48", "TCRsift tcrdist r<=48", BLUE),
        ("tcrdist3_v0.3_paired_r48", "tcrdist3 0.3 paired r<=48", "#6f7c85"),
        ("tcrsift_ab_with_partial_exact", "TCRsift ab_with_partial", ORANGE),
    ]
    xs = np.arange(len(cohorts))
    bw = 0.132
    offs = np.linspace(-2.5 * bw, 2.5 * bw, len(methods))
    for m_idx, (m_key, m_lbl, col) in enumerate(methods):
        precs = []
        notes = []
        for c_key, _ in cohorts:
            r = db[db["cohort"].eq(c_key) & db["method"].eq(m_key)].iloc[0]
            precs.append(float(r["cognate_precision"]))
            notes.append(f"{float(r['cognate_precision']):.0%}\n({int(r['n_cognate'])}/{int(r['n_matched'])})\n{float(r['elapsed_sec']):.0f}s")
        ax1.bar(
            xs + offs[m_idx],
            precs,
            width=bw * 0.9,
            color=col,
            edgecolor=SURFACE,
            linewidth=0.8,
            label=m_lbl,
        )
        for xv, pv, txt in zip(xs + offs[m_idx], precs, notes):
            ax1.text(
                xv,
                pv + 0.015,
                txt,
                ha="center",
                va="bottom",
                fontsize=7.1,
                fontweight="bold" if col in (BLUE, "#6f7c85") else "normal",
                color=col if col in (BLUE, "#6f7c85") else INK,
                linespacing=1.1,
            )
    percent_axis(ax1, "y", decimals=0)
    ax1.set_xticks(xs, [lbl for _, lbl in cohorts])
    ax1.set_ylim(0, 1.25)
    ax1.set_ylabel("Cognate precision on held-out VDJdb")
    ax1.set_title("Held-out VDJdb matching precision, hits, and runtime: TCRsift vs scirpy 0.22.5 & tcrdist3 0.3", fontsize=9.6)
    ax1.grid(axis="y", lw=0.6)
    ax1.set_axisbelow(True)
    ax1.legend(
        frameon=False,
        fontsize=7.8,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.17),
        ncol=3,
    )
    save_tight(fig1, "h2h_db_matching_scirpy")

    # Figure 8: Synthesis codon optimization & donor VDJ codon preservation vs DNAChisel
    fig2, ax2 = plt.subplots(figsize=(7.2, 3.6), constrained_layout=True)
    opt_specs = [
        ("tcrsift_focal_opt", "TCRsift focal\n(default)", BLUE),
        ("tcrsift_full_opt", "TCRsift full\nrecode", AQUA),
        ("dnachisel_v3.2", "DNAChisel 3.2\n(CAI + constraints)", NEUTRAL),
    ]
    ys = np.arange(len(opt_specs))[::-1]
    vals = []
    notes = []
    cols = []
    for k, _, col in opt_specs:
        r = opt[opt["tool"].eq(k)].iloc[0]
        v = float(r["mean_donor_vdj_codon_preserved"])
        vals.append(v)
        cols.append(col)
        notes.append(
            f"{v:.1%} donor codons | {int(r['n_restriction_free'])}/46 RE-free | {int(r['n_repeat_lt20'])}/46 repeat<20bp | {float(r['elapsed_sec']):.2f}s"
        )
    ax2.barh(ys, vals, height=0.56, color=cols, edgecolor=SURFACE, linewidth=0.8)
    for yv, vv, txt, col in zip(ys, vals, notes, cols):
        ax2.text(
            vv + 0.02,
            yv,
            txt,
            va="center",
            ha="left",
            fontsize=7.8,
            fontweight="bold" if col == BLUE else "normal",
            color=BLUE if col == BLUE else INK,
        )
    percent_axis(ax2, "x", decimals=0)
    ax2.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax2.set_yticks(ys, [lbl for _, lbl, _ in opt_specs])
    ax2.set_xlim(0, 2.05)
    ax2.spines["bottom"].set_bounds(0.0, 1.0)
    ax2.set_xlabel("Fraction of donor VDJ codons preserved verbatim (46 Minervina constructs)")
    ax2.set_title("Synthesis codon optimization (5 enzymes + homopolymers + repeats + GC): TCRsift vs DNAChisel", fontsize=9.2)
    ax2.grid(axis="x", lw=0.6)
    ax2.set_axisbelow(True)
    ax2.spines["left"].set_visible(False)
    ax2.tick_params(axis="y", length=0)
    save_tight(fig2, "h2h_codon_opt_dnachisel")


def main() -> None:
    h2h_prioritize_figures()
    h2h_assembly_and_pgen_figures()
    h2h_multimer_figures()
    h2h_db_and_codon_figures()
    print(f"Wrote 8 head-to-head SVGs to {OUT}")


if __name__ == "__main__":
    main()
