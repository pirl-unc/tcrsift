#!/usr/bin/env python3
"""Run empirical analyses addressing peer-review questions on cached public cohorts.

Computes and writes JSON + CSV summaries to ``benchmarks/head_to_head/results/``:
1. Component ablation on Meng PDAC & Chiffelle Melanoma (tiered backfill, subset route,
   empirical null, chain exclusivity, donor round-robin, and donor-balanced Scanpy/pyucell).
2. Fixed-budget (K = 25, 50, 100, matched) recovery curves for TCRsift vs Scanpy & pyucell.
3. Per-donor AUROC distributions across multi-patient cohorts + Chiffelle T0 vs T30 p-values.
4. Treg co-marker safety negative control on Fischer 16 h Spike-restimulated CD4+ PBMCs.
5. Empirical ``--external-scores`` demonstration (routing pyucell NeoTCR4 on Veatch CD4+
   and Scanpy NeoTCR8 on Chiffelle CD8+ through TCRsift's empirical-null + Treg + budgeting).
6. Wall-clock runtime & peak RSS scaling of ``tcrsift prioritize`` empirical-null engine
   across ~6k, ~19k, and 100k cells.
"""

from __future__ import annotations

import json
import os
import sys
import time
import tracemalloc
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

CACHE_ROOT = Path(
    os.environ.get("TCRSIFT_BENCH_CACHE", Path.home() / "Library" / "Caches" / "tcrsift_benchmarks")
)
RAW = CACHE_ROOT / "raw"
RUNS = CACHE_ROOT / "runs"
OUT_DIR = HERE / "results"


def _donor_balanced_topk(
    df: pd.DataFrame,
    score_col: str,
    donor_quotas: dict[str, int],
    cell_col: str = "cell_count",
) -> np.ndarray:
    """Pick top-q expanded clones per donor matching TCRsift's exact donor quotas."""
    out = np.zeros(len(df), dtype=bool)
    elig = df[cell_col].to_numpy(dtype=float) >= 2
    scores = df[score_col].to_numpy(dtype=float)
    donors = df["donor"].astype(str).to_numpy()
    for d, q in donor_quotas.items():
        if q <= 0:
            continue
        idx = np.where((donors == str(d)) & elig & np.isfinite(scores))[0]
        if len(idx) == 0:
            continue
        order = sorted(idx, key=lambda i: (float(scores[i]), float(df[cell_col].iloc[i]), -i), reverse=True)
        out[order[: min(q, len(order))]] = True
    return out


def _eval_mask(mask: np.ndarray, pos: np.ndarray, neg: np.ndarray) -> dict:
    tp = int((mask & pos).sum())
    fp = int((mask & neg).sum())
    prec = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    return {
        "k": int(mask.sum()),
        "tp": tp,
        "fp": fp,
        "precision": round(prec, 4) if np.isfinite(prec) else None,
    }


def _bootstrap_auroc_diff_p(
    s1: np.ndarray,
    y1: np.ndarray,
    s2: np.ndarray,
    y2: np.ndarray,
    draws: int = 5000,
    seed: int = 42,
) -> dict:
    from benchmarks.head_to_head.run import auroc

    obs1 = auroc(s1, y1)
    obs2 = auroc(s2, y2)
    diff_obs = obs1 - obs2
    rng = np.random.default_rng(seed)
    p1, n1 = s1[y1], s1[~y1]
    p2, n2 = s2[y2], s2[~y2]
    diffs = np.empty(draws, dtype=float)
    for b in range(draws):
        a1 = auroc(np.concatenate([rng.choice(p1, len(p1)), rng.choice(n1, len(n1))]), np.arange(len(p1) + len(n1)) < len(p1))
        a2 = auroc(np.concatenate([rng.choice(p2, len(p2)), rng.choice(n2, len(n2))]), np.arange(len(p2) + len(n2)) < len(p2))
        diffs[b] = a1 - a2
    # Two-sided bootstrap test against H0: diff == 0
    se = float(np.std(diffs, ddof=1))
    from scipy.stats import norm

    z = abs(diff_obs) / se if se > 0 else 0.0
    p_two = float(2.0 * (1.0 - norm.cdf(z)))
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    return {
        "auroc_t0": round(obs1, 4),
        "auroc_t30": round(obs2, 4),
        "diff": round(diff_obs, 4),
        "diff_ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_two_sided": round(p_two, 4),
    }


def _build_and_calibrate(per_cell: pd.DataFrame, signatures: list[str], draws: int = 2000, seed: int = 0) -> pd.DataFrame:
    from tcrsift.signature_background import calibrate_signature_background

    stratum = ["donor", "sample", "lineage"]
    columns = [f"signature_{name}" for name in signatures]
    df_in = per_cell[[*stratum, "CDR3ab", *columns]].copy()
    groups = df_in.groupby([*stratum, "CDR3ab"], observed=True)
    scores = groups[columns].mean().join(groups.size().rename("cells")).reset_index()
    scores["frequency"] = scores["cells"] / scores.groupby(stratum)["cells"].transform("sum")
    for col in columns:
        scores[f"{col}_percentile"] = scores.groupby(stratum)[col].rank(method="average", pct=True)
    scores, _ = calibrate_signature_background(scores, df_in, signatures, quantile=0.99, draws=draws, seed=seed)
    return scores


def run_ablations_and_fixed_k() -> dict:
    from benchmarks.head_to_head.run import (
        _pyucell_score_harmonized,
        _scanpy_score_genes_harmonized,
        _topk_mask_among_expanded,
        auroc,
    )
    from benchmarks.public_til.run import any_pass, chiffelle_labels, meng_cells, meng_scores
    from tcrsift.annotate_tcrs import prism_deflate_scores
    from tcrsift.loader import load_samples
    from tcrsift.phenotype import phenotype_cells
    from tcrsift.prioritize import (
        BACKFILL_CONTEXT_SIGNATURES,
        PRIORITY_CONTEXT_SIGNATURES,
        QC_DEFAULTS,
        REGISTRY,
        PrioritizeConfig,
        filter_cells,
        resolve_signatures,
        select_round_robin,
        signature_pass_mask,
    )
    from tcrsift.sample_sheet import load_sample_sheet
    from tcrsift.til_prioritize import _score_within_samples

    results: dict = {"ablation": {}, "fixed_k": {}, "external_scores_demo": {}, "per_donor_auroc": {}}
    sigs_cd8 = resolve_signatures("solid-tumor", "cd8")
    prio_cd8 = PRIORITY_CONTEXT_SIGNATURES["solid-tumor"]
    bf_cd8 = BACKFILL_CONTEXT_SIGNATURES["solid-tumor"]

    # =========================================================================
    # 1. MENG PDAC
    # =========================================================================
    t0 = time.perf_counter()
    tracemalloc.start()
    adata_m = meng_cells(RAW / "public_til")
    for s in sigs_cd8:
        adata_m.obs[f"signature_{s}"] = _score_within_samples(adata_m, s)
    m_scores = meng_scores(adata_m, sigs_cd8)
    _, peak_m = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    meng_elapsed = time.perf_counter() - t0

    adata_m.obs["sc_neotcr8"] = _scanpy_score_genes_harmonized(
        adata_m, REGISTRY["NeoTCR8"].genes_up, "sc_neotcr8", REGISTRY["NeoTCR8"].genes_down
    )
    adata_m.obs["uc_neotcr8"] = _pyucell_score_harmonized(
        adata_m, REGISTRY["NeoTCR8"].genes_up, "uc_neotcr8", REGISTRY["NeoTCR8"].genes_down
    )
    extra_m = (
        adata_m.obs.groupby(["donor", "sample", "lineage", "CDR3ab"], observed=True)[["sc_neotcr8", "uc_neotcr8"]]
        .mean()
        .reset_index()
    )
    m_scores = m_scores.merge(extra_m, on=["donor", "sample", "lineage", "CDR3ab"], how="left")
    m_scores["cell_count"] = m_scores["cells"]
    pos_m = m_scores["label"].eq("TR").to_numpy()
    neg_m = m_scores["label"].eq("NTR").to_numpy()

    def _run_meng_variant(
        *,
        max_clones: int = 200,
        evidence: str = "either",
        priority_sigs=prio_cd8,
        backfill_sigs=bf_cd8,
        use_empirical_null: bool = True,
        use_chain_excl: bool = True,
        pooled_no_rr: bool = False,
        only_sigs: list[str] | None = None,
    ) -> tuple[np.ndarray, pd.DataFrame]:
        ms = m_scores.copy()
        sigs_use = only_sigs if only_sigs is not None else sigs_cd8
        if not use_empirical_null:
            # Ablate size-matched empirical null: pure percentile >= 0.90 & score > 0 (mean route only)
            for s in sigs_use:
                col = f"signature_{s}"
                ms[f"{col}_noise_floor"] = 0.0
            evidence = "mean"
        if not use_chain_excl:
            for c in list(ms.columns):
                if c.endswith("_prism"):
                    base = c[: -len("_prism")]
                    if base in ms.columns:
                        ms[c] = ms[base]
        mc = ms[["donor", "CDR3ab", "label", "cells", "cell_count", "frequency"]].copy()
        if priority_sigs is None:
            act = sigs_use
        else:
            act = [*(s for s in priority_sigs if s in sigs_use), *(s for s in (backfill_sigs or ()) if s in sigs_use)]
        mc["eligible_for_review"] = mc["cells"].ge(2) & mc["frequency"].ge(0.001) & any_pass(ms, act, evidence=evidence)
        if pooled_no_rr:
            # Rank all eligible clones globally by mean percentile across active Tier-1 sigs (no donor round-robin)
            t1 = [s for s in (priority_sigs or sigs_use) if s in sigs_use]
            ms["_global"] = ms[[f"signature_{s}_percentile" for s in t1]].mean(axis=1)
            elig_idx = np.where(mc["eligible_for_review"].to_numpy(dtype=bool))[0]
            order = sorted(elig_idx, key=lambda i: (float(ms["_global"].iloc[i]), float(ms["cells"].iloc[i])), reverse=True)
            mask = np.zeros(len(ms), dtype=bool)
            mask[order[: min(max_clones, len(order))]] = True
            return mask, mc
        picked = select_round_robin(
            mc,
            ms,
            sigs_use,
            max_clones=max_clones,
            evidence=evidence,
            priority_signatures=priority_sigs,
            backfill_signatures=backfill_sigs,
        )
        mask = (
            picked.set_index(["donor", "CDR3ab"])
            .loc[pd.MultiIndex.from_frame(m_scores[["donor", "CDR3ab"]]), "selected_for_review"]
            .to_numpy(dtype=bool)
        )
        return mask, picked

    full_m, _ = _run_meng_variant(max_clones=200)
    k_m = int(full_m.sum())
    donor_quotas_m = m_scores.loc[full_m, "donor"].astype(str).value_counts().to_dict()

    meng_abl = {
        "full_tcrsift": _eval_mask(full_m, pos_m, neg_m),
        "no_tiered_backfill_flat": _eval_mask(_run_meng_variant(max_clones=k_m, priority_sigs=None, backfill_sigs=None)[0], pos_m, neg_m),
        "no_subset_route_mean_only": _eval_mask(_run_meng_variant(max_clones=k_m, evidence="mean")[0], pos_m, neg_m),
        "no_empirical_null_rank_only": _eval_mask(_run_meng_variant(max_clones=k_m, use_empirical_null=False)[0], pos_m, neg_m),
        "no_donor_round_robin_pooled": _eval_mask(_run_meng_variant(max_clones=k_m, pooled_no_rr=True)[0], pos_m, neg_m),
        "tier1_only_single_TumorReactive": _eval_mask(_run_meng_variant(max_clones=k_m, only_sigs=["TumorReactive"], priority_sigs=("TumorReactive",), backfill_sigs=())[0], pos_m, neg_m),
        "scanpy_NeoTCR8_pooled": _eval_mask(_topk_mask_among_expanded(m_scores, "sc_neotcr8", k_m), pos_m, neg_m),
        "scanpy_NeoTCR8_donor_balanced": _eval_mask(_donor_balanced_topk(m_scores, "sc_neotcr8", donor_quotas_m), pos_m, neg_m),
        "pyucell_NeoTCR8_pooled": _eval_mask(_topk_mask_among_expanded(m_scores, "uc_neotcr8", k_m), pos_m, neg_m),
        "pyucell_NeoTCR8_donor_balanced": _eval_mask(_donor_balanced_topk(m_scores, "uc_neotcr8", donor_quotas_m), pos_m, neg_m),
    }
    results["ablation"]["meng_pdac"] = meng_abl

    # Fixed-K Meng
    meng_fk = {}
    for K in (25, 50, 100, k_m):
        mk_tcr, _ = _run_meng_variant(max_clones=K)
        dq = m_scores.loc[mk_tcr, "donor"].astype(str).value_counts().to_dict()
        meng_fk[str(K)] = {
            "tcrsift": _eval_mask(mk_tcr, pos_m, neg_m),
            "scanpy_NeoTCR8": _eval_mask(_topk_mask_among_expanded(m_scores, "sc_neotcr8", K), pos_m, neg_m),
            "scanpy_donor_balanced": _eval_mask(_donor_balanced_topk(m_scores, "sc_neotcr8", dq), pos_m, neg_m),
            "pyucell_NeoTCR8": _eval_mask(_topk_mask_among_expanded(m_scores, "uc_neotcr8", K), pos_m, neg_m),
        }
    results["fixed_k"]["meng_pdac"] = meng_fk

    # Per-donor AUROC Meng
    per_d_m = []
    for d, grp in m_scores.groupby("donor"):
        g_pos = grp["label"].eq("TR").to_numpy()
        g_neg = grp["label"].eq("NTR").to_numpy()
        if g_pos.sum() >= 2 and g_neg.sum() >= 2:
            sub = grp[g_pos | g_neg]
            y = sub["label"].eq("TR").to_numpy()
            per_d_m.append({
                "donor": str(d),
                "n_pos": int(y.sum()),
                "n_neg": int((~y).sum()),
                "TumorReactive": round(auroc(sub["signature_TumorReactive_percentile"].to_numpy(), y), 4),
                "clone_size": round(auroc(sub["size_percentile"].to_numpy(), y), 4),
            })
    results["per_donor_auroc"]["meng_pdac"] = per_d_m

    # =========================================================================
    # 2. CHIFFELLE MELANOMA BASELINE CD8+ TIL
    # =========================================================================
    ch_sheet_path = RUNS / "public_til" / "chiffelle_tumor.csv"
    ch_out = RUNS / "public_til" / "chiffelle_default"
    ch_labels = chiffelle_labels(RAW / "public_til")
    sheet_ch = load_sample_sheet(ch_sheet_path)
    adata_ch = load_samples(sheet_ch, **QC_DEFAULTS, verbose=False, show_progress=False)
    adata_ch.obs_names_make_unique()
    adata_ch = phenotype_cells(adata_ch, min_cd3_reads=3, verbose=False, show_progress=False)
    adata_ch, _, _ = filter_cells(adata_ch, PrioritizeConfig(sample_sheet=ch_sheet_path, output_dir=ch_out, context="solid-tumor"))
    sc.pp.normalize_total(adata_ch, target_sum=10_000)
    sc.pp.log1p(adata_ch)
    adata_ch.obs["donor"] = adata_ch.obs["patient_id"].astype(str)
    adata_ch.obs["sc_neotcr8"] = _scanpy_score_genes_harmonized(
        adata_ch, REGISTRY["NeoTCR8"].genes_up, "sc_neotcr8", REGISTRY["NeoTCR8"].genes_down
    )
    adata_ch.obs["uc_neotcr8"] = _pyucell_score_harmonized(
        adata_ch, REGISTRY["NeoTCR8"].genes_up, "uc_neotcr8", REGISTRY["NeoTCR8"].genes_down
    )

    # Time empirical null calibration on Chiffelle CD8 (~18.8k cells)
    lin_col_ch = "lineage" if "lineage" in adata_ch.obs.columns else ("Tcell_type_simple" if "Tcell_type_simple" in adata_ch.obs.columns else None)
    ch_lin_vals = adata_ch.obs[lin_col_ch].astype(str) if lin_col_ch else pd.Series("cd8", index=adata_ch.obs.index)
    t1 = time.perf_counter()
    tracemalloc.start()
    for s in sigs_cd8:
        adata_ch.obs[f"signature_{s}"] = _score_within_samples(adata_ch, s)
    _ = _build_and_calibrate(
        adata_ch.obs.assign(lineage=ch_lin_vals),
        sigs_cd8,
        draws=2000,
        seed=42,
    )
    _, peak_ch = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    ch_elapsed = time.perf_counter() - t1
    print(f"[timing] Chiffelle ({adata_ch.n_obs} cells): {ch_elapsed:.2f}s, peak {peak_ch/1e6:.1f} MB", flush=True)

    ch_clones = pd.read_csv(ch_out / "all_scored_clones.csv", low_memory=False)
    ch_clones["donor"] = ch_clones["donor"].astype(str)
    ch_clones["size_percentile"] = ch_clones.groupby("donor")["cell_count"].rank(pct=True)
    ch_cell_agg = (
        adata_ch.obs.groupby(["donor", "CDR3ab"], observed=True)[["sc_neotcr8", "uc_neotcr8"]]
        .mean()
        .reset_index()
    )
    ch_tab = ch_clones.merge(ch_cell_agg, on=["donor", "CDR3ab"], how="left")
    ch_labels_clean = ch_labels[["donor", "CDR3_beta", "label"]].copy()
    ch_labels_clean["donor"] = ch_labels_clean["donor"].astype(str)
    ch_tab = ch_tab.merge(ch_labels_clean, on=["donor", "CDR3_beta"], how="left")
    ch_tab["label"] = ch_tab["label"].fillna("untested")
    ch_cal_scores = pd.read_csv(ch_out / "clone_sample_scores.csv", low_memory=False)
    if "donor" in ch_cal_scores.columns:
        ch_cal_scores["donor"] = ch_cal_scores["donor"].astype(str)
    if "chain_exclusivity" not in ch_tab.columns:
        ch_tab = prism_deflate_scores(ch_tab, [], donor_col="donor")

    pos_ch = ch_tab["label"].eq("TR").to_numpy()
    neg_ch = ch_tab["label"].eq("NTR").to_numpy()
    sel_tcr_ch = ch_tab["selected_for_review"].astype(bool).to_numpy()
    k_ch = int(sel_tcr_ch.sum())
    donor_quotas_ch = ch_tab.loc[sel_tcr_ch, "donor"].astype(str).value_counts().to_dict()

    def _run_ch_variant(
        *,
        max_clones: int = 200,
        evidence: str = "either",
        priority_sigs=prio_cd8,
        backfill_sigs=bf_cd8,
        use_empirical_null: bool = True,
        use_chain_excl: bool = True,
        pooled_no_rr: bool = False,
        only_sigs: list[str] | None = None,
    ) -> np.ndarray:
        cs = ch_cal_scores.copy()
        sigs_use = only_sigs if only_sigs is not None else sigs_cd8
        if not use_empirical_null:
            for s in sigs_use:
                col = f"signature_{s}"
                if f"{col}_noise_floor" in cs.columns:
                    cs[f"{col}_noise_floor"] = 0.0
            evidence = "mean"
        if not use_chain_excl:
            for c in list(cs.columns):
                if "_prism_" in c or c.endswith("_prism"):
                    cs = cs.drop(columns=[c])
        cc = ch_tab[["donor", "CDR3ab", "cell_count", "max_frequency"]].copy()
        if priority_sigs is None:
            act = sigs_use
        else:
            act = [*(s for s in priority_sigs if s in sigs_use), *(s for s in (backfill_sigs or ()) if s in sigs_use)]
        pass_keys = set()
        for s in act:
            m = signature_pass_mask(cs, s, evidence=evidence)
            for d, c in zip(cs.loc[m, "donor"], cs.loc[m, "CDR3ab"]):
                pass_keys.add((str(d), str(c)))
        not_excluded = (
            ch_tab["excluded_reason"].fillna("").astype(str).eq("")
            if "excluded_reason" in ch_tab.columns
            else pd.Series(True, index=ch_tab.index)
        )
        cc["eligible_for_review"] = (
            cc["cell_count"].ge(2)
            & cc["max_frequency"].ge(0.001)
            & not_excluded.to_numpy(dtype=bool)
            & pd.Series([(str(d), str(c)) in pass_keys for d, c in zip(cc["donor"], cc["CDR3ab"])])
        )
        if pooled_no_rr:
            t1 = [s for s in (priority_sigs or sigs_use) if s in sigs_use]
            pcols = [f"signature_{s}_percentile_max" for s in t1 if f"signature_{s}_percentile_max" in ch_tab.columns]
            gscore = ch_tab[pcols].mean(axis=1).to_numpy(dtype=float)
            elig_idx = np.where(cc["eligible_for_review"].to_numpy(dtype=bool))[0]
            order = sorted(elig_idx, key=lambda i: (gscore[i], float(cc["cell_count"].iloc[i])), reverse=True)
            mask = np.zeros(len(ch_tab), dtype=bool)
            mask[order[: min(max_clones, len(order))]] = True
            return mask
        picked = select_round_robin(
            cc,
            cs,
            sigs_use,
            max_clones=max_clones,
            evidence=evidence,
            priority_signatures=priority_sigs,
            backfill_signatures=backfill_sigs,
        )
        return (
            picked.set_index(["donor", "CDR3ab"])
            .loc[pd.MultiIndex.from_frame(ch_tab[["donor", "CDR3ab"]]), "selected_for_review"]
            .to_numpy(dtype=bool)
        )

    ch_abl = {
        "full_tcrsift": _eval_mask(sel_tcr_ch, pos_ch, neg_ch),
        "no_tiered_backfill_flat": _eval_mask(_run_ch_variant(max_clones=k_ch, priority_sigs=None, backfill_sigs=None), pos_ch, neg_ch),
        "no_subset_route_mean_only": _eval_mask(_run_ch_variant(max_clones=k_ch, evidence="mean"), pos_ch, neg_ch),
        "no_empirical_null_rank_only": _eval_mask(_run_ch_variant(max_clones=k_ch, use_empirical_null=False), pos_ch, neg_ch),
        "no_chain_exclusivity": _eval_mask(_run_ch_variant(max_clones=k_ch, use_chain_excl=False), pos_ch, neg_ch),
        "no_donor_round_robin_pooled": _eval_mask(_run_ch_variant(max_clones=k_ch, pooled_no_rr=True), pos_ch, neg_ch),
        "tier1_only_single_TumorReactive": _eval_mask(_run_ch_variant(max_clones=k_ch, only_sigs=["TumorReactive"], priority_sigs=("TumorReactive",), backfill_sigs=()), pos_ch, neg_ch),
        "scanpy_NeoTCR8_pooled": _eval_mask(_topk_mask_among_expanded(ch_tab, "sc_neotcr8", k_ch), pos_ch, neg_ch),
        "scanpy_NeoTCR8_donor_balanced": _eval_mask(_donor_balanced_topk(ch_tab, "sc_neotcr8", donor_quotas_ch), pos_ch, neg_ch),
        "pyucell_NeoTCR8_pooled": _eval_mask(_topk_mask_among_expanded(ch_tab, "uc_neotcr8", k_ch), pos_ch, neg_ch),
        "pyucell_NeoTCR8_donor_balanced": _eval_mask(_donor_balanced_topk(ch_tab, "uc_neotcr8", donor_quotas_ch), pos_ch, neg_ch),
    }
    results["ablation"]["chiffelle_melanoma"] = ch_abl

    # Fixed-K Chiffelle
    ch_fk = {}
    for K in (25, 50, 100, k_ch):
        mk_tcr = _run_ch_variant(max_clones=K)
        dq = ch_tab.loc[mk_tcr, "donor"].astype(str).value_counts().to_dict()
        ch_fk[str(K)] = {
            "tcrsift": _eval_mask(mk_tcr, pos_ch, neg_ch),
            "scanpy_NeoTCR8": _eval_mask(_topk_mask_among_expanded(ch_tab, "sc_neotcr8", K), pos_ch, neg_ch),
            "scanpy_donor_balanced": _eval_mask(_donor_balanced_topk(ch_tab, "sc_neotcr8", dq), pos_ch, neg_ch),
            "pyucell_NeoTCR8": _eval_mask(_topk_mask_among_expanded(ch_tab, "uc_neotcr8", K), pos_ch, neg_ch),
        }
    results["fixed_k"]["chiffelle_melanoma"] = ch_fk

    # Per-donor AUROC Chiffelle
    per_d_ch = []
    for d, grp in ch_tab.groupby("donor"):
        g_pos = grp["label"].eq("TR").to_numpy()
        g_neg = grp["label"].eq("NTR").to_numpy()
        if g_pos.sum() >= 2 and g_neg.sum() >= 2:
            sub = grp[g_pos | g_neg]
            y = sub["label"].eq("TR").to_numpy()
            per_d_ch.append({
                "donor": str(d),
                "n_pos": int(y.sum()),
                "n_neg": int((~y).sum()),
                "TumorReactive": round(auroc(sub["signature_TumorReactive_percentile_max"].to_numpy(), y), 4),
                "clone_size": round(auroc(sub["size_percentile"].to_numpy(), y), 4),
            })
    results["per_donor_auroc"]["chiffelle_melanoma"] = per_d_ch

    # External-scores demo 1: route Scanpy NeoTCR8 (external score!) through TCRsift's empirical-null + donor round-robin on Chiffelle!
    adata_ch_ext = adata_ch.obs.assign(
        lineage=ch_lin_vals,
        signature_ExtScanpyNeoTCR8=adata_ch.obs["sc_neotcr8"].to_numpy(dtype=float),
    )
    ext_ch_cal = _build_and_calibrate(
        adata_ch_ext,
        ["ExtScanpyNeoTCR8"],
        draws=2000,
        seed=42,
    )
    ext_pass = set(
        zip(
            ext_ch_cal.loc[signature_pass_mask(ext_ch_cal, "ExtScanpyNeoTCR8", evidence="either"), "donor"].astype(str),
            ext_ch_cal.loc[signature_pass_mask(ext_ch_cal, "ExtScanpyNeoTCR8", evidence="either"), "CDR3ab"].astype(str),
        )
    )
    cc_ext = ch_tab[["donor", "CDR3ab", "cell_count", "max_frequency"]].copy()
    cc_ext["eligible_for_review"] = (
        cc_ext["cell_count"].ge(2)
        & cc_ext["max_frequency"].ge(0.001)
        & pd.Series([(str(d), str(c)) in ext_pass for d, c in zip(cc_ext["donor"], cc_ext["CDR3ab"])])
    )
    picked_ext_ch = select_round_robin(
        cc_ext,
        ext_ch_cal,
        ["ExtScanpyNeoTCR8"],
        max_clones=k_ch,
        evidence="either",
        priority_signatures=("ExtScanpyNeoTCR8",),
        backfill_signatures=(),
    )
    mask_ext_ch = (
        picked_ext_ch.set_index(["donor", "CDR3ab"])
        .loc[pd.MultiIndex.from_frame(ch_tab[["donor", "CDR3ab"]]), "selected_for_review"]
        .to_numpy(dtype=bool)
    )
    k_ext_ch = int(mask_ext_ch.sum())
    results["external_scores_demo"]["chiffelle_scanpy_neotcr8"] = {
        "raw_scanpy_topk_at_matched_k": _eval_mask(_topk_mask_among_expanded(ch_tab, "sc_neotcr8", k_ext_ch), pos_ch, neg_ch),
        "external_score_in_tcrsift": _eval_mask(mask_ext_ch, pos_ch, neg_ch),
    }

    # =========================================================================
    # 3. VEATCH CD4: EXTERNAL SCORE DEMO (pyucell NeoTCR4 routed through TCRsift --exclude-treg)
    # =========================================================================
    vroot = RAW / "public_blood_cd4" / "veatch"
    v_parts = []
    for pat in ("X197", "X198", "X205", "X422"):
        pdir = vroot / pat
        vdf = pd.read_csv(next(pdir.glob("*VDJ*")))
        vdf = vdf[
            vdf["TCRVb?"].eq(True)
            & vdf["Cell_Type_Experimental"].isin(["T_CD4_memory", "T_CD4_naive"])
            & vdf["TCR_Beta_Delta_CDR3_Translation_Dominant"].notna()
        ].copy()
        if "sample" in vdf.columns:
            vdf = vdf[~vdf["sample"].isin(["Multiplet", "Undetermined"])].copy()
            if pat == "X198":
                vdf = vdf[vdf["sample"].eq("8_26_main_harvest")].copy()
                vdf["sample_id"] = "X198_tumor"
            else:
                vdf["sample_id"] = pat + "_" + vdf["sample"].astype(str)
        else:
            vdf["sample_id"] = f"{pat}_tumor"
        gdf = pd.read_csv(next(pdir.glob("*MolsPerCell*")))
        mrna_cols = [c for c in gdf.columns if c != "Cell_Index" and not c.endswith("|pAbO")]
        mrna_genes = [c.split("|")[0].strip() for c in mrna_cols]
        joined = vdf.merge(gdf, on="Cell_Index", how="inner")
        X = sp.csr_matrix(joined[mrna_cols].to_numpy(dtype=float))
        fox_col = next((c for c, g in zip(mrna_cols, mrna_genes) if g.upper() == "FOXP3"), None)
        fox_pos = (joined[fox_col].to_numpy(dtype=float) > 0) if fox_col else np.zeros(len(joined), dtype=bool)
        is_neo = (
            joined["CD4_neo"].eq(1.0).to_numpy()
            if "CD4_neo" in joined.columns
            else joined["Neoantigen"].notna().to_numpy()
        )
        obs = pd.DataFrame(
            {
                "donor": pat,
                "sample": joined["sample_id"].to_numpy(),
                "lineage": "cd4",
                "CDR3ab": joined["TCR_Beta_Delta_CDR3_Translation_Dominant"].astype(str).str.strip().to_numpy(),
                "is_neo": is_neo,
                "foxp3_pos": fox_pos.astype(float),
            },
            index=[f"{pat}_{cid}" for cid in joined["Cell_Index"]],
        )
        part = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=mrna_genes))
        part.var_names_make_unique()
        sc.pp.normalize_total(part, target_sum=10_000)
        sc.pp.log1p(part)
        v_parts.append(part)
    v_full = ad.concat(v_parts, join="inner")
    v_full.obs["signature_ExtUCellNeoTCR4"] = _pyucell_score_harmonized(
        v_full, REGISTRY["NeoTCR4"].genes_up, "uc_neotcr4", REGISTRY["NeoTCR4"].genes_down
    )
    v_cal = _build_and_calibrate(
        v_full.obs,
        ["ExtUCellNeoTCR4"],
        draws=2000,
        seed=42,
    )
    v_clones = (
        v_full.obs.groupby(["donor", "CDR3ab"], observed=True)
        .agg(
            cell_count=("lineage", "size"),
            is_neo=("is_neo", "any"),
            foxp3_frac=("foxp3_pos", "mean"),
            uc_neotcr4=("signature_ExtUCellNeoTCR4", "mean"),
        )
        .reset_index()
    )
    v_clones["is_treg"] = v_clones["foxp3_frac"] >= 0.5
    v_pass = set(
        zip(
            v_cal.loc[signature_pass_mask(v_cal, "ExtUCellNeoTCR4", evidence="either"), "donor"].astype(str),
            v_cal.loc[signature_pass_mask(v_cal, "ExtUCellNeoTCR4", evidence="either"), "CDR3ab"].astype(str),
        )
    )
    v_clones["eligible_for_review"] = (
        v_clones["cell_count"].ge(2)
        & (~v_clones["is_treg"])
        & pd.Series([(str(d), str(c)) in v_pass for d, c in zip(v_clones["donor"], v_clones["CDR3ab"])])
    )
    v_picked = select_round_robin(
        v_clones,
        v_cal,
        ["ExtUCellNeoTCR4"],
        max_clones=87,
        evidence="either",
        priority_signatures=("ExtUCellNeoTCR4",),
        backfill_signatures=(),
    )
    mask_v_ext = (
        v_picked.set_index(["donor", "CDR3ab"])
        .loc[pd.MultiIndex.from_frame(v_clones[["donor", "CDR3ab"]]), "selected_for_review"]
        .to_numpy(dtype=bool)
    )
    k_v = int(mask_v_ext.sum())
    mask_v_raw = _topk_mask_among_expanded(v_clones, "uc_neotcr4", k_v)
    results["external_scores_demo"]["veatch_pyucell_neotcr4"] = {
        "k": k_v,
        "raw_pyucell_neo": int((mask_v_raw & v_clones["is_neo"].to_numpy()).sum()),
        "raw_pyucell_treg": int((mask_v_raw & v_clones["is_treg"].to_numpy()).sum()),
        "raw_pyucell_treg_frac": round(float((mask_v_raw & v_clones["is_treg"].to_numpy()).sum() / max(k_v, 1)), 4),
        "tcrsift_ext_neo": int((mask_v_ext & v_clones["is_neo"].to_numpy()).sum()),
        "tcrsift_ext_treg": int((mask_v_ext & v_clones["is_treg"].to_numpy()).sum()),
        "tcrsift_ext_treg_frac": round(float((mask_v_ext & v_clones["is_treg"].to_numpy()).sum() / max(k_v, 1)), 4),
    }

    # Per-donor AUROC Veatch (non-Treg untested vs CD4_neo, matching Fig 3)
    per_d_v = []
    for d, grp in v_clones[~v_clones["is_treg"] & (v_clones["cell_count"] >= 2)].groupby("donor"):
        y = grp["is_neo"].to_numpy()
        if y.sum() >= 2 and (~y).sum() >= 2:
            per_d_v.append({
                "donor": str(d),
                "n_pos": int(y.sum()),
                "n_neg": int((~y).sum()),
                "uc_neotcr4": round(auroc(grp["uc_neotcr4"].to_numpy(), y), 4),
                "clone_size": round(auroc(grp["cell_count"].to_numpy(), y), 4),
            })
    results["per_donor_auroc"]["veatch_melanoma_cd4"] = per_d_v

    # =========================================================================
    # 4. CHIFFELLE T0 vs T30 FORMAL P-VALUES
    # =========================================================================
    t0_df = pd.read_csv(RUNS / "public_blood_cd4" / "chiffelle_T0_pre_ACT" / "all_scored_clones.csv", low_memory=False)
    t30_df = pd.read_csv(RUNS / "public_blood_cd4" / "chiffelle_T30_post_ACT" / "all_scored_clones.csv", low_memory=False)
    t0_df["donor"] = t0_df["donor"].astype(str)
    t30_df["donor"] = t30_df["donor"].astype(str)
    t0_df = t0_df.merge(ch_labels_clean, on=["donor", "CDR3_beta"], how="left")
    t30_df = t30_df.merge(ch_labels_clean, on=["donor", "CDR3_beta"], how="left")
    t0_df["label"] = t0_df["label"].fillna("untested")
    t30_df["label"] = t30_df["label"].fillna("untested")
    t0_lab = t0_df[t0_df["label"].isin(["TR", "NTR"])].copy()
    t30_lab = t30_df[t30_df["label"].isin(["TR", "NTR"])].copy()
    y0 = t0_lab["label"].eq("TR").to_numpy()
    y30 = t30_lab["label"].eq("TR").to_numpy()
    act_pvals = {}
    for sig_col, label in (
        ("signature_TumorReactive_percentile_max", "TumorReactive"),
        ("signature_NeoTCR8_percentile_max", "NeoTCR8"),
        ("signature_AntigenExperienced_percentile_max", "AntigenExperienced"),
        ("signature_Differentiated_percentile_max", "Differentiated"),
        ("signature_Cytolytic_percentile_max", "Cytolytic"),
    ):
        if sig_col in t0_lab.columns and sig_col in t30_lab.columns:
            act_pvals[label] = _bootstrap_auroc_diff_p(
                t0_lab[sig_col].to_numpy(dtype=float),
                y0,
                t30_lab[sig_col].to_numpy(dtype=float),
                y30,
            )
    results["chiffelle_act_pvalues"] = act_pvals

    # =========================================================================
    # 5. FISCHER 16 H SPIKE-RESTIMULATED CD4+ TREG CO-MARKER SAFETY CHECK
    # =========================================================================
    fdir = RAW / "public_infectious" / "fischer_2021_covid"
    f_samples = [
        ("GT6_unstim", "GT6", "unstim"),
        ("GT6_covid_stim", "GT6", "stim"),
        ("GT_unstim", "GT", "unstim"),
        ("GT_covid_stim", "GT", "stim"),
    ]
    f_parts = []
    for sname, donor, cond in f_samples:
        sdir = fdir / sname
        h5_hits = list(sdir.glob("*filtered_feature_bc_matrix.h5"))
        vdj_hits = list(sdir.glob("*filtered_contig_annotations.csv.gz"))
        if not (h5_hits and vdj_hits):
            continue
        h5p, vdjp = h5_hits[0], vdj_hits[0]
        ad_f = sc.read_10x_h5(h5p)
        ad_f.var_names_make_unique()
        vdj = pd.read_csv(vdjp)
        vdj = vdj[vdj["productive"].astype(str).str.lower().isin(["true", "1"]) & vdj["chain"].isin(["TRA", "TRB"])].copy()
        vdj = vdj.sort_values("umis", ascending=False)
        tra = vdj[vdj["chain"].eq("TRA")].drop_duplicates("barcode").set_index("barcode")["cdr3"]
        trb = vdj[vdj["chain"].eq("TRB")].drop_duplicates("barcode").set_index("barcode")["cdr3"]
        ad_f.obs["CDR3_alpha"] = ad_f.obs_names.map(tra)
        ad_f.obs["CDR3_beta"] = ad_f.obs_names.map(trb)
        ad_f = ad_f[ad_f.obs["CDR3_beta"].notna()].copy()
        ad_f.obs["donor"] = donor
        ad_f.obs["condition"] = cond
        ad_f.obs["sample"] = sname
        # Extract raw marker counts before normalization
        var_upper = {g.upper(): i for i, g in enumerate(ad_f.var_names)}
        def _raw_gene(ad_obj, g):
            idx = var_upper.get(g.upper())
            if idx is None:
                return np.zeros(ad_obj.n_obs, dtype=float)
            col = ad_obj.X[:, idx]
            return np.asarray(col.toarray() if sp.issparse(col) else col, dtype=float).ravel()

        cd4 = _raw_gene(ad_f, "CD4")
        cd8 = _raw_gene(ad_f, "CD8A") + _raw_gene(ad_f, "CD8B")
        cd3 = _raw_gene(ad_f, "CD3D") + _raw_gene(ad_f, "CD3E") + _raw_gene(ad_f, "CD3G")
        ad_f.obs["is_cd4"] = (cd3 >= 3) & (cd4 > 0) & (cd8 == 0)
        for mg in ("FOXP3", "RTKN2", "IL2RA", "IKZF2", "TNFRSF9", "CD40LG", "IFNG", "TNF", "IL2"):
            ad_f.obs[f"raw_{mg}"] = _raw_gene(ad_f, mg)
        sc.pp.normalize_total(ad_f, target_sum=10_000)
        sc.pp.log1p(ad_f)
        for cg in ("IFNG", "TNF", "IL2", "CCL4", "CD40LG", "TNFRSF9"):
            idx = var_upper.get(cg)
            if idx is not None:
                col = ad_f.X[:, idx]
                ad_f.obs[f"log_{cg}"] = np.asarray(col.toarray() if sp.issparse(col) else col, dtype=float).ravel()
            else:
                ad_f.obs[f"log_{cg}"] = 0.0
        ad_f.obs["cytokine_score"] = ad_f.obs[["log_IFNG", "log_TNF", "log_IL2", "log_CCL4"]].mean(axis=1)
        ad_f.obs["aim_cd4_score"] = ad_f.obs[["log_CD40LG", "log_TNFRSF9"]].mean(axis=1)
        f_parts.append(ad_f.obs.copy())

    if f_parts:
        f_obs = pd.concat(f_parts, ignore_index=True)
        # Evaluate stimulated CD4+ clones (>=2 cells in stim)
        f_cd4_stim = f_obs[f_obs["is_cd4"] & f_obs["condition"].eq("stim")].copy()
        f_cd4_unstim = f_obs[f_obs["is_cd4"] & f_obs["condition"].eq("unstim")].copy()
        stim_clones = (
            f_cd4_stim.groupby(["donor", "CDR3_beta"], observed=True)
            .agg(
                n_stim=("is_cd4", "size"),
                foxp3_frac=("raw_FOXP3", lambda s: float((s > 0).mean())),
                rtkn2_frac=("raw_RTKN2", lambda s: float((s > 0).mean())),
                il2ra_frac=("raw_IL2RA", lambda s: float((s > 0).mean())),
                ikzf2_frac=("raw_IKZF2", lambda s: float((s > 0).mean())),
                cd40lg_frac=("raw_CD40LG", lambda s: float((s > 0).mean())),
                cyt_stim=("cytokine_score", "mean"),
                aim_stim=("aim_cd4_score", "mean"),
            )
            .reset_index()
        )
        stim_clones = stim_clones[stim_clones["n_stim"] >= 2].copy()
        unstim_means = (
            f_cd4_unstim.groupby(["donor", "CDR3_beta"], observed=True)
            .agg(n_unstim=("is_cd4", "size"), cyt_unstim=("cytokine_score", "mean"), aim_unstim=("aim_cd4_score", "mean"))
            .reset_index()
        )
        stim_clones = stim_clones.merge(unstim_means, on=["donor", "CDR3_beta"], how="left")
        stim_clones["delta_cyt"] = stim_clones["cyt_stim"] - stim_clones["cyt_unstim"]
        stim_clones["delta_aim"] = stim_clones["aim_stim"] - stim_clones["aim_unstim"]

        fox_only = stim_clones["foxp3_frac"] >= 0.50
        comarker = fox_only | (stim_clones["rtkn2_frac"] >= 0.50) | (
            (stim_clones["il2ra_frac"] >= 0.30)
            & ((stim_clones["foxp3_frac"] > 0) | (stim_clones["rtkn2_frac"] > 0) | (stim_clones["ikzf2_frac"] > 0))
        )
        il2ra_only = stim_clones["il2ra_frac"] >= 0.30
        # Conventional activated CD4+ clones (CD40LG+ or cytokine/AIM induced in stim)
        conv_act = (stim_clones["cd40lg_frac"] >= 0.30) | (stim_clones["delta_cyt"].fillna(0) > 0.5) | (stim_clones["delta_aim"].fillna(0) > 0.5)
        results["fischer_cd4_treg_safety"] = {
            "total_stim_cd4_clones_ge2": int(len(stim_clones)),
            "foxp3_only_flagged": int(fox_only.sum()),
            "comarker_rescue_flagged": int(comarker.sum()),
            "naive_il2ra_ge_0.30_flagged": int(il2ra_only.sum()),
            "conv_activated_cd4_clones": int(conv_act.sum()),
            "conv_activated_flagged_by_foxp3_only": int((conv_act & fox_only).sum()),
            "conv_activated_flagged_by_comarker_rescue": int((conv_act & comarker).sum()),
            "conv_activated_flagged_by_naive_il2ra": int((conv_act & il2ra_only).sum()),
        }

    # =========================================================================
    # 6. RUNTIME & PEAK MEMORY SCALING (6k, 19k, 100k cells)
    # =========================================================================
    rng = np.random.default_rng(7)
    n_syn = 100_000
    n_donors = 10
    donors_syn = np.repeat([f"D{i}" for i in range(n_donors)], n_syn // n_donors)
    # Realistic power-law clone sizes (Zipfian) per donor
    clones_syn = []
    for d_idx in range(n_donors):
        rem = n_syn // n_donors
        cid = 0
        while rem > 0:
            sz = min(rem, max(1, int(rng.zipf(1.8))))
            clones_syn.extend([f"C{d_idx}_{cid}"] * sz)
            rem -= sz
            cid += 1
    syn_obs = pd.DataFrame({
        "donor": donors_syn,
        "sample": donors_syn,
        "lineage": "cd8",
        "CDR3ab": clones_syn[:n_syn],
    })
    for s in sigs_cd8:
        syn_obs[f"signature_{s}"] = rng.standard_normal(n_syn)

    t2 = time.perf_counter()
    tracemalloc.start()
    _ = _build_and_calibrate(
        syn_obs,
        sigs_cd8,
        draws=2000,
        seed=42,
    )
    _, peak_100k = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    syn_elapsed = time.perf_counter() - t2

    results["runtime_scaling"] = {
        "meng_pdac": {"n_cells": int(adata_m.n_obs), "n_signatures": len(sigs_cd8), "seconds": round(meng_elapsed, 2), "peak_mb": round(peak_m / 1e6, 1)},
        "chiffelle_melanoma": {"n_cells": int(adata_ch.n_obs), "n_signatures": len(sigs_cd8), "seconds": round(ch_elapsed, 2), "peak_mb": round(peak_ch / 1e6, 1)},
        "synthetic_100k_10donors": {"n_cells": n_syn, "n_signatures": len(sigs_cd8), "seconds": round(syn_elapsed, 2), "peak_mb": round(peak_100k / 1e6, 1)},
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_json = OUT_DIR / "reviewer_analyses.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))
    print(f"\nSaved {out_json}")
    return results


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run_ablations_and_fixed_k()
