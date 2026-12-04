#!/usr/bin/env python3
"""Reproducible PRISM evaluation: legacy 4-term Ppost PRISM vs zero-parameter
promiscuity-deflated PRISM (`S_GEX / max(1, k_alpha, k_beta)`).

Runs offline on the labelled public TIL clone tables archived under
``benchmarks/public_til/results/`` (Chiffelle melanoma, Caushi NSCLC tumor &
non-tumor tissue, Pulliam MCC) and, when ``--mart1-dir`` is provided, on the
gated three-donor MART-1 feature tables (``feat_B1-{2,3,4}.csv``).

Usage::

    python benchmarks/prism_evaluation/run.py
    python benchmarks/prism_evaluation/run.py \\
        --mart1-dir ~/code/experiments/sarah-tcrseq-run2-run3/selection_analysis/data
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from tcrsift.annotate_tcrs import (
    add_pairing_promiscuity,
    add_pgen_ppost,
    prism_deflate_scores,
)
from tcrsift.insilico_filter import FilterPredicate, average_percentile_rank, percentile_rank

HERE = Path(__file__).resolve().parent
TIL_RESULTS = HERE.parent / "public_til" / "results"
OUT_DIR = HERE / "results"


def _auroc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact Mann-Whitney AUROC (no sklearn dependency required)."""
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    valid = np.isfinite(s)
    y, s = y[valid], s[valid]
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = pd.Series(s).rank(method="average").to_numpy(dtype=float)
    pos_rank_sum = ranks[y == 1].sum()
    return float((pos_rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def evaluate_public_til(til_results_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare raw GEX, legacy Ppost PRISM, and zero-parameter promiscuity PRISM
    across the four labelled paired-CDR3 public TIL cohorts."""
    cohorts = [
        ("chiffelle_melanoma", "Chiffelle Melanoma (TR vs NTR)", "chiffelle_labelled_clones.csv", "default", "TR", "NTR"),
        ("caushi_tumor", "Caushi NSCLC Tumor (MANA vs viral)", "caushi_labelled_clones.csv", "tumor_default", "MANA", "viral"),
        ("caushi_other", "Caushi NSCLC Other Tissue (MANA vs viral)", "caushi_labelled_clones.csv", "other_tissue_default", "MANA", "viral"),
        ("pulliam_mcc", "Pulliam MCC TIL (MCPyV vs viral)", "pulliam_labelled_clones.csv", "cd3_0", "MCPyV", "other_virus"),
    ]
    rows: list[dict] = []
    topk_rows: list[dict] = []

    for key, label, fname, run_val, pos, neg in cohorts:
        path = til_results_dir / fname
        df = pd.read_csv(path)
        sub = df[(df["run"] == run_val) & df["label"].isin([pos, neg])].copy()
        sub = add_pgen_ppost(sub, chains=("alpha", "beta"), backend="kmer", with_pgen=False, with_ppost=True, with_q=False)
        sub = add_pairing_promiscuity(sub, group_col="donor")
        sub = sub[sub["ppost_alpha"].notna() & sub["ppost_beta"].notna()].copy()
        y = (sub["label"] == pos).astype(int).to_numpy()
        frac_prom = float((sub["chain_promiscuity"] > 1).mean())

        # Deflate each GEX signature using tcrsift's zero-parameter modifier.
        gex_cols = [
            "signature_TumorReactive_percentile",
            "signature_NeoTCR8_percentile",
            "signature_MANAscore_percentile",
            "signature_AcuteActivation_percentile",
            "signature_Differentiated_percentile",
        ]
        sub = prism_deflate_scores(sub, gex_cols, donor_col="donor")

        # Legacy Ppost PRISM combinations (lower = better, negated for AUROC).
        legacy_ppost_only = -average_percentile_rank(
            sub,
            [FilterPredicate("ppost_alpha", "low"), FilterPredicate("ppost_beta", "low")],
        )
        legacy_prism3 = -average_percentile_rank(
            sub,
            [
                FilterPredicate("ppost_alpha", "low"),
                FilterPredicate("ppost_beta", "low"),
                FilterPredicate("signature_AcuteActivation_percentile", "high"),
            ],
        )
        legacy_prism4_proxy = -average_percentile_rank(
            sub,
            [
                FilterPredicate("ppost_alpha", "low"),
                FilterPredicate("ppost_beta", "low"),
                FilterPredicate("signature_AcuteActivation_percentile", "high"),
                FilterPredicate("signature_Differentiated_percentile", "high"),
            ],
        )
        legacy_tr_plus_ppost = -average_percentile_rank(
            sub,
            [
                FilterPredicate("ppost_alpha", "low"),
                FilterPredicate("ppost_beta", "low"),
                FilterPredicate("signature_TumorReactive_percentile", "high"),
            ],
        )

        metrics = [
            ("ppost_only", "-Ppost(alpha, beta) legacy", legacy_ppost_only.to_numpy()),
            ("legacy_prism3", "Legacy PRISM-3 (-Ppost a/b + AcuteActivation)", legacy_prism3.to_numpy()),
            ("legacy_prism4_proxy", "Legacy PRISM-4 proxy (+ Differentiated)", legacy_prism4_proxy.to_numpy()),
            ("TumorReactive_raw", "TumorReactive (raw)", sub["signature_TumorReactive_percentile"].to_numpy()),
            ("TumorReactive_legacy_ppost", "TumorReactive + legacy -Ppost(a,b)", legacy_tr_plus_ppost.to_numpy()),
            ("TumorReactive_prism", "TumorReactive / max(k_a, k_b) [PRISM modifier]", sub["signature_TumorReactive_percentile_prism"].to_numpy()),
            ("NeoTCR8_raw", "NeoTCR8 (raw)", sub["signature_NeoTCR8_percentile"].to_numpy()),
            ("NeoTCR8_prism", "NeoTCR8 / max(k_a, k_b) [PRISM modifier]", sub["signature_NeoTCR8_percentile_prism"].to_numpy()),
            ("MANAscore_raw", "MANAscore (raw)", sub["signature_MANAscore_percentile"].to_numpy()),
            ("MANAscore_prism", "MANAscore / max(k_a, k_b) [PRISM modifier]", sub["signature_MANAscore_percentile_prism"].to_numpy()),
            ("AcuteActivation_raw", "AcuteActivation (raw)", sub["signature_AcuteActivation_percentile"].to_numpy()),
            ("AcuteActivation_prism", "AcuteActivation / max(k_a, k_b) [PRISM modifier]", sub["signature_AcuteActivation_percentile_prism"].to_numpy()),
            ("Differentiated_raw", "Differentiated (raw)", sub["signature_Differentiated_percentile"].to_numpy()),
            ("Differentiated_prism", "Differentiated / max(k_a, k_b) [PRISM modifier]", sub["signature_Differentiated_percentile_prism"].to_numpy()),
            ("clone_size", "Clone size", sub["size_percentile"].to_numpy()),
        ]
        for mid, mlabel, vec in metrics:
            rows.append({
                "cohort": key,
                "cohort_label": label,
                "n_clones": len(sub),
                "n_positive": int(y.sum()),
                "n_negative": int((1 - y).sum()),
                "frac_promiscuous_gt1": round(frac_prom, 4),
                "method_id": mid,
                "method": mlabel,
                "auroc": round(_auroc(y, vec), 4),
            })

        if key == "chiffelle_melanoma":
            for k in (20, 40):
                for mid, mlabel, vec in metrics:
                    if mid not in (
                        "TumorReactive_raw",
                        "TumorReactive_legacy_ppost",
                        "TumorReactive_prism",
                        "NeoTCR8_raw",
                        "NeoTCR8_prism",
                        "AcuteActivation_raw",
                        "legacy_prism3",
                        "legacy_prism4_proxy",
                        "clone_size",
                    ):
                        continue
                    order = np.argsort(-vec)[:k]
                    hits = int(y[order].sum())
                    topk_rows.append({
                        "cohort": key,
                        "top_k": k,
                        "method_id": mid,
                        "method": mlabel,
                        "hits": hits,
                        "precision": round(hits / k, 4),
                        "base_rate": round(float(y.mean()), 4),
                    })

    return pd.DataFrame(rows), pd.DataFrame(topk_rows)


def evaluate_mart1(mart1_dir: Path) -> pd.DataFrame:
    """Compare frequency, GEX-only, legacy 4-term PRISM, and zero-parameter
    promiscuity-deflated PRISM on gated (freq > 0.1%) MART-1 donors."""
    rows: list[dict] = []
    for cohort in ("B1-2", "B1-3", "B1-4"):
        path = mart1_dir / f"feat_{cohort}.csv"
        if not path.exists():
            continue
        df = pd.read_csv(path)
        df = add_pgen_ppost(df, chains=("alpha", "beta"), backend="kmer", with_pgen=False, with_ppost=True, with_q=False)
        # Crucial: compute symmetric pairing promiscuity on the FULL donor repertoire
        # BEFORE frequency gating!
        df = add_pairing_promiscuity(df)
        df["len_a"] = df["CDR3_alpha"].astype(str).str.len()
        df["len_b"] = df["CDR3_beta"].astype(str).str.len()

        gated = df[
            (df["max_frequency_per_method"] > 0.001)
            & df["antigen_response_expr"].notna()
            & df["naive_expr"].notna()
        ].copy()
        # GEX percentile composite (higher = better) + legacy PRISM (lower = better).
        gex_higher = 1.0 - (
            percentile_rank(gated["antigen_response_expr"], lower_is_better=False)
            + percentile_rank(gated["naive_expr"], lower_is_better=True)
        ) / 2.0
        legacy_prism_higher = 1.0 - (
            percentile_rank(gated["ppost_alpha"], lower_is_better=True)
            + percentile_rank(gated["ppost_beta"], lower_is_better=True)
            + percentile_rank(gated["antigen_response_expr"], lower_is_better=False)
            + percentile_rank(gated["naive_expr"], lower_is_better=True)
        ) / 4.0
        prom_prism_higher = gex_higher / gated["chain_promiscuity"].clip(lower=1)

        methods = [
            ("all_gated", "All gated clones (baseline)", None),
            ("top20_freq", "Top-20 by frequency", gated["max_frequency_per_method"].to_numpy()),
            ("top20_gex", "Top-20 GEX-only (Act + -Naive)", gex_higher.to_numpy()),
            ("top20_legacy_prism", "Top-20 legacy 4-term PRISM", legacy_prism_higher.to_numpy()),
            ("top20_promiscuity_prism", "Top-20 GEX / max(k_a, k_b) [PRISM modifier]", prom_prism_higher.to_numpy()),
        ]
        for mid, mlabel, vec in methods:
            sel = gated if vec is None else gated.iloc[np.argsort(-vec)[:20]]
            rows.append({
                "donor": cohort,
                "n_gated": len(gated),
                "method_id": mid,
                "method": mlabel,
                "n_selected": len(sel),
                "trav12_2_fraction": round(float(sel["t122"].mean()), 4),
                "promiscuous_alpha_gt1_fraction": round(float((sel["alpha_beta_promiscuity"] > 1).mean()), 4),
                "promiscuous_alpha_ge3_fraction": round(float((sel["alpha_beta_promiscuity"] >= 3).mean()), 4),
                "mean_cdr3_alpha_len": round(float(sel["len_a"].mean()), 2),
                "mean_cdr3_beta_len": round(float(sel["len_b"].mean()), 2),
                "mean_antigen_response": round(float(sel["antigen_response_expr"].mean()), 3),
                "mean_naive_expr": round(float(sel["naive_expr"].mean()), 3),
            })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--til-results-dir", type=Path, default=TIL_RESULTS)
    parser.add_argument("--mart1-dir", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    til_df, topk_df = evaluate_public_til(args.til_results_dir)
    til_df.to_csv(args.out_dir / "public_til_prism_comparison.csv", index=False)
    topk_df.to_csv(args.out_dir / "chiffelle_topk_precision.csv", index=False)
    print(f"Wrote {len(til_df)} public TIL rows -> {args.out_dir / 'public_til_prism_comparison.csv'}")
    print(f"Wrote {len(topk_df)} Chiffelle top-K rows -> {args.out_dir / 'chiffelle_topk_precision.csv'}")

    if args.mart1_dir is not None and args.mart1_dir.exists():
        mart1_df = evaluate_mart1(args.mart1_dir)
        if not mart1_df.empty:
            mart1_df.to_csv(args.out_dir / "mart1_gated_prism_comparison.csv", index=False)
            print(f"Wrote {len(mart1_df)} MART-1 rows -> {args.out_dir / 'mart1_gated_prism_comparison.csv'}")


if __name__ == "__main__":
    main()
