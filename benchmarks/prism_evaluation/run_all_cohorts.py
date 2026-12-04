#!/usr/bin/env python3
"""Unified 10-cohort + in-vitro stimulation evaluation of all core, published
tumor-reactive, legacy 4-term PRISM, and zero-parameter PRISM-deflated
(``S_GEX / max(1, k_alpha, k_beta)``) signatures.

Runs directly from the persistently cached raw public datasets under
``~/.cache/tcrsift/benchmarks/{public_til,public_blood_cd4,public_infectious,public_mouse}``
(override via ``--cache-root``).

Evaluated cohorts (matching Figure 4 of the TCRsift lineage report + Fischer 2021
short-term in-vitro peptide restimulation):

1. Meng 2023 PDAC (GSE254250): TR vs NTR CD8 TIL (clonotype IDs only; no CDR3 in GEO)
2. Chiffelle 2024 Melanoma (GSE222448): TR vs NTR baseline CD8 TIL (paired αβ)
3. Caushi 2021 Lung NSCLC (GSE176021): MANA vs viral CD8 TIL in tumor (paired αβ)
4. Veatch 2022 CD4 TIL (GSE198265): CD4 neo vs CD4 self TIL (BD Rhapsody β-only VDJ)
5. Minervina 2022 Vax Recall (Zenodo 6232103): acute dose-2 recall vs convalescent CD8 (paired αβ)
6. Kasmani 2022 Islet vs Spleen (GSE200608, mouse): Islet IGRP Tet+ vs Spleen IGRP Tet+ (paired αβ)
7. 10x Blood Mem/MART1 (Donors 1 & 2): viral memory vs naive MART-1 precursors (paired αβ)
8. Oh 2020 Bladder CD4 vs Treg (GSE149652): effector CD4 vs CD4IL2RAHI Treg (paired αβ)
9. Eberhardt 2021 HPV+ HNSCC (GSE180268): HPV tetramer+ vs untested PD-1+ CD8 TIL (paired αβ)
10. Pulliam 2024 MCC TIL (GSE227708): MCPyV multimer+ vs untested CD8 TIL (paired αβ)
11. Fischer 2021 16h Spike Stim (GSE171037): 16h in-vitro Spike-stimulated vs unstimulated PBMCs (paired αβ)
"""

from __future__ import annotations

import argparse
import importlib.util
import tempfile
import time
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import rankdata

from tcrsift.annotate_tcrs import (
    add_pairing_promiscuity,
    add_pgen_ppost,
    naive_signature,
)
from tcrsift.clonotype import aggregate_clonotypes, build_clone_sample_long
from tcrsift.insilico_filter import FilterPredicate, average_percentile_rank
from tcrsift.loader import (
    _pivot_vdj_by_barcode,
    combine_gex_and_vdj,
    load_cellranger_gex,
    load_cellranger_vdj,
    load_samples,
)
from tcrsift.phenotype import apply_cd3_gate, phenotype_cells
from tcrsift.prioritize import QC_DEFAULTS, PrioritizeConfig
from tcrsift.sample_sheet import Sample, SampleSheet, load_sample_sheet
from tcrsift.signature_methods import score_by_name
from tcrsift.til_prioritize import (
    _aggregate_within_patients,
    _analysis_units,
    _ensure_clone_key,
    filter_cells,
)

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "results"
BENCH_ROOT = HERE.parent

CORE_SIGS: tuple[str, ...] = (
    "TumorReactive",
    "AcuteActivation",
    "AIM",
    "AIMBroad",
    "Differentiated",
    "AntigenExperienced",
    "Cytolytic",
    "CirculatingMemory",
    "Proliferation",
)
PUBLISHED_SIGS: tuple[str, ...] = (
    "Duhen_CD39_CD103",
    "VanDerLeun_TRT",
    "MANAscore",
    "Hanada_CD8",
    "Meng_TR30",
    "Oliveira_TumorSpecific",
    "TRTpred",
    "NeoTCR8",
    "NeoTCR4",
    "NeoTCR_PBL",
)
ALL_GEX_SIGS: tuple[str, ...] = (*CORE_SIGS, *PUBLISHED_SIGS)
ALL_SIG_CATS: dict[str, str] = {
    **{s: "core" for s in CORE_SIGS},
    **{s: "published" for s in PUBLISHED_SIGS},
    "PRISM_legacy_4term": "prism",
    "PRISM_ppost_only": "prism",
    "clone_size": "baseline",
}

VIRAL_BONA_FIDE_RE = r"Influenza|EBV|pp65_CMV"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def _auroc(scores, positive) -> float:
    s = np.asarray(scores, dtype=float)
    y = np.asarray(positive, dtype=bool)
    ok = np.isfinite(s)
    s, y = s[ok], y[ok]
    n_pos = int(y.sum())
    n_neg = int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(s)
    return float((ranks[y].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def _score_adata_all(
    adata: ad.AnnData,
    *,
    group_col: str | None = "sample",
    species: str = "human",
    gex_sigs: tuple[str, ...] = ALL_GEX_SIGS,
) -> ad.AnnData:
    """Normalize log1p(CP10K) if needed and score all GEX signatures + 7-gene Naive."""
    work = adata.copy()
    x_max = float(work.X.max()) if work.n_obs and work.n_vars else 0.0
    if "log1p" not in work.uns and x_max > 25:
        sc.pp.normalize_total(work, target_sum=10_000)
        sc.pp.log1p(work)
    work.uns["species"] = species

    groups = work.obs[group_col] if (group_col and group_col in work.obs.columns) else None
    naive_sig = naive_signature(species=species)
    all_items = [(name, name) for name in gex_sigs] + [("_Naive", naive_sig)]

    for col_suffix, sig_obj in all_items:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                vals = score_by_name(
                    work,
                    sig_obj,
                    log1p=False,
                    groups=groups,
                    on_missing="ignore",
                    species=species,
                )
                arr = vals.to_numpy(dtype=float)
                # If all values are identical (e.g., zero genes found on a targeted panel), store NaN
                if np.nanstd(arr) == 0.0:
                    arr = np.full(work.n_obs, np.nan, dtype=float)
            except Exception:
                arr = np.full(work.n_obs, np.nan, dtype=float)
        work.obs[f"signature_{col_suffix}"] = arr
    return work


def _add_legacy_prism(
    df: pd.DataFrame,
    *,
    chains: tuple[str, ...] = ("alpha", "beta"),
    species: str = "human",
    group_col: str | None = "donor",
    acute_col: str = "signature_AcuteActivation_percentile",
    naive_col: str = "signature__Naive_percentile",
) -> pd.DataFrame:
    """Add exact 4-term legacy PRISM (-ppost_a, -ppost_b, +AcuteActivation, -Naive)
    and -Ppost only, ranked within ``group_col`` (or globally if None)."""
    out = df.copy()
    if "alpha" in chains and "CDR3_alpha" not in out.columns:
        chains = tuple(c for c in chains if c != "alpha")
    if "beta" in chains and "CDR3_beta" not in out.columns:
        chains = tuple(c for c in chains if c != "beta")
    if not chains:
        out["PRISM_legacy_4term"] = np.nan
        out["PRISM_ppost_only"] = np.nan
        return out

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = add_pgen_ppost(
            out,
            chains=chains,
            backend="kmer",
            with_pgen=False,
            with_ppost=True,
            with_q=False,
            species=species,
        )

    ppost_preds = [FilterPredicate(f"ppost_{c}", "low") for c in chains]
    prism_preds = list(ppost_preds)
    if acute_col in out.columns and out[acute_col].notna().any():
        prism_preds.append(FilterPredicate(acute_col, "high"))
    if naive_col in out.columns and out[naive_col].notna().any():
        prism_preds.append(FilterPredicate(naive_col, "low"))

    def _rank_group(g: pd.DataFrame) -> pd.DataFrame:
        g = g.copy()
        # Negate average_percentile_rank so HIGHER = BETTER for AUROC!
        g["PRISM_ppost_only"] = -average_percentile_rank(g, ppost_preds).to_numpy(dtype=float)
        g["PRISM_legacy_4term"] = -average_percentile_rank(g, prism_preds).to_numpy(dtype=float)
        return g

    if group_col and group_col in out.columns and out[group_col].nunique() > 1:
        parts = []
        for _, grp in out.groupby(group_col, observed=True, sort=False):
            parts.append(_rank_group(grp))
        out = pd.concat(parts, axis=0).reindex(out.index)
    else:
        out = _rank_group(out)
    return out


def _build_prioritize_clone_table(
    sheet_path: Path,
    *,
    tcell_type: str = "cd8",
    species: str = "human",
    min_cd3: int = 3,
    min_cells: int = 2,
    gex_sigs: tuple[str, ...] = ALL_GEX_SIGS,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run the exact tcrsift prioritize QC + phenotyping + aggregation + full-repertoire
    promiscuity + within-sample scoring pipeline for all 19 GEX signatures + Naive.

    Returns ``(clones_df, full_repertoire_clones)``.
    """
    sheet = load_sample_sheet(sheet_path)
    adata = load_samples(sheet, **QC_DEFAULTS, verbose=False, show_progress=False)
    adata.uns["species"] = species
    _ensure_clone_key(adata)
    adata.obs["donor"] = _analysis_units(adata).to_numpy()
    adata = phenotype_cells(adata, min_cd3_reads=min_cd3, verbose=False, show_progress=False)
    cfg = PrioritizeConfig(
        sample_sheet=sheet_path,
        output_dir=sheet_path.parent / "_unused",
        context="solid-tumor",
        tcell_type=tcell_type,
        species=species,
        min_cd3=min_cd3,
        min_cells=min_cells,
    )
    adata, _, _ = filter_cells(adata, cfg)
    clonotypes, clone_sample = _aggregate_within_patients(
        adata,
        aggregate_clonotypes,
        build_clone_sample_long,
        min_umi=cfg.min_vdj_umis,
    )
    # Per-donor pairing promiscuity & abundance-weighted chain exclusivity on FULL
    # unfiltered paired clonotype repertoire!
    clonotypes = add_pairing_promiscuity(clonotypes, group_col="donor", weight_col="cell_count")
    prom_cols = [
        c for c in ("alpha_beta_promiscuity", "beta_alpha_promiscuity", "chain_promiscuity", "chain_exclusivity")
        if c in clonotypes.columns
    ]
    if prom_cols:
        clone_sample = clone_sample.merge(
            clonotypes[["donor", "CDR3ab", *prom_cols]].drop_duplicates(subset=["donor", "CDR3ab"], keep="first"),
            on=["donor", "CDR3ab"],
            how="left",
        )
        clone_sample["chain_promiscuity"] = (
            pd.to_numeric(clone_sample["chain_promiscuity"], errors="coerce").fillna(1).clip(lower=1).astype(int)
        )
        clone_sample["chain_exclusivity"] = (
            pd.to_numeric(clone_sample["chain_exclusivity"], errors="coerce").fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)
        )
    else:
        clone_sample["chain_promiscuity"] = 1
        clone_sample["chain_exclusivity"] = 1.0

    # Normalize & score all 19 signatures + Naive within (sample, lineage)
    sc.pp.normalize_total(adata, target_sum=10_000)
    sc.pp.log1p(adata)
    adata.uns["species"] = species
    adata.obs["_stratum"] = (
        adata.obs["sample"].astype(str) + "|" + adata.obs["lineage"].astype(str)
    )
    adata = _score_adata_all(adata, group_col="_stratum", species=species, gex_sigs=gex_sigs)

    all_cols = [f"signature_{s}" for s in (*gex_sigs, "_Naive")]
    stratum = ["donor", "sample", "lineage"]
    means = (
        adata.obs[[*stratum, "CDR3ab", *all_cols]]
        .groupby([*stratum, "CDR3ab"], observed=True)[all_cols]
        .mean()
        .reset_index()
    )
    clone_sample = clone_sample.merge(means, on=[*stratum, "CDR3ab"], how="left")
    for col in all_cols:
        clone_sample[f"{col}_percentile"] = clone_sample.groupby(stratum, observed=True)[col].rank(
            method="average", pct=True
        )
        clone_sample[f"{col}_prism_percentile"] = (
            clone_sample[f"{col}_percentile"] * clone_sample["chain_exclusivity"].astype(float)
        )
        clone_sample[f"{col}_prism_unweighted_percentile"] = (
            clone_sample[f"{col}_percentile"] / clone_sample["chain_promiscuity"].astype(float)
        )

    pct_cols = [f"signature_{s}_percentile" for s in (*gex_sigs, "_Naive")]
    prism_pct_cols = [f"signature_{s}_prism_percentile" for s in (*gex_sigs, "_Naive")]
    unw_pct_cols = [f"signature_{s}_prism_unweighted_percentile" for s in (*gex_sigs, "_Naive")]
    agg_cols = pct_cols + prism_pct_cols + unw_pct_cols
    max_df = clone_sample.groupby(["donor", "CDR3ab"], observed=True)[agg_cols].max().reset_index()
    clones = clonotypes.merge(max_df, on=["donor", "CDR3ab"], how="left")
    clones["size_percentile"] = clones.groupby("donor", observed=True)["cell_count"].rank(pct=True)
    return clones, clonotypes


def _collapse_by_beta_simple(table: pd.DataFrame) -> pd.DataFrame:
    """Match benchmarks/public_til/run.py collapse_by_beta: represent each labelled
    (donor, CDR3_beta) by its largest alpha-beta clone."""
    labelled = table[table["label"].ne("untested")].sort_values(
        ["cell_count", "CDR3_alpha"], ascending=[False, True], kind="mergesort"
    )
    collapsed = labelled.groupby(["donor", "CDR3_beta"], sort=False).head(1)
    return pd.concat([table[table["label"].eq("untested")], collapsed], ignore_index=True)


def _evaluate_table(
    df: pd.DataFrame,
    pos_mask: np.ndarray,
    *,
    cohort_id: str,
    cohort_label: str,
    regime: str,
    has_paired_cdr3: bool,
    pct_fmt: str = "signature_{}_percentile",
    prism_pct_fmt: str | None = "signature_{}_prism_percentile",
    unw_pct_fmt: str | None = "signature_{}_prism_unweighted_percentile",
    size_col: str = "size_percentile",
    gex_sigs: tuple[str, ...] = ALL_GEX_SIGS,
) -> list[dict]:
    y = np.asarray(pos_mask, dtype=bool)
    n_pos = int(y.sum())
    n_neg = int((~y).sum())
    frac_prom = (
        float((pd.to_numeric(df["chain_promiscuity"], errors="coerce").fillna(1) > 1).mean())
        if (has_paired_cdr3 and "chain_promiscuity" in df.columns)
        else float("nan")
    )
    mean_excl = (
        float(pd.to_numeric(df["chain_exclusivity"], errors="coerce").fillna(1.0).mean())
        if (has_paired_cdr3 and "chain_exclusivity" in df.columns)
        else float("nan")
    )
    rows: list[dict] = []
    for sig in gex_sigs:
        col = pct_fmt.format(sig)
        raw_auc = _auroc(df[col], y) if col in df.columns else float("nan")
        if has_paired_cdr3 and prism_pct_fmt is not None and prism_pct_fmt.format(sig) in df.columns:
            prism_auc = _auroc(df[prism_pct_fmt.format(sig)], y)
            delta = prism_auc - raw_auc if (np.isfinite(prism_auc) and np.isfinite(raw_auc)) else float("nan")
        else:
            prism_auc = float("nan")
            delta = float("nan")
        if has_paired_cdr3 and unw_pct_fmt is not None and unw_pct_fmt.format(sig) in df.columns:
            unw_auc = _auroc(df[unw_pct_fmt.format(sig)], y)
            delta_unw = unw_auc - raw_auc if (np.isfinite(unw_auc) and np.isfinite(raw_auc)) else float("nan")
        else:
            unw_auc = float("nan")
            delta_unw = float("nan")
        rows.append(
            {
                "cohort_id": cohort_id,
                "cohort_label": cohort_label,
                "regime": regime,
                "signature": sig,
                "category": ALL_SIG_CATS[sig],
                "n_pos": n_pos,
                "n_neg": n_neg,
                "auroc_raw": round(raw_auc, 4) if np.isfinite(raw_auc) else np.nan,
                "auroc_prism_deflated": round(prism_auc, 4) if np.isfinite(prism_auc) else np.nan,
                "delta_prism": round(delta, 4) if np.isfinite(delta) else np.nan,
                "auroc_prism_unweighted": round(unw_auc, 4) if np.isfinite(unw_auc) else np.nan,
                "delta_prism_unweighted": round(delta_unw, 4) if np.isfinite(delta_unw) else np.nan,
                "frac_promiscuous": round(frac_prom, 4) if np.isfinite(frac_prom) else np.nan,
                "mean_exclusivity": round(mean_excl, 4) if np.isfinite(mean_excl) else np.nan,
                "has_paired_cdr3": has_paired_cdr3,
            }
        )
    # Legacy PRISM & Clone size
    for extra_sig, col_name in (
        ("PRISM_legacy_4term", "PRISM_legacy_4term"),
        ("PRISM_ppost_only", "PRISM_ppost_only"),
        ("clone_size", size_col),
    ):
        val = _auroc(df[col_name], y) if col_name in df.columns else float("nan")
        rows.append(
            {
                "cohort_id": cohort_id,
                "cohort_label": cohort_label,
                "regime": regime,
                "signature": extra_sig,
                "category": ALL_SIG_CATS[extra_sig],
                "n_pos": n_pos,
                "n_neg": n_neg,
                "auroc_raw": round(val, 4) if np.isfinite(val) else np.nan,
                "auroc_prism_deflated": np.nan,
                "delta_prism": np.nan,
                "auroc_prism_unweighted": np.nan,
                "delta_prism_unweighted": np.nan,
                "frac_promiscuous": round(frac_prom, 4) if np.isfinite(frac_prom) else np.nan,
                "mean_exclusivity": round(mean_excl, 4) if np.isfinite(mean_excl) else np.nan,
                "has_paired_cdr3": has_paired_cdr3,
            }
        )
    return rows


# --------------------------------------------------------------------------- #
# Individual cohort evaluators
# --------------------------------------------------------------------------- #


def eval_meng(til_dir: Path, til_mod) -> list[dict]:
    print("[1/11] Meng 2023 PDAC (GSE254250)...", flush=True)
    adata = til_mod.meng_cells(til_dir)
    adata = _score_adata_all(adata, group_col="sample", species="human")
    all_cols = [f"signature_{s}" for s in (*ALL_GEX_SIGS, "_Naive")]
    stratum = ["donor", "sample", "lineage"]
    grp = adata.obs.groupby([*stratum, "CDR3ab"], observed=True)
    scores = grp[all_cols].mean().join(grp.size().rename("cells")).reset_index()
    for col in all_cols:
        scores[f"{col}_percentile"] = scores.groupby(stratum, observed=True)[col].rank(
            method="average", pct=True
        )
    scores["size_percentile"] = scores.groupby(stratum, observed=True)["cells"].rank(pct=True)
    scores["label"] = scores["CDR3ab"].map(adata.obs.groupby("CDR3ab", observed=True)["label"].first())
    sub = scores[scores["label"].isin(["TR", "NTR"])].copy()
    return _evaluate_table(
        sub,
        sub["label"].eq("TR").to_numpy(),
        cohort_id="meng_pdac",
        cohort_label="Meng PDAC",
        regime="chronic_til",
        has_paired_cdr3=False,
        prism_pct_fmt=None,
    )


def eval_chiffelle(til_dir: Path, work_dir: Path, til_mod) -> list[dict]:
    print("[2/11] Chiffelle 2024 Melanoma (GSE222448)...", flush=True)
    samples = sorted((til_dir / "chiffelle" / "samples").iterdir())
    sheet = work_dir / "chiffelle.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"] + [
        f"{s.name},{s.name.split('_')[0]},tumor,{s / 'vdj'},{s / 'gex'}" for s in samples
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = _build_prioritize_clone_table(sheet, tcell_type="cd8", species="human")
    labels = til_mod.chiffelle_labels(til_dir)
    clones = clones.merge(labels[["donor", "CDR3_beta", "label"]], on=["donor", "CDR3_beta"], how="left")
    clones["label"] = clones["label"].fillna("untested")
    table = _collapse_by_beta_simple(clones)
    sub = table[table["label"].isin(["TR", "NTR"])].copy()
    sub = _add_legacy_prism(sub, chains=("alpha", "beta"), species="human", group_col="donor")
    return _evaluate_table(
        sub,
        sub["label"].eq("TR").to_numpy(),
        cohort_id="chiffelle_melanoma",
        cohort_label="Chiffelle Melanoma",
        regime="chronic_til",
        has_paired_cdr3=True,
    )


def eval_caushi(til_dir: Path, work_dir: Path, til_mod) -> list[dict]:
    print("[3/11] Caushi 2021 Lung NSCLC (GSE176021)...", flush=True)
    samples = [s for s in sorted((til_dir / "caushi" / "samples").iterdir()) if s.name.split("_")[1] in ("tumor", "mettumor")]
    sheet = work_dir / "caushi_tumor.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"] + [
        f"{s.name},{s.name.split('_')[0]},{s.name.split('_')[1]},{s / 'vdj'},{s / 'gex'}" for s in samples
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = _build_prioritize_clone_table(sheet, tcell_type="cd8", species="human")
    labels = til_mod.caushi_labels(til_dir)
    clones = clones.merge(labels[["donor", "CDR3_beta", "label"]], on=["donor", "CDR3_beta"], how="left")
    clones["label"] = clones["label"].fillna("untested")
    table = _collapse_by_beta_simple(clones)
    sub = table[table["label"].isin(["MANA", "viral"])].copy()
    sub = _add_legacy_prism(sub, chains=("alpha", "beta"), species="human", group_col="donor")
    return _evaluate_table(
        sub,
        sub["label"].eq("MANA").to_numpy(),
        cohort_id="caushi_lung",
        cohort_label="Caushi Lung",
        regime="chronic_til",
        has_paired_cdr3=True,
    )


def eval_veatch(blood_cd4_dir: Path) -> list[dict]:
    print("[4/11] Veatch 2022 CD4 TIL (GSE198265)...", flush=True)
    vroot = blood_cd4_dir / "veatch"
    adatas = []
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
        if "CD4_self" in joined.columns:
            is_self = joined["CD4_self"].eq(1.0).to_numpy()
        elif "self" in joined.columns:
            sval = joined["self"].fillna("").astype(str)
            is_self = (sval != "") & (~sval.str.contains("cd8", case=False)).to_numpy()
        else:
            is_self = np.zeros(len(joined), dtype=bool)
        label_arr = np.where(is_neo, "CD4_neo", np.where(is_self, "CD4_self", "untested"))
        obs = pd.DataFrame(
            {
                "donor": pat,
                "sample": joined["sample_id"].to_numpy(),
                "lineage": "cd4",
                "CDR3ab": joined["TCR_Beta_Delta_CDR3_Translation_Dominant"].astype(str).str.strip().to_numpy(),
                "cell_label": label_arr,
                "foxp3_pos": fox_pos.astype(float),
            },
            index=[f"{pat}_{cid}" for cid in joined["Cell_Index"]],
        )
        part = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=mrna_genes))
        part.var_names_make_unique()
        sc.pp.normalize_total(part, target_sum=10_000)
        sc.pp.log1p(part)
        part = _score_adata_all(part, group_col="sample", species="human")
        adatas.append(part)

    full = ad.concat(adatas, join="inner")
    stratum = ["donor", "sample", "lineage"]
    all_cols = [f"signature_{s}" for s in (*ALL_GEX_SIGS, "_Naive")]
    grp = full.obs.groupby([*stratum, "CDR3ab"], observed=True)
    scores = grp[all_cols].mean().join(grp.size().rename("cells")).reset_index()
    for col in all_cols:
        scores[f"{col}_percentile"] = scores.groupby(stratum, observed=True)[col].rank(
            method="average", pct=True
        )
    c_grp = full.obs.groupby(["donor", "CDR3ab"], observed=True)
    clones = c_grp.agg(
        cell_count=("sample", "size"),
        foxp3_pos_fraction=("foxp3_pos", "mean"),
        label=(
            "cell_label",
            lambda s: "CD4_neo" if (s == "CD4_neo").any() else ("CD4_self" if (s == "CD4_self").any() else "untested"),
        ),
    ).reset_index()
    pct_cols = [f"signature_{s}_percentile" for s in (*ALL_GEX_SIGS, "_Naive")]
    sig_max = scores.groupby(["donor", "CDR3ab"], observed=True)[pct_cols].max().reset_index()
    clones = clones.merge(sig_max, on=["donor", "CDR3ab"], how="left")
    clones["size_percentile"] = clones.groupby("donor", observed=True)["cell_count"].rank(pct=True)
    # Veatch BD Rhapsody VDJ gives CDR3 beta without C/F anchors in some rows; normalize for beta-only Ppost
    clones["CDR3_beta"] = clones["CDR3ab"].astype(str).map(
        lambda s: s if s.startswith("C") else f"C{s}F"
    )
    # Match Figure 4 exact contrast: expanded (>=2 cells), FOXP3 < 0.50, CD4_neo vs untested non-Treg CD4
    sub = clones[
        (clones["cell_count"] >= 2)
        & (clones["foxp3_pos_fraction"] < 0.50)
        & clones["label"].isin(["CD4_neo", "untested"])
    ].copy()
    sub = _add_legacy_prism(sub, chains=("beta",), species="human", group_col="donor")
    return _evaluate_table(
        sub,
        sub["label"].eq("CD4_neo").to_numpy(),
        cohort_id="veatch_cd4_til",
        cohort_label="Veatch CD4 TIL",
        regime="chronic_til",
        has_paired_cdr3=False,
        prism_pct_fmt=None,
    )


def eval_minervina(inf_dir: Path) -> list[dict]:
    print("[5/11] Minervina 2022 Vax Recall (Zenodo 6232103)...", flush=True)
    mdir = inf_dir / "minervina_2022_covid_flu"
    agg_dir = mdir / "extracted" / "libs_aggregate_rev"
    if not agg_dir.exists():
        agg_dir = next(mdir.rglob("filtered_contig_annotations.csv")).parent
    tsv = pd.read_csv(mdir / "cd8_only_dextr_rev_clean.tsv", sep="\t")
    adata_m = load_cellranger_gex(agg_dir, "minervina", min_mito_pct=0.0, verbose=False)
    vdj_m = load_cellranger_vdj(agg_dir, "minervina", verbose=False)
    comb_m = apply_cd3_gate(phenotype_cells(combine_gex_and_vdj(adata_m, vdj_m), min_cd3_reads=3), 3)
    bc_meta = tsv.set_index("barcode")[["donor", "epitope", "spike", "donor_category", "sample_category"]]
    comb_m.obs = comb_m.obs.join(bc_meta, how="left")

    paired_mask = (
        comb_m.obs["donor_category"].notna()
        & comb_m.obs["is_CD8"].astype(bool)
        & comb_m.obs["CDR3ab"].notna()
        & ~comb_m.obs["CDR3ab"].astype(str).str.startswith("_")
        & ~comb_m.obs["CDR3ab"].astype(str).str.endswith("_")
        & (comb_m.obs["CDR3ab"].astype(str) != "")
    )
    sub_cells = comb_m[paired_mask].copy()
    sc.pp.normalize_total(sub_cells, target_sum=10_000)
    sc.pp.log1p(sub_cells)
    sub_cells = _score_adata_all(sub_cells, group_col=None, species="human")

    # Full-repertoire per-donor pairing promiscuity & chain exclusivity across ALL paired CD8 clones
    full_rep = (
        sub_cells.obs.dropna(subset=["CDR3_alpha", "CDR3_beta"])
        .groupby(["donor", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
        .size()
        .reset_index(name="cell_count")
    )
    full_rep = add_pairing_promiscuity(full_rep, group_col="donor", weight_col="cell_count")

    all_cols = [f"signature_{s}" for s in (*ALL_GEX_SIGS, "_Naive")]
    grp = sub_cells.obs.groupby(["donor_category", "CDR3ab"], observed=True)
    clone_cat = grp[all_cols].mean().join(grp.size().rename("cat_cells")).reset_index()
    clone_meta = (
        sub_cells.obs.groupby(["donor_category", "CDR3ab"], observed=True)[["donor", "CDR3_alpha", "CDR3_beta"]]
        .first()
        .reset_index()
    )
    clone_cat = clone_cat.merge(clone_meta, on=["donor_category", "CDR3ab"], how="left")
    clone_cat = clone_cat.merge(
        full_rep[["donor", "CDR3ab", "chain_promiscuity", "chain_exclusivity"]],
        on=["donor", "CDR3ab"],
        how="left",
    )
    clone_cat["chain_promiscuity"] = clone_cat["chain_promiscuity"].fillna(1).clip(lower=1).astype(int)
    clone_cat["chain_exclusivity"] = clone_cat["chain_exclusivity"].fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)

    clone_cat = clone_cat[
        clone_cat["donor_category"].isin(["inf_after_2", "post_inf"]) & (clone_cat["cat_cells"] >= 2)
    ].copy()
    shared = set(clone_cat.loc[clone_cat["donor_category"].eq("inf_after_2"), "CDR3ab"]) & set(
        clone_cat.loc[clone_cat["donor_category"].eq("post_inf"), "CDR3ab"]
    )
    clone_cat = clone_cat[~clone_cat["CDR3ab"].isin(shared)].copy()
    clone_cat["size_percentile"] = clone_cat["cat_cells"].rank(pct=True)
    for s in (*ALL_GEX_SIGS, "_Naive"):
        col = f"signature_{s}"
        clone_cat[f"{col}_percentile"] = clone_cat[col].rank(method="average", pct=True)
        clone_cat[f"{col}_prism_percentile"] = clone_cat[f"{col}_percentile"] * clone_cat["chain_exclusivity"].astype(float)
        clone_cat[f"{col}_prism_unweighted_percentile"] = clone_cat[f"{col}_percentile"] / clone_cat["chain_promiscuity"].astype(float)

    clone_cat = _add_legacy_prism(clone_cat, chains=("alpha", "beta"), species="human", group_col=None)
    return _evaluate_table(
        clone_cat,
        clone_cat["donor_category"].eq("inf_after_2").to_numpy(),
        cohort_id="minervina_vax_recall",
        cohort_label="Minervina Vax Recall",
        regime="acute_recall",
        has_paired_cdr3=True,
    )


def eval_kasmani(mouse_dir: Path, work_dir: Path) -> list[dict]:
    print("[6/11] Kasmani 2022 Mouse Islet vs Spleen (GSE200608)...", flush=True)
    sroot = mouse_dir / "kasmani" / "samples"
    samples_meta = [
        ("R1_Islet_TetNeg", "Round1", "islet_tet_neg"),
        ("R1_Islet_TetPos", "Round1", "islet_tet_pos"),
        ("R1_Spleen_TetPos", "Round1", "spleen_tet_pos"),
        ("R2_Islet_TetNeg", "Round2", "islet_tet_neg"),
        ("R2_Islet_TetPos", "Round2", "islet_tet_pos"),
        ("R2_Spleen_TetPos", "Round2", "spleen_tet_pos"),
    ]
    sheet = work_dir / "kasmani_sheet.csv"
    lines = ["sample,patient_id,tissue,pre_sorted,vdj_dir,gex_dir"] + [
        f"{sname},{rnd},{tis},CD8,{sroot / sname / 'vdj'},{sroot / sname / 'gex'}"
        for sname, rnd, tis in samples_meta
    ]
    sheet.write_text("\n".join(lines) + "\n")

    adata = load_samples(sheet, min_mito_pct=0.0, verbose=False, show_progress=False)
    adata = phenotype_cells(adata, min_cd3_reads=3, verbose=False, show_progress=False)
    keep = (
        adata.obs["is_CD8"].to_numpy(dtype=bool)
        & adata.obs["filter:min_cd3"].to_numpy(dtype=bool)
        & adata.obs["CDR3ab"].notna().to_numpy()
        & (pd.to_numeric(adata.obs["TRA_1_umis"], errors="coerce").ge(2).to_numpy())
        & (pd.to_numeric(adata.obs["TRB_1_umis"], errors="coerce").ge(2).to_numpy())
    )
    adata_cd8 = adata[keep].copy()
    sc.pp.normalize_total(adata_cd8, target_sum=10_000)
    sc.pp.log1p(adata_cd8)
    adata_cd8.uns["species"] = "mouse"
    adata_cd8 = _score_adata_all(adata_cd8, group_col="patient_id", species="mouse")

    obs_df = adata_cd8.obs[
        ["patient_id", "sample", "tissue", "CDR3ab", "CDR3_alpha", "CDR3_beta", *[f"signature_{s}" for s in (*ALL_GEX_SIGS, "_Naive")]]
    ].copy()
    obs_df["donor"] = obs_df["patient_id"].astype(str)
    # Full-repertoire per-round pairing promiscuity & chain exclusivity BEFORE filtering >=2 cells
    full_rep = (
        obs_df.groupby(["donor", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
        .size()
        .reset_index(name="cell_count")
    )
    full_rep = add_pairing_promiscuity(full_rep, group_col="donor", weight_col="cell_count")

    all_cols = [f"signature_{s}" for s in (*ALL_GEX_SIGS, "_Naive")]
    grp = obs_df.groupby(["donor", "sample", "tissue", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
    comp = grp[all_cols].mean().join(grp.size().rename("cells")).reset_index()
    comp = comp.merge(full_rep[["donor", "CDR3ab", "chain_promiscuity", "chain_exclusivity"]], on=["donor", "CDR3ab"], how="left")
    comp["chain_promiscuity"] = comp["chain_promiscuity"].fillna(1).clip(lower=1).astype(int)
    comp["chain_exclusivity"] = comp["chain_exclusivity"].fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)
    comp["size_percentile"] = comp.groupby(["donor", "sample"], observed=True)["cells"].rank(pct=True)
    for s in (*ALL_GEX_SIGS, "_Naive"):
        col = f"signature_{s}"
        comp[f"{col}_percentile"] = comp.groupby("donor", observed=True)[col].rank(method="average", pct=True)
        comp[f"{col}_prism_percentile"] = comp[f"{col}_percentile"] * comp["chain_exclusivity"].astype(float)
        comp[f"{col}_prism_unweighted_percentile"] = comp[f"{col}_percentile"] / comp["chain_promiscuity"].astype(float)

    sub = comp[(comp["cells"] >= 2) & comp["tissue"].isin(["islet_tet_pos", "spleen_tet_pos"])].copy()
    sub = _add_legacy_prism(sub, chains=("alpha", "beta"), species="mouse", group_col="donor")
    return _evaluate_table(
        sub,
        sub["tissue"].eq("islet_tet_pos").to_numpy(),
        cohort_id="kasmani_islet_spleen",
        cohort_label="Kasmani Islet/Spl.",
        regime="acute_recall",
        has_paired_cdr3=True,
    )


def eval_tenx_blood(inf_dir: Path, work_dir: Path) -> list[dict]:
    print("[7/11] 10x Blood Mem/MART1 (Donors 1 & 2)...", flush=True)
    MART1_EPITOPE = "A0201_ELAGIGILTV_MART-1_Cancer_binder".replace("_binder", "")
    per_donor_rows: list[dict] = []
    for donor in ("donor1", "donor2"):
        ddir = inf_dir / "tenx_dextramer" / donor
        sheet = work_dir / f"tenx_{donor}.csv"
        sheet.write_text(f"sample,patient_id,tissue,vdj_dir,gex_dir\n{donor},{donor},blood,{ddir},{ddir}\n")
        clones, _ = _build_prioritize_clone_table(sheet, tcell_type="cd8", species="human", min_cells=1)
        bin_f = next(ddir.glob("*binarized_matrix.csv"))
        bdf = pd.read_csv(bin_f).set_index("barcode")
        binder_cols = [c for c in bdf.columns if c.endswith("_binder")]
        bmat = bdf[binder_cols].infer_objects(copy=False).fillna(False).astype(bool)
        single_bcs = bmat.index[bmat.sum(axis=1) == 1]
        tenx_cell_call = bmat.loc[single_bcs].idxmax(axis=1).str.replace("_binder$", "", regex=True)

        vdj_df = load_cellranger_vdj(ddir, donor, verbose=False)
        piv = _pivot_vdj_by_barcode(vdj_df)
        piv_paired = piv[
            piv["CDR3_alpha"].notna() & (piv["CDR3_alpha"] != "") & piv["CDR3_beta"].notna() & (piv["CDR3_beta"] != "")
        ].copy()
        piv_paired["tenx_call"] = tenx_cell_call.reindex(piv_paired.index)
        total_by_clone = piv_paired.groupby("CDR3ab").size().rename("vdj_clone_cells")
        cc = (
            piv_paired.dropna(subset=["tenx_call"])
            .groupby(["CDR3ab", "tenx_call"])
            .size()
            .reset_index(name="tenx_cells")
            .sort_values(["tenx_cells", "tenx_call"], ascending=[False, True], kind="mergesort")
            .drop_duplicates("CDR3ab")
            .merge(total_by_clone, on="CDR3ab", how="left")
        )
        cc["tenx_concordance"] = cc["tenx_cells"] / cc["vdj_clone_cells"].clip(lower=1)
        cc = cc[cc["tenx_concordance"] >= 0.5].copy()
        clones = clones.merge(cc[["CDR3ab", "tenx_call"]], on="CDR3ab", how="left")

        is_viral = clones["tenx_call"].fillna("").str.contains(VIRAL_BONA_FIDE_RE)
        is_mart1 = clones["tenx_call"].eq(MART1_EPITOPE)
        sub = clones[is_viral | is_mart1].copy()
        sub = _add_legacy_prism(sub, chains=("alpha", "beta"), species="human", group_col=None)
        per_donor_rows += _evaluate_table(
            sub,
            is_viral.loc[sub.index].to_numpy(),
            cohort_id=f"tenx_{donor}",
            cohort_label=f"10x Blood {donor}",
            regime="blood_memory",
            has_paired_cdr3=True,
        )

    # Combine Donor 1 and Donor 2 via unweighted mean (matching Figure 4!)
    df_d = pd.DataFrame(per_donor_rows)
    mean_rows = []
    for sig, grp in df_d.groupby("signature", sort=False):
        mean_rows.append(
            {
                "cohort_id": "tenx_blood_mart1",
                "cohort_label": "10x Blood Mem/MART1*",
                "regime": "blood_memory",
                "signature": sig,
                "category": grp["category"].iloc[0],
                "n_pos": int(grp["n_pos"].sum()),
                "n_neg": int(grp["n_neg"].sum()),
                "auroc_raw": round(float(grp["auroc_raw"].mean()), 4),
                "auroc_prism_deflated": round(float(grp["auroc_prism_deflated"].mean()), 4)
                if grp["auroc_prism_deflated"].notna().any()
                else np.nan,
                "delta_prism": round(float(grp["delta_prism"].mean()), 4)
                if grp["delta_prism"].notna().any()
                else np.nan,
                "auroc_prism_unweighted": round(float(grp["auroc_prism_unweighted"].mean()), 4)
                if grp["auroc_prism_unweighted"].notna().any()
                else np.nan,
                "delta_prism_unweighted": round(float(grp["delta_prism_unweighted"].mean()), 4)
                if grp["delta_prism_unweighted"].notna().any()
                else np.nan,
                "frac_promiscuous": round(float(grp["frac_promiscuous"].mean()), 4),
                "mean_exclusivity": round(float(grp["mean_exclusivity"].mean()), 4),
                "has_paired_cdr3": True,
            }
        )
    return mean_rows


def eval_oh_cd4(blood_cd4_dir: Path, work_dir: Path) -> list[dict]:
    print("[8/11] Oh 2020 Bladder CD4 vs Treg (GSE149652)...", flush=True)
    sroot = blood_cd4_dir / "oh" / "samples"
    tumor_dirs = sorted(p for p in sroot.iterdir() if p.is_dir() and p.name.endswith("_tumor"))
    subtype_rows = []
    for td in tumor_dirs:
        donor = td.name[: -len("_tumor")]
        ci = pd.read_csv(td / "cellinfo.csv.gz")
        ci["barcode"] = ci["index"].astype(str).str.split("-").str[0] + "-1"
        vdf = load_cellranger_vdj(td / "vdj", td.name, verbose=False)
        piv = _pivot_vdj_by_barcode(vdf).reset_index()
        m = piv.merge(ci[["barcode", "cell_types"]], on="barcode", how="inner")
        m = m[m["CDR3ab"].notna() & (m["CDR3ab"] != "")]
        for cdr3ab, grp in m.groupby("CDR3ab"):
            vc = grp["cell_types"].value_counts()
            subtype_rows.append({"donor": donor, "CDR3ab": cdr3ab, "dom_subtype": str(vc.index[0])})
    sub_df = pd.DataFrame(subtype_rows)

    sheet = work_dir / "oh_cd4.csv"
    lines = ["sample,patient_id,tissue,pre_sorted,vdj_dir,gex_dir"] + [
        f"{td.name},{td.name[:-len('_tumor')]},tumor,CD4,{td / 'vdj'},{td / 'gex'}" for td in tumor_dirs
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = _build_prioritize_clone_table(sheet, tcell_type="cd4", species="human")
    clones = clones.merge(sub_df, on=["donor", "CDR3ab"], how="left")
    exp = clones[clones["cell_count"] >= 2].copy()
    is_eff = exp["dom_subtype"].isin(["CD4CXCL13", "CD4GZMB", "CD4GZMK"])
    is_treg = exp["dom_subtype"].eq("CD4IL2RAHI")
    sub = exp[is_eff | is_treg].copy()
    sub = _add_legacy_prism(sub, chains=("alpha", "beta"), species="human", group_col="donor")
    return _evaluate_table(
        sub,
        is_eff.loc[sub.index].to_numpy(),
        cohort_id="oh_cd4_vs_treg",
        cohort_label="Oh CD4 vs Treg",
        regime="blood_memory",
        has_paired_cdr3=True,
    )


def eval_eberhardt(til_dir: Path, work_dir: Path, til_mod) -> list[dict]:
    print("[9/11] Eberhardt 2021 HPV+ HNSCC (GSE180268)...", flush=True)
    samples = sorted((til_dir / "eberhardt" / "samples").iterdir())
    labels = til_mod.eberhardt_labels(samples)
    bulk = [s for s in samples if "PD1pos" in s.name]
    sheet = work_dir / "eberhardt_bulk.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"] + [
        f"{s.name},{s.name.split('_')[0]},{s.name.split('_')[2]},{s / 'vdj'},{s / 'gex'}" for s in bulk
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = _build_prioritize_clone_table(sheet, tcell_type="cd8", species="human")
    clones = clones.merge(labels[["donor", "CDR3_beta", "label"]], on=["donor", "CDR3_beta"], how="left")
    clones["label"] = clones["label"].fillna("untested")
    table = _collapse_by_beta_simple(clones)
    exp = table[table["cell_count"] >= 2].copy()
    exp = _add_legacy_prism(exp, chains=("alpha", "beta"), species="human", group_col="donor")
    return _evaluate_table(
        exp,
        exp["label"].eq("HPV").to_numpy(),
        cohort_id="eberhardt_hpv_hn",
        cohort_label="Eberhardt HPV+ HN",
        regime="viral_til",
        has_paired_cdr3=True,
    )


def eval_pulliam(til_dir: Path, work_dir: Path, til_mod) -> list[dict]:
    print("[10/11] Pulliam 2024 MCC TIL (GSE227708)...", flush=True)
    samples, _ = til_mod.pulliam_tumor_samples(til_dir, work_dir)
    labels = til_mod.pulliam_labels(til_dir)
    sheet = work_dir / "pulliam_tumor.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"] + [
        f"{s.name},{patient},tumor,{s / 'vdj'},{s / 'gex'}" for s, patient in samples
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = _build_prioritize_clone_table(sheet, tcell_type="cd8", species="human")
    clones = clones.merge(labels[["donor", "CDR3_beta", "label"]], on=["donor", "CDR3_beta"], how="left")
    clones["label"] = clones["label"].fillna("untested")
    table = _collapse_by_beta_simple(clones)
    positive_donors = table.loc[table["label"].eq("MCPyV"), "donor"].unique()
    exp = table[(table["cell_count"] >= 2) & table["donor"].isin(positive_donors)].copy()
    exp = _add_legacy_prism(exp, chains=("alpha", "beta"), species="human", group_col="donor")
    return _evaluate_table(
        exp,
        exp["label"].eq("MCPyV").to_numpy(),
        cohort_id="pulliam_mcc",
        cohort_label="Pulliam MCC",
        regime="viral_til",
        has_paired_cdr3=True,
    )


def eval_fischer_invitro_stim(inf_dir: Path) -> tuple[list[dict], pd.DataFrame]:
    """Evaluate all 19 GEX signatures + PRISM on Fischer 2021 16h Spike restimulation
    vs matched unstimulated PBMCs (GSE171037)."""
    print("[11/11] Fischer 2021 16h in-vitro Spike Stim (GSE171037)...", flush=True)
    fdir = inf_dir / "fischer_2021_covid"
    donor_pairs = [
        ("GT_6", "GT6_unstim", "GT6_covid_stim"),
        ("GT_2", "GT_unstim", "GT_covid_stim"),
    ]
    all_clone_wells = []
    persistent_deltas = []

    for donor, s_unstim, s_stim in donor_pairs:
        sheet = SampleSheet(
            samples=[
                Sample(
                    sample=s_unstim,
                    patient_id=donor,
                    gex_dir=str(fdir / s_unstim),
                    vdj_dir=str(fdir / s_unstim),
                    source="control",
                    tissue="blood",
                ),
                Sample(
                    sample=s_stim,
                    patient_id=donor,
                    gex_dir=str(fdir / s_stim),
                    vdj_dir=str(fdir / s_stim),
                    source="culture",
                    control_sample=s_unstim,
                    antigen_type="peptide_pool",
                    antigen_name="SARS-CoV-2 Spike",
                    tissue="blood",
                ),
            ]
        )
        adata_raw = load_samples(sheet, min_mito_pct=0.0, max_mito_pct=15.0, show_progress=False, verbose=False)
        adata = apply_cd3_gate(phenotype_cells(adata_raw, min_cd3_reads=3), min_cd3_reads=3)
        sc.pp.normalize_total(adata, target_sum=10_000)
        sc.pp.log1p(adata)
        # Score jointly across stim+unstim within donor so stim-induced genes show true Δ!
        adata = _score_adata_all(adata, group_col=None, species="human")

        all_cols = [f"signature_{s}" for s in (*ALL_GEX_SIGS, "_Naive")]
        # Persistent clones grouped by CDR3_beta (matching public_infectious/run.py, ~73 clones)
        beta_ok = adata.obs["CDR3_beta"].notna() & (adata.obs["CDR3_beta"].astype(str).str.strip() != "")
        obs_b = adata.obs[beta_ok].copy()
        obs_b["is_stim"] = obs_b["sample"].eq(s_stim)
        b_grp = obs_b.groupby(["sample", "is_stim", "CDR3_beta"], observed=True)
        bw = b_grp[all_cols].mean().join(b_grp.size().rename("cells")).reset_index()
        bw["donor"] = donor

        # Full-repertoire per-donor pairing exclusivity on paired cells (join onto CDR3_beta via dominant pair)
        paired_ok = (
            adata.obs["CDR3ab"].notna()
            & ~adata.obs["CDR3ab"].astype(str).str.startswith("_")
            & ~adata.obs["CDR3ab"].astype(str).str.endswith("_")
            & (adata.obs["CDR3ab"].astype(str) != "")
        )
        full_rep = (
            adata.obs[paired_ok]
            .groupby(["CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
            .size()
            .reset_index(name="cell_count")
            .assign(donor=donor)
        )
        full_rep = add_pairing_promiscuity(full_rep, group_col="donor", weight_col="cell_count")
        dom_pair = (
            full_rep.sort_values(["cell_count", "CDR3_alpha"], ascending=[False, True])
            .drop_duplicates("CDR3_beta")
        )
        bw = bw.merge(
            dom_pair[["CDR3_beta", "CDR3_alpha", "chain_promiscuity", "chain_exclusivity"]],
            on="CDR3_beta",
            how="left",
        )
        bw["chain_promiscuity"] = bw["chain_promiscuity"].fillna(1).clip(lower=1).astype(int)
        bw["chain_exclusivity"] = bw["chain_exclusivity"].fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)
        bw["size_percentile"] = bw["cells"].rank(pct=True)
        for s in (*ALL_GEX_SIGS, "_Naive"):
            col = f"signature_{s}"
            bw[f"{col}_percentile"] = bw[col].rank(method="average", pct=True)
            bw[f"{col}_prism_percentile"] = bw[f"{col}_percentile"] * bw["chain_exclusivity"].astype(float)
            bw[f"{col}_prism_unweighted_percentile"] = bw[f"{col}_percentile"] / bw["chain_promiscuity"].astype(float)
        all_clone_wells.append(bw)

        # Persistent clones (>=2 cells in BOTH stim and unstim)
        stim_df = bw[bw["is_stim"] & (bw["cells"] >= 2)].set_index("CDR3_beta")
        ctrl_df = bw[(~bw["is_stim"]) & (bw["cells"] >= 2)].set_index("CDR3_beta")
        shared = stim_df.index.intersection(ctrl_df.index)
        for sig in ALL_GEX_SIGS:
            col = f"signature_{sig}"
            diff = stim_df.loc[shared, col] - ctrl_df.loc[shared, col]
            for cid, dval in diff.items():
                persistent_deltas.append({"donor": donor, "CDR3_beta": cid, "signature": sig, "delta_stim_minus_ctrl": float(dval)})

    cw_all = pd.concat(all_clone_wells, ignore_index=True)
    # Contrast: expanded (>=2 cells) clone-wells in 16h Spike-stim vs unstim
    exp_cw = cw_all[cw_all["cells"] >= 2].copy()
    exp_cw = _add_legacy_prism(exp_cw, chains=("alpha", "beta"), species="human", group_col="donor")
    auroc_rows = _evaluate_table(
        exp_cw,
        exp_cw["is_stim"].to_numpy(),
        cohort_id="fischer_16h_stim",
        cohort_label="Fischer 16h Stim",
        regime="invitro_stim",
        has_paired_cdr3=True,
    )

    p_df = pd.DataFrame(persistent_deltas)
    stim_summary = (
        p_df.groupby("signature", sort=False)["delta_stim_minus_ctrl"]
        .agg(
            n_persistent_clones="count",
            mean_delta=lambda s: round(float(s.mean()), 4),
            median_delta=lambda s: round(float(s.median()), 4),
            frac_up_in_stim=lambda s: round(float((s > 0).mean()), 4),
        )
        .reset_index()
    )
    auc_map = {r["signature"]: r["auroc_raw"] for r in auroc_rows}
    prism_map = {r["signature"]: r["auroc_prism_deflated"] for r in auroc_rows}
    stim_summary["auroc_stim_vs_unstim_ge2"] = stim_summary["signature"].map(auc_map)
    stim_summary["auroc_prism_deflated"] = stim_summary["signature"].map(prism_map)
    stim_summary = stim_summary.sort_values("auroc_stim_vs_unstim_ge2", ascending=False)
    return auroc_rows, stim_summary


def main() -> None:
    import sys as _sys

    if str(BENCH_ROOT.parent) not in _sys.path:
        _sys.path.insert(0, str(BENCH_ROOT.parent))
    from benchmarks.cohorts import ensure_raw_suite_links

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-root",
        type=Path,
        default=ensure_raw_suite_links(),
        help="Root directory containing public_til/, public_blood_cd4/, public_infectious/, public_mouse/ (defaults to datacache).",
    )
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--force", action="store_true", help="Ignore cached per-cohort CSVs and recompute all cohorts.")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    til_mod = _load_module("public_til_run", BENCH_ROOT / "public_til" / "run.py")

    t0 = time.perf_counter()
    cache_dir = args.out_dir / "_cohort_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="tcrsift_all_cohorts_") as tmp:
        work_dir = Path(tmp)
        tasks = [
            ("meng", lambda: eval_meng(args.cache_root / "public_til", til_mod)),
            ("chiffelle", lambda: eval_chiffelle(args.cache_root / "public_til", work_dir, til_mod)),
            ("caushi", lambda: eval_caushi(args.cache_root / "public_til", work_dir, til_mod)),
            ("veatch", lambda: eval_veatch(args.cache_root / "public_blood_cd4")),
            ("minervina", lambda: eval_minervina(args.cache_root / "public_infectious")),
            ("kasmani", lambda: eval_kasmani(args.cache_root / "public_mouse", work_dir)),
            ("tenx_blood", lambda: eval_tenx_blood(args.cache_root / "public_infectious", work_dir)),
            ("oh_cd4", lambda: eval_oh_cd4(args.cache_root / "public_blood_cd4", work_dir)),
            ("eberhardt", lambda: eval_eberhardt(args.cache_root / "public_til", work_dir, til_mod)),
            ("pulliam", lambda: eval_pulliam(args.cache_root / "public_til", work_dir, til_mod)),
        ]
        for key, fn in tasks:
            cp = cache_dir / f"{key}.csv"
            if cp.exists() and not args.force:
                print(f"[cached] {key}", flush=True)
                rows += pd.read_csv(cp).to_dict(orient="records")
            else:
                part = fn()
                pd.DataFrame(part).to_csv(cp, index=False)
                rows += part
        fischer_rows, fischer_summary = eval_fischer_invitro_stim(args.cache_root / "public_infectious")
        rows += fischer_rows

    tidy = pd.DataFrame(rows)
    tidy.to_csv(args.out_dir / "all_cohorts_signature_prism_auroc.csv", index=False)

    cohort_order = [
        "Meng PDAC",
        "Chiffelle Melanoma",
        "Caushi Lung",
        "Veatch CD4 TIL",
        "Minervina Vax Recall",
        "Kasmani Islet/Spl.",
        "10x Blood Mem/MART1*",
        "Oh CD4 vs Treg",
        "Eberhardt HPV+ HN",
        "Pulliam MCC",
        "Fischer 16h Stim",
    ]
    sig_order = [*ALL_GEX_SIGS, "PRISM_legacy_4term", "PRISM_ppost_only", "clone_size"]

    mat_raw = (
        tidy.pivot(index="signature", columns="cohort_label", values="auroc_raw")
        .reindex(index=sig_order, columns=cohort_order)
    )
    mat_raw.to_csv(args.out_dir / "all_cohorts_auroc_matrix.csv")

    mat_delta = (
        tidy.pivot(index="signature", columns="cohort_label", values="delta_prism")
        .reindex(index=list(ALL_GEX_SIGS), columns=cohort_order)
    )
    mat_delta.to_csv(args.out_dir / "all_cohorts_prism_delta_matrix.csv")
    fischer_summary.to_csv(args.out_dir / "fischer_invitro_stim_comparison.csv", index=False)

    print(f"\nCompleted all 11 cohorts in {time.perf_counter() - t0:.1f}s!")
    print("\n=== AUROC Matrix (Raw) ===")
    print(mat_raw.to_string())
    print("\n=== Zero-Parameter PRISM Δ AUROC (S_GEX / k_max minus raw) ===")
    print(mat_delta.dropna(how="all", axis=1).to_string())
    print("\n=== Fischer 2021 16h Spike In-Vitro Stimulation ===")
    print(fischer_summary.to_string(index=False))


if __name__ == "__main__":
    main()
