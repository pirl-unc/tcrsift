#!/usr/bin/env python3
"""Evaluate all 19 GEX signatures + 4-term legacy PRISM + zero-parameter
PRISM deflation (``S_GEX / max(1, k_alpha, k_beta)``) on additional
blood, infectious-disease, and chronic tissue-resident memory (TRM) cohorts:

1. Boland 2020 Colon TRM vs Matched Blood (GSE125527; Sci Immunol 2020, PMID 32948673)
2. Boland 2020 UC Inflamed TRM vs Healthy Colon TRM (GSE125527)
3. Caushi 2021 Non-Tumor Normal Lung TRM + LN (GSE176021; Nature 2021)
4. Pulliam 2024 Cancer-Patient Peripheral Blood (GSE227708; Cell Rep Med 2024)
5. Ramaswamy 2021 Acute Pediatric SARS-CoV-2 MIS-C vs Recovered/Healthy PBMC (GSE166489; Immunity 2021)
"""

from __future__ import annotations

import argparse
import sys
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_all_cohorts as rac  # noqa: E402

from tcrsift.annotate_tcrs import add_pairing_promiscuity  # noqa: E402
from tcrsift.loader import load_samples  # noqa: E402
from tcrsift.phenotype import apply_cd3_gate, phenotype_cells  # noqa: E402
from tcrsift.sample_sheet import load_sample_sheet  # noqa: E402


def eval_boland_trm(trm_dir: Path) -> list[dict]:
    """Boland et al., Sci Immunol 2020 (GSE125527): matched Rectal Colon TRM (_R_)
    and Peripheral Blood (_pBMC_) across healthy controls (C*) and UC (U*) patients."""
    print("[1/5] Boland 2020 Colon TRM vs Matched Blood + UC vs Healthy (GSE125527)...", flush=True)
    root = trm_dir / "boland_gse125527"
    tcr_map: dict[tuple[str, str], Path] = {}
    gex_map: dict[tuple[str, str], Path] = {}
    for p in sorted(root.glob("*_full-length_productive_TCR_table.tsv.gz")):
        parts = p.name.split("_")
        donor, tis = parts[1], parts[2]
        if tis in ("R", "pBMC"):
            tcr_map[(donor, tis)] = p
    for p in sorted(root.glob("*_cell-gene_UMI_table.tsv.gz")):
        parts = p.name.split("_")
        donor, tis = parts[1], parts[2]
        if tis in ("R", "pBMC"):
            gex_map[(donor, tis)] = p

    keys = sorted(set(tcr_map) & set(gex_map))
    adatas = []
    for donor, tis in keys:
        tcr = pd.read_csv(tcr_map[(donor, tis)], sep="\t")
        tcr["chain"] = tcr["v_gene"].astype(str).str[:3]
        tra = (
            tcr[tcr["chain"] == "TRA"]
            .drop_duplicates("barcode")
            .set_index("barcode")["cdr3"]
        )
        trb = (
            tcr[tcr["chain"] == "TRB"]
            .drop_duplicates("barcode")
            .set_index("barcode")["cdr3"]
        )
        paired = pd.DataFrame({"CDR3_alpha": tra, "CDR3_beta": trb}).dropna()
        paired = paired[(paired["CDR3_alpha"] != "") & (paired["CDR3_beta"] != "")]
        if paired.empty:
            continue
        gex = pd.read_csv(gex_map[(donor, tis)], sep="\t")
        gex = gex.set_index("cell_id")
        common = gex.index.intersection(paired.index)
        if len(common) < 20:
            continue
        sub_gex = gex.loc[common]
        genes = list(sub_gex.columns)
        X = sp.csr_matrix(sub_gex.to_numpy(dtype=np.float32))
        disease = "UC" if donor.startswith("U") else "healthy"
        obs = pd.DataFrame(
            {
                "donor": donor,
                "sample": f"{donor}_{tis}",
                "tissue": "colon_TRM" if tis == "R" else "blood_PBMC",
                "disease": disease,
                "CDR3_alpha": paired.loc[common, "CDR3_alpha"].to_numpy(),
                "CDR3_beta": paired.loc[common, "CDR3_beta"].to_numpy(),
            },
            index=[f"{donor}_{tis}_{bc}" for bc in common],
        )
        obs["CDR3ab"] = obs["CDR3_alpha"].astype(str) + "_" + obs["CDR3_beta"].astype(str)
        part = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
        part.var_names_make_unique()
        adatas.append(part)

    full = ad.concat(adatas, join="inner")

    def _gene_sum(adata_obj: ad.AnnData, genes: tuple[str, ...]) -> np.ndarray:
        present = [g for g in genes if g in adata_obj.var_names]
        if not present:
            return np.zeros(adata_obj.n_obs, dtype=float)
        sub_x = adata_obj[:, present].X
        return np.asarray(sub_x.sum(axis=1)).ravel().astype(float)

    full.obs["CD3"] = _gene_sum(full, ("CD3D", "CD3E", "CD3G"))
    full.obs["CD8"] = _gene_sum(full, ("CD8A", "CD8B"))
    full.obs["CD4"] = _gene_sum(full, ("CD4",))
    # Phenotype CD8 T cells using tcrsift's canonical CD3 + CD8/CD4 rules
    full = phenotype_cells(full, min_cd3_reads=3, verbose=False, show_progress=False)
    keep = full.obs["is_CD8"].to_numpy(dtype=bool) & full.obs["filter:min_cd3"].to_numpy(dtype=bool)
    cd8 = full[keep].copy()
    sc.pp.normalize_total(cd8, target_sum=10_000)
    sc.pp.log1p(cd8)

    # Full-repertoire per-donor pairing promiscuity & chain exclusivity BEFORE filtering >=2 cells
    full_rep = (
        cd8.obs.groupby(["donor", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
        .size()
        .reset_index(name="cell_count")
    )
    full_rep = add_pairing_promiscuity(full_rep, group_col="donor", weight_col="cell_count")

    rows: list[dict] = []

    # Contrast A: Matched Colon TRM vs Blood PBMC (paired donors who have BOTH R and pBMC),
    # scored jointly within donor so tissue-residency differences are directly visible!
    donors_both = sorted(
        set(cd8.obs.loc[cd8.obs["tissue"] == "colon_TRM", "donor"])
        & set(cd8.obs.loc[cd8.obs["tissue"] == "blood_PBMC", "donor"])
    )
    cd8_paired = cd8[cd8.obs["donor"].isin(donors_both)].copy()
    cd8_paired = rac._score_adata_all(cd8_paired, group_col="donor", species="human")
    all_cols = [f"signature_{s}" for s in (*rac.ALL_GEX_SIGS, "_Naive")]
    grp = cd8_paired.obs.groupby(["donor", "tissue", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
    comp = grp[all_cols].mean().join(grp.size().rename("cells")).reset_index()
    comp = comp.merge(full_rep[["donor", "CDR3ab", "chain_promiscuity", "chain_exclusivity"]], on=["donor", "CDR3ab"], how="left")
    comp["chain_promiscuity"] = comp["chain_promiscuity"].fillna(1).clip(lower=1).astype(int)
    comp["chain_exclusivity"] = comp["chain_exclusivity"].fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)
    comp["size_percentile"] = comp.groupby(["donor", "tissue"], observed=True)["cells"].rank(pct=True)
    for s in (*rac.ALL_GEX_SIGS, "_Naive"):
        col = f"signature_{s}"
        comp[f"{col}_percentile"] = comp.groupby("donor", observed=True)[col].rank(method="average", pct=True)
        comp[f"{col}_prism_percentile"] = comp[f"{col}_percentile"] * comp["chain_exclusivity"].astype(float)
        comp[f"{col}_prism_unweighted_percentile"] = comp[f"{col}_percentile"] / comp["chain_promiscuity"].astype(float)
    exp_a = comp[comp["cells"] >= 2].copy()
    exp_a = rac._add_legacy_prism(exp_a, chains=("alpha", "beta"), species="human", group_col="donor")
    rows += rac._evaluate_table(
        exp_a,
        exp_a["tissue"].eq("colon_TRM").to_numpy(),
        cohort_id="boland_colon_trm_vs_blood",
        cohort_label="Boland Colon TRM/Blood",
        regime="chronic_trm",
        has_paired_cdr3=True,
    )

    # Contrast B: Ulcerative Colitis Colon TRM vs Healthy Colon TRM (scored globally across colon TRM)
    cd8_colon = cd8[cd8.obs["tissue"] == "colon_TRM"].copy()
    cd8_colon = rac._score_adata_all(cd8_colon, group_col=None, species="human")
    grp_b = cd8_colon.obs.groupby(["donor", "disease", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
    comp_b = grp_b[all_cols].mean().join(grp_b.size().rename("cells")).reset_index()
    comp_b = comp_b.merge(full_rep[["donor", "CDR3ab", "chain_promiscuity", "chain_exclusivity"]], on=["donor", "CDR3ab"], how="left")
    comp_b["chain_promiscuity"] = comp_b["chain_promiscuity"].fillna(1).clip(lower=1).astype(int)
    comp_b["chain_exclusivity"] = comp_b["chain_exclusivity"].fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)
    comp_b["size_percentile"] = comp_b["cells"].rank(pct=True)
    for s in (*rac.ALL_GEX_SIGS, "_Naive"):
        col = f"signature_{s}"
        comp_b[f"{col}_percentile"] = comp_b[col].rank(method="average", pct=True)
        comp_b[f"{col}_prism_percentile"] = comp_b[f"{col}_percentile"] * comp_b["chain_exclusivity"].astype(float)
        comp_b[f"{col}_prism_unweighted_percentile"] = comp_b[f"{col}_percentile"] / comp_b["chain_promiscuity"].astype(float)
    exp_b = comp_b[comp_b["cells"] >= 2].copy()
    exp_b = rac._add_legacy_prism(exp_b, chains=("alpha", "beta"), species="human", group_col=None)
    rows += rac._evaluate_table(
        exp_b,
        exp_b["disease"].eq("UC").to_numpy(),
        cohort_id="boland_uc_vs_healthy_trm",
        cohort_label="Boland UC vs Healthy TRM",
        regime="chronic_trm",
        has_paired_cdr3=True,
    )
    return rows


def eval_caushi_other_tissue(til_dir: Path, work_dir: Path, til_mod) -> list[dict]:
    """Caushi 2021 Non-Tumor Normal Lung TRM + LN (GSE176021): MANA vs viral CD8."""
    print("[2/5] Caushi 2021 Normal Lung TRM + LN (GSE176021)...", flush=True)
    samples = [
        s for s in sorted((til_dir / "caushi" / "samples").iterdir())
        if s.name.split("_")[1] in ("normal", "LN")
    ]
    sheet = work_dir / "caushi_other.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"] + [
        f"{s.name},{s.name.split('_')[0]},{s.name.split('_')[1]},{s / 'vdj'},{s / 'gex'}" for s in samples
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = rac._build_prioritize_clone_table(sheet, tcell_type="cd8", species="human")
    labels = til_mod.caushi_labels(til_dir)
    clones = clones.merge(labels[["donor", "CDR3_beta", "label"]], on=["donor", "CDR3_beta"], how="left")
    clones["label"] = clones["label"].fillna("untested")
    table = rac._collapse_by_beta_simple(clones)
    sub = table[table["label"].isin(["MANA", "viral"])].copy()
    sub = rac._add_legacy_prism(sub, chains=("alpha", "beta"), species="human", group_col="donor")
    return rac._evaluate_table(
        sub,
        sub["label"].eq("MANA").to_numpy(),
        cohort_id="caushi_normal_ln",
        cohort_label="Caushi Normal/LN",
        regime="chronic_trm",
        has_paired_cdr3=True,
    )


def eval_pulliam_blood(blood_cd4_dir: Path, work_dir: Path, bc_mod) -> list[dict]:
    """Pulliam 2024 MCC Peripheral Blood (GSE227708): MCPyV antitumor vs CMV/EBV/Flu viral CD8."""
    print("[3/5] Pulliam 2024 MCC Peripheral Blood (GSE227708)...", flush=True)
    blood_samples, _, _ = bc_mod.demux_pulliam_all(blood_cd4_dir, work_dir)
    labels = bc_mod.pulliam_s4_labels(blood_cd4_dir)
    sheet = work_dir / "pulliam_blood.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"] + [
        f"{s['sample']},{s['patient_id']},blood,{s['dir'] / 'vdj'},{s['dir'] / 'gex'}" for s in blood_samples
    ]
    sheet.write_text("\n".join(lines) + "\n")
    clones, _ = rac._build_prioritize_clone_table(sheet, tcell_type="cd8", species="human", min_cells=1)
    clones = clones.merge(labels[["donor", "CDR3_beta", "label"]], on=["donor", "CDR3_beta"], how="left")
    clones["label"] = clones["label"].fillna("untested")
    table = rac._collapse_by_beta_simple(clones)
    sub = table[table["label"].isin(["MCPyV", "control_virus"])].copy()
    sub = rac._add_legacy_prism(sub, chains=("alpha", "beta"), species="human", group_col="donor")
    return rac._evaluate_table(
        sub,
        sub["label"].eq("MCPyV").to_numpy(),
        cohort_id="pulliam_mcc_blood",
        cohort_label="Pulliam MCC Blood",
        regime="blood_memory",
        has_paired_cdr3=True,
    )


def eval_ramaswamy_misc(trm_dir: Path, work_dir: Path) -> list[dict]:
    """Ramaswamy et al., Immunity 2021 (GSE166489): Acute Pediatric SARS-CoV-2 MIS-C PBMC
    vs Recovered + Healthy Pediatric PBMC (and TRBV11-2 superantigen expansion within MIS-C)."""
    print("[4/5] Ramaswamy 2021 Acute MIS-C vs Ctrl PBMC (GSE166489)...", flush=True)
    sroot = trm_dir / "ramaswamy_gse166489" / "samples"
    meta_rows = [
        ("P1.1", "P1", "acute_misc"),
        ("P2.1", "P2", "acute_misc"),
        ("P3.1", "P3", "acute_misc"),
        ("P4.1", "P4", "acute_misc"),
        ("P5.1", "P5", "acute_misc"),
        ("P6.1", "P6", "acute_misc"),
        ("P3.2", "P3", "recovered"),
        ("P4.2", "P4", "recovered"),
        ("C.HD1", "CHD1", "healthy"),
        ("C.HD2", "CHD2", "healthy"),
        ("C.HD3", "CHD3", "healthy"),
    ]
    sheet = work_dir / "ramaswamy_sheet.csv"
    lines = ["sample,patient_id,tissue,vdj_dir,gex_dir"]
    for sid, pat, grp in meta_rows:
        gex_dir = next((sroot / sid / "gex").rglob("matrix.mtx*")).parent
        vdj_dir = sroot / sid / "vdj"
        lines.append(f"{sid},{pat},{grp},{vdj_dir},{gex_dir}")
    sheet.write_text("\n".join(lines) + "\n")

    adata = load_samples(load_sample_sheet(sheet), min_mito_pct=0.0, max_mito_pct=15.0, verbose=False, show_progress=False)
    adata = apply_cd3_gate(phenotype_cells(adata, min_cd3_reads=3, verbose=False, show_progress=False), min_cd3_reads=3)
    keep = (
        adata.obs["is_CD8"].to_numpy(dtype=bool)
        & adata.obs["CDR3ab"].notna().to_numpy()
        & ~adata.obs["CDR3ab"].astype(str).str.startswith("_").to_numpy()
        & ~adata.obs["CDR3ab"].astype(str).str.endswith("_").to_numpy()
        & (adata.obs["CDR3ab"].astype(str) != "").to_numpy()
    )
    cd8 = adata[keep].copy()
    sc.pp.normalize_total(cd8, target_sum=10_000)
    sc.pp.log1p(cd8)
    # Score globally across acute MIS-C, recovered, and healthy PBMC on shared gene baseline
    cd8 = rac._score_adata_all(cd8, group_col=None, species="human")

    cd8.obs["donor"] = cd8.obs["patient_id"].astype(str)
    full_rep = (
        cd8.obs.groupby(["donor", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
        .size()
        .reset_index(name="cell_count")
    )
    full_rep = add_pairing_promiscuity(full_rep, group_col="donor", weight_col="cell_count")

    all_cols = [f"signature_{s}" for s in (*rac.ALL_GEX_SIGS, "_Naive")]
    grp = cd8.obs.groupby(["sample", "donor", "tissue", "CDR3ab", "CDR3_alpha", "CDR3_beta"], observed=True)
    comp = grp[all_cols].mean().join(grp.size().rename("cells")).reset_index()
    comp = comp.merge(full_rep[["donor", "CDR3ab", "chain_promiscuity", "chain_exclusivity"]], on=["donor", "CDR3ab"], how="left")
    comp["chain_promiscuity"] = comp["chain_promiscuity"].fillna(1).clip(lower=1).astype(int)
    comp["chain_exclusivity"] = comp["chain_exclusivity"].fillna(1.0).clip(lower=0.0, upper=1.0).astype(float)
    comp["size_percentile"] = comp.groupby("sample", observed=True)["cells"].rank(pct=True)
    for s in (*rac.ALL_GEX_SIGS, "_Naive"):
        col = f"signature_{s}"
        comp[f"{col}_percentile"] = comp[col].rank(method="average", pct=True)
        comp[f"{col}_prism_percentile"] = comp[f"{col}_percentile"] * comp["chain_exclusivity"].astype(float)
        comp[f"{col}_prism_unweighted_percentile"] = comp[f"{col}_percentile"] / comp["chain_promiscuity"].astype(float)

    exp = comp[comp["cells"] >= 2].copy()
    exp = rac._add_legacy_prism(exp, chains=("alpha", "beta"), species="human", group_col=None)
    return rac._evaluate_table(
        exp,
        exp["tissue"].eq("acute_misc").to_numpy(),
        cohort_id="ramaswamy_misc_blood",
        cohort_label="Ramaswamy MIS-C Blood",
        regime="acute_recall",
        has_paired_cdr3=True,
    )


def main() -> None:
    if str(rac.BENCH_ROOT.parent) not in sys.path:
        sys.path.insert(0, str(rac.BENCH_ROOT.parent))
    from benchmarks.cohorts import ensure_raw_suite_links

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-root",
        type=Path,
        default=ensure_raw_suite_links(),
    )
    parser.add_argument("--out-dir", type=Path, default=rac.OUT_DIR)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    til_mod = rac._load_module("public_til_run", rac.BENCH_ROOT / "public_til" / "run.py")
    bc_mod = rac._load_module("public_blood_cd4_run", rac.BENCH_ROOT / "public_blood_cd4" / "run.py")

    t0 = time.perf_counter()
    rows: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="tcrsift_trm_blood_") as tmp:
        work_dir = Path(tmp)
        rows += eval_boland_trm(args.cache_root / "public_trm_blood")
        rows += eval_caushi_other_tissue(args.cache_root / "public_til", work_dir, til_mod)
        rows += eval_pulliam_blood(args.cache_root / "public_blood_cd4", work_dir, bc_mod)
        rows += eval_ramaswamy_misc(args.cache_root / "public_trm_blood", work_dir)

    tidy = pd.DataFrame(rows)
    tidy.to_csv(args.out_dir / "trm_and_blood_cohorts_auroc.csv", index=False)

    cohort_order = [
        "Boland Colon TRM/Blood",
        "Boland UC vs Healthy TRM",
        "Caushi Normal/LN",
        "Pulliam MCC Blood",
        "Ramaswamy MIS-C Blood",
    ]
    sig_order = [*rac.ALL_GEX_SIGS, "PRISM_legacy_4term", "PRISM_ppost_only", "clone_size"]
    mat_raw = tidy.pivot(index="signature", columns="cohort_label", values="auroc_raw").reindex(
        index=sig_order, columns=cohort_order
    )
    mat_raw.to_csv(args.out_dir / "trm_and_blood_auroc_matrix.csv")

    mat_delta = tidy.pivot(index="signature", columns="cohort_label", values="delta_prism").reindex(
        index=list(rac.ALL_GEX_SIGS), columns=cohort_order
    )
    mat_delta.to_csv(args.out_dir / "trm_and_blood_prism_delta_matrix.csv")

    print(f"\nCompleted 5 additional TRM/blood/infectious contrasts in {time.perf_counter() - t0:.1f}s!")
    print("\n=== Additional TRM & Blood/Infectious AUROC Matrix ===")
    print(mat_raw.to_string())
    print("\n=== Zero-Parameter PRISM Δ AUROC ===")
    print(mat_delta.to_string())


if __name__ == "__main__":
    main()
