"""Unit tests for v3.46.0 prioritization, Treg co-marker rescue, external scores, and repertoire APIs."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

import tcrsift
from tcrsift.cli import create_parser
from tcrsift.prioritize import (
    BACKFILL_CONTEXT_SIGNATURES,
    CONTEXT_ONTOLOGY,
    PRIORITY_CONTEXT_SIGNATURES,
    PrioritizeConfig,
    resolve_signatures,
    select_round_robin,
)
from tcrsift.repertoire import cluster_tcr_motifs, summarize_repertoire
from tcrsift.til_prioritize import run_til_prioritize


def test_updated_tumor_presets_and_backfill():
    assert "TRTpred" in PRIORITY_CONTEXT_SIGNATURES["solid-tumor"]
    assert "TRTpred" in PRIORITY_CONTEXT_SIGNATURES["blood-tumor"]
    assert "MANAscore" in PRIORITY_CONTEXT_SIGNATURES["blood-tumor"]
    assert "TRTpred" in resolve_signatures("solid-tumor", "cd8")
    assert "TRTpred" in resolve_signatures("solid-tumor", "cd4")
    assert "TRTpred" in resolve_signatures("blood-tumor", "cd8")
    assert "MANAscore" in resolve_signatures("blood-tumor", "cd8")

    # Resting viral-memory panels excluded from tumor Tier-2 backfill
    for ctx in ("solid-tumor", "blood-tumor", "mpe"):
        bf = BACKFILL_CONTEXT_SIGNATURES[ctx]
        assert bf == ("AIM", "AcuteActivation", "Proliferation")
        assert "CirculatingMemory" not in bf
        assert "Differentiated" not in bf
        assert "Cytolytic" not in bf

    assert BACKFILL_CONTEXT_SIGNATURES["blood"] is None
    assert BACKFILL_CONTEXT_SIGNATURES["generic"] is None
    assert "--external-scores" in " ".join(CONTEXT_ONTOLOGY["heme"].recommended_flags)
    assert tcrsift.BACKFILL_CONTEXT_SIGNATURES is BACKFILL_CONTEXT_SIGNATURES


def test_select_round_robin_respects_backfill_signatures():
    clones = pd.DataFrame(
        {
            "donor": ["p1"] * 3,
            "CDR3ab": ["A", "B", "C"],
            "eligible_for_review": [True, True, True],
        }
    )
    scores = pd.DataFrame(
        {
            "donor": ["p1"] * 3,
            "sample": ["s1"] * 3,
            "lineage": ["cd8"] * 3,
            "CDR3ab": ["A", "B", "C"],
            "cells": [5, 5, 5],
            "frequency": [0.2, 0.2, 0.2],
            # A passes Tier-1 TumorReactive; B passes Tier-2 AIM; C only passes excluded Differentiated
            "signature_TumorReactive": [3.0, -1.0, -1.0],
            "signature_TumorReactive_percentile": [1.0, 0.3, 0.3],
            "signature_TumorReactive_noise_floor": [0.5, 0.5, 0.5],
            "signature_AIM": [-1.0, 3.0, -1.0],
            "signature_AIM_percentile": [0.3, 1.0, 0.3],
            "signature_AIM_noise_floor": [0.5, 0.5, 0.5],
            "signature_Differentiated": [-1.0, -1.0, 3.0],
            "signature_Differentiated_percentile": [0.3, 0.3, 1.0],
            "signature_Differentiated_noise_floor": [0.5, 0.5, 0.5],
        }
    )
    picked = select_round_robin(
        clones,
        scores,
        ["TumorReactive", "AIM", "Differentiated"],
        max_clones=10,
        evidence="mean",
        priority_signatures=("TumorReactive",),
        backfill_signatures=("AIM",),
    )
    sel = set(picked.loc[picked["selected_for_review"], "CDR3ab"])
    assert sel == {"A", "B"}
    assert "C" not in sel

    # When backfill_signatures is None (e.g. flat or unconstrained backfill), C is included
    picked_all = select_round_robin(
        clones,
        scores,
        ["TumorReactive", "AIM", "Differentiated"],
        max_clones=10,
        evidence="mean",
        priority_signatures=("TumorReactive",),
        backfill_signatures=None,
    )
    assert set(picked_all.loc[picked_all["selected_for_review"], "CDR3ab"]) == {"A", "B", "C"}


def _make_cd4_treg_and_ext_adata() -> ad.AnnData:
    genes = [
        "CD3D", "CD3E", "CD4", "CD8A", "CD8B",
        "FOXP3", "IL2RA", "RTKN2", "IKZF2", "CTLA4",
        "TNFRSF9", "TNFRSF4", "CXCL13", "ENTPD1", "ITGAE",
        "PDCD1", "LAG3", "TIGIT", "HAVCR2", "GZMB", "PRF1",
        "NKG7", "IFNG", "MKI67", "TCF7", "CCR7", "SELL",
        "IL7R", "LEF1", "GZMK", "CD69", "CD40LG", "ACTB",
    ]
    gidx = {g: i for i, g in enumerate(genes)}
    # 4 clones x 4 cells = 16 cells:
    # - Clone 0 (TREG_FOXP3): high FOXP3 (4/4)
    # - Clone 1 (TREG_DROPOUT): FOXP3 dropout (0/4), high IL2RA (4/4) + RTKN2 (3/4)
    # - Clone 2 (EFF_IL2RA_ONLY): activated effector with IL2RA (3/4) but NO FOXP3/RTKN2/IKZF2
    # - Clone 3 (EFF_NEO): clean effector with high external ML score (TFiT)
    n_cells = 16
    X = np.zeros((n_cells, len(genes)), dtype=np.float32)
    X[:, gidx["CD3D"]] = 10.0
    X[:, gidx["CD4"]] = 10.0
    X[:, gidx["ACTB"]] = 5.0
    # Clone 0: classic FOXP3+ Treg
    X[0:4, gidx["FOXP3"]] = 8.0
    X[0:4, gidx["IL2RA"]] = 6.0
    X[0:4, gidx["TNFRSF9"]] = 8.0
    # Clone 1: FOXP3-dropout Treg (IL2RA+ RTKN2+)
    X[4:8, gidx["IL2RA"]] = 8.0
    X[4:7, gidx["RTKN2"]] = 6.0
    X[4:8, gidx["TNFRSF9"]] = 8.0
    # Clone 2: IL2RA+ activated non-Treg effector (must NOT be flagged as Treg)
    X[8:11, gidx["IL2RA"]] = 5.0
    X[8:12, gidx["CXCL13"]] = 8.0
    X[8:12, gidx["IFNG"]] = 6.0
    # Clone 3: high-TFiT effector clone
    X[12:16, gidx["GZMB"]] = 8.0
    X[12:16, gidx["PRF1"]] = 8.0

    obs = pd.DataFrame(
        {
            "barcode": [f"BC{i}-1" for i in range(n_cells)],
            "sample": ["S1"] * n_cells,
            "patient_id": ["P1"] * n_cells,
            "CDR3_alpha": (
                ["CAVTREGF"] * 4
                + ["CAVTREGD"] * 4
                + ["CAVEFFIL"] * 4
                + ["CAVEFFNEF"] * 4
            ),
            "CDR3_beta": (
                ["CASSTREGF"] * 4
                + ["CASSTREGD"] * 4
                + ["CASSEFFIL"] * 4
                + ["CASSEFFNEF"] * 4
            ),
            "CDR3ab": (
                ["CAVTREGF_CASSTREGF"] * 4
                + ["CAVTREGD_CASSTREGD"] * 4
                + ["CAVEFFIL_CASSEFFIL"] * 4
                + ["CAVEFFNEF_CASSEFFNEF"] * 4
            ),
            "TRA_1_umis": [10] * n_cells,
            "TRB_1_umis": [10] * n_cells,
            "TRA_1_v_gene": ["TRAV1-2"] * n_cells,
            "TRB_1_v_gene": ["TRBV7-2"] * n_cells,
            "TRA_1_j_gene": ["TRAJ33"] * n_cells,
            "TRB_1_j_gene": ["TRBJ2-1"] * n_cells,
            "n_genes": [500] * n_cells,
            "total_counts": [2000] * n_cells,
            "pct_mito": [1.0] * n_cells,
            "CD3": [10.0] * n_cells,
            "CD4": [10.0] * n_cells,
            "CD8": [0.0] * n_cells,
        },
        index=[f"BC{i}-1" for i in range(n_cells)],
    )
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def test_treg_comarker_rescue_and_external_scores_end_to_end(tmp_path, monkeypatch):
    adata = _make_cd4_treg_and_ext_adata()

    class _DummySheet:
        species = "human"
        samples = []

        def __iter__(self):
            return iter([])

    monkeypatch.setattr("tcrsift.sample_sheet.load_sample_sheet", lambda _p: _DummySheet())
    monkeypatch.setattr("tcrsift.loader.load_samples", lambda _s, **_kw: adata.copy())

    sheet_path = tmp_path / "sheet.yaml"
    sheet_path.write_text("samples: []\n")

    # Write external ML scores CSV (e.g. TFiT probability per cell barcode)
    ext_csv = tmp_path / "tfit_scores.csv"
    pd.DataFrame(
        {
            "barcode": [f"BC{i}-1" for i in range(16)],
            "TFiT": [0.05] * 4 + [0.05] * 4 + [0.10] * 4 + [0.98] * 4,
        }
    ).to_csv(ext_csv, index=False)

    out_dir = tmp_path / "out_rescue"
    clonotypes, candidates = run_til_prioritize(
        PrioritizeConfig(
            sample_sheet=sheet_path,
            output_dir=out_dir,
            context="solid-tumor",
            tcell_type="cd4",
            signatures=["AIM"],
            signature_cutoff="legacy",
            min_signature_score=0.5,
            signature_quantile=0.5,
            min_cd3=1,
            exclude_treg=True,
            treg_comarker_rescue=True,
            external_scores=ext_csv,
        )
    )
    by_a = clonotypes.set_index("CDR3_alpha")
    # Classic FOXP3+ Treg flagged directly
    assert bool(by_a.loc["CAVTREGF", "is_treg_like"]) is True
    assert bool(by_a.loc["CAVTREGF", "treg_comarker_rescued"]) is False
    # FOXP3-dropout Treg rescued via IL2RA + RTKN2 co-markers
    assert bool(by_a.loc["CAVTREGD", "is_treg_like"]) is True
    assert bool(by_a.loc["CAVTREGD", "treg_comarker_rescued"]) is True
    # IL2RA-only activated effector NOT falsely flagged as Treg
    assert bool(by_a.loc["CAVEFFIL", "is_treg_like"]) is False
    # High-TFiT effector NOT flagged and selected via external TFiT Tier-1 score!
    assert bool(by_a.loc["CAVEFFNEF", "is_treg_like"]) is False
    assert "CAVEFFNEF" in set(candidates["CDR3_alpha"])
    assert by_a.loc["CAVEFFNEF", "selected_signature"] == "TFiT"
    # Repertoire summary emitted automatically
    rep_csv = out_dir / "repertoire_summary.csv"
    assert rep_csv.exists()
    rep = pd.read_csv(rep_csv)
    assert len(rep) == 1
    assert int(rep.loc[0, "n_clones"]) == 4
    assert int(rep.loc[0, "n_cells"]) == 16

    # Opt-out (--no-treg-comarker-rescue) reverts to strict FOXP3-only
    out_strict = tmp_path / "out_strict"
    cl_strict, _ = run_til_prioritize(
        PrioritizeConfig(
            sample_sheet=sheet_path,
            output_dir=out_strict,
            context="solid-tumor",
            tcell_type="cd4",
            signatures=["AIM"],
            signature_cutoff="legacy",
            min_signature_score=-10.0,
            signature_quantile=0.0,
            min_cd3=1,
            exclude_treg=True,
            treg_comarker_rescue=False,
        )
    )
    by_a_strict = cl_strict.set_index("CDR3_alpha")
    assert bool(by_a_strict.loc["CAVTREGF", "is_treg_like"]) is True
    assert bool(by_a_strict.loc["CAVTREGD", "is_treg_like"]) is False


def test_cli_parses_external_scores_and_treg_comarker_flags():
    parser = create_parser()
    args = parser.parse_args(
        [
            "prioritize",
            "samples.yaml",
            "-o",
            "out",
            "--external-scores",
            "tfit.csv",
            "--external-score-cols",
            "TFiT",
            "PredicTCR",
            "--no-treg-comarker-rescue",
        ]
    )
    assert str(args.external_scores) == "tfit.csv"
    assert args.external_score_cols == ["TFiT", "PredicTCR"]
    assert args.treg_comarker_rescue is False


def test_summarize_repertoire_and_cluster_tcr_motifs():
    df = pd.DataFrame(
        {
            "donor": ["D1", "D1", "D2", "D2"],
            "cell_count": [50, 10, 40, 1],
            "CDR3_alpha": ["CAVSDGGSQGNLIF", "CAVSDGGSQGNLIF", "CAVSDGGSQGNLIF", "CAALYNQGGKLIF"],
            "CDR3_beta": ["CASSIRSSYEQYF", "CASSIRASYEQYF", "CASSIRSSYEQYF", "CASSLGTGGNEQFF"],
            "alpha_v_gene": ["TRAV12-2", "TRAV12-2", "TRAV12-2", "TRAV21"],
            "beta_v_gene": ["TRBV19", "TRBV19", "TRBV19", "TRBV6-5"],
        }
    )
    summary = summarize_repertoire(df, group_col="donor", count_col="cell_count")
    assert list(summary["donor"]) == ["D1", "D2"]
    assert list(summary["n_clones"]) == [2, 2]
    assert list(summary["n_cells"]) == [60, 41]
    assert summary.loc[summary["donor"] == "D2", "singleton_fraction"].iloc[0] == pytest.approx(0.5)
    assert 0.0 <= summary["clonality"].iloc[0] <= 1.0
    assert 0.0 <= summary["gini_index"].iloc[0] <= 1.0
    assert summary["d50"].iloc[0] == 1

    # Paired TCRdist convergence clustering: first 3 clones are 1-AA neighbors sharing TRAV12-2/TRBV19
    clustered = cluster_tcr_motifs(df, radius=24, paired=True, species="human")
    assert list(clustered["motif_cluster_size"]) == [3, 3, 3, 1]
    assert list(clustered["motif_cluster_n_donors"]) == [2, 2, 2, 1]
    assert list(clustered["motif_is_convergent"]) == [True, True, True, False]
    assert clustered["motif_cluster_id"].iloc[0] == clustered["motif_cluster_id"].iloc[1] == clustered["motif_cluster_id"].iloc[2]
    assert clustered["motif_cluster_id"].iloc[3] != clustered["motif_cluster_id"].iloc[0]
    assert tcrsift.summarize_repertoire is summarize_repertoire
    assert tcrsift.cluster_tcr_motifs is cluster_tcr_motifs
