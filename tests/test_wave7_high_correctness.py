# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Regression tests for Wave 1 high-severity joining, naming, and normalization fixes."""

from __future__ import annotations

import json
import logging

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from tcrsift.annotate_tcrs import (
    add_gex_signature_scores,
    add_pairing_promiscuity,
    prism_deflate_scores,
)
from tcrsift.clonotype import (
    aggregate_clonotypes,
    build_clone_sample_long,
    calculate_clone_frequencies,
)
from tcrsift.genes import adata_symbol_array
from tcrsift.gex import (
    _score_gene_block,
    augment_with_gex,
    compute_signature_scores_per_clonotype,
)
from tcrsift.signature_background import calibrate_signature_background
from tcrsift.signature_methods import (
    _score_genes_adata,
    expression_frame_from_adata,
    score_by_name,
    score_weighted_z,
)
from tcrsift.til import get_til_summary, match_til
from tcrsift.til_prioritize import _attach_external_scores


def test_augment_with_gex_scopes_multi_sample_barcodes(tmp_path, monkeypatch):
    """Multi-sample identical 10x barcodes must resolve by (sample, barcode), not overwrite."""
    import scanpy as sc

    gex_file = tmp_path / "matrix.h5"
    gex_file.write_bytes(b"fake")

    adata = ad.AnnData(np.array([[10.0, 1.0], [99.0, 2.0]]))
    adata.var_names = ["CD8A", "CD4"]
    adata.obs_names = ["ACGT-1", "ACGT-1"]
    adata.obs["sample"] = ["S1", "S2"]

    monkeypatch.setattr(sc, "read_10x_h5", lambda _: adata)

    df = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S1"],
            "barcode": ["ACGT-1", "ACGT-1", "MISSING-1"],
        }
    )
    out = augment_with_gex(
        df,
        gex_file,
        gene_list=["CD8A", "CD4"],
        gene_groups={},
        include_qc=False,
        verbose=False,
    )
    assert out.loc[0, "gex.CD8A"] == pytest.approx(10.0)
    assert out.loc[1, "gex.CD8A"] == pytest.approx(99.0)
    assert pd.isna(out.loc[2, "gex.CD8A"])


def test_augment_with_gex_warns_on_duplicate_obs_names_without_sample(
    tmp_path, monkeypatch, caplog
):
    """Duplicate obs_names without a shared sample column should warn and keep first."""
    import scanpy as sc

    gex_file = tmp_path / "matrix.h5"
    gex_file.write_bytes(b"fake")

    adata = ad.AnnData(np.array([[10.0], [99.0]]))
    adata.var_names = ["CD8A"]
    adata.obs_names = ["ACGT-1", "ACGT-1"]

    monkeypatch.setattr(sc, "read_10x_h5", lambda _: adata)
    df = pd.DataFrame({"barcode": ["ACGT-1"]})

    with caplog.at_level(logging.WARNING):
        out = augment_with_gex(
            df,
            gex_file,
            gene_list=["CD8A"],
            gene_groups={},
            include_qc=False,
            verbose=False,
        )
    assert out.loc[0, "gex.CD8A"] == pytest.approx(10.0)
    assert any("Duplicate obs_names" in rec.message for rec in caplog.records)


def test_score_gene_block_preserves_unmatched_nan_cells():
    """Unmatched (NaN) GEX cells must remain NaN and not pollute cohort z-scores or clones."""
    frame = pd.DataFrame(
        {
            "CDR3_pair": ["A/B", "A/B", "C/D", "E/F"],
            "gex.G1": [10.0, np.nan, 0.0, np.nan],
            "gex.G2": [10.0, np.nan, 0.0, np.nan],
        }
    )
    raw_scores = _score_gene_block(frame, ["gex.G1", "gex.G2"], zscore=True)
    assert np.isfinite(raw_scores[0])
    assert np.isnan(raw_scores[1])
    assert np.isfinite(raw_scores[2])
    assert np.isnan(raw_scores[3])
    # Matched cells A/B (10) and C/D (0) should have symmetric +/- 1 z-scores, unaffected by NaN rows
    assert raw_scores[0] == pytest.approx(1.0)
    assert raw_scores[2] == pytest.approx(-1.0)

    per_clone = compute_signature_scores_per_clonotype(
        frame,
        signatures={"S": ("G1", "G2")},
        cd8_only=False,
        zscore=True,
        verbose=False,
    ).set_index("CDR3_pair")
    assert per_clone.loc["A/B", "signature_S"] == pytest.approx(1.0)
    assert per_clone.loc["C/D", "signature_S"] == pytest.approx(-1.0)
    assert pd.isna(per_clone.loc["E/F", "signature_S"])


def test_add_pairing_promiscuity_ignores_stringified_missing_and_whitespace():
    """Stringified None/<NA>/null and whitespace CDR3s must not inflate promiscuity."""
    df = pd.DataFrame(
        {
            "donor": ["P1"] * 5,
            "CDR3_alpha": ["None", " <NA> ", "null", " CAVAAA ", "CAVAAA"],
            "CDR3_beta": ["CASSB1", "CASSB2", "CASSB1", "CASSB1", " CASSB1 "],
            "cell_count": [10, 10, 10, 5, 5],
        }
    )
    out = add_pairing_promiscuity(df, group_col="donor")
    # Invalid alpha rows are unpaired -> k_alpha=0, k_beta=0, alpha_promiscuous=False
    assert not out.loc[0, "alpha_promiscuous"]
    assert not out.loc[1, "alpha_promiscuous"]
    assert not out.loc[2, "alpha_promiscuous"]
    # Real paired rows (3 and 4) collapse via stripped strings to 1 unique partner each
    assert out.loc[3, "alpha_beta_promiscuity"] == 1
    assert out.loc[3, "beta_alpha_promiscuity"] == 1
    assert out.loc[3, "chain_exclusivity"] == pytest.approx(1.0)


def test_add_gex_signature_scores_isolates_donors_and_respects_log1p():
    """Public clones shared across donors must not pool GEX scores; log1p=False must be respected."""
    per_cell = pd.DataFrame(
        {
            "donor": ["D1", "D1", "D2", "D2"],
            "CDR3ab": ["PUB", "OTHER1", "PUB", "OTHER2"],
            # Already scaled/negative values: log1p=True would fail/distort, log1p=False preserves
            "gex.TNFRSF9": [5.0, -5.0, -5.0, 5.0],
            "gex.MKI67": [5.0, -5.0, -5.0, 5.0],
        }
    )
    clones = pd.DataFrame(
        {
            "donor": ["D1", "D2"],
            "CDR3ab": ["PUB", "PUB"],
        }
    )
    out = add_gex_signature_scores(
        clones,
        per_cell,
        signatures={"act": "AcuteActivation"},
        clone_col="CDR3ab",
        group_col="donor",
        log1p=False,
    )
    assert out.loc[0, "act"] == pytest.approx(1.0)
    assert out.loc[1, "act"] == pytest.approx(-1.0)


def test_prism_deflate_scores_handles_builtin_column_names():
    """Passing a built-in promiscuity/exclusivity column name must not crash on duplicate cols."""
    rep = pd.DataFrame(
        {
            "donor": ["D1", "D1"],
            "CDR3_alpha": ["CAVA", "CAVA"],
            "CDR3_beta": ["CASS1", "CASS2"],
            "cell_count": [10, 10],
            "score": [2.0, 1.0],
        }
    )
    out = prism_deflate_scores(
        rep,
        ["score"],
        full_repertoire=rep,
        donor_col="donor",
        promiscuity_col="alpha_beta_promiscuity",
        exclusivity_col="alpha_exclusivity",
    )
    assert len(out) == 2
    assert (out["alpha_beta_promiscuity"] == 2).all()
    assert np.allclose(out["alpha_exclusivity"], 0.5)


def test_match_til_prevents_cross_donor_false_confirmation_and_strips_cdr3ab():
    """DonorA culture clones must not match DonorB TIL; internal whitespace around '_' is stripped."""
    culture = pd.DataFrame(
        {
            "donor": ["DonorA", "DonorB"],
            "CDR3ab": [" CAVA _ CASSB ", "CAVA_CASSB"],
        }
    )
    til_df = pd.DataFrame(
        {
            "patient_id": ["DonorB"] * 5,
            "CDR3_alpha": ["CAVA"] * 5,
            "CDR3_beta": ["CASSB"] * 5,
        }
    )
    res = match_til(culture, {"TIL_B": til_df}, match_by="CDR3ab", min_til_cells=1)
    assert not bool(res.loc[0, "til_match"])
    assert res.loc[0, "til_cell_count"] == 0
    assert res.loc[0, "max_til_cells_per_donor"] == 0
    assert json.loads(res.loc[0, "til_cells_per_donor"]) == {}

    assert bool(res.loc[1, "til_match"])
    assert res.loc[1, "til_cell_count"] == 5
    assert res.loc[1, "max_til_cells_per_donor"] == 5
    assert json.loads(res.loc[1, "til_cells_per_donor"]) == {"DonorB": 5}


def test_get_til_summary_handles_stringified_til_match_with_tier():
    """Stringified til_match column with tier present must not raise TypeError."""
    df = pd.DataFrame(
        {
            "CDR3ab": ["A_B", "C_D"],
            "til_match": ["True", "False"],
            "til_cell_count": [5, 0],
            "til_frequency": [0.1, 0.0],
            "tier": ["Tier 1", "Tier 1"],
        }
    )
    summary = get_til_summary(df)
    assert summary["til_matched_clones"] == 1
    assert summary["recovery_by_tier"]["Tier 1"] == pytest.approx(0.5)


def test_calculate_clone_frequencies_no_cartesian_explosion_or_stale_columns():
    """Public CDR3ab across multiple donor rows must not explode rows or emit *_new columns."""
    obs = pd.DataFrame(
        {
            "donor": ["D1", "D1", "D2", "D2"],
            "sample": ["S1", "S1", "S2", "S2"],
            "CDR3_alpha": ["CAVA", "CAVB", "CAVA", "CAVC"],
            "CDR3_beta": ["CASS1", "CASS2", "CASS1", "CASS3"],
        }
    )
    adata = ad.AnnData(np.zeros((4, 1)), obs=obs)
    clones = pd.DataFrame(
        {
            "donor": ["D1", "D2"],
            "CDR3ab": ["CAVA_CASS1", "CAVA_CASS1"],
        }
    )
    res1 = calculate_clone_frequencies(clones, adata, min_umi=0)
    assert len(res1) == 2
    assert res1.loc[0, "sample_frequencies"] == {"S1": 0.5}
    assert res1.loc[1, "sample_frequencies"] == {"S2": 0.5}
    # Re-running must not leave *_new columns
    res2 = calculate_clone_frequencies(res1, adata, min_umi=0)
    assert len(res2) == 2
    assert not any(c.endswith("_new") for c in res2.columns)


def test_clonotype_attribution_cell_barcode_and_clean_cdr3_helpers():
    """Existing cell_barcode in obs, stringified None in CDR3b_only, and whitespace in long table."""
    obs = pd.DataFrame(
        {
            "cell_barcode": ["bc1", "bc2"],
            "sample": ["S1", "S1"],
            "CDR3_alpha": [" CAVA ", "None"],
            "CDR3_beta": [" CASS1 ", "CASS1"],
            "TRA_1_umis": [10, 50],
            "TRB_1_umis": [10, 10],
        },
        index=["bc1", "bc2"],
    )
    adata = ad.AnnData(np.zeros((2, 1)), obs=obs)
    # _aggregate_with_attribution via aggregate_clonotypes(attribution=AttributionConfig(enabled=True))
    from tcrsift.config import AttributionConfig

    clones = aggregate_clonotypes(
        adata,
        attribution=AttributionConfig(enabled=True),
        min_umi=1,
        verbose=False,
        show_progress=False,
    )
    assert len(clones) == 1
    # CDR3b_only must not pick literal "None" even though it has higher UMI
    clones_b = aggregate_clonotypes(
        adata, group_by="CDR3b_only", min_umi=1, verbose=False, show_progress=False
    )
    assert clones_b.loc[0, "CDR3_alpha"] == "CAVA"
    # build_clone_sample_long must strip whitespace and reject "None"
    long_df = build_clone_sample_long(adata, min_umi=1)
    assert long_df["CDR3ab"].tolist() == ["CAVA_CASS1"]


def test_score_genes_adata_deduplicates_duplicate_symbols_and_handles_nans():
    """Duplicate gene symbols (including all-zero copies) must pick one highest-mean column."""
    # Raw counts: two copies of CXCL13 (copy 0 all-zero, copy 1 high in cell 0) + background genes
    n_cells = 12
    X = np.ones((n_cells, 22), dtype=float)
    X[:, 0] = 0.0  # all-zero duplicate copy of CXCL13
    X[0, 1] = 500.0  # expressed duplicate copy of CXCL13
    X[1:, 1] = 1.0
    X[2, 2] = np.nan  # single NaN in background gene must not disable CP10K + log1p
    adata = ad.AnnData(X)
    adata.var_names = ["CXCL13", "CXCL13", *[f"BG{i}" for i in range(20)]]
    adata.obs_names = [f"c{i}" for i in range(n_cells)]

    # Deduplicated single-copy score must NOT be half-diluted (~249) by the all-zero duplicate copy
    s_dup = _score_genes_adata(adata, ["CXCL13"], apply_log1p=False)
    assert s_dup.iloc[0] > 490.0
    assert abs(s_dup.iloc[1]) < 1.0

    # expression_frame_from_adata must prefer finite copy over NaN copy
    X_dup = np.array([[np.nan, 5.0], [np.nan, 7.0]])
    adata_nan = ad.AnnData(X_dup)
    adata_nan.var_names = ["GZMB", "GZMB"]
    ef = expression_frame_from_adata(adata_nan, ["GZMB"])
    np.testing.assert_allclose(ef["GZMB"].to_numpy(), [5.0, 7.0])

    # score_weighted_z must return NaN (not 0.0) for all-NaN cells
    from tcrsift.signature_methods import Signature

    expr_nan = pd.DataFrame({"G1": [1.0, 3.0, np.nan], "G2": [2.0, 4.0, np.nan]})
    wz = score_weighted_z(
        expr_nan, Signature(name="T", genes_up=("G1", "G2")), log1p=False
    )
    assert np.isfinite(wz.iloc[0])
    assert pd.isna(wz.iloc[2])

    # score_by_name on dense raw counts with a NaN must still trigger CP10K + log1p
    X_raw = np.full((6, 4), 100.0)
    X_raw[0, 0] = 5000.0
    X_raw[1, 3] = np.nan
    adata_raw = ad.AnnData(X_raw)
    adata_raw.var_names = ["TNFRSF9", "MKI67", "IFNG", "OTHER"]
    scores_raw = score_by_name(adata_raw, "AcuteActivation", log1p=None, on_missing="ignore")
    assert np.isfinite(scores_raw.iloc[0])
    assert scores_raw.iloc[0] > scores_raw.iloc[2]


def test_calibrate_signature_background_small_stratum_not_empty():
    """Small strata (n <= 10 at high_quantile=0.9) must still identify top high cell."""
    values = np.arange(10, dtype=float)
    cells = pd.DataFrame(
        {
            "donor": "p",
            "sample": "s",
            "lineage": "cd8",
            "CDR3ab": [f"c{i}" for i in range(10)],
            "signature_X": values,
        }
    )
    scores = cells.assign(cells=1)
    result, audit = calibrate_signature_background(scores, cells, ["X"], high_quantile=0.9)
    assert audit["background_high_cells"].iloc[0] == 1
    assert result.loc[result["CDR3ab"] == "c9", "signature_X_high_cells"].iloc[0] == 1
    assert result.loc[result["CDR3ab"] == "c9", "signature_X_subset_tail_probability"].iloc[0] < 1.0


def test_adata_symbol_array_falls_back_past_stringified_none():
    """Literal 'None'/'<NA>'/'null' in gene_symbols must fall back to var_names/Ensembl."""
    adata = ad.AnnData(sp.csr_matrix((2, 3)))
    adata.var_names = ["ENSG00000172116", "CD8A", "GZMB"]
    adata.var["gene_symbols"] = ["None", "<NA>", "null"]
    syms = adata_symbol_array(adata, use_pyensembl=False)
    # ENSG00000172116 -> CD8B via shipped table; CD8A and GZMB fall back to var_names
    assert syms[0] == "CD8B"
    assert syms[1] == "CD8A"
    assert syms[2] == "GZMB"


def test_attach_external_scores_sanitizes_missing_keys_and_derives_beta(tmp_path, caplog):
    """Missing CDR3 tokens must not cross-join; CDR3_beta derives from CDR3ab; barcode warns."""
    obs = pd.DataFrame(
        {
            "sample": ["S1", "S1", "S2"],
            "barcode": ["ACGT-1", "TTTT-1", "ACGT-1"],
            "patient_id": ["P1", "P1", "P2"],
            "CDR3ab": [" cava_cassb ", None, "CAVD_CASSE"],
        },
        index=["S1_0", "S1_1", "S2_0"],
    )
    adata = ad.AnnData(np.zeros((3, 1)), obs=obs)

    # 1) External CSV keyed on CDR3_beta (absent on obs -> derived from CDR3ab) + blank/NaN row
    ext_beta = tmp_path / "ext_beta.csv"
    pd.DataFrame(
        {
            "CDR3_beta": [" cassb ", None, "None"],
            "TFiT": [0.95, 0.50, 0.40],
        }
    ).to_csv(ext_beta, index=False)

    added = _attach_external_scores(adata, ext_beta, None, [])
    assert added == ["TFiT"]
    assert adata.obs.loc["S1_0", "signature_TFiT"] == pytest.approx(0.95)
    # Missing CDR3ab row MUST NOT match the blank/None rows in ext_beta!
    assert pd.isna(adata.obs.loc["S1_1", "signature_TFiT"])
    assert pd.isna(adata.obs.loc["S2_0", "signature_TFiT"])

    # 2) Bare barcode join across multi-sample duplicate barcodes must warn
    ext_bc = tmp_path / "ext_bc.csv"
    pd.DataFrame({"barcode": ["ACGT-1"], "PredicTCR": [0.8]}).to_csv(ext_bc, index=False)
    with caplog.at_level(logging.WARNING):
        added2 = _attach_external_scores(adata, ext_bc, None, added)
    assert added2 == ["PredicTCR"]
    assert any("bare 'barcode'" in rec.message for rec in caplog.records)
