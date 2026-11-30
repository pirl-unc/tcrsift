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

"""Regression tests for Wave 4B fixes (#442, #443, #444, #445)."""

from __future__ import annotations

from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd

from tcrsift.candidate import compute_signature_picks_per_method
from tcrsift.config import LoadConfig
from tcrsift.filter import assign_tiers_threshold, clone_clears_tier, filter_clonotypes
from tcrsift.model import analytical_logistic_threshold
from tcrsift.prioritize import filter_cells
from tcrsift.qc import (
    cell_qc_funnel,
    cross_lineage_doublets,
    read_cellranger_metrics,
    sample_integrity_qc,
)
from tcrsift.qc_battery import _count_true, check_source, check_synth
from tcrsift.signature_methods import score_by_name
from tcrsift.sort_qc import sort_signature_consistency_from_adata


class TestQCFixes:
    """Issue #442: cross_lineage_doublets use_raw=False, config None bounds, NaN gex_dir."""

    def test_cross_lineage_doublets_ignores_stale_raw(self):
        genes = ["CD3D", "CD3E", "MS4A1", "CD79A"] + [f"BG{i}" for i in range(30)]
        rng = np.random.default_rng(7)
        X = rng.poisson(2.0, size=(20, len(genes))).astype(float)
        X[:10, :2] += 15.0  # T cells
        X[10:, 2:4] += 15.0  # B cells
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(index=[f"c{i}" for i in range(20)]),
            var=pd.DataFrame(index=genes),
        )
        # Attach a mismatched/smaller .raw that would crash score_genes without use_raw=False
        adata.raw = ad.AnnData(
            X=np.zeros((20, 5), dtype=float),
            obs=adata.obs.copy(),
            var=pd.DataFrame(index=[f"OTHER{i}" for i in range(5)]),
        )
        flags = cross_lineage_doublets(adata, species="human")
        assert len(flags) == 20
        assert flags.dtype == bool

    def test_cell_qc_funnel_respects_explicit_none_on_config(self):
        genes = ["MT-CO1"] + [f"G{i}" for i in range(10)]
        X = np.ones((4, len(genes)), dtype=float)  # 11 genes, 11 counts per cell
        X[:, 0] = 0.0  # 0% mito
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame({"sample": ["S1"] * 4}, index=[f"c{i}" for i in range(4)]),
            var=pd.DataFrame(index=genes),
        )
        cfg = LoadConfig(
            min_genes=None,
            max_genes=None,
            min_counts=None,
            max_counts=None,
            min_mito_pct=None,
            max_mito_pct=None,
        )
        filtered, _wf = cell_qc_funnel(adata, config=cfg)
        assert filtered.n_obs == 4

    def test_read_cellranger_metrics_handles_nan_and_picks_first_valid_dir(self, tmp_path):
        assert read_cellranger_metrics(np.nan) == {}
        assert read_cellranger_metrics(pd.NA) == {}
        assert read_cellranger_metrics("   ") == {}

        sample_dir = tmp_path / "outs"
        sample_dir.mkdir()
        (sample_dir / "metrics_summary.csv").write_text(
            "Sample ID,Chemistry\nS_REAL,Single Cell 5' PE\n"
        )
        adata = ad.AnnData(
            X=np.ones((2, 2), dtype=float),
            obs=pd.DataFrame(
                {
                    "sample": ["S1", "S1"],
                    "gex_dir": [np.nan, str(sample_dir)],
                    "CDR3_alpha": ["CAA", "CAA"],
                    "CDR3_beta": ["CASS", "CASS"],
                },
                index=["c1", "c2"],
            ),
            var=pd.DataFrame(index=["G1", "G2"]),
        )
        qc_df = sample_integrity_qc(adata)
        assert len(qc_df) == 1
        assert "S_REAL" in str(qc_df.iloc[0].to_dict())


class TestQCBatteryFixes:
    """Issue #443: stringified bools, disjoint source cohorts, NaN cell_count, missing keys."""

    def test_count_true_handles_stringified_booleans(self):
        df = pd.DataFrame({"flag": ["True", "true", "False", "1", None, True]})
        assert _count_true(df, "flag") == 4

    def test_check_source_fails_disjoint_cohort_and_nan_cell_count(self):
        src = pd.DataFrame(
            {
                "CDR3ab": ["A_B", "C_D"],
                "CDR3_alpha": ["A", "C"],
                "CDR3_beta": ["B", "D"],
                "cell_count": [10, 5],
            }
        )
        disjoint = pd.DataFrame(
            {
                "CDR3ab": ["X_Y"],
                "CDR3_alpha": ["X"],
                "CDR3_beta": ["Y"],
                "cell_count": [10],
            }
        )
        res_disjoint = check_source(disjoint, src)
        assert res_disjoint.status == "FAIL"

        # One-sided NaN cell_count must fail
        nan_cc = pd.DataFrame(
            {
                "CDR3ab": ["A_B"],
                "CDR3_alpha": ["A"],
                "CDR3_beta": ["B"],
                "cell_count": [np.nan],
            }
        )
        res_nan = check_source(nan_cc, src)
        assert res_nan.status == "FAIL"

        # Genuine dual-alpha secondary with parent selected_clone in source passes
        dual = pd.DataFrame(
            {
                "CDR3ab": ["A_B", "A2_B"],
                "selected_clone": ["A_B", "A_B"],
                "dual_alpha_variant": [None, "alpha2"],
                "CDR3_alpha": ["A", "A2"],
                "CDR3_beta": ["B", "B"],
                "cell_count": [10, 10],
            }
        )
        res_dual = check_source(dual, src)
        assert res_dual.status == "PASS"

    def test_check_synth_without_selected_clone_or_cdr3ab(self):
        df = pd.DataFrame(
            {
                "single_chain_aa": ["MAAA", "MBBB"],
                "construct_contig_verified": ["True", "True"],
                "synth_duplicate_construct": ["False", "False"],
                "synth_alpha_beta_swap": ["False", "False"],
            }
        )
        res = check_synth(df)
        assert res.status == "PASS"


class TestSortQCAndSignatureNormalizationFixes:
    """Issue #444: negative/scaled sort_qc skips log1p; integer counts <=25 get CP10K+log1p."""

    def test_sort_qc_skips_log1p_on_negative_scaled_matrix(self):
        genes = ["TNFRSF9", "IL2RA", "CD69", "IFNG", "GZMB", "PRF1"] + [f"BG{i}" for i in range(10)]
        rng = np.random.default_rng(42)
        X = rng.normal(0.0, 1.0, size=(20, len(genes)))  # contains negative z-scores!
        X[:10, :3] += 2.0
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(
                {"enrichment_method": ["AIMpos"] * 10 + ["CTYneg"] * 10, "patient_id": ["D1"] * 20},
                index=[f"c{i}" for i in range(20)],
            ),
            var=pd.DataFrame(index=genes),
        )
        res = sort_signature_consistency_from_adata(adata)
        assert not res.empty
        z_cols = [c for c in res.columns if c.startswith("z_")]
        assert z_cols
        for zc in z_cols:
            assert np.isfinite(res[zc].dropna()).all()

    def test_signature_methods_cp10k_normalizes_low_max_integer_counts(self):
        # Two cells with identical relative composition (50% TNFRSF9, 50% BG0)
        # but 10x different total library depth, max count = 10 (<= 25).
        genes = ["TNFRSF9", "IL2RA", "BG0", "BG1"]
        X = np.array(
            [
                [1, 0, 1, 0],     # depth 2: 50% TNFRSF9
                [10, 0, 10, 0],   # depth 20: 50% TNFRSF9 (max <= 25!)
            ],
            dtype=float,
        )
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(index=["shallow", "deep"]),
            var=pd.DataFrame(index=genes),
        )
        scores = score_by_name(adata, "AIM", on_missing="ignore")
        # After CP10K normalization, identical proportions yield identical scores!
        assert np.isclose(scores.iloc[0], scores.iloc[1], atol=1e-6)


class TestFilterModelPrioritizeCandidateFixes:
    """Issue #445: case-insensitive BOTH, clone_clears_tier NaN, tier strictness, NaN FDR, pd.NA, str scores."""

    def test_filter_clonotypes_accepts_uppercase_both(self):
        cl = pd.DataFrame(
            {
                "CDR3ab": ["A_B", "C_D"],
                "CDR3_alpha": ["A", "C"],
                "CDR3_beta": ["B", "D"],
                "cell_count": [10, 10],
                "max_frequency": [0.1, 0.1],
                "Tcell_type_consensus": ["CD8", "CD4"],
            }
        )
        out = filter_clonotypes(cl, tcell_type="BOTH", min_cells=2, verbose=False)
        assert len(out) == 2

    def test_clone_clears_tier_and_strictness_with_max_conditions(self):
        tier_no_cap = {"min_cells": 2, "min_frequency": 0.01}
        assert clone_clears_tier(5, 0.05, tier_no_cap, n_conditions=np.nan) is True

        tier_defs = {
            "broad": {"min_cells": 2, "min_frequency": 0.01, "max_conditions": 3},
            "specific": {"min_cells": 2, "min_frequency": 0.01, "max_conditions": 1},
        }
        cl = pd.DataFrame(
            {
                "CDR3ab": ["SPEC", "BROAD"],
                "cell_count": [5, 5],
                "max_frequency": [0.05, 0.05],
                "n_samples": [1, 2],
            }
        )
        out = assign_tiers_threshold(cl, tier_definitions=tier_defs).set_index("CDR3ab")
        assert out.loc["SPEC", "tier"] == "specific"
        assert out.loc["BROAD", "tier"] == "broad"

    def test_analytical_logistic_threshold_nan_fdr_returns_inf(self):
        assert np.isinf(analytical_logistic_threshold(weight=10.0, fdr=float("nan")))
        assert np.isinf(analytical_logistic_threshold(weight=10.0, fdr=float("inf")))

    def test_prioritize_filter_cells_handles_nullable_int64_pd_na(self):
        obs = pd.DataFrame(
            {
                "sample": ["S1", "S1"],
                "is_CD8": [True, True],
                "is_CD4": [False, False],
                "CD3": pd.array([5, pd.NA], dtype="Int64"),
                "CDR3_alpha": ["CAAA", "CAAA"],
                "CDR3_beta": ["CASSA", "CASSA"],
                "TRA_1_umis": pd.array([10, pd.NA], dtype="Int64"),
                "TRB_1_umis": pd.array([10, 10], dtype="Int64"),
                "TRA_1_reads": pd.array([20, 20], dtype="Int64"),
                "TRB_1_reads": pd.array([20, 20], dtype="Int64"),
            },
            index=["c1", "c2"],
        )
        adata = ad.AnnData(X=np.ones((2, 2), dtype=float), obs=obs, var=pd.DataFrame(index=["G1", "G2"]))
        args = SimpleNamespace(
            tcell_type="cd8",
            min_cd3=1,
            min_vdj_umis=2,
            min_vdj_reads=0,
            min_expression=[],
            max_expression=[],
        )
        kept, _counts, _by_sample = filter_cells(adata, args)
        assert kept.n_obs == 1
        assert list(kept.obs_names) == ["c1"]

    def test_compute_signature_picks_coerces_string_scores_numerically(self):
        df = pd.DataFrame(
            {
                "CDR3ab": ["C_LOW", "C_HIGH", "C_BAD"],
                "method": ["M1", "M1", "M1"],
                "cells_in_method": [5, 5, 5],
                "signature_act": ["9.5", "10.2", "inf"],
            }
        )
        picks = compute_signature_picks_per_method(df, signatures=["act"], top_n=2)
        # Numerically 10.2 > 9.5 (lexicographically "9.5" > "10.2"), and "inf" is excluded
        assert picks["M1"]["act"] == ["C_HIGH", "C_LOW"]
