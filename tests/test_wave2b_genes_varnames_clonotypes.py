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

"""Regression tests for Wave 2B fixes (#426, #427, #428, #429)."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from tcrsift.annotate_cells import MarkerCountOverride, annotate_clusters, score_reference
from tcrsift.clonotype import (
    _pick_chain_representative,
    aggregate_clonotypes,
    build_clone_sample_long,
    calculate_clone_frequencies,
)
from tcrsift.cohort import cohort_overlap
from tcrsift.genes import canonicalize_gene, resolve_adata_var_indices
from tcrsift.gex import augment_with_gex
from tcrsift.loader import _extract_tcell_markers
from tcrsift.tcrdist import v_gene_distance


class TestCanonicalizeGeneMissingTokens:
    """Issue #426: Cell Ranger 'None' and missing tokens must return None."""

    @pytest.mark.parametrize("tok", ["None", "none", "NAN", "<NA>", "NA", "N/A", "null", "  ", ""])
    def test_missing_tokens_return_none(self, tok):
        assert canonicalize_gene(tok) is None

    def test_tcrdist_does_not_match_cellranger_none(self):
        assert v_gene_distance("None", "None", "beta") is None
        assert v_gene_distance("None", "TRBV19", "beta") is None


class TestDuplicateVarNamesDisambiguation:
    """Issue #427: duplicate var_names pick highest-mean column and don't crash annotate_clusters."""

    def test_extract_tcell_markers_picks_expressed_duplicate(self):
        X = csr_matrix([[0.0, 5.0, 0.0, 10.0], [0.0, 4.0, 0.0, 8.0]])
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(index=["c1", "c2"]),
            var=pd.DataFrame(index=["CD3D", "CD3D", "CD8A", "CD8A"]),
        )
        markers = _extract_tcell_markers(adata)
        assert list(markers["CD3D"]) == [5.0, 4.0]
        assert list(markers["CD8A"]) == [10.0, 8.0]

    def test_augment_with_gex_picks_highest_mean_duplicate_not_last(self, tmp_path):
        # Index 0 is expressed (50, 60, 40), index 1 is shadowed all-zero copy
        X = np.array([[50.0, 0.0, 10.0], [60.0, 0.0, 20.0], [40.0, 0.0, 30.0]])
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(index=["BC1", "BC2", "BC3"]),
            var=pd.DataFrame(index=["CD8A", "CD8A", "CD4"]),
        )
        _, idx_map = resolve_adata_var_indices(adata, ["CD8A", "CD4"])
        assert idx_map["CD8A"] == 0

        h5ad = tmp_path / "dup.h5ad"
        adata.write_h5ad(h5ad)
        df = pd.DataFrame({"barcode": ["BC1", "BC2", "BC3"], "CDR3_pair": ["A/B"] * 3})
        aug = augment_with_gex(df, h5ad, gene_list=["CD8A", "CD4"], verbose=False)
        assert list(aug["gex.CD8A"]) == [50.0, 60.0, 40.0]

    def test_annotate_clusters_handles_duplicate_var_names_without_crash(self):
        genes = ["CD3D", "CD3E", "CD3G", "CD8A", "FOXP3", "FOXP3", "MS4A1", "CD79A"] + [
            f"BG{i}" for i in range(20)
        ]
        X = np.zeros((6, len(genes)))
        X[:3, :4] = 4.0
        X[3:, 6:8] = 4.0
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame({"leiden": ["0"] * 3 + ["1"] * 3}),
            var=pd.DataFrame(index=genes),
        )
        score_reference(adata, species="human")
        ov = MarkerCountOverride(
            label="TestOverride",
            gene_set=("FOXP3",),
            min_distinct=2,  # must NOT trigger from duplicated FOXP3 column!
            count_col="n_foxp3_distinct",
        )
        labels = annotate_clusters(adata, species="human", overrides=[ov])
        assert labels["0"].startswith("CD8")
        assert labels["1"] == "B cell"
        assert (adata.obs["n_foxp3_distinct"] <= 1).all()


class TestSlot2RepresentativeAndUmis:
    """Issue #428: slot 2 full-length/higher-UMI contigs and UMI summaries."""

    def test_pick_chain_representative_prefers_full_vdj_in_slot2(self):
        clone_df = pd.DataFrame(
            {
                "TRA_1_cdr3": ["CAAA", "CAAX"],
                "TRA_2_cdr3": [None, "CAAA"],
                "TRA_1_umis": [2, 10],
                "TRA_2_umis": [np.nan, 50],
                "TRA_1_vdj_aa": [None, "FULL_X"],
                "TRA_2_vdj_aa": [None, "FULL_A"],
            }
        )
        prefix, rep = _pick_chain_representative(clone_df, "TRA", "CAAA")
        assert prefix == "TRA_2"
        assert rep["TRA_2_vdj_aa"] == "FULL_A"
        assert rep["TRA_2_umis"] == 50

    def test_aggregate_uses_slot2_umis_when_canonical_alpha_in_slot2(self):
        adata = ad.AnnData(
            obs=pd.DataFrame(
                {
                    "sample": ["s1", "s1"],
                    "CDR3_alpha": ["CAAA", "CAAA"],
                    "CDR3_beta": ["CASSA", "CASSA"],
                    "TRA_1_cdr3": ["CAAX", "CAAA"],
                    "TRA_2_cdr3": ["CAAA", None],
                    "TRA_1_umis": [2, 20],
                    "TRA_2_umis": [40, np.nan],
                    "TRB_1_umis": [10, 10],
                },
                index=["c1", "c2"],
            )
        )
        cl = aggregate_clonotypes(adata, min_umi=2, show_progress=False, verbose=False)
        # Cell c1 has CAAA in TRA_2 (40 UMIs), cell c2 has CAAA in TRA_1 (20 UMIs) -> mean 30, sum 60
        assert cl["alpha_umis_sum"].iloc[0] == pytest.approx(60.0)
        assert cl["alpha_umis_mean"].iloc[0] == pytest.approx(30.0)


class TestMissingCdr3TokensAndCloneFrequencies:
    """Issue #429: stringified missing CDR3 tokens and calculate_clone_frequencies."""

    def test_aggregate_and_long_reject_none_nan_cdr3_tokens(self):
        adata = ad.AnnData(
            obs=pd.DataFrame(
                {
                    "sample": ["s1", "s1", "s1"],
                    "CDR3_alpha": ["None", "CAAA", "nan"],
                    "CDR3_beta": ["CASSA", "CASSA", "CASSB"],
                    "TRA_1_umis": [10, 10, 10],
                    "TRB_1_umis": [10, 10, 10],
                },
                index=["c1", "c2", "c3"],
            )
        )
        cl = aggregate_clonotypes(adata, show_progress=False, verbose=False)
        assert list(cl["CDR3ab"]) == ["CAAA_CASSA"]
        assert cl["max_frequency"].iloc[0] == pytest.approx(1.0)

        long_df = build_clone_sample_long(adata)
        assert list(long_df["CDR3ab"]) == ["CAAA_CASSA"]
        assert long_df["frequency"].iloc[0] == pytest.approx(1.0)

    def test_calculate_clone_frequencies_cdr3b_only_min_umi_and_single_chain(self):
        # 1) CDR3b_only mode
        adata_b = ad.AnnData(
            obs=pd.DataFrame(
                {
                    "sample": ["s1", "s1"],
                    "CDR3_alpha": ["CAAA", "CAAB"],
                    "CDR3_beta": ["CASSA", "CASSA"],
                    "TRA_1_umis": [10, 10],
                    "TRB_1_umis": [10, 10],
                },
                index=["c1", "c2"],
            )
        )
        cl_b = aggregate_clonotypes(adata_b, group_by="CDR3b_only", show_progress=False, verbose=False)
        freq_b = calculate_clone_frequencies(cl_b, adata_b)
        assert freq_b["n_conditions_present"].iloc[0] == 1
        assert freq_b["sample_frequencies"].iloc[0] == {"s1": 1.0}

        # 2) Respects min_umi=2 consistently with aggregate_clonotypes
        adata_umi = ad.AnnData(
            obs=pd.DataFrame(
                {
                    "sample": ["s1", "s1"],
                    "CDR3_alpha": ["CAAA", "CAAB"],
                    "CDR3_beta": ["CASSA", "CASSB"],
                    "TRA_1_umis": [10, 1],
                    "TRB_1_umis": [10, 10],
                },
                index=["c1", "c2"],
            )
        )
        cl_u = aggregate_clonotypes(adata_umi, min_umi=2, show_progress=False, verbose=False)
        freq_u = calculate_clone_frequencies(cl_u, adata_umi, min_umi=2)
        assert freq_u["sample_frequencies"].iloc[0] == {"s1": 1.0}

        # 3) CDR3ab-only obs rejects NaN and single-chain "_CASSB"
        adata_sc = ad.AnnData(
            obs=pd.DataFrame(
                {"sample": ["s1", "s1", "s1"], "CDR3ab": ["CAAA_CASSA", "_CASSB", None]},
                index=["c1", "c2", "c3"],
            )
        )
        cl_sc = pd.DataFrame([{"CDR3ab": "CAAA_CASSA"}])
        freq_sc = calculate_clone_frequencies(cl_sc, adata_sc)
        assert freq_sc["sample_frequencies"].iloc[0] == {"s1": 1.0}

    def test_cohort_overlap_ignores_none_beta_tokens(self):
        clong = pd.DataFrame(
            {
                "donor": ["D1", "D2"],
                "CDR3ab": ["CAAA_CASSA", "CAAB_CASSB"],
                "cells": [10, 10],
                "CDR3_beta": ["None", "None"],
            }
        )
        ov = cohort_overlap(clong, include_beta_only=True)
        assert ov["jaccard_beta_only"].loc["D1", "D2"] == 0.0
