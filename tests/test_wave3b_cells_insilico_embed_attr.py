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

"""Regression tests for Wave 3B fixes (#432, #433, #434, #437)."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from tcrsift.annotate_cells import annotate_clusters, score_reference
from tcrsift.attribution import attribute_cells
from tcrsift.clonotype import (
    aggregate_clonotypes,
    build_clone_sample_long,
    export_clonotypes_airr,
    get_clonotype_summary,
)
from tcrsift.config import AttributionConfig
from tcrsift.embed import refine_cluster
from tcrsift.insilico_filter import FilterPredicate, insilico_mask


class TestAnnotateClustersNanStateFix:
    """Issue #432: NaN T-cell state scores must fall back to '(unspecified)'."""

    def test_all_nan_t_states_fall_back_to_unspecified(self):
        genes = ["CD3D", "CD3E", "CD3G", "CD8A", "MS4A1", "CD79A"] + [f"BG{i}" for i in range(20)]
        X = np.zeros((6, len(genes)))
        X[:3, 0:4] = 4.0  # cluster 0: CD8 T cell, ZERO T-state genes present
        X[3:, 4:6] = 4.0  # cluster 1: B cell
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame({"leiden": ["0"] * 3 + ["1"] * 3}, index=[f"c{i}" for i in range(6)]),
            var=pd.DataFrame(index=genes),
        )
        score_reference(adata, species="human")
        labels = annotate_clusters(adata, species="human")
        assert labels["0"] == "CD8 (unspecified)"
        assert labels["1"] == "B cell"


class TestInsilicoMaskRankMethodMinConstantFix:
    """Issue #433: constant scores must not pass 100% under rank_method='min'."""

    def test_rank_method_min_rejects_constant_score_column_and_group(self):
        df = pd.DataFrame({"s": [5.0, 5.0, 5.0, 5.0, 5.0]})
        m_min = insilico_mask(
            df, [FilterPredicate("s", "low", percentile=0.1, rank_method="min")]
        )
        assert m_min.tolist() == [False] * 5

        # Constant group vs varying group, including group_col named "_v"
        df_grp = pd.DataFrame(
            {"_v": ["G1", "G1", "G1", "G2", "G2", "G2"], "s": [5.0, 5.0, 5.0, 1.0, 2.0, 3.0]}
        )
        m_grp = insilico_mask(
            df_grp,
            [FilterPredicate("s", "low", percentile=0.4, rank_method="min")],
            group_col="_v",
        )
        assert m_grp.iloc[:3].tolist() == [False, False, False]
        assert m_grp.iloc[3:].tolist() == [True, False, False]


class TestRefineClusterBooleanMaskFix:
    """Issue #434: object-dtype and nullable-boolean masks must not become positional [0, 1]."""

    def test_object_bool_and_na_masks_select_intended_cells(self, monkeypatch):
        rng = np.random.default_rng(0)
        n = 60
        X = rng.poisson(2.0, size=(n, 15)).astype(float)
        adata = ad.AnnData(
            X=X,
            obs=pd.DataFrame(
                {"cell_type": ["A"] * 30 + ["B"] * 30},
                index=[f"cell_{i}" for i in range(n)],
            ),
            var=pd.DataFrame(index=[f"G{i}" for i in range(15)]),
        )

        seen_obs_names = []

        def _fake_reembed(sub, *args, **kwargs):
            seen_obs_names.append(list(sub.obs_names))
            return pd.Series(["0"] * sub.n_obs, index=sub.obs_names, dtype=object)

        monkeypatch.setattr("tcrsift.embed._reembed_leiden", _fake_reembed)

        # 1) Object-dtype bool Series selecting cells 30..59 (NOT cells 0 and 1!)
        obj_mask = pd.Series([False] * 30 + [True] * 30, dtype=object)
        refine_cluster(
            adata,
            mask=obj_mask,
            relabel_fn=lambda sub: "SubB",
            label_col="cell_type",
            min_cells=10,
        )
        assert len(seen_obs_names) == 1
        assert seen_obs_names[0] == [f"cell_{i}" for i in range(30, 60)]
        assert list(adata.obs["cell_type"][:30]) == ["A"] * 30
        assert list(adata.obs["cell_type"][30:]) == ["SubB"] * 30

        # 2) Object mask containing None/pd.NA does not crash
        seen_obs_names.clear()
        na_mask = pd.Series([None] * 30 + [True] * 30, dtype=object)
        refine_cluster(
            adata,
            mask=na_mask,
            relabel_fn=lambda sub: "SubB2",
            label_col="cell_type",
            min_cells=10,
        )
        assert seen_obs_names[0] == [f"cell_{i}" for i in range(30, 60)]
        assert list(adata.obs["cell_type"][30:]) == ["SubB2"] * 30

        # 3) Nullable pandas BooleanDtype mask with pd.NA
        seen_obs_names.clear()
        nullable_mask = pd.Series([pd.NA] * 30 + [True] * 30, dtype="boolean")
        refine_cluster(
            adata,
            mask=nullable_mask,
            relabel_fn=lambda sub: "SubB3",
            label_col="cell_type",
            min_cells=10,
        )
        assert seen_obs_names[0] == [f"cell_{i}" for i in range(30, 60)]
        assert list(adata.obs["cell_type"][30:]) == ["SubB3"] * 30


class TestAttributionAndFractionalCloneFixes:
    """Issue #437: multi-patient dual-alpha partners, attribution-only sample_meta, rounding."""

    def test_multi_patient_dual_alpha_preserves_merged_partners_for_both_canonicals(self):
        rows = []
        # P1: 5 complete A1_B, 1 complete A2_B, 3 dual (A1, A2, B) -> canon A1_B
        for i in range(5):
            rows.append(
                {
                    "sample": "S1",
                    "patient_id": "P1",
                    "CDR3_alpha": "CAAA1",
                    "CDR3_beta": "CASSB",
                    "TRA_1_cdr3": "CAAA1",
                    "TRA_2_cdr3": None,
                    "TRB_1_cdr3": "CASSB",
                    "TRA_1_umis": 10,
                    "TRB_1_umis": 10,
                }
            )
        rows.append(
            {
                "sample": "S1",
                "patient_id": "P1",
                "CDR3_alpha": "CAAA2",
                "CDR3_beta": "CASSB",
                "TRA_1_cdr3": "CAAA2",
                "TRA_2_cdr3": None,
                "TRB_1_cdr3": "CASSB",
                "TRA_1_umis": 10,
                "TRB_1_umis": 10,
            }
        )
        for i in range(3):
            rows.append(
                {
                    "sample": "S1",
                    "patient_id": "P1",
                    "CDR3_alpha": "CAAA1",
                    "CDR3_beta": "CASSB",
                    "TRA_1_cdr3": "CAAA1",
                    "TRA_2_cdr3": "CAAA2",
                    "TRB_1_cdr3": "CASSB",
                    "TRA_1_umis": 10,
                    "TRA_2_umis": 10,
                    "TRB_1_umis": 10,
                }
            )
        # P2: 1 complete A1_B, 5 complete A2_B, 3 dual (A1, A2, B) -> canon A2_B
        rows.append(
            {
                "sample": "S2",
                "patient_id": "P2",
                "CDR3_alpha": "CAAA1",
                "CDR3_beta": "CASSB",
                "TRA_1_cdr3": "CAAA1",
                "TRA_2_cdr3": None,
                "TRB_1_cdr3": "CASSB",
                "TRA_1_umis": 10,
                "TRB_1_umis": 10,
            }
        )
        for i in range(5):
            rows.append(
                {
                    "sample": "S2",
                    "patient_id": "P2",
                    "CDR3_alpha": "CAAA2",
                    "CDR3_beta": "CASSB",
                    "TRA_1_cdr3": "CAAA2",
                    "TRA_2_cdr3": None,
                    "TRB_1_cdr3": "CASSB",
                    "TRA_1_umis": 10,
                    "TRB_1_umis": 10,
                }
            )
        for i in range(3):
            rows.append(
                {
                    "sample": "S2",
                    "patient_id": "P2",
                    "CDR3_alpha": "CAAA2",
                    "CDR3_beta": "CASSB",
                    "TRA_1_cdr3": "CAAA2",
                    "TRA_2_cdr3": "CAAA1",
                    "TRB_1_cdr3": "CASSB",
                    "TRA_1_umis": 10,
                    "TRA_2_umis": 10,
                    "TRB_1_umis": 10,
                }
            )
        obs = pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))])
        cfg = AttributionConfig(enabled=True, dual_alpha_merge=True, dual_alpha_min_fraction=0.2)
        lt, _mm, ms = attribute_cells(obs, cfg, "CDR3ab", min_umi=2)
        assert set(lt["CDR3ab"].unique()) == {"CAAA1_CASSB", "CAAA2_CASSB"}
        assert ms["CAAA1_CASSB"]["merged_alpha_partners"] == {"CAAA1", "CAAA2"}
        assert ms["CAAA2_CASSB"]["merged_alpha_partners"] == {"CAAA1", "CAAA2"}

        adata = ad.AnnData(obs=obs)
        cl = aggregate_clonotypes(adata, attribution=cfg, show_progress=False, verbose=False)
        for _, r in cl.iterrows():
            assert r["merged_alpha_partners"] == "CAAA1;CAAA2"

    def test_build_clone_sample_long_preserves_sample_meta_on_attribution_only_sample(self):
        obs = pd.DataFrame(
            {
                "sample": ["S1", "S1", "S2"],
                "patient_id": ["D1", "D1", "D1"],
                "enrichment_method": ["AIMpos", "AIMpos", "CTYneg"],
                "CDR3_alpha": ["CAAA", "CAAA", None],
                "CDR3_beta": ["CASSA", "CASSA", "CASSA"],
                "CDR3ab": ["CAAA_CASSA", "CAAA_CASSA", None],
                "TRA_1_cdr3": ["CAAA", "CAAA", None],
                "TRB_1_cdr3": ["CASSA", "CASSA", "CASSA"],
                "TRA_1_umis": [10, 10, np.nan],
                "TRB_1_umis": [10, 10, 10],
            },
            index=["c1", "c2", "c3"],
        )
        adata = ad.AnnData(obs=obs)
        long_df = build_clone_sample_long(adata, attribution=AttributionConfig(enabled=True))
        s2 = long_df[long_df["sample"] == "S2"]
        assert len(s2) == 1
        assert s2["donor"].iloc[0] == "D1"
        assert s2["method"].iloc[0] == "CTYneg"

    def test_fractional_clones_not_dropped_by_bankers_rounding(self, tmp_path):
        cl = pd.DataFrame(
            {
                "CDR3ab": ["A_B", "C_D", "E_F"],
                "CDR3_alpha": ["A", "C", "E"],
                "CDR3_beta": ["B", "D", "F"],
                "cell_count": [0.5, 0.25, 2.5],
            }
        )
        summ = get_clonotype_summary(cl)
        assert summ["n_singletons"] == 2
        assert summ["n_expanded"] == 1
        assert summ["n_singletons"] + summ["n_expanded"] == summ["n_clonotypes"]

        airr_path = tmp_path / "airr.tsv"
        export_clonotypes_airr(cl, str(airr_path))
        airr = pd.read_csv(airr_path, sep="\t")
        assert airr["clone_count"].tolist() == [1, 1, 3]
