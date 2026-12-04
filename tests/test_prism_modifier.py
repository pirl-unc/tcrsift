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

"""Tests for the zero-parameter PRISM signature modifier (per-donor symmetric
α/β pairing promiscuity deflation) across annotate_tcrs, prioritize, and select."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from tcrsift.annotate_tcrs import (
    add_pairing_promiscuity,
    prism_deflate_scores,
    prism_score,
)
from tcrsift.cli import create_parser
from tcrsift.prioritize import PrioritizeConfig, select_round_robin
from tcrsift.selection import (
    freq_prism_grid,
    prism_candidates,
    select_freq_prism_per_condition,
)


class TestSymmetricPerDonorPromiscuity:
    def test_counts_alpha_and_beta_partners_within_donor_only(self):
        df = pd.DataFrame({
            "donor": ["D1", "D1", "D1", "D1", "D2", "D2"],
            "CDR3_alpha": ["A_PUB", "A_PUB", "A_PUB", "A_PRIV", "A_PUB", "A_OTHER"],
            "CDR3_beta": ["B1", "B2", "B3", "B3", "B9", "B10"],
        })
        out = add_pairing_promiscuity(df, group_col="donor")
        assert {"alpha_beta_promiscuity", "beta_alpha_promiscuity", "chain_promiscuity"} <= set(out.columns)
        # In D1: A_PUB pairs with 3 distinct betas (B1, B2, B3).
        d1_pub = out[(out.donor == "D1") & (out.CDR3_alpha == "A_PUB")]
        assert (d1_pub["alpha_beta_promiscuity"] == 3).all()
        assert d1_pub["alpha_promiscuous"].all()
        # In D1: B3 pairs with 2 distinct alphas (A_PUB, A_PRIV) -> k_beta = 2.
        d1_priv = out[(out.donor == "D1") & (out.CDR3_alpha == "A_PRIV")].iloc[0]
        assert d1_priv["alpha_beta_promiscuity"] == 1
        assert d1_priv["beta_alpha_promiscuity"] == 2
        assert d1_priv["chain_promiscuity"] == 2
        # In D2: A_PUB only pairs with B9 -> NOT inflated by D1's clones.
        d2_pub = out[(out.donor == "D2") & (out.CDR3_alpha == "A_PUB")].iloc[0]
        assert d2_pub["alpha_beta_promiscuity"] == 1
        assert d2_pub["beta_alpha_promiscuity"] == 1
        assert d2_pub["chain_promiscuity"] == 1
        assert not d2_pub["alpha_promiscuous"]

    def test_repeated_clone_across_samples_does_not_inflate(self):
        df = pd.DataFrame({
            "donor": ["D1", "D1", "D1"],
            "sample": ["S1", "S2", "S3"],
            "CDR3_alpha": ["A1", "A1", "A1"],
            "CDR3_beta": ["B1", "B1", "B1"],
        })
        out = add_pairing_promiscuity(df, group_col="donor")
        assert (out["alpha_beta_promiscuity"] == 1).all()
        assert (out["beta_alpha_promiscuity"] == 1).all()
        assert (out["chain_promiscuity"] == 1).all()

    def test_invalid_or_missing_chains_stay_safe_for_division(self):
        df = pd.DataFrame({
            "CDR3_alpha": ["A1", None, "nan"],
            "CDR3_beta": ["B1", "B2", "B3"],
        })
        out = add_pairing_promiscuity(df)
        assert out.loc[1, "alpha_beta_promiscuity"] == 0
        assert out.loc[1, "chain_promiscuity"] == 1
        assert out.loc[2, "chain_promiscuity"] == 1


class TestPrismDeflateScores:
    def test_exact_identity_when_unique_pairing_even_with_negative_zscores(self):
        df = pd.DataFrame({
            "donor": ["D1"] * 4,
            "CDR3_alpha": ["A1", "A2", "A3", "A4"],
            "CDR3_beta": ["B1", "B2", "B3", "B4"],
            "TumorReactive": [-2.5, -1.0, -0.2, 1.5],
        })
        out = prism_deflate_scores(df, "TumorReactive")
        assert (out["chain_promiscuity"] == 1).all()
        # Sign-safe: strictly monotone with raw TumorReactive even when negative.
        assert list(out.sort_values("TumorReactive_prism", ascending=False)["CDR3_alpha"]) == [
            "A4", "A3", "A2", "A1",
        ]
        assert (out["TumorReactive_prism"] > 0).all()

    def test_full_repertoire_promiscuity_survives_frequency_gating(self):
        # Full donor repertoire has A_PUB paired with 4 comparable β partners,
        # 3 of which sit just below the frequency gate. Gated table only
        # contains A_PUB_B1 and private clone A_PRIV_B9.
        full = pd.DataFrame({
            "donor": ["D1"] * 5,
            "CDR3_alpha": ["A_PUB", "A_PUB", "A_PUB", "A_PUB", "A_PRIV"],
            "CDR3_beta": ["B1", "B2", "B3", "B4", "B9"],
            "frequency": [0.0012, 0.0009, 0.0009, 0.0009, 0.01],
            "TumorReactive": [2.0, 0.0, 0.0, 0.0, 1.0],
        })
        gated = full[full["frequency"] > 0.001].copy()
        out = prism_deflate_scores(gated, "TumorReactive", full_repertoire=full)
        pub_row = out[out["CDR3_alpha"] == "A_PUB"].iloc[0]
        priv_row = out[out["CDR3_alpha"] == "A_PRIV"].iloc[0]
        assert pub_row["chain_promiscuity"] == 4
        assert priv_row["chain_promiscuity"] == 1
        assert np.isclose(pub_row["chain_exclusivity"], 0.0012 / 0.0039)
        assert np.isclose(priv_row["chain_exclusivity"], 1.0)
        assert priv_row["TumorReactive_prism"] > pub_row["TumorReactive_prism"]

    def test_exclusivity_immune_to_singleton_doublets(self):
        # A 500-cell expanded private clone with 3 random 1-cell droplet
        # doublets sharing its α or β chain must NOT be divided by 4:
        # chain_exclusivity = 500 / 503 ≈ 0.994 while each 1-cell doublet is
        # crushed to 1 / 503 ≈ 0.002.
        df = pd.DataFrame({
            "donor": ["D1"] * 5,
            "CDR3_alpha": ["A_BIG", "A_BIG", "A_D1", "A_D2", "A_PRIV"],
            "CDR3_beta": ["B_BIG", "B_D1", "B_BIG", "B_BIG", "B_PRIV"],
            "cell_count": [500, 1, 1, 1, 50],
            "TumorReactive": [3.0, 0.5, 0.5, 0.5, 2.0],
        })
        out = prism_deflate_scores(df, "TumorReactive")
        big = out[out["CDR3_alpha"] == "A_BIG"].iloc[0]
        doublet = out[out["CDR3_alpha"] == "A_D1"].iloc[0]
        assert big["chain_promiscuity"] == 3  # 3 α partners on B_BIG
        assert np.isclose(big["chain_exclusivity"], 500.0 / 502.0)
        assert np.isclose(doublet["chain_exclusivity"], 1.0 / 502.0)
        # Expanded clone stays #1 above the lower-scoring private clone!
        assert out.sort_values("TumorReactive_prism", ascending=False).iloc[0]["CDR3_alpha"] == "A_BIG"

    def test_multi_signature_combined_with_direction_and_standalone_prism_preserved(self):
        df = pd.DataFrame({
            "donor": ["D1"] * 4,
            "CDR3_alpha": ["A_PUB", "A_PUB", "A_PUB", "A_PRIV"],
            "CDR3_beta": ["B1", "B2", "B3", "B9"],
            "ppost_alpha": [-4.0, -5.0, -6.0, -20.0],
            "ppost_beta": [-4.0, -5.0, -6.0, -20.0],
            "antigen_response_score": [3.0, 0.5, 0.0, 2.0],
            "naive_score": [-2.0, 1.0, 2.0, -1.5],
        })
        # Standalone PRISM remains its own distinct score.
        standalone = prism_score(df)
        assert {"prism_score", "prism_rank"} <= set(standalone.columns)
        # Universal PRISM modifier works on arbitrary GEX columns + directions.
        deflated = prism_deflate_scores(
            df,
            ["antigen_response_score", "naive_score"],
            directions={"antigen_response_score": "high", "naive_score": "low"},
            combined_col="gex_prism",
        )
        # Private clone (k=1) beats promiscuous A_PUB_B1 (k=3) despite slightly
        # lower raw antigen_response_score.
        best_clone = deflated.sort_values("gex_prism", ascending=False).iloc[0]
        assert best_clone["CDR3_alpha"] == "A_PRIV"


class TestPrioritizeDefaultPrismDeflation:
    def _make_round_robin_inputs(self, *, pub_promiscuity: int):
        clones = pd.DataFrame({
            "donor": ["D1", "D1"],
            "CDR3ab": ["A_PUB_B1", "A_PRIV_B9"],
            "eligible_for_review": [True, True],
            "chain_promiscuity": [pub_promiscuity, 1],
        })
        scores = pd.DataFrame({
            "donor": ["D1", "D1"],
            "CDR3ab": ["A_PUB_B1", "A_PRIV_B9"],
            "sample": ["S1", "S1"],
            "lineage": ["cd8", "cd8"],
            "cells": [10, 10],
            "frequency": [0.05, 0.02],
            "chain_promiscuity": [pub_promiscuity, 1],
            "signature_TumorReactive": [2.5, 1.8],
            "signature_TumorReactive_percentile": [1.0, 0.95],
            "signature_TumorReactive_noise_floor": [0.5, 0.5],
            "signature_TumorReactive_subset_tail_probability": [0.002, 0.005],
            "signature_TumorReactive_high_cells": [8, 7],
            "signature_TumorReactive_high_fraction": [0.8, 0.7],
            "signature_TumorReactive_subset_percentile": [1.0, 0.95],
        })
        return clones, scores

    def test_default_prism_deflate_is_identity_for_unique_pairings(self):
        clones, scores = self._make_round_robin_inputs(pub_promiscuity=1)
        r_on = select_round_robin(clones, scores, ["TumorReactive"], prism_deflate=True)
        r_off = select_round_robin(clones, scores, ["TumorReactive"], prism_deflate=False)
        pd.testing.assert_series_equal(r_on["selection_rank"], r_off["selection_rank"])
        assert r_on.loc[r_on.CDR3ab == "A_PUB_B1", "selection_rank"].iloc[0] == 1

    def test_default_prism_deflate_demotes_promiscuous_clone_on_mean_and_subset(self):
        clones, scores = self._make_round_robin_inputs(pub_promiscuity=4)
        # Default (prism_deflate=True): mean route deflates 1.0/4=0.25 < 0.95/1.
        r_mean = select_round_robin(clones, scores, ["TumorReactive"], evidence="mean")
        assert r_mean.loc[r_mean.CDR3ab == "A_PRIV_B9", "selection_rank"].iloc[0] == 1
        assert r_mean.loc[r_mean.CDR3ab == "A_PUB_B1", "selection_rank"].iloc[0] == 2

        # Opting out restores raw signature ordering.
        r_raw = select_round_robin(
            clones, scores, ["TumorReactive"], evidence="mean", prism_deflate=False
        )
        assert r_raw.loc[r_raw.CDR3ab == "A_PUB_B1", "selection_rank"].iloc[0] == 1

        # Subset route: 0.002 * 4 = 0.008 > 0.005 * 1 -> private clone ranks first.
        r_sub = select_round_robin(clones, scores, ["TumorReactive"], evidence="subset")
        assert r_sub.loc[r_sub.CDR3ab == "A_PRIV_B9", "selection_rank"].iloc[0] == 1

    def test_cli_and_config_default_prism_deflate_true(self):
        cfg = PrioritizeConfig(sample_sheet=Path("s.yaml"), output_dir=Path("out"))
        assert cfg.prism_deflate is True
        parser = create_parser()
        args_default = parser.parse_args(["prioritize", "s.yaml", "-o", "out"])
        assert args_default.prism_deflate is True
        args_off = parser.parse_args(
            ["prioritize", "s.yaml", "-o", "out", "--no-prism-deflate"]
        )
        assert args_off.prism_deflate is False

    def test_end_to_end_prioritize_computes_promiscuity_on_full_repertoire_per_donor(
        self, tmp_path, monkeypatch
    ):
        import anndata as ad

        from tcrsift import loader
        from tcrsift.signature_methods import SIGNATURES
        from tcrsift.til_prioritize import run_til_prioritize

        tr_genes = list(SIGNATURES["TumorReactive"].all_genes)
        genes = sorted(set(tr_genes) | {f"bg_{i}" for i in range(60)})

        # Donor D1:
        #   - CAVPUBALPHAF (valid 20-AA: CAVPGALPHAF) + CASSLGQAYF (6 cells, highest TumorReactive)
        #   - CAVPGALPHAF + 3 singleton β partners (1 cell each — BELOW min_cells=2!)
        #   - CAVPRIVALAF + CASSLGNINF (6 cells, second-highest TumorReactive)
        #   - 10 quiet background clones (2 cells each)
        # Donor D2:
        #   - CAVPGALPHAF + CASSLDTWF (4 cells — unique pairing in D2 -> k=1!)
        #   - 6 quiet background clones (2 cells each)
        aa = "ACDEFGHIKLMNPQRSTVWY"
        cell_specs = (
            [("D1", "D1_S1", "CAVPGALPHAF", "CASSLGQAYF", 100.0)] * 6
            + [("D1", "D1_S1", "CAVPGALPHAF", b, 2.0) for b in ("CASSLGTWF", "CASSLGTHF", "CASSLGFWF")]
            + [("D1", "D1_S1", "CAVPRIVALAF", "CASSLGNINF", 60.0)] * 6
            + [("D1", "D1_S1", f"CAVAA{aa[i]}LTF", f"CASSA{aa[i]}QYF", 1.0) for i in range(10) for _ in range(2)]
            + [("D2", "D2_S1", "CAVPGALPHAF", "CASSLDTWF", 100.0)] * 4
            + [("D2", "D2_S1", f"CAVDD{aa[i]}LTF", f"CASSD{aa[i]}QYF", 1.0) for i in range(6) for _ in range(2)]
        )
        rng = np.random.default_rng(7)
        X = rng.poisson(2.0, size=(len(cell_specs), len(genes))).astype(float) + 1.0
        tr_idx = [genes.index(g) for g in tr_genes]
        for row_i, (_, _, _, _, level) in enumerate(cell_specs):
            for gi in tr_idx:
                X[row_i, gi] = level

        obs = pd.DataFrame({
            "sample": [s[1] for s in cell_specs],
            "patient_id": [s[0] for s in cell_specs],
            "CDR3_alpha": [s[2] for s in cell_specs],
            "CDR3_beta": [s[3] for s in cell_specs],
            "TRA_1_umis": 5,
            "TRB_1_umis": 5,
            "TRA_1_reads": 50,
            "TRB_1_reads": 50,
            "CD3": 30,
            "CD4": 0,
            "CD8": 20,
        }, index=[f"cell_{i}" for i in range(len(cell_specs))])
        adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))

        sheet = tmp_path / "samples.yaml"
        sheet.write_text(
            "samples:\n"
            "  - sample: D1_S1\n    patient_id: D1\n    vdj_dir: vdj\n    gex_dir: gex\n"
            "  - sample: D2_S1\n    patient_id: D2\n    vdj_dir: vdj\n    gex_dir: gex\n"
        )
        monkeypatch.setattr(loader, "load_samples", lambda *_a, **_kw: adata.copy())

        out_dir = tmp_path / "out_default"
        cfg = PrioritizeConfig(
            sample_sheet=sheet,
            output_dir=out_dir,
            context="solid-tumor",
            signatures=["TumorReactive"],
            signature_cutoff="legacy",
            signature_quantile=0.5,
            min_cells=2,
            min_frequency=0.0,
            min_genes=1,
            min_counts=1,
            min_vdj_umis=1,
            min_cd3=1,
            exclude_known_mart1=False,
        )
        clonotypes, candidates = run_til_prioritize(cfg)

        # Verify full-repertoire per-donor promiscuity:
        # In D1, CAVPGALPHAF_CASSLGQAYF has k_alpha=4 from its 3 ineligible singletons!
        d1_pub = clonotypes[
            (clonotypes.donor == "D1")
            & (clonotypes.CDR3_alpha == "CAVPGALPHAF")
            & (clonotypes.CDR3_beta == "CASSLGQAYF")
        ].iloc[0]
        d1_priv = clonotypes[
            (clonotypes.donor == "D1") & (clonotypes.CDR3_alpha == "CAVPRIVALAF")
        ].iloc[0]
        d2_pub = clonotypes[
            (clonotypes.donor == "D2") & (clonotypes.CDR3_alpha == "CAVPGALPHAF")
        ].iloc[0]
        assert d1_pub["alpha_beta_promiscuity"] == 4
        assert d1_pub["chain_promiscuity"] == 4
        assert d1_priv["chain_promiscuity"] == 1
        assert d2_pub["alpha_beta_promiscuity"] == 1
        assert d2_pub["chain_promiscuity"] == 1

        # In D1 under default prism_deflate=True, private clone outranks promiscuous clone!
        d1_cands = candidates[candidates.donor == "D1"].sort_values("selection_rank")
        assert d1_cands.iloc[0]["CDR3_alpha"] == "CAVPRIVALAF"
        assert "signature_TumorReactive_prism_percentile_max" in clonotypes.columns
        meta = json.loads((out_dir / "prioritization.json").read_text())
        assert meta["prism_deflate"] is True

        # With prism_deflate=False, raw score puts CAVPGALPHAF_CASSLGQAYF first in D1.
        out_raw = tmp_path / "out_raw"
        cfg_raw = PrioritizeConfig(**(cfg.to_dict() | {"output_dir": out_raw, "prism_deflate": False}))
        _, candidates_raw = run_til_prioritize(cfg_raw)
        d1_raw = candidates_raw[candidates_raw.donor == "D1"].sort_values("selection_rank")
        assert d1_raw.iloc[0]["CDR3_alpha"] == "CAVPGALPHAF"


class TestSelectPrismPromiscuityMode:
    def _feat(self):
        # Full unfiltered table: A_PUB pairs with 4 betas (3 below freq gate 0.001).
        return pd.DataFrame({
            "donor": ["D1"] * 6,
            "method": ["AIMpos"] * 6,
            "CDR3ab": [
                "A_PUB_B1", "A_PUB_B2", "A_PUB_B3", "A_PUB_B4",
                "A_PRIV1_B9", "A_PRIV2_B10",
            ],
            "CDR3_alpha": ["A_PUB", "A_PUB", "A_PUB", "A_PUB", "A_PRIV1", "A_PRIV2"],
            "CDR3_beta": ["B1", "B2", "B3", "B4", "B9", "B10"],
            "frequency": [0.0012, 0.0009, 0.0009, 0.0009, 0.02, 0.01],
            "ppost_alpha": [-4.0, -4.0, -4.0, -4.0, -12.0, -15.0],
            "ppost_beta": [-5.0, -6.0, -7.0, -8.0, -12.0, -14.0],
            "antigen_response_score": [3.0, 0.0, 0.0, 0.0, 2.5, 1.0],
            "naive_score": [-2.0, 0.0, 0.0, 0.0, -1.5, 0.5],
            "Differentiated": [3.0, 0.0, 0.0, 0.0, 2.5, 1.0],
        })

    def test_promiscuity_mode_uses_full_repertoire_before_gating(self):
        feat = self._feat()
        sel = select_freq_prism_per_condition(
            feat,
            condition_col="method",
            gate=0.001,
            top_freq=0,
            top_prism=1,
            prism_mode="promiscuity",
        )
        # Among gated clones (A_PUB_B1, A_PRIV1_B9, A_PRIV2_B10):
        # A_PUB_B1 has highest GEX (S_GEX=1.0) but k=4 -> deflated=0.25 (score=0.75).
        # A_PRIV1_B9 has S_GEX=0.5, k=1 -> deflated=0.50 (score=0.50) -> wins!
        assert sel["CDR3ab"].tolist() == ["A_PRIV1_B9"]

        # Works with any custom GEX signature too (e.g. Differentiated).
        sel_diff = select_freq_prism_per_condition(
            feat,
            condition_col="method",
            gate=0.001,
            top_freq=0,
            top_prism=1,
            score_terms=[{"col": "Differentiated", "direction": "high", "weight": 1.0}],
            prism_mode="promiscuity",
        )
        assert sel_diff["CDR3ab"].tolist() == ["A_PRIV1_B9"]

        # prism_candidates and freq_prism_grid agree with select_freq_prism_per_condition.
        cand = prism_candidates(
            feat,
            condition_col="method",
            gate=0.001,
            top_freq=0,
            top_prism=1,
            prism_mode="promiscuity",
        )
        assert cand.loc[cand["selection_route"] == "prism", "CDR3ab"].tolist() == ["A_PRIV1_B9"]
        grid = freq_prism_grid(
            feat,
            condition_col="method",
            freq_values=(0, 1),
            prism_values=(0, 1),
            gate=0.001,
            prism_mode="promiscuity",
        )
        assert int(grid[(grid.top_freq == 0) & (grid.top_prism == 1)]["n_clones"].iloc[0]) == 1

    def test_legacy_mode_preserved_as_default(self):
        feat = self._feat()
        sel_default = select_freq_prism_per_condition(
            feat, condition_col="method", gate=0.001, top_freq=1, top_prism=1,
        )
        sel_legacy = select_freq_prism_per_condition(
            feat, condition_col="method", gate=0.001, top_freq=1, top_prism=1,
            prism_mode="legacy",
        )
        pd.testing.assert_frame_equal(sel_default, sel_legacy)
