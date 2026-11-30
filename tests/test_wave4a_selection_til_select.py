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

"""Regression tests for Wave 4A fixes (#438, #439, #440, #441)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from tcrsift.selection import (
    _meets_tier,
    _tier_rank,
    build_selection_rules,
    prism_candidates,
    select_freq_prism_per_condition,
)
from tcrsift.til_select import (
    add_marker_scores_to_harmonized,
    dominant_specificity_from_master,
    run_selection_pipeline,
)
from tcrsift.validation import TCRsiftValidationError


class TestFreqPrismRescueAndNanCloneFix:
    """Issue #438: multi-sample dedup before rescue & NaN clone filtering in prism_candidates."""

    def test_multi_sample_gated_clone_not_mislabeled_rescued_or_stealing_slot(self):
        # Clone C1 appears in two samples of condition M1: one above gate (0.05)
        # and one below gate (0.0005). Only C2 and C3 are genuinely sub-threshold.
        feat = pd.DataFrame(
            {
                "CDR3ab": ["C1", "C1", "C2", "C3"],
                "method": ["M1", "M1", "M1", "M1"],
                "frequency": [0.05, 0.0005, 0.0004, 0.0002],
                "cells": [50, 100, 10, 5],
                "s1": [0.1, 0.1, 0.2, 0.3],
            }
        )
        out = select_freq_prism_per_condition(
            feat,
            condition_col="method",
            freq_col="frequency",
            score_terms=[{"col": "s1", "direction": "low", "weight": 1.0}],
            gate=0.001,
            top_freq=5,
            top_prism=0,
            rescue_target=2,
            rescue_rank_col="cells",
        )
        by_clone = out.set_index("CDR3ab")
        # C1 cleared the gate -> rescued must be False
        assert bool(by_clone.loc["C1", "rescued"]) is False
        # One rescue slot needed (rescue_target=2 - 1 gated clone = 1) -> C2 rescued!
        assert "C2" in by_clone.index
        assert bool(by_clone.loc["C2", "rescued"]) is True
        assert "C3" not in by_clone.index

    def test_prism_candidates_drops_nan_clone_ids(self):
        feat = pd.DataFrame(
            {
                "CDR3ab": ["C1", None, np.nan, "C2"],
                "method": ["M1", "M1", "M1", "M1"],
                "frequency": [0.05, 0.08, 0.04, 0.02],
                "s1": [0.1, 0.05, 0.02, 0.5],
            }
        )
        cand = prism_candidates(
            feat,
            condition_col="method",
            freq_col="frequency",
            score_terms=[{"col": "s1", "direction": "low", "weight": 1.0}],
            gate=0.001,
            top_freq=5,
            top_prism=2,
        )
        assert set(cand["CDR3ab"]) == {"C1", "C2"}
        assert cand["CDR3ab"].notna().all()


class TestSelectionTierNormalizationAndPercentileGuard:
    """Issue #439: case-normalized _tier_rank, unknown threshold False, percentile_rank fail-closed."""

    def test_tier_rank_and_meets_tier_edge_cases(self):
        assert _tier_rank("Tier1") == 1
        assert _tier_rank("  TIER3 ") == 3
        assert _meets_tier("Tier2", "tier3") is True
        assert _meets_tier("tier4", "TIER3") is False
        # Unknown/None threshold must NEVER match unknown/None tier
        assert _meets_tier(None, None) is False
        assert _meets_tier("unknown", "also_unknown") is False
        assert _meets_tier(pd.NA, None) is False

    def test_build_selection_rules_raises_when_percentile_rank_scores_missing(self):
        cml = pd.DataFrame(
            {
                "CDR3ab": ["A", "B"],
                "method": ["M1", "M1"],
                "tier": ["tier1", "tier1"],
                "max_freq_in_method": [0.2, 0.1],
            }
        )
        cfg = {
            "rules": {
                "shared": {
                    "include_tiers": ["tier1"],
                    "rank_by": {
                        "percentile_rank": [{"col": "ppost_beta", "direction": "low"}]
                    },
                }
            }
        }
        with pytest.raises(TCRsiftValidationError, match="clone_scores"):
            build_selection_rules(cml, cfg, clone_scores=None)

        # Also raises when score columns are absent or all-NaN
        bad_scores = pd.DataFrame({"CDR3ab": ["A", "B"], "ppost_beta": [np.nan, np.nan]})
        with pytest.raises(TCRsiftValidationError, match="finite composite score"):
            build_selection_rules(cml, cfg, clone_scores=bad_scores)


class TestTilSelectMarkerMeansAndBecameCytotoxicFix:
    """Issue #440: skip absent timepoints in marker summaries & require first_present for became_cytotoxic."""

    def test_add_marker_scores_does_not_dilute_or_inflate_with_absent_timepoints(self):
        harmonized = pd.DataFrame({"CDR3ab": ["C_T2_ONLY", "C_BOTH", "C_NONE"]})
        tp1 = pd.DataFrame(
            {
                "CDR3ab": ["C_BOTH"],
                "marker_score_cp10k": [100.0],
                "marker_score_z": [2.0],
            }
        )
        tp2 = pd.DataFrame(
            {
                "CDR3ab": ["C_T2_ONLY", "C_BOTH"],
                "marker_score_cp10k": [40.0, 200.0],
                "marker_score_z": [-1.5, 4.0],
            }
        )
        out = add_marker_scores_to_harmonized(
            harmonized, {"T1": tp1, "T2": tp2}, ["T1", "T2"]
        ).set_index("CDR3ab")

        # C_T2_ONLY was absent at T1 -> mean/max reflect T2 only, NOT diluted by 0.0
        assert out.loc["C_T2_ONLY", "marker_score_cp10k_mean"] == pytest.approx(40.0)
        assert out.loc["C_T2_ONLY", "marker_score_z_mean"] == pytest.approx(-1.5)
        assert out.loc["C_T2_ONLY", "marker_score_z_max"] == pytest.approx(-1.5)
        # C_BOTH averages across both timepoints
        assert out.loc["C_BOTH", "marker_score_cp10k_mean"] == pytest.approx(150.0)
        assert out.loc["C_BOTH", "marker_score_z_mean"] == pytest.approx(3.0)
        # C_NONE absent everywhere falls back cleanly to 0.0
        assert out.loc["C_NONE", "marker_score_cp10k_mean"] == pytest.approx(0.0)
        assert out.loc["C_NONE", "marker_score_z_max"] == pytest.approx(0.0)

    def test_became_cytotoxic_requires_clone_present_at_first_timepoint(self):
        harmonized = pd.DataFrame(
            {
                "CDR3ab": ["ABSENT_AT_T1", "PRESENT_BOTH"],
                "CDR3_alpha": ["CA1", "CA2"],
                "CDR3_beta": ["CB1", "CB2"],
                "cell_count_T1": [0, 5],
                "cell_count_T2": [10, 15],
                "frequency_T1": [0.0, 0.01],
                "frequency_T2": [0.02, 0.03],
                "total_cells": [10, 20],
                "mean_frequency": [0.01, 0.02],
                "max_frequency": [0.02, 0.03],
                "n_timepoints": [1, 2],
                "cd8_cp10k_max": [50.0, 50.0],
                "cd4_cp10k_max": [0.0, 0.0],
                "cd4_to_cd8_ratio": [0.0, 0.0],
                "score_z_GZMB_T1": [0.0, -0.5],
                "score_z_GZMB_T2": [1.5, 1.5],
                "score_cp10k_GZMB_T1": [0.0, 10.0],
                "score_cp10k_GZMB_T2": [100.0, 100.0],
            }
        )
        master, *_ = run_selection_pipeline(
            harmonized,
            timepoint_order=["T1", "T2"],
            marker_genes=["GZMB"],
            cytotoxic_genes_preferred=["GZMB"],
            became_cytotoxic_min_delta_z=0.5,
        )
        by_clone = master.set_index("CDR3ab")
        # Absent at T1 must NOT be flagged as "became cytotoxic" vs fabricated 0.0 baseline
        assert bool(by_clone.loc["ABSENT_AT_T1", "is_became_cytotoxic"]) is False
        # Present at both T1 and T2 with delta +2.0 >= 0.5 -> True
        assert bool(by_clone.loc["PRESENT_BOTH", "is_became_cytotoxic"]) is True


class TestDominantSpecificityRowLineageAndViralFix:
    """Issue #441: row-level lineage weighting, removeprefix, and exclude_clones."""

    def test_shared_beta_weights_lineage_by_cells_and_honors_removeprefix_and_exclude(self):
        # Shared CDR3_beta "CASSB1": first row is 1-cell CD4, second row is 20-cell CD8.
        # Sample name literally contains "cell_count_" to verify removeprefix.
        tp_special = "cell_count_poolA"
        master = pd.DataFrame(
            {
                "CDR3ab": ["CA1_CASSB1", "CA2_CASSB1", "CA3_CASSVIRAL"],
                "CDR3_beta": ["CASSB1", "CASSB1", "CASSVIRAL"],
                f"cell_count_{tp_special}": [1, 20, 30],
                "cell_count_poolB": [0, 0, 0],
                "cd4_to_cd8_ratio": [5.0, 0.1, 0.1],
                "cd8_cp10k_max": [0.0, 50.0, 50.0],
                "cd4_cp10k_max": [50.0, 0.0, 0.0],
            }
        )
        res = dominant_specificity_from_master(
            master,
            [tp_special, "poolB"],
            min_specificity=0.95,
            min_dominant_cells=5,
            per_lineage_min={"CD8": 5, "CD4": 50},
            exclude_clones={"CASSVIRAL"},
        ).set_index("CDR3_beta")

        # Weighted lineage for CASSB1 must be CD8 (20 cells vs 1 CD4 cell), NOT CD4!
        assert res.loc["CASSB1", "lineage"] == "CD8"
        assert res.loc["CASSB1", "dominant_condition"] == tp_special
        assert bool(res.loc["CASSB1", "is_dominant_specific"]) is True
        # Excluded viral clone must not be flagged dominant-specific
        assert bool(res.loc["CASSVIRAL", "is_dominant_specific"]) is False
