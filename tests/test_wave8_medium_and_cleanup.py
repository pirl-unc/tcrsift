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

"""Regression tests for Wave 2 medium-severity correctness fixes and dead-code/config cleanup."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

import tcrsift
from tcrsift.config import GEXConfig, TCRsiftConfig
from tcrsift.repertoire import cluster_tcr_motifs, summarize_repertoire
from tcrsift.tcrdist import TCRDistIndex
from tcrsift.unify import merge_experiments


def test_cluster_tcr_motifs_ignores_stringified_missing_cdr3s_and_blank_donors():
    """Stringified None/nan/<NA> CDR3s must not cluster together; blank donors must not inflate count."""
    df = pd.DataFrame(
        {
            "donor": ["D1", "D1", "", None, "None"],
            "CDR3_alpha": [" cavrd ", "CAVRD", "None", "<NA>", "nan"],
            "CDR3_beta": [" casslgtgelff ", "CASSLGTGELFF", "None", "null", "nan"],
        }
    )
    out = cluster_tcr_motifs(df, paired=True, radius=24)
    # Rows 0 and 1 match after strip/uppercase -> convergent cluster of size 2 with 1 donor (D1)
    assert out.loc[0, "motif_cluster_id"] == out.loc[1, "motif_cluster_id"]
    assert out.loc[0, "motif_cluster_size"] == 2
    assert out.loc[0, "motif_cluster_n_donors"] == 1
    assert bool(out.loc[0, "motif_is_convergent"])

    # Rows 2, 3, 4 are missing CDR3s -> singletons (never merged together), 0 valid donors
    assert not out.loc[2:, "motif_is_convergent"].any()
    assert (out.loc[2:, "motif_cluster_size"] == 1).all()
    assert (out.loc[2:, "motif_cluster_n_donors"] == 0).all()

    # Adding a blank-donor row to a real cluster must not increment n_donors
    df2 = pd.DataFrame(
        {
            "donor": ["D1", "", "None"],
            "CDR3_beta": ["CASSLGTGELFF", "CASSLGTGELFF", "CASSLGTGELFF"],
        }
    )
    out2 = cluster_tcr_motifs(df2, paired=False, radius=12)
    assert (out2["motif_cluster_size"] == 3).all()
    assert (out2["motif_cluster_n_donors"] == 1).all()


def test_summarize_repertoire_empty_input_preserves_schema_with_group_col():
    """Empty clonotypes DataFrame with group_col present must return full schema columns."""
    empty = pd.DataFrame({"donor": pd.Series(dtype=str), "cell_count": pd.Series(dtype=int)})
    summary = summarize_repertoire(empty, group_col="donor")
    assert len(summary) == 0
    for col in ("donor", "n_clones", "n_cells", "shannon_entropy", "clonality", "gini_index", "d50"):
        assert col in summary.columns


def test_merge_experiments_strips_keys_supports_custom_keys_and_nan_occurrence_flags():
    """merge_experiments must strip/rebuild CDR3_pair, support beta-only key_cols, and match NaN keys."""
    # 1) Whitespace-padded CDR3_pair and stringified "null" normalize identically
    exp1 = pd.DataFrame({"CDR3_pair": [" CAVA / CASSB "], "cell_count": [3]})
    exp2 = pd.DataFrame({"CDR3_alpha": ["CAVA"], "CDR3_beta": ["CASSB"], "cell_count": [5]})
    merged = merge_experiments([(exp1, "E1"), (exp2, "E2")], verbose=False)
    assert len(merged) == 1
    assert merged.loc[0, "CDR3_pair"] == "CAVA/CASSB"
    assert bool(merged.loc[0, "occurs_in_E1"])
    assert bool(merged.loc[0, "occurs_in_E2"])

    # 2) Custom key_cols=["CDR3_beta"] without CDR3_alpha/CDR3_pair must not raise
    b1 = pd.DataFrame({"CDR3_beta": ["CASS1", "CASS2"], "cell_count": [2, 1]})
    b2 = pd.DataFrame({"CDR3_beta": ["CASS1", "CASS3"], "cell_count": [4, 7]})
    merged_b = merge_experiments(
        [(b1, "B1"), (b2, "B2")], key_cols=["CDR3_beta"], verbose=False
    )
    assert set(merged_b["CDR3_beta"]) == {"CASS1", "CASS2", "CASS3"}
    row1 = merged_b[merged_b["CDR3_beta"] == "CASS1"].iloc[0]
    assert bool(row1["occurs_in_B1"]) and bool(row1["occurs_in_B2"])

    # 3) Multi-column key with numeric NaN must still set occurs_in_* = True
    n1 = pd.DataFrame({"CDR3_beta": ["CASS1"], "rank_id": [np.nan], "cell_count": [2]})
    n2 = pd.DataFrame({"CDR3_beta": ["CASS1"], "rank_id": [np.nan], "cell_count": [3]})
    merged_n = merge_experiments(
        [(n1, "N1"), (n2, "N2")], key_cols=["CDR3_beta", "rank_id"], verbose=False
    )
    assert len(merged_n) == 1
    assert bool(merged_n.loc[0, "occurs_in_N1"])
    assert bool(merged_n.loc[0, "occurs_in_N2"])


def test_tcrdist_index_clean_without_dead_exact_fallback():
    """TCRDistIndex no longer allocates dead _exact_trimmed_pos and still matches exact/fuzzy queries."""
    idx = TCRDistIndex(
        np.array([0, 1], dtype=np.int64),
        ["CASSLGTGELFF", "CASSIRSSYEQYF"],
        v_beta=["TRBV7-2", "TRBV19"],
        paired=False,
    )
    assert not hasattr(idx, "_exact_trimmed_pos")
    hit = idx.query_nearest("CASSLGTGELFF", v_beta="TRBV7-2", max_distance=24)
    assert hit is not None
    assert hit[0] == 0
    assert hit[1].tolist() == [0]
    rad = idx.query_radius("CASSLGTGELFF", v_beta=None, max_distance=24)
    assert rad.tolist() == [0]


def test_cleanup_exports_and_config_warnings(tmp_path, caplog):
    """marker_panel_for_species is exported, aggregation_ops removed, and unused run sections warn."""
    assert tcrsift.marker_panel_for_species("human") == tcrsift.MARKER_PANEL_HGNC
    assert tcrsift.marker_panel_for_species("mouse") == tcrsift.MARKER_PANEL_MGI
    assert not hasattr(GEXConfig(), "aggregation_ops")

    # Verify run_pipeline warns when non-default standalone config sections are passed
    from tcrsift.pipeline import run_pipeline

    cfg = TCRsiftConfig()
    cfg.insilico_filter = {"predicates": [{"score": "ppost_beta", "direction": "low"}]}
    cfg.gex.include_qc = False
    missing_sheet = tmp_path / "does_not_exist.csv"
    with caplog.at_level(logging.WARNING):
        try:
            run_pipeline(missing_sheet, tmp_path / "out", config=cfg)
        except Exception:
            pass
    assert any(
        "insilico_filter" in rec.message and "gex" in rec.message
        for rec in caplog.records
    )
