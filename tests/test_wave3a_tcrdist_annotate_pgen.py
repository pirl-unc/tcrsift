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

"""Regression tests for Wave 3A fixes (#430, #431, #435, #436)."""

from __future__ import annotations

import gzip
import math

import numpy as np
import pandas as pd
import pytest

from tcrsift import pgen_models, seqprob
from tcrsift._annotate_iedb import _upgrade_iedb_cdr3_with_junction, load_iedb
from tcrsift._annotate_matching import _annotate_match
from tcrsift.pgen import _v_usage_log, compute_pgen, pgen_single
from tcrsift.tcrdist import TCRDistIndex, tcr_distance


class TestTCRDistPerChainVAndNanGuards:
    """Issues #430 and #431."""

    def test_missing_v_alpha_still_enforces_v_beta_distance(self):
        # True v_beta distance between TRBV20-1 and TRBV7-9 is 71 (> 10)
        assert (
            tcr_distance(
                cdr3_a1="CAVSDLEPNSSASKIIF",
                v_a1=None,
                cdr3_b1="CASSLAPGATNEKLFF",
                v_b1="TRBV20-1",
                cdr3_a2="CAVSDLEPNSSASKIIF",
                v_a2="TRAV1-2",
                cdr3_b2="CASSLAPGATNEKLFF",
                v_b2="TRBV7-9",
            )
            == 71
        )
        idx = TCRDistIndex(
            np.array([0]),
            ["CASSLAPGATNEKLFF"],
            v_beta=["TRBV7-9"],
            cdr3_alpha=["CAVSDLEPNSSASKIIF"],
            v_alpha=["TRAV1-2"],
            paired=True,
        )
        # Missing v_alpha must NOT bypass v_beta mismatch (71 > 10)
        assert (
            idx.query_nearest(
                "CASSLAPGATNEKLFF",
                v_beta="TRBV20-1",
                cdr3_alpha="CAVSDLEPNSSASKIIF",
                v_alpha=None,
                max_distance=10,
            )
            is None
        )
        # Matching v_beta with missing v_alpha still finds exact CDR3 hit at d=0
        hit = idx.query_nearest(
            "CASSLAPGATNEKLFF",
            v_beta="TRBV7-9",
            cdr3_alpha="CAVSDLEPNSSASKIIF",
            v_alpha=None,
            max_distance=10,
        )
        assert hit is not None and hit[0] == 0

    def test_unmapped_query_v_applies_30pt_penalty_and_negative_radius_returns_none(self):
        idx = TCRDistIndex(
            np.array([0]),
            ["CASSIRSSYEQYF"],
            v_beta=["TRBV19"],
            paired=False,
        )
        # Unmapped non-empty v_beta "TRBV99" vs mapped "TRBV19" incurs +30 (> 12)
        assert idx.query_nearest("CASSIRSSYEQYF", v_beta="TRBV99", max_distance=12) is None
        hit30 = idx.query_nearest("CASSIRSSYEQYF", v_beta="TRBV99", max_distance=30)
        assert hit30 is not None and hit30[0] == 30
        assert idx.query_nearest("CASSIRSSYEQYF", v_beta=None, max_distance=-1) is None

    def test_tcr_distance_and_query_nearest_ignore_nan_and_none_tokens(self):
        assert (
            tcr_distance(
                cdr3_a1=np.nan,
                v_a1=np.nan,
                cdr3_b1="CASSIRSSYEQYF",
                v_b1="TRBV19",
                cdr3_a2="CAGPGGSQGNLIF",
                v_a2="TRAV27",
                cdr3_b2="CASSIRSSYEQYF",
                v_b2="TRBV19",
            )
            == 0
        )
        # Cell Ranger literal "None" also degrades gracefully without +30 penalty
        assert (
            tcr_distance(
                cdr3_b1="CASSIRSSYEQYF",
                v_b1="None",
                cdr3_b2="CASSIRSSYEQYF",
                v_b2="TRBV19",
            )
            == 0
        )
        idx = TCRDistIndex(np.array([0]), ["CASSIRSSYEQYF"], v_beta=["TRBV19"], paired=False)
        assert idx.query_nearest(np.nan, v_beta="TRBV19", max_distance=100) is None


class TestAnnotateIedbAndMatchModeFixes:
    """Issue #435: .csv.gz / BOM / quoted IEDB v3, YF/FF anchor upgrade, non-empty mode."""

    def test_load_iedb_handles_gzip_and_bom_quoted_v3_csv(self, tmp_path):
        csv_text = (
            '"Receptor","Receptor","Epitope","Chain 1","Chain 2"\n'
            '"ID","Type","Name","CDR3 Curated","CDR3 Curated"\n'
            '"1","alphabeta","GILGFVFTL","CAGPGGSQGNLIF","CASSIRSSYEQYF"\n'
        )
        gz_path = tmp_path / "tcr_full_v3.csv.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
            fh.write(csv_text)
        df_gz = load_iedb(gz_path)
        assert len(df_gz) == 1
        assert df_gz["cdr3_beta"].iloc[0] == "CASSIRSSYEQYF"

        bom_path = tmp_path / "tcr_full_v3_bom.csv"
        bom_path.write_bytes(b"\xef\xbb\xbf" + csv_text.encode("utf-8"))
        df_bom = load_iedb(bom_path)
        assert len(df_bom) == 1
        assert df_bom["cdr3_alpha"].iloc[0] == "CAGPGGSQGNLIF"

    def test_upgrade_iedb_cdr3_restores_stripped_terminal_f_on_yf_and_ff(self):
        upgraded = _upgrade_iedb_cdr3_with_junction(
            pd.Series(["CASSIRSSYEQY", "CASSLAPGATNEQF", "CASSIRSSYEQYF"]),
            pd.Series(["CASSIRSSYEQYF", "CASSLAPGATNEQFF", "CASSIRSSYEQYFGPG"]),
        ).tolist()
        assert upgraded == ["CASSIRSSYEQYF", "CASSLAPGATNEQFF", "CASSIRSSYEQYF"]

    def test_annotate_match_ignores_empty_strings_when_taking_mode(self):
        df = pd.DataFrame(
            {
                "CDR3_beta": ["CASSIRSSYEQYF"],
                "db_match": [False],
                "db_match_strength": [None],
                "db_match_distance": [None],
                "db_epitope": [None],
                "db_protein": [None],
                "db_protein_canonical": [None],
                "db_antigen_gene": [None],
                "db_species": [None],
                "db_host_species": [None],
                "db_mhc": [None],
                "db_database": [None],
                "db_category": [None],
                "db_category_dominant": [None],
                "db_category_detail": [None],
                "db_category_counts": [None],
                "is_viral": [False],
                "db_match_partial": [False],
                "db_v_gene_agreement": [None],
                "db_n_studies": [None],
                "db_category_votes": [None],
                "db_match_score": [None],
            }
        )
        matches = pd.DataFrame(
            {
                "epitope": ["", "", "GILGFVFTL"],
                "antigen_gene": ["M1", "M1", "M1"],
                "db_protein_canonical": ["M1", "M1", "M1"],
                "db_antigen_gene": ["", "", "M1"],
                "mhc_allele": ["", "", "HLA-A*02:01"],
                "species": ["InfluenzaA"] * 3,
                "host_species": ["Homo sapiens"] * 3,
                "database": ["IEDB", "CEDAR", "VDJdb"],
                "is_viral": [True, True, True],
            }
        )
        _annotate_match(df, 0, matches, strength="b_only", distance=0)
        assert df.loc[0, "db_mhc"] == "HLA-A*02:01"
        assert df.loc[0, "db_epitope"] == "GILGFVFTL"
        assert df.loc[0, "db_antigen_gene"] == "M1"


class TestPgenSeqprobFixes:
    """Issue #436: human DV TRAV aliases, blank CDR3 NaN, case-insensitive chain."""

    def test_human_trav_dv_suffixes_match_table_probabilities(self):
        assert math.exp(_v_usage_log("TRAV14/DV4", "alpha", "human")) == pytest.approx(0.032)
        assert math.exp(_v_usage_log("TRAV14", "alpha", "human")) == pytest.approx(0.032)
        assert math.exp(_v_usage_log("TRAV38-2/DV8", "alpha", "human")) == pytest.approx(0.028)
        assert math.exp(_v_usage_log("TRAV29/DV5", "alpha", "human")) == pytest.approx(0.025)

    def test_pgen_single_and_compute_pgen_return_nan_for_blank_or_whitespace(self):
        assert math.isnan(pgen_single("", None, None))
        assert math.isnan(pgen_single("   ", None, None))
        assert math.isnan(pgen_single(None, None, None))
        s = compute_pgen(pd.DataFrame({"CDR3_beta": ["   ", "", "CASSIRSSYEQYF"]}))
        assert pd.isna(s.iloc[0])
        assert pd.isna(s.iloc[1])
        assert np.isfinite(s.iloc[2])

    def test_chain_casing_normalized_in_seqprob_and_pgen_models(self):
        df = pd.DataFrame({"CDR3_beta": ["CASSIRSSYEQYF"]})
        scores = seqprob.score_log_prob(df, chain="BETA", role="pgen")
        assert np.isfinite(scores.iloc[0])
        assert pgen_models.cached_model_file("kmer", "ppost", "BETA").name == "kmer_ppost_beta.npz"
        assert pgen_models.cached_repertoire_file("ALPHA").name == "observed_alpha.csv"
