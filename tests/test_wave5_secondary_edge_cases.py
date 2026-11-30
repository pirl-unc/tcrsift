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

"""Regression tests for Wave 5 fixes (#446, #447, #448)."""

from __future__ import annotations

import logging

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from tcrsift.assemble.construct import assemble_full_sequences
from tcrsift.assemble.qc import (
    add_synthesis_qc,
    build_assembly_qc_report,
    enforce_contig_fidelity,
)
from tcrsift.clonotype import (
    aggregate_clonotypes,
    build_method_recovery_table,
    compute_sample_overlap_matrices,
)
from tcrsift.format import pretty_antigen, set_antigen_labels
from tcrsift.genes import ensembl_ids_to_symbols
from tcrsift.loader import _pivot_vdj_by_barcode
from tcrsift.sct import aggregate_sct, get_sct_specificities
from tcrsift.til import (
    get_til_enrichment,
    get_til_summary,
    match_til,
    summarize_til_clonotypes,
)
from tcrsift.unify import merge_experiments
from tcrsift.validation import TCRsiftValidationError


class TestAssemblySecondaryEdgeCases:
    """Issue #446: AA-only focal repeat avoidance, swap None/NA guard, fidelity note, VDJ-only QC."""

    def test_synth_alpha_beta_swap_ignores_both_none_or_na(self):
        df = pd.DataFrame(
            {
                "single_chain_nt_optimized": ["ATGAAATGA", "ATGCCCTGA", "ATGGGGTAG"],
                "CDR3_alpha": [None, pd.NA, "CASSA"],
                "CDR3_beta": [None, pd.NA, "CASSA"],
            }
        )
        out = add_synthesis_qc(df)
        assert out["synth_alpha_beta_swap"].tolist() == [False, False, True]

    def test_enforce_contig_fidelity_does_not_mislabel_germline_vdj_as_from_data(self):
        df = pd.DataFrame(
            {
                "full_alpha_aa": ["M" + "A" * 240],
                "full_beta_aa": ["M" + "A" * 240],
                "alpha_vdj_source": ["germline_vj_reconstructed"],
                "beta_vdj_source": ["contig"],
                "alpha_junction_residue_source": ["contig"],
                "beta_junction_residue_source": ["contig"],
            }
        )
        with pytest.raises(TCRsiftValidationError) as exc_info:
            enforce_contig_fidelity(df, allow_canonical_fallback=False)
        assert "from-data" not in str(exc_info.value)

    def test_vdj_only_qc_report_skips_constant_floor(self):
        df = pd.DataFrame(
            {
                "full_alpha_aa": ["M" + "A" * 110],
                "full_beta_aa": ["M" + "A" * 115],
                "alpha_constant_aa": [""],
                "beta_constant_aa": [""],
                "VDJ_alpha_aa": ["A" * 110],
                "VDJ_beta_aa": ["A" * 115],
            }
        )
        rep = build_assembly_qc_report(df)
        names = {c.name for c in rep.checks}
        assert "alpha_constant_floor" not in names
        assert "beta_constant_floor" not in names
        assert rep.passed

    def test_aa_only_focal_mode_runs_full_repeat_avoidance(self):
        # Construct an AA-only row (no VDJ_*_nt) with repetitive amino acids
        # and verify assemble_full_sequences succeeds with focal optimization.
        df = pd.DataFrame(
            {
                "CDR3ab": ["CAAA_CASSB"],
                "CDR3_alpha": ["CAAA"],
                "CDR3_beta": ["CASSB"],
                "alpha_v_gene": ["TRAV1-2"],
                "alpha_j_gene": ["TRAJ33"],
                "alpha_c_gene": ["TRAC"],
                "beta_v_gene": ["TRBV6-1"],
                "beta_j_gene": ["TRBJ2-1"],
                "beta_c_gene": ["TRBC2"],
                "VDJ_alpha_aa": ["A" * 110],
                "VDJ_beta_aa": ["A" * 110],
            }
        )
        res = assemble_full_sequences(
            df,
            include_constant=True,
            codon_optimization="focal",
        )
        assert "full_alpha_nt_optimized" in res.columns
        assert isinstance(res["full_alpha_nt_optimized"].iloc[0], str)
        assert len(res["full_alpha_nt_optimized"].iloc[0]) > 300


class TestLoaderClonotypeUnifyHelpersFixes:
    """Issue #447: pre-truncation VDJ counts, CDR3b_only alpha, recovery cols, unify custom keys, helpers."""

    def test_pivot_vdj_counts_three_chains_and_nan_umis_as_int64(self):
        vdj = pd.DataFrame(
            {
                "barcode": ["b1", "b1", "b1", "b2"],
                "chain": ["TRA", "TRA", "TRA", "TRB"],
                "cdr3": ["CA1", "CA2", "CA3", "CB1"],
                "v_gene": ["TRAV1", "TRAV2", "TRAV3", "TRBV1"],
                "d_gene": ["", "", "", "TRBD1"],
                "j_gene": ["TRAJ1", "TRAJ2", "TRAJ3", "TRBJ1"],
                "c_gene": ["TRAC", "TRAC", "TRAC", "TRBC1"],
                "umis": [np.nan, np.nan, np.nan, 5.0],
                "reads": [10, 8, 6, 20],
                "contig_id": ["c1", "c2", "c3", "c4"],
            }
        )
        piv = _pivot_vdj_by_barcode(vdj)
        assert piv["TRA_count"].dtype == np.int64
        assert piv["TRB_count"].dtype == np.int64
        # b1 has 3 TRA contigs even though umis are NaN and pivot keeps top 2
        assert piv.loc["b1", "TRA_count"] == 3
        assert bool(piv.loc["b1", "multi_TRA"]) is True
        assert piv.loc["b2", "TRA_count"] == 0
        assert piv.loc["b2", "TRB_count"] == 1

    def test_cdr3b_only_picks_valid_alpha_and_recovery_and_overlap_copies(self):
        obs = pd.DataFrame(
            {
                "sample": ["S1", "S1"],
                "CDR3_alpha": [None, "CAAALPHA"],
                "CDR3_beta": ["CASSBETA", "CASSBETA"],
                "TRA_1_cdr3": [None, "CAAALPHA"],
                "TRB_1_cdr3": ["CASSBETA", "CASSBETA"],
                "TRA_1_umis": [np.nan, 10.0],
                "TRB_1_umis": [50.0, 5.0],
                "TRA_1_vdj_aa": [None, "MAAA"],
            },
            index=["c1", "c2"],
        )
        cl = aggregate_clonotypes(
            ad.AnnData(obs=obs), group_by="CDR3b_only", show_progress=False, verbose=False
        )
        assert cl["CDR3_alpha"].iloc[0] == "CAAALPHA"

        # Empty recovery table keeps canonical 5 columns
        rec = build_method_recovery_table(
            pd.DataFrame({"CDR3ab": ["A_B"], "tier": ["tier1"]}),
            pd.DataFrame({"CDR3ab": pd.Series(dtype=str), "donor": pd.Series(dtype=str), "method": pd.Series(dtype=str)}),
        )
        assert list(rec.columns) == ["donor", "method", "recovered", "total", "fraction"]

        # Empty sample overlap matrices must not alias each other
        mats = compute_sample_overlap_matrices(
            pd.DataFrame({"sample": ["S1"], "CDR3ab": ["A_B"], "cells": [1]}),
            restrict_clones={"NONEXISTENT"},
        )
        mats["jaccard"].loc["S1", "S1"] = 0.0
        assert mats["cell_weighted_jaccard"].loc["S1", "S1"] == 1.0

    def test_unify_custom_key_cols_and_clean_parts_and_numeric_sums(self):
        e1 = pd.DataFrame({"CDR3_pair": ["CAA"], "total_cells.count": ["3"]})
        e2 = pd.DataFrame({"CDR3_pair": ["CAA", "CBB/CASSB"], "total_cells.count": ["2", "4"]})
        merged = merge_experiments(
            [(e1, "exp1"), (e2, "exp2")],
            key_cols=["CDR3_beta"],
            add_occurrence_flags=True,
            add_combined_stats=True,
            verbose=False,
        )
        assert "occurs_in_exp1" in merged.columns
        assert "occurs_in_exp2" in merged.columns
        assert merged["combined.total_cells.count"].sum() == pytest.approx(9.0)

    def test_pretty_antigen_falls_back_to_global_map_and_ensembl_dedupes_warning(self, caplog):
        set_antigen_labels({"P1": "GlobalAg1", "P2": "GlobalAg2"})
        try:
            assert pretty_antigen("P1", labels={"P99": "LocalOnly"}) == "GlobalAg1"
            assert pretty_antigen("P99", labels={"P99": "LocalOnly"}) == "LocalOnly"
        finally:
            set_antigen_labels({})

        # Duplicate known static Ensembl ID (CD3D = ENSG00000167286) must not warn
        with caplog.at_level(logging.WARNING):
            res = ensembl_ids_to_symbols(["ENSG00000167286", "ENSG00000167286"])
        assert res["ENSG00000167286"] == "CD3D"
        assert "kept raw" not in caplog.text


class TestTilAndSctEdgeCases:
    """Issue #448: cross-sample TIL min_til_cells, empty/NaN TIL helpers, SCT custom group_cols & string bools."""

    def test_match_til_accumulates_across_samples_before_min_til_cells(self):
        culture = pd.DataFrame(
            {
                "CDR3ab": ["A_B", "C_D"],
                "CDR3_alpha": ["A", "C"],
                "CDR3_beta": ["B", "D"],
                "max_frequency": [0.1, 0.1],
            }
        )
        # Clone A_B has 1 cell in TIL_1 and 1 cell in TIL_2 (both donor D1) -> total 2 >= min_til_cells=2
        til1 = pd.DataFrame(
            {"CDR3_alpha": ["A"], "CDR3_beta": ["B"], "patient_id": ["D1"]}
        )
        til2 = pd.DataFrame(
            {"CDR3_alpha": ["A"], "CDR3_beta": ["B"], "patient_id": ["D1"]}
        )
        matched = match_til(culture, {"TIL_1": til1, "TIL_2": til2}, min_til_cells=2)
        by_c = matched.set_index("CDR3ab")
        assert bool(by_c.loc["A_B", "til_match"]) is True
        assert by_c.loc["A_B", "til_cell_count"] == 2
        assert by_c.loc["A_B", "max_til_cells_per_donor"] == 2
        assert bool(by_c.loc["C_D", "til_match"]) is False

    def test_til_helpers_handle_empty_and_stringified_til_match(self):
        empty_sum = summarize_til_clonotypes(
            {"TIL_1": pd.DataFrame({"CDR3_alpha": ["A"], "CDR3_beta": ["B"]})},
            min_cells=10,
        )
        assert "CDR3ab" in empty_sum.columns
        assert "til_cell_count" in empty_sum.columns

        df_str = pd.DataFrame(
            {
                "CDR3ab": ["A_B", "C_D"],
                "til_match": ["False", np.nan],
                "til_cell_count": [0, 0],
                "til_frequency": [0.0, 0.0],
                "max_frequency": [0.1, 0.2],
            }
        )
        enr = get_til_enrichment(df_str)
        assert "til_enrichment" in enr.columns
        assert len(enr) == 0
        summ = get_til_summary(df_str)
        assert summ["til_matched_clones"] == 0

    def test_sct_aggregate_stringified_hq_custom_group_cols_and_nan_pair(self):
        df = pd.DataFrame(
            {
                "CDR3_beta": ["CASSB1", "CASSB1"],
                "CDR3_pair": ["CAA/CASSB1", np.nan],
                "high_quality": ["True", "False"],
                "Top1.mutation.PE": ["KRAS_G12D", "NOISE"],
                "snr": [10.0, 1.0],
            }
        )
        agg = aggregate_sct(df, group_cols=["CDR3_beta"], verbose=False)
        assert len(agg) == 1
        assert agg["num_original_entries"].iloc[0] == 2
        # High-quality stringified "True" row wins over low-quality noise row
        assert agg["mutation"].iloc[0] == "KRAS_G12D"

        specs = get_sct_specificities(df)
        assert specs == {"CAA/CASSB1": "KRAS_G12D"}
