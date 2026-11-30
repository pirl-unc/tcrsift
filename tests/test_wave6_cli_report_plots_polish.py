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

"""Regression tests for Wave 6 fixes (#449, #450, #451)."""

from __future__ import annotations

import logging
from types import SimpleNamespace

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")

from tcrsift.cli.common import setup_logging
from tcrsift.cli.filter import cmd_select
from tcrsift.mnemonic import _make_pronounceable
from tcrsift.plots.atlas import (
    plot_provenance,
    plot_raincloud,
    plot_signature_vs_background,
)
from tcrsift.plots.ranks import (
    plot_clone_freq_vs_signature_per_sample,
    plot_clone_tracking_slopes,
    plot_cumulative_coverage,
)
from tcrsift.plots.repertoire import plot_filter, plot_pgen_distribution
from tcrsift.plots.reports import create_tcr_sequence_pdf
from tcrsift.plots.selection import (
    plot_assembly,
    plot_method_overlap,
    plot_method_recovery,
    plot_prism_components,
)
from tcrsift.report import resolve_report_name


class TestCliAndReportFixes:
    """Issue #449: setup_logging level update, donors report name, --prism tiers, PDF mkdir."""

    def test_setup_logging_updates_root_level_when_handlers_exist(self):
        root = logging.getLogger()
        orig = root.level
        try:
            setup_logging(verbose=False)
            assert root.level == logging.INFO
            setup_logging(verbose=True)
            assert root.level == logging.DEBUG
        finally:
            root.setLevel(orig)

    def test_resolve_report_name_reads_semicolon_donors_column(self, tmp_path):
        df_single = pd.DataFrame({"donors": ["P1", "P1;P1", None]})
        assert resolve_report_name(tmp_path / "data", clones_df=df_single) == "P1"

        df_multi = pd.DataFrame({"donors": ["P1;P2", "P1"]})
        # Multiple distinct donors -> falls back to directory name
        out_dir = tmp_path / "my_cohort" / "data"
        out_dir.mkdir(parents=True)
        assert resolve_report_name(out_dir, clones_df=df_multi) == "my_cohort"

    def test_cmd_select_prism_honors_emit_per_sample_tiers(self, tmp_path):
        long_csv = tmp_path / "long.csv"
        pd.DataFrame(
            {
                "CDR3ab": ["A_B", "C_D"],
                "sample": ["S1", "S1"],
                "method": ["M1", "M1"],
                "cells": [10, 5],
                "frequency": [0.1, 0.05],
                "ppost_alpha": [-10.0, -12.0],
                "ppost_beta": [-11.0, -13.0],
                "antigen_response_score": [1.0, 2.0],
                "naive_score": [0.5, 0.1],
            }
        ).to_csv(long_csv, index=False)
        out_csv = tmp_path / "selected.csv"
        args = SimpleNamespace(
            input=str(long_csv),
            output=str(out_csv),
            clonotypes=None,
            clone_scores=str(long_csv),
            config=None,
            prism=True,
            condition_col="method",
            gate=0.001,
            top_freq=5,
            top_prism=2,
            rescue_target=0,
            rescue_rank_col=None,
            grid=False,
            emit_per_sample_tiers=True,
            verbose=False,
        )
        cmd_select(args)
        assert out_csv.exists()
        assert (tmp_path / "clone_sample_per_sample_tiers.csv").exists()

    def test_create_tcr_sequence_pdf_creates_missing_parent_dir(self, tmp_path):
        pdf_path = tmp_path / "nested" / "sub" / "sequences.pdf"
        df = pd.DataFrame(
            {
                "CDR3ab": ["CAAA_CASSB"],
                "CDR3_alpha": ["CAAA"],
                "CDR3_beta": ["CASSB"],
                "full_alpha_aa": ["M" + "A" * 50],
            }
        )
        create_tcr_sequence_pdf(
            df, pdf_path, sequence_columns={"full_alpha_aa": "Alpha"}, strict=False
        )
        assert pdf_path.exists() and pdf_path.stat().st_size > 0


class TestPlotsNaAndNonFiniteFixes:
    """Issue #450: Pandas 3 StringDtype NAs in atlas, -inf log-probs, all-NaN string cols."""

    def test_atlas_plots_handle_string_dtype_with_pd_na(self, tmp_path):
        adata = ad.AnnData(
            X=np.ones((6, 2), dtype=float),
            obs=pd.DataFrame(
                {
                    "group": pd.Series(["G1", "G1", "G2", "G2", pd.NA, pd.NA], dtype="string"),
                    "antigen": pd.Series(["Ag1", pd.NA, "Ag2", pd.NA, pd.NA, "Ag1"], dtype="string"),
                    "flag": [True, False, True, False, True, False],
                    "sig": [1.0, 0.5, 2.0, 1.5, 0.2, 0.8],
                },
                index=[f"c{i}" for i in range(6)],
            ),
            var=pd.DataFrame(index=["G1", "G2"]),
        )
        adata.obsm["X_umap"] = np.column_stack([np.arange(6, dtype=float), np.arange(6, dtype=float)])
        p1 = tmp_path / "umap.png"
        plot_provenance(adata, flag="flag", by="antigen", output_path=p1)
        assert p1.exists()

        p2 = tmp_path / "sig_bg.png"
        plot_signature_vs_background(
            adata,
            signature_cols=["sig"],
            group_col="group",
            subset="flag",
            by="antigen",
            output_path=p2,
        )
        assert p2.exists()

        p3 = tmp_path / "rain.png"
        plot_raincloud(
            pd.Series(["A", "A", pd.NA, "B", "B"], dtype="string"),
            [1.0, 2.0, 1.5, 3.0, 4.0],
            output_path=p3,
        )
        assert p3.exists()

    def test_pgen_prism_assembly_and_filter_handle_inf_and_all_nan_strings(self, tmp_path):
        df_pgen = pd.DataFrame(
            {
                "log10_pgen": [-20.0, -25.0, float("-inf"), float("inf"), np.nan],
                "grp": ["A", "A", "A", "B", "B"],
            }
        )
        p1 = tmp_path / "pgen.png"
        plot_pgen_distribution(df_pgen, pgen_col="log10_pgen", group_col="grp", output_path=p1)
        assert p1.exists()

        df_prism = pd.DataFrame(
            {
                "CDR3ab": ["C1", "C2", "C3"],
                "ppost_alpha": [-10.0, float("-inf"), -12.0],
                "selection_route": ["prism", "unselected", "freq"],
            }
        )
        p2 = tmp_path / "prism_comp.png"
        plot_prism_components(
            df_prism,
            selected_ids={"C1"},
            output_path=p2,
            terms=("ppost_alpha",),
        )
        assert p2.exists()

        # All-NaN float string columns in plot_assembly and plot_filter must not crash
        df_nan = pd.DataFrame(
            {
                "full_alpha_aa": [np.nan, np.nan],
                "CDR3_alpha": [np.nan, np.nan],
                "tier": ["tier1", "tier2"],
                "Tcell_type_consensus": [np.nan, np.nan],
            }
        )
        plot_assembly(df_nan, tmp_path / "asm")
        plot_filter(df_nan, tmp_path / "flt")


class TestPlotEdgeCasesAndMnemonicFixes:
    """Issue #451: empty overlap, log cumulative, constant-sig r, dup slopes, NaN recovery, trailing-q."""

    def test_plot_method_overlap_skips_empty_matrix(self, tmp_path):
        out = tmp_path / "empty_overlap.png"
        plot_method_overlap(pd.DataFrame(), out)
        assert not out.exists()

    def test_plot_method_recovery_handles_nan_recovered_and_fraction(self, tmp_path):
        rec = pd.DataFrame(
            {
                "donor": ["D1", "D1"],
                "method": ["M1", "M2"],
                "recovered": [2, np.nan],
                "total": [4, 4],
                "fraction": [np.nan, 0.5],
            }
        )
        out = tmp_path / "recovery.png"
        plot_method_recovery(rec, out)
        assert out.exists()

    def test_plot_ranks_edge_cases_do_not_crash(self, tmp_path):
        clonotypes = pd.DataFrame(
            {
                "CDR3ab": ["DUP", "DUP", "B", "C", "D", "E"],
                "sample_frequencies": [
                    '{"S1": 0.4, "S2": 0.5}',
                    '{"S1": 0.35, "S2": 0.2}',
                    '{"S1": 0.1, "S2": 0.1}',
                    '{"S1": 0.08, "S2": 0.1}',
                    '{"S1": 0.05, "S2": 0.05}',
                    '{"S1": 0.02, "S2": 0.05}',
                ],
            }
        )
        p_cov = plot_cumulative_coverage(clonotypes, tmp_path)
        assert p_cov is not None and p_cov.exists()

        # Duplicate CDR3ab rows in clonotypes must not raise IndexError
        p_slope = plot_clone_tracking_slopes(clonotypes, tmp_path, top_n=2)
        assert p_slope is not None and p_slope.exists()

        # Constant signature expression (std == 0) must not crash or print r=nan
        obs = pd.DataFrame(
            {
                "sample": ["S1"] * 10,
                "CDR3ab": ["DUP", "DUP", "B", "B", "C", "C", "D", "D", "E", "E"],
            },
            index=[f"c{i}" for i in range(10)],
        )
        adata = ad.AnnData(
            X=np.ones((10, 2), dtype=float),  # constant expression across all clones -> std == 0
            obs=obs,
            var=pd.DataFrame(index=["GZMB", "PRF1"]),
        )
        p_sig = plot_clone_freq_vs_signature_per_sample(
            adata,
            clonotypes.drop_duplicates(subset=["CDR3ab"]),
            ["GZMB", "PRF1"],
            "cytotoxic",
            tmp_path,
            min_cells_per_clone=2,
        )
        assert p_sig is not None and p_sig.exists()

    def test_mnemonic_trailing_q_and_consonant_cluster_fixes(self):
        # Trailing 'q' must get 'o' appended (previously `"" in "aeio"` was True!)
        out_q = _make_pronounceable("laq")
        assert out_q.endswith("qo")
        # Preceding consonant before 'q' must be separated by a vowel
        out_kq = _make_pronounceable("kq")
        assert "kq" not in out_kq and out_kq.endswith("qo")
        # 3-consonant invalid cluster like 'kstr' must break instead of allowing pair 'tr'
        out_kstr = _make_pronounceable("kstr")
        assert "kstr" not in out_kstr
