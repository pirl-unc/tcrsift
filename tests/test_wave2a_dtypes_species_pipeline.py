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

"""Regression tests for Wave 2A fixes (#422, #423, #424, #425)."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from tcrsift._dtypes import rehydrate_obs
from tcrsift.config import TCRsiftConfig
from tcrsift.loader import load_samples
from tcrsift.pipeline import run_pipeline
from tcrsift.report import build_selected_report
from tcrsift.sample_sheet import Sample, SampleSheet, load_sample_sheet
from tcrsift.species import normalize_species


def _write_vdj_dir(vdj_dir: Path, rows: list[dict]) -> Path:
    vdj_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(vdj_dir / "filtered_contig_annotations.csv", index=False)
    return vdj_dir


def _write_gex_mtx(gex_dir: Path, barcodes: list[str]) -> Path:
    import gzip

    from scipy.io import mmwrite
    from scipy.sparse import csc_matrix

    mtx_dir = gex_dir / "filtered_feature_bc_matrix"
    mtx_dir.mkdir(parents=True, exist_ok=True)
    genes = ["CD3E", "CD4", "CD8A", "CD8B"]
    with gzip.open(mtx_dir / "barcodes.tsv.gz", "wt") as fh:
        fh.write("\n".join(barcodes) + "\n")
    with gzip.open(mtx_dir / "features.tsv.gz", "wt") as fh:
        for i, g in enumerate(genes):
            fh.write(f"ENSG{i:06d}\t{g}\tGene Expression\n")
    # features x barcodes
    mat = csc_matrix(np.tile(np.array([[10], [0], [10], [5]]), (1, len(barcodes))))
    with gzip.open(mtx_dir / "matrix.mtx.gz", "wb") as fh:
        mmwrite(fh, mat)
    return gex_dir


def _vdj_pair_rows(
    barcode: str,
    *,
    v_a: str = "TRAV12-1",
    j_a: str = "TRAJ15",
    c_a: str = "TRAC",
    v_b: str = "TRBV19",
    j_b: str = "TRBJ2-7",
    c_b: str = "TRBC2",
    cdr3_a: str = "CAVSDQAGTALIF",
    cdr3_b: str = "CASSIRSSYEQYF",
    umis: int = 10,
) -> list[dict]:
    return [
        {
            "barcode": barcode,
            "is_cell": True,
            "contig_id": f"{barcode}_contig_1",
            "high_confidence": True,
            "chain": "TRA",
            "v_gene": v_a,
            "d_gene": "None",
            "j_gene": j_a,
            "c_gene": c_a,
            "full_length": True,
            "productive": True,
            "cdr3": cdr3_a,
            "cdr3_nt": "TGT" * len(cdr3_a),
            "reads": umis * 10,
            "umis": umis,
        },
        {
            "barcode": barcode,
            "is_cell": True,
            "contig_id": f"{barcode}_contig_2",
            "high_confidence": True,
            "chain": "TRB",
            "v_gene": v_b,
            "d_gene": "TRBD1",
            "j_gene": j_b,
            "c_gene": c_b,
            "full_length": True,
            "productive": True,
            "cdr3": cdr3_b,
            "cdr3_nt": "TGT" * len(cdr3_b),
            "reads": umis * 10,
            "umis": umis,
        },
    ]


class TestDtypesAndSampleSheetSerialization:
    """Issue #422: numeric _STRING_COLS must serialize cleanly in write_h5ad."""

    def test_rehydrate_obs_numeric_string_col_writes_h5ad(self, tmp_path):
        adata = ad.AnnData(
            obs=pd.DataFrame(
                {"timepoint": [0, 14], "sample": ["s1", "s2"], "antigen_name": [101, 202]},
                index=["c1", "c2"],
            )
        )
        rehydrate_obs(adata)
        out = tmp_path / "out.h5ad"
        adata.write_h5ad(out)
        rt = ad.read_h5ad(out)
        assert list(rt.obs["timepoint"].astype(str)) == ["0", "14"]
        assert list(rt.obs["antigen_name"].astype(str)) == ["101", "202"]

    def test_sample_sheet_csv_numeric_timepoint_and_blank_sample_validation(self, tmp_path):
        vdj1 = _write_vdj_dir(tmp_path / "vdj1", _vdj_pair_rows("BC1"))
        vdj2 = _write_vdj_dir(tmp_path / "vdj2", _vdj_pair_rows("BC2"))
        csv_path = tmp_path / "samples.csv"
        csv_path.write_text(
            f"sample,vdj_dir,timepoint,antigen_name\nS1,{vdj1},0,007\nS2,{vdj2},14,012\n"
        )
        sheet = load_sample_sheet(csv_path)
        assert [s.timepoint for s in sheet.samples] == ["0", "14"]
        assert [s.antigen_name for s in sheet.samples] == ["007", "012"]
        loaded = load_samples(sheet, show_progress=False, verbose=False)
        assert set(loaded.obs["timepoint"].astype(str)) == {"0", "14"}

        bad_csv = tmp_path / "bad.csv"
        bad_csv.write_text(f"sample,vdj_dir\n,{vdj1}\n")
        with pytest.raises(ValueError, match="sample"):
            load_sample_sheet(bad_csv)


class TestSpeciesPreservationAndNormalization:
    """Issue #423: preserve mouse species under species='auto' and handle pd.NA / float32 NaN."""

    def test_normalize_species_handles_pd_na_and_float32_nan(self):
        assert normalize_species(pd.NA) == "human"
        assert normalize_species(pd.NA, default="mouse") == "mouse"
        assert normalize_species(np.float32("nan")) == "human"
        assert normalize_species(np.float64("nan")) == "human"

    def test_load_samples_auto_respects_sample_sheet_mouse_species(self, tmp_path):
        # Uppercase IMGT/mm10 gene names where auto-detection alone can be ambiguous
        vdj = _write_vdj_dir(tmp_path / "vdj_m", _vdj_pair_rows("BC1"))
        sheet = SampleSheet(
            samples=[Sample(sample="M1", vdj_dir=str(vdj))],
            species="mouse",
        )
        adata = load_samples(sheet, species="auto", show_progress=False, verbose=False)
        assert adata.uns["species"] == "mouse"
        assert list(adata.obs["species"].unique()) == ["mouse"]


class TestPipelineSampleSheetZeroClonesAndMinUmi:
    """Issues #424 and #425."""

    def test_run_pipeline_accepts_sample_sheet_object_with_assembly_and_zero_clones(self, tmp_path):
        vdj = _write_vdj_dir(tmp_path / "vdj_s1", _vdj_pair_rows("BC1", umis=5))
        gex = _write_gex_mtx(tmp_path / "gex_s1", ["BC1"])
        sheet = SampleSheet(samples=[Sample(sample="S1", vdj_dir=str(vdj), gex_dir=str(gex))])

        # 1) 0 surviving clones reaching Step 7 (e.g. per-sample scope / Step 5-6 filter)
        # completes cleanly without raising TCRsiftValidationError from assemble_full_sequences
        cfg_zero = TCRsiftConfig()
        cfg_zero.load.min_genes = 0
        cfg_zero.load.min_counts = 0
        cfg_zero.filter.min_cells = 100
        cfg_zero.filter.fdr_scope = "per-sample"
        cfg_zero.filter.method = "threshold"
        cfg_zero.filter.require_complete = False
        cfg_zero.output.generate_plots = False
        cfg_zero.output.generate_report = False
        cfg_zero.annotate.enable_public_db = False

        out_zero = tmp_path / "out_zero"
        run_pipeline(sheet, out_zero, config=cfg_zero, allow_canonical_fallback=True)
        assert (out_zero / "data" / "full_sequences.csv").is_file()
        assert len(pd.read_csv(out_zero / "data" / "full_sequences.csv")) == 0

        # 2) Passing a SampleSheet object with >=1 surviving clone reaches Step 7 without TypeError
        cfg_ok = TCRsiftConfig()
        cfg_ok.load.min_genes = 0
        cfg_ok.load.min_counts = 0
        cfg_ok.filter.min_cells = 1
        cfg_ok.filter.min_frequency = 0.0
        cfg_ok.filter.method = "threshold"
        cfg_ok.filter.require_complete = False
        cfg_ok.assemble.germline_vdj_fallback = False
        cfg_ok.output.generate_plots = False
        cfg_ok.output.generate_report = True  # exercises strict='skip' graceful handling
        cfg_ok.annotate.enable_public_db = False

        out_ok = tmp_path / "out_ok"
        run_pipeline(sheet, out_ok, config=cfg_ok, allow_canonical_fallback=True)
        assert (out_ok / "data" / "full_sequences.csv").is_file()

    def test_run_pipeline_propagates_min_umi_to_clone_sample_long(self, tmp_path):
        rows_s1 = _vdj_pair_rows("BC1", cdr3_a="CAAA", cdr3_b="CASSA", umis=10) + _vdj_pair_rows(
            "BC2", cdr3_a="CAAB", cdr3_b="CASSB", umis=3
        )
        rows_s2 = _vdj_pair_rows("BC3", cdr3_a="CAAA", cdr3_b="CASSA", umis=10)
        vdj1 = _write_vdj_dir(tmp_path / "vdj_1", rows_s1)
        vdj2 = _write_vdj_dir(tmp_path / "vdj_2", rows_s2)
        gex1 = _write_gex_mtx(tmp_path / "gex_1", ["BC1", "BC2"])
        gex2 = _write_gex_mtx(tmp_path / "gex_2", ["BC3"])
        sheet = SampleSheet(
            samples=[
                Sample(sample="S1", vdj_dir=str(vdj1), gex_dir=str(gex1)),
                Sample(sample="S2", vdj_dir=str(vdj2), gex_dir=str(gex2)),
            ]
        )
        cfg = TCRsiftConfig()
        cfg.load.min_genes = 0
        cfg.load.min_counts = 0
        cfg.clonotype.min_umi = 5  # excludes BC2 (umi=3)
        cfg.filter.min_cells = 1
        cfg.filter.min_frequency = 0.0
        cfg.filter.method = "threshold"
        cfg.filter.require_complete = False
        cfg.assemble.enabled = False
        cfg.output.generate_plots = False
        cfg.output.generate_report = False
        cfg.annotate.enable_public_db = False

        out_dir = tmp_path / "out_umi"
        run_pipeline(sheet, out_dir, config=cfg)
        cl = pd.read_csv(out_dir / "data" / "clonotypes.csv")
        long_df = pd.read_csv(out_dir / "data" / "clone_sample_long.csv")
        assert set(cl["CDR3ab"]) == {"CAAA_CASSA"}
        assert set(long_df["CDR3ab"]) == {"CAAA_CASSA"}

    def test_build_selected_report_handles_empty_selection(self, tmp_path):
        sel_df = pd.DataFrame(columns=["CDR3ab"])
        cl_df = pd.DataFrame(
            [{"CDR3ab": "CAAA_CASSA", "CDR3_alpha": "CAAA", "CDR3_beta": "CASSA", "cell_count": 5}]
        )
        out_dir = tmp_path / "report_empty"
        res = build_selected_report(sel_df, cl_df, out_dir, allow_canonical_fallback=True)
        assert res.empty
        assert (out_dir / "selected_clones.csv").is_file()
        assert (out_dir / "selected_clones_qc.txt").is_file()
