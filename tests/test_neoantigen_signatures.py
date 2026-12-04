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

"""Neoantigen-reactivity signature registry + dispatcher (#309).

The published signatures are NOT interchangeable weighted gene sums, so the
registry records each one's true structure (genes / sign / units / method /
citation) and the dispatcher routes each to the matching scorer. These tests
lock the registry shape and the MANAscore ``weighted_z`` formula.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from tcrsift import signature_methods as sm
from tcrsift import signatures


class TestNeoantigenConstants:
    def test_manascore_directions(self):
        # +CXCL13, +ENTPD1, -IL7R (log-normalized) — the reproducible part.
        assert signatures.MANASCORE_UP_HGNC == ("CXCL13", "ENTPD1")
        assert signatures.MANASCORE_DOWN_HGNC == ("IL7R",)
        assert signatures.MANASCORE_WEIGHTS_HGNC == {
            "CXCL13": 1.0, "ENTPD1": 1.0, "IL7R": -1.0,
        }

    def test_neotcr_set_sizes(self):
        # 243-gene CD8 / 40-gene CD4 sets (Lowery Table S10), deduped.
        assert len(signatures.NEOTCR8_GENES_HGNC) == 243
        assert len(signatures.NEOTCR4_GENES_HGNC) == 40
        assert len(set(signatures.NEOTCR8_GENES_HGNC)) == 243
        # A hyphenated HLA symbol survived embedding intact.
        assert "HLA-DPA1" in signatures.NEOTCR8_GENES_HGNC
        assert "CXCL13" in signatures.NEOTCR4_GENES_HGNC

    def test_neotcr_pbl_set(self):
        # 151-gene circulating (PBL) neoantigen-reactive CD8 set (Yossef Cancer
        # Cell 2023, Table S2D, cluster C9 avg_log2FC>=0.5), deduped and verbatim.
        pbl = signatures.NEOTCRPBL_GENES_HGNC
        assert len(pbl) == 151
        assert len(set(pbl)) == 151  # no duplicates
        assert pbl[0] == "PASK"  # top gene by log2FC
        # Hallmark blood-memory / inhibitory members present verbatim.
        for g in ("SELL", "LEF1", "KLF2", "CTLA4", "TIGIT", "ITGAE", "HLA-DRB1"):
            assert g in pbl
        # Distinct from the TIL-derived NeoTCR8 (different signature).
        assert set(pbl) != set(signatures.NEOTCR8_GENES_HGNC)


class TestRegistryStructure:
    def test_registry_records_method_units_citation(self):
        reg = sm.NEOANTIGEN_SIGNATURES
        expected = {
            "MANAscore",
            "NeoTCR8",
            "NeoTCR4",
            "NeoTCR_PBL",
            "Duhen_CD39_CD103",
            "VanDerLeun_TRT",
            "Hanada_CD8",
            "Oliveira_TumorSpecific",
            "Meng_TR30",
            "TRTpred",
        }
        assert set(reg) == expected
        assert reg["MANAscore"].method == "weighted_z"
        assert reg["MANAscore"].units == "log1p"
        assert "39900903" in reg["MANAscore"].citation  # PMID
        for name in ("NeoTCR8", "NeoTCR4"):
            assert reg[name].method == "geneset_enrichment"
            assert reg[name].units == "log1p"
            assert "35113651" in reg[name].citation
        # NeoTCR_PBL is a geneset too, but from the Yossef Cancer Cell 2023 paper.
        assert reg["NeoTCR_PBL"].method == "geneset_enrichment"
        assert reg["NeoTCR_PBL"].units == "log1p"
        assert "38039963" in reg["NeoTCR_PBL"].citation
        assert reg["Duhen_CD39_CD103"].genes_up == ("ENTPD1", "ITGAE")
        assert "30006565" in reg["Duhen_CD39_CD103"].citation
        assert len(reg["VanDerLeun_TRT"].genes_up) == 9
        assert "32024970" in reg["VanDerLeun_TRT"].citation
        assert len(reg["Hanada_CD8"].genes_up) == 27
        assert len(reg["Hanada_CD8"].genes_down) == 5
        assert "35452604" in reg["Hanada_CD8"].citation
        assert len(reg["Oliveira_TumorSpecific"].genes_up) == 72
        assert len(reg["Oliveira_TumorSpecific"].genes_down) == 26
        assert "34290406" in reg["Oliveira_TumorSpecific"].citation
        assert len(reg["Meng_TR30"].genes_up) == 30
        assert reg["Meng_TR30"].method == "geneset_enrichment"
        assert "37967201" in reg["Meng_TR30"].citation
        assert len(reg["TRTpred"].genes_up) == 90
        assert len(reg["TRTpred"].genes_down) == 89
        assert "38714897" in reg["TRTpred"].citation
        # Anti-leakage guard (#144) and deduplication across all published sets.
        for name, sig in reg.items():
            assert len(sig.genes_up) == len(set(sig.genes_up)), name
            assert len(sig.genes_down) == len(set(sig.genes_down)), name
            assert not (set(sig.genes_up) & set(sig.genes_down)), name
            assert not [g for g in sig.all_genes if sm.is_receptor_gene(g)], name

    def test_signature_defaults_backward_compatible(self):
        # Pre-existing signatures stay plain zscore/log1p (no behaviour change).
        s = sm.SIGNATURES["Cytolytic"]
        assert s.method == "zscore" and s.units == "log1p" and s.citation == ""


class TestScoreByName:
    def _mana_frame(self):
        return pd.DataFrame({
            "CXCL13": [0.0, 10.0, 0.0, 5.0],
            "ENTPD1": [0.0, 8.0, 0.0, 4.0],
            "IL7R":   [10.0, 0.0, 9.0, 0.0],
        })

    def test_manascore_matches_reference_formula(self):
        expr = self._mana_frame()
        got = sm.score_by_name(expr, "manascore")  # case-insensitive lookup

        def z(col):
            v = np.log1p(expr[col].to_numpy())
            return (v - v.mean()) / v.std(ddof=0)

        expected = (z("CXCL13") + z("ENTPD1") - z("IL7R")) / np.sqrt(3)
        assert np.allclose(got.to_numpy(), expected)

    def test_manascore_high_low_ordering(self):
        s = sm.score_by_name(self._mana_frame(), "MANAscore")
        # CXCL13/ENTPD1-high IL7R-low cell (1) scores above the inverse (0).
        assert s.iloc[1] > 0 > s.iloc[0]

    def test_unknown_signature_raises(self):
        try:
            sm.score_by_name(self._mana_frame(), "not_a_signature")
        except KeyError as e:
            assert "not_a_signature" in str(e)
        else:
            raise AssertionError("expected KeyError")

    def test_geneset_enrichment_frame_fallback(self, caplog):
        # On a bare frame (no full gene universe) geneset_enrichment falls back
        # to a mean-z proxy and warns — it must not raise.
        expr = pd.DataFrame({"CXCL13": [0.0, 2.0, 50.0], "GZMB": [1.0, 4.0, 9.0]})
        with caplog.at_level(logging.WARNING):
            got = sm.score_by_name(expr, "NeoTCR8", on_missing="ignore")
        logged = np.log1p(expr)
        expected = ((logged - logged.mean()) / logged.std(ddof=0)).mean(axis=1)
        np.testing.assert_allclose(got, expected)
        np.testing.assert_allclose(sm.score_by_name(logged, "NeoTCR8", log1p=False, on_missing="ignore"), expected)
        assert any("mean-z proxy" in r.message for r in caplog.records)

    def test_weighted_z_ignores_missing_down_gene(self):
        # IL7R absent → score from up genes only, still finite.
        expr = pd.DataFrame({"CXCL13": [0.0, 4.0], "ENTPD1": [0.0, 3.0]})
        got = sm.score_by_name(expr, "manascore", on_missing="ignore")
        assert np.isfinite(got.to_numpy()).all()
        assert got.iloc[1] > got.iloc[0]

    def test_geneset_uses_log_normalized_x_even_when_raw_exists(self):
        import scanpy as sc

        from tests.test_til_prioritize import _til_cells

        cells = _til_cells()
        sc.pp.normalize_total(cells, target_sum=10000)
        sc.pp.log1p(cells)
        expected = sm.score_by_name(cells, "NeoTCR8")
        assert expected.std() > 0
        raw = cells.copy()
        raw.X = np.zeros_like(raw.X)
        cells.raw = raw
        pd.testing.assert_series_equal(sm.score_by_name(cells, "NeoTCR8"), expected)
