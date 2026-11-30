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

"""Regression tests for Wave 1B fixes (#417, #418, #419, #421)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from tcrsift.assemble import assemble_full_sequences
from tcrsift.assemble.codons import (
    CodonOptimization,
    _add_single_chain,
    _revcomp,
    back_translate,
    optimize_codons,
    optimize_or_recode_prefix,
    recode_codons,
    translate_dna,
)
from tcrsift.assemble.constants import HUMAN_CONSTANT_REGIONS_AA
from tcrsift.assemble.germline import _pick_v_for_partial, reconstruct_germline_vdj_chain
from tcrsift.assemble.qc import _nt_translates_to
from tcrsift.assemble.vregion import _parse_vregion_fasta_with_nt
from tcrsift.til_select import _extract_paired_cdr3_from_consensus_df

_FAKE_TRAV8_4_AA = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVS"
_FAKE_TRAV8_4_NT = optimize_codons(_FAKE_TRAV8_4_AA)


class TestGermlineAndVRegionSafety:
    """Issue #417: premature-stop contigs, 0%-identity partials, 5'-partial IMGT alleles."""

    def test_premature_stop_donor_contig_not_overwritten_by_germline(self, monkeypatch):
        monkeypatch.setattr(
            "tcrsift.assemble.germline.germline_vregion_sequences",
            lambda *a, **k: [("01", "F", _FAKE_TRAV8_4_AA, _FAKE_TRAV8_4_NT)],
        )
        bad_row = {
            "VDJ_alpha_aa": "AQSVTQLGSHV*VSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS",
            "CDR3_alpha": "CAVSDQAGTALIF",
            "alpha_v_gene": "TRAV8-4",
            "alpha_j_gene": "TRAJ15",
        }
        aa, nt, src, allele = reconstruct_germline_vdj_chain(bad_row, "alpha", species="human")
        assert aa is None and nt is None and src is None and allele is None

    def test_short_partial_requires_identity_not_0_percent(self, monkeypatch):
        monkeypatch.setattr(
            "tcrsift.assemble.germline.germline_vregion_sequences",
            lambda *a, **k: [("01", "F", _FAKE_TRAV8_4_AA, _FAKE_TRAV8_4_NT)],
        )
        # 2-aa 'QQ' has 0% identity with TRAV8-4's C-terminal FR3 ('YF')
        assert _pick_v_for_partial("TRAV8-4", "QQ", species="human", codon_species="human") is None
        # Exact 2-aa 'YF' still matches
        assert _pick_v_for_partial("TRAV8-4", "YF", species="human", codon_species="human") is not None

    def test_partial_extending_upstream_of_fr1_right_aligns(self, monkeypatch):
        monkeypatch.setattr(
            "tcrsift.assemble.germline.germline_vregion_sequences",
            lambda *a, **k: [("01", "F", _FAKE_TRAV8_4_AA, _FAKE_TRAV8_4_NT)],
        )
        c104 = _FAKE_TRAV8_4_AA.rfind("C")
        g_fr = _FAKE_TRAV8_4_AA[:c104]
        # Prepend 2 N-terminal leader residues before FR1
        picked = _pick_v_for_partial("TRAV8-4", "TG" + g_fr, species="human", codon_species="human")
        assert picked is not None
        _label, prefix_aa, prefix_nt, offset = picked
        assert prefix_aa == "" and prefix_nt == "" and offset == 0

    def test_parse_vregion_excludes_5prime_partial_alleles(self):
        fasta = (
            ">X1|TRBV30*01|Homo sapiens|F|V-REGION|1..282|282 nt|1| | | | | | |\n"
            + "TCTCAGACTATTCATCAATGGCCAGCG\n"
            ">X2|TRBV30*04|Homo sapiens|(F)|V-REGION|1..276|276 nt|1| | | | | |partial in 5'| |\n"
            + "ACTATTCATCAATGGCCAGCG\n"
        )
        ref, _ = _parse_vregion_fasta_with_nt(fasta)
        alleles = [a for a, _f, _aa in ref.get("TRBV30", [])]
        assert "01" in alleles
        assert "04" not in alleles


class TestCodonOptimizationAndRestrictionSites:
    """Issue #418: reverse-strand avoid_enzymes, full-mode 2A/VDJ->C seams, beta->2A left_context."""

    def test_reverse_complement_avoid_enzymes_removed_from_constants(self):
        vdj_a = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        vdj_b = "DGGITQSPKYLFRKEGQNVTLSCEQNLNHDAMYWYRQDPGQGLRLIYYSQIVNDFQKGDIAEGYSVSREKKESFPLTVTSAQKNPTAFYLCASSIRSSYEQYFGPGTRLTVT"
        df = pd.DataFrame(
            [
                {
                    "CDR3ab": "CAVSDQAGTALIF_CASSIRSSYEQYF",
                    "CDR3_alpha": "CAVSDQAGTALIF",
                    "CDR3_beta": "CASSIRSSYEQYF",
                    "alpha_v_gene": "TRAV8-4",
                    "alpha_j_gene": "TRAJ15",
                    "alpha_c_gene": "TRAC",
                    "beta_v_gene": "TRBV19",
                    "beta_j_gene": "TRBJ2-7",
                    "beta_c_gene": "TRBC1",
                    "VDJ_alpha_aa": vdj_a,
                    "VDJ_beta_aa": vdj_b,
                }
            ]
        )
        # SapI = GCTCTTC (revcomp GAAGAGC); BfuAI = ACCTGC (revcomp GCAGGT)
        out = assemble_full_sequences(
            df,
            alpha_leader="CD28",
            beta_leader="CD8A",
            linker="T2A",
            codon_optimization="full",
            avoid_enzymes=("GCTCTTC", "ACCTGC"),
            verbose=False,
            show_progress=False,
        )
        sc = out["single_chain_nt_optimized"].iloc[0].upper()
        for site in ("GCTCTTC", _revcomp("GCTCTTC"), "ACCTGC", _revcomp("ACCTGC")):
            assert site not in sc

    def test_full_mode_scrubs_2a_linker_and_vdj_c_seam_restriction_sites(self):
        vdj_a = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        vdj_b = "DGGITQSPKYLFRKEGQNVTLSCEQNLNHDAMYWYRQDPGQGLRLIYYSQIVNDFQKGDIAEGYSVSREKKESFPLTVTSAQKNPTAFYLCASSIRSSYEQYFGPGTRLTVT"
        df = pd.DataFrame(
            [
                {
                    "CDR3ab": "CAVSDQAGTALIF_CASSIRSSYEQYF",
                    "CDR3_alpha": "CAVSDQAGTALIF",
                    "CDR3_beta": "CASSIRSSYEQYF",
                    "alpha_v_gene": "TRAV8-4",
                    "alpha_j_gene": "TRAJ15",
                    "alpha_c_gene": "TRAC",
                    "beta_v_gene": "TRBV19",
                    "beta_j_gene": "TRBJ2-7",
                    "beta_c_gene": "TRBC1",
                    "VDJ_alpha_aa": vdj_a,
                    "VDJ_beta_aa": vdj_b,
                }
            ]
        )
        out = assemble_full_sequences(
            df,
            alpha_leader="CD8A",
            beta_leader="CD28",
            linker="F2A",
            codon_optimization="full",
            verbose=False,
            show_progress=False,
        )
        # F2A had revcomp BsmBI (GAGACG) and E2A/F2A + CD8A leader formed NcoI (CCATGG)
        assert not out["synth_restriction_sites"].iloc[0]

        # VDJ->C seam: ...VV + DIQN forms SalI (GTCGAC) unless scrubbed in mode="full"
        const_opt = back_translate("D") + optimize_codons(HUMAN_CONSTANT_REGIONS_AA["TRAC"])
        prefix_opt, _, _ = optimize_or_recode_prefix(
            donor_aa="MAAAAAAAAAAVV",
            leader_nt="",
            vdj_nt="",
            const_opt=const_opt,
            recode=CodonOptimization(mode="full"),
        )
        assert "GTCGAC" not in (prefix_opt + const_opt)

    def test_recode_codons_left_context_and_beta_2a_seam(self):
        # left_context ends with TTC, nt starts with GAG (E) -> TTCGAG seam site
        recoded, changed = recode_codons(
            "GAGGGC",
            restriction_sites=("TTCGAG",),
            left_context="GACTTC",
        )
        assert "TTCGAG" not in ("GACTTC" + recoded)
        assert translate_dna(recoded)[0] == "EG"
        assert changed

        # Same across _add_single_chain beta->T2A seam
        df_sc = pd.DataFrame(
            [
                {
                    "full_beta_aa": "MDF",
                    "full_alpha_aa": "MAC",
                    "full_beta_nt_optimized": "ATGGACTTCTAATGA",
                    "full_alpha_nt_optimized": "ATGGCCTGCTAATGA",
                }
            ]
        )
        out_sc = _add_single_chain(
            df_sc, "T2A", recode=CodonOptimization(avoid_enzymes=("TTCGAG",))
        )
        assert "TTCGAG" not in out_sc["single_chain_nt_optimized"].iloc[0].upper()


class TestLowercaseStopCodons:
    """Issue #419: lowercase trailing stops must be stripped before 2A and accepted in QC."""

    def test_lowercase_stops_stripped_in_single_chain_and_qc(self):
        df = pd.DataFrame(
            [
                {
                    "full_beta_aa": "MAC",
                    "full_alpha_aa": "MDF",
                    "full_beta_nt": "atggcctgctaatga",
                    "full_alpha_nt": "atggacttctaatga",
                }
            ]
        )
        out = _add_single_chain(df, "T2A")
        sc_nt = out["single_chain_nt"].iloc[0]
        translated, _ = translate_dna(sc_nt)
        assert translated.startswith("MAC") and translated.endswith("MDF")
        assert _nt_translates_to("atggcctgctaatga", "MAC") is True


class TestTilSelectConsensusChimeraFix:
    """Issue #421: dual-chain consensus rows must not stitch fields across rows."""

    def test_extract_paired_cdr3_does_not_backfill_from_secondary_alpha(self):
        cons = pd.DataFrame(
            {
                "clonotype_id": ["clonotype1", "clonotype1", "clonotype1"],
                "chain": ["TRA", "TRA", "TRB"],
                "full_length": [True, True, True],
                "productive": [True, True, True],
                "umis": [100, 10, 50],
                "reads": [500, 50, 250],
                "cdr3": ["CAAPRIMARY", "CAASECOND", "CASSBETA"],
                "v_gene": ["TRAV1-1", "TRAV12-2", "TRBV5-1"],
                "fwr1": [np.nan, "WRONG_FWR1_FROM_ALPHA2", "BETAFWR1"],
                "c_gene": [np.nan, "WRONG_C_FROM_ALPHA2", "TRBC1"],
            }
        )
        piv, _ = _extract_paired_cdr3_from_consensus_df(cons, Path("cons.csv"))
        assert piv["alpha_cdr3_aa"].iloc[0] == "CAAPRIMARY"
        assert "WRONG_FWR1_FROM_ALPHA2" not in str(piv["alpha_full_aa"].iloc[0])
        assert pd.isna(piv["alpha_c_gene"].iloc[0])
