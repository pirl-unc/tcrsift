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

"""Regression tests for Wave 1A assembly bug fixes (#414, #415, #416, #420)."""

from __future__ import annotations

import pandas as pd

from tcrsift.assemble import assemble_full_sequences, validate_sequences
from tcrsift.assemble.codons import optimize_codons, translate_dna
from tcrsift.assemble.constants import (
    ALLELE_REASON_DIVERGENT_CONTIG,
    ALLELE_REASON_OVERRIDDEN,
    ALLELE_REASON_SPARSE_CONTIG,
    HUMAN_CONSTANT_REGIONS_AA,
    MOUSE_CONSTANT_REGIONS_AA,
)
from tcrsift.assemble.contigs import _add_constant_regions
from tcrsift.assemble.leader_policy import apply_leader_policy


def _make_sample_contigs(vdj_nt: str, post_vdj_nt: str) -> dict:
    return {"S1": {"contig_1": "ATG" + vdj_nt + post_vdj_nt}}


class TestContigJunctionFrameSafety:
    """Issue #414: frameshifted/intronic/0%-identity contigs must not be contig-verified."""

    def test_divergent_contig_rejected_for_junction_and_observed_start(self):
        vdj_aa = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        vdj_nt = optimize_codons(vdj_aa)
        # Frameshifted/intronic post-VDJ: TAC ('Y' - valid alpha junction AA!) + 15x GGC (0% TRAC)
        bad_post_nt = "TAC" + "GGC" * 15
        result = {
            "vdj_alpha_aa": vdj_aa,
            "vdj_alpha_nt": vdj_nt,
            "alpha_c_gene": "TRAC",
            "alpha_j_gene": "TRAJ15",  # true germline junction residue is 'N'
        }
        row = pd.Series({"CDR3_alpha": "CAVSDQAGTALIF", "samples": "S1", "alpha_contig_ids": "contig_1"})
        _add_constant_regions(
            result,
            constant_seqs={},
            row=row,
            sample_contigs=_make_sample_contigs(vdj_nt, bad_post_nt),
            vdj_species="human",
            constant_species="human",
        )
        assert result["alpha_allele_called_reason"] == ALLELE_REASON_DIVERGENT_CONTIG
        assert result["alpha_junction_residue"] == "N"
        assert result["alpha_junction_residue_source"] == "j_inferred"
        assert result["alpha_constant_aa"].startswith("NIQNP")
        assert result["alpha_observed_constant_aa_start"] is None
        assert result["alpha_constant_nt_contig"] is None

    def test_sparse_and_overridden_frameshifted_contig_rejected(self):
        vdj_aa = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        vdj_nt = optimize_codons(vdj_aa)
        # Only 4 codons past junction (sparse), wrong reading frame (first post-junction codon GGC != I)
        bad_sparse = "TAC" + "GGC" * 4
        row = pd.Series({"CDR3_alpha": "CAVSDQAGTALIF", "samples": "S1", "alpha_contig_ids": "contig_1"})
        for overrides in (None, {"TRAC": "01"}):
            result = {
                "vdj_alpha_aa": vdj_aa,
                "vdj_alpha_nt": vdj_nt,
                "alpha_c_gene": "TRAC",
                "alpha_j_gene": "TRAJ15",
            }
            _add_constant_regions(
                result,
                constant_seqs={},
                row=row,
                sample_contigs=_make_sample_contigs(vdj_nt, bad_sparse),
                allele_overrides=overrides,
                vdj_species="human",
                constant_species="human",
            )
            assert result["alpha_junction_residue"] == "N"
            assert result["alpha_junction_residue_source"] == "j_inferred"
            assert result["alpha_observed_constant_aa_start"] is None
            assert result["alpha_constant_nt_contig"] is None
            if overrides is None:
                assert result["alpha_allele_called_reason"] == ALLELE_REASON_SPARSE_CONTIG
            else:
                assert result["alpha_allele_called_reason"] == ALLELE_REASON_OVERRIDDEN


class TestMurinizedCellRanger3JunctionShift:
    """Issue #415: murinizing Cell Ranger 3 alpha contigs must not duplicate J->C residue."""

    def test_chimeric_mouse_constant_shifts_cr3_trailing_d(self):
        # Cell Ranger 3 TRAJ37: VDJ_alpha_aa already ends with 'D', contig starts directly with bare HUMAN TRAC
        vdj_core_aa = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLQVKP"
        vdj_cr3_aa = vdj_core_aa + "D"
        vdj_cr3_nt = optimize_codons(vdj_cr3_aa)
        bare_human_trac_nt = optimize_codons(HUMAN_CONSTANT_REGIONS_AA["TRAC"][:20])

        result = {
            "vdj_alpha_aa": vdj_cr3_aa,
            "vdj_alpha_nt": vdj_cr3_nt,
            "alpha_c_gene": "TRAC",
            "alpha_j_gene": "TRAJ37",
        }
        row = pd.Series({"CDR3_alpha": "CAVSDQAGTALIF", "samples": "S1", "alpha_contig_ids": "contig_1"})
        _add_constant_regions(
            result,
            constant_seqs={},
            row=row,
            sample_contigs=_make_sample_contigs(vdj_cr3_nt, bare_human_trac_nt),
            vdj_species="human",
            constant_species="mouse",
        )
        assert result["vdj_alpha_aa"] == vdj_core_aa
        assert result["alpha_junction_residue"] == "D"
        assert result["alpha_junction_residue_source"] == "contig"
        assert result["alpha_constant_aa"] == "D" + MOUSE_CONSTANT_REGIONS_AA["TRAC"]
        # Confirm no 'DD' duplication across the VDJ->C seam
        seam = result["vdj_alpha_aa"][-6:] + result["alpha_constant_aa"][:8]
        assert seam == "TLQVKPD" + MOUSE_CONSTANT_REGIONS_AA["TRAC"][:7]
        assert "DD" not in seam


class TestLeaderSubstitutionAndPolicyFixes:
    """Issues #416 and #420."""

    def test_substitute_aa_only_leader_does_not_duplicate_signal_peptide(self):
        old_leader = "MAGTWLLLLLALGCPALPTG"
        vdj_aa = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        const_aa = "N" + HUMAN_CONSTANT_REGIONS_AA["TRAC"]
        vdj_nt = optimize_codons(vdj_aa)
        const_nt = optimize_codons(const_aa) + "TAATGA"
        full_aa = old_leader + vdj_aa + const_aa
        full_nt = optimize_codons(old_leader) + vdj_nt + const_nt

        df = pd.DataFrame(
            [
                {
                    "CDR3ab": "CAVSDQAGTALIF_CASSIRSSYEQYF",
                    "alpha_v_gene": "TRAV8-4",
                    "alpha_leader_aa": old_leader,
                    "alpha_leader_nt": None,
                    "alpha_leader_source": "custom",
                    "vdj_alpha_aa": vdj_aa,
                    "vdj_alpha_nt": vdj_nt,
                    "alpha_constant_aa": const_aa,
                    "alpha_constant_nt": const_nt,
                    "alpha_constant_nt_optimized": const_nt,
                    "full_alpha_aa": full_aa,
                    "full_alpha_nt": full_nt,
                    "full_alpha_nt_optimized": full_nt,
                }
            ]
        )
        out = apply_leader_policy(df, linker=None, force_alpha="CD28")
        aa_shipped = out["full_alpha_aa"].iloc[0]
        nt_shipped = out["full_alpha_nt"].iloc[0]
        nt_translated, _ = translate_dna(nt_shipped)
        assert nt_translated == aa_shipped
        assert old_leader not in nt_translated
        assert len(nt_translated) == len(aa_shipped)

    def test_rejected_mouse_contig_leader_falls_back_to_curated(self):
        broken_leader = "M" + "E" * 35  # 36 aa, no hydrophobic h-region -> sp_features_ok=False
        vdj_aa = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        const_aa = "N" + MOUSE_CONSTANT_REGIONS_AA["TRAC"]
        leader_nt = optimize_codons(broken_leader, species="mouse")
        vdj_nt = optimize_codons(vdj_aa, species="mouse")
        const_nt = optimize_codons(const_aa, species="mouse") + "TAATGA"

        df = pd.DataFrame(
            [
                {
                    "CDR3ab": "CAVSDQAGTALIF_CASSIRSSYEQYF",
                    "alpha_v_gene": "TRAV12-1",
                    "alpha_leader_aa": broken_leader,
                    "alpha_leader_nt": leader_nt,
                    "alpha_leader_source": "contig",
                    "alpha_sp_features_ok": False,
                    "vdj_alpha_aa": vdj_aa,
                    "vdj_alpha_nt": vdj_nt,
                    "alpha_constant_aa": const_aa,
                    "alpha_constant_nt": const_nt,
                    "alpha_constant_nt_optimized": const_nt,
                    "full_alpha_aa": broken_leader + vdj_aa + const_aa,
                    "full_alpha_nt": leader_nt + vdj_nt + const_nt,
                    "full_alpha_nt_optimized": leader_nt + vdj_nt + const_nt,
                }
            ]
        )
        out = apply_leader_policy(df, linker=None, leader_fallback="germline", species="mouse")
        assert out["alpha_leader_aa"].iloc[0] != broken_leader
        assert out["alpha_leader_source"].iloc[0] == "curated:mCD28"
        assert bool(out["alpha_sp_features_ok"].iloc[0]) is True

    def test_force_germline_leader_respects_explicit_v_allele_not_cd8a_bias(self):
        vdj_b = "DGGITQSPKYLFRKEGQNVTLSCEQNLNHDAMYWYRQDPGQGLRLIYYSQIVNDFQKGDIAEGYSVSREKKESFPLTVTSAQKNPTAFYLCASSIRSSYEQYFGPGTRLTVT"
        vdj_a = "AQSVTQLGSHVSVSEGALVLLRCNYSSSVPPYLFWYVQYPNQGLQLLLKYTSAATLVKGINGFEAEFKKSETSFHLTKPSAHMSDAAEYFCAVSDQAGTALIFGKGTTLSVSS"
        df = pd.DataFrame(
            [
                {
                    "CDR3ab": "CAVSDQAGTALIF_CASSIRSSYEQYF",
                    "CDR3_alpha": "CAVSDQAGTALIF",
                    "CDR3_beta": "CASSIRSSYEQYF",
                    "alpha_v_gene": "TRAV8-4*01",
                    "alpha_j_gene": "TRAJ15",
                    "alpha_c_gene": "TRAC",
                    "beta_v_gene": "TRBV19*01",
                    "beta_j_gene": "TRBJ2-7",
                    "beta_c_gene": "TRBC2",
                    "VDJ_alpha_aa": vdj_a,
                    "VDJ_beta_aa": vdj_b,
                }
            ]
        )
        res = assemble_full_sequences(
            df,
            alpha_leader="CD28",
            beta_leader="CD8A",
            force_beta_leader="germline",
            include_constant=True,
            linker="T2A",
            species="human",
        )
        assert res["beta_germline_allele"].iloc[0] == "TRBV19*01"
        assert res["beta_leader_aa"].iloc[0] == "MSNQVLCCVVLCFLGANTV"
        warnings = validate_sequences(res, strict=True)
        assert all("signal peptide QC=substituted" in w for w in warnings)
