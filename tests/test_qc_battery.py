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

"""Tests for the native independent QC battery (#279)."""

from __future__ import annotations

import pandas as pd

from tcrsift.qc_battery import (
    EXPECTED_T2A,
    check_assembly,
    check_cdr3_ref,
    check_contigs,
    check_germline,
    check_source,
    check_synth,
    contig_cdr3_map,
    qc_summary_markdown,
    run_qc_battery,
)

# Independent codon table (same as the module) to back-translate test AA into NT
# so the round-trip check passes for a hand-built construct.
_B = "TCAG"
_COD = [a + b + c for a in _B for b in _B for c in _B]
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_AA2COD = {}
for cod, aa in zip(_COD, _AA):
    _AA2COD.setdefault(aa, cod)


def _bt(aa: str) -> str:
    """Back-translate AA → NT (one codon per residue)."""
    return "".join(_AA2COD[a] for a in aa)


def _good_row():
    """A single, internally-consistent β-T2A-α construct that passes A–E."""
    a_lead, a_vdj, a_const = "MALPV", "CAVRDF", "IQNP"
    b_lead, b_vdj, b_const = "MGTRL", "CASSLF", "EDLN"
    full_a = a_lead + a_vdj + a_const
    full_b = b_lead + b_vdj + b_const
    sc = full_b + EXPECTED_T2A + full_a
    return {
        "CDR3ab": "CASSLF_CAVRDF",
        "selected_clone": "clone1",
        "cell_count": 10.0,
        # leaders / VDJ / constants — AA + matching NT
        "alpha_leader_aa": a_lead, "alpha_leader_nt": _bt(a_lead),
        "beta_leader_aa": b_lead, "beta_leader_nt": _bt(b_lead),
        "VDJ_alpha_aa": a_vdj, "VDJ_alpha_nt": _bt(a_vdj),
        "VDJ_beta_aa": b_vdj, "VDJ_beta_nt": _bt(b_vdj),
        "alpha_constant_aa": a_const, "beta_constant_aa": b_const,
        "full_alpha_aa": full_a, "full_alpha_nt": _bt(full_a),
        "full_beta_aa": full_b, "full_beta_nt": _bt(full_b),
        "single_chain_aa": sc, "single_chain_nt": _bt(sc),
        # CDR3 + gene names
        "CDR3_alpha": a_vdj, "CDR3_beta": b_vdj,
        "alpha_v_gene": "TRAV1-2", "alpha_j_gene": "TRAJ33", "alpha_c_gene": "TRAC",
        "beta_v_gene": "TRBV20-1", "beta_j_gene": "TRBJ2-1", "beta_c_gene": "TRBC2",
        "alpha_junction_residue": "C", "beta_junction_residue": "C",
        # synthesis flags
        "construct_contig_verified": True,
        "synth_duplicate_construct": False,
        "synth_alpha_beta_swap": False,
        "alpha_contig_ids": "a1", "beta_contig_ids": "b1",
    }


def _good_df():
    return pd.DataFrame([_good_row()])


def test_all_checks_pass_on_consistent_construct():
    d = _good_df()
    cmap = {"a1": "CAVRDF", "b1": "CASSLF"}
    ct = d[["CDR3ab", "alpha_v_gene", "alpha_j_gene", "beta_v_gene",
            "beta_j_gene", "CDR3_alpha", "CDR3_beta", "cell_count"]]
    results = run_qc_battery(d, clonotypes=ct, contig_map=cmap)
    # A–E PASS; F (germline) SKIPs here — the synthetic frame has no germline
    # comparison columns. SKIP does not fail the battery.
    assert [r.status for r in results] == ["PASS"] * 5 + ["SKIP"]


def test_assembly_fails_on_recomposition_break():
    d = _good_df()
    d.loc[0, "full_alpha_aa"] = "MWRONGSEQ"  # no longer leader+vdj+const
    assert check_assembly(d).status == "FAIL"


def test_assembly_fails_on_wrong_linker():
    d = _good_df()
    row = d.loc[0]
    sc = row["full_beta_aa"] + "GGSGGSGG" + row["full_alpha_aa"]  # valid AA, wrong linker
    d.loc[0, "single_chain_aa"] = sc
    d.loc[0, "single_chain_nt"] = _bt(sc)
    assert check_assembly(d).status == "FAIL"


def test_cdr3_traj35_c_ending_allowed():
    d = _good_df()
    # CDR3 ending in C with a TRAJ35 call is non-canonical-but-correct.
    d.loc[0, "CDR3_alpha"] = "CAVRDC"
    d.loc[0, "VDJ_alpha_aa"] = "MALPVCAVRDCIQNP"
    d.loc[0, "alpha_j_gene"] = "TRAJ35"
    res = check_cdr3_ref(d)
    assert res.status == "PASS"
    assert "non-canonical" in res.detail


def test_cdr3_c_ending_without_traj35_fails():
    d = _good_df()
    d.loc[0, "CDR3_alpha"] = "CAVRDC"
    d.loc[0, "VDJ_alpha_aa"] = "MALPVCAVRDCIQNP"
    d.loc[0, "alpha_j_gene"] = "TRAJ33"  # canonical J, C-ending is wrong
    assert check_cdr3_ref(d).status == "FAIL"


def test_cdr3_invalid_gene_name_fails():
    d = _good_df()
    d.loc[0, "beta_v_gene"] = "IGHV1"  # not a TRBV
    assert check_cdr3_ref(d).status == "FAIL"


def test_source_skip_without_clonotypes():
    assert check_source(_good_df(), None).status == "SKIP"


def test_source_fails_on_gene_mismatch():
    d = _good_df()
    ct = d[["CDR3ab", "beta_v_gene", "cell_count"]].copy()
    ct.loc[0, "beta_v_gene"] = "TRBV9"  # disagrees with the selected row
    assert check_source(d, ct).status == "FAIL"


def test_source_dual_alpha_secondary_not_keyed_is_ok():
    d = _good_df()
    ct = d[["CDR3ab", "beta_v_gene", "cell_count"]].copy()
    # Mark the row as a dual-alpha secondary whose parent selected_clone is in ct
    d["selected_clone"] = d["CDR3ab"]
    d["dual_alpha_variant"] = "alpha2"
    d.loc[0, "CDR3ab"] = "CALALT_CASSLG"
    res = check_source(d, ct)
    assert res.status == "PASS"
    assert "dual-alpha secondaries" in res.detail


def test_synth_fails_on_duplicate_single_chain():
    d = pd.concat([_good_df(), _good_df()], ignore_index=True)  # identical SC
    assert check_synth(d).status == "FAIL"


def test_synth_unpaired_nan_single_chain_not_a_duplicate():
    # #check-synth-dupsc: a clone missing a chain has single_chain_aa = NA. Those
    # must NOT be counted as duplicate single-chains (nunique() drops NA, so the
    # naive n - nunique() would flag every unpaired clone). Two distinct paired
    # constructs + one NaN → no dup, PASS.
    a = _good_row()
    a["single_chain_aa"] = "MAAA" + "G" * 20
    b = _good_row()
    b["single_chain_aa"] = "MBBB" + "G" * 20
    c = _good_row()
    c["single_chain_aa"] = pd.NA  # unpaired clone
    d = pd.DataFrame([a, b, c])
    res = check_synth(d)
    assert "dup_single_chain=0" in res.detail
    assert res.status == "PASS"


def test_synth_no_crash_without_synth_columns():
    # #283: a frame lacking the synth_* columns must not crash check D.
    d = _good_df().drop(columns=["synth_duplicate_construct", "synth_alpha_beta_swap"])
    res = check_synth(d)
    assert res.status == "PASS"  # construct_contig_verified present; no dups
    assert "dup=0 swap=0" in res.detail


def test_synth_no_crash_without_contig_verified_column():
    d = _good_df().drop(columns=["construct_contig_verified"])
    res = check_synth(d)  # absent gate → fail closed, but no crash
    assert res.status == "FAIL"
    # honest message: "not recorded", not a misleading "0/n" (verified-false)
    assert "contig_verified not recorded" in res.detail
    assert "0/" not in res.detail


def test_synth_counts_dual_alpha_and_secondary_separately():
    # #283: one clone → 4 rows (2 dual-α × primary/secondary-SP). The detail must
    # report 1 dual-α and 2 secondary-SP, not lump 3 under "dual-alpha".
    rows = []
    for cdr, lv, dav in [
        ("a1_b", "primary", None),
        ("a2_b", "primary", "cloneX"),
        ("a1_b", "secondary:germline", None),
        ("a2_b", "secondary:germline", "cloneX"),
    ]:
        r = _good_row()
        r["selected_clone"] = "cloneX"
        r["CDR3ab"] = cdr + lv  # keep single_chain distinct per row
        r["single_chain_aa"] = _good_row()["single_chain_aa"] + cdr + lv
        r["leader_variant"] = lv
        r["dual_alpha_variant"] = dav
        rows.append(r)
    d = pd.DataFrame(rows)
    res = check_synth(d)
    # Clean partition: 2 primary + 2 secondary = 4 constructs; 1 dual-α clone.
    assert "1 clones->4 constructs" in res.detail
    assert "2 primary + 2 secondary-SP" in res.detail
    assert "1 dual-α" in res.detail


def test_germline_skip_without_columns():
    # No germline-comparable columns → SKIP, not crash.
    assert check_germline(_good_df()).status == "SKIP"


def test_germline_surfaces_constant_and_leader():
    # F folds leader + constant divergence into one informational PASS line.
    d = pd.DataFrame([
        {"alpha_c_gene": "TRAC", "alpha_allele_divergence_positions": "3:N->K"},
        {"alpha_c_gene": "TRAC", "alpha_allele_divergence_positions": "3:N->K"},
        {"beta_v_gene": "TRBV20-1", "beta_leader_aa": "MX", "beta_germline_leader_aa": "MY",
         "beta_leader_vs_germline": "H18R", "beta_germline_identity": 0.95,
         "beta_germline_allele": "TRBV20-1*01", "beta_leader_source": "contig"},
    ])
    res = check_germline(d)
    assert res.status == "PASS"
    assert "constant:" in res.detail and "leader:" in res.detail
    assert "canonical" in res.detail  # constant shipped canonical


def test_battery_includes_check_f():
    d = _good_df()
    results = run_qc_battery(d)
    names = [r.name for r in results]
    assert any(n.startswith("F.") for n in names)
    assert len(results) == 6  # A–F


def test_contigs_skip_without_map():
    assert check_contigs(_good_df(), None).status == "SKIP"
    assert check_contigs(_good_df(), {}).status == "SKIP"


def test_contigs_fails_on_orphan_id():
    d = _good_df()
    assert check_contigs(d, {"b1": "CASSLF"}).status == "FAIL"  # a1 missing


def test_contigs_fails_on_cdr3_not_in_any_contig():
    d = _good_df()
    cmap = {"a1": "TOTALLYDIFFERENT", "b1": "CASSLF"}
    assert check_contigs(d, cmap).status == "FAIL"


def test_summary_markdown_all_pass():
    d = _good_df()
    cmap = {"a1": "CAVRDF", "b1": "CASSLF"}
    ct = d[["CDR3ab", "alpha_v_gene", "alpha_j_gene", "beta_v_gene",
            "beta_j_gene", "CDR3_alpha", "CDR3_beta", "cell_count"]]
    results = run_qc_battery(d, clonotypes=ct, contig_map=cmap)
    md, ok = qc_summary_markdown({"B1-2": results}, deliverable="deliv")
    assert ok
    assert "ALL PASS" in md
    assert "B1-2" in md
    assert "TRAJ35" in md  # edge-case note present


def test_summary_markdown_skip_does_not_fail():
    d = _good_df()
    results = run_qc_battery(d)  # no clonotypes, no contigs -> C & E SKIP
    md, ok = qc_summary_markdown({"B1-2": results})
    assert ok  # SKIP must not flip overall to FAIL
    assert "SKIP" in md


def test_contig_cdr3_map_reads_annotations(tmp_path):
    d = tmp_path / "per_sample_outs" / "S1" / "vdj_t"
    d.mkdir(parents=True)
    pd.DataFrame({"contig_id": ["c1", "c2"], "cdr3": ["CASSF", "CAVRF"],
                  "extra": [1, 2]}).to_csv(
        d / "filtered_contig_annotations.csv", index=False)
    m = contig_cdr3_map(cellranger_dir=str(tmp_path / "per_sample_outs"))
    assert m == {"c1": "CASSF", "c2": "CAVRF"}


def test_contig_cdr3_map_empty_without_dir():
    assert contig_cdr3_map() == {}


def test_infer_row_vdj_species_does_not_misclassify_human_trac_tail():
    """Human TRAC ends in LLMTLRLWSS too; human rows must use NONCANON_J_END_HUMAN."""
    from tcrsift.assemble import (
        HUMAN_TRAC_AA,
        HUMAN_TRBC1_AA,
        MOUSE_TRAC_AA,
        MOUSE_TRBC1_AA,
    )
    from tcrsift.qc_battery import infer_row_vdj_species

    # 1. Assembled human construct with canonical human TRAC/TRBC1 must infer "human",
    #    and mouse-only non-canonical J endings (TRAJ7 -> L, TRBJ2-6 -> Y) must FAIL.
    d_human = _good_df()
    d_human.loc[0, "full_alpha_aa"] = "MALPVCAVRDL" + HUMAN_TRAC_AA
    d_human.loc[0, "full_beta_aa"] = "MGTRLCASSLF" + HUMAN_TRBC1_AA
    d_human.loc[0, "CDR3_alpha"] = "CAVRDL"
    d_human.loc[0, "VDJ_alpha_aa"] = "MALPVCAVRDL"
    d_human.loc[0, "alpha_j_gene"] = "TRAJ7"
    assert infer_row_vdj_species(d_human.iloc[0]) == "human"
    assert check_cdr3_ref(d_human).status == "FAIL"

    # 2. Chimeric human VDJ + mouse constant still has human J genes -> "human".
    d_chimeric = d_human.copy()
    d_chimeric.loc[0, "full_alpha_aa"] = "MALPVCAVRDL" + MOUSE_TRAC_AA
    d_chimeric.loc[0, "full_beta_aa"] = "MGTRLCASSLF" + MOUSE_TRBC1_AA
    d_chimeric.loc[0, "alpha_constant_source"] = "chimeric:mouse:TRAC [canonical]"
    d_chimeric.loc[0, "beta_constant_source"] = "chimeric:mouse:TRBC1 [canonical]"
    assert infer_row_vdj_species(d_chimeric.iloc[0]) == "human"
    assert check_cdr3_ref(d_chimeric).status == "FAIL"

    # 3. Uppercased mouse row with mouse TRAC/TRBC1 -> "mouse" -> TRAJ7 ending in L PASSes.
    d_mouse = _good_df()
    d_mouse.loc[0, "full_alpha_aa"] = "MALPVCAVRDL" + MOUSE_TRAC_AA
    d_mouse.loc[0, "full_beta_aa"] = "MGTRLCASSLF" + MOUSE_TRBC1_AA
    d_mouse.loc[0, "CDR3_alpha"] = "CAVRDL"
    d_mouse.loc[0, "VDJ_alpha_aa"] = "MALPVCAVRDL"
    d_mouse.loc[0, "alpha_j_gene"] = "TRAJ7"
    assert infer_row_vdj_species(d_mouse.iloc[0]) == "mouse"
    assert check_cdr3_ref(d_mouse).status == "PASS"


def test_assembly_accepts_cellranger_1nt_splice_overhang_on_raw_vdj_nt():
    """CellRanger v7+ raw VDJ_*_nt carries a 1-nt J->C splice donor overhang (3N+1)."""
    d = _good_df()
    d.loc[0, "vdj_alpha_nt"] = d.loc[0, "VDJ_alpha_nt"]
    d.loc[0, "vdj_alpha_aa"] = d.loc[0, "VDJ_alpha_aa"]
    d.loc[0, "vdj_beta_nt"] = d.loc[0, "VDJ_beta_nt"]
    d.loc[0, "vdj_beta_aa"] = d.loc[0, "VDJ_beta_aa"]
    d.loc[0, "VDJ_alpha_nt"] = d.loc[0, "VDJ_alpha_nt"] + "G"
    d.loc[0, "VDJ_beta_nt"] = d.loc[0, "VDJ_beta_nt"] + "A"
    assert check_assembly(d).status == "PASS"

    # A 2-nt frameshift on VDJ_*_nt or 1-nt overhang on assembled vdj_*_nt must still FAIL.
    d_bad_raw = d.copy()
    d_bad_raw.loc[0, "VDJ_beta_nt"] = d_bad_raw.loc[0, "VDJ_beta_nt"] + "G"
    assert check_assembly(d_bad_raw).status == "FAIL"

    d_bad_asm = d.copy()
    d_bad_asm.loc[0, "vdj_beta_nt"] = d_bad_asm.loc[0, "vdj_beta_nt"] + "A"
    assert check_assembly(d_bad_asm).status == "FAIL"
