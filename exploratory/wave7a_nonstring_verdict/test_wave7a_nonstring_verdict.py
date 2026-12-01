"""Behavioral verification tests for Wave 7A non-string 4D graviton extensions and audit."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

WAVE7A_DIR = Path(__file__).resolve().parent
if str(WAVE7A_DIR) not in sys.path:
    sys.path.insert(0, str(WAVE7A_DIR))

import wave7a_nonstring_verdict_lab as lab  # noqa: E402


def _load_or_run_results() -> dict:
    res_path = lab.get_out_dir() / "results_wave7a_nonstring_verdict.json"
    if res_path.exists():
        return json.loads(res_path.read_text(encoding="utf-8"))
    return lab.run_all()


def test_lean4_wave7a_theorems_compile_cleanly_and_match_artifact() -> None:
    out = lab.verify_lean_theorems()
    for copy_key in ("repo", "artifact"):
        assert out[copy_key]["exit_code"] == 0
        assert out[copy_key]["theorems_verified"] == 6
        assert out[copy_key]["warnings"] == 0
        assert out[copy_key]["sorry_count"] == 0


def test_moonshot2_readonly_audit_and_arial_fonts() -> None:
    audit = lab.verify_moonshot2_read_only()
    assert audit["all_4_jsons_zero_nan"] is True
    assert all("CHR_lam05" in p for p in audit["rejected_model_inf_paths"])
    assert audit["unitA1"]["W_tr5_err"] < 1e-30
    assert audit["prongA"]["FullDegen_AllowN1_VS_minus_EH_in_max"] < 1e-4
    assert audit["prongA"]["SpinCap_NoN1_VS_minus_EH_dual_LB"] > 0.5
    assert audit["prongB1"]["zero_physical_sheet_poles"] is True
    assert audit["prongB1"]["VS_plus_5.0_H3_pass_count"] >= 5
    assert audit["prongB1"]["Coon_q085_pass_count"] == 0
    assert audit["prongB1"]["Curved_n085_pass_count"] == 0
    assert audit["prongB2"]["bosonic_rank1_err"] < 1e-70
    assert audit["prongB2"]["survivor_models_pass"] == 8
    assert audit["prongB2"]["obstructed_models_fail"] == 2
    assert len(audit["pdf_fonts"]) == 4
    assert all(pdf["arial_only"] for pdf in audit["pdf_fonts"])
    assert audit["protected_paths_diff_empty"] is True


def test_coupled_2x2_gram_extension_n12_and_rank1_locks() -> None:
    data = _load_or_run_results()
    lab.assert_all_finite_and_clean(data)

    g12 = data["coupled_2x2_gram_n12"]
    assert g12["n_max"] == 12
    assert g12["dps"] == 110
    levels = g12["levels"]
    assert len(levels) == 11  # n = 2..12

    for row in levels:
        assert row["leading_regge_abs_lmin_rel"] < 1e-100
        assert row["subleading_min_lmin_rel"] > 0.80
        for df_name in ("S_2_4", "H_3_m2"):
            assert row["windows"][df_name]["leading_regge_abs_dv"] < 1e-100

    # Verify J>=2 coupled 2x2 tightens subleading lower/upper bounds vs uncoupled J>=2
    fin = g12["final_n12_windows"]
    s24_uj2 = fin["S_2_4"]["uncoupled_Jge2"]
    s24_cj2 = fin["S_2_4"]["coupled_2x2_Jge2"]
    assert s24_cj2[0] > s24_uj2[0] and s24_cj2[1] < s24_uj2[1]
    assert abs(fin["S_2_4"]["joint_allJ_2x2"][0] - (-3.2621951219512195)) < 1e-9
    assert abs(fin["S_2_4"]["joint_allJ_2x2"][1] - 2.5454545454545454) < 1e-9
    assert abs(fin["H_3_m2"]["joint_allJ_2x2"][0] - (-10.0)) < 1e-9
    assert abs(fin["H_3_m2"]["joint_allJ_2x2"][1] - 11.187509162879344) < 1e-9

    ctrls = g12["rank1_negative_controls"]
    assert ctrls["VS_plus_nonzero_a3_0.01"]["pass_full_2x2_psd"] is False
    assert ctrls["VS_plus_nonzero_a3_0.01"]["first_fail_n"] == 1
    assert ctrls["VS_plus_gS24_a3_0"]["pass_full_2x2_psd"] is False
    assert ctrls["VS_plus_gS24_a3_0"]["first_fail_n"] == 2


def test_helicity_split_n28_and_level3_cauchy_controls() -> None:
    data = _load_or_run_results()
    hel = data["helicity_split_n28"]
    assert hel["n_max_extended"] == 28
    assert hel["J_max_extended"] == 60
    assert abs(hel["het_massive_gS24_max_abs_cg_n28"] - hel["het_massive_gS24_max_abs_cg_n20"]) < 1e-12
    for mname, mv in hel["models_comparison"].items():
        if "OBSTRUCTED" in mname:
            assert mv["pass_n20"] is False and mv["pass_n28"] is False
        else:
            assert mv["pass_n20"] is True and mv["pass_n28"] is True

    l3 = data["level3_cauchy_bootstrap"]["runs"]
    for key in ("SpinCap_NoN1_nExact3", "FullDegen_NoN1_nExact3"):
        r = l3[key]
        assert [3, 1] in r["dp_pairs"] and [3, 2] in r["dp_pairs"] and [3, 3] in r["dp_pairs"]
        fams = r["families"]
        assert fams["S_2_4"]["in_max_rel"] < 5e-4
        assert fams["H_3_m2"]["in_max_rel"] < 1e-4
        assert fams["S_2_4"]["in_dp_level3_rel"] < 5e-4
        assert fams["H_3_m2"]["in_dp_level3_rel"] < 1e-4
        assert fams["NEG_DoublePole_n2"]["exact_dual_Linf_LB"] > 0.3
        assert fams["NEG_Spin2_n2_viol"]["exact_dual_Linf_LB"] > 5e-4
        assert fams["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.5

    r_allow = l3["SpinCap_AllowN1_nExact3"]
    assert [3, 1] in r_allow["dp_pairs"] and [3, 2] in r_allow["dp_pairs"]
    assert r_allow["families"]["S_2_4"]["in_bnd_rel"] < 5e-4
    assert r_allow["families"]["H_3_m2"]["in_bnd_rel"] < 5e-4
    assert r_allow["families"]["S_2_4"]["in_max_rel"] < 2.5e-3
    assert r_allow["families"]["H_3_m2"]["in_max_rel"] < 1.0e-3
    assert r_allow["families"]["NEG_DoublePole_n2"]["exact_dual_Linf_LB"] > 0.3
    assert r_allow["families"]["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.02
