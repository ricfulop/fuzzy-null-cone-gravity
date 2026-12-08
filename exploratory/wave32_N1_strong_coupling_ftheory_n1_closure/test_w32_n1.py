"""End-to-end verification and regression test suite for Wave 32 Track W32-N1."""

from __future__ import annotations

from pathlib import Path

import pytest

import reproduce
from verdict import (
    VERDICT_OBSTRUCTION,
    contains_banned_token,
    load_strict_json,
)

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def test_task0_frozen_files_immutable() -> None:
    audit = reproduce.check_task0_immutability()
    assert audit["git_diff_bytes"] == 0
    assert audit["all_4_hashes_match"] is True
    assert len(audit["files"]) == 4


def test_quarantine_commits_all_exit_1() -> None:
    gate = load_strict_json(ROOT / "design_gate.json")
    rcs = reproduce.check_quarantine_commits(gate)
    assert len(rcs) == 3
    assert all(rc == 1 for rc in rcs.values())


def test_banned_token_scan_clean() -> None:
    scan = reproduce.scan_banned_tokens(ROOT)
    assert scan["clean"] is True
    assert scan["hits"] == []
    assert scan["files_scanned"] >= 10
    # Sanity-check detector works on synthetic banned string
    assert contains_banned_token("".join((chr(111), chr(114), chr(120)))) is True


def test_pillar1_exact_invariants_and_z3_unsat() -> None:
    p1 = load_strict_json(RESULTS / "pillar1_cy4_nhc_sm.json")
    assert p1["mpmath_dps"] >= 100
    assert p1["wang20_asymptotic_nhc_divisor_fraction_exact"] == "1/3"
    by_id = {m["id"]: m for m in p1["cy4_catalog"]}

    w20 = by_id["WANG20_max_h11"]
    assert w20["chi_Y4"] == 1820448
    assert w20["q_o_quot"] == 75852.0
    assert w20["rank_nhc"] == 121328
    assert w20["dim_nhc_gauge_bosons"] == 1402032
    assert w20["nhc_factor_count"] == 60505
    assert w20["shioda_tate_wazir_verified"] is True
    assert w20["has_rigid_E6_or_E7_or_SU3"] is False

    lt22 = by_id["LT22_E6_dP4"]
    assert lt22["h31_Y4"] == 329
    assert lt22["tc_margins"]["alpha_1_3"]["clears_tc_after_sm"] is False
    assert lt22["tc_margins"]["alpha_1_3"]["margin_after_sm_quot"] == pytest.approx(-125.0 / 3.0)

    li26 = by_id["Li26_E7_dP6"]
    assert li26["h31_Y4"] == 175
    assert li26["tc_margins"]["alpha_1_3"]["clears_tc_after_sm"] is False
    assert li26["tc_margins"]["alpha_1_3"]["margin_after_sm_quot"] == pytest.approx(-136.0 / 3.0)

    z3_emb = p1["global_embedding_audit"]["z3_exact_global_embedding_audit"]
    assert z3_emb["LT22_E6_dP4"]["zero_hidden_nhc_and_h11B3_le_63_and_h31_ge_100"] == "UNSAT"
    assert z3_emb["Li26_E7_dP6"]["zero_hidden_nhc_and_h11B3_le_63_and_h31_ge_100"] == "UNSAT"
    assert p1["nhc_dark_glueball_and_dneff_audit"]["wang20_full_nhc_g_hid_gluons"] == 2 * 1402032
    assert p1["nhc_dark_glueball_and_dneff_audit"]["wang20_democratic_unconfined_delta_neff_mssm"] > 27000.0


def test_pillar2_yukawa_exotic_and_proton_invariants() -> None:
    p2 = load_strict_json(RESULTS / "pillar2_yukawa_dts_proton.json")
    lt22 = p2["lt22_e6_dp4_yukawa_audit"]
    assert lt22["C27_identically_trivial"] is True
    assert lt22["K_Sigma_squared"] == 5
    assert lt22["tree_level_top_yukawa_rank"] == 0
    assert lt22["general_E6_78_bulk_higgs_exists"] is False

    li26 = p2["li26_e7_dp6_yukawa_exotic_audit"]
    assert li26["total_bulk_vector_like_exotic_pairs"] == 195
    assert li26["color_triplet_higgs_pairs"] == 61
    assert li26["excess_higgs_doublet_pairs_beyond_1"] == 64

    prot = p2["proton_stability_audit"]
    assert prot["superk_90cl_tau_p_to_e_pi0_years"] == 2.4e34
    assert prot["e1a_model_rate_classification_for_n1"].startswith("INCOMPLETE")
    mx_24 = prot["su5_benchmark_thresholds"]["alpha_gut_inv_24"]["yoo22_canonical_su5_M_X_min_GeV_central"]
    assert 4.0e15 < mx_24 < 4.2e15


def test_pillar3_species_scale_stretched_cone_and_cmp() -> None:
    p3 = load_strict_json(RESULTS / "pillar3_kahler_species_cone.json")
    cmp_d = p3["cmp_floor"]
    assert cmp_d["kklt_m32_min_GeV"] == pytest.approx(413.075247147, rel=1e-9)
    assert cmp_d["lvs_ads_log10_Nvac_req"] == pytest.approx(91.0507824, rel=1e-6)
    assert cmp_d["lvs_tbrane_ds_log10_Nvac_req"] == pytest.approx(92.2423858, rel=1e-6)

    sp_w20 = p3["species_scale_audit"]["per_model_species_scale"][0]
    assert sp_w20["id"] == "WANG20_max_h11"
    assert sp_w20["N_sp_geom"] == 424476
    assert sp_w20["N_sp_bosonic_full"] == 3168208
    assert sp_w20["violates_MGUT_geom"] is True
    assert sp_w20["violates_MX_proton_geom"] is True
    assert sp_w20["violates_MX_proton_bosonic"] is True


def test_pillar4_uplift_and_wave25_link1_pins() -> None:
    p4 = load_strict_json(RESULTS / "pillar4_uplift_and_link1.json")
    tb = p4["uplift_audit"]["t_brane_lvs_junghans_2609_35985"]
    assert tb["optimal_alpha_exact"] == "20/19"
    assert tb["eq44_warping_coeff_exact"] == "190/9"
    assert tb["volume_modulus_mass_sq_suppression_exact"] == "11/171"
    assert tb["max_Q3_cov_at_E8_chi200"] == pytest.approx(271.6136574, rel=1e-6)
    assert tb["per_model_warping_lambda_W"][0]["warping_controlled_lambda_W_lt_1_chi960"] is False

    hlss = p4["uplift_audit"]["hlss_2512_17995_non_isd_fterm"]
    assert hlss["wang20_kklt_breaks_W0_le_1_under_cmp"] is True
    assert hlss["wang20_kklt_W0_min_for_cmp_at_gs1"] > 7.0e6

    w25 = p4["wave25_link1_calibration"]
    assert w25["all_6_wave25_pins_verified"] is True
    assert w25["w26_1_dependency_used"] is False
    assert w25["w26_1r_status"] == "W26-1R_UNAUDITED_CANDIDATE"
    assert w25["fabricated_proxy_spectrum_used"] is False
    assert w25["link1_full_pass_granted"] is False


def test_v1a_independent_crosscheck_zero_local_imports() -> None:
    v1a = load_strict_json(RESULTS / "v1a_independent_crosscheck.json")
    assert v1a["ast_import_audit"]["zero_local_imports_verified"] is True
    assert v1a["all_passed"] is True
    assert v1a["total_checks"] >= 30
    assert v1a["max_rel_err"] <= 1e-9


def test_v1b_lean4_pure_init_and_live_mutations() -> None:
    v1b = load_strict_json(RESULTS / "v1b_lean_status.json")
    assert v1b["pure_init_zero_imports"] is True
    assert v1b["exit_code"] == 0
    assert v1b["zero_warnings"] is True
    assert v1b["theorem_count_audited"] == 16
    assert v1b["forbidden_axioms_found"] == []
    assert v1b["adversarial_mutations_rejected"] == 10
    assert v1b["all_mutations_rejected"] is True


def test_figures_arial_only_and_exist() -> None:
    fa = load_strict_json(RESULTS / "figures_audit.json")
    assert fa["all_arial_only"] is True
    assert len(fa["figures"]) >= 2
    for item in fa["figures"]:
        assert (ROOT / item["png"]).is_file()
        assert (ROOT / item["pdf"]).is_file()


def test_reproduce_check_deterministic_replay() -> None:
    res = reproduce.run_check()
    assert res["check_passed"] is True
    assert res["verdict"] == VERDICT_OBSTRUCTION
    handoff = load_strict_json(ROOT / "wave32_n1_handoff.json")
    ve = handoff["verdict_evaluation"]
    assert ve["verdict"] == VERDICT_OBSTRUCTION
    assert ve["link1_full_pass_granted"] is False
    assert ve["link3_full_pass_claimed"] is False
    assert ve["link4_day0_pass_claimed"] is False
    assert ve["gate_5_credit"] == "OPEN"
