"""Comprehensive calculation, audit-guard, Lean, figure, hygiene, and mirror test suite
for Wave 45 Track 3 (W45-FERMIONSCAT).

Runs cleanly under `pytest -W error -p no:cacheprovider`.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import hygiene as HYG  # noqa: E402
import p1_chiral_5channel_smatrix as P1  # noqa: E402
import p2_species_scale_unitarity as P2  # noqa: E402
import p3_live_w261r2_scoring as P3  # noqa: E402
import verdict as V  # noqa: E402


def test_pinned_read_only_inputs_and_amd01_verified() -> None:
    pins = C.verify_pinned_inputs()
    assert pins["all_pins_ok"] is True
    assert pins["amd01_accepted_ok"] is True


def test_sm48_chiral_anomalies_zero_proton_decay_and_han_willenbrock() -> None:
    doc = C.read_json(C.RESULTS / "sm48_chiral_content.json")
    assert all(doc["gate_flags"].values())
    sm = doc["sm48_chiral"]
    assert sm["N_f_weyl"] == 48
    assert sm["c_W_SM48"] == "73/30"
    assert sm["c_W_fermion_only"] == "6/5"
    assert sm["c_W_fermion_plus_photon"] == "13/10"
    assert sm["anomaly_traces"]["SU2_witten_doublets"] == 12
    assert sm["proton_decay_dim6_audit"]["QQQL_monomials"] == 48
    assert sm["proton_decay_dim6_audit"]["uude_monomials"] == 9
    assert sm["proton_decay_dim6_audit"]["smatrix_dim6_QQQL_projection"] == 0
    assert sm["proton_decay_dim6_audit"]["smatrix_dim6_uude_projection"] == 0

    hw = doc["han_willenbrock_j2"]
    assert hw["exact_ratios_scalar_weyl_vector"] == [1, 3, 12]
    assert hw["T_J2_over_GN_s"]["real_scalar"] == "-1/120"
    assert hw["T_J2_over_GN_s"]["chiral_weyl_fermion"] == "-1/40"
    assert hw["T_J2_over_GN_s"]["massless_vector"] == "-1/10"
    assert all(
        hw["cross_channel_rank1_factorization"][k]
        for k in ("scalar_vector_sq_exact", "scalar_weyl_sq_exact", "vector_weyl_sq_exact")
    )


def test_guard1_exact_vs_residues_and_guard3_pv_50digit() -> None:
    # Direct function check at n=2, z=1/2 (theta=1/4): 3/32 (NOT 3/64) and 1/16
    v_res = float(P1.vs_v_residue_at_n(2, np.array([0.25]))[0])
    vstu_res = float(P1.vs_v_over_stu_residue_at_n(2, np.array([0.25]))[0])
    assert math.isclose(v_res, 3.0 / 32.0, rel_tol=1e-14)
    assert not math.isclose(v_res, 3.0 / 64.0, rel_tol=1e-2)
    assert math.isclose(vstu_res, 1.0 / 16.0, rel_tol=1e-14)

    p1 = C.read_json(C.RESULTS / "p1_chiral_5channel_smatrix.json")
    vp = p1["vs_residues_and_pv_50digit"]
    assert vp["vs_residue_and_pv_50digit_certified"] is True
    assert vp["max_residue_50d_rel_err"] < 1e-12
    assert vp["max_pv_edge_50d_rel_err"] < 1e-10


def test_guard2_tu_factor_eliminated_and_p1_all_spins_unitary() -> None:
    p1 = C.read_json(C.RESULTS / "p1_chiral_5channel_smatrix.json")
    assert all(p1["gate_flags"].values())
    tu = p1["tu_factor_elimination_audit"]
    assert tu["tu_factor_eliminated_clean_ir_certified"] is True
    assert tu["legacy_tu_factor_negative_spin_count"] >= 15
    assert tu["clean_unshifted_min_im_pw_J0_40"] >= 0.0

    for mname in ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid"):
        m = p1["mechanisms"][mname]
        crit = m["p1_criteria_before_p3"]
        for k, v in crit.items():
            if k != "pole_free_continuum":
                assert v is True, f"{mname} failed {k}"
        assert m["unitarity_convention_equivalence_max_rel_err"] < 1e-14
        assert m["regge_fixed_t"]["max_exponent"] < 2.0
        assert all(val > 0.0 for val in m["min_nonlinear_unitarity_ImT_minus_TdagT"].values())
        assert all(val > 0.0 for val in m["min_nonlinear_unitarity_2ImF_minus_FdagF"].values())
        assert m["quadrature_doubling_128_vs_256"]["hh_pp_max_rel_diff"] < 1e-7
        assert m["quadrature_doubling_128_vs_256"]["hpsi_beta3_max_rel_diff"] < 1e-7


def test_p2_species_scale_ceilings_and_1_over_sqrt_nf_law() -> None:
    p2 = C.read_json(C.RESULTS / "p2_species_scale_unitarity.json")
    gf = p2["gate_flags"]
    assert gf["P2.han_willenbrock_j2_symbolic_certified"] is True
    assert gf["P2.multiscale_sweep_5_rungs_completed"] is True
    assert gf["P2.species_ceiling_root_certified"] is True
    assert gf["P2.planck_scale_violation_and_scaling_certified"] is True
    assert gf["P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS"] is True
    assert gf["P2_SPECIES_TIGHT_BELOW_1E17"] is False
    assert gf["P2_SPECIES_OBSTRUCTED_BELOW_SMG"] is False

    ce = p2["exact_species_ceilings_primary"]
    lsp_sm = ce["full_SM48_cW_73_30"]["lambda_sp_GeV"]
    lsp_f = ce["fermions_Nf48_cW_6_5"]["lambda_sp_GeV"]
    assert 1e17 < lsp_sm < lsp_f < 0.5 * float(C.M_P_GEV_Q) < float(C.M_P_GEV_Q)
    assert math.isclose(ce["ratio_SM48_over_Nf48_pure_ann"], math.sqrt(36.0 / 73.0), rel_tol=1e-10)
    assert p2["nf_scaling_law"]["max_rel_deviation_pure_ann_1_over_sqrt_Nf"] < 1e-10
    assert p2["planck_scale_w26_1r2_check"]["fail_closed_confirmed"] is True

    # Independent live verification of root bracketing on P2.coupled_j2_min_unitarity_eig
    root_sm = ce["full_SM48_cW_73_30"]["lambda_sp_over_M_P"]
    below = P2.coupled_j2_min_unitarity_eig(root_sm * (1.0 - 1e-5), 12, 48, 4)
    above = P2.coupled_j2_min_unitarity_eig(root_sm * (1.0 + 1e-5), 12, 48, 4)
    assert below["min_eig_2ImF_minus_FdagF"] > 0.0
    assert above["min_eig_2ImF_minus_FdagF"] < 0.0


def test_p3_direct_taylor_extraction_live_w261r2_and_boundaries() -> None:
    p3 = C.read_json(C.RESULTS / "p3_live_w261r2_scoring.json")
    assert all(p3["gate_flags"].values())
    assert p3["w26_1r2_bounds_sha256"] == P3.EXPECTED_BOUNDS_SHA256

    for mname in ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid"):
        ext = p3["extractions"][mname]
        assert ext["taylor_faithful_extraction"] is True
        assert ext["max_cauchy_rel_err"] < 1e-12
        assert abs(ext["extracted_dimensionless"]["c_hh_strict"]) < 1e-30
        ls = p3["live_w261r2_scores"][mname]
        assert ls["admissible_all_sectors_both_c_hh_modes"] is True
        assert ls["primary_strict_c_hh_0_dimensionless_M"]["status"] == "ADMISSIBLE"
        assert ls["primary_strict_c_hh_0_physical_GeV"]["status"] == "ADMISSIBLE"
        assert ls["primary_matched_R4_c_hh_dimensionless_M"]["status"] == "ADMISSIBLE"
        assert ls["unit_invariance_max_abs_diff_strict"] < 1e-9

    eb = p3["exclusion_boundaries"]
    assert eb["boundary_mapping_verified"] is True
    assert math.isclose(eb["slope_dchpsi_dc4psi_mech_b"], 780.0, rel_tol=1e-8)
    assert math.isclose(eb["slope_dchpsi_dc4psi_mech_c"], 780.0, rel_tol=1e-8)
    assert all(v["ok"] for v in p3["negative_controls"].values())

    # Live gate smoke check: over-large c_hpsi triggers REJECT_COUPLED_SDP only
    ed_b = p3["extractions"]["mech_b_sm48_pole_free"]["extracted_dimensionless"]
    r_bad = P3.score_live_w261r2(ed_b, float(C.LAMBDA_SMG_GEV_Q), overrides={"c_hpsi": 2.5e7})
    assert r_bad["status"] == "REJECT_COUPLED_SDP"
    assert r_bad["excluded_only_by_coupled_sdp"] is True


def test_lean_certificate_and_figures_audit() -> None:
    lean = C.read_json(C.RESULTS / "lean_status.json")
    assert lean["lean_clean"] is True
    assert lean["lean_mutations_killed"] is True
    assert lean["sorry_count"] == 0
    assert lean["warnings_count"] == 0
    assert lean["theorem_count"] >= 30
    assert lean["mutations_killed"] == lean["mutations_total"] >= 20
    assert lean["lean_file_sha256"] == C.sha256_file(LANE / "lean" / "W45FermionScat.lean")

    figs = C.read_json(C.RESULTS / "figures_audit.json")
    assert figs["all_figures_ok"] is True
    assert set(figs["figures"].keys()) == {"fig1", "fig2", "fig3"}
    for info in figs["figures"].values():
        assert info["arial_only"] is True
        assert info["dpi_300_ok"] is True
        assert info["clean_bytes"] is True


def test_hygiene_mirror_and_frozen_verdict_replay() -> None:
    hyg = HYG.run_hygiene(require_mirror=True, write_output=False)
    assert hyg["flags"]["S.baseline_and_quarantine"] is True
    assert hyg["flags"]["S.file_scope"] is True
    assert hyg["flags"]["S.pinned_inputs_and_amd01_verified"] is True
    assert hyg["flags"]["D.frozen_gate_unchanged"] is True
    assert hyg["flags"]["D.hygiene_clean"] is True
    assert hyg["flags"]["D.mirror_identical"] is True

    v_in = C.read_json(C.RESULTS / "verdict_inputs.json")
    v_disk = C.read_json(C.RESULTS / "verdict.json")
    v_live = V.evaluate(v_in)
    assert v_disk == v_live
    assert v_live["verdict"] == "SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE"
    assert v_live["sub_verdict"] == "POLE_FREE_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING"
