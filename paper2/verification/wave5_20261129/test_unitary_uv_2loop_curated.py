#!/usr/bin/env python3
"""Local CPU Pytest Suite for Wave 5 Track 2 Curated:
Unitary UV Completion Bakeoff (U1, U2, U3) & 2-Loop Goroff-Sagnotti I_3 = C^3 Audit
(Post-Red-Team Curated Remediation of all 7 REAL_ISSUE + 5 MINOR Findings).

Guarantees:
  - Runs 100% locally on CPU with ZERO Modal or GPU launches or imports.
  - Full-AST (`ast.walk(tree)`) verification that `modal` is strictly gated behind `--modal`
    inside `run_modal_extended_sweep`, with module-scope worker, `serialized=True`,
    dynamic runtime `python_version`, and explicit `MODAL_PROFILE`.
  - Transparent Clarabel-specific live test marked `@pytest.mark.skipif(not lab.HAS_CVXPY, ...)`,
    passing 100% (0 skipped) under `uv run --isolated --no-project --with cvxpy --with clarabel
    --with sympy --with mpmath --with scipy --with pytest pytest -v` and transparently reporting
    `SKIPPED` (never silently hiding a fallback!) under bare system Python without `cvxpy`.
  - Verifies origin/main read-only provenance (`99f2ea6372c94074679ebbad6c190b5ede36b7d3`),
    all 12 Red-Team fixes (`RI-1`..`RI-7`, `M-1`..`M-5`) mapped to `"FIXED"`, `"overall_pass": true`,
    Parts 2A-2E, and all 8 non-circular adversarial tamper probes failing decisively.
"""
from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

TRACK2_CURATED_DIR = Path(__file__).resolve().parent
if str(TRACK2_CURATED_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK2_CURATED_DIR))

import unitary_uv_2loop_curated_lab as lab


@pytest.fixture(scope="module")
def persisted_results() -> dict:
    path = TRACK2_CURATED_DIR / "results_unitary_uv_2loop_curated.json"
    assert path.is_file(), f"Missing persisted curated results JSON: {path}"
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def live_smoke_results() -> dict:
    """Run the full curated lab live in local CPU smoke mode (zero Modal, no disk overwrite)."""
    assert "modal" not in sys.modules
    res = lab.run_all(out_path=None, n_max=10, dps=80, use_modal=False)
    assert "modal" not in sys.modules
    return res


# =============================================================================
# 0. Provenance, Local CPU, 12-Item Red-Team Ledger & Full-AST Modal Gating
# =============================================================================
def test_origin_main_sha_strict_regulator_separation_and_12_fixes_ledger(
    persisted_results: dict,
) -> None:
    prov = lab.verify_origin_main_readonly()
    assert prov["wave4_ref_found"] is True
    assert prov["ref_snapshots_complete"] is True
    forbidden_prefix = "/" + "Users" + "/"
    for py_file in sorted(TRACK2_CURATED_DIR.glob("*.py")):
        assert forbidden_prefix not in py_file.read_text(encoding="utf-8"), (
            f"Hardcoded user path found in {py_file.name}"
        )

    assert persisted_results["overall_pass"] is True
    assert persisted_results["meta"]["provenance"]["origin_main_sha"] == lab.EXPECTED_ORIGIN_MAIN_COMMIT
    assert persisted_results["meta"]["compute_backend"] == "local_cpu_only"
    assert persisted_results["meta"]["modal_launched"] is False
    assert persisted_results["meta"]["cvxpy_clarabel_used"] is True
    assert persisted_results["meta"]["total_wall_seconds"] > 0.0

    sep = persisted_results["meta"]["regulator_separation"]
    assert "S_FSG" in sep
    assert "4 M_PV^2" in sep
    assert "FALSIFIED" in sep
    assert "DOMAIN_LIMITED" in sep

    ledger = persisted_results["redteam_fixes"]
    expected_ids = [f"RI-{i}" for i in range(1, 8)] + [f"M-{i}" for i in range(1, 6)]
    assert sorted(ledger.keys()) == sorted(expected_ids)
    for fid in expected_ids:
        assert ledger[fid]["status"] == "FIXED", f"Red-Team fix {fid} is not FIXED: {ledger[fid]}"
        assert isinstance(ledger[fid]["proof"], dict) and len(ledger[fid]["proof"]) > 0


def test_modal_strictly_gated_full_ast_walk_and_runtime() -> None:
    """RI-7: Walk the ENTIRE AST via `ast.walk(tree)` to guarantee `modal` is NEVER imported
    anywhere except inside `run_modal_extended_sweep`, worker is at module scope,
    `serialized=True` is passed, `python_version` is dynamic (not hardcoded 3.11),
    and `MODAL_PROFILE` is configured."""
    src_path = TRACK2_CURATED_DIR / "unitary_uv_2loop_curated_lab.py"
    src_text = src_path.read_text(encoding="utf-8")
    tree = ast.parse(src_text)

    # Build full parent map over the entire AST
    parent_map: dict[ast.AST, ast.AST] = {}
    for parent in ast.walk(tree):
        for child in ast.iter_child_nodes(parent):
            parent_map[child] = parent

    def _enclosing_function_name(node: ast.AST) -> str | None:
        cur: ast.AST | None = node
        while cur is not None:
            if isinstance(cur, (ast.FunctionDef, ast.AsyncFunctionDef)):
                return cur.name
            cur = parent_map.get(cur)
        return None

    modal_import_locations: list[str | None] = []
    modal_calls_outside_helper: list[tuple[str | None, int]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "modal" or alias.name.startswith("modal."):
                    modal_import_locations.append(_enclosing_function_name(node))
        elif isinstance(node, ast.ImportFrom):
            if node.module == "modal" or (node.module and node.module.startswith("modal.")):
                modal_import_locations.append(_enclosing_function_name(node))
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Attribute) and node.func.attr in {"remote", "App"}:
                enc = _enclosing_function_name(node)
                if enc != "run_modal_extended_sweep":
                    modal_calls_outside_helper.append((enc, getattr(node, "lineno", -1)))

    assert modal_import_locations == ["run_modal_extended_sweep"]
    assert modal_calls_outside_helper == []
    assert "modal" not in sys.modules

    # Verify module-scope worker & Modal configuration inside run_modal_extended_sweep
    assert lab._u2_high_n_sweep_worker.__qualname__ == "_u2_high_n_sweep_worker"
    modal_fn_node = next(
        n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_modal_extended_sweep"
    )
    modal_fn_src = ast.get_source_segment(src_text, modal_fn_node) or ""
    assert "serialized=True" in modal_fn_src
    assert "MODAL_PROFILE" in modal_fn_src
    assert 'python_version="3.11"' not in modal_fn_src
    assert "sys.version_info.major" in modal_fn_src

    # Verify run_all only calls run_modal_extended_sweep inside `if use_modal:`
    run_all_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_all")
    modal_invocations = [
        n
        for n in ast.walk(run_all_node)
        if isinstance(n, ast.Call)
        and isinstance(n.func, ast.Name)
        and n.func.id == "run_modal_extended_sweep"
    ]
    assert len(modal_invocations) == 1
    cur = parent_map.get(modal_invocations[0])
    guarded_by_use_modal = False
    while cur is not None and cur is not run_all_node:
        if isinstance(cur, ast.If) and isinstance(cur.test, ast.Name) and cur.test.id == "use_modal":
            guarded_by_use_modal = True
            break
        cur = parent_map.get(cur)
    assert guarded_by_use_modal is True


# =============================================================================
# 1. Part 2A: Candidate U1 (Non-Circular Euclidean Ward / xi!=1 & Lorentzian Falsification)
# =============================================================================
def test_2a_u1_noncircular_euclidean_ward_diff_oneloop_and_s4_xi(live_smoke_results: dict) -> None:
    """RI-3: Verify non-circular curved 4D active diffeomorphism invariance,
    explicit 1-loop graviton + FP ghost momentum Slavnov-Taylor cancellation,
    and exact SO(5) S^4 vs Ricci-flat xi!=1 audit."""
    euc = live_smoke_results["part_2a_u1_entire_function"]["euclidean_1loop_below_Lambda"]
    hk = euc["heat_kernel"]
    wx = euc["ward_and_xi_audit"]

    assert euc["verdict_euclidean_ir"] == "PASS"
    assert hk["a0_net_dof"] == 2
    assert hk["a1_over_R_err"] < 1e-13
    assert hk["half_a2_Ric_basis"]["max_err"] < 1e-13
    assert hk["half_a2_Weyl_basis"]["max_err"] < 1e-13
    for row in hk["proper_time_log_matching"]:
        assert row["quad_vs_E1_err"] < 1e-12

    assert wx["barnes_rivers_completeness_err"] < 1e-14
    assert wx["xi1_dewitt_identity_err"] < 1e-14
    assert wx["max_tt_xi_indep_err"] < 1e-13
    assert wx["max_tt_proper_time_prop_diff"] < 1e-14

    # Non-circular Audit 1: curved 4D active diffeomorphism invariance + tamper
    cdiff = wx["curved_4d_active_diffeomorphism_audit"]
    assert cdiff["finite_diffeomorphism_half_a2_max_rel_err"] < 1e-12
    assert cdiff["finite_diffeomorphism_Ks_max_rel_err"] < 1e-12
    assert cdiff["infinitesimal_lie_derivative_ward_rel_err"] < 1e-7
    assert cdiff["noncovariant_frame_tamper_a2_rel_err"] > 0.5
    assert cdiff["noncovariant_tamper_fails_loudly"] is True

    # Non-circular Audit 2: explicit 1-loop graviton + FP ghost momentum integral
    mom1l = wx["oneloop_graviton_ghost_momentum_integral"]
    assert mom1l["tree_3pt_nonlinear_diff_ward_rel_err"] < 1e-13
    assert mom1l["graviton_loop_alone_slavnov_taylor_err"] > 1e-2
    assert mom1l["fp_ghost_loop_alone_slavnov_taylor_err"] > 1e-1
    assert mom1l["graviton_plus_fp_ghost_slavnov_taylor_err"] < 1e-13
    assert mom1l["longitudinal_cancellation_factor"] > 1e11
    assert mom1l["wrong_ghost_sign_tamper_slavnov_taylor_err"] > 1e-2
    assert mom1l["gauge_breaking_tamper_fails_loudly"] is True

    # Non-circular Audit 3: Barvinsky-Vilkovisky / KTT xi != 1 on S^4 vs Ricci-flat
    s4xi = wx["s4_vs_ricciflat_xi_curvature_audit"]
    assert s4xi["onshell_cc_einstein_gauge_invariance_exact"] is True
    assert s4xi["ricci_flat_Lam0_xi_shifts_identically_zero"] is True
    assert s4xi["s4_offshell_xi_varies_strongly"] is True
    assert s4xi["s4_max_so5_numerical_vs_exact_err"] < 1e-4
    assert s4xi["s4_exact_half_a2_formula"] == "36*xi**2 - 60*xi + 779/15"


def test_2a_u1_lorentzian_falsification_and_m2_adaptive_poles(live_smoke_results: dict) -> None:
    """Verify U1 Lorentzian UV falsification and M-2 high-precision adaptive mp.quad complex poles."""
    u1 = live_smoke_results["part_2a_u1_entire_function"]
    assert u1["verdict"] == "FALSIFIED"

    u1a = u1["lorentzian_above_Lambda"]["U1a_exp_minus_p2"]
    assert u1a["max_cutkosky_im_rel_err"] < 1e-12
    assert u1a["bubble_scan"][0]["violates_pw_unitarity_circle"] is False
    assert u1a["bubble_scan"][-1]["violates_pw_unitarity_circle"] is True
    assert u1a["max_Re_B_U1a_at_s35"] < -1e9
    assert u1a["max_unitarity_violation_ratio"] > 1e5
    assert u1a["max_abs_B_U1a_over_B_QFT"] > 1e11
    assert u1a["uv_taylor_coeffs_all_negative"] is True

    # M-2: Exact adaptive mp.quad UHP complex ghost poles (< 1e-13 residual!)
    poles = u1a["complex_upper_half_plane_poles"]
    assert poles["quadrature_method"] == "adaptive_mp_quad_dps30"
    amp_pole = poles["resummed_amplitude_uhp_pole"]
    prop_pole = poles["dressed_propagator_uhp_pole"]
    assert amp_pole["found"] is True and amp_pole["s_pole_im"] > 3.0 and amp_pole["residual"] < 1e-13
    assert prop_pole["found"] is True and prop_pole["s_pole_im"] > 7.0 and prop_pole["residual"] < 1e-13

    u1b = u1["lorentzian_above_Lambda"]["U1b_exp_minus_p4"]
    assert u1b["complex_s_imaginary_axis_blowup"][-1]["abs_exp_minus_s2"] > 1e42
    assert u1b["upper_arc_at_infinity_blowup"][-1]["upper_arc_L1_over_R2"] > 1e12
    assert u1b["cerulus_martin_fixed_angle_violation"][-1]["violation_ratio_over_CM"] > 20.0
    assert u1b["direct_form_factor_g2"] == -1.0
    assert u1b["subtracted_2x2_hankel_det"] < -0.08
    assert u1b["subtracted_2x2_hankel_min_eig"] < -0.05

    u1c = u1["lorentzian_above_Lambda"]["U1c_exp_minus_s_plus_t_plus_u"]
    assert u1c["provides_uv_suppression"] is False
    for row in u1c["on_shell_values"]:
        assert abs(row["exp_minus_stu_sum"] - 1.0) < 1e-15


# =============================================================================
# 2. Part 2B: Candidate U2 (RI-1 KLT 3-pt, RI-2 Cutting-Plane SDP, RI-6 Fallback, M-4)
# =============================================================================
def test_2b_ri1_klt_3pt_heterotic_no_tree_C3_vs_bosonic_closed(live_smoke_results: dict) -> None:
    """RI-1: Verify Heterotic has NO tree-level alpha'^2 C^3 (KLT M_3^{het}(+++) = 0),
    DOES have tree-level alpha' R_GB^2 dilaton coupling, and contrasts with bosonic closed string."""
    u2 = live_smoke_results["part_2b_u2_linear_regge_modular"]
    klt3 = u2["klt_3pt_graviton_C3_selection"]
    het_wc = u2["ir_eft_and_sdp"]["heterotic_wilson_coeffs"]

    assert het_wc["tree_alpha_prime2_C3_present"] is False
    assert het_wc["tree_alpha_prime_R2_present"] is True
    assert klt3["A3_super_gauge_inv_rel_err"] < 1e-14
    assert klt3["A3_bos_gauge_inv_rel_err"] < 1e-14
    assert klt3["abs_M3_TypeII_ppp"] < 1e-25
    assert klt3["abs_M3_het_ppp"] < 1e-14
    assert klt3["abs_M3_het_pp_dilaton_R2"] > 0.1
    assert klt3["abs_M3_bos_ppp"] > 0.05
    assert klt3["typeII_tree_C3_present"] is False
    assert klt3["heterotic_tree_C3_present"] is False
    assert klt3["heterotic_tree_R2_dilaton_present"] is True
    assert klt3["bosonic_closed_tree_C3_present"] is True


def test_2b_u2_partial_wave_positivity_and_dimension_dependence(
    live_smoke_results: dict, persisted_results: dict
) -> None:
    for res, expected_nmax in [(live_smoke_results, 10), (persisted_results, 30)]:
        pw = res["part_2b_u2_linear_regge_modular"]["partial_wave_positivity"]
        assert pw["n_max"] == expected_nmax
        assert pw["wigner_d44_su2_verification"]["max_err"] < 1e-13

        for D in [4, 6, 8, 10]:
            assert pw["open_superstring_KLT_factor_by_D"][f"D={D}"]["all_nonnegative"] is True
        assert pw["open_superstring_KLT_factor_by_D"]["D=11"]["all_nonnegative"] is False
        assert pw["open_superstring_KLT_factor_by_D"]["D=11"]["first_fail"]["n"] == 3
        assert pw["open_superstring_KLT_factor_by_D"]["D=11"]["first_fail"]["J"] == 0

        for D in [4, 6, 8, 10, 23]:
            assert pw["closed_VS_scalar_by_D"][f"D={D}"]["all_nonnegative"] is True
            assert pw["closed_VS_scalar_by_D"][f"D={D}"]["max_odd_spin_err"] < 1e-30
        assert pw["closed_VS_scalar_by_D"]["D=24"]["all_nonnegative"] is False
        assert pw["closed_VS_scalar_by_D"]["D=24"]["first_fail"]["n"] == 4
        assert pw["closed_VS_scalar_by_D"]["D=24"]["first_fail"]["J"] == 4

        assert pw["closed_VS_D4_Jacobi08"]["all_nonnegative"] is True
        assert pw["closed_Heterotic_D4_Legendre"]["all_nonnegative"] is True
        assert pw["closed_Heterotic_D10_Gegenbauer"]["all_nonnegative"] is True
        assert pw["closed_Heterotic_D4_Jacobi08"]["all_nonnegative"] is True
        assert pw["regge_intercept_control"]["superstring_tachyon_free"] is True
        assert pw["regge_intercept_control"]["bosonic_tachyon_free"] is False


def test_2b_u2_optical_crossing_m4_caveat_persisted_sdp_and_modular(
    live_smoke_results: dict, persisted_results: dict
) -> None:
    u2_live = live_smoke_results["part_2b_u2_linear_regge_modular"]
    u2_pers = persisted_results["part_2b_u2_linear_regge_modular"]

    # Crossing, M-4 Heterotic s<->u asymmetry, optical theorem, Regge bound
    cor = u2_live["crossing_optical_regge"]
    assert cor["VS_S3_crossing_rel_err"] < 1e-50
    assert cor["Het_crossing_rel_err"] < 1e-50
    assert cor["Het_su_crossing_asymmetry_mmpp"] > 0.4
    assert cor["optical_all_strictly_positive"] is True
    assert cor["optical_max_pole_sum_rel_err"] < 1e-8
    assert cor["regge_sub_s2_bounded"] is True
    assert abs(cor["regge_alpha_M_fitted"] - cor["regge_alpha_M_exact"]) < 1e-2

    # IR EFT matching, Hankel cone, Phase 8A polygons, and RI-6 non-hardcoded slacks
    eft_live = u2_live["ir_eft_and_sdp"]
    assert eft_live["paper2_einstein_hilbert_ir_match_rel_err"] < 1e-15
    for k in ["g0", "g2", "g3", "g4", "g6"]:
        assert eft_live["typeII_VS_wilson_coeffs"][k]["err"] < 1e-10

    for eft in [eft_live, u2_pers["ir_eft_and_sdp"]]:
        assert eft["hankel_moment_sdps"]["U2_TypeII_VS"]["inside_unitary_cone"] is True
        assert eft["hankel_moment_sdps"]["U2_Heterotic_MHV"]["inside_unitary_cone"] is True
        assert eft["hankel_moment_sdps"]["U1b_control_excluded"]["inside_unitary_cone"] is False
        sm = eft["smeared_4d_efthedron"]
        assert sm["b_minus1_sum_rule_verification_err"] < 1e-4
        assert sm["phase8a_crosscheck_and_B0_vs_B2_mechanism"]["B0_p4_coeff_Jac08_J5"] == "-19/4"
        assert sm["candidates_placement"]["U2_TypeII_VS"]["phase8a_leg_only"]["strictly_inside"] is True
        assert sm["candidates_placement"]["U2_TypeII_VS"]["phase8a_joint_jac08"]["strictly_inside"] is True
        assert sm["candidates_placement"]["U2_Heterotic_MHV"]["phase8a_joint_jac08"]["strictly_inside"] is True
        assert "phase8a_crossing_caveat" in sm["candidates_placement"]["U2_Heterotic_MHV"]
        assert sm["candidates_placement"]["U1b_entire_e_minus_s2"]["phase8a_joint_jac08"]["inside_with_tol"] is False
        assert sm["candidates_placement"]["U2_TypeII_VS"]["inside_live_clean_g0_bound"] is True
        assert sm["candidates_placement"]["U2_TypeII_VS"]["inside_live_clean_g2_bound"] is True
        assert sm["candidates_placement"]["U2_Heterotic_MHV"]["inside_live_clean_g0_bound"] is True
        assert sm["candidates_placement"]["U2_Heterotic_MHV"]["inside_live_clean_g2_bound"] is True
        # RI-6: verify actual computed slack is present and not hardcoded 0.0
        for bk in ["g0_max", "g0_max_leg_only", "g2_max"]:
            b = sm["live_smeared_bounds"][bk]
            assert b["status"] == "optimal"
            assert b["n_dense_violations_final"] == 0
            assert b["worst_dense_slack"] >= -1e-6
            assert b["worst_dense_slack"] != 0.0

    # Persisted Clarabel cutting-plane Q-SDP certificates verified strictly optimal & clean
    pers_bounds = u2_pers["ir_eft_and_sdp"]["smeared_4d_efthedron"]["live_smeared_bounds"]
    for bk in ["g0_max", "g0_max_leg_only", "g2_max"]:
        assert pers_bounds[bk]["solver"] == "CLARABEL_Q_SDP_CUTTING_PLANE"
        assert pers_bounds[bk]["status"] == "optimal"
        assert pers_bounds[bk]["n_dense_violations_final"] == 0
        assert pers_bounds[bk]["worst_dense_slack"] >= -1e-6
    assert abs(pers_bounds["g0_max"]["Tr_M_p4_Qlow"]) < 1e-9
    assert abs(pers_bounds["g0_max"]["Tr_M_p6_Qlow"]) < 1e-9
    assert abs(pers_bounds["g2_max"]["Tr_M_p2_Qlow"]) < 1e-9
    assert abs(pers_bounds["g2_max"]["Tr_M_p6_Qlow"]) < 1e-9
    assert 50.0 < pers_bounds["g0_max"]["upper_bound"] < 140.0
    assert 150.0 < pers_bounds["g2_max"]["upper_bound"] < 450.0

    # Modular fundamental domain F finiteness & SL(2,Z) invariance
    mod = u2_live["modular_torus_finiteness"]
    assert abs(mod["tau2_min_on_F"] - math.sqrt(3.0) / 2.0) < 1e-15
    assert mod["vol_F_abs_err"] < 1e-13
    assert mod["narain_SL2Z_T_inv_rel_err"] < 1e-13
    assert mod["narain_SL2Z_S_inv_rel_err"] < 1e-13
    assert mod["narain_T_duality_rel_err"] < 1e-13
    assert mod["point_particle_uv_divergence_contrast"][-1]["strip_over_F_vol_ratio"] > 9000.0


@pytest.mark.skipif(
    not lab.HAS_CVXPY,
    reason="cvxpy/clarabel not installed in default Python (run under uv --with cvxpy --with clarabel)",
)
def test_clarabel_q_sdp_live(live_smoke_results: dict) -> None:
    """RI-2 & RI-6: Dedicated live Clarabel Q-SDP & Hankel SDP test.
    Runs 100% live under `uv ... pytest`; transparently SKIPPED (never silently hidden!)
    under bare system Python lacking cvxpy/clarabel."""
    assert live_smoke_results["meta"]["cvxpy_clarabel_used"] is True
    eft = live_smoke_results["part_2b_u2_linear_regge_modular"]["ir_eft_and_sdp"]

    # Live Clarabel Hankel SDPs
    for key in ["U2_TypeII_VS", "U2_Heterotic_MHV", "U1b_control_excluded"]:
        assert eft["hankel_moment_sdps"][key]["solver"] == "CLARABEL"

    # Live Clarabel cutting-plane contamination-free Q-SDPs
    sm = eft["smeared_4d_efthedron"]
    bounds = sm["live_smeared_bounds"]
    for bk in ["g0_max", "g0_max_leg_only", "g2_max"]:
        b = bounds[bk]
        assert b["solver"] == "CLARABEL_Q_SDP_CUTTING_PLANE"
        assert b["status"] == "optimal"
        assert b["n_dense_violations_final"] == 0
        assert b["worst_dense_slack"] >= -1e-6
        assert b["Q_m1_min_eig"] >= -1e-7
        assert b["c_Qm1_minus_Qlow_min_eig"] >= -1e-6
        assert b["c_Qm1_plus_Qlow_min_eig"] >= -1e-6
        assert abs(b["Tr_M_1_Qlow"] - 1.0) < 1e-8

    # Contamination elimination checks
    assert abs(bounds["g0_max"]["Tr_M_p4_Qlow"]) < 1e-9
    assert abs(bounds["g0_max"]["Tr_M_p6_Qlow"]) < 1e-9
    assert bounds["g0_max"]["Tr_M_p8_Qlow"] >= -1e-9
    assert abs(bounds["g2_max"]["Tr_M_p2_Qlow"]) < 1e-9
    assert abs(bounds["g2_max"]["Tr_M_p6_Qlow"]) < 1e-9
    assert bounds["g2_max"]["Tr_M_p4_Qlow"] >= -1e-9

    # Phase 8A single-Q polynomial B_0 cross-check
    sq = sm["phase8a_crosscheck_and_B0_vs_B2_mechanism"]["single_Q_polyB0_crosscheck"]
    assert sq["cvxpy_available"] is True
    assert 30.0 < sq["single_Q_polyB0_g0_max_leg_only"] < 70.0
    assert 50.0 < sq["single_Q_polyB0_g0_max_joint_jac08"] < 130.0


# =============================================================================
# 3. Part 2C: Candidate U3 (Holographic BMN / SYK Matrix QM Dual)
# =============================================================================
def test_2c_u3_dual_qm_pass_and_4d_flat_bulk_falsified(live_smoke_results: dict) -> None:
    u3 = live_smoke_results["part_2c_u3_holographic_dual"]
    assert u3["verdict_dual_qm_sector"] == "PASS"
    assert "DOMAIN_LIMITED" in u3["verdict_4d_flat_bulk"]
    assert "FALSIFIED" in u3["verdict_4d_flat_bulk"]

    aud = u3["phase7b_8b_8c_audit"]
    assert aud["phase7b_lean_qec_theorems"] == 13
    assert aud["phase7b_lean_sorry_count"] == 0
    assert aud["phase7b_syk_hermiticity_err"] == 0.0
    assert aud["phase7b_syk_max_lambda_over_mss"] < 1.0
    assert aud["phase8b_unitarity_err"] < 1e-14
    assert aud["phase8c_qnm_microscopic_fdt_err"] < 1e-13
    assert aud["phase8c_qnm_T0p25_to_T4_entropy"][1] > aud["phase8c_qnm_T0p25_to_T4_entropy"][0]
    assert aud["phase8c_qnm_T0p25_to_T4_Gamma"][1] > aud["phase8c_qnm_T0p25_to_T4_Gamma"][0]

    live_syk = u3["live_syk8_unitarity_verification"]
    assert live_syk["clifford_err"] < 1e-14
    assert live_syk["hermiticity_err"] < 1e-14
    assert live_syk["all_norms_positive_cr_eq_1"] is True
    assert live_syk["unitary_evolution_err"] < 1e-14
    for row in live_syk["thermal_entropy_and_spectral_positivity"]:
        assert row["S_von_neumann"] > 0.0
        assert row["min_spectral_weight"] >= -1e-16

    obs = u3["four_d_flat_bulk_and_sub_ads_audit"]
    assert obs["4d_asymptotically_flat_ward_identities_present"] is False
    assert obs["4d_sub_ads_local_graviton_scattering_present"] is False
    assert obs["dimension_weyl_and_graviton_dof"][0]["independent_weyl_components"] == 0
    assert obs["dimension_weyl_and_graviton_dof"][2]["independent_weyl_components"] == 10
    assert obs["syk_maldacena_stanford_gap"]["schwarzian_h2_err"] < 1e-14
    assert abs(obs["syk_maldacena_stanford_gap"]["lowest_bulk_tower_h1"] - 3.7735356186) < 1e-6
    assert obs["syk_maldacena_stanford_gap"]["satisfies_HPPS_sub_AdS_locality_gap_gt_10"] is False
    assert obs["su3_o8_coset_obstruction_T4"]["O8_falsely_excludes_SU3"] is True


# =============================================================================
# 4. Part 2D: Explicit 2-Loop Goroff-Sagnotti I_3 = C^3 Audit (RI-4 & M-3)
# =============================================================================
def test_2d_goroff_sagnotti_epistemic_boundary_lstsq_d6_and_m3(live_smoke_results: dict) -> None:
    gs = live_smoke_results["part_2d_2loop_goroff_sagnotti"]
    geom = gs["geometries"]

    assert geom["D3_curved_anisotropic"]["weyl_nonzero_components"] == 0
    assert geom["D3_curved_anisotropic"]["I3_is_zero"] is True
    assert geom["D4_S4_constant_curvature"]["R_scalar"] == "12/a_s**2"
    assert geom["D4_S4_constant_curvature"]["weyl_nonzero_components"] == 0
    assert geom["D4_S4_constant_curvature"]["I3_is_zero"] is True
    assert geom["D4_conformally_flat"]["weyl_nonzero_components"] == 0
    assert geom["D4_conformally_flat"]["I3_is_zero"] is True
    assert geom["D4_pp_wave_Petrov_N"]["Ric_is_zero"] is True
    assert geom["D4_pp_wave_Petrov_N"]["weyl_nonzero_components"] > 0
    assert geom["D4_pp_wave_Petrov_N"]["I3_is_zero"] is True

    sch = geom["D4_Schwarzschild_Ricci_flat"]
    assert sch["Ric_is_zero"] is True
    assert sch["K_weyl_exact"] == "48*M_s**2/r_s**6"
    assert sch["I3_exact"] == "96*M_s**3/r_s**9"
    assert sch["I2_over_I3_exact"] == "1/2"
    assert abs(sch["numerical_samples"][0]["I3"] - 3.0 / 16.0) < 1e-15

    eh = geom["D4_Eguchi_Hanson_Ricci_flat_instanton"]
    assert eh["Ric_is_zero"] is True
    assert eh["K_weyl_exact"] == "384*a_e**8/r_e**12"
    assert eh["I3_exact"] == "3072*a_e**12/r_e**18"
    assert eh["I2_over_I3_exact"] == "1/2"
    assert eh["chi_bulk_exact"] == "3/2"
    assert eh["global_int_I3_exact"] == "1536*pi**2/(7*a_e**2)"
    assert eh["global_int_I3_quad_rel_err"] < 1e-13

    gen = geom["generic_20_4d_weyl_Petrov_I"]
    assert gen["min_abs_I3"] > 0.1
    assert gen["I2_eq_half_I3_max_rel_err"] < 1e-12

    # RI-4: D=6 Lovelock dimensional-specificity counterexample
    d6 = geom["D6_lovelock_specificity_counterexample"]
    assert d6["breaks_4d_lovelock_identity"] is True
    assert d6["max_deviation_from_half"] > 0.1

    # RI-4 epistemic boundary + live lstsq obstruction + M-3 kappa^2 & +3/4 sign alignment
    ct = gs["goroff_sagnotti_2loop_counterterm"]
    assert ct["provenance_epistemic_status"] == "QUOTED_LITERATURE_BENCHMARK"
    assert "not derived by evaluating 2-loop graviton diagrams from scratch" in ct["not_computed_from_scratch_in_this_script"]
    assert ct["exact_rational_coeff"] == "209/2880"
    assert abs(ct["coeff_over_4pi4"] - (209.0 / 2880.0) / ((4.0 * math.pi) ** 4)) < 1e-18
    assert "kappa^2" in ct["dim_reg_convention"]
    assert ct["offshell_trace_reduction_max_err"] < 1e-13
    assert abs(ct["field_redefinition_obstruction_ratio"] - 1.0) < 1e-12
    assert ct["offshell_curved_lstsq_obstruction_ratio"] > 0.5

    amp3 = ct["onshell_3pt_graviton_C3_matrix_element"]
    assert amp3["abs_M3_ppp"] > 1.0
    assert abs(amp3["M3_ppp_over_sq_brackets_6"][0] - 0.75) < 1e-12
    assert abs(amp3["M3_ppp_over_sq_brackets_6"][1]) < 1e-12
    assert amp3["spinor_helicity_scaling_rel_err"] < 1e-12
    assert amp3["abs_M3_ppm"] < 1e-13
    assert amp3["ward_gauge_shift_rel_err"] < 1e-13

    mod_abs = gs["modular_string_uv_absorption"]
    assert abs(mod_abs["genus2_Siegel_F2_minkowski_det_Im_Omega_lower_bound"] - 9.0 / 16.0) < 1e-15
    assert mod_abs["uv_pinch_det_Im_Omega_to_0_excised"] is True
    assert mod_abs["heterotic_tree_C3_vanishes_by_KLT_SUSY"] is True
    assert mod_abs["bosonic_closed_string_has_tree_alpha_prime2_C3"] is True
    assert mod_abs["explicit_4d_non_susy_genus2_amplitude_computed"] is False


# =============================================================================
# 5. Part 2E: RI-5 Honest 8-Gate Matrix & 8 Non-Circular Adversarial Tampers (M-5, RI-4)
# =============================================================================
def test_2e_eight_gate_matrix_honest_ri5(live_smoke_results: dict) -> None:
    mat = live_smoke_results["part_2e_verdict_matrix_and_tampers"]["eight_gate_matrix"]
    assert len(mat["gates"]) == 8
    expected_models = {
        "Paper_I_S_FSG_retired",
        "Wave_4_PV_EFT",
        "U1_Entire_Function",
        "U2_Linear_Regge_Modular",
        "U3_BMN_SYK_Dual",
    }
    assert set(mat["models"].keys()) == expected_models
    for m_name, row in mat["models"].items():
        for g in mat["gates"]:
            assert g in row and isinstance(row[g], str) and len(row[g]) > 0
        assert "overall_verdict" in row

    # RI-5: (U2, G3) MUST be DOMAIN_LIMITED and (U2, G7) MUST note non-SUSY 4D genus-2 not computed
    u2_row = mat["models"]["U2_Linear_Regge_Modular"]
    assert u2_row["G3_1Loop_IR_Logs_R2_C2_E4"].startswith("DOMAIN_LIMITED")
    assert "not computed" in u2_row["G7_2Loop_Goroff_Sagnotti_C3_and_UV_Finiteness"]


@pytest.mark.parametrize("tamper_idx", list(range(8)))
def test_2e_each_adversarial_tamper_fails_decisively(
    live_smoke_results: dict, tamper_idx: int
) -> None:
    tampers = live_smoke_results["part_2e_verdict_matrix_and_tampers"]["adversarial_tampers"]
    assert tampers["n_tampers"] == 8
    assert tampers["all_tampers_failed_decisively"] is True
    t = tampers["tampers"][tamper_idx]
    assert t["fails_decisively"] is True, f"Tamper {t['name']} failed to trigger loudly!"


def test_2e_m5_and_ri4_strengthened_tampers_live() -> None:
    """Directly verify strengthened non-circular Tampers T1, T2, T4, and T7 live."""
    # T1 live: drop spin-1 ghost -> breaks a_0 and R^2
    hk_bad = lab.compute_u1_euclidean_heat_kernel(drop_ghost=True)
    assert hk_bad["a0_net_dof"] == 10
    assert hk_bad["half_a2_Ric_basis"]["max_err"] > 0.25

    # T2 (M-5) live: evaluate flipped-sign Pius-Sen bubble on physical spacelike t = -20
    b_flip = lab.eval_u1a_bubble_flipped(-20.0, m=0.1, Lambda=1.0)
    assert b_flip.real < -1e4
    assert b_flip.imag > 1e-2

    # T4 (M-5) live: positive-moments negative-residue ghost (g_0, g_2, g_4, g_6 > 0, H_0 >> 0)
    # still rejected by H_1 >> 0!
    moms_pos_ghost = [2.0 * (1.0**k) + 0.5 * (0.25**k) - 0.8 * (0.6**k) for k in range(4)]
    assert all(m > 1.5 for m in moms_pos_ghost)
    sdp_ghost = lab.solve_hankel_moment_sdp(moms_pos_ghost, "direct_positive_moments_ghost")
    assert sdp_ghost["H0_min_eig"] > 0.0
    assert sdp_ghost["H1_min_eig"] < -0.1
    assert sdp_ghost["inside_unitary_cone"] is False

    # T7 (RI-4) live: non-circular lstsq Ricci absorption failure + D=6 Lovelock failure
    t7_live = lab.audit_2d_field_redef_and_d6_lovelock(seed=99991)
    assert abs(t7_live["ricci_flat_lstsq_obstruction_ratio"] - 1.0) < 1e-12
    assert t7_live["offshell_curved_lstsq_obstruction_ratio"] > 0.5
    assert t7_live["D6_breaks_4d_lovelock_identity"] is True
