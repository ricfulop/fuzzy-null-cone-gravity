#!/usr/bin/env python3
"""100% local CPU pytest suite for Wave 5 Track 3 Curated Lab.

Guarantees:
  - ZERO Modal launches or imports during pytest or default lab run.
  - Verifies every surgical fix for red-team findings F1.2, F2.2, F3.1, F3.2,
    F3.3, F4.2, F4.3, F4.4, F4.5, F4.7, F5.1, F5.2.
  - Verifies all 12 adversarial tampers (T1-T8 + RT1-RT4) fail loudly.
"""

from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

CURATED_DIR = Path(__file__).resolve().parent
if str(CURATED_DIR) not in sys.path:
    sys.path.insert(0, str(CURATED_DIR))

import braid_corner_cs_curated_lab as lab  # noqa: E402


EXPECTED_REDTEAM_IDS = (
    "F1.2",
    "F2.2",
    "F3.1",
    "F3.2",
    "F3.3",
    "F4.2",
    "F4.3",
    "F4.4",
    "F4.5",
    "F4.7",
    "F5.1",
    "F5.2",
)


@pytest.fixture(scope="module")
def persisted_results() -> dict[str, Any]:
    json_path = CURATED_DIR / "results_braid_corner_cs_curated.json"
    assert json_path.exists(), f"Missing curated results JSON: {json_path}"
    return json.loads(json_path.read_text(encoding="utf-8"))


def test_f12_zero_modal_import_and_fixed_modal_registration_hygiene(
    persisted_results: dict[str, Any],
) -> None:
    """Fix F1.2: Modal is never imported at top level or during pytest, worker is at module
    scope with exact N_p=12 commutant SVD solver, and build_modal_n12_app sets serialized=True.
    """
    src = (CURATED_DIR / "braid_corner_cs_curated_lab.py").read_text(encoding="utf-8")
    tree = ast.parse(src)

    # 1. Zero top-level modal import & zero modal module loaded in pytest process
    top_level_imports: list[str] = []
    for node in tree.body:
        if isinstance(node, ast.Import):
            top_level_imports.extend(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            top_level_imports.append(node.module)
    assert "modal" not in top_level_imports
    assert "modal" not in sys.modules
    assert persisted_results["executed_locally_cpu_only"] is True
    assert persisted_results["optional_modal_sweep"]["modal_executed"] is False

    # 2. Worker function exists at module scope (NOT nested) and computes exact commutant
    top_fns = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    assert "_verify_n12_spin_half_worker" in top_fns
    assert "build_modal_n12_app" in top_fns
    assert "run_modal_extended_sweep" in top_fns

    worker_src = ast.get_source_segment(src, top_fns["_verify_n12_spin_half_worker"]) or ""
    assert "svd(" in worker_src
    assert "commutant_dim" in worker_src

    # 3. No nested @app.function def inside build_modal_n12_app or run_modal_extended_sweep,
    #    and app.function(..., serialized=True) is explicitly configured!
    for fn_name in ("build_modal_n12_app", "run_modal_extended_sweep"):
        fn_node = top_fns[fn_name]
        nested_defs = [sub for sub in ast.walk(fn_node) if isinstance(sub, ast.FunctionDef) and sub is not fn_node]
        assert nested_defs == [], f"Unexpected nested FunctionDef inside {fn_name}"

    found_app_fn_serialized = False
    for sub in ast.walk(top_fns["build_modal_n12_app"]):
        if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Attribute) and sub.func.attr == "function":
            kw_map = {kw.arg: kw.value for kw in sub.keywords}
            ser = kw_map.get("serialized")
            if isinstance(ser, ast.Constant) and ser.value is True:
                found_app_fn_serialized = True
    assert found_app_fn_serialized is True

    # 4. Run the module-scope N_p=12 worker LIVE locally on CPU for k=3 (d=89, zero Modal import!)
    n12_k3 = lab._verify_n12_spin_half_worker(3)
    assert n12_k3["dim"] == 89
    assert n12_k3["commutant_dim"] == 1
    assert n12_k3["commutant_min_nonzero_sv"] > 0.5
    assert n12_k3["commutant_max_residual"] < 1e-13
    assert n12_k3["yang_baxter_err"] < 1e-13
    assert n12_k3["far_commutativity_err"] < 1e-13
    assert n12_k3["framed_spherical_err"] < 1e-13
    assert n12_k3["unframed_spherical_err"] < 1e-13
    assert "modal" not in sys.modules


def test_mtc_axioms_both_hexagons_and_microscopic_Gq() -> None:
    """Verify F-orthogonality, Pentagon, BOTH +R and R^{-1} Hexagons, modular S/T,
    Verlinde fusion, Wenzl-Kirillov G_q > 0, microscopic R-matrix match, and Euclidean failure.
    """
    for k in (3, 4, 5, 6):
        ax = lab.verify_pentagon_and_hexagon(k)
        mod = lab.build_modular_S_T(k)
        assert mod["min_quantum_dim"] >= 1.0 - 1e-14
        assert ax["F_orthogonality_max_err"] < 1e-13
        assert ax["pentagon_max_err"] < 1e-13
        assert ax["hexagon_plus_max_err"] < 1e-13
        assert ax["hexagon_minus_max_err"] < 1e-13
        assert mod["S_squared_eq_I_err"] < 1e-13
        assert mod["ST_cubed_eq_S2_err"] < 1e-13
        assert mod["verlinde_vs_admissible_max_err"] < 1e-13

        res = lab.verify_microscopic_R4_and_Gq(k)
        assert res["gq2_min_eig"] > 0.5
        assert res["r_pair_gq2_unitarity_err"] < 1e-14
        assert res["inv4_subspace_invariance_err"] < 1e-14
        assert res["micro_R_vs_6j_fusion_R_err"] < 1e-14
        assert res["inv4_gq_unitarity_err"] < 1e-14
        assert res["r_pair_naive_eucl_unitarity_err"] > 1.0
        assert res["inv4_naive_eucl_unitarity_err"] > 0.15


def test_f22_full_d2_superoperator_schur_nogo_all_16_pairs(persisted_results: dict[str, Any]) -> None:
    """Fix F2.2: Exact full d^2 superoperator verification (stacked SVD for d<=18, full d^2 x d^2
    commutator Gram eigh at N_p=10) confirms dim End = 1 across ALL 16 (k, N_p) pairs with zero nulls.
    """
    p3a = persisted_results["part3a_braid_commutant_and_dynamics"]
    sweep = p3a["homogeneous_spin_half_BNp_sweep"]
    k3to6 = [r for r in sweep if r["level_k"] in (3, 4, 5, 6) and r["n_p"] in (4, 6, 8, 10)]
    assert len(k3to6) == 16

    expected_n10_sv = {3: 0.8805, 4: 0.6818, 5: 0.6279, 6: 0.6533}
    for r in k3to6:
        assert r["verlinde_dim_err"] < 1e-11
        assert r["commutant_dim"] == 1
        assert r["full_superop_crosscheck_dim"] == 1  # NO null values at N_p = 10!
        assert r["min_nonzero_sv"] > 0.60
        assert r["max_commutator_residual"] < 1e-13
        assert r["tl_generation_idem_err"] < 1e-13
        assert r["tl_generation_braid_err"] < 1e-13
        rel = r["relations"]
        assert rel["unitarity_max_err"] < 1e-13
        assert rel["yang_baxter_max_err"] < 1e-13
        assert rel["far_commutativity_max_err"] < 1e-13
        assert rel["spherical_dirac_belt_err"] < 1e-13
        assert rel["full_2pi_garside_twist_err"] < 1e-13
        assert rel["unframed_spherical_identity_err"] < 1e-13
        assert rel["unframed_garside_identity_err"] < 1e-12
        if r["n_p"] == 10:
            assert r["full_superop_method"] == "full_d2_superop_gram_eigh"
            assert abs(r["min_nonzero_sv"] - expected_n10_sv[r["level_k"]]) < 1e-3

    # Live full d^2 Gram spot-check at (k=3, N_p=10, d=34)
    Rs_k3_n10 = [lab.build_braid_op_between((1,) * 10, i, 3, 0)[0] for i in range(1, 10)]
    comm_live = lab.compute_commutant_exact(Rs_k3_n10)
    assert comm_live["dim_H"] == 34
    assert comm_live["commutant_dim"] == 1
    assert comm_live["full_superop_crosscheck_dim"] == 1
    assert comm_live["full_superop_method"] == "full_d2_superop_gram_eigh"
    assert abs(comm_live["full_superop_min_nonzero_sv"] - 0.8805205) < 1e-4


def test_reducibility_escapes_and_colored_completeness(persisted_results: dict[str, Any]) -> None:
    """Verify intra-sector reducibility escapes (including k=4 j=1 N_p=6 & N_p=8, k=6 j=3/2 N_p=6),
    full colored braid completeness (same_swaps + PB), perm-closed B_4, and pure PB_4.
    """
    Rs_k4_j1 = [lab.build_braid_op_between((2,) * 6, i, 4, 0)[0] for i in range(1, 6)]
    comm_k4 = lab.compute_commutant_exact(Rs_k4_j1)
    assert comm_k4["dim_H"] == 11
    assert comm_k4["commutant_dim"] == 2
    assert comm_k4["full_superop_crosscheck_dim"] == 2
    assert comm_k4["commutant_is_abelian"] is True
    assert comm_k4["irrep_dimensions"] == [10, 1]
    projs_k4 = lab.extract_hermitian_commutant_projectors(comm_k4["basis_ops"], Rs_k4_j1)
    assert abs(lab.op_norm(projs_k4[0] - np.diag(np.diag(projs_k4[0]))) - 0.5) < 1e-12
    assert max(lab.op_norm(projs_k4[0] @ R - R @ projs_k4[0]) for R in Rs_k4_j1) < 1e-14

    # Persisted k=4 j=1 N_p=8 (dim=43 -> 35 (+) 8, full d^2 Gram check)
    hs_rows = persisted_results["part3a_braid_commutant_and_dynamics"]["reducible_braid_discoveries_escapes"][
        "higher_homogeneous_spins_full_BNp"
    ]
    row_n8 = next(r for r in hs_rows if r["level_k"] == 4 and r["spin_j"] == 1.0 and r["n_p"] == 8)
    assert row_n8["dim"] == 43
    assert row_n8["commutant_dim"] == 2
    assert row_n8["full_superop_crosscheck_dim"] == 2
    assert row_n8["irrep_dimensions"] == [35, 8]

    # Heterogeneous colored & perm-closed at k=6, (1, 1, 3/2, 3/2)
    col_k6 = lab.build_colored_braid_rep((2, 2, 3, 3), 6)
    comm_col = lab.compute_commutant_exact(col_k6["gens"])
    assert comm_col["dim_H"] == 3 and comm_col["commutant_dim"] == 2 and comm_col["irrep_dimensions"] == [2, 1]

    perm_k6 = lab.build_perm_closed_braid_rep((2, 2, 3, 3), 6)
    assert max(perm_k6["relations"].values()) < 1e-13
    assert perm_k6["distinct_framed_spherical_eigenvalues_count"] == 2
    assert perm_k6["global_scalar_unframing_possible"] is False
    comm_perm = lab.compute_commutant_exact(perm_k6["Rs"])
    assert comm_perm["dim_H"] == 18 and comm_perm["commutant_dim"] == 2 and comm_perm["irrep_dimensions"] == [12, 6]


def test_f31_honest_gap_attribution_and_entangled_noncommuting_model(
    persisted_results: dict[str, Any],
) -> None:
    """Fix F3.1: Honest separation of fusion vs edge-cell gaps in Np4/Np6 abelian models
    AND genuine entangled non-commuting B_6(S^2)-invariant corner model with raw OS/unitarity.
    """
    models = persisted_results["part3a_braid_commutant_and_dynamics"][
        "nontrivial_braid_invariant_multisector_dynamics"
    ]
    for k in (3, 4, 5, 6):
        m = models[f"Np4_multisector_k{k}"]
        ga = m["gap_attribution"]
        assert abs(ga["auxiliary_edge_cell_gap"] - 7.8532016328) < 1e-5
        assert abs(ga["fusion_inter_sector_gap"] - 22.8147218303) < 1e-5
        assert abs(ga["total_spectrum_gap1"] - ga["auxiliary_edge_cell_gap"]) < 1e-10
        assert "auxiliary_edge_cell" in ga["total_spectrum_gap1_source"]
        assert m["fusion_commutant_is_abelian"] is True
        assert m["H_corner_braid_comm_err"] < 1e-13

    m6 = models["Np6_inter_and_intra_sector_k4"]
    ga6 = m6["gap_attribution"]
    assert abs(ga6["fusion_intra_sector_gap"] - 0.75) < 1e-12
    assert abs(ga6["auxiliary_edge_cell_gap"] - 14.6117636203) < 1e-5
    assert abs(ga6["fusion_inter_sector_gap"] - 110.3574858216) < 1e-5
    assert abs(ga6["total_spectrum_gap1"] - 0.75) < 1e-10

    # Entangled non-commuting B_6(S^2)-invariant model!
    ent = models["Np6_entangled_noncommuting_k4"]
    assert ent["max_noncommuting_term_commutator"] > 2.0
    assert ent["H_corner_braid_comm_err"] < 1e-14
    dyn = ent["entanglement_and_heisenberg_dynamics"]
    assert dyn["genuine_entanglement_and_nonstationary_dynamics"] is True
    assert dyn["max_fusion_cell_von_neumann_entropy"] > 0.05
    assert dyn["max_irrep_dependent_P0_difference"] > 0.10
    os_ent = ent["os_unitarity_Gq"]
    assert os_ent["metric_min_eig"] > 0.5
    assert os_ent["h_gq_self_adjoint_err"] < 1e-13
    assert os_ent["h_G_bilinear_sa_err"] < 1e-13
    assert os_ent["raw_eig_max_imag"] < 1e-12
    assert os_ent["raw_expm_os_min_eig_rel"] > -1e-13
    assert os_ent["raw_expm_lorentzian_unitarity_err"] < 1e-12
    assert os_ent["thermal_os_min_eig_rel"] > -1e-13
    assert os_ent["wick_continuation_rel_err"] < 1e-13


def test_f32_coupled_toy_cavity_no_fusion_dropout_and_channel_separation(
    persisted_results: dict[str, Any],
) -> None:
    """Fix F3.2: 3-level toy cavity couples to nonzero B_4(S^2)-invariant fusion observables
    (no dropout!), cleanly isolates dynamical X_q (-2.00 extensive vs -1.00 fixed) from
    static bare-bulk W_bulk^2/R_*^2, and passes raw OS/unitarity checks on H_bc.
    """
    cav = persisted_results["part3a_braid_commutant_and_dynamics"]["bulk_graviton_decoupling"][
        "coupled_toy_cavity_ablation"
    ]
    assert "3-level toy harmonic oscillator" in cav["bulk_surrogate_label"]
    ab = cav["ablation_summary"]
    assert ab["fusion_space_genuinely_active_no_dropout"] is True
    assert ab["pure_Xq_fusion_vs_no_fusion_rel_diff_at_A100"] > 0.20
    assert ab["full_J0sq_plus_Xq_fusion_vs_no_fusion_rel_diff_at_A100"] > 0.15
    assert abs(ab["pure_Xq_extensive_slope"] + 2.0) < 0.02
    assert abs(ab["pure_Xq_fixed_O1_slope"] + 1.0) < 0.02
    assert ab["pure_Xq_fixed_strictly_larger_at_all_A"] is True
    assert ab["pure_Xq_fixed_over_ext_ratio_at_A6400"] > 750.0
    assert abs(ab["static_bare_bulk_Wsq_slope"] + 1.0) < 0.02

    for key in ("pure_corner_exchange_Xq_extensive_eta", "full_J0sq_plus_Xq_extensive_eta"):
        blk = cav[key]
        assert blk["max_braid_comm_err"] < 1e-13
        assert blk["max_Gbc_self_adjoint_err"] < 1e-12
        os_a = blk["os_unitarity_audit_at_A100"]
        assert os_a["metric_min_eig"] > 0.5
        assert os_a["h_gq_self_adjoint_err"] < 1e-12
        assert os_a["raw_expm_os_min_eig_rel"] > -1e-13
        assert os_a["raw_expm_lorentzian_unitarity_err"] < 1e-11
        assert os_a["thermal_os_min_eig_rel"] > -1e-13


def test_f33_exact_tree_level_ADM_eq_KLT_and_restored_0p25_factor(
    persisted_results: dict[str, Any],
) -> None:
    """Fix F3.3: Live exact 5-helicity tree-level Einstein ADM == KLT equivalence with restored
    0.25 kappa=1 factor, aligned gamma_eta=8*A_*, Part 3B k_lvl ~ A_*, and zero 4x deflation.
    """
    # Live recomputation of _adm_tree_4pt_m4 == _klt_m4_mhv across all 5 helicity sectors
    p_list = lab._make_boosted_4pt_kinematics()
    chans = (
        ("--++", (-2, -2, +2, +2), (0, 1)),
        ("-+-+", (-2, +2, -2, +2), (0, 2)),
        ("-++-", (-2, +2, +2, -2), (0, 3)),
        ("++++", (+2, +2, +2, +2), None),
        ("-+++", (-2, +2, +2, +2), None),
    )
    klt_mmpp = lab._klt_m4_mhv(p_list, (0, 1))
    assert abs(abs(klt_mmpp) - 8.78514533634) < 1e-8  # Exact 0.25-normalized ADM kappa=1 amplitude!
    for _, hels, neg in chans:
        klt_val = 0j if neg is None else lab._klt_m4_mhv(p_list, neg)
        adm_val = lab._adm_tree_4pt_m4(p_list, hels)
        assert abs(adm_val - klt_val) < 1e-13

    klt = persisted_results["part3a_braid_commutant_and_dynamics"]["bulk_graviton_decoupling"][
        "adm_and_klt_5hel_4pt_decoupling"
    ]
    assert klt["exact_tree_level_ADM_vs_KLT_5hel"]["exact_equivalence_verified"] is True
    assert klt["exact_tree_level_ADM_vs_KLT_5hel"]["max_abs_err"] < 1e-13
    assert klt["gamma_eta_extensive_formula"] == "8.0 * A_over_lP2"

    adm_pol = klt["phenomenological_ansatz_adm_spinor_pol"]
    assert abs(adm_pol["extensive_slope_vs_A"] + 1.0) < 0.02
    assert adm_pol["extensive_gamma_eta_sweep"][-1]["level_k_part3b_ENP"] > 3_000_000
    assert adm_pol["extensive_gamma_eta_sweep"][-1]["max_5hel_KLT_rel_err"] < 1e-9

    # Restored-0.25 cross-check on Track 3's polarization basis returns exact 1.391e-8 (no 4x deflation!)
    t3_pol = klt["phenomenological_ansatz_track3_pol_restored_0p25_crosscheck"]
    assert abs(t3_pol["max_5hel_KLT_rel_err_at_max_A"] - 1.390659e-8) < 1e-11


def test_f42_f43_f44_sympy_4d_cartan_slicing_orientation_and_dS_retraction() -> None:
    """Fixes F4.2, F4.3, F4.4: Live 4D Cartan/SymPy verification of Holst, SdS, time-gauge,
    outward-normal horizon curvature, slicing-boost positivity domain c^2(1+gamma^2)<1,
    boundary orientation dM = -S, and retraction of invalid real-gamma 4D bulk Kodama.
    """
    ph, _ = lab.run_sympy_palatini_holst_derivation(0.274066858232829996)
    assert ph["holst_bivector_operator"]["hodge_squared_eq_minus_I"] is True
    assert ph["holst_bivector_operator"]["det_P_match_err"] == "0"
    assert ph["einstein_hilbert_and_bianchi_on_SdS"]["exact_zero_residuals"] is True
    assert ph["time_gauge_ashtekar_barbero_reduction"]["exact_match"] is True

    # F4.3 & F4.4: Slicing domain & outward normal
    hor = ph["horizon_4d_cartan_and_slicing_domain"]
    assert hor["alpha_H_unconditionally_positive_assumed"] is False
    assert hor["exact_zero_torsion_and_tangential_F"] is True
    assert hor["exact_4d_outward_Gamma_s2"] == [["0", "-c_boost*sin(theta)"], ["c_boost", "0"], ["0", "cos(theta)"]]
    assert hor["kerr_schild_pole_alpha_H_at_gamma_eq_1"] == "0"
    assert abs(hor["kerr_schild_k_negative_at_gamma_1p5_A1000"] - (-42.4413181578)) < 1e-6
    assert abs(hor["PG_k_negative_at_gamma0_A1000"] - (-1932.816286504)) < 1e-4

    ori = ph["horizon_stokes_orientation_and_CS_symplectic_match"]
    assert ori["stokes_3d_d1F_d2A_identity_residual"] == "0"
    assert ori["su2_commutator_errors"] == 0
    assert ori["gauss_constraint_C_S_on_plus_S"] == "-1/(8*pi*G*alpha_H*gamma)"
    assert ori["gauss_constraint_C_S_on_dM"] == "1/(8*pi*G*alpha_H*gamma)"
    assert ori["all_conventions_exact_ratio_1"] is True

    # F4.2: Real-gamma 4D Lorentzian de Sitter bulk Kodama retraction theorem
    ds_thm = ph["de_sitter_4d_cartan_kodama_scope_theorem"]
    assert ds_thm["real_gamma_bulk_lorentzian_kodama_valid"] is False
    assert ds_thm["closed_S3_all_3_components_equal_and_offdiag_zero"] is True
    assert ds_thm["flat_FLRW_all_3_components_equal_and_offdiag_zero"] is True
    assert ds_thm["closed_S3_vs_minus_H2_1_minus_1plusg2_tanh2_err"] == "0"
    assert ds_thm["flat_FLRW_vs_plus_gamma2_H2_err"] == "0"
    assert ds_thm["closed_S3_at_selfdual_gamma_I"] == "-H**2"
    assert ds_thm["flat_FLRW_at_selfdual_gamma_I"] == "-H**2"
    assert ds_thm["closed_S3_at_t0_throat"] == "-H**2"
    assert abs(ds_thm["real_gamma0_closed_S3_rel_err_at_Ht1"] - 0.6235929185) < 1e-6
    assert abs(ds_thm["real_gamma0_flat_FLRW_rel_err_sign_flip"] - 1.0751126428) < 1e-6


def test_f45_f47_noncircular_goldman_50digit_immirzi_and_full_dp_disclosure(
    persisted_results: dict[str, Any],
) -> None:
    """Fixes F4.5 & F4.7: Non-circular continuous Goldman polytope across all 16 M_{0,4} cases,
    explicit classical vs imported CS/WZW ledger, 50-digit Immirzi checks, and full DP
    free-fit + fixed-slope + discretization-shift disclosure.
    """
    cs = persisted_results["part3b_cs_quantization_and_immirzi"]
    gp = cs["cp1_4puncture_continuous_goldman_polytope"]
    assert len(gp) == 16
    for row in gp:
        assert row["exact_all_three_match"] is True
        assert row["goldman_theta_max"] >= row["goldman_theta_min"] - 1e-12
        # Verify continuous Goldman formula directly without discrete j_mids!
        k = row["level_k"]
        phis = [math.pi * tj / k for tj in row["spins_2j"]]
        th_min = max(abs(phis[0] - phis[1]), abs(phis[2] - phis[3]))
        th_max = min(phis[0] + phis[1], 2 * math.pi - phis[0] - phis[1], phis[2] + phis[3], 2 * math.pi - phis[2] - phis[3])
        assert abs(row["goldman_vol_over_2pi"] - (k / (2 * math.pi)) * (th_max - th_min)) < 1e-12

    ledger = cs["classical_palatini_holst_vs_imported_cs_wzw_ledger"]
    assert len(ledger["derived_from_classical_4D_Palatini_Holst_plus_horizon"]) >= 4
    assert len(ledger["imported_external_SU2k_CS_and_WZW_quantization_theorems"]) >= 4

    # 50-digit Immirzi roots & direct non-circular residual substitution
    imm = cs["immirzi_asymptotic_exact"]
    g_enp = imm["ENP_SU2_multiplet_2jplus1_gamma0"]
    g_dlm = imm["DLM_U1_projected_m_pm_j_gamma0"]
    assert imm["truncation_err_300_vs_600"] == 0.0
    assert abs(g_enp - 0.27406685823283) < 1e-12
    assert abs(g_dlm - 0.23753295796592) < 1e-12
    res_enp = sum((tj + 1) * math.exp(-2.0 * math.pi * g_enp * math.sqrt(0.5 * tj * (0.5 * tj + 1.0))) for tj in range(1, 200)) - 1.0
    res_dlm = sum(2.0 * math.exp(-2.0 * math.pi * g_dlm * math.sqrt(0.5 * tj * (0.5 * tj + 1.0))) for tj in range(1, 200)) - 1.0
    assert abs(res_enp) < 1e-13
    assert abs(res_dlm) < 1e-13

    # Fix F4.7: Both free-fit and fixed-slope log coefficients + discretization shift disclosed!
    dp = cs["exact_microcanonical_dp_verification"]
    for k in (3, 4, 5, 6):
        v = dp["verlinde_uq_finite_k"][f"k_{k}"]
        assert v["rel_err_dp_vs_discretized_saddle"] < 1e-3
        assert abs(v["subleading_log_coeff_fixed_slope"]) < 0.03
        assert abs(v["subleading_log_coeff_free_fit"]) < 0.25
        assert v["discretization_shift_rel_vs_continuum"] > 0.0
    assert dp["verlinde_uq_finite_k"]["k_3"]["discretization_shift_rel_vs_continuum"] > 0.005

    su2 = dp["su2_full_intertwiner_J0"]
    assert su2["rel_err_dp_vs_discretized_saddle"] < 5e-3
    assert abs(su2["subleading_log_coeff_fixed_slope"] + 1.5) < 0.03
    assert abs(su2["subleading_log_coeff_free_fit"] + 1.5) < 0.15

    u1 = dp["u1_dlm_m_pm_j_M0"]
    assert u1["rel_err_dp_vs_discretized_saddle"] < 5e-3
    assert abs(u1["subleading_log_coeff_fixed_slope"] + 0.5) < 0.03
    assert abs(u1["subleading_log_coeff_free_fit"] + 0.5) < 0.10


def test_f52_all_12_adversarial_tampers_fail_loudly(persisted_results: dict[str, Any]) -> None:
    """Fix F5.2: Confirm ALL 12 honest adversarial tampers (T1-T8 fixed + RT1-RT4) fail loudly."""
    p3c = persisted_results["part3c_adversarial_tampers"]
    assert p3c["n_tampers"] == 12
    assert p3c["all_tampers_detected"] is True
    tp = p3c["tampers"]

    assert tp["T1_wrong_sign_gamma"]["tampered_k_ENP"] < -100.0
    assert tp["T1_wrong_sign_gamma"]["tampered_saddle_partial_sum_j_le_3"] > 1000.0
    assert tp["T2_wrong_sign_Lambda"]["tampered_k_static_dS"] < -100.0
    assert tp["T3_non_braid_invariant_H_perturbation"]["untampered_max_comm_err"] < 1e-13
    assert tp["T3_non_braid_invariant_H_perturbation"]["tampered_max_comm_err"] > 0.30
    assert tp["T4_non_yang_baxter_corrupted_R"]["phase_tampered_yang_baxter_err"] > 0.40
    assert tp["T4_non_yang_baxter_corrupted_R"]["phase_tampered_spherical_err"] > 1.0
    assert tp["T4_non_yang_baxter_corrupted_R"]["sign_tampered_hexagon_err"] > 1.40
    assert tp["T5_corrupted_verlinde_saddle"]["rel_err_unweighted"] > 0.40
    assert tp["T5_corrupted_verlinde_saddle"]["rel_err_j_half_only"] > 0.50
    assert tp["T6_naive_euclidean_metric_breaks_Gq_unitarity"]["naive_eucl_R4_unitarity_defect_k3"] > 0.40
    assert tp["T6_naive_euclidean_metric_breaks_Gq_unitarity"]["naive_Re_P0_min_eig_k3"] < -0.10
    assert abs(tp["T7_uncompensated_factor2_CS_convention"]["tampered_omega_S_over_omega_CS_ratio"] - 0.5) < 1e-12

    # Fixed T8: isolated X_q channel slope flip (-2.00 -> -1.00) + 800x increase + Omega_c collapse!
    t8 = tp["T8_fixed_O1_stiffness_isolated_Xq_channel_and_Omega_c"]
    assert abs(t8["pure_Xq_extensive_slope"] + 2.0) < 0.02
    assert abs(t8["pure_Xq_fixed_O1_slope"] + 1.0) < 0.02
    assert t8["pure_Xq_slope_flip_delta"] > 0.95
    assert t8["pure_Xq_fixed_strictly_larger_at_all_A"] is True
    assert t8["pure_Xq_fixed_over_ext_ratio_at_A6400"] > 750.0
    assert t8["klt_omega_c_collapse_ratio"] < 1e-3

    # New RT1-RT4!
    rt1 = tp["RT1_positive_gamma_ge_1_kerr_schild_pole_and_sign_flip"]
    assert rt1["alpha_H_ENP_at_gamma_eq_1_is_zero"] is True
    assert rt1["k_ENP_at_gamma_1p5_A1000"] < -42.0

    rt2 = tp["RT2_painleve_gullstrand_c1_negative_k_all_real_gamma"]
    assert rt2["k_PG_at_gamma0_A1000"] < -1900.0
    assert rt2["k_PG_at_gamma0p1_A1000"] < -30000.0

    rt3 = tp["RT3_real_gamma_4d_deSitter_bulk_kodama_falsification"]
    assert rt3["closed_S3_dS_rel_err_at_Ht1"] > 0.62
    assert rt3["flat_FLRW_dS_rel_err_sign_flip"] > 1.07

    rt4 = tp["RT4_strictly_krein_self_adjoint_indefinite_metric_breaks_OS"]
    assert rt4["G_krein_min_eig"] < -0.5
    assert rt4["G_krein_H_self_adjoint_err"] < 1e-14
    assert rt4["G_krein_os_gram_min_eig"] < -1.5


def test_f51_tightened_postulates_redteam_ledger_and_overall_pass(
    persisted_results: dict[str, Any],
) -> None:
    """Fix F5.1 & schema contract: top-level overall_pass=True, all 12 redteam_fixes mapped
    to FIXED with proof_values, tightened P3 with c^2(1+gamma^2)<1, and strict regulator guard.
    """
    assert persisted_results["schema"] == "wave5_track3_braid_corner_cs_curated_v2"
    assert persisted_results["origin_main_ref_commit"] == "99f2ea6372c94074679ebbad6c190b5ede36b7d3"
    assert persisted_results["overall_pass"] is True
    assert persisted_results["verdicts"]["overall_pass"] is True
    assert all(v is True for v in persisted_results["verdicts"].values())

    fixes = persisted_results["redteam_fixes"]
    assert set(fixes.keys()) == set(EXPECTED_REDTEAM_IDS)
    for fid in EXPECTED_REDTEAM_IDS:
        assert fixes[fid]["status"] == "FIXED"
        assert isinstance(fixes[fid]["proof_values"], dict) and len(fixes[fid]["proof_values"]) > 0

    post = persisted_results["part3b_minimal_irreducible_postulates_theorem"]
    guard = post["strict_regulator_separation_guard"]
    assert "S_FSG" in guard
    assert "S_redTT" in guard
    assert "Pauli-Villars" in guard
    assert len(post["derived_classically_from_4D_Palatini_Holst_GR_plus_horizon"]) >= 4
    assert len(post["imported_SU2k_CS_WZW_quantization_and_verified_dynamics_scope"]) >= 4
    assert len(post["strictly_irreducible_quantum_kinematic_postulates_remaining"]) == 4
    assert "c^2(1+gamma^2) < 1" in post["strictly_irreducible_quantum_kinematic_postulates_remaining"][2]
    assert "modal" not in sys.modules
