#!/usr/bin/env python3
"""Local-CPU pytest verification suite for Wave 5 Track 1 Curated:
Unified Action, Exact Boundary Flux & Pure-GR Cavity HMC.

Executes 100% locally on CPU with ZERO Modal/GPU launches, ZERO Modal imports,
and ZERO network calls. Explicitly verifies all 8 Red-Team remediation fixes (F1-F8)
against both live numerical/symbolic primitives and persisted production results.
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import ast
import json
import math
from pathlib import Path

import numpy as np
import pytest
from numpy.polynomial.hermite import hermgauss

TRACK_DIR = Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import unified_action_hmc_curated_lab as lab

RESULTS_PATH = TRACK_DIR / "results_unified_action_hmc_curated.json"
SCRIPT_PATH = TRACK_DIR / "unified_action_hmc_curated_lab.py"


@pytest.fixture(scope="module")
def prod_results() -> dict:
    assert RESULTS_PATH.is_file(), f"Missing curated production dataset: {RESULTS_PATH}"
    return json.loads(RESULTS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def solver() -> lab.AxisymEB2CavitySolver:
    return lab.AxisymEB2CavitySolver(D_max=18, L_max=12, D_york=12, Qr=40, Qth=28)


# -----------------------------------------------------------------------------
# 0. Strict Compute Gating, Full-AST Modal Hygiene (F6), Provenance & Ledger
# -----------------------------------------------------------------------------


def test_f6_full_ast_modal_strictly_gated_and_clean():
    """Verify via full-AST walk that Modal is never imported outside _run_on_modal,
    is never loaded during pytest, uses serialized=True + dynamic Python version +
    MODAL_PROFILE='ricfulop', and contains zero exec() pickling bugs (Fix F6)."""
    assert "modal" not in sys.modules, "modal must not be imported during local CPU pytest"

    # Also verify this test suite itself contains zero modal imports
    test_tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    for node in ast.walk(test_tree):
        if isinstance(node, ast.Import):
            assert all(a.name != "modal" for a in node.names)
        if isinstance(node, ast.ImportFrom):
            assert (node.module or "").split(".")[0] != "modal"

    src = SCRIPT_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)

    # 1. Zero top-level modal imports
    for node in tree.body:
        if isinstance(node, ast.Import):
            assert all(a.name.split(".")[0] != "modal" for a in node.names), "Top-level modal import found"
        if isinstance(node, ast.ImportFrom):
            assert (node.module or "").split(".")[0] != "modal", "Top-level modal from-import found"

    # 2. Full-AST walk: every modal import anywhere in the file must live solely inside _run_on_modal
    modal_scopes: list[str] = []
    modal_fn_node: ast.FunctionDef | None = None
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            if node.name == "_run_on_modal":
                modal_fn_node = node
            for sub in ast.walk(node):
                if isinstance(sub, ast.Import) and any(a.name.split(".")[0] == "modal" for a in sub.names):
                    modal_scopes.append(node.name)
                if isinstance(sub, ast.ImportFrom) and (sub.module or "").split(".")[0] == "modal":
                    modal_scopes.append(node.name)
    assert modal_scopes == ["_run_on_modal"], f"Unexpected modal import scopes: {modal_scopes}"
    assert modal_fn_node is not None

    # 3. Verify _run_on_modal uses serialized=True, dynamic Python version, MODAL_PROFILE='ricfulop', and zero exec()
    fn_src = ast.get_source_segment(src, modal_fn_node) or ""
    assert "MODAL_PROFILE" in fn_src and "ricfulop" in fn_src
    assert 'python_version="3.12"' not in fn_src, "Hardcoded Python 3.12 mismatch still present"
    assert "sys.version_info.major" in fn_src and "sys.version_info.minor" in fn_src
    has_serialized_true = False
    for sub in ast.walk(modal_fn_node):
        if isinstance(sub, ast.Call):
            if isinstance(sub.func, ast.Name) and sub.func.id == "exec":
                raise AssertionError("exec() inside _run_on_modal causes ProcessPoolExecutor PicklingError")
            if isinstance(sub.func, ast.Attribute) and sub.func.attr == "function":
                for kw in sub.keywords:
                    if kw.arg == "serialized" and isinstance(kw.value, ast.Constant) and kw.value.value is True:
                        has_serialized_true = True
    assert has_serialized_true, "_run_on_modal @app.function must specify serialized=True"
    assert "modal" not in sys.modules


def test_regulator_separation_provenance_and_8_item_redteam_ledger(prod_results: dict):
    """Verify strict R0-R4 regulator non-equivalence, origin/main baseline, top-level
    overall_pass=True, and complete 8-item redteam_fixes ledger F1..F8 -> FIXED."""
    assert prod_results["schema"] == "wave5_track1_unified_action_hmc_curated_v1"
    assert prod_results["overall_pass"] is True
    assert prod_results["verdicts"]["overall_pass"] is True

    meta = prod_results["meta"]
    assert meta["origin_main_commit"] == "99f2ea6372c94074679ebbad6c190b5ede36b7d3"
    assert meta["gpu_or_modal_launched"] is False
    reg = meta["regulator_separation"]
    for key in (
        "R0_paper1_S_FSG",
        "R1_paper1_PR22_S_redTT_HMC",
        "R2_paper2_wave3_3d_cutoff",
        "R3_paper2_wave4_PV_EFT",
        "R4_explore_24h_qg_campaign",
    ):
        assert key in reg and len(reg[key]) > 20
    assert "Retired falsified no-go" in reg["R0_paper1_S_FSG"]
    assert "4 M_PV^2" in reg["R3_paper2_wave4_PV_EFT"]

    fixes = prod_results["redteam_fixes"]
    assert set(fixes.keys()) == {f"F{i}" for i in range(1, 9)}
    for fid in (f"F{i}" for i in range(1, 9)):
        assert fixes[fid]["status"] == "FIXED", f"{fid} not FIXED: {fixes[fid]}"
        assert isinstance(fixes[fid]["measured_proof"], dict) and len(fixes[fid]["measured_proof"]) >= 3


# -----------------------------------------------------------------------------
# 1A. Fix F1 (Exact U_q(sl_2)_k Coproduct & Star-Unitarity) & Fix F5 (Both Parities + n_lad)
# -----------------------------------------------------------------------------


def test_f1_live_exact_uq_coproduct_and_star_unitarity():
    """Live exact algebraic verification of all 4 U_q(sl_2)_k identities (< 1e-14)
    and exact Wenzl-Kirillov G_q min eigenvalues for k in {3, 4} (Fix F1)."""
    expected_min_eigs = {3: 0.5611358956045254, 4: 0.61721744772789}
    for k_lvl, exp_min in expected_min_eigs.items():
        uq = lab.build_uq_half_cell_metric_and_projector(k_lvl)
        assert uq["alg_comm_err"] < 1e-14, f"k={k_lvl} [J_+, J_-] - [2J_z]_q err = {uq['alg_comm_err']}"
        assert uq["singlet_annihil_err"] < 1e-14, f"k={k_lvl} J_pm |s_q> err = {uq['singlet_annihil_err']}"
        assert uq["P0_comm_Jp_err"] < 1e-14, f"k={k_lvl} [P_0, J_pm] err = {uq['P0_comm_Jp_err']}"
        assert uq["star_unitarity_err"] < 1e-14, f"k={k_lvl} J_+^(dag G_q) - J_- err = {uq['star_unitarity_err']}"
        assert abs(uq["gq_min_eig"] - exp_min) < 1e-6, f"k={k_lvl} G_q min eig {uq['gq_min_eig']} vs {exp_min}"
        assert uq["O_edge_sa_err"] < 1e-14
        assert uq["O_edge_singlet_exp"] < 1e-14
        assert uq["O_edge_singlet_triplet_me"] > 1.0


def test_live_dtn_flux_matches_3rd_order_fd_at_p_nonzero(solver: lab.AxisymEB2CavitySolver):
    """Live PDE check: exact spectral DtN radial flux -d_r psi|_{r=1}(theta) matches 3rd-order
    O(h^3) one-sided FD and stays strictly positive on S^2 at a genuine 2D p != 0 point."""
    th = np.linspace(0.1, math.pi - 0.1, 11)
    mu = np.cos(th)
    bg = solver.background_data(0.5, 0.4)
    yk = solver.solve_york_gram(bg, active_modes=(0, 1))
    sol = solver.solve_qp_from_bg(bg, yk, np.array([1.2, -0.9]))
    assert sol["converged"] and sol["res"] < 1e-9
    fl = solver.extract_dtn_flux(sol["u"], mu_arr=mu)
    h = 1e-4
    u1 = solver.eval_u_at(sol["u"], 1.0 - h, mu)
    u2 = solver.eval_u_at(sol["u"], 1.0 - 2.0 * h, mu)
    u3 = solver.eval_u_at(sol["u"], 1.0 - 3.0 * h, mu)
    fd = (18.0 * u1 - 9.0 * u2 + 2.0 * u3) / (6.0 * h)
    rel_err = float(np.max(np.abs(fl["profile"] - fd)) / np.max(np.abs(fl["profile"])))
    assert rel_err < 1e-7
    assert float(np.min(fl["profile"])) > 0.0
    assert abs(fl["Phi_2"]) > 0.1


def test_part1a_f1_f5_full_parity_gq_unitarity_and_nlad_convergence(prod_results: dict):
    """Verify persisted Part 1A: exact F1 U_q norms & raw expm unitarity/OS positivity,
    F5 full-parity (even + odd) O(l_P^2 / A_*) decoupling, adaptive n_lad >= 48, and
    independent hi-res PDE cross-check."""
    p1a = prod_results["part1a_exact_boundary_flux"]
    assert p1a["zero_Wgr_surrogate"] is True
    assert p1a["full_parity_even_and_odd_included"] is True
    assert p1a["parity_block_diagonality_err"] < 1e-12
    assert p1a["max_dtn_3rd_order_FD_rel_err"] < 1e-7
    assert p1a["max_indep_hires_H_BY_rel_diff"] < 1e-5
    assert p1a["all_pointwise_flux_positive"] is True

    # Both even and odd states explicitly tagged in bulk subspace and bare 4D Weyl gaps
    parities_present = {s["B_parity"] for s in p1a["bulk_subspace_states_tagged"]}
    assert parities_present == {"even", "odd"}
    assert abs(p1a["bare_gaps_4d_weyl"]["gap1_even"] - 1.80745) < 5e-4
    assert abs(p1a["bare_gaps_4d_weyl"]["gap2_odd"] - 2.31133) < 5e-4

    # Exact U_q(sl_2)_k F1 + G_q unitarity & OS checks for k in {3, 4}
    for key, exp_min in (("Uq_k3_exact_DtN_Gq", 0.5611359), ("Uq_k4_exact_DtN_Gq", 0.6172174)):
        m = p1a["coupled_Uq_exact_DtN_models"][key]
        assert abs(m["uq_gq_min_eig"] - exp_min) < 1e-5
        assert m["uq_alg_comm_err"] < 1e-14
        assert m["uq_singlet_annihil_err"] < 1e-14
        assert m["uq_P0_comm_Jp_err"] < 1e-14
        assert m["uq_star_unitarity_err"] < 1e-14
        assert m["H_G_sa_rel_err"] < 1e-13
        assert m["max_G_unitarity_err"] < 1e-13
        assert m["max_semigroup_err"] < 1e-13
        assert m["max_wick_err"] < 1e-13
        assert m["os_vacuum_min_eig"] >= -1e-13
        assert m["os_thermal_min_eig"] >= -1e-13
        raw = m["raw_unsymmetrized_check"]
        assert raw["G_sa_direct_err"] < 1e-13
        assert raw["max_imag_eval"] < 1e-13
        assert raw["raw_expm_G_unitarity_err"] < 1e-11
        assert raw["raw_expm_os_min_eig"] >= -1e-13

    # F5 adaptive n_lad >= 48 & elimination of R_*=1 truncation artifact
    assert p1a["R1_nlad_convergence_audit"]["truncation_sign_flip_eliminated"] is True
    for row in p1a["R_star_decoupling_scan"]:
        assert row["n_lad"] >= 48
        assert row["signed_gap1_even_rel_err"] < 0.0
        assert row["signed_gap2_odd_rel_err"] < 0.0
        assert row["signed_gap3_even_rel_err"] < 0.0
        assert {st["B_parity"] for st in row["lowest_5_tagged_states"]} == {"even", "odd"}

    exp = p1a["fitted_asymptotic_exponents"]
    assert abs(exp["gap1_even_rel_err_vs_A_over_lP2_slope"] - (-1.0)) < 0.05
    assert abs(exp["gap2_odd_rel_err_vs_A_over_lP2_slope"] - (-1.0)) < 0.05
    assert abs(exp["physical_DtN_flux_coupling_vs_R_slope"] - (-1.0)) < 1e-6


# -----------------------------------------------------------------------------
# 1B. Full Non-Quadratic 2D Lichnerowicz-York PDE & Exact 2D Weyl Quantization
# -----------------------------------------------------------------------------


def test_live_laguerre_wigner_weyl_identity_exact():
    """Live check: 1D Laguerre-Wigner kernel reproduces exact Fock Weyl ordering for q^2 p^2 and p^4."""
    hbar = 0.25
    w = 8.346656
    sq = math.sqrt(2.0 * hbar / w)
    sp_w = hbar / sq
    N_H = 8
    tg, wg = hermgauss(30)
    q_gh, wq = tg * sq, wg * np.exp(tg * tg) * sq
    p_gh, wp = tg * sp_w, wg * np.exp(tg * tg) * sp_w
    W = lab.build_wigner_1d(N_H, q_gh, p_gh, sq, hbar)
    Q, P = np.meshgrid(q_gh, p_gh, indexing="ij")
    a = np.diag(np.sqrt(np.arange(1, N_H, dtype=float)), k=1)
    ad = a.T
    qf = (sq / math.sqrt(2.0)) * (a + ad)
    pf = (1j * sp_w / math.sqrt(2.0)) * (ad - a)
    got_q2p2 = np.einsum("nmqp,qp,q,p->nm", W, (Q**2) * (P**2), wq, wp)
    ref_q2p2 = 0.25 * (qf @ qf @ pf @ pf + 2.0 * pf @ qf @ qf @ pf + pf @ pf @ qf @ qf)
    got_p4 = np.einsum("nmqp,qp,q,p->nm", W, P**4, wq, wp)
    ref_p4 = np.linalg.matrix_power(pf, 4)
    assert float(np.max(np.abs(got_q2p2[:5, :5] - ref_q2p2[:5, :5]))) < 1e-13
    assert float(np.max(np.abs(got_p4[:5, :5] - ref_p4[:5, :5]))) < 1e-12


def test_part1b_2d_nonquadratic_convergence_wave4_and_rspt(prod_results: dict):
    p1b = prod_results["part1b_nonquadratic_2d_pde"]
    assert p1b["exact_2d_parity_err"] < 1e-12
    assert p1b["genuine_cross_momentum_EB_split"] > 0.05
    ell = p1b["elliptic_pde_convergence"]
    assert len(ell) >= 4
    assert ell[-1]["H_bdy_vs_H_BY_rel"] < 5e-5
    d4 = p1b["direct_4d_pde_weyl"]
    assert d4["max_newton_res"] < 1e-8
    assert d4["max_york_orth"] < 1e-11
    assert 1.40 < d4["max_corner_rho"] < p1b["yamabe_domain"]["R_bdy_min"]

    conv = p1b["basis_convergence_D14_D18_D22"]
    assert [(r["D_2d"], r["N_basis"], r["dim_even"], r["dim_odd"]) for r in conv] == [
        (14, 120, 64, 56),
        (18, 190, 100, 90),
        (22, 276, 144, 132),
    ]
    assert conv[0]["nonquad_weyl_E0"] > conv[1]["nonquad_weyl_E0"] > conv[2]["nonquad_weyl_E0"]
    w4 = p1b["wave4_benchmark_comparison"]
    assert w4["quad_D22_rel_diff"] < 1e-6
    assert abs(w4["wave4_calibrated_nonquad_E0"] - 2.211679426611364) < 1e-12
    assert abs(w4["our_true_2d_nonquad_D22_E0"] - d4["E0_direct_weak"]) / d4["E0_direct_weak"] < 2e-3
    rich = p1b["weak_coupling_rs_pt"]["richardson_extrapolation"]
    assert rich["rel_err_00"] < 0.002 and rich["rel_err_10"] < 0.002 and rich["rel_err_01"] < 0.002


# -----------------------------------------------------------------------------
# 1C. Zero-Q^7 Pure-GR HMC, Exact 2D Transfer-Operator OS Positivity & Both Stelle Controls
# -----------------------------------------------------------------------------


def test_part1c_zero_q7_hmc_transfer_operator_os_and_both_stelle_controls(prod_results: dict):
    # AST verification: zero **7 stabilizer inside PureGRYamabeAction
    src = SCRIPT_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    cls_node = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "PureGRYamabeAction")
    has_q7 = any(
        isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and isinstance(n.right, ast.Constant) and n.right.value in (6, 7, 8)
        for n in ast.walk(cls_node)
    )
    assert not has_q7, "PureGRYamabeAction must contain ZERO Q^7 or polynomial stabilizer"

    p1c = prod_results["part1c_pure_gr_hmc"]
    assert p1c["zero_Q7_stabilizer"] is True
    assert p1c["action_parameters"]["analytic_vs_FD_grad_rel_err"] < 1e-8
    assert p1c["strong_field_yamabe_wall_audit"]["method"] == "2d_classical_metropolis_walk_on_exp_minus_beta_V_BY"

    # Fix F8: Exact 2D Hermite transfer-operator OS positivity (0 negative eigenvalues!)
    top = p1c["exact_2d_transfer_operator_OS_audit"]
    assert top["all_strictly_psd_zero_neg_evals"] is True
    for k_top in ("NH8_full", "NH10_full", "NH12_full"):
        assert top[k_top]["n_neg_evals"] == 0
        assert top[k_top]["strictly_psd"] is True
        assert top[k_top]["lam_min"] > 0.0
        assert top[k_top]["herm_asym"] < 1e-14
    assert top["gap1_rel_diff_vs_4d_weyl"] < 1e-3
    assert top["gap2_rel_diff_vs_4d_weyl"] < 2e-3

    # Production HMC ensemble diagnostics
    gr = p1c["pure_gr_hmc"]
    assert gr["acceptance_rate"] > 0.70
    sd = gr["schwinger_dyson"]
    assert abs(sd["E_mean"] - 1.0) <= 0.003 and abs(sd["B_mean"] - 1.0) <= 0.003
    assert gr["convergence_diagnostics"]["max_split_Rhat"] <= 1.01
    assert gr["convergence_diagnostics"]["min_ess"] >= 1000.0
    chE, chB = gr["channel_E_gap1_and_OS"], gr["channel_B_gap2_and_OS"]
    assert abs(chE["z_vs_exact_2d"]) <= 2.5 and abs(chB["z_vs_exact_2d"]) <= 2.5
    assert chE["os_heldout_witness_z"] > -2.5 and chB["os_heldout_witness_z"] > -2.5

    # Fix F8: BOTH Lee-Wick (m_g=12) AND real-pole Ostrogradsky (m_g=25) Stelle R^2 controls!
    st12 = p1c["stelle_R2_lee_wick_control_mg12"]
    assert st12["pole_regime"] == "complex_conjugate_Lee_Wick"
    assert st12["rejected_above_15sigma"] is True
    assert st12["os_heldout_witness_E_z_sigma"] < -15.0 and st12["os_heldout_witness_B_z_sigma"] < -15.0

    st25 = p1c["stelle_R2_real_ostrogradsky_control_mg25"]
    assert st25["pole_regime"] == "real_Ostrogradsky_ghost"
    assert st25["rejected_above_5sigma"] is True
    assert st25["os_heldout_witness_E_z_sigma"] < -5.0 and st25["os_heldout_witness_B_z_sigma"] < -5.0
    assert st25["hankel_E_min_eig"] < 0.0


# -----------------------------------------------------------------------------
# 1D. Fixes F2 (True Non-Minimal alpha_gf + AT7), F3 (Signed Anisotropic 3D Poisson),
#     F4 (Non-Circular AT5), F7 (Spin-2 4-Pt All-Plus), & F8 (Symbolic SymPy + Direct AT8)
# -----------------------------------------------------------------------------


def test_f2_live_true_nonminimal_alpha_gf_and_ast_cleanup():
    """Verify AST uses flags inside build_background_operators, deletes dead dLam_cav_shift,
    and live exact non-minimal Delta^{(2)}_alpha satisfies 1-pt, Pi(0), Ward, and true off-shell shifts (Fix F2)."""
    src = SCRIPT_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert not any(
        isinstance(n, ast.Name) and n.id == "dLam_cav_shift" for n in ast.walk(tree)
    ), "Dead dLam_cav_shift variable must be deleted from AST"
    bbo = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "build_background_operators")
    flags_loads = [n for n in ast.walk(bbo) if isinstance(n, ast.Name) and n.id == "flags" and isinstance(n.ctx, ast.Load)]
    assert len(flags_loads) >= 2, "flags must be genuinely used inside build_background_operators"

    k_sp = np.array([0.7, 1.3, -0.9, 0.5])
    kc_sp = lab.ETA @ k_sp
    H_diff = np.outer(kc_sp, np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128)) + np.outer(
        np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128), kc_sp
    )
    r_ref = lab.eval_1pt_and_2pt_unified(k_sp, lab.B10[0], lab.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05)
    expected_shifts = {0.5: 0.260301, 1.0: 0.0, 1.5: 0.623760}
    for alpha_gf, exp_sh in expected_shifts.items():
        fl = lab.CovariantActionFlags(alpha_gf=alpha_gf)
        rk0 = lab.eval_1pt_and_2pt_unified(np.zeros(4), lab.B10[0], lab.B10[0], M_pv=10.0, pv_order=5, m_ir=0.05, flags=fl)
        rw2 = lab.eval_1pt_and_2pt_unified(k_sp, H_diff, lab.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05, flags=fl)
        roff = lab.eval_1pt_and_2pt_unified(k_sp, lab.B10[0], lab.B10[5], M_pv=10.0, pv_order=5, m_ir=0.05, flags=fl)
        assert abs(rk0["iG1_ren"]) <= 1e-10
        assert abs(rk0["iG2_ren"]) <= 1e-9
        assert abs(rw2["iG2_ren"]) / abs(r_ref["iG2_ren"]) <= 1e-12
        assert abs(abs(roff["iG2_ren"] - r_ref["iG2_ren"]) - exp_sh) < 1e-3


def test_f3_live_signed_anisotropic_3d_poisson_vs_direct_lattice():
    """Live signed match (< 1e-3, including sign!) of anisotropic 3D spatial Poisson-Bessel
    against direct 3D discrete momentum lattice sum on scalar tadpole dI_0, temporal tensor
    dI_44 (> 0), spatial tensor dI_xx (< 0), and spatial-momentum bubbles (Fix F3)."""
    lat = lab.verify_anisotropic_poisson_vs_3d_lattice(N_lat=48)
    # Exact signs verified:
    assert lat["dI0_lattice"] > 0.0 and lat["dI0_poisson"] > 0.0
    assert lat["dI44_lattice"] > 0.0 and lat["dI44_poisson"] > 0.0
    assert lat["dIxx_lattice"] < 0.0 and lat["dIxx_poisson"] < 0.0
    assert lat["dB0_lattice"] > 0.0 and lat["dB0_poisson"] > 0.0
    assert lat["dBx_lattice"] < 0.0 and lat["dBx_poisson"] < 0.0
    for key in ("dI0", "dI44", "dIxx", "dB0", "dBx", "dB44", "dBxx"):
        assert lat[f"{key}_signed_rel_err"] < 1e-3, f"Signed mismatch on {key}: {lat}"


def test_f7_f8_live_symbolic_sympy_and_spin2_4pt_all_plus():
    """Live verification of fully symbolic 4-momentum Euclidean & Minkowski SymPy alpha_gf
    theorem (Fix F8) and genuine spin-2 4-pt all-plus integrand with spatial momentum phases (Fix F7)."""
    sym = lab.verify_sympy_alpha_gf_propagator()
    assert sym["fully_symbolic_4mom_l0_l1_l2_l3"] is True
    assert sym["all_identities_proved_both_signatures"] is True
    for sig in ("Euclidean", "Minkowski"):
        assert sym[sig]["K_EH_plus_K_gf_eq_l2_G"] is True
        assert sym[sig]["G_involutive"] is True
        assert sym[sig]["P_long_projector_exact"] is True
        assert sym[sig]["P_long_rank"] == 4
        assert sym[sig]["D_alpha_exact_inverse"] is True

    # Genuine spin-2 4-pt all-plus M_PV=40 continuum deviation (~2.895e-4, NOT 2.83e-7 scalar proxy!)
    r_m40_inf = lab.eval_4pt_all_plus_unified(M_pv=40.0, pv_order=5, R_star=math.inf)
    assert abs(r_m40_inf["rel_dev_from_continuum"] - 0.0002895) < 2e-5
    # Genuine non-zero finite-R_* shifts with spatial phases (NEVER literal 0.0 proxy!)
    r_m40_r4 = lab.eval_4pt_all_plus_unified(M_pv=40.0, pv_order=5, R_star=4.0)
    r_m40_r8 = lab.eval_4pt_all_plus_unified(M_pv=40.0, pv_order=5, R_star=8.0)
    r_m10_r8 = lab.eval_4pt_all_plus_unified(M_pv=10.0, pv_order=5, R_star=8.0)
    assert r_m40_r4["box_finite_cavity_shift"] != 0.0
    assert r_m40_r8["box_finite_cavity_shift"] != 0.0
    assert r_m10_r8["box_finite_cavity_shift"] != 0.0


def test_part1d_f2_f3_f4_f7_f8_persisted_scan_and_8_tampers(prod_results: dict):
    p1d = prod_results["part1d_unified_action_and_tampers"]
    assert "4 M_PV^2" in p1d["uv_validity_caveat"]
    assert p1d["poisson_vs_explicit_3d_lattice_rel_err"] < 1e-3

    # F2 exact non-minimal alpha_gf scan across {0.5, 1.0, 1.5, 2.0}
    a_scan = p1d["alpha_gf_gauge_independence_scan"]
    assert len(a_scan) == 4
    a_map = {r["alpha_gf"]: r for r in a_scan}
    for row in a_scan:
        assert row["iG1_k0_ren_abs"] <= 1e-10
        assert row["Pi_k0_ren_abs"] <= 1e-9
        assert row["onshell_TT_Pi_abs"] <= 1e-9
        assert row["ward_2pt_offshell_rel"] <= 1e-12
    assert abs(a_map[0.5]["offshell_nonRicciFlat_diff_vs_alpha1"] - 0.260301) < 1e-3
    assert abs(a_map[1.5]["offshell_nonRicciFlat_diff_vs_alpha1"] - 0.623760) < 1e-3
    assert abs(a_map[2.0]["offshell_nonRicciFlat_diff_vs_alpha1"] - 1.600742) < 1e-3

    # F7 Wave 4 75-diagram spin-2 all-plus cross-check
    ap75 = p1d["all_plus_spin2_75diag_wave4_crosscheck"]
    assert abs(ap75["M40_rel_dev_from_continuum"] - 0.00028947) < 5e-5
    assert ap75["M40_amp_rel_diff_vs_wave4"] < 1e-4

    # Continuum R_* -> inf match onto Wave 4 covariant_pv_curated
    r_inf = p1d["continuum_R_inf_vs_wave4_covariant_pv"]
    assert r_inf["our_Pi_k0_ren_abs"] < 1e-12
    assert r_inf["our_onshell_TT_abs"] < 1e-12
    assert r_inf["our_ward_2pt_spacelike_rel"] < 1e-11
    assert r_inf["our_dLam_1pt_vs_exact_rel"] < 1e-13

    # Finite-R_* monotonic recovery & non-zero 4-pt cavity shifts for R_* <= 32 at M_pv=10
    fscan = p1d["finite_R_star_recovery_scan"]
    assert fscan[0]["R_star"] == 4.0 and fscan[-1]["R_star"] == "inf"
    assert fscan[0]["Pi_k0_ren_abs"] > fscan[2]["Pi_k0_ren_abs"] > fscan[4]["Pi_k0_ren_abs"]
    assert fscan[-2]["Pi_k0_ren_abs"] < 1e-12
    for row in fscan[:4]:  # R_* = 4, 8, 16, 32 at M_pv=10
        assert row["all_plus_M10_cavity_shift"] != 0.0

    # F8 direct Feynman-parameter quadrature PV unitarity threshold scan
    u_scan = p1d["pv_unitarity_threshold_scan"]
    assert all(r["quad_vs_analytic_diff"] < 1e-10 for r in u_scan)
    assert all(r["unitarity_preserved"] for r in u_scan if r["below_2Mpv_threshold"])
    assert any((not r["unitarity_preserved"]) and r["Im_B0_PV_feynman_quad"] < -0.1 for r in u_scan if not r["below_2Mpv_threshold"])

    # All 8 adversarial tampers fail loudly, including F4 non-circular AT5 and F2 genuine AT7
    assert p1d["n_tampers"] == 8
    assert p1d["all_tampers_failed_loudly"] is True
    for name, rec in p1d["adversarial_tampers"].items():
        assert rec["tamper_failed_loudly"] is True, f"Tamper {name} did not fail loudly: {rec}"

    at5 = p1d["adversarial_tampers"]["AT5_true_SD_detailed_balance_and_measure_tamper"]
    assert at5["AT5a_unadjusted_leapfrog_disable_mh"]["true_SD_E_z_from_1"] > 10.0
    assert max(
        at5["AT5b_omit_measure_true_full_SD"]["true_SD_E_z_from_1"],
        at5["AT5b_omit_measure_true_full_SD"]["true_SD_B_z_from_1"],
    ) > 10.0
    assert at5["noncircularity_control_grad_corrupt1p08_with_exact_MH"]["true_SD_E_z_from_1"] < 3.5

    at7 = p1d["adversarial_tampers"]["AT7_mismatched_alpha_pv_1p0_vs_physical_alpha_gf_1p5"]
    assert at7["tampered_onshell_TT_abs"] > 1.0
    assert at7["tampered_ward_2pt_rel"] > 1e-5
    assert at7["uv_r200_Ward_breakdown_ratio"] > 1e4
    assert "modal" not in sys.modules
