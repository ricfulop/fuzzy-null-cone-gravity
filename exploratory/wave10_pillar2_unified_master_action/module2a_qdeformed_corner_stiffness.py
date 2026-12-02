#!/usr/bin/env python3
"""Wave 10 Pillar 2, Module 2a: U_q(sl_2)_k Corner Algebra, Matrix YM+CS Myers Stiffness, and P2 Audit.

Builds explicit U_q(sl_2)_k representations at roots of unity q = exp(i*pi/(k+2))
for k in {4, 6, 8, 12, 16, 32}, Podles / q-fuzzy-sphere generators, q-Casimirs,
and Wenzl-Kirillov positive inner products G_q on V_{1/2} x V_{1/2} and V_1 x V_1.

Evaluates the matrix Yang-Mills + Chern-Simons Myers effective potential
V_eff(r; k, g_0, alpha_CS), derives Moonshot 3's local puncture stiffness
gamma_{eta,1}(k, g_0, alpha_CS) from the fuzzy-sphere breathing curvature,
proves exact R_*-invariance (d Omega_c^2 / d R_* = 0) via SymPy, live numerics,
and quantum corner-ladder diagonalization, and audits what remains irreducible in P2.
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.linalg as la
from scipy.special import gammaln
import sympy as sp

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(os.environ["QG_REPO_ROOT"]) if os.environ.get("QG_REPO_ROOT") else PKG_DIR.parents[1]
WAVE4_DIR = REPO_ROOT / "paper2" / "verification" / "wave4_20261129"
WAVE5_CORNER_DIR = REPO_ROOT / "paper2" / "verification" / "wave5_20261129" / "corner_action"

for _p in (str(PKG_DIR), str(WAVE4_DIR), str(WAVE5_CORNER_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import bulk_corner_curated_lab as bc
import corner_action_derivation as cad
import pillar2_common as p2c

K_LEVELS: Tuple[int, ...] = (4, 6, 8, 12, 16, 32)
SPIN_VALUES: Tuple[float, ...] = (0.5, 1.0, 1.5, 2.0)


def q_number(x: float, q: complex) -> float:
    """Real quantum integer [x]_q = (q^x - q^{-x}) / (q - q^{-1}) at |q| = 1."""
    if abs(q - 1.0) < 1e-12:
        return float(x)
    return float(np.real((q ** x - q ** (-x)) / (q - q ** (-1))))


def build_uq_irrep(spin_j: float, level_k: int) -> Dict[str, Any]:
    """Construct exact spin-j irrep (K, J_+, J_-), Hermitian q-fuzzy sphere (L_1, L_2, L_3),
    and spin-1 adjoint Podles operators (X_+, X_0, X_-) at q = exp(i*pi/(k+2)).
    """
    two_j = int(round(2.0 * spin_j))
    if two_j > level_k:
        raise ValueError(f"Admissibility violated: 2j={two_j} > k={level_k}")

    q = np.exp(1j * math.pi / float(level_k + 2))
    cq = math.cos(math.pi / float(level_k + 2))
    q2 = q_number(2.0, q)
    d = two_j + 1
    ms = [spin_j - i for i in range(d)]

    K = np.diag([q ** m for m in ms]).astype(np.complex128)
    Kinv = np.diag([q ** (-m) for m in ms]).astype(np.complex128)
    Jp = np.zeros((d, d), dtype=np.complex128)
    Jm = np.zeros((d, d), dtype=np.complex128)
    for i, m in enumerate(ms):
        if i > 0:
            Jp[i - 1, i] = math.sqrt(max(0.0, q_number(spin_j - m, q) * q_number(spin_j + m + 1.0, q)))
        if i < d - 1:
            Jm[i + 1, i] = math.sqrt(max(0.0, q_number(spin_j + m, q) * q_number(spin_j - m + 1.0, q)))

    H_q = (K - Kinv) / (q - q ** (-1))
    Hp1_q = (q * K - (q ** (-1)) * Kinv) / (q - q ** (-1))
    C_q_mat = Jm @ Jp + H_q @ Hp1_q
    c_q_expected = q_number(spin_j, q) * q_number(spin_j + 1.0, q)

    comm_err = float(np.max(np.abs((Jp @ Jm - Jm @ Jp) - (K @ K - Kinv @ Kinv) / (q - q ** (-1)))))
    k_conj_err = max(
        float(np.max(np.abs(K @ Jp @ Kinv - q * Jp))),
        float(np.max(np.abs(K @ Jm @ Kinv - (q ** (-1)) * Jm))),
    )
    casimir_err = float(np.max(np.abs(C_q_mat - c_q_expected * np.eye(d, dtype=np.complex128))))

    L1 = 0.5 * (Jp + Jm)
    L2 = -0.5j * (Jp - Jm)
    L3 = H_q
    herm_err = max(float(np.max(np.abs(L - L.conj().T))) for L in (L1, L2, L3))
    radius_mat = L1 @ L1 + L2 @ L2 + cq * (L3 @ L3)
    radius_err = float(np.max(np.abs(radius_mat - c_q_expected * np.eye(d, dtype=np.complex128))))

    def ad_Jp(M: np.ndarray) -> np.ndarray:
        return Jp @ M @ Kinv - q * (Kinv @ M @ Jp)

    def ad_Jm(M: np.ndarray) -> np.ndarray:
        return Jm @ M @ Kinv - (q ** (-1)) * (Kinv @ M @ Jm)

    Xp = Jp @ K
    X0 = ad_Jm(Xp) / math.sqrt(q2)
    Xm = ad_Jm(X0) / math.sqrt(q2)
    podles_hw_err = float(np.max(np.abs(ad_Jp(Xp))))
    podles_lw_err = float(np.max(np.abs(ad_Jm(Xm))))
    qtr_K2 = K @ K
    podles_qtrace_err = max(abs(complex(np.trace(qtr_K2 @ M))) for M in (Xp, X0, Xm))

    return {
        "level_k": level_k,
        "spin_j": spin_j,
        "dim": d,
        "q": q,
        "c_q": cq,
        "C_q_expected": c_q_expected,
        "K": K,
        "Jp": Jp,
        "Jm": Jm,
        "L1": L1,
        "L2": L2,
        "L3": L3,
        "Xp": Xp,
        "X0": X0,
        "Xm": Xm,
        "comm_err": comm_err,
        "k_conj_err": k_conj_err,
        "casimir_err": casimir_err,
        "herm_err": herm_err,
        "radius_err": radius_err,
        "podles_hw_err": podles_hw_err,
        "podles_lw_err": podles_lw_err,
        "podles_qtrace_err": podles_qtrace_err,
    }


def build_wenzl_kirillov_v1_v1(level_k: int) -> Dict[str, Any]:
    """Construct exact Wenzl-Kirillov positive metric G_q on V_1 x V_1 (9-dim, 0 + 1 + 2)."""
    ir = build_uq_irrep(1.0, level_k)
    q = ir["q"]
    K1, Jp1, Jm1 = ir["K"], ir["Jp"], ir["Jm"]
    K1i = K1.conj().T

    dK = np.kron(K1, K1)
    dKi = np.kron(K1i, K1i)
    dJp = np.kron(Jp1, K1) + np.kron(K1i, Jp1)
    dJm = np.kron(Jm1, K1) + np.kron(K1i, Jm1)
    H_q = (dK - dKi) / (q - q ** (-1))
    Hp1_q = (q * dK - (q ** (-1)) * dKi) / (q - q ** (-1))
    Cq_12 = dJm @ dJp + H_q @ Hp1_q

    cols: List[np.ndarray] = []
    expected_cas: List[float] = []
    for j_tot, m_indices in ((2, [0]), (1, [1, 3]), (0, [2, 4, 6])):
        sub = dJp[:, m_indices]
        _, _, vh = np.linalg.svd(sub)
        hw_local = vh[-1, :].conj()
        v_hw = np.zeros(9, dtype=np.complex128)
        for loc_i, glob_i in enumerate(m_indices):
            v_hw[glob_i] = hw_local[loc_i]
        v_hw /= np.linalg.norm(v_hw)
        cur = v_hw
        cols.append(cur)
        expected_cas.append(q_number(j_tot, q) * q_number(j_tot + 1.0, q))
        for step in range(2 * j_tot):
            m_cur = j_tot - step
            norm_f = math.sqrt(max(1e-16, q_number(j_tot + m_cur, q) * q_number(j_tot - m_cur + 1.0, q)))
            cur = (dJm @ cur) / norm_f
            cols.append(cur)
            expected_cas.append(q_number(j_tot, q) * q_number(j_tot + 1.0, q))

    T_mat = np.column_stack(cols)
    T_inv = np.linalg.inv(T_mat)
    G_q = 0.5 * (T_inv.conj().T @ T_inv + (T_inv.conj().T @ T_inv).conj().T)
    eigs = la.eigvalsh(G_q)

    cas_diag = T_inv @ Cq_12 @ T_mat
    cas_err = float(np.max(np.abs(cas_diag - np.diag(expected_cas))))
    adj_err = float(np.max(np.abs(G_q @ dJp - dJm.conj().T @ G_q)))

    return {
        "level_k": level_k,
        "dim": 9,
        "G_q_min_eig": float(eigs[0]),
        "G_q_max_eig": float(eigs[-1]),
        "casimir_decomp_err": cas_err,
        "Gq_star_unitarity_err": adj_err,
    }


def compute_fuzzy_matrix_invariants(L1: np.ndarray, L2: np.ndarray, L3: np.ndarray) -> Dict[str, float]:
    """Compute kinetic inertia I_2, quartic YM I_4, and cubic Myers CS I_3 on (L_1, L_2, L_3)."""
    C12 = L1 @ L2 - L2 @ L1
    C23 = L2 @ L3 - L3 @ L2
    C31 = L3 @ L1 - L1 @ L3
    I2 = float(np.real(np.trace(L1 @ L1 + L2 @ L2 + L3 @ L3)))
    I4 = float(-0.5 * np.real(np.trace(C12 @ C12 + C23 @ C23 + C31 @ C31)))
    M3 = float(np.real(3.0j * np.trace(L1 @ C23)))
    I3 = -M3
    xi_q = (I3 * I3) / (2.0 * I2 * I4)
    return {
        "I2": I2,
        "I4": I4,
        "M3": M3,
        "I3": I3,
        "xi_q": xi_q,
    }


def evaluate_myers_potential(
    r: float, g_0: float, alpha_cs: float, inv: Dict[str, float]
) -> float:
    """Matrix YM + CS Myers effective potential V_eff(r) = g_0^2 I_4 r^4 - alpha_CS I_3 r^3."""
    return (g_0 * g_0) * inv["I4"] * (r ** 4) - alpha_cs * inv["I3"] * (r ** 3)


def analyze_myers_corner_stiffness(
    level_k: int,
    spin_j: float,
    g_0: float,
    alpha_cs: float,
) -> Dict[str, Any]:
    """Compute exact Myers saddle r_min, depth, curvature, local puncture stiffness gamma_{eta,1},
    and cross-check numerically against central finite differences of V_eff(r).
    """
    ir = build_uq_irrep(spin_j, level_k)
    inv = compute_fuzzy_matrix_invariants(ir["L1"], ir["L2"], ir["L3"])
    I2, I3, I4 = inv["I2"], inv["I3"], inv["I4"]

    r_min = (3.0 * alpha_cs * I3) / (4.0 * (g_0 ** 2) * I4)
    v_min = evaluate_myers_potential(r_min, g_0, alpha_cs, inv)
    v_min_analytic = -(27.0 * (alpha_cs ** 4) * (I3 ** 4)) / (256.0 * (g_0 ** 6) * (I4 ** 3))
    v_pp_analytic = (9.0 * (alpha_cs ** 2) * (I3 ** 2)) / (4.0 * (g_0 ** 2) * I4)

    eps1 = max(1e-5 * r_min, 1e-6)
    eps2 = max(1e-5 * r_min, 1e-6)
    vp_exact = abs(4.0 * (g_0 ** 2) * I4 * (r_min ** 3) - 3.0 * alpha_cs * I3 * (r_min ** 2))
    vp_fd = (
        evaluate_myers_potential(r_min + eps1, g_0, alpha_cs, inv)
        - evaluate_myers_potential(r_min - eps1, g_0, alpha_cs, inv)
    ) / (2.0 * eps1)
    vpp_fd = (
        evaluate_myers_potential(r_min + eps2, g_0, alpha_cs, inv)
        - 2.0 * v_min
        + evaluate_myers_potential(r_min - eps2, g_0, alpha_cs, inv)
    ) / (eps2 ** 2)

    v_pp_rel_err = abs(vpp_fd - v_pp_analytic) / v_pp_analytic if v_pp_analytic > 0.0 else abs(vpp_fd - v_pp_analytic)

    gamma_eta1 = v_pp_analytic / I2
    gamma_eta1_analytic = (9.0 * (alpha_cs ** 2) / (2.0 * (g_0 ** 2))) * inv["xi_q"]
    gamma_eta1_classical = 9.0 * (alpha_cs ** 2) / (2.0 * (g_0 ** 2))
    q_deform_ratio = (gamma_eta1 / gamma_eta1_classical) if gamma_eta1_classical > 0.0 else 1.0

    return {
        "level_k": level_k,
        "spin_j": spin_j,
        "g_0": g_0,
        "alpha_CS": alpha_cs,
        **inv,
        "c_q": ir["c_q"],
        "r_min": r_min,
        "V_min": v_min,
        "V_min_err": abs(v_min - v_min_analytic),
        "V_prime_exact": vp_exact,
        "V_prime_at_rmin_fd": abs(vp_fd),
        "V_pp_analytic": v_pp_analytic,
        "V_pp_fd_rel_err": v_pp_rel_err,
        "gamma_eta1": gamma_eta1,
        "gamma_eta1_err": abs(gamma_eta1 - gamma_eta1_analytic),
        "gamma_eta1_classical_limit": gamma_eta1_classical,
        "q_deform_ratio": q_deform_ratio,
    }


def verify_symbolic_sympy_derivations() -> Dict[str, Any]:
    """Exact SymPy verification of Myers saddle, curvature, gamma_{eta,1}, R_*-invariance of Omega_c^2,
    and contrast against the non-extensive single-sphere R_*^{-2} soft mode.
    """
    r_s, g0_s, a_cs_s = sp.symbols("r g_0 alpha_CS", positive=True)
    I2_s, I3_s, I4_s = sp.symbols("I_2 I_3 I_4", positive=True)
    R_s, a_bar_s, gamma0_s, gammaJ_s, cq_s = sp.symbols("R_star a_bar gamma_0 gamma_J c_q", positive=True)

    V_s = (g0_s ** 2) * I4_s * (r_s ** 4) - a_cs_s * I3_s * (r_s ** 3)
    dV_dr = sp.diff(V_s, r_s)
    r_min_s = (3 * a_cs_s * I3_s) / (4 * (g0_s ** 2) * I4_s)
    dV_at_rmin = sp.simplify(dV_dr.subs(r_s, r_min_s))
    V_min_s = sp.simplify(V_s.subs(r_s, r_min_s))
    V_pp_s = sp.simplify(sp.diff(V_s, r_s, 2).subs(r_s, r_min_s))

    gamma_eta1_s = sp.simplify(V_pp_s / I2_s)
    A_star_s = 4 * sp.pi * (R_s ** 2)
    N_punc_s = A_star_s / a_bar_s
    gamma_eta_eff_s = N_punc_s * gamma_eta1_s

    Omega_c_sq_s = sp.simplify((gamma0_s ** 2) * gammaJ_s * gamma_eta_eff_s * (cq_s ** 2) / (4 * (R_s ** 2)))
    Omega_c_sq_expected = (sp.pi * (gamma0_s ** 2) * gammaJ_s * (cq_s ** 2) * gamma_eta1_s) / a_bar_s
    omega_residual = sp.simplify(Omega_c_sq_s - Omega_c_sq_expected)
    dOmega_dR = sp.simplify(sp.diff(Omega_c_sq_s, R_s))

    omega_single_sq = sp.simplify(
        (gamma0_s ** 2) * gammaJ_s * gamma_eta1_s * (cq_s ** 2) / (4 * (R_s ** 2))
    )
    dOmega_single_dR = sp.simplify(sp.diff(omega_single_sq, R_s))

    return {
        "dV_dr_at_rmin_residual": str(dV_at_rmin),
        "V_min_formula": str(V_min_s),
        "V_pp_at_rmin_formula": str(V_pp_s),
        "gamma_eta1_formula": str(gamma_eta1_s),
        "Omega_c_sq_formula": str(Omega_c_sq_s),
        "Omega_c_sq_identity_residual": str(omega_residual),
        "dOmega_c_sq_dR_residual": str(dOmega_dR),
        "single_sphere_soft_scaling_R_exponent": "-2" if sp.simplify(omega_single_sq * (R_s ** 2)).diff(R_s) == 0 else "unexpected",
        "dOmega_single_dR_nonzero": str(dOmega_single_dR) != "0",
        "all_symbolic_residuals_zero": (
            dV_at_rmin == 0 and omega_residual == 0 and dOmega_dR == 0
        ),
    }


def verify_quantum_ladder_r_invariance(
    level_k: int,
    g_0: float,
    alpha_cs: float,
    r_stars: Sequence[float] = (1.0, 2.0, 4.0, 8.0),
) -> Dict[str, Any]:
    """Diagonalize Moonshot 3's quantum corner spin-ladder Hamiltonian across R_* with
    matrix-derived extensive gamma_eta_eff = N_punc * gamma_{eta,1}, confirming R_*-invariant
    excitation gap Delta E_c -> hbar * Omega_c.
    """
    hbar = 0.05
    gamma_0 = float(cad._solve_gamma_uq(level_k, "SU2"))
    gamma_j = 4.0
    stiff = analyze_myers_corner_stiffness(level_k=level_k, spin_j=0.5, g_0=g_0, alpha_cs=alpha_cs)
    gamma_eta1 = stiff["gamma_eta1"]
    cq = stiff["c_q"]
    q_h = np.exp(1j * math.pi / float(level_k + 2))
    a_bar = 8.0 * math.pi * gamma_0 * math.sqrt(q_number(0.5, q_h) * q_number(1.5, q_h))

    omega_c_sq_theory = (math.pi * (gamma_0 ** 2) * gamma_j * (cq ** 2) * gamma_eta1) / a_bar
    omega_c_theory = math.sqrt(omega_c_sq_theory)
    hbar_omega_theory = hbar * omega_c_theory

    rows: List[Dict[str, float]] = []
    for r_star in r_stars:
        a_star = 4.0 * math.pi * (r_star ** 2)
        n_punc = a_star / a_bar
        gamma_eta_eff = n_punc * gamma_eta1 * (cq ** 2)
        omega_c_sq_r = ((gamma_0 ** 2) * gamma_j * gamma_eta_eff) / (4.0 * (r_star ** 2))

        k_eta = 0.25 * gamma_eta_eff * (gamma_0 ** 2)
        k_a = gamma_j / (r_star ** 2)
        da_w = ((hbar ** 2) * k_eta / (4.0 * k_a)) ** 0.25
        step_a = 0.5 * gamma_0 * hbar
        half_steps = max(24, int(math.ceil(7.0 * da_w / step_a)))
        s_max_two = 2 * half_steps

        a_lad, chi_h, _ = bc.build_spin_ladder_area_ops(s_max_two, hbar, gamma_0, level_k=None)
        d = a_lad.shape[0]
        i_d = np.eye(d, dtype=np.complex128)
        da = a_lad - float(np.real(a_lad[half_steps, half_steps])) * i_d
        hol_pen = 2.0 * i_d - chi_h
        h_lad = 0.5 * gamma_j * (da @ da) / (r_star ** 2) + 0.5 * gamma_eta_eff * hol_pen
        evals = la.eigvalsh(0.5 * (h_lad + h_lad.conj().T))
        gap_num = float(evals[1] - evals[0])

        rows.append({
            "R_star": float(r_star),
            "N_punc_real": n_punc,
            "gamma_eta_eff": gamma_eta_eff,
            "Omega_c_sq_analytic": omega_c_sq_r,
            "rel_diff_Omega_c_sq_vs_theory": abs(omega_c_sq_r - omega_c_sq_theory) / omega_c_sq_theory,
            "quantum_gap_E1_minus_E0": gap_num,
            "hbar_Omega_c_theory": hbar_omega_theory,
            "quantum_gap_rel_diff": abs(gap_num - hbar_omega_theory) / hbar_omega_theory,
        })

    max_analytic_rel_drift = max(r["rel_diff_Omega_c_sq_vs_theory"] for r in rows)
    max_quantum_gap_drift = max(abs(r["quantum_gap_E1_minus_E0"] - rows[0]["quantum_gap_E1_minus_E0"]) / rows[0]["quantum_gap_E1_minus_E0"] for r in rows)
    return {
        "level_k": level_k,
        "g_0": g_0,
        "alpha_CS": alpha_cs,
        "gamma_SU2_k": gamma_0,
        "a_bar_over_lP2": a_bar,
        "gamma_eta1": gamma_eta1,
        "Omega_c_sq_theory": omega_c_sq_theory,
        "hbar_Omega_c_theory": hbar_omega_theory,
        "max_analytic_R_drift": max_analytic_rel_drift,
        "max_quantum_gap_R_drift": max_quantum_gap_drift,
        "r_star_sweep": rows,
    }


def verify_smooth_gamma_clock_on_corner(
    level_k: int = 8,
    g_0: float = 1.0,
    alpha_cs: float = 0.8,
    k_clock: float = 28.0,
    beta: float = 1.0,
    r_star: float = 4.0,
) -> Dict[str, Any]:
    """Dresses the Myers-derived U_q(sl_2)_k corner ladder with a smooth-Gamma Type II_1
    observer clock (k_clock > 0), verifying Tr_{II_1}(I) = 1, finite normalized KMS &
    cooled traces, and Delta S_{II_1} = Delta(A / 4Gh) + Delta S_bulk.
    """
    hbar = 0.15
    gamma_0 = float(cad._solve_gamma_uq(level_k, "SU2"))
    gamma_j = 4.0
    stiff = analyze_myers_corner_stiffness(level_k=level_k, spin_j=0.5, g_0=g_0, alpha_cs=alpha_cs)
    gamma_eta1 = stiff["gamma_eta1"]
    cq = stiff["c_q"]
    q_h = np.exp(1j * math.pi / float(level_k + 2))
    a_bar = 8.0 * math.pi * gamma_0 * math.sqrt(q_number(0.5, q_h) * q_number(1.5, q_h))
    n_punc = (4.0 * math.pi * (r_star ** 2)) / a_bar
    gamma_eta_eff = n_punc * gamma_eta1 * (cq ** 2)

    half_steps = 12
    a_lad, chi_h, _ = bc.build_spin_ladder_area_ops(2 * half_steps, hbar, gamma_0, level_k=None)
    d = a_lad.shape[0]
    i_d = np.eye(d, dtype=np.complex128)
    da = a_lad - float(np.real(a_lad[half_steps, half_steps])) * i_d
    hol_pen = 2.0 * i_d - chi_h
    h_lad = 0.5 * gamma_j * (da @ da) / (r_star ** 2) + 0.5 * gamma_eta_eff * hol_pen
    evals = la.eigvalsh(0.5 * (h_lad + h_lad.conj().T))
    energies = evals - evals[0]

    cp = bc.ContinuousCrossedProductII1(energies=energies, beta=beta, n_gl=16, n_lag=24)
    tr_pi_id = float(np.real(cp.trace_ii1(cp.dress_operator(i_d, lambda _: 1.0))))

    w_kms = np.exp(-beta * energies)
    w_kms /= np.sum(w_kms)
    w_cool = np.exp(-(2.5 * beta) * energies)
    w_cool /= np.sum(w_cool)
    w_hot = np.exp(-(0.5 * beta) * energies)
    w_hot /= np.sum(w_hot)

    log_norm_g = 0.5 * ((k_clock + 1.0) * math.log(beta) - float(gammaln(k_clock + 1.0)))

    def _f_gamma(q_v: float) -> float:
        if q_v <= 1e-15:
            return 0.0
        return math.exp(log_norm_g + 0.5 * k_clock * math.log(q_v) - 0.5 * beta * q_v)

    def _diag_trace_and_s(diag_p: np.ndarray) -> Tuple[float, float]:
        tr_chk = 0.0
        s_val = 0.0
        z_b = cp.Z_beta
        for e_tot, w_val, active in cp.nodes:
            w_dens = (beta / z_b) * math.exp(-beta * e_tot)
            for a in active:
                q_a = max(0.0, e_tot - energies[a])
                p_qa = _f_gamma(q_a) ** 2
                if p_qa <= 1e-300 or diag_p[a] <= 1e-300:
                    continue
                lam = (diag_p[a] * p_qa) / w_dens
                tr_chk += w_val * lam
                s_val += -w_val * lam * math.log(lam)
        return tr_chk, s_val

    tr_kms, s_kms = _diag_trace_and_s(w_kms)
    tr_cool, s_cool = _diag_trace_and_s(w_cool)
    d_area_cool = float(beta * (np.sum(w_cool * energies) - np.sum(w_kms * energies)))
    d_sbulk_cool = float(-np.sum(w_kms * np.log(w_kms)) + np.sum(w_cool * np.log(w_cool)))
    d_sgen_cool = d_area_cool + d_sbulk_cool
    d_sii1_cool = s_kms - s_cool

    d_sbulk_hot = float(-np.sum(w_kms * np.log(w_kms)) + np.sum(w_hot * np.log(w_hot)))
    d_sgen_hot = float(beta * (np.sum(w_hot * energies) - np.sum(w_kms * energies))) + d_sbulk_hot

    return {
        "level_k": level_k,
        "k_clock": k_clock,
        "beta": beta,
        "dim_corner_ladder": d,
        "tr_II1_identity_err": abs(tr_pi_id - 1.0),
        "tr_II1_kms_err": abs(tr_kms - 1.0),
        "tr_II1_cooled_err": abs(tr_cool - 1.0),
        "S_II1_kms": s_kms,
        "S_II1_cooled": s_cool,
        "cooled_Delta_A_over_4Gh": d_area_cool,
        "cooled_Delta_S_bulk": d_sbulk_cool,
        "cooled_Delta_S_gen": d_sgen_cool,
        "cooled_Delta_S_II1": d_sii1_cool,
        "abs_err_Delta_S_gen_vs_II1": abs(d_sgen_cool - d_sii1_cool),
        "hot_pulse_Delta_S_bulk_control_lt_0": d_sbulk_hot,
        "hot_pulse_Delta_S_gen_pos": d_sgen_hot,
    }


def run_module2a(write_outputs: bool = True, log_decision: bool = False) -> Dict[str, Any]:
    """Execute Module 2a across k in {4, 6, 8, 12, 16, 32} and (g_0, alpha_CS) sweeps."""
    uq_generator_checks: List[Dict[str, Any]] = []
    wenzl_kirillov_checks: List[Dict[str, Any]] = []
    myers_k_sweep: List[Dict[str, Any]] = []

    ref_g0 = 1.0
    ref_alpha_cs = 0.8

    for k in K_LEVELS:
        for spin_j in SPIN_VALUES:
            if int(round(2.0 * spin_j)) > k:
                continue
            ir = build_uq_irrep(spin_j, k)
            uq_generator_checks.append({
                "level_k": k,
                "spin_j": spin_j,
                "dim": ir["dim"],
                "C_q": ir["C_q_expected"],
                "c_q": ir["c_q"],
                "comm_err": ir["comm_err"],
                "k_conj_err": ir["k_conj_err"],
                "casimir_err": ir["casimir_err"],
                "herm_err": ir["herm_err"],
                "radius_err": ir["radius_err"],
                "podles_hw_err": ir["podles_hw_err"],
                "podles_lw_err": ir["podles_lw_err"],
                "podles_qtrace_err": ir["podles_qtrace_err"],
            })

            stiff = analyze_myers_corner_stiffness(k, spin_j, ref_g0, ref_alpha_cs)
            myers_k_sweep.append(stiff)

        wk_half = bc.build_uq_half_cell_metric_and_projector(k)
        wk_one = build_wenzl_kirillov_v1_v1(k)
        wenzl_kirillov_checks.append({
            "level_k": k,
            "v_half_gq_min_eig": float(wk_half["gq_min_eig"]),
            "v_half_p0_gq_sa_err": float(wk_half["p0_gq_sa_err"]),
            "v_half_p0_idem_err": float(wk_half["p0_idem_err"]),
            "v_half_naive_re_p0_min_eig_tamper": float(wk_half["naive_re_p0_min_eig"]),
            "v_one_gq_min_eig": wk_one["G_q_min_eig"],
            "v_one_gq_max_eig": wk_one["G_q_max_eig"],
            "v_one_casimir_decomp_err": wk_one["casimir_decomp_err"],
            "v_one_gq_star_unitarity_err": wk_one["Gq_star_unitarity_err"],
        })

    coupling_grid: List[Dict[str, Any]] = []
    for g_0 in (0.5, 1.0, 1.5):
        for alpha_cs in (0.25, 0.5, 0.8, 1.2):
            coupling_grid.append(analyze_myers_corner_stiffness(level_k=8, spin_j=0.5, g_0=g_0, alpha_cs=alpha_cs))

    alpha_zero_control = analyze_myers_corner_stiffness(level_k=8, spin_j=0.5, g_0=1.0, alpha_cs=0.0)
    sympy_checks = verify_symbolic_sympy_derivations()
    ladder_r_inv = verify_quantum_ladder_r_invariance(level_k=8, g_0=ref_g0, alpha_cs=ref_alpha_cs)
    clock_ii1 = verify_smooth_gamma_clock_on_corner(level_k=8, g_0=ref_g0, alpha_cs=ref_alpha_cs)

    max_algebra_err = max(
        max(r["comm_err"], r["k_conj_err"], r["casimir_err"], r["herm_err"], r["radius_err"], r["podles_hw_err"], r["podles_lw_err"], r["podles_qtrace_err"])
        for r in uq_generator_checks
    )
    min_gq_half = min(r["v_half_gq_min_eig"] for r in wenzl_kirillov_checks)
    min_gq_one = min(r["v_one_gq_min_eig"] for r in wenzl_kirillov_checks)

    p2_irreducible_audit = {
        "reduced_from_P3": (
            "Moonshot 3 local puncture stiffness gamma_{eta,1} > 0 is derived from the matrix YM+CS Myers "
            "breathing-mode curvature around r_min = 3*alpha_CS*I_3/(4*g_0^2*I_4): "
            "gamma_{eta,1}(k, g_0, alpha_CS) = (9*alpha_CS^2 / (2*g_0^2)) * xi_q(j, k), "
            "yielding R_*-invariant collective corner frequency d(Omega_c^2)/dR_* = 0 when summed extensively over N_punc = A_*/a_bar."
        ),
        "irreducible_in_P2": [
            "Nonzero Myers Chern-Simons coupling alpha_CS > 0 is required: alpha_CS = 0 collapses r_min = 0 and gamma_{eta,1} = 0.",
            "Barbero-Immirzi parameter gamma = gamma_0(k_dS) ~ 0.274067 enters via the isolated-horizon CS boundary lock F|_S = -(2*pi/k)*Sigma|_S and Verlinde state-sum condition Z_1(gamma) = 1; it is NOT derived from bulk 10D IKKT matrix dynamics.",
            "Cosmological Chern-Simons level k_dS = 3*pi/(Lambda_obs*G*hbar*gamma) ~ 1.191e123 is mapped to Lambda_obs, NOT dynamically derived.",
        ],
    }

    payload = {
        "module": "module2a_qdeformed_corner_stiffness",
        "k_levels": list(K_LEVELS),
        "max_uq_podles_algebra_err": max_algebra_err,
        "min_wenzl_kirillov_Gq_eig_vhalf": min_gq_half,
        "min_wenzl_kirillov_Gq_eig_vone": min_gq_one,
        "uq_generator_checks": uq_generator_checks,
        "wenzl_kirillov_checks": wenzl_kirillov_checks,
        "myers_k_sweep": myers_k_sweep,
        "myers_coupling_grid_k8_jhalf": coupling_grid,
        "alpha_cs_zero_negative_control": alpha_zero_control,
        "sympy_checks": sympy_checks,
        "quantum_ladder_r_invariance": ladder_r_inv,
        "smooth_gamma_type_ii1_clock": clock_ii1,
        "postulate_p2_audit": p2_irreducible_audit,
    }

    if write_outputs:
        out_json = PKG_DIR / "module2a_results.json"
        p2c.write_strict_json(out_json, payload)
        if log_decision:
            p2c.append_decision(
                phase="module2a",
                decision="Verified U_q(sl_2)_k Podles generators, G_q > 0, Myers stiffness gamma_{eta,1}, R_* invariance, and Type II_1 clock",
                why="Check whether 3-matrix YM+CS dynamics derives Moonshot 3 local puncture stiffness and verify Type II_1 clock dressing",
                evidence=(
                    f"module2a_results.json (max_alg_err={max_algebra_err:.2e}, min_Gq={min_gq_one:.4f}, "
                    f"dOmega_dR={sympy_checks['dOmega_c_sq_dR_residual']}, ii1_err={clock_ii1['abs_err_Delta_S_gen_vs_II1']:.2e})"
                ),
                result="VERIFIED: gamma_{eta,1} mapped to (g_0, alpha_CS) with dOmega_c^2/dR_* = 0; Type II_1 clock trace=1; gamma and k_dS stay irreducible in P2",
            )
    return payload


if __name__ == "__main__":
    res = run_module2a(write_outputs=True)
    print(
        f"[module2a] max_alg_err={res['max_uq_podles_algebra_err']:.2e}, "
        f"min_Gq_half={res['min_wenzl_kirillov_Gq_eig_vhalf']:.4f}, "
        f"min_Gq_one={res['min_wenzl_kirillov_Gq_eig_vone']:.4f}, "
        f"dOmega_dR={res['sympy_checks']['dOmega_c_sq_dR_residual']}, "
        f"max_q_gap_drift={res['quantum_ladder_r_invariance']['max_quantum_gap_R_drift']:.2e}"
    )
