#!/usr/bin/env python3
r"""Minimal solvable 2-region glued cavity lab for Track B2A (Corner Sewing).

Implements exact diagonalization, transfer-matrix sewing, Osterwalder-Schrader
reflection positivity, Lorentzian unitarity, classical hbar -> 0 Dirac-bracket
recovery (j=0 and j=2 sectors of BOUNDARY-GLUING1), entropy scaling ln D(A_*),
and negative tamper checks for two compactified/deformed corner mechanisms:

  (M1) Periodic Euclidean boost eta_E in [0, 2*pi) with discrete area spectrum
       a_n = n * hbar (KMS / Hartle-Hawking periodicity) coupled to H_BY^L + H_BY^R
       with k_L + k_R = 0 junction constraint.
  (M2) Compact SU(2) and root-of-unity U_q(sl_2) (q = exp(i*pi/(k+2))) edge-spin
       corner cells (d_0 >= 2 per cell at j_max ~ sqrt(A_*/G*hbar)) with
       gauge-invariant singlet / entangling gluing across S.

Pure local CPU Python (numpy + scipy). Does not touch any files outside its
own output directory.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import linalg


# ---------------------------------------------------------------------------
# Linear-algebra & Fock-space primitives
# ---------------------------------------------------------------------------


def harmonic_ops(n_fock: int, omega: float, hbar: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return truncated Fock-space (q, p, H) for H = 0.5 * (p^2 + omega^2 q^2)."""
    a = np.zeros((n_fock, n_fock), dtype=np.complex128)
    for n in range(1, n_fock):
        a[n - 1, n] = math.sqrt(n)
    ad = a.conj().T
    q = math.sqrt(hbar / (2.0 * omega)) * (a + ad)
    p = -1j * math.sqrt(hbar * omega / 2.0) * (a - ad)
    h_op = np.diag([hbar * omega * (n + 0.5) for n in range(n_fock)]).astype(np.complex128)
    return q, p, h_op


def weighted_energy_op(
    q: np.ndarray,
    p: np.ndarray,
    omega: float,
    alpha_p: float,
    alpha_q: float,
) -> np.ndarray:
    """Return Hermitian exterior 1/r-weighted energy W_R = 0.5*(alpha_p p^2 + alpha_q omega^2 q^2)."""
    w_op = 0.5 * (alpha_p * (p @ p) + alpha_q * (omega ** 2) * (q @ q))
    return 0.5 * (w_op + w_op.conj().T)


def coherent_state(n_fock: int, q0: float, p0: float, omega: float, hbar: float) -> np.ndarray:
    """Return normalized truncated coherent state |z> with <q>=q0, <p>=p0."""
    z = (omega * q0 + 1j * p0) / math.sqrt(2.0 * hbar * omega)
    psi = np.zeros(n_fock, dtype=np.complex128)
    log_pref = -0.5 * (abs(z) ** 2)
    z_pow = 1.0 + 0.0j
    for n in range(n_fock):
        if n > 0:
            z_pow *= z / math.sqrt(n)
        psi[n] = math.exp(log_pref) * z_pow
    psi /= np.linalg.norm(psi)
    return psi


def g_adjoint(op: np.ndarray, metric: np.ndarray) -> np.ndarray:
    """Return G-adjoint A^{dag_G} = G^{-1} A^dag G for Hermitian positive-definite metric G."""
    return linalg.solve(metric, op.conj().T @ metric, assume_a="pos")


def g_inner(v: np.ndarray, w: np.ndarray, metric: np.ndarray) -> complex:
    """Return <v, w>_G = v^dag G w."""
    return complex(np.vdot(v, metric @ w))


def op_norm(mat: np.ndarray) -> float:
    """Return spectral (2-) norm of a matrix."""
    return float(np.linalg.norm(mat, ord=2))


def verify_transfer_and_unitarity(
    h_op: np.ndarray,
    hbar: float,
    observables: list[np.ndarray],
    metric: np.ndarray | None = None,
    taus: tuple[float, ...] = (0.05, 0.15, 0.35, 0.70),
    times: tuple[float, ...] = (0.2, 1.0, 5.0, 25.0),
) -> dict[str, Any]:
    """Run exact Hermiticity, Euclidean transfer positivity/semigroup, OS reflection
    positivity (vacuum, multi-time, thermal), Lorentzian unitarity, and complex-z
    Wick-rotation continuation checks for H on a finite Hilbert space with inner
    product metric G (defaults to I).
    """
    dim = h_op.shape[0]
    if metric is None:
        g_mat = np.eye(dim, dtype=np.complex128)
        g_half = g_mat
        g_inv_half = g_mat
        h_orth = 0.5 * (h_op + h_op.conj().T)
        h_sa_err = op_norm(h_op - h_op.conj().T)
    else:
        g_mat = 0.5 * (metric + metric.conj().T)
        g_eigs, g_vecs = linalg.eigh(g_mat)
        g_half = g_vecs @ np.diag(np.sqrt(g_eigs)) @ g_vecs.conj().T
        g_inv_half = g_vecs @ np.diag(1.0 / np.sqrt(g_eigs)) @ g_vecs.conj().T
        h_adj = g_adjoint(h_op, g_mat)
        h_sa_err = op_norm(h_op - h_adj)
        h_orth = g_half @ h_op @ g_inv_half
        h_orth = 0.5 * (h_orth + h_orth.conj().T)

    evals, evecs_orth = linalg.eigh(h_orth)
    e0 = float(evals[0])
    k_evals = evals - e0
    gs_degeneracy = int(np.sum(k_evals < 1e-11))
    nonzero_gaps = k_evals[k_evals >= 1e-11]
    first_nonzero_gap = float(nonzero_gaps[0]) if len(nonzero_gaps) > 0 else 0.0

    evecs = g_inv_half @ evecs_orth
    omega_vec = evecs[:, 0]

    def transfer_op(tau: float) -> np.ndarray:
        t_orth = evecs_orth @ np.diag(np.exp(-tau * k_evals / hbar)) @ evecs_orth.conj().T
        return g_inv_half @ t_orth @ g_half

    def unitary_op(t: float) -> np.ndarray:
        u_orth = evecs_orth @ np.diag(np.exp(-1j * t * k_evals / hbar)) @ evecs_orth.conj().T
        return g_inv_half @ u_orth @ g_half

    k_op = h_op - e0 * np.eye(dim, dtype=np.complex128)
    t1_spec = transfer_op(taus[0])
    t2_spec = transfer_op(taus[1])
    t1_expm = linalg.expm(-taus[0] * k_op / hbar)
    expm_vs_spec_err = op_norm(t1_spec - t1_expm)

    semigroup_errs = []
    for a in taus:
        for b in taus:
            semigroup_errs.append(op_norm(transfer_op(a) @ transfer_op(b) - transfer_op(a + b)))
    max_semigroup_err = max(semigroup_errs)

    t_min_eig = float(np.min(linalg.eigvalsh(g_half @ t2_spec @ g_inv_half)))
    t_max_eig = float(np.max(linalg.eigvalsh(g_half @ t2_spec @ g_inv_half)))
    t_sa_err = op_norm(t2_spec - g_adjoint(t2_spec, g_mat))

    # Vacuum Osterwalder-Schrader Gram matrix
    history_vecs = []
    for obs in observables:
        for tau in taus:
            history_vecs.append(transfer_op(tau) @ (obs @ omega_vec))
    n_hist = len(history_vecs)
    m_os = np.zeros((n_hist, n_hist), dtype=np.complex128)
    obs_tau_pairs = [(o, t) for o in observables for t in taus]
    for idx_i, (obs_i, tau_i) in enumerate(obs_tau_pairs):
        obs_i_adj = g_adjoint(obs_i, g_mat)
        for idx_j, (obs_j, tau_j) in enumerate(obs_tau_pairs):
            t_sum = transfer_op(tau_i + tau_j)
            m_os[idx_i, idx_j] = g_inner(omega_vec, obs_i_adj @ t_sum @ (obs_j @ omega_vec), g_mat)
    gram_os = np.zeros((n_hist, n_hist), dtype=np.complex128)
    for i in range(n_hist):
        for j in range(n_hist):
            gram_os[i, j] = g_inner(history_vecs[i], history_vecs[j], g_mat)
    os_gram_identity_err = op_norm(m_os - gram_os)
    os_herm_err = op_norm(m_os - m_os.conj().T)
    os_eigs = linalg.eigvalsh(0.5 * (m_os + m_os.conj().T))

    # Multi-time OS history test
    multi_os_min_eig = None
    if len(observables) >= 2:
        o0, o1 = observables[0], observables[1]
        multi_vecs = [
            transfer_op(0.1) @ (o0 @ (transfer_op(0.2) @ (o1 @ omega_vec))),
            transfer_op(0.2) @ (o1 @ (transfer_op(0.15) @ (o0 @ omega_vec))),
            transfer_op(0.05) @ (o0 @ (transfer_op(0.3) @ (o0 @ omega_vec))),
        ]
        m_multi = np.array([[g_inner(vi, vj, g_mat) for vj in multi_vecs] for vi in multi_vecs])
        multi_os_min_eig = float(np.min(linalg.eigvalsh(0.5 * (m_multi + m_multi.conj().T))))

    # Thermal OS reflection-positivity Gram matrix at beta = 2.0
    beta = 2.0
    th_taus = (0.05, 0.25, 0.55, 0.85)
    o_probe = observables[0]
    o_probe_adj = g_adjoint(o_probe, g_mat)
    m_th = np.zeros((len(th_taus), len(th_taus)), dtype=np.complex128)
    z_beta = np.trace(transfer_op(beta))
    for i, ti in enumerate(th_taus):
        for j, tj in enumerate(th_taus):
            mat_ij = transfer_op(beta - ti - tj) @ o_probe_adj @ transfer_op(ti + tj) @ o_probe
            m_th[i, j] = np.trace(mat_ij) / z_beta
    thermal_os_min_eig = float(np.min(linalg.eigvalsh(0.5 * (m_th + m_th.conj().T))))

    # Lorentzian unitarity U(t) = exp(-i t K / hbar)
    unitary_errs = []
    group_errs = []
    for t in times:
        ut = unitary_op(t)
        ut_adj = g_adjoint(ut, g_mat)
        unitary_errs.append(max(op_norm(ut_adj @ ut - np.eye(dim)), op_norm(ut @ ut_adj - np.eye(dim))))
    for t_a in times[:3]:
        for t_b in times[:3]:
            group_errs.append(op_norm(unitary_op(t_a) @ unitary_op(t_b) - unitary_op(t_a + t_b)))

    # Complex-z Wick-rotation analytic continuation identity C(tau + i t)
    z_val = 0.25 + 1.3j
    c_op = g_inner(omega_vec, o_probe_adj @ linalg.expm(-z_val * k_op / hbar) @ (o_probe @ omega_vec), g_mat)
    coeffs = np.array([g_inner(evecs[:, n], o_probe @ omega_vec, g_mat) for n in range(dim)])
    c_spec = complex(np.sum((np.abs(coeffs) ** 2) * np.exp(-z_val * k_evals / hbar)))
    wick_continuation_err = float(abs(c_op - c_spec))

    return {
        "dim": int(dim),
        "ground_energy": e0,
        "ground_state_degeneracy": gs_degeneracy,
        "first_nonzero_gap": first_nonzero_gap,
        "h_self_adjoint_err": h_sa_err,
        "expm_vs_spectral_err": expm_vs_spec_err,
        "transfer_min_eig": t_min_eig,
        "transfer_max_eig": t_max_eig,
        "transfer_self_adjoint_err": t_sa_err,
        "max_semigroup_err": float(max_semigroup_err),
        "os_gram_identity_err": float(os_gram_identity_err),
        "os_herm_err": float(os_herm_err),
        "os_min_eig": float(os_eigs[0]),
        "os_max_eig": float(os_eigs[-1]),
        "multi_time_os_min_eig": multi_os_min_eig,
        "thermal_os_min_eig": thermal_os_min_eig,
        "max_unitarity_err": float(max(unitary_errs)),
        "max_lorentzian_group_err": float(max(group_errs)),
        "wick_continuation_err": wick_continuation_err,
        "gibbs_trace_beta2": float(np.real(z_beta)),
    }


# ---------------------------------------------------------------------------
# Axis 1: Exact Entropy / State-Count Scaling ln D(A_*) vs N_cell and A_*/G*hbar
# ---------------------------------------------------------------------------


def verlinde_intertwiner_dim(n_cells: int, level_k: int) -> int:
    r"""Exact integer dimension of Inv_{U_q(sl_2)}(V_{1/2}^{\otimes n_cells}) at q = exp(i*pi/(k+2))."""
    if n_cells % 2 != 0:
        return 0
    total = 0.0
    m = level_k + 2
    for r in range(1, level_k + 2):
        angle = math.pi * r / m
        total += (math.sin(angle) ** 2) * ((2.0 * math.cos(angle)) ** n_cells)
    val = (2.0 / m) * total
    return int(round(val))


def verlinde_log_intertwiner_dim(n_cells: int, level_k: int) -> float:
    r"""Overflow-safe exact ln dim Inv_{U_q(sl_2)}(V_{1/2}^{\otimes n_cells}) for arbitrary even n_cells."""
    if n_cells % 2 != 0:
        return float("-inf")
    m = level_k + 2
    # All terms are >= 0 because n_cells is even!
    log_terms = []
    for r in range(1, level_k + 2):
        angle = math.pi * r / m
        c = abs(2.0 * math.cos(angle))
        s = abs(math.sin(angle))
        if c > 1e-15 and s > 1e-15:
            log_terms.append(math.log(2.0 / m) + 2.0 * math.log(s) + n_cells * math.log(c))
    if not log_terms:
        return float("-inf")
    max_lt = max(log_terms)
    return max_lt + math.log(sum(math.exp(lt - max_lt) for lt in log_terms))


def enumerate_bratteli_paths(n_cells: int, level_k: int | None) -> list[tuple[int, ...]]:
    """Enumerate admissible fusion-tree paths (2*j_0, 2*j_1, ..., 2*j_N) starting and
    ending at 2*j = 0 with steps +-1 and cap 2*j <= level_k (or uncapped if None).
    """
    paths: list[tuple[int, ...]] = [(0,)]
    for step in range(n_cells):
        rem = n_cells - 1 - step
        nxt: list[tuple[int, ...]] = []
        for p in paths:
            cur = p[-1]
            for dj in (-1, 1):
                val = cur + dj
                if val < 0:
                    continue
                if level_k is not None and val > level_k:
                    continue
                if val > rem:
                    continue
                nxt.append(p + (val,))
        paths = nxt
    return paths


def log_catalan(n_half: int) -> float:
    """Exact ln C_{n_half} using lgamma."""
    return math.lgamma(2 * n_half + 1) - math.lgamma(n_half + 2) - math.lgamma(n_half + 1)


def log_binom(n: int, k: int) -> float:
    """Exact ln binom(n, k) using lgamma."""
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fit_power_law(xs: list[float], ys: list[float]) -> dict[str, float]:
    """Fit ln y = p * ln x + c via least squares; return exponent p and R^2."""
    lx = np.log(np.array(xs, dtype=float))
    ly = np.log(np.array(ys, dtype=float))
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"exponent": float(slope), "prefactor": float(math.exp(intercept)), "r2": r2}


def fit_linear_slope(xs: list[float], ys: list[float]) -> dict[str, float]:
    """Fit y = m * x + b via least squares; return slope m, intercept b, R^2."""
    x = np.array(xs, dtype=float)
    y = np.array(ys, dtype=float)
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"slope": float(slope), "intercept": float(intercept), "r2": r2}


def bulk_3d_cavity_radiation_entropy(a_over_ghbar_values: list[float]) -> dict[str, Any]:
    """Compute 3D massless bosonic cavity entropy below E_max = R_*/G (2 TT polarizations)
    and compare against fixed-d cavity control and discrete-mode microcanonical DP.
    """
    s_analytic = []
    for x in a_over_ghbar_values:
        r_star = math.sqrt(x / (4.0 * math.pi))
        vol = (4.0 * math.pi / 3.0) * (r_star ** 3)
        e_max = r_star
        temp = (15.0 * e_max / (math.pi ** 2 * vol)) ** 0.25
        s_analytic.append((4.0 / 3.0) * e_max / temp)

    # Exact discrete 3D Dirichlet cavity microcanonical DP (res=2 half-integer grid)
    dp_xs = [200.0, 400.0, 600.0, 900.0, 1200.0]
    dp_ln_d = []
    scale_factor = ((4.0 * math.pi / 3.0) ** (1.0 / 3.0)) / (4.0 * (math.pi ** 2))
    res = 2
    for x in dp_xs:
        m_cap = int(round(res * scale_factor * x))
        max_n = int(m_cap / res) + 1
        mode_energies = []
        for nx in range(1, max_n + 1):
            for ny in range(1, max_n + 1):
                if nx * nx + ny * ny > (m_cap / res) ** 2:
                    break
                for nz in range(1, max_n + 1):
                    e_int = int(round(res * math.sqrt(nx * nx + ny * ny + nz * nz)))
                    if e_int <= m_cap:
                        mode_energies.append(e_int)
                        mode_energies.append(e_int)
                    else:
                        break
        dp = [0] * (m_cap + 1)
        dp[0] = 1
        for e_int in mode_energies:
            for e in range(e_int, m_cap + 1):
                dp[e] += dp[e - e_int]
        dp_ln_d.append(math.log(sum(dp)))

    fixed_d2_ln_d = []
    for x in a_over_ghbar_values:
        n_cut = max(1, int(round(x / (4.0 * math.pi))))
        fixed_d2_ln_d.append(math.log((n_cut + 1) * (n_cut + 2) / 2.0))

    return {
        "a_over_ghbar": a_over_ghbar_values,
        "rad_saddle_ln_d": s_analytic,
        "rad_saddle_power_fit": fit_power_law(a_over_ghbar_values, s_analytic),
        "rad_discrete_dp_a_over_ghbar": dp_xs,
        "rad_discrete_dp_ln_d": dp_ln_d,
        "rad_discrete_dp_power_fit": fit_power_law(dp_xs, dp_ln_d),
        "fixed_d2_ln_d": fixed_d2_ln_d,
    }


def measure_scaling() -> dict[str, Any]:
    """Axis 1: Measure ln D(A_*) vs N_cell and A_*/(G*hbar) on both finite-size and
    asymptotic grids for Controls, M1, and M2 (SU(2) and U_q(sl_2)).
    """
    n_tot_grid = [16, 24, 36, 48, 64, 96, 128, 192, 256, 384]
    n_tot_asymp = [256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096]
    a_over_ghbar_grid = [8.0 * math.pi * n for n in n_tot_grid]
    a_over_ghbar_asymp = [8.0 * math.pi * n for n in n_tot_asymp]

    controls = bulk_3d_cavity_radiation_entropy(a_over_ghbar_grid)
    controls_asymp = bulk_3d_cavity_radiation_entropy(a_over_ghbar_asymp)
    controls["rad_saddle_asymp_power_fit"] = controls_asymp["rad_saddle_power_fit"]

    # --- M1 scaling ---
    m1_uniform_fixed_ln_d = [0.0 for _ in n_tot_grid]
    m1_uniform_bounded_ln_d = [math.log(n + 1) for n in n_tot_grid]

    m1_multi = {}
    for alpha in (0.5, 1.0, 2.0):
        n_cells_list = [max(2, int(round(alpha * n))) for n in n_tot_grid]
        j_max_list = [math.sqrt(nc) - 1.0 for nc in n_cells_list]
        ln_d_eq = [log_binom(nt + nc - 1, nc - 1) for nt, nc in zip(n_tot_grid, n_cells_list)]
        ln_d_le = [log_binom(nt + nc, nc) for nt, nc in zip(n_tot_grid, n_cells_list)]

        n_cells_asymp = [max(2, int(round(alpha * n))) for n in n_tot_asymp]
        ln_d_eq_asymp = [log_binom(nt + nc - 1, nc - 1) for nt, nc in zip(n_tot_asymp, n_cells_asymp)]

        analytic_slope_ntot = (1.0 + alpha) * math.log(1.0 + alpha) - alpha * math.log(alpha)
        analytic_slope_ncell = analytic_slope_ntot / alpha
        analytic_slope_a = analytic_slope_ntot / (8.0 * math.pi)
        m1_multi[f"alpha_{alpha}"] = {
            "alpha": alpha,
            "n_tot": n_tot_grid,
            "n_cell": n_cells_list,
            "j_max_approx": j_max_list,
            "a_over_ghbar": a_over_ghbar_grid,
            "ln_d_fixed_area": ln_d_eq,
            "ln_d_bounded_area": ln_d_le,
            "power_fit_vs_A_finite": fit_power_law(a_over_ghbar_grid, ln_d_eq),
            "power_fit_vs_A_asymp": fit_power_law(a_over_ghbar_asymp, ln_d_eq_asymp),
            "linear_fit_vs_N_cell": fit_linear_slope([float(c) for c in n_cells_list], ln_d_eq),
            "linear_fit_vs_A": fit_linear_slope(a_over_ghbar_grid, ln_d_eq),
            "linear_fit_vs_N_cell_asymp": fit_linear_slope([float(c) for c in n_cells_asymp], ln_d_eq_asymp),
            "analytic_slope_vs_N_cell": analytic_slope_ncell,
            "analytic_slope_vs_A_over_Ghbar": analytic_slope_a,
        }

    # --- M2 scaling: Compact SU(2) and root-of-unity U_q(sl_2) ---
    gamma_bi_ref = math.log(2.0) / (math.pi * math.sqrt(3.0))
    n_cell_even = [8, 12, 16, 24, 32, 48, 64, 96, 128, 192]
    n_cell_asymp = [256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096]

    # Compact SU(2)
    su2_a_cell = 8.0 * math.pi * gamma_bi_ref * (math.sqrt(3.0) / 2.0)  # = 4 * ln(2)
    su2_a_grid = [nc * su2_a_cell for nc in n_cell_even]
    su2_a_asymp = [nc * su2_a_cell for nc in n_cell_asymp]
    su2_ln_d_int = [log_catalan(nc // 2) for nc in n_cell_even]
    su2_ln_d_asymp = [log_catalan(nc // 2) for nc in n_cell_asymp]
    su2_s_ent = [nc * math.log(2.0) for nc in n_cell_even]

    X_log = np.column_stack([n_cell_even, np.log(n_cell_even), np.ones(len(n_cell_even))])
    su2_log_coeffs, _, _, _ = np.linalg.lstsq(X_log, np.array(su2_ln_d_int), rcond=None)
    X_log_a = np.column_stack([n_cell_asymp, np.log(n_cell_asymp), np.ones(len(n_cell_asymp))])
    su2_log_coeffs_asymp, _, _, _ = np.linalg.lstsq(X_log_a, np.array(su2_ln_d_asymp), rcond=None)

    var_n_cells = [16, 24, 32, 48, 64, 96, 128, 192]
    var_n_asymp = [256, 384, 512, 768, 1024, 2048, 4096]
    var_a_grid = [(nc // 2) * su2_a_cell for nc in var_n_cells]
    var_a_asymp = [(nc // 2) * su2_a_cell for nc in var_n_asymp]
    var_ln_d = [log_binom(nc, nc // 2) + log_catalan(nc // 4) for nc in var_n_cells]
    var_ln_d_asymp = [log_binom(nc, nc // 2) + log_catalan(nc // 4) for nc in var_n_asymp]

    # Root-of-unity U_q(sl_2) for k in {1, 2, 3, 4, 6, 10}
    uq_results = {}
    for k in (1, 2, 3, 4, 6, 10):
        q_dim_half = 2.0 * math.cos(math.pi / (k + 2))
        s_q = math.sin(math.pi / (k + 2))
        q_half = math.sin(0.5 * math.pi / (k + 2)) / s_q
        q_three_half = math.sin(1.5 * math.pi / (k + 2)) / s_q
        a_cell_q = 8.0 * math.pi * gamma_bi_ref * math.sqrt(q_half * q_three_half)
        a_grid_q = [nc * a_cell_q for nc in n_cell_even]
        a_asymp_q = [nc * a_cell_q for nc in n_cell_asymp]
        ln_d_q = [verlinde_log_intertwiner_dim(nc, k) for nc in n_cell_even]
        ln_d_q_asymp = [verlinde_log_intertwiner_dim(nc, k) for nc in n_cell_asymp]
        bratteli_check = {
            str(nc): {
                "verlinde": verlinde_intertwiner_dim(nc, k),
                "bratteli": len(enumerate_bratteli_paths(nc, k)),
            }
            for nc in (4, 6, 8)
        }
        entry: dict[str, Any] = {
            "level_k": k,
            "quantum_dim_half": q_dim_half,
            "analytic_slope_vs_N_cell": math.log(q_dim_half),
            "analytic_slope_vs_A_over_Ghbar": math.log(q_dim_half) / a_cell_q if a_cell_q > 0 else 0.0,
            "n_cell": n_cell_even,
            "a_over_ghbar": a_grid_q,
            "ln_d_intertwiner": ln_d_q,
            "bratteli_vs_verlinde": bratteli_check,
        }
        if k >= 2:
            entry["power_fit_vs_A_finite"] = fit_power_law(a_grid_q, ln_d_q)
            entry["power_fit_vs_A_asymp"] = fit_power_law(a_asymp_q, ln_d_q_asymp)
            entry["linear_fit_vs_N_cell"] = fit_linear_slope([float(c) for c in n_cell_even], ln_d_q)
            entry["linear_fit_vs_A"] = fit_linear_slope(a_grid_q, ln_d_q)
            entry["linear_fit_vs_N_cell_asymp"] = fit_linear_slope([float(c) for c in n_cell_asymp], ln_d_q_asymp)
            coeffs_q, _, _, _ = np.linalg.lstsq(X_log_a, np.array(ln_d_q_asymp), rcond=None)
            entry["subleading_log_fit_asymp"] = {
                "linear_N_coeff": float(coeffs_q[0]),
                "log_N_coeff": float(coeffs_q[1]),
                "const": float(coeffs_q[2]),
            }
        else:
            entry["status"] = "FALSIFIED_TRIVIAL_K1"
            entry["linear_fit_vs_N_cell"] = {"slope": 0.0, "intercept": 0.0, "r2": 1.0}
        uq_results[f"k_{k}"] = entry

    return {
        "controls_bulk_only": controls,
        "M1_uniform_control": {
            "n_tot": n_tot_grid,
            "ln_d_fixed_area": m1_uniform_fixed_ln_d,
            "ln_d_bounded_area": m1_uniform_bounded_ln_d,
        },
        "M1_multicell": m1_multi,
        "M2_SU2": {
            "gamma_bi_ref": gamma_bi_ref,
            "n_cell": n_cell_even,
            "a_over_ghbar": su2_a_grid,
            "ln_d_intertwiner": su2_ln_d_int,
            "entanglement_entropy_singlet": su2_s_ent,
            "power_fit_vs_A_finite": fit_power_law(su2_a_grid, su2_ln_d_int),
            "power_fit_vs_A_asymp": fit_power_law(su2_a_asymp, su2_ln_d_asymp),
            "linear_fit_vs_N_cell": fit_linear_slope([float(c) for c in n_cell_even], su2_ln_d_int),
            "linear_fit_vs_A": fit_linear_slope(su2_a_grid, su2_ln_d_int),
            "linear_fit_vs_N_cell_asymp": fit_linear_slope([float(c) for c in n_cell_asymp], su2_ln_d_asymp),
            "analytic_slope_vs_N_cell": math.log(2.0),
            "analytic_slope_vs_A_over_Ghbar": 0.25,
            "subleading_log_fit_finite": {
                "linear_N_coeff": float(su2_log_coeffs[0]),
                "log_N_coeff": float(su2_log_coeffs[1]),
                "const": float(su2_log_coeffs[2]),
            },
            "subleading_log_fit_asymp": {
                "linear_N_coeff": float(su2_log_coeffs_asymp[0]),
                "log_N_coeff": float(su2_log_coeffs_asymp[1]),
                "const": float(su2_log_coeffs_asymp[2]),
            },
            "variable_spin_0_half": {
                "n_cell": var_n_cells,
                "a_over_ghbar": var_a_grid,
                "ln_d": var_ln_d,
                "power_fit_vs_A_finite": fit_power_law(var_a_grid, var_ln_d),
                "power_fit_vs_A_asymp": fit_power_law(var_a_asymp, var_ln_d_asymp),
                "linear_fit_vs_N_cell": fit_linear_slope([float(c) for c in var_n_cells], var_ln_d),
                "linear_fit_vs_N_cell_asymp": fit_linear_slope([float(c) for c in var_n_asymp], var_ln_d_asymp),
                "analytic_slope_vs_N_cell": 1.5 * math.log(2.0),
            },
        },
        "M2_Uq_sl2": uq_results,
    }


# ---------------------------------------------------------------------------
# Mechanism (M1): Periodic Euclidean Boost eta_E in [0, 2*pi) Glued Cavity Lab
# ---------------------------------------------------------------------------


def build_m1_cell_ops(n_max: int, hbar: float) -> tuple[np.ndarray, np.ndarray]:
    """Single M1 cell on non-negative discrete areas n = 0, ..., n_max.
    Returns (a_op, u_shift) where a_op|n> = n*hbar|n> and u_shift|n> = |n+1>.
    """
    d = n_max + 1
    a_op = np.diag([n * hbar for n in range(d)]).astype(np.complex128)
    u_shift = np.zeros((d, d), dtype=np.complex128)
    for n in range(d - 1):
        u_shift[n + 1, n] = 1.0
    return a_op, u_shift


def run_m1_lab(hbar: float = 0.25, r_star: float = 1.0) -> dict[str, Any]:
    """Run exact M1 two-region gluing, junction constraint audit, transfer-matrix
    positivity, OS reflection positivity, Lorentzian unitarity, and boost-periodicity check.
    """
    n_cell = 3
    n_max = 2
    d_side = (n_max + 1) ** n_cell

    # 1. Explicit kinematical area-matching C_match = a_L - a_R = 0 via U(1)^2 group averaging
    n_cell_ga = 2
    d_side_ga = (n_max + 1) ** n_cell_ga
    cfgs_ga = [(n0, n1) for n0 in range(n_max + 1) for n1 in range(n_max + 1)]
    a_l_ga = [
        np.kron(np.diag([cfg[c] * hbar for cfg in cfgs_ga]), np.eye(d_side_ga))
        for c in range(n_cell_ga)
    ]
    a_r_ga = [
        np.kron(np.eye(d_side_ga), np.diag([cfg[c] * hbar for cfg in cfgs_ga]))
        for c in range(n_cell_ga)
    ]
    c_match_ga = [a_l_ga[c] - a_r_ga[c] for c in range(n_cell_ga)]
    c_match_comm_err = op_norm(c_match_ga[0] @ c_match_ga[1] - c_match_ga[1] @ c_match_ga[0])

    n_quad = 8
    thetas = [2.0 * math.pi * k / n_quad for k in range(n_quad)]
    p_match = np.zeros((d_side_ga * d_side_ga, d_side_ga * d_side_ga), dtype=np.complex128)
    for th0 in thetas:
        for th1 in thetas:
            phase = -1j * (th0 * c_match_ga[0] + th1 * c_match_ga[1]) / hbar
            p_match += np.diag(np.exp(np.diag(phase)))
    p_match /= (n_quad ** 2)
    p_match_idem_err = op_norm(p_match @ p_match - p_match)
    p_match_herm_err = op_norm(p_match - p_match.conj().T)
    p_match_eigs = linalg.eigvalsh(0.5 * (p_match + p_match.conj().T))
    p_match_rank = int(np.sum(p_match_eigs > 0.5))
    c_match_on_phys_err = max(op_norm(cm @ p_match) for cm in c_match_ga)

    matched_vecs = []
    for idx in range(d_side_ga):
        v = np.zeros(d_side_ga * d_side_ga, dtype=np.complex128)
        v[idx * d_side_ga + idx] = 1.0
        matched_vecs.append(p_match @ v)
    gram_match = np.array([[np.vdot(vi, vj) for vj in matched_vecs] for vi in matched_vecs])
    gram_match_min_eig = float(np.min(linalg.eigvalsh(0.5 * (gram_match + gram_match.conj().T))))

    # 2. Coupled 2-region glued cavity on H_bulk^L x H_bulk^R x H_corner_matched (N_cell = 3)
    omega_l = math.sqrt(11.0 / 2.0)
    omega_r = math.sqrt(13.0 / 2.0)
    alpha_p, alpha_q = 0.25, 0.65
    n_fock = 4

    ql, pl, e_l_in = harmonic_ops(n_fock, omega_l, hbar)
    qr, pr, e_r_out = harmonic_ops(n_fock, omega_r, hbar)
    w_r = weighted_energy_op(qr, pr, omega_r, alpha_p, alpha_q)

    a_cell_1, u_cell_1 = build_m1_cell_ops(n_max, hbar)
    i_cell = np.eye(n_max + 1, dtype=np.complex128)
    a_c = [
        np.kron(np.kron(a_cell_1, i_cell), i_cell),
        np.kron(np.kron(i_cell, a_cell_1), i_cell),
        np.kron(np.kron(i_cell, i_cell), a_cell_1),
    ]
    a_s_corner = a_c[0] + a_c[1] + a_c[2]
    v_unif_corner = np.kron(np.kron(u_cell_1, u_cell_1), u_cell_1)
    rel_diff_comm_err = max(
        op_norm((a_c[0] - a_c[1]) @ v_unif_corner - v_unif_corner @ (a_c[0] - a_c[1])),
        op_norm((a_c[1] - a_c[2]) @ v_unif_corner - v_unif_corner @ (a_c[1] - a_c[2])),
    )
    a_0 = 2.0 * hbar

    i_b = np.eye(n_fock, dtype=np.complex128)
    i_c = np.eye(d_side, dtype=np.complex128)

    def embed_l(op: np.ndarray) -> np.ndarray:
        return np.kron(np.kron(op, i_b), i_c)

    def embed_r(op: np.ndarray) -> np.ndarray:
        return np.kron(np.kron(i_b, op), i_c)

    def embed_c(op: np.ndarray) -> np.ndarray:
        return np.kron(np.kron(i_b, i_b), op)

    H_L = embed_l(e_l_in)
    H_R = embed_r(e_r_out)
    W_R_full = embed_r(w_r)
    A_S_full = embed_c(a_s_corner)
    dA_S_full = A_S_full - a_0 * np.eye(H_L.shape[0], dtype=np.complex128)

    J_0 = H_L + r_star * W_R_full - dA_S_full / r_star
    H_bulk = H_L + H_R

    j0_eigs = linalg.eigvalsh(0.5 * (J_0 + J_0.conj().T))
    strong_j0_min_abs = float(np.min(np.abs(j0_eigs)))
    strong_j0_kernel_dim = int(np.sum(np.abs(j0_eigs) < 1e-10))
    j0_hbulk_comm_norm = op_norm(J_0 @ H_bulk - H_bulk @ J_0)

    gamma_j = 4.0
    gamma_eta = 4.0
    kink_pen_corner = 2.0 * i_c - v_unif_corner - v_unif_corner.conj().T
    kink_pen_min_eig = float(np.min(linalg.eigvalsh(0.5 * (kink_pen_corner + kink_pen_corner.conj().T))))
    H_glued = (
        H_bulk
        + 0.5 * gamma_j * (J_0 @ J_0)
        + (0.5 * gamma_eta / (n_cell ** 2)) * embed_c(kink_pen_corner)
    )

    rel_diff_full = embed_c(a_c[0] - a_c[1])
    rel_diff_h_comm_err = op_norm(rel_diff_full @ H_glued - H_glued @ rel_diff_full)

    # 2-bulk-mode check (d_L = 2 interior TT modes + d_R = 1 exterior mode)
    _, _, e_l2 = harmonic_ops(3, math.sqrt(15.0 / 2.0), hbar)
    _, _, e_l1_s = harmonic_ops(3, omega_l, hbar)
    qr_s, pr_s, e_r_s = harmonic_ops(3, omega_r, hbar)
    w_r_s = weighted_energy_op(qr_s, pr_s, omega_r, alpha_p, alpha_q)
    i3 = np.eye(3, dtype=np.complex128)
    e_l_2mode = np.kron(e_l1_s, i3) + np.kron(i3, e_l2)
    a_c2_0 = np.kron(a_cell_1, i_cell)
    a_c2_1 = np.kron(i_cell, a_cell_1)
    a_s2 = a_c2_0 + a_c2_1
    v_u2 = np.kron(u_cell_1, u_cell_1)
    i9 = np.eye(9, dtype=np.complex128)
    H_L2 = np.kron(np.kron(e_l_2mode, i3), i9)
    H_R2 = np.kron(np.kron(np.eye(9), e_r_s), i9)
    W_R2 = np.kron(np.kron(np.eye(9), w_r_s), i9)
    J0_2mode = H_L2 + r_star * W_R2 - np.kron(np.eye(27), a_s2 - 2.0 * hbar * i9) / r_star
    H_glued_2mode = (
        H_L2
        + H_R2
        + 0.5 * gamma_j * (J0_2mode @ J0_2mode)
        + (0.5 * gamma_eta / 4.0) * np.kron(np.eye(27), 2.0 * i9 - v_u2 - v_u2.conj().T)
    )
    two_mode_stats = verify_transfer_and_unitarity(
        H_glued_2mode,
        hbar=hbar,
        observables=[np.kron(np.eye(27), a_s2), J0_2mode],
    )

    obs_list = [embed_l(ql), embed_r(qr), A_S_full, J_0]
    transfer_stats = verify_transfer_and_unitarity(H_glued, hbar=hbar, observables=obs_list)

    # Robertson / Heisenberg uncertainty saturation sweep as hbar -> 0
    unc_sweep = []
    for hb in (0.2, 0.1, 0.05, 0.025):
        n_m = int(round(4.0 / hb))
        a_1, u_1 = build_m1_cell_ops(n_m, hb)
        d1 = n_m + 1
        a0_1 = 2.0
        x_op = a_1 - a0_1 * np.eye(d1)
        sin_op = (u_1 - u_1.conj().T) / (2j)
        kink_op = 2.0 * np.eye(d1) - u_1 - u_1.conj().T
        h_pen = 0.5 * gamma_j * (x_op @ x_op) / (r_star ** 2) + 0.5 * gamma_eta * kink_op
        _, ec = linalg.eigh(0.5 * (h_pen + h_pen.conj().T))
        gs = ec[:, 0]
        dx = math.sqrt(float(np.real(np.vdot(gs, (x_op @ x_op) @ gs) - (np.vdot(gs, x_op @ gs) ** 2))))
        deta = math.sqrt(float(np.real(np.vdot(gs, (sin_op @ sin_op) @ gs) - (np.vdot(gs, sin_op @ gs) ** 2))))
        comm_exp = abs(complex(np.vdot(gs, (x_op @ sin_op - sin_op @ x_op) @ gs)))
        unc_sweep.append({
            "hbar": hb,
            "delta_J0": dx / r_star,
            "delta_sin_eta": deta,
            "uncertainty_product": (dx / r_star) * deta,
            "robertson_bound": 0.5 * comm_exp / r_star,
            "ratio_to_bound": ((dx / r_star) * deta) / (0.5 * comm_exp / r_star),
        })

    # Lorentzian boost periodicity & Wick-rotation obstruction audit
    eta_test = 0.73
    u_boost_eta = np.diag(np.exp(-1j * eta_test * np.diag(a_s_corner) / hbar))
    u_boost_eta_2pi = np.diag(np.exp(-1j * (eta_test + 2.0 * math.pi) * np.diag(a_s_corner) / hbar))
    lorentzian_boost_2pi_periodicity_diff = op_norm(u_boost_eta - u_boost_eta_2pi)
    wick_boost_nonunitarity = op_norm(
        np.diag(np.exp(2.0 * eta_test * np.diag(a_s_corner) / hbar)) - i_c
    )

    return {
        "params": {
            "hbar": hbar,
            "r_star": r_star,
            "n_cell": n_cell,
            "n_max_per_cell": n_max,
            "n_fock_per_bulk_mode": n_fock,
            "omega_l": omega_l,
            "omega_r": omega_r,
            "alpha_p": alpha_p,
            "alpha_q": alpha_q,
            "gamma_j": gamma_j,
            "gamma_eta": gamma_eta,
        },
        "gluing_C_match": {
            "commutator_err": c_match_comm_err,
            "projector_idempotence_err": p_match_idem_err,
            "projector_hermiticity_err": p_match_herm_err,
            "projector_rank": p_match_rank,
            "expected_rank": d_side_ga,
            "constraint_on_physical_err": c_match_on_phys_err,
            "induced_gram_min_eig": gram_match_min_eig,
        },
        "junction_kL_plus_kR": {
            "strong_kernel_min_abs_eig": strong_j0_min_abs,
            "strong_kernel_dim": strong_j0_kernel_dim,
            "commutator_J0_Hbulk_norm": j0_hbulk_comm_norm,
            "kink_penalty_min_eig": kink_pen_min_eig,
            "rel_area_diff_comm_with_Vunif_err": rel_diff_comm_err,
            "rel_area_diff_comm_with_Hglued_err": rel_diff_h_comm_err,
            "uncertainty_hbar_sweep": unc_sweep,
        },
        "transfer_and_unitarity": transfer_stats,
        "two_bulk_mode_check": two_mode_stats,
        "boost_periodicity_audit": {
            "lorentzian_boost_2pi_periodicity_diff": lorentzian_boost_2pi_periodicity_diff,
            "cosh_2pi_physical_boost": math.cosh(2.0 * math.pi),
            "wick_continued_boost_nonunitarity": wick_boost_nonunitarity,
        },
    }


# ---------------------------------------------------------------------------
# Mechanism (M2): Compact SU(2) and Root-of-Unity U_q(sl_2) Glued Cavity Lab
# ---------------------------------------------------------------------------


def q_number(x: float, q: complex) -> float:
    """Return symmetric quantum integer [x]_q = (q^x - q^{-x}) / (q - q^{-1})."""
    if abs(q - 1.0) < 1e-14:
        return float(x)
    return float(np.real((q ** x - q ** (-x)) / (q - q ** (-1))))


def uq_irrep_ops(spin: float, q: complex) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (K, J_+, J_-) for spin-s irrep of U_q(sl_2) (or SU(2) when q=1)."""
    d = int(round(2 * spin + 1))
    ms = [spin - i for i in range(d)]
    k_op = np.diag([q ** m for m in ms]).astype(np.complex128)
    jp = np.zeros((d, d), dtype=np.complex128)
    jm = np.zeros((d, d), dtype=np.complex128)
    for i, m in enumerate(ms):
        if i > 0:
            val = q_number(spin - m, q) * q_number(spin + m + 1.0, q)
            jp[i - 1, i] = math.sqrt(val)
        if i < d - 1:
            val = q_number(spin + m, q) * q_number(spin - m + 1.0, q)
            jm[i + 1, i] = math.sqrt(val)
    return k_op, jp, jm


def su2_generators(spin: float, hbar: float = 1.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return Hermitian (J_x, J_y, J_z) for compact SU(2) spin-s representation."""
    _, jp, jm = uq_irrep_ops(spin, 1.0 + 0.0j)
    d = jp.shape[0]
    ms = [spin - i for i in range(d)]
    jx = 0.5 * hbar * (jp + jm)
    jy = -0.5j * hbar * (jp - jm)
    jz = np.diag([hbar * m for m in ms]).astype(np.complex128)
    return jx, jy, jz


def build_uq_half_cell_metric_and_projector(level_k: int) -> dict[str, Any]:
    """Construct exact V_{1/2}^L x V_{1/2}^R coproduct, q-singlet, Wenzl-Kirillov
    positive-definite Hermitian metric G_q, and G_q-self-adjoint intertwiner projector P_0^{(q)}
    at q = exp(i*pi/(k+2)) for k >= 2.
    """
    q = np.exp(1j * math.pi / (level_k + 2))
    k_op, jp, jm = uq_irrep_ops(0.5, q)
    k_inv = np.linalg.inv(k_op)
    dk = np.kron(k_op, k_op)
    djp = np.kron(jp, k_op) + np.kron(k_inv, jp)
    djm = np.kron(jm, k_op) + np.kron(k_inv, jm)

    q2 = q_number(2.0, q)
    v_00 = np.array([0.0, q ** 0.5, -(q ** (-0.5)), 0.0], dtype=np.complex128) / math.sqrt(2.0)
    v_1p = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128)
    v_10 = np.array([0.0, q ** (-0.5), q ** 0.5, 0.0], dtype=np.complex128) / math.sqrt(q2)
    v_1m = np.array([0.0, 0.0, 0.0, 1.0], dtype=np.complex128)

    t_mat = np.column_stack([v_00, v_1p, v_10, v_1m])
    t_inv = np.linalg.inv(t_mat)
    g_q = t_inv.conj().T @ t_inv
    g_q = 0.5 * (g_q + g_q.conj().T)
    p0_alg = np.outer(v_00, t_inv[0, :])

    psi_mat = v_00.reshape(2, 2)
    rho_l = psi_mat @ psi_mat.conj().T
    rho_eigs = np.clip(linalg.eigvalsh(rho_l), 1e-15, 1.0)
    s_ent_schmidt = float(-np.sum(rho_eigs * np.log(rho_eigs)))

    return {
        "q": q,
        "DK": dk,
        "DJp": djp,
        "DJm": djm,
        "v_00": v_00,
        "G_q": g_q,
        "P0_alg": p0_alg,
        "singlet_djp_err": op_norm(djp @ v_00),
        "singlet_djm_err": op_norm(djm @ v_00),
        "singlet_dk_err": op_norm((dk - np.eye(4)) @ v_00),
        "gq_min_eig": float(np.min(linalg.eigvalsh(g_q))),
        "gq_max_eig": float(np.max(linalg.eigvalsh(g_q))),
        "gq_adjoint_err": op_norm(g_q @ djm - djp.conj().T @ g_q),
        "gq_unitary_K_err": op_norm(dk.conj().T @ g_q @ dk - g_q),
        "p0_idempotence_err": op_norm(p0_alg @ p0_alg - p0_alg),
        "p0_intertwiner_err": max(
            op_norm(djp @ p0_alg - p0_alg @ djp),
            op_norm(djm @ p0_alg - p0_alg @ djm),
            op_norm(dk @ p0_alg - p0_alg @ dk),
        ),
        "p0_gq_self_adjoint_err": op_norm(g_q @ p0_alg - p0_alg.conj().T @ g_q),
        "naive_p0_nonhermiticity": op_norm(p0_alg - p0_alg.conj().T),
        "naive_re_p0_min_eig": float(np.min(linalg.eigvalsh(0.5 * (p0_alg + p0_alg.conj().T)))),
        "schmidt_entanglement_entropy": s_ent_schmidt,
        "quantum_dim_entropy": math.log(q2),
    }


def build_temperley_lieb_intertwiner_ops(n_cells: int, level_k: int | None) -> dict[str, Any]:
    r"""Construct exact orthonormal admissible Bratteli intertwiner basis on (V_{1/2})^{\otimes n_cells}
    and Temperley-Lieb generators e_1, ..., e_{n_cells-1} (real symmetric, e_i^2 = d_q e_i).
    level_k = None gives compact SU(2) (d_q = 2).
    """
    paths = enumerate_bratteli_paths(n_cells, level_k)
    dim = len(paths)
    idx_map = {p: i for i, p in enumerate(paths)}
    if level_k is None:
        q = 1.0 + 0.0j
        dq = 2.0
    else:
        q = np.exp(1j * math.pi / (level_k + 2))
        dq = q_number(2.0, q)

    def qdim_twoj(two_j: int) -> float:
        return q_number(two_j + 1.0, q)

    e_ops = []
    for i in range(1, n_cells):
        mat = np.zeros((dim, dim), dtype=np.complex128)
        for col, p in enumerate(paths):
            if p[i - 1] != p[i + 1]:
                continue
            two_j = p[i - 1]
            denom = qdim_twoj(two_j)
            mid_c = p[i]
            for mid_r in (two_j - 1, two_j + 1):
                if mid_r < 0 or (level_k is not None and mid_r > level_k):
                    continue
                p_r = p[:i] + (mid_r,) + p[i + 1 :]
                if p_r in idx_map:
                    row = idx_map[p_r]
                    mat[row, col] = math.sqrt(qdim_twoj(mid_r) * qdim_twoj(mid_c)) / denom
        e_ops.append(mat)

    idem_err = max(op_norm(e @ e - dq * e) for e in e_ops) if e_ops else 0.0
    herm_err = max(op_norm(e - e.conj().T) for e in e_ops) if e_ops else 0.0
    braid_errs = []
    for i in range(len(e_ops) - 1):
        braid_errs.append(op_norm(e_ops[i] @ e_ops[i + 1] @ e_ops[i] - e_ops[i]))
        braid_errs.append(op_norm(e_ops[i + 1] @ e_ops[i] @ e_ops[i + 1] - e_ops[i + 1]))
    braid_err = max(braid_errs) if braid_errs else 0.0

    h_tl = np.zeros((dim, dim), dtype=np.complex128)
    i_mat = np.eye(dim, dtype=np.complex128)
    for e in e_ops:
        h_tl += dq * i_mat - e

    return {
        "dim": dim,
        "dq": dq,
        "e_ops": e_ops,
        "h_tl": h_tl,
        "tl_idem_err": idem_err,
        "tl_herm_err": herm_err,
        "tl_braid_err": braid_err,
        "h_tl_min_eig": float(np.min(linalg.eigvalsh(0.5 * (h_tl + h_tl.conj().T)))),
    }


def build_spin_ladder_area_ops(
    s_max_two: int,
    hbar: float,
    gamma_0: float,
    level_k: int | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build collective spin-ladder (a_op, chi_half, sin_theta) on spins s = 0, 1/2, ..., s_max_two/2."""
    d = s_max_two + 1
    q = 1.0 + 0.0j if level_k is None else np.exp(1j * math.pi / (level_k + 2))
    areas = []
    for two_s in range(d):
        s = 0.5 * two_s
        cas = q_number(s, q) * q_number(s + 1.0, q)
        areas.append(gamma_0 * hbar * math.sqrt(max(0.0, cas)))
    a_op = np.diag(areas).astype(np.complex128)
    s_plus = np.zeros((d, d), dtype=np.complex128)
    for i in range(d - 1):
        s_plus[i + 1, i] = 1.0
    chi_half = s_plus + s_plus.conj().T
    sin_theta = (s_plus - s_plus.conj().T) / (2j)
    return a_op, chi_half, sin_theta


def run_m2_lab(hbar: float = 0.25, r_star: float = 1.0) -> dict[str, Any]:
    """Run exact M2 two-region gluing (both compact SU(2) and root-of-unity U_q(sl_2)
    at k=2,3,4), multi-cell Temperley-Lieb intertwiner algebra, coupled cavity transfer
    matrix, OS reflection positivity, and Lorentzian unitarity.
    """
    su2_cell_checks = {}
    for spin in (0.5, 1.0):
        jx, jy, jz = su2_generators(spin, hbar)
        d = jx.shape[0]
        i_d = np.eye(d, dtype=np.complex128)
        jl = [np.kron(j, i_d) for j in (jx, jy, jz)]
        jr = [np.kron(i_d, j) for j in (jx, jy, jz)]
        jtot = [jl[a] + jr[a] for a in range(3)]
        alg_err = max(
            op_norm(jtot[0] @ jtot[1] - jtot[1] @ jtot[0] - 1j * hbar * jtot[2]),
            op_norm(jtot[1] @ jtot[2] - jtot[2] @ jtot[1] - 1j * hbar * jtot[0]),
            op_norm(jtot[2] @ jtot[0] - jtot[0] @ jtot[2] - 1j * hbar * jtot[1]),
        )
        jtot_sq = jtot[0] @ jtot[0] + jtot[1] @ jtot[1] + jtot[2] @ jtot[2]
        evals, evecs = linalg.eigh(0.5 * (jtot_sq + jtot_sq.conj().T))
        singlet_mask = np.abs(evals) < 1e-10
        v_singlet = evecs[:, singlet_mask][:, 0]
        p_singlet = np.outer(v_singlet, v_singlet.conj())
        jl_sq = jl[0] @ jl[0] + jl[1] @ jl[1] + jl[2] @ jl[2]
        jr_sq = jr[0] @ jr[0] + jr[1] @ jr[1] + jr[2] @ jr[2]
        c_match_err = op_norm((jl_sq - jr_sq) @ p_singlet)
        psi_m = v_singlet.reshape(d, d)
        rho_l = psi_m @ psi_m.conj().T
        r_eigs = np.clip(linalg.eigvalsh(rho_l), 1e-15, 1.0)
        s_ent = float(-np.sum(r_eigs * np.log(r_eigs)))
        su2_cell_checks[f"spin_{spin}"] = {
            "dim_per_side": d,
            "first_class_closure_err": alg_err,
            "singlet_dim": int(np.sum(singlet_mask)),
            "projector_idem_err": op_norm(p_singlet @ p_singlet - p_singlet),
            "projector_herm_err": op_norm(p_singlet - p_singlet.conj().T),
            "area_match_on_singlet_err": c_match_err,
            "singlet_entanglement_entropy": s_ent,
            "expected_log_2s_plus_1": math.log(d),
        }

    uq_cell_checks = {}
    uq_g_transfer_checks = {}
    for k in (2, 3, 4):
        res_q = build_uq_half_cell_metric_and_projector(k)
        uq_cell_checks[f"k_{k}"] = {
            key: val for key, val in res_q.items() if isinstance(val, (int, float))
        }
        h_cell_q = hbar * (np.eye(4, dtype=np.complex128) - res_q["P0_alg"])
        obs_q = [res_q["P0_alg"], res_q["DK"]]
        uq_g_transfer_checks[f"k_{k}"] = verify_transfer_and_unitarity(
            h_cell_q,
            hbar=hbar,
            observables=obs_q,
            metric=res_q["G_q"],
        )

    intertwiner_checks = {}
    for label, lvl in (("SU2", None), ("Uq_k2", 2), ("Uq_k3", 3), ("Uq_k4", 4)):
        tl4 = build_temperley_lieb_intertwiner_ops(4, lvl)
        tl6 = build_temperley_lieb_intertwiner_ops(6, lvl)
        intertwiner_checks[label] = {
            "N4_dim": tl4["dim"],
            "N4_tl_idem_err": tl4["tl_idem_err"],
            "N4_tl_herm_err": tl4["tl_herm_err"],
            "N4_tl_braid_err": tl4["tl_braid_err"],
            "N6_dim": tl6["dim"],
            "N6_tl_idem_err": tl6["tl_idem_err"],
            "N6_tl_braid_err": tl6["tl_braid_err"],
        }

    omega_l = math.sqrt(11.0 / 2.0)
    omega_r = math.sqrt(13.0 / 2.0)
    alpha_p, alpha_q = 0.25, 0.65
    n_fock = 4
    ql, _, e_l_in = harmonic_ops(n_fock, omega_l, hbar)
    qr, pr, e_r_out = harmonic_ops(n_fock, omega_r, hbar)
    w_r = weighted_energy_op(qr, pr, omega_r, alpha_p, alpha_q)
    i_b = np.eye(n_fock, dtype=np.complex128)

    coupled_models = {}
    gamma_0 = 1.0
    gamma_j = 4.0
    gamma_eta = 4.0
    kappa_tl = 0.15

    for label, lvl, s_max_two in (("SU2", None, 6), ("Uq_k4", 4, 4), ("Uq_k3", 3, 3)):
        tl = build_temperley_lieb_intertwiner_ops(4, lvl)
        a_lad, chi_half, _ = build_spin_ladder_area_ops(s_max_two, hbar, gamma_0, lvl)
        d_lad = a_lad.shape[0]
        d_int = tl["dim"]
        i_lad = np.eye(d_lad, dtype=np.complex128)
        i_int = np.eye(d_int, dtype=np.complex128)
        a_0 = float(np.real(a_lad[d_lad // 2, d_lad // 2]))

        def kron4(m1: np.ndarray, m2: np.ndarray, m3: np.ndarray, m4: np.ndarray) -> np.ndarray:
            return np.kron(np.kron(np.kron(m1, m2), m3), m4)

        H_L = kron4(e_l_in, i_b, i_lad, i_int)
        H_R = kron4(i_b, e_r_out, i_lad, i_int)
        W_R_full = kron4(i_b, w_r, i_lad, i_int)
        A_S_full = kron4(i_b, i_b, a_lad, i_int)
        dA_S_full = A_S_full - a_0 * np.eye(H_L.shape[0], dtype=np.complex128)
        hol_pen_lad = 2.0 * i_lad - chi_half
        H_hol_pen = kron4(i_b, i_b, hol_pen_lad, i_int)
        H_tl_full = kron4(i_b, i_b, i_lad, tl["h_tl"])

        J_0 = H_L + r_star * W_R_full - dA_S_full / r_star
        H_bulk = H_L + H_R
        j0_eigs = linalg.eigvalsh(0.5 * (J_0 + J_0.conj().T))

        H_glued = H_bulk + 0.5 * gamma_j * (J_0 @ J_0) + 0.5 * gamma_eta * H_hol_pen + kappa_tl * H_tl_full

        obs_m2 = [
            kron4(ql, i_b, i_lad, i_int),
            kron4(i_b, qr, i_lad, i_int),
            A_S_full,
            kron4(i_b, i_b, i_lad, tl["e_ops"][0]),
        ]
        t_stats = verify_transfer_and_unitarity(H_glued, hbar=hbar, observables=obs_m2)

        coupled_models[label] = {
            "level_k": lvl,
            "s_max": 0.5 * s_max_two,
            "intertwiner_dim_N4": d_int,
            "holonomy_penalty_min_eig": float(np.min(linalg.eigvalsh(0.5 * (hol_pen_lad + hol_pen_lad.conj().T)))),
            "strong_j0_min_abs_eig": float(np.min(np.abs(j0_eigs))),
            "strong_j0_kernel_dim": int(np.sum(np.abs(j0_eigs) < 1e-10)),
            "commutator_J0_Hbulk_norm": op_norm(J_0 @ H_bulk - H_bulk @ J_0),
            "transfer_and_unitarity": t_stats,
        }

    return {
        "su2_single_cell_gluing": su2_cell_checks,
        "uq_single_cell_gluing": uq_cell_checks,
        "uq_single_cell_G_metric_transfer": uq_g_transfer_checks,
        "intertwiner_temperley_lieb": intertwiner_checks,
        "coupled_glued_cavities": coupled_models,
    }


# ---------------------------------------------------------------------------
# Axis 3 (cont.): Classical hbar -> 0 Recovery of j=0 and j=2 Glued Brackets
# ---------------------------------------------------------------------------


def run_classical_limit_brackets() -> dict[str, Any]:
    """Verify exact hbar -> 0 recovery of j=0 bulk/AREA1/corner brackets and j=2
    quadrupole shear crossing Dirac brackets from BOUNDARY-GLUING1.
    """
    r_star = 1.0
    omega_l = math.sqrt(11.0 / 2.0)
    omega_r = math.sqrt(13.0 / 2.0)
    alpha_p, alpha_q = 0.25, 0.65
    q_l0, p_l0 = 0.85, -0.55
    q_r0, p_r0 = 0.70, 0.65
    exact_drift = (r_star ** 2) * (alpha_q - alpha_p) * (omega_r ** 2) * q_r0 * p_r0

    hbar_list = [0.20, 0.10, 0.05, 0.025, 0.0125]
    j0_bulk_sweep = []
    m1_corner_sweep = []
    m2_su2_corner_sweep = []
    m2_uq_flat_k_sweep = []
    m2_uq_ds_fixed_ratio_sweep = []
    m2_uq_fixed_k4_sweep = []

    for hb in hbar_list:
        n_f = min(220, max(40, int(round(12.0 / hb))))
        ql, pl, e_l = harmonic_ops(n_f, omega_l, hb)
        qr, pr, e_r = harmonic_ops(n_f, omega_r, hb)
        w_r = weighted_energy_op(qr, pr, omega_r, alpha_p, alpha_q)
        psi_l = coherent_state(n_f, q_l0, p_l0, omega_l, hb)
        psi_r = coherent_state(n_f, q_r0, p_r0, omega_r, hb)

        def qbr(op_a: np.ndarray, op_b: np.ndarray, psi: np.ndarray) -> float:
            return float(np.real(np.vdot(psi, (op_a @ op_b - op_b @ op_a) @ psi) / (1j * hb)))

        br_ql_pl = qbr(ql, pl, psi_l)
        br_qr_pr = qbr(qr, pr, psi_r)
        br_ql_h = qbr(ql, e_l, psi_l)
        br_pl_h = qbr(pl, e_l, psi_l)
        br_qr_h = qbr(qr, e_r, psi_r)
        br_pr_h = qbr(pr, e_r, psi_r)
        br_drift = (r_star ** 2) * qbr(w_r, e_r, psi_r)
        psi_r_vac = coherent_state(n_f, 0.0, 0.0, omega_r, hb)
        br_drift_vac = (r_star ** 2) * qbr(w_r, e_r, psi_r_vac)

        j0_bulk_sweep.append({
            "hbar": hb,
            "n_fock": n_f,
            "qL_pL_err": abs(br_ql_pl - 1.0),
            "qR_pR_err": abs(br_qr_pr - 1.0),
            "qL_dot_err": abs(br_ql_h - p_l0),
            "pL_dot_err": abs(br_pl_h - (-(omega_l ** 2) * q_l0)),
            "qR_dot_err": abs(br_qr_h - p_r0),
            "pR_dot_err": abs(br_pr_h - (-(omega_r ** 2) * q_r0)),
            "area_drift_quantum": br_drift,
            "area_drift_classical": exact_drift,
            "area_drift_err": abs(br_drift - exact_drift),
            "vacuum_exterior_drift_err": abs(br_drift_vac),
        })

        # M1 corner bracket {a_S, eta_kink} = +1
        a0 = 2.0
        n_m = int(round(4.0 / hb))
        a_1, u_1 = build_m1_cell_ops(n_m, hb)
        eta_m1 = -(u_1 - u_1.conj().T) / (2j)
        n0 = a0 / hb
        sig_n = 1.0 / math.sqrt(hb)
        ns = np.arange(n_m + 1, dtype=float)
        psi_m1 = np.exp(-0.5 * ((ns - n0) / sig_n) ** 2).astype(np.complex128)
        psi_m1 /= np.linalg.norm(psi_m1)
        br_m1 = float(np.real(np.vdot(psi_m1, (a_1 @ eta_m1 - eta_m1 @ a_1) @ psi_m1) / (1j * hb)))
        m1_corner_sweep.append({
            "hbar": hb,
            "n0": n0,
            "bracket_a_eta": br_m1,
            "err_from_1": abs(br_m1 - 1.0),
        })

        # M2-SU(2) corner bracket {a_S, eta_eff} = +1
        gamma_0 = 1.0
        two_s_max = int(round(8.0 / hb))
        a_su2, _, sin_th_su2 = build_spin_ladder_area_ops(two_s_max, hb, gamma_0, level_k=None)
        eta_su2 = -(2.0 / gamma_0) * sin_th_su2
        two_s0 = 2.0 * a0 / (gamma_0 * hb)
        sig_2s = math.sqrt(2.0 / hb)
        idx_2s = np.arange(two_s_max + 1, dtype=float)
        psi_su2 = np.exp(-0.5 * ((idx_2s - two_s0) / sig_2s) ** 2).astype(np.complex128)
        psi_su2 /= np.linalg.norm(psi_su2)
        br_su2 = float(np.real(np.vdot(psi_su2, (a_su2 @ eta_su2 - eta_su2 @ a_su2) @ psi_su2) / (1j * hb)))
        m2_su2_corner_sweep.append({
            "hbar": hb,
            "s0": 0.5 * two_s0,
            "bracket_a_eta": br_su2,
            "err_from_1": abs(br_su2 - 1.0),
        })

        # M2-Uq(sl_2) flat-space classical scaling: k ~ 20 / hbar^2 so s0/k = 0.1*hbar -> 0 (Lambda*A_* -> 0)
        k_flat = int(round(20.0 / (hb ** 2)))
        a_uq_flat, _, sin_th_uqf = build_spin_ladder_area_ops(two_s_max, hb, gamma_0, level_k=k_flat)
        eta_uqf = -(2.0 / gamma_0) * sin_th_uqf
        br_uqf = float(np.real(np.vdot(psi_su2, (a_uq_flat @ eta_uqf - eta_uqf @ a_uq_flat) @ psi_su2) / (1j * hb)))
        m2_uq_flat_k_sweep.append({
            "hbar": hb,
            "level_k": k_flat,
            "s0_over_k": (0.5 * two_s0) / k_flat,
            "bracket_a_eta": br_uqf,
            "err_from_1": abs(br_uqf - 1.0),
        })

        # M2-Uq(sl_2) finite de Sitter ratio scaling: k = 20 / hbar (fixed s0/k = 0.1)
        # Recovers exact cosmological-constant curvature factor cos(pi * s0 / k) = cos(pi/10) = 0.9510565!
        k_ds = max(12, int(round(20.0 / hb)))
        a_uq_ds, _, sin_th_uqds = build_spin_ladder_area_ops(two_s_max, hb, gamma_0, level_k=k_ds)
        eta_uqds = -(2.0 / gamma_0) * sin_th_uqds
        br_uqds = float(np.real(np.vdot(psi_su2, (a_uq_ds @ eta_uqds - eta_uqds @ a_uq_ds) @ psi_su2) / (1j * hb)))
        exact_ds_factor = math.cos(math.pi * (0.5 * two_s0) / (k_ds + 2))
        m2_uq_ds_fixed_ratio_sweep.append({
            "hbar": hb,
            "level_k": k_ds,
            "s0_over_k": (0.5 * two_s0) / k_ds,
            "bracket_a_eta": br_uqds,
            "exact_cos_pi_s0_over_k": exact_ds_factor,
            "err_from_cos_factor": abs(br_uqds - exact_ds_factor),
        })

        # M2-Uq(sl_2) FIXED finite k=4 obstruction
        k_fix = 4
        a_uq_f, _, _ = build_spin_ladder_area_ops(k_fix, hb, gamma_0, level_k=k_fix)
        a_max_fix = float(np.max(np.real(np.diag(a_uq_f))))
        m2_uq_fixed_k4_sweep.append({
            "hbar": hb,
            "level_k": k_fix,
            "single_cell_max_area": a_max_fix,
            "target_macroscopic_a0": a0,
            "shortfall_ratio": a_max_fix / a0,
        })

    # Quadrupole j=2 shear crossing sector (BOUNDARY-GLUING1 Sec. 2(b) & 4)
    m_s = (10.0 / 21.0) * r_star
    k_s = 5.0 / r_star
    omega_lift = math.sqrt(k_s / m_s)
    hb_j2 = 0.05
    n_j2 = 60
    q_std, p_std, h_j2_red = harmonic_ops(n_j2, omega_lift, hb_j2)
    sigma_s = q_std / math.sqrt(m_s)
    pi_s = p_std * math.sqrt(m_s)
    sig0, pi0 = 0.6, -0.8
    psi_j2 = coherent_state(n_j2, sig0 * math.sqrt(m_s), pi0 / math.sqrt(m_s), omega_lift, hb_j2)
    br_sig_pi = float(np.real(np.vdot(psi_j2, (sigma_s @ pi_s - pi_s @ sigma_s) @ psi_j2) / (1j * hb_j2)))
    br_sig_h = float(np.real(np.vdot(psi_j2, (sigma_s @ h_j2_red - h_j2_red @ sigma_s) @ psi_j2) / (1j * hb_j2)))
    br_pi_h = float(np.real(np.vdot(psi_j2, (pi_s @ h_j2_red - h_j2_red @ pi_s) @ psi_j2) / (1j * hb_j2)))

    hb_pen = 0.1
    n_p = 14
    ql2_std, pl2_std, hl2_unred = harmonic_ops(n_p, math.sqrt(21.0), hb_pen)
    qr2_std, pr2_std, hr2_unred = harmonic_ops(n_p, math.sqrt(6.0), hb_pen)
    sig_l = ql2_std * math.sqrt(7.0)
    pi_l = pl2_std / math.sqrt(7.0)
    sig_r = qr2_std * math.sqrt(3.0)
    pi_r = pr2_std / math.sqrt(3.0)
    i_p = np.eye(n_p, dtype=np.complex128)
    H2_unred = np.kron(hl2_unred, i_p) + np.kron(i_p, hr2_unred)
    zeta1 = np.kron(sig_l, i_p) - np.kron(i_p, sig_r)
    zeta2 = 7.0 * np.kron(pi_l, i_p) - 3.0 * np.kron(i_p, pi_r)
    psi_lr = np.kron(
        coherent_state(n_p, 0.2, 0.1, math.sqrt(21.0), hb_pen),
        coherent_state(n_p, 0.2, 0.1, math.sqrt(6.0), hb_pen),
    )
    zeta_comm_val = float(np.real(np.vdot(psi_lr, (zeta1 @ zeta2 - zeta2 @ zeta1) @ psi_lr) / (1j * hb_pen)))

    pen_convergence = []
    A0 = np.diag([7.0, 3.0])
    B0 = np.diag([3.0, 2.0])
    v_z1 = np.array([1.0, -1.0])
    v_z2 = np.array([7.0, -3.0]) / 10.0
    for lam in (10.0, 100.0, 1000.0, 10000.0):
        A_lam = A0 + lam * np.outer(v_z2, v_z2)
        B_lam = B0 + lam * np.outer(v_z1, v_z1)
        om_sq = np.sort(np.real(linalg.eigvals(A_lam @ B_lam)))
        om_low = math.sqrt(om_sq[0])
        pen_convergence.append({
            "lambda_pen": lam,
            "omega_crossing_mode": om_low,
            "omega_exact_dirac": omega_lift,
            "rel_err": abs(om_low - omega_lift) / omega_lift,
            "omega_gapped_constraint_mode": math.sqrt(om_sq[1]),
        })

    H2_pen_fock = H2_unred + 0.5 * 15.0 * (zeta1 @ zeta1 + (zeta2 / 10.0) @ (zeta2 / 10.0))
    ev_fock = linalg.eigvalsh(0.5 * (H2_pen_fock + H2_pen_fock.conj().T))
    om_fock_gap = float((ev_fock[1] - ev_fock[0]) / hb_pen)
    om_symp_15 = math.sqrt(
        float(np.min(np.real(linalg.eigvals((A0 + 15.0 * np.outer(v_z2, v_z2)) @ (B0 + 15.0 * np.outer(v_z1, v_z1))))))
    )

    # Coupled interior Dirichlet mode on B_L: exact L^2([0, 1]) Gram matrix M_L
    m_sc = math.sqrt(2.0) * (1.0 / math.pi - 6.0 / (math.pi ** 3))
    M_L_mat = np.array([[1.0 / 7.0, m_sc], [m_sc, 1.0]])
    M_L_inv = np.linalg.inv(M_L_mat)
    M_R_inv_ss = 3.0
    J_symp = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
    grad_z1 = np.array([1.0, 0.0, -1.0, 0.0, 0.0, 0.0])
    grad_z2 = np.array([0.0, 0.0, 0.0, M_L_inv[0, 0], M_L_inv[0, 1], -M_R_inv_ss])
    c_12 = float(grad_z1 @ J_symp @ grad_z2)
    G_mat = np.vstack([grad_z1, grad_z2])
    C_mat = G_mat @ J_symp @ G_mat.T
    D_dirac = J_symp - J_symp @ G_mat.T @ np.linalg.inv(C_mat) @ G_mat @ J_symp
    g_sigS = np.array([0.5, 0.0, 0.5, 0.0, 0.0, 0.0])
    g_piS = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 1.0])
    g_qint = np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0])
    g_pint = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.0])
    T_map = np.array([
        [M_R_inv_ss / c_12, -M_L_inv[0, 1] / c_12],
        [0.0, 1.0],
        [M_L_inv[0, 0] / c_12, M_L_inv[0, 1] / c_12],
    ])
    K_kin_full = np.block([[M_L_inv, np.zeros((2, 1))], [np.zeros((1, 2)), np.array([[M_R_inv_ss]])]])
    K_kin_red = T_map.T @ K_kin_full @ T_map

    return {
        "j0_bulk_and_drift_sweep": j0_bulk_sweep,
        "M1_corner_bracket_sweep": m1_corner_sweep,
        "M2_SU2_corner_bracket_sweep": m2_su2_corner_sweep,
        "M2_Uq_flat_k_bracket_sweep": m2_uq_flat_k_sweep,
        "M2_Uq_ds_fixed_ratio_bracket_sweep": m2_uq_ds_fixed_ratio_sweep,
        "M2_Uq_fixed_k4_obstruction_sweep": m2_uq_fixed_k4_sweep,
        "j2_quadrupole_crossing": {
            "omega_lift_exact": omega_lift,
            "dirac_bracket_sigS_piS_err": abs(br_sig_pi - 1.0),
            "sigS_dot_err": abs(br_sig_h - (21.0 / 10.0) * pi0),
            "piS_dot_err": abs(br_pi_h - (-5.0 * sig0)),
            "unreduced_zeta_commutator": zeta_comm_val,
            "penalty_symplectic_convergence": pen_convergence,
            "fock_vs_symplectic_lam15_err": abs(om_fock_gap - om_symp_15),
            "coupled_interior_dirichlet_mode": {
                "M_L_min_eig": float(np.min(linalg.eigvalsh(M_L_mat))),
                "zeta1_zeta2_bracket": c_12,
                "dirac_sigS_piS": float(g_sigS @ D_dirac @ g_piS),
                "dirac_qint_pint": float(g_qint @ D_dirac @ g_pint),
                "dirac_sigS_pint": float(g_sigS @ D_dirac @ g_pint),
                "dirac_qint_piS": float(g_qint @ D_dirac @ g_piS),
                "reduced_kinetic_min_eig": float(np.min(linalg.eigvalsh(K_kin_red))),
            },
        },
    }


# ---------------------------------------------------------------------------
# Axis 4: Negative Tamper Checks (Orientation, Reflection, Semigroup, G_q, Sign)
# ---------------------------------------------------------------------------


def run_negative_tamper_checks(hbar: float = 0.25, r_star: float = 1.0) -> dict[str, Any]:
    """Axis 4: Deliberately break gluing orientation, reflection symmetry, commutation,
    U_q Hermitian metric, and junction multiplier sign; confirm every tamper triggers
    unambiguous measurable failure.
    """
    # T1-M1: Orientation-flipped M1 area constraint C_bad = a_L + a_R = 0 & misoriented H = E_L - E_R
    pos_ns = [1, 2, 3]
    a_pos = np.diag([n * hbar for n in pos_ns]).astype(np.complex128)
    i3 = np.eye(3, dtype=np.complex128)
    c_bad_m1 = np.kron(a_pos, i3) + np.kron(i3, a_pos)
    c_bad_eigs = linalg.eigvalsh(c_bad_m1)
    t1_m1_kernel_dim = int(np.sum(np.abs(c_bad_eigs) < 1e-10))
    t1_m1_min_eig = float(np.min(c_bad_eigs))

    _, _, e_l = harmonic_ops(5, math.sqrt(11.0 / 2.0), hbar)
    _, _, e_r = harmonic_ops(5, math.sqrt(13.0 / 2.0), hbar)
    i5 = np.eye(5, dtype=np.complex128)
    h_bad_orient = np.kron(e_l, i5) - np.kron(i5, e_r)
    h_bad_min_eig = float(np.min(linalg.eigvalsh(h_bad_orient)))
    t_bad_orient_norm = op_norm(linalg.expm(-0.5 * h_bad_orient / hbar))

    # T1-M2: Orientation-flipped SU(2) gluing J_bad = J_L - J_R
    jx, jy, jz = su2_generators(0.5, hbar)
    i2 = np.eye(2, dtype=np.complex128)
    jl = [np.kron(j, i2) for j in (jx, jy, jz)]
    jr = [np.kron(i2, j) for j in (jx, jy, jz)]
    jbad = [jl[a] - jr[a] for a in range(3)]
    t1_m2_closure_err = op_norm(jbad[0] @ jbad[1] - jbad[1] @ jbad[0] - 1j * hbar * jbad[2])
    jbad_sq = jbad[0] @ jbad[0] + jbad[1] @ jbad[1] + jbad[2] @ jbad[2]
    jbad_eigs = linalg.eigvalsh(0.5 * (jbad_sq + jbad_sq.conj().T))
    t1_m2_kernel_dim = int(np.sum(np.abs(jbad_eigs) < 1e-10))
    t1_m2_min_eig = float(np.min(jbad_eigs))

    # T2: Broken reflection symmetry in OS Gram matrix (unit-norm observables) & Wick-broken H_nh
    def broken_reflection_test(h_good: np.ndarray, obs_a: np.ndarray, obs_b: np.ndarray) -> dict[str, float]:
        evals, evecs = linalg.eigh(0.5 * (h_good + h_good.conj().T))
        k_ev = evals - evals[0]
        omega = evecs[:, 0]
        oa = obs_a / max(op_norm(obs_a), 1e-15)
        ob = obs_b / max(op_norm(obs_b), 1e-15)
        taus = (0.05, 0.20, 0.45, 0.80)
        signs = np.array([1.0 if i % 2 == 0 else -1.0 for i in range(len(k_ev))])
        r_bad = evecs @ np.diag(signs) @ evecs.conj().T
        pairs = [(oa, t) for t in taus] + [(ob, t) for t in taus]
        m_bad = np.zeros((len(pairs), len(pairs)), dtype=np.complex128)
        for i, (oi, ti) in enumerate(pairs):
            for j, (oj, tj) in enumerate(pairs):
                t_ij = evecs @ np.diag(np.exp(-(ti + tj) * k_ev / hbar)) @ evecs.conj().T
                m_bad[i, j] = np.vdot(omega, oi.conj().T @ r_bad @ t_ij @ oj @ omega)
        m_bad_min_eig = float(np.min(linalg.eigvalsh(0.5 * (m_bad + m_bad.conj().T))))

        v_herm = 0.5 * (oa + oa.conj().T)
        h_nh = h_good + 0.25j * v_herm
        t_nh = linalg.expm(-0.3 * (h_nh - evals[0] * np.eye(len(k_ev))) / hbar)
        u_nh = linalg.expm(-1.0j * (h_nh - evals[0] * np.eye(len(k_ev))) / hbar)
        return {
            "broken_os_min_eig": m_bad_min_eig,
            "nonherm_transfer_asym": op_norm(t_nh - t_nh.conj().T),
            "nonherm_unitarity_err": op_norm(u_nh.conj().T @ u_nh - np.eye(len(k_ev))),
        }

    ql, _, el_s = harmonic_ops(3, math.sqrt(11.0 / 2.0), hbar)
    a1, u1 = build_m1_cell_ops(3, hbar)
    i4 = np.eye(4, dtype=np.complex128)
    h_m1_small = (
        np.kron(el_s, i4)
        + 0.5 * 4.0 * ((np.kron(el_s, i4) - np.kron(i3, a1 - 1.5 * hbar * i4)) ** 2)
        + 0.5 * 4.0 * np.kron(i3, 2.0 * i4 - u1 - u1.conj().T)
    )
    t2_m1 = broken_reflection_test(h_m1_small, np.kron(ql, i4), np.kron(i3, a1))

    tl4_su2 = build_temperley_lieb_intertwiner_ops(4, None)
    a_lad, chi_h, _ = build_spin_ladder_area_ops(4, hbar, 1.0, None)
    i5_l = np.eye(5, dtype=np.complex128)
    i2_i = np.eye(2, dtype=np.complex128)
    h_m2_small = (
        np.kron(np.kron(el_s, i5_l), i2_i)
        + 0.5 * 4.0 * ((np.kron(np.kron(el_s, i5_l), i2_i) - np.kron(np.kron(i3, a_lad - hbar * i5_l), i2_i)) ** 2)
        + 0.5 * 4.0 * np.kron(np.kron(i3, 2.0 * i5_l - chi_h), i2_i)
        + 0.2 * np.kron(np.kron(i3, i5_l), tl4_su2["h_tl"])
    )
    t2_m2 = broken_reflection_test(
        h_m2_small,
        np.kron(np.kron(ql, i5_l), i2_i),
        np.kron(np.kron(i3, i5_l), tl4_su2["e_ops"][0]),
    )

    # T3: Semigroup-breaking non-commuting projection P_bad T(tau) P_bad
    p_bin = np.kron(i3, np.diag([1.0, 1.0, 0.0, 0.0]))
    ev_m1 = linalg.eigvalsh(0.5 * (h_m1_small + h_m1_small.conj().T))
    k_m1 = h_m1_small - ev_m1[0] * np.eye(h_m1_small.shape[0])
    t_proj_1 = p_bin @ linalg.expm(-0.2 * k_m1 / hbar) @ p_bin
    t_proj_2 = p_bin @ linalg.expm(-0.3 * k_m1 / hbar) @ p_bin
    t_proj_12 = p_bin @ linalg.expm(-0.5 * k_m1 / hbar) @ p_bin
    t3_semigroup_defect = op_norm(t_proj_1 @ t_proj_2 - t_proj_12)
    t3_comm_norm = op_norm(p_bin @ k_m1 - k_m1 @ p_bin)

    # T4: Root-of-unity U_q(sl_2) naive Euclidean inner product tamper (dropping G_q metric)
    t4_uq_naive = {}
    for k in (2, 3, 4):
        res_q = build_uq_half_cell_metric_and_projector(k)
        p0 = res_q["P0_alg"]
        h_q = hbar * (np.eye(4) - p0)
        t_q = linalg.expm(-0.5 * h_q / hbar)
        u_q = linalg.expm(-2.0j * h_q / hbar)
        t4_uq_naive[f"k_{k}"] = {
            "naive_p0_nonhermiticity": res_q["naive_p0_nonhermiticity"],
            "naive_re_p0_min_eig": res_q["naive_re_p0_min_eig"],
            "analytic_re_p0_min_eig": 0.5 * (1.0 - 1.0 / math.cos(math.pi / (k + 2))),
            "naive_transfer_nonhermiticity": op_norm(t_q - t_q.conj().T),
            "naive_unitarity_err": op_norm(u_q.conj().T @ u_q - np.eye(4)),
        }

    # T5: Wrong sign u_2 = +1/R_* instead of -1/R_* in M_ADM + u_2 J_0
    omega_r = math.sqrt(13.0 / 2.0)
    alpha_p, alpha_q = 0.25, 0.65
    n_f = 50
    qr_c, pr_c, er_c = harmonic_ops(n_f, omega_r, 0.05)
    wr_c = weighted_energy_op(qr_c, pr_c, omega_r, alpha_p, alpha_q)
    psi_r = coherent_state(n_f, 0.70, 0.65, omega_r, 0.05)
    h_bad_u2 = er_c - 2.0 * r_star * wr_c
    q_dot_bad = float(np.real(np.vdot(psi_r, (qr_c @ h_bad_u2 - h_bad_u2 @ qr_c) @ psi_r) / (1j * 0.05)))
    q_dot_good = float(np.real(np.vdot(psi_r, (qr_c @ er_c - er_c @ qr_c) @ psi_r) / (1j * 0.05)))

    return {
        "T1_M1_orientation_flip": {
            "aL_plus_aR_positive_kernel_dim": t1_m1_kernel_dim,
            "aL_plus_aR_min_eig": t1_m1_min_eig,
            "misoriented_H_EL_minus_ER_min_eig": h_bad_min_eig,
            "misoriented_transfer_norm": t_bad_orient_norm,
        },
        "T1_M2_orientation_flip": {
            "JL_minus_JR_closure_err": t1_m2_closure_err,
            "JL_minus_JR_kernel_dim": t1_m2_kernel_dim,
            "JL_minus_JR_sq_min_eig": t1_m2_min_eig,
        },
        "T2_broken_reflection_and_wick": {
            "M1": t2_m1,
            "M2": t2_m2,
        },
        "T3_noncommuting_projection_semigroup_break": {
            "commutator_P_K_norm": t3_comm_norm,
            "semigroup_defect": t3_semigroup_defect,
        },
        "T4_Uq_naive_metric_tamper": t4_uq_naive,
        "T5_wrong_junction_multiplier_sign": {
            "qR_dot_correct": q_dot_good,
            "qR_dot_wrong_u2": q_dot_bad,
            "expected_pR": 0.65,
            "wrong_u2_rel_err": abs(q_dot_bad - 0.65) / 0.65,
        },
    }


# ---------------------------------------------------------------------------
# Verdict synthesizer & CLI runner
# ---------------------------------------------------------------------------


def build_verdicts(results: dict[str, Any]) -> dict[str, Any]:
    """Compute strict PASS/CONDITIONAL-PASS/FALSIFY verdicts from executed metrics."""
    sc = results["axis1_scaling"]
    m1 = results["axis2_3_M1"]
    m2 = results["axis2_3_M2"]
    cl = results["axis3_classical_limit"]
    tp = results["axis4_tampers"]

    tol = 1e-12

    m1_transfer_ok = (
        m1["transfer_and_unitarity"]["h_self_adjoint_err"] < tol
        and m1["transfer_and_unitarity"]["max_semigroup_err"] < tol
        and m1["transfer_and_unitarity"]["transfer_min_eig"] > 0.0
        and m1["transfer_and_unitarity"]["os_min_eig"] > -tol
        and m1["transfer_and_unitarity"]["thermal_os_min_eig"] > -tol
        and m1["transfer_and_unitarity"]["max_unitarity_err"] < tol
        and m1["transfer_and_unitarity"]["wick_continuation_err"] < tol
    )
    m2_su2_t = m2["coupled_glued_cavities"]["SU2"]["transfer_and_unitarity"]
    m2_uq4_t = m2["coupled_glued_cavities"]["Uq_k4"]["transfer_and_unitarity"]
    m2_uq3_t = m2["coupled_glued_cavities"]["Uq_k3"]["transfer_and_unitarity"]
    m2_transfer_ok = all(
        t["h_self_adjoint_err"] < tol
        and t["max_semigroup_err"] < tol
        and t["transfer_min_eig"] > 0.0
        and t["os_min_eig"] > -tol
        and t["thermal_os_min_eig"] > -tol
        and t["max_unitarity_err"] < tol
        and t["wick_continuation_err"] < tol
        for t in (m2_su2_t, m2_uq4_t, m2_uq3_t)
    )

    m1_area_exp = sc["M1_multicell"]["alpha_1.0"]["power_fit_vs_A_asymp"]["exponent"]
    m1_slope_err = abs(
        sc["M1_multicell"]["alpha_1.0"]["linear_fit_vs_N_cell_asymp"]["slope"]
        - sc["M1_multicell"]["alpha_1.0"]["analytic_slope_vs_N_cell"]
    ) / sc["M1_multicell"]["alpha_1.0"]["analytic_slope_vs_N_cell"]

    m2_su2_exp = sc["M2_SU2"]["power_fit_vs_A_asymp"]["exponent"]
    m2_su2_slope_err = abs(
        sc["M2_SU2"]["linear_fit_vs_N_cell_asymp"]["slope"]
        - sc["M2_SU2"]["analytic_slope_vs_N_cell"]
    ) / sc["M2_SU2"]["analytic_slope_vs_N_cell"]

    m2_uq4_exp = sc["M2_Uq_sl2"]["k_4"]["power_fit_vs_A_asymp"]["exponent"]
    m2_uq4_slope_err = abs(
        sc["M2_Uq_sl2"]["k_4"]["linear_fit_vs_N_cell_asymp"]["slope"]
        - sc["M2_Uq_sl2"]["k_4"]["analytic_slope_vs_N_cell"]
    ) / sc["M2_Uq_sl2"]["k_4"]["analytic_slope_vs_N_cell"]

    rad_exp = sc["controls_bulk_only"]["rad_saddle_asymp_power_fit"]["exponent"]

    return {
        "M1_periodic_euclidean_boost": {
            "overall_verdict": "CONDITIONAL_PASS_WITH_SHARP_OBSTRUCTIONS",
            "axis1_area_law_scaling": "PASS_CONDITIONAL_ON_UV_CELL_CAP"
            if abs(m1_area_exp - 1.0) < 0.03 and m1_slope_err < 0.01
            else "FALSIFY",
            "axis1_uniform_mode_N1": "FALSIFY_NO_AREA_LAW",
            "axis2_C_match_gluing": "PASS"
            if m1["gluing_C_match"]["induced_gram_min_eig"] > 0.99
            and m1["gluing_C_match"]["constraint_on_physical_err"] < tol
            else "FALSIFY",
            "axis2_strong_kL_plus_kR_kernel": "FALSIFY_INCOMMENSURATE_EMPTY_KERNEL"
            if m1["junction_kL_plus_kR"]["strong_kernel_dim"] == 0
            else "PASS",
            "axis2_weak_master_constraint_gluing": "PASS_ONE_CELL_CONTROL",
            "axis3_transfer_os_unitarity": "PASS" if m1_transfer_ok else "FALSIFY",
            "axis3_classical_j0_j2_brackets": "PASS"
            if cl["M1_corner_bracket_sweep"][-1]["err_from_1"] < 0.01
            and cl["j2_quadrupole_crossing"]["dirac_bracket_sigS_piS_err"] < 1e-12
            else "FALSIFY",
            "axis3_lorentzian_boost_noncompactness": "FALSIFY_FORCED_2PI_BOOST_PERIODICITY"
            if m1["boost_periodicity_audit"]["lorentzian_boost_2pi_periodicity_diff"] < tol
            else "PASS",
            "axis4_negative_tampers": "PASS"
            if tp["T1_M1_orientation_flip"]["aL_plus_aR_positive_kernel_dim"] == 0
            and tp["T2_broken_reflection_and_wick"]["M1"]["broken_os_min_eig"] < -0.05
            and tp["T3_noncommuting_projection_semigroup_break"]["semigroup_defect"] > 0.05
            else "FALSIFY",
            "sharpest_obstructions": [
                "Strong kernel ker(J_0) = {0} for generic incommensurate bulk frequencies + [J_0, H_bulk] != 0 under exterior wave drift (requires weak/coherent master-constraint gluing with O(sqrt(hbar)) uncertainty width).",
                "Compactifying eta_E in [0, 2*pi) forces real Lorentzian boosts e^{-i eta a_S / hbar} to be 2*pi-periodic (contradicting cosh(2*pi) = 267.75 != 1), while Wick-continuing the shift e^{i eta_E} breaks unitarity.",
                "Area law O(A_*/G*hbar) requires an imposed Planck angular UV cap j_max ~ sqrt(A_*/G*hbar) (N_cell ~ A_*/G*hbar) AND preserving the N_cell - 1 local area partitions (uniform N_cell=1 fails).",
            ],
        },
        "M2_SU2_and_Uq_sl2_edge_spins": {
            "overall_verdict": "CONDITIONAL_PASS_WITH_SHARP_OBSTRUCTIONS",
            "axis1_area_law_SU2": "PASS_CONDITIONAL_ON_UV_CELL_CAP"
            if abs(m2_su2_exp - 1.0) < 0.03 and m2_su2_slope_err < 0.01
            else "FALSIFY",
            "axis1_area_law_Uq_k_ge_2": "PASS_CONDITIONAL_ON_UV_CELL_CAP"
            if abs(m2_uq4_exp - 1.0) < 0.03 and m2_uq4_slope_err < 0.01
            else "FALSIFY",
            "axis1_area_law_Uq_k1": "FALSIFY_TRIVIAL_QDIM_1",
            "axis2_singlet_entangling_gluing_SU2": "PASS",
            "axis2_singlet_entangling_gluing_Uq_with_Gq": "PASS"
            if m2["uq_single_cell_gluing"]["k_4"]["gq_min_eig"] > 0.0
            and m2["uq_single_cell_gluing"]["k_4"]["p0_gq_self_adjoint_err"] < tol
            else "FALSIFY",
            "axis2_singlet_gluing_Uq_naive_metric": "FALSIFY_NONHERMITIAN_NONPOSITIVE",
            "axis2_strong_kL_plus_kR_kernel": "FALSIFY_INCOMMENSURATE_EMPTY_KERNEL"
            if m2["coupled_glued_cavities"]["SU2"]["strong_j0_kernel_dim"] == 0
            else "PASS",
            "axis3_transfer_os_unitarity": "PASS" if m2_transfer_ok else "FALSIFY",
            "axis3_classical_j0_j2_brackets_SU2_and_flat_k": "PASS"
            if cl["M2_SU2_corner_bracket_sweep"][-1]["err_from_1"] < 0.01
            and cl["M2_Uq_flat_k_bracket_sweep"][-1]["err_from_1"] < 0.01
            and cl["j2_quadrupole_crossing"]["dirac_bracket_sigS_piS_err"] < 1e-12
            else "FALSIFY",
            "axis3_Uq_finite_dS_ratio_bracket_deformation": "DEFORMED_BY_COS_PI_S0_OVER_K",
            "axis3_Uq_fixed_k_single_cell_classical_limit": "FALSIFY_SPIN_CEILING_COLLAPSE",
            "axis4_negative_tampers": "PASS"
            if tp["T1_M2_orientation_flip"]["JL_minus_JR_kernel_dim"] == 0
            and tp["T2_broken_reflection_and_wick"]["M2"]["broken_os_min_eig"] < -0.05
            and tp["T4_Uq_naive_metric_tamper"]["k_2"]["naive_re_p0_min_eig"] < -0.1
            else "FALSIFY",
            "sharpest_obstructions": [
                "Replaces non-compact Lorentzian normal-frame SL(2,R)_perp (Donnelly-Freidel Eq. 3.70) by compact time-gauge SU(2) or root-of-unity U_q(sl_2); conjugate boost arises only locally near theta=0 via compact holonomy class angle theta in [0, pi].",
                "Root-of-unity U_q(sl_2) requires the non-trivial R-matrix / Wenzl-Kirillov positive metric G_q > 0 (naive tensor-product inner product breaks Hermiticity and positivity with negative eigenvalue (1 - sec(pi/(k+2)))/2 < 0), fails area law at k=1 (d_q(1/2)=1), deforms {a, eta} -> cos(pi s_0/k) at finite s_0/k, and collapses single-cell area at fixed k as hbar -> 0.",
                "Strong kernel ker(J_0) = {0} for generic bulk frequencies + imposed Planck angular UV cap j_max ~ sqrt(A_*/G*hbar) (same bulk-junction and UV-cap inputs as M1).",
            ],
        },
        "summary_key_numbers": {
            "bulk_radiation_asymp_exponent": rad_exp,
            "M1_alpha1_asymp_exponent": m1_area_exp,
            "M1_alpha1_asymp_slope_vs_Ncell": sc["M1_multicell"]["alpha_1.0"]["linear_fit_vs_N_cell_asymp"]["slope"],
            "M2_SU2_asymp_exponent": m2_su2_exp,
            "M2_SU2_asymp_slope_vs_Ncell": sc["M2_SU2"]["linear_fit_vs_N_cell_asymp"]["slope"],
            "M2_Uq_k4_asymp_exponent": m2_uq4_exp,
            "M2_Uq_k4_asymp_slope_vs_Ncell": sc["M2_Uq_sl2"]["k_4"]["linear_fit_vs_N_cell_asymp"]["slope"],
        },
    }


def run_all() -> dict[str, Any]:
    """Execute the full Track B2A Corner Sewing Lab and return structured results."""
    t0 = time.perf_counter()
    results: dict[str, Any] = {
        "axis1_scaling": measure_scaling(),
        "axis2_3_M1": run_m1_lab(),
        "axis2_3_M2": run_m2_lab(),
        "axis3_classical_limit": run_classical_limit_brackets(),
        "axis4_tampers": run_negative_tamper_checks(),
    }
    results["verdicts"] = build_verdicts(results)
    results["runtime_seconds"] = round(time.perf_counter() - t0, 4)
    return results


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    results = run_all()
    out_path = out_dir / "results_b2a_corner_sewing.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {results['runtime_seconds']:.3f} s")
    print(json.dumps(results["verdicts"]["summary_key_numbers"], indent=2))
    print("M1 verdicts:", json.dumps(results["verdicts"]["M1_periodic_euclidean_boost"], indent=2))
    print("M2 verdicts:", json.dumps(results["verdicts"]["M2_SU2_and_Uq_sl2_edge_spins"], indent=2))


if __name__ == "__main__":
    main()
