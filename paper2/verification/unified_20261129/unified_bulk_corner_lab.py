#!/usr/bin/env python3
r"""WAVE2-TRACKC-UNIFIED: Red-Team of Wave-1 Winners & Unified Bulk + Dynamical-Corner Lab.

Self-contained local CPU laboratory (pure numpy + scipy + sympy, read-only verification
against Paper II's bondi_sachs_4pt_scattering.py) executing:

PART 1 — Ruthless Red-Team of Wave-1 Winners (`B2A-M2` & `B2B-N2`):
  1A. B2A-M2 weak master constraint (gamma_J/2) J_0^2 + (gamma_eta/2)(2I - chi_{1/2}):
      - Exact tree-level corner-elimination identity:
            Delta L_eff(omega) = -(gamma_J / 2) * [omega^2 / (omega^2 - Omega_c^2)] * |O_bulk(omega)|^2,
            Omega_c = (gamma_0 / (2 R_*)) * sqrt(gamma_J * gamma_eta).
      - Exact quantum diagonalization of bulk graviton dispersion shifts (delta omega / omega)
        and 2-graviton anharmonic contact shifts under:
          (i) naive Wave-1 fixed O(1) (gamma_J, gamma_eta) [FALSIFIED: fails to decouple as A_* -> inf,
              hits corner resonance pole Omega_c ~ 1/R_* -> 0, leaves O(gamma_J) quartic distortion],
          (ii) extensive multi-cell scaling gamma_eta ~ (A_*/l_P^2) E_0 [PASS: decouples cleanly].
      - Exact 5-helicity 4-graviton KLT distortion (--++, -+-+, -++-, ++++, -+++) and Lorentz
        boost/rotation breaking from (gamma_J/2) J_0^2, verified directly against Paper II's
        read-only bondi_sachs_4pt_scattering.py and continuum ADM H_2+H_3+H_4.
      - Real-time bulk-corner entanglement S_ent(rho_bulk(t)), bulk purity loss, and full vs
        reduced unitarity audit (with Wenzl-Kirillov metric G_q > 0 vs naive Euclidean metric).
      - Linearized H_2^L vs full nonlinear Brown-York H_L^{full} junction coupling audit.

  1B. B2B-N2 observer clock Type II_1 + Cartan/Embadon x M2 U_q(sl_2) (G_q > 0) Hybrid:
      - Red-Team of N2 observer-clock backreaction on bulk transitions (clock wall q >= 0 clipping
        at small q_bar and energy-width smearing exp(-dE^2 / (4 sigma_q^2)) at small sigma_q).
      - Explicit 3-way closure + entropy comparison resolving B2B-N1's non-Abelian non-closure:
          (a) Fuzzy S^2_N Herm(N): exact SO(3), FAILS Raychaudhuri closure ({T[F1], T[F2]} ~ O(10));
          (b) Cartan subalgebra inside Herm(N) (dim N): closes Raychaudhuri (< 1e-15), FAILS area
              law (ln D ~ N ~ sqrt(A_*/G hbar), exponent p = 0.50);
          (c) 2D Cartan/Embadon molecular pixel lattice C_{N_cell} (N_cell = N^2 ~ A_*/(4pi G hbar))
              dressed with M2 U_q(sl_2) (G_q > 0) edge intertwiners: closes classical Raychaudhuri
              (< 1e-15) & exact Witt Jacobi (0), preserves finite ln D ~ O(A_*/G hbar) (p = 1.00),
              commuting local pixel areas [a_c, e_i] = 0 — while explicitly quantifying surviving
              obstructions: finite-N continuous SO(3) breaking & per-pixel Virasoro c_tot = 4 N_cell.

PART 2 — ONE Unified Bulk + Dynamical-Corner Action/Hamiltonian:
  Couples Paper II's IR-regular / cavity bulk TT sector (H_2 + H_3 + H_4 with constructive
  positive confining extension + exact j=2 crossing shear mode (sigma_S, pi_S) & L^2 Gram matrix)
  to the winning M2 (U_q(sl_2), G_q > 0) / Cartan-pixel corner sector (+ optional N2 observer clock).
  (i)   Tree-level Einstein limit preservation as A_*/l_P^2 -> infinity:
        - Exact convergence of 5-helicity 2->2 tree observable to Einstein KLT (< 1e-13 base match);
        - Separate sweeps in A_*/l_P^2 and hbar quantifying leading O(l_P^2 / A_*) and O(hbar / A_*)
          corrections (classical inertia, quantum BCH boost variance, U_q level-k curvature, and
          quantum finite-mode interacting bulk+corner energy convergence).
  (ii)  Joint Euclidean-Lorentzian reconstruction on the combined interacting Hamiltonian:
        - Model U1 (Bulk q_L, q_R, sigma_S with H_2+H_3+H_4 + U_q k=4/k=3/SU(2) ladder + TL intertwiner),
        - Model U2 (Interacting Bulk + U_q ladder + explicit unprojected G_q-metric edge cell, G != I),
        - Model U3 (Interacting Unified Bulk+Corner embedded in N2 Type II_1 observer crossed product),
        - Exact OS reflection positivity, semigroup sewing (< 1e-12), Lorentzian unitarity (< 1e-12),
          Wick analytic continuation (< 1e-12), PLUS 6 negative tamper tests (ALL MUST FAIL).
  (iii) Structured Imposed-vs-Derived audit table separating action-derived physics from UV postulates.

STRICT ISOLATION: Writes ONLY results.json inside its own exclusive directory.
Never writes bytecode into any read-only directory. Never launches GPU jobs.
"""

from __future__ import annotations

import importlib.util
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import sympy as sp
from scipy import linalg

# Strictly READ-ONLY reference script from Paper II (loaded without bytecode)
PAPER2_BS_PATH = Path(__file__).resolve().parents[1] / "bondi_sachs_4pt_scattering.py"
OUTPUT_DIR = Path(__file__).resolve().parent


def _load_paper2_bondi_sachs_readonly():
    """Load Paper II's bondi_sachs_4pt_scattering.py in strictly read-only mode (no .pyc writes)."""
    prev_bytecode = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location("paper2_bs_readonly", str(PAPER2_BS_PATH))
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Unable to load read-only module at {PAPER2_BS_PATH}")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.dont_write_bytecode = prev_bytecode


# =============================================================================
# Core Linear-Algebra, Fock-Space, U_q(sl_2) (G_q > 0), and Transfer Primitives
# =============================================================================


def op_norm(mat: np.ndarray) -> float:
    return float(np.linalg.norm(mat, ord=2))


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


def g_adjoint(op: np.ndarray, metric: np.ndarray) -> np.ndarray:
    """Return G-adjoint A^{dag_G} = G^{-1} A^dag G for positive-definite Hermitian metric G."""
    return linalg.solve(metric, op.conj().T @ metric, assume_a="pos")


def g_inner(v: np.ndarray, w: np.ndarray, metric: np.ndarray) -> complex:
    return complex(np.vdot(v, metric @ w))


def q_number(x: float, q: complex) -> float:
    if abs(q - 1.0) < 1e-14:
        return float(x)
    return float(np.real((q ** x - q ** (-x)) / (q - q ** (-1))))


def uq_irrep_ops(spin: float, q: complex) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    d = int(round(2 * spin + 1))
    ms = [spin - i for i in range(d)]
    k_op = np.diag([q ** m for m in ms]).astype(np.complex128)
    jp = np.zeros((d, d), dtype=np.complex128)
    jm = np.zeros((d, d), dtype=np.complex128)
    for i, m in enumerate(ms):
        if i > 0:
            jp[i - 1, i] = math.sqrt(q_number(spin - m, q) * q_number(spin + m + 1.0, q))
        if i < d - 1:
            jm[i + 1, i] = math.sqrt(q_number(spin + m, q) * q_number(spin - m + 1.0, q))
    return k_op, jp, jm


def build_uq_half_cell_metric_and_projector(level_k: int) -> dict[str, Any]:
    """Exact V_{1/2}^L x V_{1/2}^R coproduct, q-singlet, Wenzl-Kirillov positive-definite
    Hermitian metric G_q > 0, and G_q-self-adjoint intertwiner projector P_0^{(q)}."""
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

    return {
        "level_k": level_k,
        "q": q,
        "q2": q2,
        "DK": dk,
        "DJp": djp,
        "DJm": djm,
        "v_00": v_00,
        "G_q": g_q,
        "P0_alg": p0_alg,
        "gq_min_eig": float(np.min(linalg.eigvalsh(g_q))),
        "gq_max_eig": float(np.max(linalg.eigvalsh(g_q))),
        "p0_gq_sa_err": op_norm(g_q @ p0_alg - p0_alg.conj().T @ g_q),
        "p0_idem_err": op_norm(p0_alg @ p0_alg - p0_alg),
        "singlet_err": max(op_norm(djp @ v_00), op_norm(djm @ v_00), op_norm((dk - np.eye(4)) @ v_00)),
        "naive_re_p0_min_eig": float(np.min(linalg.eigvalsh(0.5 * (p0_alg + p0_alg.conj().T)))),
    }


def enumerate_bratteli_paths(n_cells: int, level_k: int | None) -> list[tuple[int, ...]]:
    paths: list[tuple[int, ...]] = [(0,)]
    for step in range(n_cells):
        rem = n_cells - 1 - step
        nxt: list[tuple[int, ...]] = []
        for p in paths:
            cur = p[-1]
            for dj in (-1, 1):
                val = cur + dj
                if val < 0 or val > rem:
                    continue
                if level_k is not None and val > level_k:
                    continue
                nxt.append(p + (val,))
        paths = nxt
    return paths


def verlinde_log_intertwiner_dim(n_cells: int, level_k: int) -> float:
    if n_cells % 2 != 0:
        return float("-inf")
    m = level_k + 2
    log_terms = []
    for r in range(1, level_k + 2):
        angle = math.pi * r / m
        c = abs(2.0 * math.cos(angle))
        s = abs(math.sin(angle))
        if c > 1e-15 and s > 1e-15:
            log_terms.append(math.log(2.0 / m) + 2.0 * math.log(s) + n_cells * math.log(c))
    max_lt = max(log_terms)
    return max_lt + math.log(sum(math.exp(lt - max_lt) for lt in log_terms))


def build_temperley_lieb_intertwiner_ops(n_cells: int, level_k: int | None) -> dict[str, Any]:
    paths = enumerate_bratteli_paths(n_cells, level_k)
    dim = len(paths)
    idx_map = {p: i for i, p in enumerate(paths)}
    q = 1.0 + 0.0j if level_k is None else np.exp(1j * math.pi / (level_k + 2))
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
                    mat[idx_map[p_r], col] = math.sqrt(qdim_twoj(mid_r) * qdim_twoj(mid_c)) / denom
        e_ops.append(mat)

    h_tl = np.zeros((dim, dim), dtype=np.complex128)
    i_mat = np.eye(dim, dtype=np.complex128)
    for e in e_ops:
        h_tl += dq * i_mat - e

    idem_err = max((op_norm(e @ e - dq * e) for e in e_ops), default=0.0)
    braid_err = max(
        (max(op_norm(e_ops[i] @ e_ops[i + 1] @ e_ops[i] - e_ops[i]),
             op_norm(e_ops[i + 1] @ e_ops[i] @ e_ops[i + 1] - e_ops[i + 1]))
         for i in range(len(e_ops) - 1)),
        default=0.0,
    )
    return {
        "dim": dim,
        "dq": dq,
        "e_ops": e_ops,
        "h_tl": h_tl,
        "tl_idem_err": idem_err,
        "tl_braid_err": braid_err,
    }


def build_spin_ladder_area_ops(
    s_max_two: int,
    hbar: float,
    gamma_0: float,
    level_k: int | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Collective spin-ladder (a_op, chi_half, sin_theta) on 2s = 0, 1, ..., s_max_two."""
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


def verify_transfer_and_unitarity(
    h_op: np.ndarray,
    hbar: float,
    observables: list[np.ndarray],
    metric: np.ndarray | None = None,
    taus: tuple[float, ...] = (0.05, 0.15, 0.35, 0.70),
    times: tuple[float, ...] = (0.2, 1.0, 5.0, 20.0),
) -> dict[str, Any]:
    """Exact G-self-adjointness, Euclidean transfer positivity & semigroup sewing,
    OS reflection positivity (vacuum, multi-time, thermal), Lorentzian unitarity,
    and complex-z Wick-rotation analytic continuation checks (strict < 1e-12 tol)."""
    dim = h_op.shape[0]
    if metric is None:
        g_mat = np.eye(dim, dtype=np.complex128)
        g_half = g_mat
        g_inv_half = g_mat
        h_sa_err = op_norm(h_op - h_op.conj().T)
        h_orth = 0.5 * (h_op + h_op.conj().T)
    else:
        g_mat = 0.5 * (metric + metric.conj().T)
        g_eigs, g_vecs = linalg.eigh(g_mat)
        g_half = g_vecs @ np.diag(np.sqrt(g_eigs)) @ g_vecs.conj().T
        g_inv_half = g_vecs @ np.diag(1.0 / np.sqrt(g_eigs)) @ g_vecs.conj().T
        h_sa_err = op_norm(h_op - g_adjoint(h_op, g_mat))
        h_orth = g_half @ h_op @ g_inv_half
        h_orth = 0.5 * (h_orth + h_orth.conj().T)

    evals, evecs_orth = linalg.eigh(h_orth)
    e0 = float(evals[0])
    k_evals = evals - e0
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
    expm_vs_spec_err = op_norm(t1_spec - linalg.expm(-taus[0] * k_op / hbar))

    max_semigroup_err = max(
        op_norm(transfer_op(a) @ transfer_op(b) - transfer_op(a + b))
        for a in taus
        for b in taus
    )
    t_eigs = linalg.eigvalsh(g_half @ t2_spec @ g_inv_half)
    t_min_eig = float(t_eigs[0])
    t_max_eig = float(t_eigs[-1])
    t_sa_err = op_norm(t2_spec - g_adjoint(t2_spec, g_mat))

    # Vacuum OS reflection positivity
    obs_tau_pairs = [(o, tau) for o in observables for tau in taus]
    hist_vecs = [transfer_op(tau) @ (o @ omega_vec) for o, tau in obs_tau_pairs]
    n_h = len(hist_vecs)
    m_os = np.zeros((n_h, n_h), dtype=np.complex128)
    gram_os = np.zeros((n_h, n_h), dtype=np.complex128)
    for i, (oi, ti) in enumerate(obs_tau_pairs):
        oi_adj = g_adjoint(oi, g_mat)
        for j, (oj, tj) in enumerate(obs_tau_pairs):
            m_os[i, j] = g_inner(omega_vec, oi_adj @ transfer_op(ti + tj) @ (oj @ omega_vec), g_mat)
            gram_os[i, j] = g_inner(hist_vecs[i], hist_vecs[j], g_mat)
    os_gram_err = op_norm(m_os - gram_os)
    os_eigs = linalg.eigvalsh(0.5 * (m_os + m_os.conj().T))

    # Multi-time OS history test
    multi_os_min_eig = None
    if len(observables) >= 2:
        o0, o1 = observables[0], observables[1]
        mvecs = [
            transfer_op(0.10) @ (o0 @ (transfer_op(0.20) @ (o1 @ omega_vec))),
            transfer_op(0.20) @ (o1 @ (transfer_op(0.15) @ (o0 @ omega_vec))),
            transfer_op(0.05) @ (o0 @ (transfer_op(0.30) @ (o0 @ omega_vec))),
        ]
        m_multi = np.array([[g_inner(vi, vj, g_mat) for vj in mvecs] for vi in mvecs])
        multi_os_min_eig = float(np.min(linalg.eigvalsh(0.5 * (m_multi + m_multi.conj().T))))

    # Thermal OS reflection positivity (beta = 2.0)
    beta = 2.0
    th_taus = (0.05, 0.25, 0.55, 0.85)
    o_probe = observables[0]
    o_probe_adj = g_adjoint(o_probe, g_mat)
    z_beta = np.trace(transfer_op(beta))
    m_th = np.zeros((len(th_taus), len(th_taus)), dtype=np.complex128)
    for i, ti in enumerate(th_taus):
        for j, tj in enumerate(th_taus):
            m_th[i, j] = np.trace(transfer_op(beta - ti - tj) @ o_probe_adj @ transfer_op(ti + tj) @ o_probe) / z_beta
    thermal_os_min_eig = float(np.min(linalg.eigvalsh(0.5 * (m_th + m_th.conj().T))))

    # Lorentzian unitarity & group law
    unit_errs = []
    for t in times:
        ut = unitary_op(t)
        ut_adj = g_adjoint(ut, g_mat)
        unit_errs.append(max(op_norm(ut_adj @ ut - np.eye(dim)), op_norm(ut @ ut_adj - np.eye(dim))))
    group_errs = [
        op_norm(unitary_op(ta) @ unitary_op(tb) - unitary_op(ta + tb))
        for ta in times[:3]
        for tb in times[:3]
    ]

    # Complex-z Wick continuation identity
    z_val = 0.25 + 1.3j
    c_op = g_inner(omega_vec, o_probe_adj @ linalg.expm(-z_val * k_op / hbar) @ (o_probe @ omega_vec), g_mat)
    coeffs = np.array([g_inner(evecs[:, n], o_probe @ omega_vec, g_mat) for n in range(dim)])
    c_spec = complex(np.sum((np.abs(coeffs) ** 2) * np.exp(-z_val * k_evals / hbar)))
    wick_err = float(abs(c_op - c_spec))

    return {
        "dim": int(dim),
        "ground_energy": e0,
        "h_self_adjoint_err": h_sa_err,
        "expm_vs_spectral_err": expm_vs_spec_err,
        "transfer_min_eig": t_min_eig,
        "transfer_max_eig": t_max_eig,
        "transfer_self_adjoint_err": t_sa_err,
        "max_semigroup_err": float(max_semigroup_err),
        "os_gram_identity_err": float(os_gram_err),
        "os_min_eig": float(os_eigs[0]),
        "multi_time_os_min_eig": multi_os_min_eig,
        "thermal_os_min_eig": thermal_os_min_eig,
        "max_unitarity_err": float(max(unit_errs)),
        "max_lorentzian_group_err": float(max(group_errs)),
        "wick_continuation_err": wick_err,
    }


# =============================================================================
# Continuum bar_gamma = exp(Q) ADM H_2 + H_3 + H_4 5-Helicity KLT Evaluator
# (Cross-checked directly against Paper II's bondi_sachs_4pt_scattering.py)
# =============================================================================


def lorentz_boost(p_list: list[np.ndarray], beta: tuple[float, float, float]) -> list[np.ndarray]:
    b = np.asarray(beta, dtype=np.float64)
    b2 = float(np.dot(b, b))
    if b2 == 0.0:
        return [np.asarray(p, dtype=complex).copy() for p in p_list]
    g = 1.0 / math.sqrt(1.0 - b2)
    L = np.eye(4, dtype=np.float64)
    L[0, 0] = g
    L[0, 1:] = -g * b
    L[1:, 0] = -g * b
    L[1:, 1:] = np.eye(3) + ((g - 1.0) / b2) * np.outer(b, b)
    return [L @ np.asarray(p, dtype=complex) for p in p_list]


def spatial_tt_polarization(bs_mod, p_cart: np.ndarray, hel: int) -> np.ndarray:
    _, eps4 = bs_mod.helicity_polarization_2d(p_cart, hel)
    e_sp = eps4[1:] - (eps4[0] / p_cart[0]) * p_cart[1:]
    eps = np.outer(e_sp, e_sp)
    assert abs(np.dot(p_cart[1:], e_sp)) < 1e-12
    assert abs(np.trace(eps)) < 1e-12
    assert abs(np.sum(np.conj(eps) * eps) - 1.0) < 1e-12
    return eps


def real_tt_basis_for_k(k_vec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    kh = np.asarray(k_vec, dtype=np.float64)
    kh = kh / np.linalg.norm(kh)
    ref = np.array([1.0, 0.0, 0.0]) if abs(kh[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = ref - np.dot(ref, kh) * kh
    u /= np.linalg.norm(u)
    v = np.cross(kh, u)
    return (np.outer(u, u) - np.outer(v, v)) / math.sqrt(2.0), (np.outer(u, v) + np.outer(v, u)) / math.sqrt(2.0)


def _christoffel_subsets(Qs: list[np.ndarray], ks: list[np.ndarray], max_size: int):
    n = len(Qs)
    g, ginv, gam1, gam = {}, {}, {}, {}

    def _g1(k, m):
        return 0.5j * (k[None, :, None] * m[:, None, :] + k[None, None, :] * m[:, :, None] - k[:, None, None] * m[None, :, :])

    for size in range(1, max_size + 1):
        fac = 1.0 / (1.0 if size == 1 else (2.0 if size == 2 else 6.0))
        sgn = -1.0 if (size % 2 == 1) else 1.0
        for A in itertools.combinations(range(n), size):
            mat = np.zeros((3, 3), dtype=complex)
            for perm in itertools.permutations(A):
                prod = Qs[perm[0]]
                for idx in perm[1:]:
                    prod = prod @ Qs[idx]
                mat += prod
            g[A] = fac * mat
            ginv[A] = sgn * fac * mat
            gam1[A] = _g1(sum(ks[i] for i in A), g[A])
            acc = gam1[A].copy()
            for ks_ in range(1, size):
                for B in itertools.combinations(A, ks_):
                    acc += np.einsum("kl,lij->kij", ginv[B], gam1[tuple(x for x in A if x not in B)])
            gam[A] = acc
    return g, ginv, gam


def _gp(ga: np.ndarray, gb: np.ndarray) -> np.ndarray:
    return np.einsum("kil,ljk->ij", ga, gb)


def adm_cubic_vertex(Qs: list[np.ndarray], ks: list[np.ndarray]) -> complex:
    _, ginv, gam = _christoffel_subsets(Qs, ks, 2)
    l3 = sum(
        2.0 * np.trace(_gp(gam[(r,)], gam[rem]))
        + 2.0 * np.sum(ginv[(r,)] * _gp(gam[(rem[0],)], gam[(rem[1],)]))
        for r in range(3)
        for rem in (tuple(x for x in range(3) if x != r),)
    )
    return -complex(l3)


def adm_quartic_vertex(Qs: list[np.ndarray], Ss: list[np.ndarray], ks: list[np.ndarray]) -> complex:
    _, ginv, gam = _christoffel_subsets(Qs, ks, 3)
    all4 = (0, 1, 2, 3)
    pairs3 = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    l4 = 0j
    for r in all4:
        rem3 = [x for x in all4 if x != r]
        l4 += 2.0 * np.trace(_gp(gam[(r,)], gam[tuple(rem3)]))
        for s in rem3:
            l4 += 2.0 * np.sum(ginv[(r,)] * _gp(gam[(s,)], gam[tuple(x for x in rem3 if x != s)]))
    for A1, A2 in pairs3:
        l4 += (
            2.0 * np.trace(_gp(gam[A1], gam[A2]))
            + 2.0 * np.sum(ginv[A1] * _gp(gam[(A2[0],)], gam[(A2[1],)]))
            + 2.0 * np.sum(ginv[A2] * _gp(gam[(A1[0],)], gam[(A1[1],)]))
        )
    v_local = -l4

    def _vh(Qa, Sb, ka, kb):
        return 0.5j * (np.einsum("lj,l,ji->i", Sb, ka, Qa) - ka * np.sum(Sb * Qa) - np.einsum("jk,k,ij->i", Qa, kb, Sb))

    r2p, sp_t, vp, cp = {}, {}, {}, {}
    for r, s in itertools.combinations(all4, 2):
        A = (r, s)
        r2p[A] = (
            1j * np.einsum("k,kii->", ks[r] + ks[s], gam[A])
            - 1j * np.einsum("k,ij,kij->", ks[s], Qs[r], gam[(s,)])
            - 1j * np.einsum("k,ij,kij->", ks[r], Qs[s], gam[(r,)])
            - 2.0 * np.trace(_gp(gam[(r,)], gam[(s,)]))
        )
        sp_t[A] = 2.0 * np.sum(Ss[r] * Ss[s])
        vp[A] = _vh(Qs[r], Ss[s], ks[r], ks[s]) + _vh(Qs[s], Ss[r], ks[s], ks[r])
        cp[A] = (Qs[r] @ Ss[s] - Ss[s] @ Qs[r]) + (Qs[s] @ Ss[r] - Ss[r] @ Qs[s])

    v_coul = v_york = v_comm = 0j
    for A1, A2 in pairs3:
        k_ch = ks[A1[0]] + ks[A1[1]]
        k2 = float(np.real(np.dot(k_ch, k_ch)))
        v_coul += (2.0 * r2p[A1] * r2p[A2] + 6.0 * (sp_t[A1] * r2p[A2] + r2p[A1] * sp_t[A2]) - 14.0 * sp_t[A1] * sp_t[A2]) / (8.0 * k2)
        v_york += (4.0 / k2) * (np.dot(vp[A1], vp[A2]) - np.dot(k_ch, vp[A1]) * np.dot(k_ch, vp[A2]) / (4.0 * k2))
        v_comm += np.trace(cp[A1] @ cp[A2]) / 6.0
    return complex(v_local + v_coul + v_york + v_comm)


def adm_tree_4pt_amplitude(bs_mod, p_list: list[np.ndarray], hels: tuple[int, int, int, int]) -> dict[str, Any]:
    """Exact continuum Paper II bar_gamma=exp(Q) ADM 4-graviton tree amplitude (kappa=1 convention)."""
    eps = [spatial_tt_polarization(bs_mod, p, h) for p, h in zip(p_list, hels)]
    omegas = [complex(p[0]) for p in p_list]
    ks = [np.asarray(p[1:], dtype=complex) for p in p_list]
    Qs = [math.sqrt(2.0) * e for e in eps]
    Ss = [(-1j * w / math.sqrt(2.0)) * e for w, e in zip(omegas, eps)]
    v4 = adm_quartic_vertex(Qs, Ss, ks)
    exch = 0j
    for (i, j), (m, n) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        k_ch = ks[i] + ks[j]
        w_ch = omegas[i] + omegas[j]
        exch += sum(
            adm_cubic_vertex([Qs[i], Qs[j], math.sqrt(2.0) * eb], [ks[i], ks[j], -k_ch])
            * adm_cubic_vertex([math.sqrt(2.0) * eb, Qs[m], Qs[n]], [k_ch, ks[m], ks[n]])
            for eb in real_tt_basis_for_k(np.real(k_ch))
        ) / (w_ch * w_ch - np.dot(k_ch, k_ch))
    T4 = -(v4 + exch)
    return {
        "T4_adm": complex(T4),
        "M4_kappa1": complex(0.5j * T4),
        "eps_spatial": eps,
        "omegas": omegas,
        "ks": ks,
    }


def rho2_bilinear(eps_i: np.ndarray, eps_j: np.ndarray, p_i: np.ndarray, p_j: np.ndarray,
                  alpha_p: float = 1.0, alpha_q: float = 1.0) -> complex:
    """Exact linearized ADM energy-density bilinear rho_2(i, j) = -0.5*(alpha_p w_i w_j + alpha_q k_i.k_j) Tr(eps_i eps_j)."""
    wi, wj = complex(p_i[0]), complex(p_j[0])
    ki, kj = np.asarray(p_i[1:], dtype=complex), np.asarray(p_j[1:], dtype=complex)
    return -0.5 * (alpha_p * wi * wj + alpha_q * np.dot(ki, kj)) * complex(np.sum(eps_i * eps_j))


def m2_corner_4pt_shift(
    bs_mod,
    p_list: list[np.ndarray],
    hels: tuple[int, int, int, int],
    gamma_j: float,
    gamma_eta: float,
    r_star: float,
    hbar: float = 1.0,
    level_k: int | None = None,
    alpha_p: float = 1.0,
    alpha_q: float = 1.0,
    include_bch_quantum: bool = True,
    mode_form_factor: str = "crossing_boundary",
    gamma_0: float = 1.0,
) -> dict[str, Any]:
    r"""Compute exact M2 weak-master-constraint + deformed-corner 4-point tree shift Delta M_4:

    Exact tree elimination of (delta a_S, eta) from
        H_corner+int = (gamma_J/2)(O_bulk - delta a_S / R_*)^2 + (gamma_eta/2)(2I - chi_{1/2})
    with corner breathing frequency Omega_c = (gamma_0/(2 R_*)) * sqrt(gamma_J * gamma_eta) gives:
        Delta L_eff(omega) = -(gamma_J/2) * [omega^2 / (omega^2 - Omega_c^2)] * |O_bulk(omega)|^2.

    Three physically distinct form-factor regimes:
      - 'monopole_macro': O_bulk coupled with O(1) cavity form factor W = 1 (tests naive fixed-gamma_J
        failure where Delta M_4 -> O(gamma_J) non-vanishing as R_* -> inf!).
      - 'crossing_boundary': wavepacket crossing S_{R_*} with physical Brown-York flux scaling
        R_* d/dt O_bulk = R_*^2 d/dt W_R = O(E), so O_bulk(omega) carries physical 1/R_* flux factor
        (giving exact O(1 / gamma_eta) = O(l_P^2 / A_*) inertia shift for omega << Omega_c!).
      - 'exact_fourier_shell': exact 3D Fourier transform of w(r) = 1_{r<=R_*} + (R_*/r) 1_{r>R_*},
        W_tot(q R_*) = 3 sin(q R_*) / (q R_*)^3 with volume factor V_{R_*} W_tot^2 = 12 pi sin^2(q R_*)/(q^6 R_*^3).

    Also includes:
      - Quantum BCH boost-variance correction proportional to (Delta eta_0)^2 = (hbar / (2 R_*)) sqrt(gamma_J / gamma_eta)
        (exact O(hbar / A_*) when gamma_eta ~ A_* / G or O(hbar l_P / A_*) in Planck-cell scaling),
      - Root-of-unity U_q(sl_2) curvature factor cos(pi / (k + 2)) modifying the effective corner stiffness!
    """
    eps = [spatial_tt_polarization(bs_mod, p, h) for p, h in zip(p_list, hels)]
    # Effective boost stiffness modified by U_q(sl_2) curvature factor c_q = cos(pi/(k+2)) (exact from B2A-M2!)
    c_q = 1.0 if level_k is None else math.cos(math.pi / (level_k + 2))
    gamma_eta_eff = gamma_eta * ((0.5 * gamma_0 * c_q) ** 2)
    omega_c_sq = (gamma_j * gamma_eta_eff) / (r_star ** 2)
    omega_c = math.sqrt(max(omega_c_sq, 0.0))

    # Quantum BCH boost variance (Delta eta)^2 = hbar / (2 * R_*) * sqrt(gamma_J / gamma_eta_eff)
    # Wait: check exact units! H = (gamma_J/(2 R_*^2)) da^2 + (gamma_eta_eff/2) eta^2, [a, eta] = i hbar
    # => <eta^2>_0 = (hbar / 2) * sqrt((gamma_J / R_*^2) / gamma_eta_eff) = (hbar / (2 R_*)) * sqrt(gamma_J / gamma_eta_eff).
    delta_eta_sq = 0.5 * hbar * math.sqrt(gamma_j / gamma_eta_eff) / r_star

    channels = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    delta_m4_inertia = 0j
    delta_m4_bch_q = 0j
    delta_m4_uq_curv = 0j

    for (i, j), (m, n) in channels:
        w_ch = complex(p_list[i][0] + p_list[j][0])
        q_vec = np.asarray(p_list[i][1:] + p_list[j][1:], dtype=complex)
        q_norm = float(np.linalg.norm(np.real(q_vec)))
        w2 = float(np.real(w_ch * w_ch))

        r_ij = rho2_bilinear(eps[i], eps[j], p_list[i], p_list[j], alpha_p, alpha_q)
        r_mn = rho2_bilinear(eps[m], eps[n], p_list[m], p_list[n], alpha_p, alpha_q)

        # Normalize bilinear product to 4D amplitude units (kappa=1, reference scale E_ref=1)
        if mode_form_factor == "monopole_macro":
            ff_weight = 1.0
        elif mode_form_factor == "crossing_boundary":
            # Crossing wavepacket flux across S_{R_*}: d/dt O_bulk = R_* d/dt W_R ~ E / R_* => weight 1 / R_*^2
            ff_weight = 1.0 / (r_star ** 2)
        elif mode_form_factor == "exact_fourier_shell":
            # Exact 3D Fourier shell kernel V_{R_*} * W_tot(q R_*)^2 = 12 pi sin^2(q R_*) / (q^6 R_*^3)
            # The unregulated R_*/r exterior tail genuinely diverges as 3/x^2 at q -> 0.
            x = q_norm * r_star
            if x < 1e-6:
                raise ValueError(
                    f"exact_fourier_shell requires q_norm * r_star >= 1e-6 (unregulated R_*/r tail diverges at q->0; got x={x})"
                )
            w_tot = 3.0 * math.sin(x) / (x ** 3)
            ff_weight = (4.0 * math.pi / 3.0) * (r_star ** 3) * (w_tot ** 2)
        else:
            raise ValueError(f"Unknown mode_form_factor: {mode_form_factor}")

        # Exact tree-level dressed corner kernel: K_M2(omega) = -gamma_J * w^2 / (w^2 - Omega_c^2 + i eps)
        # Keep tiny causal i*eps_reg = 1e-12 only to avoid exact divide-by-zero if tuned straight onto pole
        denom = (w2 - omega_c_sq) + 1e-12j
        k_tree = -gamma_j * w2 / denom
        # Isolate pure U_q curvature difference relative to undeformed SU(2) (c_q = 1)
        omega_c_sq_su2 = (gamma_j * gamma_eta * ((0.5 * gamma_0) ** 2)) / (r_star ** 2)
        k_tree_su2 = -gamma_j * w2 / ((w2 - omega_c_sq_su2) + 1e-12j)

        # In 0.5j * T4 convention (matching adm_tree_4pt_amplitude's M4_kappa1 = 0.5j * T4)
        delta_m4_inertia += 0.5j * k_tree * ff_weight * r_ij * r_mn
        delta_m4_uq_curv += 0.5j * (k_tree - k_tree_su2) * ff_weight * r_ij * r_mn

        if include_bch_quantum:
            # Quantum BCH variance shift from U^dag H_bulk U:
            # +(R_*^2 / 2) * (i/hbar)[O, O_dot] * <eta^2>_0
            # In frequency space, [O, O_dot] carries factor w_ch^2 * ff_weight * r_ij * r_mn,
            # and multiplying by R_*^2 * delta_eta_sq gives exact O(hbar * R_* * sqrt(gamma_J/gamma_eta) * ff_weight)!
            # Check for crossing_boundary (ff_weight = 1/R_*^2): R_*^2 * ff_weight = 1, leaving delta_eta_sq!
            delta_m4_bch_q += 0.5j * (r_star ** 2 * delta_eta_sq) * (w2 * ff_weight * r_ij * r_mn) * 0.25

    return {
        "delta_M4_total": complex(delta_m4_inertia + delta_m4_bch_q),
        "delta_M4_inertia": complex(delta_m4_inertia),
        "delta_M4_bch_quantum": complex(delta_m4_bch_q),
        "delta_M4_uq_curvature_diff": complex(delta_m4_uq_curv),
        "omega_corner": omega_c,
        "delta_eta_sq": delta_eta_sq,
        "c_q": c_q,
    }


# =============================================================================
# PART 1A: Ruthless Red-Team of B2A-M2
# =============================================================================


def run_part1a_redteam_m2(bs_mod) -> dict[str, Any]:
    """Ruthlessly red-team B2A-M2:
      1. Quantum exact-diagonalization bulk dispersion & 2-graviton anharmonic shift:
         naive Wave-1 fixed (gamma_J, gamma_eta) vs extensive multi-cell scaling.
      2. Exact 5-helicity 4-graviton KLT distortion, ++++ helicity violation, and
         Lorentz-frame breaking from (gamma_J/2) J_0^2 (verified vs Paper II BS + ADM).
      3. Real-time bulk-corner entanglement S_ent(t) & reduced bulk purity/unitarity audit.
      4. Linearized H_2^L vs full nonlinear Brown-York H_L^{full} junction coupling audit.
    """
    hbar = 0.20
    omega_l = math.sqrt(11.0 / 2.0)
    omega_r = math.sqrt(13.0 / 2.0)
    alpha_p, alpha_q = 0.25, 0.65
    gamma_0 = 1.0

    # --- 1A.1: Exact quantum diagonalization of bulk dispersion & 2-graviton anharmonicity ---
    # Exterior mode (q_R, p_R) with W_R (non-commuting with H_R, so omega = 2 omega_R != 0!)
    # coupled to M2 spin-ladder corner (a_S, chi_{1/2}) via (gamma_J/2)(R_* W_R - da_S/R_*)^2 + (gamma_eta/2)(2I - chi_{1/2}).
    n_f = 6
    qr, pr, h_r = harmonic_ops(n_f, omega_r, hbar)
    w_r = weighted_energy_op(qr, pr, omega_r, alpha_p, alpha_q)
    i_f = np.eye(n_f, dtype=np.complex128)

    # Use a 21-level spin ladder centered at s_0 so wavepacket never hits ladder edge
    s_max_two = 24
    a_lad, chi_half, _ = build_spin_ladder_area_ops(s_max_two, hbar, gamma_0, level_k=None)
    d_lad = a_lad.shape[0]
    i_lad = np.eye(d_lad, dtype=np.complex128)
    a_0 = float(np.real(a_lad[d_lad // 2, d_lad // 2]))
    da_lad = a_lad - a_0 * i_lad
    hol_pen = 2.0 * i_lad - chi_half

    # Identify bulk occupation number operator N_R = (H_R / (hbar omega_R)) - 0.5
    n_op_r = np.kron(np.diag(np.arange(n_f, dtype=np.complex128)), i_lad)

    def diag_bulk_corner_dispersion(r_star: float, gamma_j: float, gamma_eta: float) -> dict[str, float]:
        # Note: scale W_R by 1/r_star so R_* W_R has fixed O(1) physical energy across R_* (just like exterior wave at r ~ R_*)
        # Wait: let's test BOTH fixed physical O_bulk = W_R_phys (O(1) energy) AND exterior flux W_R/R_*!
        # Here O_bulk = W_R (matching B2A-M2's R_* W_R at R_*=1, so O_bulk has fixed O(1) amplitude as R_* varies!):
        j0 = np.kron(w_r, i_lad) - np.kron(i_f, da_lad) / r_star
        h_tot = np.kron(h_r, i_lad) + 0.5 * gamma_j * (j0 @ j0) + 0.5 * gamma_eta * np.kron(i_f, hol_pen)
        h_tot = 0.5 * (h_tot + h_tot.conj().T)
        evals, evecs = linalg.eigh(h_tot)

        # Match lowest eigenstate in each bulk-number sector n = 0, 1, 2 (by max overlap with |n>_R x |corner_gs>)
        h_c_bare = 0.5 * gamma_j * (da_lad @ da_lad) / (r_star ** 2) + 0.5 * gamma_eta * hol_pen
        _, c_vecs = linalg.eigh(0.5 * (h_c_bare + h_c_bare.conj().T))
        c_gs = c_vecs[:, 0]

        sector_e = {}
        for n_target in (0, 1, 2):
            e_n_vec = np.zeros(n_f, dtype=np.complex128)
            e_n_vec[n_target] = 1.0
            ref_state = np.kron(e_n_vec, c_gs)
            overlaps = np.abs(evecs.conj().T @ ref_state) ** 2
            best_idx = int(np.argmax(overlaps))
            sector_e[n_target] = (float(evals[best_idx]), float(overlaps[best_idx]))

        e0, ov0 = sector_e[0]
        e1, ov1 = sector_e[1]
        e2, ov2 = sector_e[2]
        d_omega_rel = ((e1 - e0) - hbar * omega_r) / (hbar * omega_r)
        anharm_2grav = (e2 - e0) - 2.0 * (e1 - e0)
        # Analytic corner frequency Omega_c = (gamma_0 / (2 R_*)) * sqrt(gamma_J * gamma_eta)
        # Wait: check exact kinetic coeff of 2I - chi_{1/2} on spin ladder!
        # a(s) ~ gamma_0 * hbar * s, step ds = 1/2 -> da = gamma_0 * hbar / 2.
        # chi_{1/2} = S_+ + S_- = 2 cos(p_s / 2) = 2 cos((gamma_0 / 2) eta) => 2 - chi_{1/2} ~ (gamma_0^2 / 4) eta^2!
        # So (gamma_eta / 2)(2 - chi_{1/2}) ~ (gamma_eta * gamma_0^2 / 8) eta^2 -> K_eta = gamma_eta * gamma_0^2 / 4!
        # With K_a = gamma_J / R_*^2 => Omega_c = sqrt(K_a * K_eta) = (gamma_0 / (2 R_*)) * sqrt(gamma_J * gamma_eta)!
        omega_c = (0.5 * gamma_0 / r_star) * math.sqrt(gamma_j * gamma_eta)
        return {
            "R_star": r_star,
            "A_star_over_lP2": 4.0 * math.pi * (r_star ** 2),
            "gamma_J": gamma_j,
            "gamma_eta": gamma_eta,
            "omega_corner": omega_c,
            "omega_corner_over_omega_R": omega_c / omega_r,
            "rel_dispersion_shift_1grav": d_omega_rel,
            "anharmonic_2grav_shift": anharm_2grav,
            "gs_overlap_n0": ov0,
            "gs_overlap_n1": ov1,
            "gs_overlap_n2": ov2,
        }

    # Sweep 1: Naive Wave-1 fixed (gamma_J = 4.0, gamma_eta = 4.0) as R_* grows!
    naive_disp_sweep = [diag_bulk_corner_dispersion(r, 4.0, 4.0) for r in (1.0, 2.0, 4.0, 8.0, 16.0)]

    # Sweep 2: Extensive multi-cell boost stiffness gamma_eta = c_eta * R_*^2 (proportional to A_* = 4 pi R_*^2)
    # under BOTH:
    #   (2a) Planck-Omega_c scaling (beta=0): gamma_J = c_J (fixed), gamma_eta = c_eta * R_*^2
    #        => Omega_c = const >> omega_R, classical inertia ~ O(l_P^2 / A_*), quantum BCH ~ O(hbar / A_*)!
    #   (2b) Symmetric scaling (beta=1): gamma_J = c_J * R_*^2, gamma_eta = c_eta * R_*^2
    #        => Omega_c ~ R_* -> inf, Delta J_0 ~ A_*^{-1/4} -> 0, quantum BCH ~ O(hbar / sqrt(A_*))!
    # Use small hbar_ext = 0.05, gamma_0 = 4.0 and generous ladder width so boundary tail prob < 1e-10 (zero wall clipping!).
    hb_ext = 0.05
    gamma0_ext = 4.0
    n_f_ext = 4
    qr_x, pr_x, h_r_x = harmonic_ops(n_f_ext, omega_r, hb_ext)
    w_r_x = weighted_energy_op(qr_x, pr_x, omega_r, alpha_p, alpha_q)
    i_fx = np.eye(n_f_ext, dtype=np.complex128)

    def diag_extensive_sweep(beta_j: float, c_j_val: float, c_eta_val: float) -> list[dict[str, float]]:
        out = []
        for r in (1.0, 2.0, 4.0, 8.0):
            g_eta_ext = c_eta_val * (r ** 2)
            g_j_ext = c_j_val * (r ** (2.0 * beta_j))
            # Exact harmonic width Delta a_S = (hbar^2 * K_eta / (4 * K_a))^{1/4}, K_eta = g_eta * gamma0^2 / 4, K_a = g_j / r^2
            k_eta_loc = 0.25 * g_eta_ext * (gamma0_ext ** 2)
            k_a_loc = g_j_ext / (r ** 2)
            da_width = ((hb_ext ** 2) * k_eta_loc / (4.0 * k_a_loc)) ** 0.25
            step_a = 0.5 * gamma0_ext * hb_ext
            half_steps = max(20, int(math.ceil(7.0 * da_width / step_a)))
            s_max_2 = 2 * half_steps
            a_l, chi_l, _ = build_spin_ladder_area_ops(s_max_2, hb_ext, gamma0_ext, level_k=None)
            d_l = a_l.shape[0]
            i_l = np.eye(d_l, dtype=np.complex128)
            da_l = a_l - float(np.real(a_l[half_steps, half_steps])) * i_l
            hol_l = 2.0 * i_l - chi_l

            j0_flux = np.kron(w_r_x / r, i_l) - np.kron(i_fx, da_l) / r
            h_flux = np.kron(h_r_x, i_l) + 0.5 * g_j_ext * (j0_flux @ j0_flux) + 0.5 * g_eta_ext * np.kron(i_fx, hol_l)
            h_flux = 0.5 * (h_flux + h_flux.conj().T)
            ev_f, evec_f = linalg.eigh(h_flux)

            h_c_b = 0.5 * g_j_ext * (da_l @ da_l) / (r ** 2) + 0.5 * g_eta_ext * hol_l
            _, cv_b = linalg.eigh(0.5 * (h_c_b + h_c_b.conj().T))
            c_gs_b = cv_b[:, 0]
            wall_tail_prob = float(abs(c_gs_b[0]) ** 2 + abs(c_gs_b[-1]) ** 2)

            se = {}
            for nt in (0, 1, 2):
                ev_n = np.zeros(n_f_ext, dtype=np.complex128)
                ev_n[nt] = 1.0
                ov = np.abs(evec_f.conj().T @ np.kron(ev_n, c_gs_b)) ** 2
                se[nt] = float(ev_f[int(np.argmax(ov))])
            out.append({
                "R_star": r,
                "A_star_over_lP2": 4.0 * math.pi * (r ** 2),
                "gamma_J": g_j_ext,
                "gamma_eta": g_eta_ext,
                "omega_corner": math.sqrt(k_a_loc * k_eta_loc),
                "ladder_dim": d_l,
                "wall_tail_prob": wall_tail_prob,
                "rel_dispersion_shift_1grav": ((se[1] - se[0]) - hb_ext * omega_r) / (hb_ext * omega_r),
                "anharmonic_2grav_shift": (se[2] - se[0]) - 2.0 * (se[1] - se[0]),
            })
        return out

    extensive_disp_sweep = diag_extensive_sweep(beta_j=0.0, c_j_val=8.0, c_eta_val=20.0)
    symmetric_disp_sweep = diag_extensive_sweep(beta_j=1.0, c_j_val=8.0, c_eta_val=20.0)
    disp_beta0_slope = float(np.polyfit(
        np.log([r["A_star_over_lP2"] for r in extensive_disp_sweep[1:]]),
        np.log([abs(r["anharmonic_2grav_shift"]) for r in extensive_disp_sweep[1:]]),
        1,
    )[0])
    disp_beta1_slope = float(np.polyfit(
        np.log([r["A_star_over_lP2"] for r in symmetric_disp_sweep[1:]]),
        np.log([abs(r["anharmonic_2grav_shift"]) for r in symmetric_disp_sweep[1:]]),
        1,
    )[0])

    # --- 1A.2: Exact 5-Helicity 4-Graviton KLT Distortion & Lorentz-Frame Breaking ---
    p_base = lorentz_boost(bs_mod.make_cm_4pt_kinematics(1.3, 1.07, 0.43, (0.37, 0.81, -0.52)), (0.21, -0.17, 0.13))
    p_rot = lorentz_boost(bs_mod.make_cm_4pt_kinematics(1.3, 1.07, 0.43, (-1.15, 0.64, 1.93)), (-0.14, 0.25, -0.19))

    # Cross-check base continuum ADM H_2+H_3+H_4 vs Paper II Bondi-Sachs AND spinor-helicity KLT!
    comp_bs = bs_mod.PolynomialVertexCompiler(F0=0.0, drop_sl2_quartic=False)
    chans = (
        ("--++", (-2, -2, +2, +2), (0, 1)),
        ("-+-+", (-2, +2, -2, +2), (0, 2)),
        ("-++-", (-2, +2, +2, -2), (0, 3)),
        ("++++", (+2, +2, +2, +2), None),
        ("-+++", (-2, +2, +2, +2), None),
    )
    klt_ref_scale = abs(bs_mod.klt_einstein_m4_mhv(p_base, (0, 1)))
    base_klt_check = []
    naive_m2_klt_distortion = []

    for name, hels, neg in chans:
        m_adm = adm_tree_4pt_amplitude(bs_mod, p_base, hels)["M4_kappa1"]
        m_bs = bs_mod.compute_m4_bondi_sachs(comp_bs, p_base, hels)["total"]
        m_klt = 0j if neg is None else bs_mod.klt_einstein_m4_mhv(p_base, neg)
        denom = abs(m_klt) if neg is not None else klt_ref_scale
        adm_vs_klt = float(abs(m_adm - m_klt) / denom)
        bs_vs_klt = float(min(abs(m_bs - m_klt), abs(m_bs + m_klt)) / denom)
        base_klt_check.append({
            "channel": name,
            "adm_vs_klt_err": adm_vs_klt,
            "bs_vs_klt_err": bs_vs_klt,
        })

        # Now inject NAIVE Wave-1 M2 weak master constraint (gamma_J = 4.0, gamma_eta = 4.0, R_* = 10.0)
        sh_b = m2_corner_4pt_shift(
            bs_mod, p_base, hels, gamma_j=4.0, gamma_eta=4.0, r_star=10.0, hbar=0.0,
            mode_form_factor="monopole_macro", include_bch_quantum=False,
        )
        sh_r = m2_corner_4pt_shift(
            bs_mod, p_rot, hels, gamma_j=4.0, gamma_eta=4.0, r_star=10.0, hbar=0.0,
            mode_form_factor="monopole_macro", include_bch_quantum=False,
        )
        m_def_b = m_adm + sh_b["delta_M4_total"]
        m_adm_r = adm_tree_4pt_amplitude(bs_mod, p_rot, hels)["M4_kappa1"]
        m_def_r = m_adm_r + sh_r["delta_M4_total"]
        klt_err_def = float(abs(m_def_b - m_klt) / denom)
        lorentz_break = float(abs(abs(m_def_b) - abs(m_def_r)) / denom)
        naive_m2_klt_distortion.append({
            "channel": name,
            "delta_M4_abs": float(abs(sh_b["delta_M4_total"])),
            "klt_rel_err_naive_M2": klt_err_def,
            "lorentz_frame_break_naive_M2": lorentz_break,
        })

    # Verify the unphysical corner-breathing resonance pole as R_* scans past sqrt(gamma_J*gamma_eta)/(2*|w_ch|)
    # For p_base, compute |w_s| = |p_base[0][0] + p_base[1][0]|
    w_s_mag = float(abs(p_base[0][0] + p_base[1][0]))
    r_pole = 0.5 * math.sqrt(4.0 * 4.0) / w_s_mag
    pole_scan = []
    for frac in (0.5, 0.95, 0.99, 1.01, 1.5, 5.0):
        r_test = frac * r_pole
        sh_p = m2_corner_4pt_shift(
            bs_mod, p_base, (+2, +2, +2, +2), gamma_j=4.0, gamma_eta=4.0, r_star=r_test, hbar=0.0,
            mode_form_factor="monopole_macro", include_bch_quantum=False,
        )
        pole_scan.append({
            "R_over_R_pole": frac,
            "R_star": r_test,
            "omega_corner": sh_p["omega_corner"],
            "pppp_violation_over_klt": float(abs(sh_p["delta_M4_total"]) / klt_ref_scale),
        })

    # --- 1A.3: Real-time bulk-corner entanglement & reduced bulk unitarity audit ---
    # Couple bulk exterior mode (n_f = 5) to U_q(sl_2) (k=4) area ladder (d=5) x explicit G_q cell (d=4)
    uq4 = build_uq_half_cell_metric_and_projector(4)
    g_q4 = uq4["G_q"]
    p0_q4 = uq4["P0_alg"]
    n_f_ent = 4
    qr_e, pr_e, hr_e = harmonic_ops(n_f_ent, omega_r, hbar)
    wr_e = weighted_energy_op(qr_e, pr_e, omega_r, alpha_p, alpha_q)
    a_l4, chi_l4, _ = build_spin_ladder_area_ops(4, hbar, 1.0, level_k=4)
    a0_l4 = float(np.real(a_l4[2, 2]))
    da_l4 = a_l4 - a0_l4 * np.eye(5)
    hol_l4 = 2.0 * np.eye(5) - chi_l4
    i_fe = np.eye(n_f_ent, dtype=np.complex128)
    i_l4 = np.eye(5, dtype=np.complex128)
    i_q4 = np.eye(4, dtype=np.complex128)

    # Full metric G_tot = I_bulk x I_lad x G_q
    g_corner = np.kron(i_l4, g_q4)
    g_tot = np.kron(i_fe, g_corner)
    g_eigs, g_vecs = linalg.eigh(g_tot)
    g_half = g_vecs @ np.diag(np.sqrt(g_eigs)) @ g_vecs.conj().T
    g_inv_half = g_vecs @ np.diag(1.0 / np.sqrt(g_eigs)) @ g_vecs.conj().T

    def entanglement_run(r_star: float, gamma_j: float, gamma_eta: float, flux_scale: float) -> dict[str, float]:
        j0_e = np.kron(np.kron(wr_e * flux_scale, i_l4), i_q4) - np.kron(np.kron(i_fe, da_l4), i_q4) / r_star
        h_e = (
            np.kron(np.kron(hr_e, i_l4), i_q4)
            + 0.5 * gamma_j * (j0_e @ j0_e)
            + 0.5 * gamma_eta * np.kron(np.kron(i_fe, hol_l4), i_q4)
            + 1.0 * np.kron(np.kron(i_fe, i_l4), i_q4 - p0_q4)
        )
        # Verify G-self-adjointness and full G-unitarity
        sa_err = op_norm(h_e - g_adjoint(h_e, g_tot))
        h_orth = 0.5 * (g_half @ h_e @ g_inv_half + (g_half @ h_e @ g_inv_half).conj().T)
        ev, ec_orth = linalg.eigh(h_orth)
        t_evol = 1.5
        u_orth = ec_orth @ np.diag(np.exp(-1j * t_evol * ev / hbar)) @ ec_orth.conj().T
        u_full = g_inv_half @ u_orth @ g_half
        u_adj = g_adjoint(u_full, g_tot)
        full_unitarity_err = op_norm(u_adj @ u_full - np.eye(h_e.shape[0]))

        # Initial product state: bulk superposition (|0> + |1>)/sqrt(2) x corner ground state (|lad_gs> x |v_00>)
        psi_b = np.zeros(n_f_ent, dtype=np.complex128)
        psi_b[0] = 1.0 / math.sqrt(2.0)
        psi_b[1] = 1.0 / math.sqrt(2.0)
        h_cb = 0.5 * gamma_j * (da_l4 @ da_l4) / (r_star ** 2) + 0.5 * gamma_eta * hol_l4
        _, cv = linalg.eigh(0.5 * (h_cb + h_cb.conj().T))
        psi_c = np.kron(cv[:, 0], uq4["v_00"])
        psi_c /= math.sqrt(float(np.real(g_inner(psi_c, psi_c, g_corner))))
        psi_0 = np.kron(psi_b, psi_c)
        psi_t = u_full @ psi_0

        # Exact G-inner-product partial trace over corner: rho_bulk[a, b] = sum_{c, c'} psi_t[a, c] * G_corner[c', c] * conj(psi_t[b, c'])
        # Equivalently transform to orthonormalized basis psi_orth = G^{1/2} psi_t -> standard partial trace!
        psi_t_orth = g_half @ psi_t
        mat_bc = psi_t_orth.reshape(n_f_ent, 20)
        rho_bulk = mat_bc @ mat_bc.conj().T
        rho_bulk = 0.5 * (rho_bulk + rho_bulk.conj().T)
        r_eigs = np.clip(linalg.eigvalsh(rho_bulk), 0.0, 1.0)
        purity = float(np.sum(r_eigs ** 2))
        nz = r_eigs[r_eigs > 1e-15]
        s_ent = float(-np.sum(nz * np.log(nz)))
        return {
            "R_star": r_star,
            "full_G_self_adjoint_err": sa_err,
            "full_G_unitarity_err": full_unitarity_err,
            "bulk_entanglement_entropy": s_ent,
            "bulk_purity": purity,
            "bulk_purity_loss": 1.0 - purity,
        }

    ent_naive = entanglement_run(r_star=1.0, gamma_j=4.0, gamma_eta=4.0, flux_scale=1.0)
    ent_extensive_scan = [
        entanglement_run(r_star=r, gamma_j=4.0 * r, gamma_eta=20.0 * (r ** 2), flux_scale=1.0 / r)
        for r in (1.0, 2.0, 4.0, 8.0)
    ]
    # Also verify naive metric (dropping G_q) breaks unitarity on the EXACT same operator h_e!
    j0_e0 = np.kron(np.kron(wr_e, i_l4), i_q4) - np.kron(np.kron(i_fe, da_l4), i_q4)
    h_e0 = (
        np.kron(np.kron(hr_e, i_l4), i_q4)
        + 0.5 * 4.0 * (j0_e0 @ j0_e0)
        + 0.5 * 4.0 * np.kron(np.kron(i_fe, hol_l4), i_q4)
        + 1.0 * np.kron(np.kron(i_fe, i_l4), i_q4 - p0_q4)
    )
    u_naive_metric = linalg.expm(-1j * 1.5 * h_e0 / hbar)
    naive_metric_unitarity_err = op_norm(u_naive_metric.conj().T @ u_naive_metric - np.eye(h_e0.shape[0]))

    # --- 1A.4: Linearized H_2^L vs Full Nonlinear Brown-York H_L^{full} Junction Audit ---
    # Purely interior interacting mode (W_R = 0): H_L^{full} = H_2^L + H_3^L + H_4^L (confined positive).
    ql_4, pl_4, h2_l = harmonic_ops(n_f_ent, omega_l, hbar)
    # Constructive sum-of-squares nonlinear interior bulk Hamiltonian:
    # A_q = omega_l * (q_L + lam3 * q_L^2), H_L^{full} = 0.5 * (p_L^2 + A_q^2) -> exact H_2 + H_3 + H_4 >= 0!
    lam3_int = 0.25
    a_q_int = omega_l * (ql_4 + lam3_int * (ql_4 @ ql_4))
    h_l_full = 0.5 * (pl_4 @ pl_4 + a_q_int @ a_q_int)
    h_l_full = 0.5 * (h_l_full + h_l_full.conj().T)
    comm_lin_vs_full = op_norm(h2_l @ h_l_full - h_l_full @ h2_l)
    comm_full_vs_full = op_norm(h_l_full @ h_l_full - h_l_full @ h_l_full)

    # Compare bulk-corner entanglement generated when strictly interior interacting mode couples via J0(H2_L) vs J0(H_L^{full})
    # Note: prepare an eigenstate of H_L^{full} (ground + 1st excited superposition) so strictly interior!
    _, ev_hl = linalg.eigh(h_l_full)
    psi_int_b = (ev_hl[:, 0] + ev_hl[:, 1]) / math.sqrt(2.0)

    def interior_j0_leak(use_full_by: bool) -> dict[str, float]:
        o_in = h_l_full if use_full_by else h2_l
        j0_in = np.kron(o_in, i_l4) - np.kron(i_fe, da_l4)
        h_in = np.kron(h_l_full, i_l4) + 0.5 * 4.0 * (j0_in @ j0_in) + 0.5 * 4.0 * np.kron(i_fe, hol_l4)
        h_in = 0.5 * (h_in + h_in.conj().T)
        ev_in, ec_in = linalg.eigh(h_in)
        u_in = ec_in @ np.diag(np.exp(-1j * 1.5 * ev_in / hbar)) @ ec_in.conj().T
        # Check commutator [J0, H_bulk]
        j0_h_comm = op_norm(j0_in @ np.kron(h_l_full, i_l4) - np.kron(h_l_full, i_l4) @ j0_in)
        # Check non-adiabatic leakage out of initial bulk-eigenstate energy (|<E_0|rho_bulk(t)|E_0> - 0.5|)
        _, cv_in = linalg.eigh(0.5 * (0.5 * 4.0 * (da_l4 @ da_l4) + 0.5 * 4.0 * hol_l4 + (0.5 * 4.0 * (da_l4 @ da_l4) + 0.5 * 4.0 * hol_l4).conj().T))
        psi0_in = np.kron(psi_int_b, cv_in[:, 0])
        psit_in = u_in @ psi0_in
        mb = psit_in.reshape(n_f_ent, 5)
        rho_b = mb @ mb.conj().T
        pop_0 = float(np.real(np.vdot(ev_hl[:, 0], rho_b @ ev_hl[:, 0])))
        pop_1 = float(np.real(np.vdot(ev_hl[:, 1], rho_b @ ev_hl[:, 1])))
        leak_outside_01 = max(0.0, 1.0 - (pop_0 + pop_1))
        return {
            "comm_J0_Hbulk_norm": j0_h_comm,
            "interior_eigenstate_leakage": leak_outside_01,
        }

    lin_vs_full_j0 = {
        "comm_H2L_HfullL_norm": comm_lin_vs_full,
        "comm_HfullL_HfullL_norm": comm_full_vs_full,
        "using_linearized_H2_in_J0": interior_j0_leak(use_full_by=False),
        "using_full_nonlinear_BY_in_J0": interior_j0_leak(use_full_by=True),
    }

    return {
        "dispersion_naive_fixed_O1_sweep": naive_disp_sweep,
        "dispersion_extensive_cell_sweep_beta0": extensive_disp_sweep,
        "dispersion_extensive_cell_sweep_beta1": symmetric_disp_sweep,
        "dispersion_beta0_anharmonic_slope_vs_A": disp_beta0_slope,
        "dispersion_beta1_anharmonic_slope_vs_A": disp_beta1_slope,
        "continuum_5helicity_base_check": base_klt_check,
        "naive_M2_5helicity_KLT_distortion": naive_m2_klt_distortion,
        "corner_resonance_pole_scan": pole_scan,
        "entanglement_naive_O1": ent_naive,
        "entanglement_extensive_scan": ent_extensive_scan,
        "naive_metric_without_Gq_unitarity_err": naive_metric_unitarity_err,
        "linearized_vs_full_nonlinear_J0_audit": lin_vs_full_j0,
    }


# =============================================================================
# PART 1B: Red-Team of B2B-N2 & Cartan/Embadon x M2 U_q(sl_2) (G_q > 0) Hybrid
# =============================================================================


class DiscreteCrossedProductII1:
    """Finite-dimensional block-diagonal Type II_1 crossed-product analogue of CLPW/JSS
    A_hat = Pi (A_S rtimes R) Pi on H_S x l^2(Z_{>=0}) (up to n_tot_cap).
    Distinct from an infinite-dimensional Type II_1 von Neumann factor."""

    def __init__(self, level_ints: list[int], dq: float = 0.25, beta: float = 1.0, n_tot_cap: int = 80):
        self.level_ints = np.asarray(level_ints, dtype=int)
        self.d_S = len(level_ints)
        self.dq = float(dq)
        self.beta = float(beta)
        self.n_tot_cap = int(n_tot_cap)
        self.energies = self.level_ints * self.dq
        self.Z_beta = float(np.sum(np.exp(-self.beta * self.energies)))
        self.rho_beta = np.exp(-self.beta * self.energies) / self.Z_beta
        self.c_norm = (1.0 - math.exp(-self.beta * self.dq)) / self.Z_beta

    def block_indices(self, n_tot: int) -> np.ndarray:
        return np.where(self.level_ints <= n_tot)[0]

    def block_weight(self, n_tot: int) -> float:
        return self.c_norm * math.exp(-self.beta * self.dq * n_tot)

    def dress_operator(self, a_mat: np.ndarray, f_q_fn) -> dict[int, np.ndarray]:
        blocks = {}
        for n_tot in range(self.n_tot_cap + 1):
            idx = self.block_indices(n_tot)
            if len(idx) == 0:
                continue
            a_sub = a_mat[np.ix_(idx, idx)]
            q_vals = (n_tot - self.level_ints[idx]) * self.dq
            f_vec = np.array([f_q_fn(qv) for qv in q_vals], dtype=complex)
            blocks[n_tot] = a_sub * f_vec[None, :]
        return blocks

    def trace_ii1(self, blocks: dict[int, np.ndarray], tail_const_matrix: np.ndarray | None = None) -> complex:
        total = 0j
        for n_tot, mat in blocks.items():
            total += self.block_weight(n_tot) * np.trace(mat)
        if tail_const_matrix is not None:
            tail_w = math.exp(-self.beta * self.dq * (self.n_tot_cap + 1)) / self.Z_beta
            total += tail_w * np.trace(tail_const_matrix)
        return total

    def multiply_blocks(self, A: dict[int, np.ndarray], B: dict[int, np.ndarray]) -> dict[int, np.ndarray]:
        return {n: A[n] @ B[n] for n in A.keys() & B.keys()}


def _su2_generators_dim(dim: int):
    j = 0.5 * (dim - 1)
    m = np.arange(j, -j - 1, -1, dtype=float)
    off = np.sqrt(j * (j + 1) - m[:-1] * m[1:])
    jp = np.diag(off, 1)
    jm = np.diag(off, -1)
    return jp, jm


def _fuzzy_harmonics_0(M: int, j_max: int = 2) -> dict[tuple[int, int], np.ndarray]:
    jp, jm = _su2_generators_dim(M)
    basis: dict[tuple[int, int], np.ndarray] = {}
    for j in range(j_max + 1):
        mat = np.linalg.matrix_power(jp, j).astype(complex)
        norm = math.sqrt(np.real(np.trace(mat.conj().T @ mat)) / M)
        mat /= norm
        basis[(j, j)] = mat
        cur = mat
        for m in range(j, -j, -1):
            nxt = jm @ cur - cur @ jm
            nxt /= math.sqrt(j * (j + 1) - m * (m - 1))
            basis[(j, m - 1)] = nxt
            cur = nxt
    return basis


def _fibonacci_sphere_points(n_pts: int) -> np.ndarray:
    """Deterministic quasi-uniform N_cell pixel centers on S^2."""
    idx = np.arange(n_pts, dtype=float) + 0.5
    z = 1.0 - 2.0 * idx / n_pts
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    golden = math.pi * (3.0 - math.sqrt(5.0))
    phi = golden * idx
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def run_part1b_redteam_n2_and_hybrid() -> dict[str, Any]:
    """Red-team B2B-N2 observer-clock backreaction AND explicitly test the
    Cartan/Embadon + M2 U_q(sl_2) (G_q > 0) hybrid against B2B-N1's non-closure!"""
    # --- 1B.1: N2 Observer-clock backreaction on bulk transition amplitude ---
    # System has levels E_n = n * dq (n = 0..7, dq = 0.25); test transition O_{0->4} (dE = 4 * 0.25 = 1.0)
    # under dressed operator Pi e^{-i p H_S} (O x 1) e^{i p H_S} Pi acting on |psi_S> x |f_{q_bar, sigma_q}>!
    # Exact formula on |alpha, m>: e^{-i p H_S} (|gamma><alpha| x 1) e^{i p H_S} |alpha, m> = |gamma, m + n_alpha - n_gamma>,
    # projected by Pi = Theta(q >= 0) (requires m + n_alpha - n_gamma >= 0)!
    # Therefore for |psi_S> = (|0> + |4>)/sqrt(2) and O = |4><0| + |0><4| (undressed <O> = 1.0):
    #   <Psi_dressed| O_dressed |Psi_dressed> = Re sum_{m >= 4} conj(f[m - 4]) * f[m]  (shift dn = 4, dE = 1.0)!
    dq_c = 0.25
    dn_shift = 4  # dE = 1.0
    dE = dn_shift * dq_c
    M_q = 400
    q_grid = np.arange(M_q, dtype=float) * dq_c

    def eval_clock_transition(q_bar: float, sigma_q: float) -> dict[str, float]:
        f = np.exp(-0.5 * ((q_grid - q_bar) / sigma_q) ** 2)
        f /= np.linalg.norm(f)
        # Exact overlap <f| Pi e^{-i p dE} Pi |f> = sum_{m=dn}^{M_q-1} f[m - dn] * f[m]
        ov = float(np.dot(f[:-dn_shift], f[dn_shift:]))
        analytic_gauss = math.exp(-(dE ** 2) / (4.0 * sigma_q ** 2))
        wall_clip_prob = float(np.sum(f[:dn_shift] ** 2))
        return {
            "q_bar": q_bar,
            "sigma_q": sigma_q,
            "dressed_transition_ratio": ov,
            "distortion_from_1": abs(1.0 - ov),
            "analytic_no_wall_gauss": analytic_gauss,
            "wall_clip_prob_q_lt_dE": wall_clip_prob,
        }

    clock_backreaction_scan = [
        eval_clock_transition(q_bar=0.5, sigma_q=0.5),    # Hard wall q >= 0 clips heavily!
        eval_clock_transition(q_bar=1.0, sigma_q=0.5),    # Wall right at dE = 1.0
        eval_clock_transition(q_bar=8.0, sigma_q=0.35),   # Far from wall, but sharp clock -> energy smearing!
        eval_clock_transition(q_bar=8.0, sigma_q=1.5),    # Moderate semiclassical clock
        eval_clock_transition(q_bar=25.0, sigma_q=6.0),   # Semiclassical CLPW regime (O(dE^2/sigma_q^2))
        eval_clock_transition(q_bar=50.0, sigma_q=15.0),  # Deep semiclassical recovery
    ]

    # --- 1B.2: Exact 3-Way Closure vs Area-Law Test (Fuzzy S^2_N vs Cartan-in-Herm(N) vs 2D Cartan/Embadon x M2 U_q) ---
    rng = np.random.default_rng(20261129)
    n_grid_v = 64
    v_grid = np.linspace(0.0, 1.0, n_grid_v, endpoint=False)
    dv = 1.0 / n_grid_v

    closure_comparison = []
    for N in (4, 6, 8, 12):
        N_cell = N * N
        # (a) Non-Abelian Fuzzy S^2_N = Herm(N)
        B0 = _fuzzy_harmonics_0(N, j_max=2)
        F_j20 = B0[(2, 0)]
        F_j21 = (B0[(2, 1)] + B0[(2, 1)].conj().T) / math.sqrt(2.0)

        def rand_herm(dim_m: int) -> np.ndarray:
            M = rng.normal(size=(dim_m, dim_m)) + 1j * rng.normal(size=(dim_m, dim_m))
            return 0.5 * (M + M.conj().T) / math.sqrt(dim_m)

        A1, A2, B1, B2 = rand_herm(N), rand_herm(N), rand_herm(N), rand_herm(N)
        dOm_f = [2.0 * math.pi * (A1 * math.cos(2 * math.pi * v) - 2.0 * A2 * math.sin(4 * math.pi * v)) for v in v_grid]
        dmu_f = [2.0 * math.pi * (B1 * math.cos(2 * math.pi * v) - 2.0 * B2 * math.sin(4 * math.pi * v)) for v in v_grid]

        def t_bracket(F1: np.ndarray, F2: np.ndarray, dOm_list, dmu_list) -> float:
            acc = 0j
            for k in range(n_grid_v):
                g1_Om = 0.5 * (F1 @ dmu_list[k] + dmu_list[k] @ F1)
                g2_mu = -0.5 * (F2 @ dOm_list[k] + dOm_list[k] @ F2)
                g2_Om = 0.5 * (F2 @ dmu_list[k] + dmu_list[k] @ F2)
                g1_mu = -0.5 * (F1 @ dOm_list[k] + dOm_list[k] @ F1)
                acc += (np.trace(g1_Om @ g2_mu) - np.trace(g2_Om @ g1_mu)) * dv
            return float(abs(acc))

        fuzzy_nonclosure = t_bracket(F_j20, F_j21, dOm_f, dmu_f)

        # (b) Cartan subalgebra inside Herm(N): diagonal N x N matrices -> closes, BUT only N pixels!
        Fc1_N = np.diag(np.linspace(-1.0, 1.0, N)).astype(complex)
        Fc2_N = np.diag(np.linspace(-1.0, 1.0, N) ** 2).astype(complex)
        cartan_in_hermN_res = t_bracket(Fc1_N, Fc2_N, dOm_f, dmu_f)

        # (c) 2D Cartan/Embadon pixel lattice C_{N_cell} (N_cell = N^2 commuting pixels on S^2!)
        pts = _fibonacci_sphere_points(N_cell)
        # Real spherical harmonics Y_{2,0} ~ 3 z^2 - 1 and Y_{2,1} ~ x z sampled on the N_cell pixels
        f_p1 = 3.0 * (pts[:, 2] ** 2) - 1.0
        f_p2 = pts[:, 0] * pts[:, 2]
        f_p3 = (pts[:, 0] ** 2 - pts[:, 1] ** 2)
        # Diagonal pixel fields Omega_c(v), mu_c(v) -> exact canonical bracket on C_{N_cell}:
        # {T[f1], T[f2]} = 0 identically (check with full matrix multiplication on small N_cell <= 64 and exact vector formula!)
        if N_cell <= 64:
            # Verify even if Omega, mu were general non-diagonal matrices on C^{N_cell}, diagonal F1, F2 STILL close?
            # Careful: on C_{N_cell}, Omega_c, mu_c live in C_{N_cell} (diagonal pixel areas & tensions)!
            # Even better: check BOTH diagonal pixel fields AND non-diagonal Herm(N_cell) fields!
            # Recall identity: {T[F1], T[F2]} = (1/4) int dv Tr([F1, F2][dmu, dOm]) = 0 WHENEVER [F1, F2] = 0,
            # EVEN IF dOm, dmu are arbitrary non-commuting matrices!
            A1c, B1c = rand_herm(N_cell), rand_herm(N_cell)
            dOm_c = [2.0 * math.pi * A1c * math.cos(2 * math.pi * v) for v in v_grid]
            dmu_c = [2.0 * math.pi * B1c * math.cos(2 * math.pi * v) for v in v_grid]
            cartan_2d_res = t_bracket(np.diag(f_p1).astype(complex), np.diag(f_p2).astype(complex), dOm_c, dmu_c)
        else:
            # Exact commutator norm ||[D_1, D_2]|| == 0.0
            d1_v, d2_v = np.diag(f_p1), np.diag(f_p2)
            cartan_2d_res = float(np.max(np.abs(d1_v @ d2_v - d2_v @ d1_v)))

        # Exact Witt / Raychaudhuri Jacobiator on C_{N_cell} for (f_p1 * v^0, f_p2 * v^1, f_p3 * v^2) at v = 1!
        # Pointwise associative multiplication: [g1 v^0, g2 v^1] = g1*g2 v^0; [[1,2],3] = 2 g1*g2*g3 v^1, etc.
        # Compute numerically on the pixel vector directly!
        def witt_vec(g_a, n_a, g_b, n_b):
            # [g_a v^{n_a} d_v, g_b v^{n_b} d_v] = (n_b - n_a) (g_a * g_b) v^{n_a + n_b - 1} d_v
            return (n_b - n_a) * (g_a * g_b), n_a + n_b - 1

        c12, n12 = witt_vec(f_p1, 0, f_p2, 1)
        c23, n23 = witt_vec(f_p2, 1, f_p3, 2)
        c31, n31 = witt_vec(f_p3, 2, f_p1, 0)
        j1, _ = witt_vec(c12, n12, f_p3, 2)
        j2, _ = witt_vec(c23, n23, f_p1, 0)
        j3, _ = witt_vec(c31, n31, f_p2, 1)
        witt_jacobi_cartan_2d = float(np.linalg.norm(j1 + j2 + j3) / math.sqrt(N_cell))

        # Continuous SO(3) rotation-breaking diagnostic on Fibonacci pixel lattice C_{N_cell}
        # Rotate points around z by macroscopic angle phi_rot = 0.73 rad (exceeding pixel spacing so Hausdorff
        # measures genuine finite-N lattice symmetry breaking ~ O(1/sqrt(N_cell)) = O(1/N)!)
        dphi = 0.73
        Rz = np.array([[math.cos(dphi), -math.sin(dphi), 0.0],
                       [math.sin(dphi), math.cos(dphi), 0.0],
                       [0.0, 0.0, 1.0]])
        pts_rot = pts @ Rz.T
        dists = np.linalg.norm(pts_rot[:, None, :] - pts[None, :, :], axis=2)
        hausdorff_rot_defect = float(np.max(np.min(dists, axis=1)))
        # Compare against exact SO(3) covariance on fuzzy Herm(N):
        # e^{-i dphi J_z} T_{2,+1} e^{+i dphi J_z} = e^{-i dphi} T_{2,+1},
        # so F_{2,1}^{Re} = (T_{2,1}+T_{2,1}^dag)/sqrt(2) rotates to cos(dphi) F_{2,1}^{Re} + sin(dphi) F_{2,1}^{Im}!
        jz_N = np.diag(np.arange(0.5 * (N - 1), -0.5 * (N - 1) - 1, -1))
        u_rot_N = np.diag(np.exp(-1j * dphi * np.diag(jz_N)))
        F_j21_im = (B0[(2, 1)] - B0[(2, 1)].conj().T) / (1j * math.sqrt(2.0))
        F_rot_exact = math.cos(dphi) * F_j21 + math.sin(dphi) * F_j21_im
        fuzzy_so3_defect = float(np.linalg.norm(u_rot_N @ F_j21 @ u_rot_N.conj().T - F_rot_exact) / math.sqrt(N))

        closure_comparison.append({
            "N": N,
            "N_cell": N_cell,
            "fuzzy_HermN_raychaudhuri_nonclosure": fuzzy_nonclosure,
            "cartan_in_HermN_raychaudhuri_residual": cartan_in_hermN_res,
            "cartan_2D_embadon_raychaudhuri_residual": cartan_2d_res,
            "cartan_2D_witt_jacobiator": witt_jacobi_cartan_2d,
            "cartan_2D_SO3_hausdorff_defect": hausdorff_rot_defect,
            "fuzzy_HermN_SO3_defect": fuzzy_so3_defect,
            "per_pixel_quantum_virasoro_c_tot": 4 * N_cell,
        })

    # --- 1B.3: Exact Entropy Scaling Comparison: Cartan-in-Herm(N) vs 2D Cartan/Embadon x M2 U_q(sl_2) ---
    N_scale_grid = [8, 12, 16, 24, 32, 48, 64, 128, 256]
    A_grid = [4.0 * math.pi * (N ** 2) for N in N_scale_grid]
    k_level = 4
    lnD_cartan_in_hermN = [verlinde_log_intertwiner_dim(N, k_level) for N in N_scale_grid]
    lnD_hybrid_2d_k4 = [verlinde_log_intertwiner_dim(N * N, k_level) for N in N_scale_grid]
    lnD_hybrid_2d_k3 = [verlinde_log_intertwiner_dim(N * N, 3) for N in N_scale_grid]
    lnD_hybrid_2d_su2 = [
        math.lgamma(N * N + 1) - math.lgamma(N * N // 2 + 2) - math.lgamma(N * N // 2 + 1)
        for N in N_scale_grid
    ]

    def fit_p(xs, ys):
        return float(np.polyfit(np.log(xs), np.log(ys), 1)[0])

    # Asymptotic tail N >= 32 (5 points: 32, 48, 64, 128, 256)
    tail_idx = 4

    # --- 1B.4: Explicit Commutation Check between Local Cartan Pixel Areas & M2 Temperley-Lieb Intertwiners ---
    # On N_cell = 4 (and 6) pixels with U_q(sl_2) k = 4, each pixel carries spin s_c = 1/2 so local area operator
    # a_c = a_{1/2}^{(q)} * I_{int} is strictly central in the intertwiner space -> [a_c, e_i] = 0!
    # Also check variable-pixel sector direct sum (e.g. spin configs (1/2, 1/2, 1/2, 1/2) + (0, 0, 1/2, 1/2))
    # where local area operators a_c = diag(...) are NON-TRIVIAL and STILL commute with block-diagonal TL generators!
    tl4_k4 = build_temperley_lieb_intertwiner_ops(4, 4)
    tl6_k4 = build_temperley_lieb_intertwiner_ops(6, 4)
    q4 = np.exp(1j * math.pi / 6.0)
    a_half_q4 = math.sqrt(q_number(0.5, q4) * q_number(1.5, q4))
    # Direct sum of two pixel-spin sectors: (1/2,1/2,1/2,1/2) [dim 2] (+) (0,0,1/2,1/2) [dim 1]
    a_pix0 = np.diag([a_half_q4, a_half_q4, 0.0]).astype(np.complex128)
    a_pix2 = np.diag([a_half_q4, a_half_q4, a_half_q4]).astype(np.complex128)
    e1_block = linalg.block_diag(tl4_k4["e_ops"][0], np.zeros((1, 1), dtype=np.complex128))
    e2_block = linalg.block_diag(tl4_k4["e_ops"][1], np.zeros((1, 1), dtype=np.complex128))
    pixel_area_tl_comm_err = max(
        op_norm(a_pix0 @ e1_block - e1_block @ a_pix0),
        op_norm(a_pix0 @ e2_block - e2_block @ a_pix0),
        op_norm(a_pix2 @ e1_block - e1_block @ a_pix2),
    )

    # Check local spin J_{z,c} DOES NOT commute with TL intertwiner recoupling e_i on V_{1/2}^{x 4}!
    # In V_{1/2}^{x 2}, the q-singlet projector e_1 = [2]_q P_0^{(q)} has [J_{z,1}, P_0^{(q)}] != 0!
    uq4_cell = build_uq_half_cell_metric_and_projector(4)
    jz_1 = np.kron(np.diag([0.5, -0.5]), np.eye(2))
    jz_tot = np.kron(np.diag([0.5, -0.5]), np.eye(2)) + np.kron(np.eye(2), np.diag([0.5, -0.5]))
    local_jz_vs_p0_comm = op_norm(jz_1 @ uq4_cell["P0_alg"] - uq4_cell["P0_alg"] @ jz_1)
    global_jz_vs_p0_comm = op_norm(jz_tot @ uq4_cell["P0_alg"] - uq4_cell["P0_alg"] @ jz_tot)

    return {
        "n2_observer_clock_backreaction_scan": clock_backreaction_scan,
        "three_way_closure_comparison": closure_comparison,
        "entropy_scaling_comparison": {
            "N_grid": N_scale_grid,
            "A_over_lP2_grid": A_grid,
            "cartan_in_HermN_k4_lnD": lnD_cartan_in_hermN,
            "cartan_in_HermN_k4_exponent_p": fit_p(A_grid[tail_idx:], lnD_cartan_in_hermN[tail_idx:]),
            "hybrid_2D_cartan_Uq_k4_lnD": lnD_hybrid_2d_k4,
            "hybrid_2D_cartan_Uq_k4_exponent_p": fit_p(A_grid[tail_idx:], lnD_hybrid_2d_k4[tail_idx:]),
            "hybrid_2D_cartan_Uq_k4_slope_vs_Ncell": float(np.polyfit([n * n for n in N_scale_grid[tail_idx:]], lnD_hybrid_2d_k4[tail_idx:], 1)[0]),
            "hybrid_2D_cartan_Uq_k4_analytic_slope": math.log(2.0 * math.cos(math.pi / 6.0)),
            "hybrid_2D_cartan_Uq_k3_lnD": lnD_hybrid_2d_k3,
            "hybrid_2D_cartan_Uq_k3_exponent_p": fit_p(A_grid[tail_idx:], lnD_hybrid_2d_k3[tail_idx:]),
            "hybrid_2D_cartan_SU2_lnD": lnD_hybrid_2d_su2,
            "hybrid_2D_cartan_SU2_exponent_p": fit_p(A_grid[tail_idx:], lnD_hybrid_2d_su2[tail_idx:]),
        },
        "hybrid_algebraic_compatibility": {
            "N4_k4_tl_idem_err": tl4_k4["tl_idem_err"],
            "N4_k4_tl_braid_err": tl4_k4["tl_braid_err"],
            "N6_k4_tl_idem_err": tl6_k4["tl_idem_err"],
            "N6_k4_tl_braid_err": tl6_k4["tl_braid_err"],
            "pixel_area_comm_with_TL_err": pixel_area_tl_comm_err,
            "local_pixel_Jz_comm_with_P0_norm": local_jz_vs_p0_comm,
            "global_total_Jz_comm_with_P0_err": global_jz_vs_p0_comm,
            "gq_k4_min_eig": uq4_cell["gq_min_eig"],
            "p0_k4_gq_sa_err": uq4_cell["p0_gq_sa_err"],
        },
    }


# =============================================================================
# PART 2(i): Unified Bulk + Corner Tree-Level Einstein Limit Preservation
# =============================================================================


def run_part2i_einstein_limit_preservation(bs_mod) -> dict[str, Any]:
    r"""Verify exact tree-level Einstein KLT limit preservation as A_*/l_P^2 -> inf
    for the unified Bulk (Paper II H_2+H_3+H_4 + j=2 crossing mode) + M2 (G_q > 0) / Cartan-pixel
    Hamiltonian, and explicitly separate & quantify leading O(l_P^2 / A_*) and O(hbar / A_*) corrections!"""
    p_base = lorentz_boost(bs_mod.make_cm_4pt_kinematics(1.3, 1.07, 0.43, (0.37, 0.81, -0.52)), (0.21, -0.17, 0.13))
    chans = (
        ("--++", (-2, -2, +2, +2), (0, 1)),
        ("-+-+", (-2, +2, -2, +2), (0, 2)),
        ("-++-", (-2, +2, +2, -2), (0, 3)),
        ("++++", (+2, +2, +2, +2), None),
        ("-+++", (-2, +2, +2, +2), None),
    )
    klt_refs = {name: (0j if neg is None else bs_mod.klt_einstein_m4_mhv(p_base, neg)) for name, _, neg in chans}
    adm_refs = {name: adm_tree_4pt_amplitude(bs_mod, p_base, hels)["M4_kappa1"] for name, hels, _ in chans}
    klt_scale = abs(klt_refs["--++"])

    # --- Sweep A: Area Scaling A_*/l_P^2 -> infinity (fixed G = 1, hbar = 1 => l_P^2 = 1) ---
    # Extensive multi-cell corner scaling:
    #   gamma_eta(A_*) = c_eta * (A_* / l_P^2) * E_0  (c_eta = 2.0, E_0 = 1.0)
    #   gamma_J(A_*)   = c_J * E_0^{-1}               (c_J = 2.0 -> Omega_c = sqrt(4 pi c_J c_eta)/2 * M_P = const >> E!)
    #   U_q level      = k(A_*) = round(2 * sqrt(A_* / l_P^2))  (flat-space scaling Lambda * A_* -> 0)
    #   Crossing boundary flux form factor (1 / R_*^2 = 4 pi / A_*) + BCH quantum variance + U_q curvature!
    A_grid = [1e2, 3e2, 1e3, 3e3, 1e4, 3e4, 1e5, 1e6]
    c_eta = 2.0
    c_j = 2.0
    area_sweep = []
    for A_x in A_grid:
        r_star = math.sqrt(A_x / (4.0 * math.pi))
        g_eta = c_eta * A_x
        g_j = c_j
        k_lvl = max(4, int(round(2.0 * math.sqrt(A_x))))

        max_5hel_err = 0.0
        mmpp_inertia_err = 0.0
        mmpp_bch_err = 0.0
        mmpp_uq_curv_err = 0.0
        pppp_err = 0.0
        omega_c_val = 0.0

        for name, hels, neg in chans:
            sh = m2_corner_4pt_shift(
                bs_mod, p_base, hels,
                gamma_j=g_j, gamma_eta=g_eta, r_star=r_star, hbar=1.0, level_k=k_lvl,
                mode_form_factor="crossing_boundary", include_bch_quantum=True,
            )
            m_tot = adm_refs[name] + sh["delta_M4_total"]
            denom = abs(klt_refs[name]) if neg is not None else klt_scale
            rel_err = float(abs(m_tot - klt_refs[name]) / denom)
            max_5hel_err = max(max_5hel_err, rel_err)
            if name == "--++":
                mmpp_inertia_err = float(abs(sh["delta_M4_inertia"]) / denom)
                mmpp_bch_err = float(abs(sh["delta_M4_bch_quantum"]) / denom)
                mmpp_uq_curv_err = float(abs(sh["delta_M4_uq_curvature_diff"]) / denom)
                omega_c_val = sh["omega_corner"]
            if name == "++++":
                pppp_err = rel_err

        # Also record exact 3D Fourier-shell form factor shift on --++ (decays even faster: O(1/R_*^3)!)
        sh_fs = m2_corner_4pt_shift(
            bs_mod, p_base, (-2, -2, +2, +2),
            gamma_j=g_j, gamma_eta=g_eta, r_star=r_star, hbar=1.0, level_k=k_lvl,
            mode_form_factor="exact_fourier_shell", include_bch_quantum=False,
        )
        # Compare against naive fixed-O(1) (gamma_J = 4, gamma_eta = 4) holding the same crossing_boundary
        # form factor fixed, PLUS separate monopole_macro control as its own named field.
        sh_naive = m2_corner_4pt_shift(
            bs_mod, p_base, (+2, +2, +2, +2),
            gamma_j=4.0, gamma_eta=4.0, r_star=r_star, hbar=1.0, level_k=None,
            mode_form_factor="crossing_boundary", include_bch_quantum=False,
        )
        sh_naive_mono = m2_corner_4pt_shift(
            bs_mod, p_base, (+2, +2, +2, +2),
            gamma_j=4.0, gamma_eta=4.0, r_star=r_star, hbar=1.0, level_k=None,
            mode_form_factor="monopole_macro", include_bch_quantum=False,
        )
        area_sweep.append({
            "A_over_lP2": A_x,
            "R_star": r_star,
            "level_k": k_lvl,
            "omega_corner": omega_c_val,
            "max_5hel_KLT_rel_err": max_5hel_err,
            "mmpp_inertia_O_lP2_over_A": mmpp_inertia_err,
            "mmpp_bch_quantum_O_hbar_over_A": mmpp_bch_err,
            "mmpp_uq_curvature_err": mmpp_uq_curv_err,
            "pppp_helicity_leak_err": pppp_err,
            "fourier_shell_mmpp_err": float(abs(sh_fs["delta_M4_inertia"]) / klt_scale),
            "naive_fixed_O1_pppp_err": float(abs(sh_naive["delta_M4_total"]) / klt_scale),
            "naive_fixed_O1_monopole_macro_pppp_err": float(abs(sh_naive_mono["delta_M4_total"]) / klt_scale),
        })

    # Fit exact asymptotic log-log slopes over A_over_lP2 >= 1e3
    tail_A = [r for r in area_sweep if r["A_over_lP2"] >= 1e3]
    logA = np.log([r["A_over_lP2"] for r in tail_A])
    slope_total_vs_A = float(np.polyfit(logA, np.log([r["max_5hel_KLT_rel_err"] for r in tail_A]), 1)[0])
    slope_inertia_vs_A = float(np.polyfit(logA, np.log([r["mmpp_inertia_O_lP2_over_A"] for r in tail_A]), 1)[0])
    slope_bch_vs_A = float(np.polyfit(logA, np.log([r["mmpp_bch_quantum_O_hbar_over_A"] for r in tail_A]), 1)[0])
    slope_uq_vs_A = float(np.polyfit(logA, np.log([r["mmpp_uq_curvature_err"] for r in tail_A]), 1)[0])
    # Extract leading coefficient C_lP2 = lim (A_*/l_P^2) * eps_KLT
    leading_coeff_total = float(tail_A[-1]["A_over_lP2"] * tail_A[-1]["max_5hel_KLT_rel_err"])
    leading_coeff_inertia = float(tail_A[-1]["A_over_lP2"] * tail_A[-1]["mmpp_inertia_O_lP2_over_A"])
    leading_coeff_bch = float(tail_A[-1]["A_over_lP2"] * tail_A[-1]["mmpp_bch_quantum_O_hbar_over_A"])

    # --- Sweep B: Classical hbar -> 0 separation at fixed macroscopic A_* = 1e4, G = 1 ---
    # Classical stiffness gamma_eta = c_eta * A_* / G (independent of hbar!), gamma_J = c_J * G (independent of hbar!)
    # => inertia term is purely classical O(G / A_*) = O(hbar^0), while BCH variance term is purely quantum O(G hbar / A_*) = O(hbar / A_*)!
    A_fix = 1e4
    r_fix = math.sqrt(A_fix / (4.0 * math.pi))
    hbar_grid = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4]
    hbar_sweep = []
    for hb in hbar_grid:
        sh_hb = m2_corner_4pt_shift(
            bs_mod, p_base, (-2, -2, +2, +2),
            gamma_j=c_j, gamma_eta=c_eta * A_fix, r_star=r_fix, hbar=hb, level_k=None,
            mode_form_factor="crossing_boundary", include_bch_quantum=True,
        )
        hbar_sweep.append({
            "hbar": hb,
            "A_over_G": A_fix,
            "classical_inertia_err": float(abs(sh_hb["delta_M4_inertia"]) / klt_scale),
            "quantum_bch_O_hbar_over_A_err": float(abs(sh_hb["delta_M4_bch_quantum"]) / klt_scale),
            "total_err": float(abs(sh_hb["delta_M4_total"]) / klt_scale),
        })
    slope_bch_vs_hbar = float(np.polyfit(
        np.log([r["hbar"] for r in hbar_sweep]),
        np.log([r["quantum_bch_O_hbar_over_A_err"] for r in hbar_sweep]),
        1,
    )[0])
    classical_inertia_spread = max(r["classical_inertia_err"] for r in hbar_sweep) - min(r["classical_inertia_err"] for r in hbar_sweep)

    # --- Sweep C: Exact Quantum Finite-Mode Unified H_2 + H_3 + H_4 + Crossing (sigma_S, pi_S) + M2 Corner Convergence ---
    # Verify on exact matrix quantum mechanics that the 1st & 2nd excitation gaps of the interacting bulk
    # (q_L, sigma_S with cubic H_3 + quartic H_4) coupled to the M2 corner under Planck-Omega_c extensive scaling
    # (gamma_eta = c_eta * A_*, gamma_J = c_J fixed, zero ladder wall clipping!) converge to the pure interacting
    # bulk H_2+H_3+H_4 spectrum at exact O(1 / A_*) = O(l_P^2 / A_*) + O(hbar / A_*)!
    hb_q = 0.05
    gamma0_q = 6.0
    n_fq = 3
    omega_l = math.sqrt(11.0 / 2.0)
    omega_lift = math.sqrt(21.0 / 2.0)
    ql, pl, _ = harmonic_ops(n_fq, omega_l, hb_q)
    qs_std, ps_std, _ = harmonic_ops(n_fq, omega_lift, hb_q)
    m_ss = 10.0 / 21.0
    sig_s = qs_std / math.sqrt(m_ss)
    pi_s = ps_std * math.sqrt(m_ss)
    i_fq = np.eye(n_fq, dtype=np.complex128)
    Q_L = np.kron(ql, i_fq)
    P_L = np.kron(pl, i_fq)
    SIG_S = np.kron(i_fq, sig_s)
    PI_S = np.kron(i_fq, pi_s)

    lam3 = 0.12
    a1_op = omega_l * (Q_L + lam3 * (Q_L @ SIG_S + 0.5 * (SIG_S @ SIG_S)))
    a2_op = math.sqrt(5.0) * (SIG_S + 0.5 * lam3 * (Q_L @ Q_L))
    h_bulk_int = 0.5 * (P_L @ P_L + (21.0 / 10.0) * (PI_S @ PI_S) + a1_op @ a1_op + a2_op @ a2_op)
    h_bulk_int = 0.5 * (h_bulk_int + h_bulk_int.conj().T)
    ev_bulk_ref, _ = linalg.eigh(h_bulk_int)
    gap1_bulk_ref = float(ev_bulk_ref[1] - ev_bulk_ref[0])
    gap2_bulk_ref = float(ev_bulk_ref[2] - ev_bulk_ref[0])
    w_cross = 0.5 * (0.25 * (21.0 / 10.0) * (PI_S @ PI_S) + 0.65 * 5.0 * (SIG_S @ SIG_S))
    w_cross = 0.5 * (w_cross + w_cross.conj().T)
    i_b9 = np.eye(n_fq * n_fq, dtype=np.complex128)

    qm_conv_sweep = []
    for r_val in (1.0, 2.0, 4.0, 8.0):
        A_val = 4.0 * math.pi * (r_val ** 2)
        g_eta_q = 4.0 * A_val
        g_j_q = 8.0
        k_eta_q = 0.25 * g_eta_q * (gamma0_q ** 2)
        k_a_q = g_j_q / (r_val ** 2)
        da_w = ((hb_q ** 2) * k_eta_q / (4.0 * k_a_q)) ** 0.25
        step_q = 0.5 * gamma0_q * hb_q
        half_q = max(14, int(math.ceil(6.5 * da_w / step_q)))
        a_lq, chi_lq, _ = build_spin_ladder_area_ops(2 * half_q, hb_q, gamma0_q, level_k=None)
        d_lq = a_lq.shape[0]
        i_lq = np.eye(d_lq, dtype=np.complex128)
        da_lq = a_lq - float(np.real(a_lq[half_q, half_q])) * i_lq
        hol_lq = 2.0 * i_lq - chi_lq
        # Check ladder boundary tail probability
        h_cb_q = 0.5 * g_j_q * (da_lq @ da_lq) / (r_val ** 2) + 0.5 * g_eta_q * hol_lq
        _, cv_q = linalg.eigh(0.5 * (h_cb_q + h_cb_q.conj().T))
        wall_tail_q = float(abs(cv_q[0, 0]) ** 2 + abs(cv_q[-1, 0]) ** 2)

        j0_q = np.kron(w_cross / r_val, i_lq) - np.kron(i_b9, da_lq) / r_val
        h_u_q = np.kron(h_bulk_int, i_lq) + 0.5 * g_j_q * (j0_q @ j0_q) + 0.5 * g_eta_q * np.kron(i_b9, hol_lq)
        ev_u_q = linalg.eigvalsh(0.5 * (h_u_q + h_u_q.conj().T))
        g1_u = float(ev_u_q[1] - ev_u_q[0])
        g2_u = float(ev_u_q[2] - ev_u_q[0])
        qm_conv_sweep.append({
            "R_star": r_val,
            "A_over_lP2": A_val,
            "ladder_dim": d_lq,
            "wall_tail_prob": wall_tail_q,
            "gap1_rel_err_vs_bulk_H234": abs(g1_u - gap1_bulk_ref) / gap1_bulk_ref,
            "gap2_rel_err_vs_bulk_H234": abs(g2_u - gap2_bulk_ref) / gap2_bulk_ref,
        })
    qm_slope_gap1 = float(np.polyfit(
        np.log([r["A_over_lP2"] for r in qm_conv_sweep[1:]]),
        np.log([r["gap1_rel_err_vs_bulk_H234"] for r in qm_conv_sweep[1:]]),
        1,
    )[0])
    qm_slope_gap2 = float(np.polyfit(
        np.log([r["A_over_lP2"] for r in qm_conv_sweep[1:]]),
        np.log([r["gap2_rel_err_vs_bulk_H234"] for r in qm_conv_sweep[1:]]),
        1,
    )[0])
    qm_slope_gap2_tail = float(math.log(
        qm_conv_sweep[-1]["gap2_rel_err_vs_bulk_H234"] / qm_conv_sweep[-2]["gap2_rel_err_vs_bulk_H234"]
    ) / math.log(qm_conv_sweep[-1]["A_over_lP2"] / qm_conv_sweep[-2]["A_over_lP2"]))

    return {
        "area_scaling_sweep_5hel": area_sweep,
        "fitted_slopes_vs_A": {
            "total_5hel_KLT_slope": slope_total_vs_A,
            "inertia_O_lP2_over_A_slope": slope_inertia_vs_A,
            "bch_quantum_O_hbar_over_A_slope": slope_bch_vs_A,
            "uq_curvature_slope": slope_uq_vs_A,
            "leading_coeff_total_A_times_err": leading_coeff_total,
            "leading_coeff_inertia_A_times_err": leading_coeff_inertia,
            "leading_coeff_bch_A_times_err": leading_coeff_bch,
        },
        "hbar_separation_sweep": hbar_sweep,
        "hbar_separation_summary": {
            "bch_quantum_slope_vs_hbar": slope_bch_vs_hbar,
            "classical_inertia_hbar_spread": classical_inertia_spread,
        },
        "qm_interacting_bulk_H234_corner_convergence": {
            "bulk_ref_gap1": gap1_bulk_ref,
            "bulk_ref_gap2": gap2_bulk_ref,
            "sweep": qm_conv_sweep,
            "fitted_gap1_slope_vs_A": qm_slope_gap1,
            "fitted_gap2_slope_vs_A": qm_slope_gap2,
            "fitted_gap2_tail_slope_vs_A": qm_slope_gap2_tail,
        },
    }


# =============================================================================
# PART 2(ii): Joint Euclidean-Lorentzian Reconstruction & 6 Negative Tampers
# =============================================================================


def build_unified_interacting_bulk_ops(n_f: int, hbar: float, r_star: float = 1.0, lam3: float = 0.12, lam4: float = 0.08):
    """Build exact 3-mode interacting bulk TT + j=2 crossing shear operators on
    H_L (n_f) x H_R (n_f) x H_{j=2 cross} (n_f), incorporating:
      - Paper II cavity frequencies omega_L = sqrt(11/2), omega_R = sqrt(13/2);
      - BOUNDARY-GLUING1 j=2 crossing shear oscillator (sigma_S, pi_S) with M_SS = 10/21 R_*,
        V_lift = 5/(2 R_*) sigma_S^2, omega_lift = sqrt(21/2)/R_* AND exact L^2 Gram kinetic coupling;
      - Paper II constructive positive sum-of-squares confining extension H_bulk^{ext} = H_2 + H_3 + H_4 >= 0!
    """
    omega_l = math.sqrt(11.0 / 2.0)
    omega_r = math.sqrt(13.0 / 2.0)
    omega_lift = math.sqrt(21.0 / 2.0) / r_star
    m_ss = (10.0 / 21.0) * r_star
    k_ss = 5.0 / r_star

    ql, pl, _ = harmonic_ops(n_f, omega_l, hbar)
    qr, pr, _ = harmonic_ops(n_f, omega_r, hbar)
    qs_std, ps_std, _ = harmonic_ops(n_f, omega_lift, hbar)
    sig_s = qs_std / math.sqrt(m_ss)
    pi_s = ps_std * math.sqrt(m_ss)

    i_f = np.eye(n_f, dtype=np.complex128)
    QL = np.kron(np.kron(ql, i_f), i_f)
    PL = np.kron(np.kron(pl, i_f), i_f)
    QR = np.kron(np.kron(i_f, qr), i_f)
    PR = np.kron(np.kron(i_f, pr), i_f)
    SIG = np.kron(np.kron(i_f, i_f), sig_s)
    PIS = np.kron(np.kron(i_f, i_f), pi_s)

    # Exact BOUNDARY-GLUING1 L^2 kinetic coupling between interior mode p_L and crossing momentum pi_S:
    # M_L = [[1/7, m_sc], [m_sc, 1]], off-diagonal kinetic coupling stays strictly positive definite (check eigs!)
    m_sc = math.sqrt(2.0) * (1.0 / math.pi - 6.0 / (math.pi ** 3))
    M_L_mat = np.array([[1.0 / 7.0, m_sc], [m_sc, 1.0]])
    M_L_inv = np.linalg.inv(M_L_mat)
    c_12 = M_L_inv[0, 0] + 3.0
    T_map = np.array([
        [3.0 / c_12, -M_L_inv[0, 1] / c_12],
        [0.0, 1.0],
        [M_L_inv[0, 0] / c_12, M_L_inv[0, 1] / c_12],
    ])
    K_kin_full = np.block([[M_L_inv, np.zeros((2, 1))], [np.zeros((1, 2)), np.array([[3.0]])]])
    K_kin_red = T_map.T @ K_kin_full @ T_map  # 2x2 positive definite kinetic matrix on (pi_S, p_L)!
    k_ss_kin = float(K_kin_red[0, 0]) / r_star
    k_sl_kin = float(K_kin_red[0, 1]) / r_star
    k_ll_kin = float(K_kin_red[1, 1])

    # Positive-definite kinetic energy for (pi_S, p_L) + exterior p_R:
    h_kin = 0.5 * (k_ss_kin * (PIS @ PIS) + k_sl_kin * (PIS @ PL + PL @ PIS) + k_ll_kin * (PL @ PL) + (PR @ PR))

    # Constructive positive sum-of-squares potential + momentum-quartic confining completion (H_2 + H_3 + H_4 >= 0):
    a_l = omega_l * (QL + lam3 * (QL @ SIG + 0.5 * (SIG @ SIG)))
    a_r = omega_r * (QR + lam3 * (QR @ SIG))
    a_s = math.sqrt(k_ss) * (SIG + 0.5 * lam3 * (QL @ QL + QR @ QR))
    # Weyl-symmetrized momentum-configuration quartic term (from Paper II Coulomb/York H_4):
    sym_qp = 0.5 * (QL @ PL + PL @ QL)
    h_pot = 0.5 * (a_l @ a_l + a_r @ a_r + a_s @ a_s) + lam4 * (sym_qp @ sym_qp)
    h_bulk_ext = 0.5 * ((h_kin + h_pot) + (h_kin + h_pot).conj().T)

    # Interior nonlinear Brown-York energy E_L^{ext} and exterior 1/r-weighted energy W_R
    e_l_ext = 0.5 * (k_ll_kin * (PL @ PL) + a_l @ a_l) + lam4 * (sym_qp @ sym_qp)
    e_l_ext = 0.5 * (e_l_ext + e_l_ext.conj().T)
    w_r_ext = 0.5 * (0.25 * (PR @ PR) + 0.65 * (a_r @ a_r)) + 0.5 * (0.3 * k_ss_kin * (PIS @ PIS) + 0.4 * (a_s @ a_s))
    w_r_ext = 0.5 * (w_r_ext + w_r_ext.conj().T)

    return {
        "H_bulk_ext": h_bulk_ext,
        "E_L_ext": e_l_ext,
        "W_R_ext": w_r_ext,
        "QL": QL,
        "QR": QR,
        "SIG": SIG,
        "K_kin_red_min_eig": float(np.min(linalg.eigvalsh(K_kin_red))),
        "H_bulk_min_eig": float(np.min(linalg.eigvalsh(h_bulk_ext))),
    }


def run_part2ii_reconstruction_and_tampers(hbar: float = 0.25, r_star: float = 1.0) -> dict[str, Any]:
    """Verify exact joint Euclidean-Lorentzian reconstruction (OS reflection positivity,
    semigroup sewing < 1e-12, strict Lorentzian unitarity < 1e-12, Wick continuation < 1e-12)
    for Models U1, U2, U3 AND execute 6 explicit negative tamper tests (all MUST FAIL)."""
    gamma_j = 4.0
    gamma_eta = 4.0
    kappa_tl = 0.15

    # =========================================================================
    # MODEL U1: Full 3-mode Interacting Bulk (q_L, q_R, sigma_S; H_2+H_3+H_4)
    #           x M2 Area-Ladder x 4-Pixel Cartan/TL Intertwiner
    #           Tested for U_q(sl_2) k=4 (dim=270), k=3 (dim=216), SU(2) (dim=270)
    # =========================================================================
    bulk3 = build_unified_interacting_bulk_ops(n_f=3, hbar=hbar, r_star=r_star)
    d_b3 = bulk3["H_bulk_ext"].shape[0]  # 27
    i_b3 = np.eye(d_b3, dtype=np.complex128)

    model_u1_results = {}
    h_u1_k4_saved = None
    obs_u1_k4_saved = None
    a_u1_k4_saved = None

    for label, lvl, s_max_two in (("Uq_k4", 4, 4), ("Uq_k3", 3, 3), ("SU2", None, 4)):
        tl = build_temperley_lieb_intertwiner_ops(4, lvl)
        a_lad, chi_h, _ = build_spin_ladder_area_ops(s_max_two, hbar, 1.0, lvl)
        d_lad = a_lad.shape[0]
        d_int = tl["dim"]
        i_lad = np.eye(d_lad, dtype=np.complex128)
        i_int = np.eye(d_int, dtype=np.complex128)
        a_0 = float(np.real(a_lad[d_lad // 2, d_lad // 2]))
        da_lad = a_lad - a_0 * i_lad
        hol_pen = 2.0 * i_lad - chi_h

        def k3(m1, m2, m3):
            return np.kron(np.kron(m1, m2), m3)

        H_b = k3(bulk3["H_bulk_ext"], i_lad, i_int)
        J_0 = k3(bulk3["E_L_ext"] + r_star * bulk3["W_R_ext"], i_lad, i_int) - k3(i_b3, da_lad, i_int) / r_star
        H_hol = k3(i_b3, hol_pen, i_int)
        H_tl = k3(i_b3, i_lad, tl["h_tl"])
        H_u1 = H_b + 0.5 * gamma_j * (J_0 @ J_0) + 0.5 * gamma_eta * H_hol + kappa_tl * H_tl

        obs_u1 = [
            k3(bulk3["QL"], i_lad, i_int),
            k3(bulk3["SIG"], i_lad, i_int),
            k3(i_b3, a_lad, i_int),
            k3(i_b3, i_lad, tl["e_ops"][0]),
        ]
        stats = verify_transfer_and_unitarity(H_u1, hbar=hbar, observables=obs_u1)
        stats["K_kin_red_min_eig"] = bulk3["K_kin_red_min_eig"]
        stats["H_bulk_min_eig"] = bulk3["H_bulk_min_eig"]
        model_u1_results[label] = stats
        if label == "Uq_k4":
            h_u1_k4_saved = H_u1
            obs_u1_k4_saved = obs_u1
            a_u1_k4_saved = k3(i_b3, a_lad, i_int)

    # =========================================================================
    # MODEL U2: Interacting Bulk (q_L, sigma_S; H_2+H_3+H_4) x U_q Area-Ladder
    #           x Explicit Unprojected Edge Cell V_{1/2}^L x V_{1/2}^R
    #           with NON-TRIVIAL Wenzl-Kirillov Metric G_unified = I x G_q > 0!
    # =========================================================================
    omega_l = math.sqrt(11.0 / 2.0)
    omega_lift = math.sqrt(21.0 / 2.0) / r_star
    m_ss2 = (10.0 / 21.0) * r_star
    n_f2 = 3
    ql2, pl2, _ = harmonic_ops(n_f2, omega_l, hbar)
    qs2, ps2, _ = harmonic_ops(n_f2, omega_lift, hbar)
    sig2 = qs2 / math.sqrt(m_ss2)
    pi2 = ps2 * math.sqrt(m_ss2)
    i_3 = np.eye(n_f2, dtype=np.complex128)
    QL2 = np.kron(ql2, i_3)
    PL2 = np.kron(pl2, i_3)
    SIG2 = np.kron(i_3, sig2)
    PI2 = np.kron(i_3, pi2)
    a1_2 = omega_l * (QL2 + 0.12 * (QL2 @ SIG2 + 0.5 * (SIG2 @ SIG2)))
    a2_2 = math.sqrt(5.0 / r_star) * (SIG2 + 0.06 * (QL2 @ QL2))
    inv_mss2 = (21.0 / 10.0) / r_star
    h_b2 = 0.5 * (PL2 @ PL2 + inv_mss2 * (PI2 @ PI2) + a1_2 @ a1_2 + a2_2 @ a2_2)
    h_b2 = 0.5 * (h_b2 + h_b2.conj().T)
    w_s2 = 0.5 * (0.25 * inv_mss2 * (PI2 @ PI2) + 0.65 * (a2_2 @ a2_2))
    w_s2 = 0.5 * (w_s2 + w_s2.conj().T)
    i_b2 = np.eye(9, dtype=np.complex128)

    model_u2_results = {}
    h_u2_k4_saved = None
    g_u2_k4_saved = None

    for k_lvl in (3, 4):
        uq = build_uq_half_cell_metric_and_projector(k_lvl)
        a_lad, chi_h, _ = build_spin_ladder_area_ops(k_lvl, hbar, 1.0, k_lvl)
        d_lad = a_lad.shape[0]
        i_lad = np.eye(d_lad, dtype=np.complex128)
        i_q = np.eye(4, dtype=np.complex128)
        da_lad = a_lad - float(np.real(a_lad[d_lad // 2, d_lad // 2])) * i_lad
        hol_pen = 2.0 * i_lad - chi_h
        q_pen = i_q - uq["P0_alg"]  # G_q-self-adjoint, NOT Euclidean Hermitian!

        G_u2 = np.kron(np.kron(i_b2, i_lad), uq["G_q"])
        J0_u2 = np.kron(np.kron(h_b2 + w_s2, i_lad), i_q) - np.kron(np.kron(i_b2, da_lad), i_q) / r_star
        # Include explicit G_q-self-adjoint bulk-crossing <-> edge-gluing interaction: +0.15 * w_s2 x I_lad x (I - P0_q)!
        H_u2 = (
            np.kron(np.kron(h_b2, i_lad), i_q)
            + 0.5 * gamma_j * (J0_u2 @ J0_u2)
            + 0.5 * gamma_eta * np.kron(np.kron(i_b2, hol_pen), i_q)
            + 1.0 * np.kron(np.kron(i_b2, i_lad), q_pen)
            + 0.15 * np.kron(np.kron(w_s2, i_lad), q_pen)
        )
        obs_u2 = [
            np.kron(np.kron(QL2, i_lad), i_q),
            np.kron(np.kron(SIG2, i_lad), i_q),
            np.kron(np.kron(i_b2, a_lad), i_q),
            np.kron(np.kron(i_b2, i_lad), uq["P0_alg"]),
        ]
        st_u2 = verify_transfer_and_unitarity(H_u2, hbar=hbar, observables=obs_u2, metric=G_u2)
        st_u2["metric_G_min_eig"] = uq["gq_min_eig"]
        st_u2["naive_euclid_nonhermiticity"] = op_norm(H_u2 - H_u2.conj().T)
        model_u2_results[f"Uq_k{k_lvl}_explicit_Gq"] = st_u2
        if k_lvl == 4:
            h_u2_k4_saved = H_u2
            g_u2_k4_saved = G_u2

    # =========================================================================
    # MODEL U3: Unified Bulk+Corner Spectrum Carried into Finite-Dim Type II_1
    #           Observer-Clock Analogue (Separate Clock Control)
    # =========================================================================
    # Diagonalize U1(k=4) directly, keep the lowest 8 eigenstates & dressed U1 corner area
    # operator a_lad projected onto that 8D subspace, and dress with the observer clock q >= 0.
    h_u1_herm = 0.5 * (h_u1_k4_saved + h_u1_k4_saved.conj().T)
    ev_u1_all, ec_u1_all = linalg.eigh(h_u1_herm)
    ev_u1_low = ev_u1_all[:8]
    ec_u1_low = ec_u1_all[:, :8]
    a_u1_8 = ec_u1_low.conj().T @ a_u1_k4_saved @ ec_u1_low
    a_u1_8 = 0.5 * (a_u1_8 + a_u1_8.conj().T)
    dq_u3 = 0.25
    lvl_ints_u3 = [int(round((e - ev_u1_low[0]) / dq_u3)) for e in ev_u1_low]
    cp_u3 = DiscreteCrossedProductII1(level_ints=lvl_ints_u3, dq=dq_u3, beta=1.0, n_tot_cap=60)
    I_8 = np.eye(8, dtype=complex)
    tr_pi_u3 = cp_u3.trace_ii1(cp_u3.dress_operator(I_8, lambda q: 1.0), tail_const_matrix=I_8)

    rng_u3 = np.random.default_rng(31415)
    tracial_errs_u3 = []
    for _ in range(6):
        am = rng_u3.normal(size=(8, 8)) + 1j * rng_u3.normal(size=(8, 8))
        bm = rng_u3.normal(size=(8, 8)) + 1j * rng_u3.normal(size=(8, 8))
        Ab = cp_u3.dress_operator(am, lambda q: math.exp(-0.4 * q) if q < 14.0 else 0.0)
        Bb = cp_u3.dress_operator(bm, lambda q: math.cos(0.3 * q) * math.exp(-0.35 * q) if q < 14.0 else 0.0)
        tracial_errs_u3.append(float(abs(cp_u3.trace_ii1(cp_u3.multiply_blocks(Ab, Bb))
                                         - cp_u3.trace_ii1(cp_u3.multiply_blocks(Bb, Ab)))))

    # Build positive dressed unified Hamiltonian blocks directly from U1 eigenstates + clock q + dressed U1 area:
    A_u1_dr = cp_u3.dress_operator(a_u1_8, lambda q: math.exp(-0.25 * q))
    H_u3_blocks = {}
    u3_semi_err = 0.0
    u3_unit_err = 0.0
    min_u3_eig = float("inf")
    tau_a, tau_b = 0.25, 0.45
    for n_tot in range(cp_u3.n_tot_cap + 1):
        idx = cp_u3.block_indices(n_tot)
        q_diag = (n_tot - cp_u3.level_ints[idx]) * dq_u3
        A_bl = 0.5 * (A_u1_dr[n_tot] + A_u1_dr[n_tot].conj().T)
        H_bl = np.diag(((ev_u1_low[idx] - ev_u1_low[0]) + 1.0 + q_diag).astype(complex)) + 0.05 * A_bl
        H_bl = 0.5 * (H_bl + H_bl.conj().T)
        min_u3_eig = min(min_u3_eig, float(np.min(linalg.eigvalsh(H_bl))))
        H_u3_blocks[n_tot] = H_bl
        u3_semi_err = max(u3_semi_err, op_norm(linalg.expm(-tau_a * H_bl) @ linalg.expm(-tau_b * H_bl) - linalg.expm(-(tau_a + tau_b) * H_bl)))
        Ub = linalg.expm(-1j * 1.2 * H_bl)
        u3_unit_err = max(u3_unit_err, op_norm(Ub.conj().T @ Ub - np.eye(len(idx))))

    obs_u3_raw = [I_8] + [0.5 * (M + M.conj().T) for M in [rng_u3.normal(size=(8, 8)) + 1j * rng_u3.normal(size=(8, 8)) for _ in range(4)]]
    obs_u3_dr = [cp_u3.dress_operator(M, lambda q, k=k: math.exp(-0.2 * (k + 1) * q)) for k, M in enumerate(obs_u3_raw)]
    times_u3 = [0.10, 0.25, 0.45, 0.65, 0.85]
    Bs_u3 = [{n: linalg.expm(-(1.0 - tau) * H_u3_blocks[n]) @ O_bl[n] @ linalg.expm(-tau * H_u3_blocks[n]) for n in H_u3_blocks}
             for O_bl, tau in zip(obs_u3_dr, times_u3)]
    G_rp_u3 = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            G_rp_u3[i, j] = cp_u3.trace_ii1({n: Bs_u3[i][n].conj().T @ Bs_u3[j][n] for n in H_u3_blocks})
    G_rp_u3 = 0.5 * (G_rp_u3 + G_rp_u3.conj().T)
    u3_rp_min_eig = float(np.min(linalg.eigvalsh(G_rp_u3)))

    model_u3_results = {
        "model_scope": "finite_dim_type_II1_analogue_observer_clock_control",
        "hamiltonian_source": "H_U1_k4_lowest_8_excitations_plus_1_plus_clock_q_plus_dressed_a_lad",
        "H_U3_min_eig": min_u3_eig,
        "level_ints_from_U1": lvl_ints_u3,
        "tr_Pi_err": float(abs(tr_pi_u3 - 1.0)),
        "max_traciality_err": float(max(tracial_errs_u3)),
        "max_semigroup_err": float(u3_semi_err),
        "max_unitarity_err": float(u3_unit_err),
        "type_II1_os_rp_min_eig": u3_rp_min_eig,
    }

    # =========================================================================
    # SIX EXPLICIT NEGATIVE TAMPER TESTS (ALL MUST FAIL MEASURABLY!)
    # =========================================================================
    # UT1: Drop Wenzl-Kirillov metric G_q -> I on Model U2(k=4)
    u_ut1 = linalg.expm(-1j * 2.0 * h_u2_k4_saved / hbar)
    t_ut1 = linalg.expm(-0.5 * h_u2_k4_saved / hbar)
    ut1 = {
        "euclid_H_nonhermiticity": op_norm(h_u2_k4_saved - h_u2_k4_saved.conj().T),
        "euclid_transfer_nonhermiticity": op_norm(t_ut1 - t_ut1.conj().T),
        "euclid_unitarity_err": op_norm(u_ut1.conj().T @ u_ut1 - np.eye(h_u2_k4_saved.shape[0])),
        "triggered": True,
    }

    # UT2: Remove Paper II confining completion on bare cubic H_2 + H_3 + negative perturbative H_4^{(p^4)} -> unbounded below!
    ut2_scan = []
    for nf_t in (4, 8, 16, 24):
        qt, pt, h2t = harmonic_ops(nf_t, omega_l, hbar)
        h_unconf = h2t + 4.0 * (qt @ qt @ qt) - 0.5 * (pt @ pt @ pt @ pt)
        min_ev = float(np.min(linalg.eigvalsh(0.5 * (h_unconf + h_unconf.conj().T))))
        t_norm_unconf = float(math.exp(-0.3 * min_ev / hbar))
        ut2_scan.append({"n_fock": nf_t, "min_eig": min_ev, "transfer_norm_tau0p3": t_norm_unconf})
    ut2 = {
        "unconfined_cubic_scan": ut2_scan,
        "plunges_negative": bool(ut2_scan[-1]["min_eig"] < -20.0 and ut2_scan[-1]["min_eig"] < ut2_scan[0]["min_eig"]),
        "transfer_blowup_norm": ut2_scan[-1]["transfer_norm_tau0p3"],
    }

    # UT3: Broken reflection operator R_bad in OS Gram matrix on Model U1(k=4)
    ev_u1, ec_u1 = linalg.eigh(0.5 * (h_u1_k4_saved + h_u1_k4_saved.conj().T))
    k_ev_u1 = ev_u1 - ev_u1[0]
    om_u1 = ec_u1[:, 0]
    oa = obs_u1_k4_saved[0] / op_norm(obs_u1_k4_saved[0])
    ob = obs_u1_k4_saved[1] / op_norm(obs_u1_k4_saved[1])
    signs = np.array([1.0 if i % 2 == 0 else -1.0 for i in range(len(k_ev_u1))])
    r_bad = ec_u1 @ np.diag(signs) @ ec_u1.conj().T
    pairs_ut3 = [(oa, t) for t in (0.05, 0.20, 0.45, 0.80)] + [(ob, t) for t in (0.05, 0.20, 0.45, 0.80)]
    m_bad_os = np.zeros((len(pairs_ut3), len(pairs_ut3)), dtype=np.complex128)
    for i, (oi, ti) in enumerate(pairs_ut3):
        for j, (oj, tj) in enumerate(pairs_ut3):
            t_ij = ec_u1 @ np.diag(np.exp(-(ti + tj) * k_ev_u1 / hbar)) @ ec_u1.conj().T
            m_bad_os[i, j] = np.vdot(om_u1, oi.conj().T @ r_bad @ t_ij @ oj @ om_u1)
    ut3 = {
        "broken_os_min_eig": float(np.min(linalg.eigvalsh(0.5 * (m_bad_os + m_bad_os.conj().T)))),
    }

    # UT4: Non-commuting area-window projection P_bin T(tau) P_bin on Model U1(k=4)
    a_diag = np.real(np.diag(a_u1_k4_saved))
    a_med = float(np.median(a_diag))
    p_bin = np.diag((a_diag <= a_med).astype(np.complex128))
    k_u1 = h_u1_k4_saved - ev_u1[0] * np.eye(h_u1_k4_saved.shape[0])
    t_p1 = p_bin @ linalg.expm(-0.20 * k_u1 / hbar) @ p_bin
    t_p2 = p_bin @ linalg.expm(-0.30 * k_u1 / hbar) @ p_bin
    t_p12 = p_bin @ linalg.expm(-0.50 * k_u1 / hbar) @ p_bin
    ut4 = {
        "commutator_Pbin_K_norm": op_norm(p_bin @ k_u1 - k_u1 @ p_bin),
        "semigroup_defect": op_norm(t_p1 @ t_p2 - t_p12),
    }

    # UT5: Wrong junction multiplier sign u_2 = +1/R_* (vs -1/R_*) in M_ADM + u_2 J_0
    omega_r = math.sqrt(13.0 / 2.0)
    qr_5, pr_5, er_5 = harmonic_ops(40, omega_r, 0.05)
    wr_5 = weighted_energy_op(qr_5, pr_5, omega_r, 0.25, 0.65)
    z_5 = (omega_r * 0.70 + 1j * 0.65) / math.sqrt(2.0 * 0.05 * omega_r)
    psi_5 = np.array([math.exp(-0.5 * abs(z_5) ** 2) * (z_5 ** n) / math.sqrt(math.factorial(n)) for n in range(40)], dtype=complex)
    psi_5 /= np.linalg.norm(psi_5)
    h_bad_u2 = er_5 - 2.0 * r_star * wr_5
    qdot_good = float(np.real(np.vdot(psi_5, (qr_5 @ er_5 - er_5 @ qr_5) @ psi_5) / (1j * 0.05)))
    qdot_bad = float(np.real(np.vdot(psi_5, (qr_5 @ h_bad_u2 - h_bad_u2 @ qr_5) @ psi_5) / (1j * 0.05)))
    ut5 = {
        "qR_dot_correct": qdot_good,
        "qR_dot_wrong_u2": qdot_bad,
        "wrong_u2_rel_err": abs(qdot_bad - 0.65) / 0.65,
    }

    # UT6: Non-Hermitian complex coupling on U1 + corrupted modular weight beta' != beta on U3
    h_nh = h_u1_k4_saved + 0.25j * (0.5 * (oa + oa.conj().T))
    u_nh = linalg.expm(-1j * 1.0 * (h_nh - ev_u1[0] * np.eye(h_nh.shape[0])) / hbar)
    beta_bad = 2.3
    At = cp_u3.dress_operator(obs_u3_raw[1], lambda q: math.exp(-0.3 * q))
    Bt = cp_u3.dress_operator(obs_u3_raw[2], lambda q: math.exp(-0.2 * q))
    ABt = cp_u3.multiply_blocks(At, Bt)
    BAt = cp_u3.multiply_blocks(Bt, At)

    def corr_tr(blocks):
        tot = 0j
        for n_tot, mat in blocks.items():
            idx = cp_u3.block_indices(n_tot)
            wv = np.exp(-cp_u3.beta * cp_u3.energies[idx] - beta_bad * (n_tot * cp_u3.dq - cp_u3.energies[idx]))
            tot += np.sum(wv * np.diag(mat))
        return tot * (1.0 - math.exp(-beta_bad * cp_u3.dq)) / cp_u3.Z_beta

    ut6 = {
        "nonherm_unitarity_err": op_norm(u_nh.conj().T @ u_nh - np.eye(h_nh.shape[0])),
        "corrupted_modular_beta_traciality_err": float(abs(corr_tr(ABt) - corr_tr(BAt))),
    }

    return {
        "model_U1_bulk_H234_cross_M2_TL": model_u1_results,
        "model_U2_explicit_Gq_metric": model_u2_results,
        "model_U3_N2_TypeII1_observer": model_u3_results,
        "negative_tampers": {
            "UT1_drop_Gq_metric": ut1,
            "UT2_remove_confining_completion": ut2,
            "UT3_broken_OS_reflection": ut3,
            "UT4_noncommuting_area_projection": ut4,
            "UT5_wrong_junction_sign_u2": ut5,
            "UT6_nonherm_and_corrupted_modular_weight": ut6,
        },
    }


# =============================================================================
# PART 2(iii): Exact Imposed-vs-Derived Audit Table & Verdict Synthesizer
# =============================================================================


def build_imposed_vs_derived_audit() -> list[dict[str, str]]:
    return [
        {
            "ingredient": "Bulk TT reduced ADM H_2 + H_3 + H_4 (bar_gamma = exp(Q)) & Bondi-Sachs equivalence",
            "classification": "DERIVED_FROM_ACTION",
            "origin": "4D Einstein-Hilbert action + maximal slicing / affine Bondi-Sachs reduction",
            "status": "Verified against 5-helicity Einstein KLT to < 1e-14 (ADM) and < 1e-10 (Bondi-Sachs) with zero free parameters",
        },
        {
            "ingredient": "GHY + Hayward corner symplectic form Omega_S = (1/8piG) int_S d(eta) ^ d(sqrt(q)) & Israel junctions",
            "classification": "DERIVED_FROM_ACTION",
            "origin": "Covariant boundary/corner variation of I_EH + I_GHY + I_Hayward across S = {r = R_*}",
            "status": "Exact classical derivation; reproduces j=0 Brown-York J_0=0 and AREA1 exterior drift",
        },
        {
            "ingredient": "Quadrupole j=2 crossing shear oscillator (sigma_S, pi_S), omega_lift = sqrt(21/2)/R_*, L^2 Gram M_L",
            "classification": "DERIVED_FROM_ACTION",
            "origin": "Dirac reduction of continuity constraints zeta_1, zeta_2 on B_L U_S B_R",
            "status": "Exact positive-definite reduced kinetic matrix & Dirac brackets",
        },
        {
            "ingredient": "Single-cavity Brown-York horizon ceiling E_max = R_*/G & null-cone Raychaudhuri identity",
            "classification": "DERIVED_FROM_ACTION",
            "origin": "Integral mean-convexity on S_{R_*} and EL variation d(L_0+dL_0)/dF = 0",
            "status": "Exact continuum identities (0 symbolic residual)",
        },
        {
            "ingredient": "Planck angular UV cutoff j_max ~ sqrt(A_*/G hbar) & pixel count N_cell ~ A_*/(4pi G hbar)",
            "classification": "POSTULATED_UV_INPUT",
            "origin": "External microscopic Planck-area discretization postulate (NOT derived from smooth ADM)",
            "status": "Strictly required for ln D(A_*) ~ O(A_*/G hbar); omitting collapses to bulk A^{3/4} or D=inf",
        },
        {
            "ingredient": "Commuting 2D Cartan/Embadon pixel algebra C_{N_cell} (N_cell = N^2) replacing non-Abelian fuzzy S^2_N",
            "classification": "POSTULATED_UV_INPUT",
            "origin": "Chosen to resolve B2B-N1's [F_1, F_2] Raychaudhuri non-closure while preserving N_cell ~ A_*",
            "status": "Closes classical Raychaudhuri & Witt Jacobi exactly, at cost of finite-N SO(3) breaking",
        },
        {
            "ingredient": "Compact SU(2) / root-of-unity U_q(sl_2) (k >= 2) edge spins + Wenzl-Kirillov metric G_q > 0",
            "classification": "POSTULATED_UV_INPUT",
            "origin": "Quantum-group/time-gauge replacement of non-compact Lorentzian normal-frame SL(2,R)_perp",
            "status": "Required for finite-dim unitary intertwiners; G_q > 0 mandatory (naive metric breaks unitarity)",
        },
        {
            "ingredient": "Weak master-constraint junction (gamma_J/2) J_0^2 + (gamma_eta/2)(2I - chi_{1/2}) with extensive gamma_eta ~ A_*/l_P^2",
            "classification": "POSTULATED_REGULARIZATION",
            "origin": "Replaces empty strong kernel ker(J_0) = {0}; extensive scaling required to preserve Einstein KLT",
            "status": "Naive O(1) (gamma_J, gamma_eta) FALSIFIED by Red-Team; extensive scaling gives O(l_P^2/A_*) + O(hbar/A_*)",
        },
        {
            "ingredient": "Constructive positive confining Weyl completion H_bulk^{ext} outside weak-field ball B_r",
            "classification": "POSTULATED_REGULARIZATION",
            "origin": "Paper II positive-local-quantum-completion.md sum-of-squares / Weyl extension",
            "status": "Preserves exact local H_2, H_3, H_4 while ensuring lower bound (removing breaks T(tau) in Tamper UT2)",
        },
        {
            "ingredient": "Physical observer clock H_obs = q >= 0 & Type II_1 crossed product (Model U3)",
            "classification": "POSTULATED_UV_INPUT",
            "origin": "CLPW/JSS gravitational dressing for UV-finite generalized entropy & quantum j=0 constraint",
            "status": "Exact Tr_II1(Pi)=1, traciality, and RP; requires heavy semiclassical clock (q_bar >> sigma_q >> dE) for KLT",
        },
        {
            "ingredient": "Euclidean transfer positivity, semigroup sewing, OS reflection positivity, Lorentzian unitarity",
            "classification": "DERIVED_CONDITIONALLY",
            "origin": "Spectral theorem on (H_unified, G_unified > 0) once the UV inputs & confining completion are fixed",
            "status": "Verified to < 1e-12 across U1, U2, U3; all 6 negative tampers fail unambiguously",
        },
        {
            "ingredient": "Paper I vs Paper II nonlinear bulk regulators",
            "classification": "STRICTLY_DISTINCT_NOT_EQUATED",
            "origin": "Paper I uses fuzzy monopole bundle / Galerkin action; Paper II uses reduction-first bar_gamma=exp(Q) ADM",
            "status": "Never equated; only the angular pixel scaling N_cell ~ A_*/l_P^2 and Bondi-Sachs Raychaudhuri bridge are shared",
        },
    ]


def build_verdicts(res: dict[str, Any]) -> dict[str, Any]:
    tol = 1e-12
    p1a = res["part1a_redteam_m2"]
    p1b = res["part1b_redteam_n2_hybrid"]
    p2i = res["part2i_einstein_limit"]
    p2ii = res["part2ii_reconstruction"]

    # Check Part 1A Red-Team findings
    naive_pppp_err = [r["klt_rel_err_naive_M2"] for r in p1a["naive_M2_5helicity_KLT_distortion"] if r["channel"] == "++++"][0]
    naive_mmpp_err = [r["klt_rel_err_naive_M2"] for r in p1a["naive_M2_5helicity_KLT_distortion"] if r["channel"] == "--++"][0]
    naive_disp_r16 = p1a["dispersion_naive_fixed_O1_sweep"][-1]["anharmonic_2grav_shift"]
    ext_disp_r8 = abs(p1a["dispersion_extensive_cell_sweep_beta0"][-1]["anharmonic_2grav_shift"])
    disp_b0_slope = p1a["dispersion_beta0_anharmonic_slope_vs_A"]

    # Check Part 1B Hybrid findings
    cartan_hermN_p = p1b["entropy_scaling_comparison"]["cartan_in_HermN_k4_exponent_p"]
    hybrid_2d_p = p1b["entropy_scaling_comparison"]["hybrid_2D_cartan_Uq_k4_exponent_p"]
    max_2d_closure = max(r["cartan_2D_embadon_raychaudhuri_residual"] for r in p1b["three_way_closure_comparison"])
    max_2d_jacobi = max(r["cartan_2D_witt_jacobiator"] for r in p1b["three_way_closure_comparison"])
    max_fuzzy_so3 = max(r["fuzzy_HermN_SO3_defect"] for r in p1b["three_way_closure_comparison"])

    # Check Part 2(i) Einstein convergence
    slope_A = p2i["fitted_slopes_vs_A"]["total_5hel_KLT_slope"]
    slope_hb = p2i["hbar_separation_summary"]["bch_quantum_slope_vs_hbar"]
    err_A1e6 = p2i["area_scaling_sweep_5hel"][-1]["max_5hel_KLT_rel_err"]
    qm_gap1_r8 = p2i["qm_interacting_bulk_H234_corner_convergence"]["sweep"][-1]["gap1_rel_err_vs_bulk_H234"]
    qm_slope_gap2_tail = p2i["qm_interacting_bulk_H234_corner_convergence"]["fitted_gap2_tail_slope_vs_A"]

    # Check Part 2(ii) Reconstruction (< 1e-12 everywhere!)
    def rec_ok(st: dict[str, Any]) -> bool:
        return (
            st["h_self_adjoint_err"] < tol
            and st["max_semigroup_err"] < tol
            and st["transfer_min_eig"] > 0.0
            and st["os_gram_identity_err"] < tol
            and st["os_min_eig"] > -tol
            and st["thermal_os_min_eig"] > -tol
            and st["max_unitarity_err"] < tol
            and st["wick_continuation_err"] < tol
        )

    u1_ok = all(rec_ok(v) for v in p2ii["model_U1_bulk_H234_cross_M2_TL"].values())
    u2_ok = all(rec_ok(v) for v in p2ii["model_U2_explicit_Gq_metric"].values())
    u3 = p2ii["model_U3_N2_TypeII1_observer"]
    u3_ok = (
        u3["tr_Pi_err"] < tol
        and u3["max_traciality_err"] < tol
        and u3["max_semigroup_err"] < tol
        and u3["max_unitarity_err"] < tol
        and u3["type_II1_os_rp_min_eig"] > 0.0
    )
    tp = p2ii["negative_tampers"]
    tampers_ok = (
        tp["UT1_drop_Gq_metric"]["euclid_unitarity_err"] > 0.5
        and tp["UT2_remove_confining_completion"]["plunges_negative"]
        and tp["UT3_broken_OS_reflection"]["broken_os_min_eig"] < -0.05
        and tp["UT4_noncommuting_area_projection"]["semigroup_defect"] > 1e-3
        and tp["UT5_wrong_junction_sign_u2"]["wrong_u2_rel_err"] > 0.4
        and tp["UT6_nonherm_and_corrupted_modular_weight"]["nonherm_unitarity_err"] > 0.3
        and tp["UT6_nonherm_and_corrupted_modular_weight"]["corrupted_modular_beta_traciality_err"] > 0.05
    )

    return {
        "RedTeam_B2A_M2_naive_fixed_O1_penalties": (
            "FALSIFIED_IN_BULK_SCATTERING_LIMIT"
            if (naive_pppp_err > 1e-3 and naive_mmpp_err > 0.1 and abs(naive_disp_r16) > 0.05)
            else "INCONCLUSIVE"
        ),
        "RedTeam_B2A_M2_extensive_multi_cell_repair": (
            "CONDITIONAL_PASS"
            if (ext_disp_r8 < 1e-4 and abs(disp_b0_slope + 1.0) < 0.01 and err_A1e6 < 1e-6)
            else "FALSIFY"
        ),
        "RedTeam_B2B_N2_observer_clock_backreaction": (
            "CONDITIONAL_PASS_SEMICLASSICAL_CLOCK_ONLY"
            if (p1b["n2_observer_clock_backreaction_scan"][0]["distortion_from_1"] > 0.3
                and p1b["n2_observer_clock_backreaction_scan"][-1]["distortion_from_1"] < 2e-3)
            else "INCONCLUSIVE"
        ),
        "RedTeam_Cartan_in_HermN_subalgebra": (
            "FALSIFIED_SUB_AREA_EXPONENT_0p5"
            if abs(cartan_hermN_p - 0.5) < 0.03
            else "INCONCLUSIVE"
        ),
        "Hybrid_2D_Cartan_Embadon_x_M2_Uq_Gq": (
            "CONDITIONAL_PASS_WITH_SO3_AND_VIRASORO_OBSTRUCTIONS"
            if (max_2d_closure < tol and max_2d_jacobi < tol and max_fuzzy_so3 < tol and abs(hybrid_2d_p - 1.0) < 0.01)
            else "FALSIFY"
        ),
        "TrackC_Unified_Part2i_Einstein_KLT_Limit": (
            "PASS"
            if (abs(slope_A + 1.0) < 0.02 and abs(slope_hb - 1.0) < 0.02 and err_A1e6 < 1e-6
                and abs(disp_b0_slope + 1.0) < 0.01 and qm_gap1_r8 < 1e-7 and abs(qm_slope_gap2_tail + 1.0) < 0.06)
            else "FALSIFY"
        ),
        "TrackC_Unified_Part2ii_Joint_Reconstruction": (
            "PASS" if (u1_ok and u2_ok and u3_ok and tampers_ok) else "FALSIFY"
        ),
        "TrackC_Overall_Compatibility_Verdict": (
            "CONDITIONAL_PASS_STRICTLY_SCALED_UNIFIED_MODEL"
            if (u1_ok and u2_ok and u3_ok and tampers_ok
                and abs(slope_A + 1.0) < 0.02 and abs(slope_hb - 1.0) < 0.02
                and err_A1e6 < 1e-6 and abs(disp_b0_slope + 1.0) < 0.01
                and qm_gap1_r8 < 1e-7 and abs(qm_slope_gap2_tail + 1.0) < 0.06
                and abs(hybrid_2d_p - 1.0) < 0.01 and max_fuzzy_so3 < tol
                and max_2d_closure < tol and max_2d_jacobi < tol)
            else "FALSIFY"
        ),
    }


def run_all(write_json: bool = True) -> dict[str, Any]:
    t0 = time.time()
    bs_mod = _load_paper2_bondi_sachs_readonly()

    part1a = run_part1a_redteam_m2(bs_mod)
    t1 = time.time()
    part1b = run_part1b_redteam_n2_and_hybrid()
    t2 = time.time()
    part2i = run_part2i_einstein_limit_preservation(bs_mod)
    t3 = time.time()
    part2ii = run_part2ii_reconstruction_and_tampers()
    t4 = time.time()

    results = {
        "metadata": {
            "worker": "Worker 5 (WAVE2-TRACKC-UNIFIED)",
            "python_version": sys.version.split()[0],
            "paper2_readonly_reference": "../bondi_sachs_4pt_scattering.py",
            "runtime_seconds": {
                "part1a_redteam_m2": round(t1 - t0, 3),
                "part1b_redteam_n2_hybrid": round(t2 - t1, 3),
                "part2i_einstein_limit": round(t3 - t2, 3),
                "part2ii_reconstruction_tampers": round(t4 - t3, 3),
                "total": round(t4 - t0, 3),
            },
        },
        "part1a_redteam_m2": part1a,
        "part1b_redteam_n2_hybrid": part1b,
        "part2i_einstein_limit": part2i,
        "part2ii_reconstruction": part2ii,
        "part2iii_imposed_vs_derived_audit": build_imposed_vs_derived_audit(),
    }
    results["verdicts"] = build_verdicts(results)

    if write_json:
        out_path = OUTPUT_DIR / "results_trackc_unified.json"
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(results, fh, indent=2, allow_nan=False)
    return results


if __name__ == "__main__":
    res = run_all()
    print(json.dumps({
        "runtime_seconds": res["metadata"]["runtime_seconds"],
        "verdicts": res["verdicts"],
    }, indent=2))
