"""Phase 6C: Finite-N Gauged Matrix Black Holes (N=2..12 Static-Gauge HMC + Polyakov Metropolis),
1/N^2 Quantum-Gravity Loop Expansion vs Planar KMS Bootstrap & Exact SU(2) ED,
Hawking-Page / Gross-Witten-Wadia Eigenvalue Transition, and Massless BFSS Runaway vs Metastability.

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase6c_finiteN_hmc_results.json
"""

from __future__ import annotations

import argparse
import cmath
import concurrent.futures
import json
import math
import os
import time
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from phase2a_kholo_deepdive import ARTIFACTS_DIR, log_decision

OUT_JSON = ARTIFACTS_DIR / "phase6c_finiteN_hmc_results.json"
PHASE4C_JSON = ARTIFACTS_DIR / "phase4c_thermal_results.json"
PHASE5C_JSON = ARTIFACTS_DIR / "phase5c_3mat_su2_results.json"


# ---------------------------------------------------------------------------
# 1. Exact Traceless SU(N) Matrix Algebra & Single-Link Holonomy HMC + Polyakov Engine
# ---------------------------------------------------------------------------

def proj_traceless_hermitian(M: np.ndarray) -> np.ndarray:
    """Project (..., N, N) array onto traceless Hermitian su(N) Lie algebra."""
    H = 0.5 * (M + np.swapaxes(M.conj(), -1, -2))
    N = H.shape[-1]
    tr = np.trace(H, axis1=-2, axis2=-1) / float(N)
    eye = np.eye(N, dtype=H.dtype)
    return H - tr[..., None, None] * eye


def sample_suN_momentum(rng: np.random.Generator, shape_dL: Tuple[int, int], N: int) -> np.ndarray:
    """Sample Gaussian momenta P normalized to K(P) = 0.5 * sum Tr(P^2) for traceless Hermitian P."""
    # Decompose Hermitian M = (A + A^dag)/sqrt(2) where real/imag parts have variance 1 on off-diag/diag:
    # Actually simplest exact Gaussian over Hermitian matrices:
    # Real N(0, 1) * I_diag (var=1) + off-diag (re, im) ~ N(0, 1/sqrt(2)) => E[Tr(P^2)] = N^2 (before trace projection), N^2-1 after projection!
    d, L = shape_dL
    Ar = rng.normal(scale=1.0 / math.sqrt(2.0), size=(d, L, N, N))
    Ai = rng.normal(scale=1.0 / math.sqrt(2.0), size=(d, L, N, N))
    M = Ar + 1j * Ai
    # H = 0.5*(M + M^dag) -> Wait: for diagonal entries H_{ii} = Re(M_{ii}) has var 1/2 instead of 1! Fix scale sqrt(2) on raw M:
    H = (M + np.swapaxes(M.conj(), -1, -2)) * (1.0 / math.sqrt(2.0))
    # Verify: for i=j, H_ii = sqrt(2)*Re(M_ii) has var 2 * (1/2) = 1. For i<j, Re(H_ij) has 2*(1/2)*1/2 = 1/2, |H_ij|^2 has 2*(1/2)=1!
    return proj_traceless_hermitian(H)


def action_and_grad(
    X: np.ndarray,
    alpha: np.ndarray,
    m: float,
    g: float,
    a_lat: float,
) -> Tuple[float, float, float, float, np.ndarray]:
    """Compute (S_tot_X, S_kin, S_mass, S_quart, grad_X) in exact single-link boundary holonomy gauge.

    Link t = L - 1 -> 0 carries exact SU(N) holonomy U = diag(exp(i alpha_a)); all other links t = 0..L-2 carry I.
    Changing variables Xtilde(t) = D^{-t} X(t) D^t gives identical Z and leaves alpha_a in (-pi, pi] strictly periodic on S^1.
    """
    d, L, N, _ = X.shape
    phase = np.exp(1j * (alpha[:, None] - alpha[None, :]))  # U_j U_k^*
    phase_c = phase.conj()

    # Forward diffs X(t+1)^U - X(t):
    X_fwd = np.roll(X, -1, axis=1).copy()
    X_fwd[:, L - 1] = phase[None, :, :] * X[:, 0]  # U X[0] U^dag

    diff = X_fwd - X
    S_kin = (0.5 / a_lat) * float(np.sum(np.real(diff * diff.conj())))

    # Gradient of S_kin wrt X[t]: (2 X[t] - X_fwd[t] - X_bwd[t]) / a_lat
    X_bwd = np.roll(X, +1, axis=1).copy()
    X_bwd[:, 0] = phase_c[None, :, :] * X[:, L - 1]  # U^dag X[L-1] U
    grad = (2.0 * X - X_fwd - X_bwd) / a_lat

    X2_sum_mat = np.einsum("iljk,ilkj->il", X, X)  # shape (d, L) -> Tr(X_I(t)^2)
    tr_X2_tot = float(np.sum(np.real(X2_sum_mat)))
    S_mass = 0.5 * a_lat * (m * m) * tr_X2_tot
    if m != 0.0:
        grad = grad + (a_lat * (m * m)) * X

    S_quart = 0.0
    if g != 0.0:
        # Xsq[I, t] = X_I(t)^2
        Xsq = X @ X  # shape (d, L, N, N)
        Xsq_tot = np.sum(Xsq, axis=0)  # sum_J X_J^2
        # Quartic potential S_quart = -(a g^2 / (4N)) sum_{I<J} Tr([X_I, X_J]^2) = (a g^2 / (4N)) sum_{I != J} Tr(X_I^2 X_J^2 - X_I X_J X_I X_J)
        c_q = a_lat * (g * g) / (4.0 * float(N))
        c_g = a_lat * (g * g) / (2.0 * float(N))
        q_acc = 0.0
        for I in range(d):
            XI = X[I]
            other_Xsq = Xsq_tot - Xsq[I]
            # sum_{J != I} Tr(X_I^2 X_J^2 - X_I X_J X_I X_J)
            q_acc += float(np.sum(np.real(Xsq[I] * np.swapaxes(other_Xsq, -1, -2))))  # Tr(A B) = sum_{jk} A_{jk} B_{kj}
            # Careful with Tr(XI XJ XI XJ):
            sum_XJ_XI_XJ = np.zeros_like(XI)
            for J in range(d):
                if J == I:
                    continue
                XJ = X[J]
                prod = XJ @ XI @ XJ
                q_acc -= float(np.sum(np.real(XI * np.swapaxes(prod, -1, -2))))
                sum_XJ_XI_XJ += prod
            grad[I] += c_g * (XI @ other_Xsq + other_Xsq @ XI - 2.0 * sum_XJ_XI_XJ)
        # Note q_acc double counts pairs (I<J) and (J<I), so multiply by 0.5?
        # Check! Earlier we proved: -sum_{I<J} Tr([X_I, X_J]^2) = sum_{I<J} 2 Tr(X_I^2 X_J^2 - X_I X_J X_I X_J) = sum_{I!=J} Tr(X_I^2 X_J^2 - X_I X_J X_I X_J)!
        # NO 0.5 factor! S_quart = (a g^2 / (4N)) * sum_{I!=J} Tr(X_I^2 X_J^2 - X_I X_J X_I X_J)!
        S_quart = c_q * q_acc

    grad = proj_traceless_hermitian(grad)
    return S_kin + S_mass + S_quart, S_kin, S_mass, S_quart, grad


def _vandermonde_term(alpha: np.ndarray) -> float:
    """Compute -sum_{a<b} ln sin^2((alpha_a - alpha_b)/2)."""
    diff = alpha[:, None] - alpha[None, :]
    iu = np.triu_indices(len(alpha), k=1)
    s2 = np.sin(0.5 * diff[iu]) ** 2
    if np.any(s2 <= 1e-24):
        return 1e30
    return float(-np.sum(np.log(s2)))


def _full_alpha_action(alpha: np.ndarray, C: np.ndarray) -> float:
    N = len(alpha)
    diff = alpha[:, None] - alpha[None, :]
    iu = np.triu_indices(N, k=1)
    s2 = np.sin(0.5 * diff[iu]) ** 2
    if np.any(s2 <= 1e-20):
        return 1e30
    s_vm = float(-np.sum(np.log(s2)))
    s_kin_p = -float(np.sum(np.real(np.exp(1j * diff) * C)))
    return s_vm + s_kin_p


def _polyakov_pair_delta_S(
    alpha: np.ndarray,
    e: np.ndarray,
    C: np.ndarray,
    a: int,
    b: int,
    al_a_new: float,
    al_b_new: float,
) -> Optional[float]:
    """Exact O(N) pair Metropolis action delta (returns None on eigenvalue collision)."""
    s2_ab_new = math.sin(0.5 * (al_a_new - al_b_new)) ** 2
    s2_a_new = np.sin(0.5 * (al_a_new - alpha)) ** 2
    s2_b_new = np.sin(0.5 * (al_b_new - alpha)) ** 2
    s2_a_new[a] = 1.0
    s2_a_new[b] = 1.0
    s2_b_new[a] = 1.0
    s2_b_new[b] = 1.0
    if s2_ab_new <= 1e-20 or np.any(s2_a_new <= 1e-20) or np.any(s2_b_new <= 1e-20):
        return None

    s2_ab_old = math.sin(0.5 * (alpha[a] - alpha[b])) ** 2
    s2_a_old = np.sin(0.5 * (alpha[a] - alpha)) ** 2
    s2_b_old = np.sin(0.5 * (alpha[b] - alpha)) ** 2
    s2_a_old[a] = 1.0
    s2_a_old[b] = 1.0
    s2_b_old[a] = 1.0
    s2_b_old[b] = 1.0

    dS_vm = float(
        np.sum(np.log(s2_a_old) - np.log(s2_a_new))
        + np.sum(np.log(s2_b_old) - np.log(s2_b_new))
        + math.log(s2_ab_old) - math.log(s2_ab_new)
    )

    ea_new = cmath.exp(1j * al_a_new)
    eb_new = cmath.exp(1j * al_b_new)
    da = ea_new - e[a]
    db = eb_new - e[b]
    e_conj = e.conj()
    sum_a = np.sum(e_conj * C[a]) - e_conj[a] * C[a, a] - e_conj[b] * C[a, b]
    sum_b = np.sum(e_conj * C[b]) - e_conj[a] * C[b, a] - e_conj[b] * C[b, b]
    dS_kin = -2.0 * float(
        (da * sum_a).real
        + (db * sum_b).real
        + ((ea_new * eb_new.conjugate() - e[a] * e_conj[b]) * C[a, b]).real
    )
    return dS_vm + dS_kin


def polyakov_metropolis_sweeps(
    alpha: np.ndarray,
    X: np.ndarray,
    a_lat: float,
    rng: np.random.Generator,
    n_sweeps: int = 6,
    step_a: float = 0.25,
) -> Tuple[np.ndarray, float]:
    """Exact O(N) SU(N) pair Metropolis updates on static Polyakov angles alpha_a (sum alpha_a = 0 mod 2pi)."""
    N = len(alpha)
    L = X.shape[1]
    C = (1.0 / a_lat) * np.einsum("ijk,ikj->jk", X[:, 0], X[:, L - 1])
    C = 0.5 * (C + C.conj().T)
    e = np.exp(1j * alpha)

    n_acc, n_prop = 0, 0
    twopi = 2.0 * math.pi
    for _ in range(n_sweeps):
        for a in range(N):
            b = int(rng.integers(0, N - 1))
            if b >= a:
                b += 1
            delta = float(rng.uniform(-step_a, step_a))
            al_a_new = ((alpha[a] + delta + math.pi) % twopi) - math.pi
            al_b_new = ((alpha[b] - delta + math.pi) % twopi) - math.pi
            n_prop += 1
            dS = _polyakov_pair_delta_S(alpha, e, C, a, b, al_a_new, al_b_new)
            if dS is None:
                continue
            if dS <= 0.0 or rng.random() < math.exp(-min(dS, 700.0)):
                alpha[a] = al_a_new
                alpha[b] = al_b_new
                e[a] = cmath.exp(1j * al_a_new)
                e[b] = cmath.exp(1j * al_b_new)
                n_acc += 1
    return alpha, float(n_acc / max(1, n_prop))


def _distributed_twist_pair_delta_S(
    alpha: np.ndarray,
    C_all: np.ndarray,
    L: int,
    a: int,
    b: int,
    delta: float,
    al_a_new: float,
    al_b_new: float,
) -> Optional[float]:
    """Exact O(N) pair Metropolis delta_S for Jacobian-1 distributed global Polyakov twist."""
    s2_ab_new = math.sin(0.5 * (al_a_new - al_b_new)) ** 2
    s2_a_new = np.sin(0.5 * (al_a_new - alpha)) ** 2
    s2_b_new = np.sin(0.5 * (al_b_new - alpha)) ** 2
    s2_a_new[a] = 1.0
    s2_a_new[b] = 1.0
    s2_b_new[a] = 1.0
    s2_b_new[b] = 1.0
    if s2_ab_new <= 1e-20 or np.any(s2_a_new <= 1e-20) or np.any(s2_b_new <= 1e-20):
        return None

    s2_ab_old = math.sin(0.5 * (alpha[a] - alpha[b])) ** 2
    s2_a_old = np.sin(0.5 * (alpha[a] - alpha)) ** 2
    s2_b_old = np.sin(0.5 * (alpha[b] - alpha)) ** 2
    s2_a_old[a] = 1.0
    s2_a_old[b] = 1.0
    s2_b_old[a] = 1.0
    s2_b_old[b] = 1.0

    dS_vm = float(
        np.sum(np.log(s2_a_old) - np.log(s2_a_new))
        + np.sum(np.log(s2_b_old) - np.log(s2_b_new))
        + math.log(s2_ab_old) - math.log(s2_ab_new)
    )

    om = cmath.exp(1j * (delta / float(L)))
    om_c = om.conjugate()
    om2 = om * om
    sum_a = np.sum(C_all[a]) - C_all[a, a] - C_all[a, b]
    sum_b = np.sum(C_all[b]) - C_all[b, a] - C_all[b, b]
    dS_kin = -2.0 * float(
        ((om - 1.0) * sum_a).real
        + ((om_c - 1.0) * sum_b).real
        + ((om2 - 1.0) * C_all[a, b]).real
    )
    return dS_vm + dS_kin


def distributed_polyakov_twist_sweeps(
    X: np.ndarray,
    alpha: np.ndarray,
    a_lat: float,
    rng: np.random.Generator,
    n_sweeps: int = 4,
    step_g: float = 0.5,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Jacobian-1 distributed Polyakov twist move eliminating O(L*T) single-link stiffness."""
    d, L, N, _ = X.shape
    alpha = alpha.copy()
    phase = np.exp(1j * (alpha[:, None] - alpha[None, :]))
    X_fwd = np.roll(X, -1, axis=1).copy()
    X_fwd[:, L - 1] = phase[None, :, :] * X[:, 0]
    C_all = (1.0 / a_lat) * np.einsum("iljk,ilkj->jk", X_fwd, X)
    C_all = 0.5 * (C_all + C_all.conj().T)

    cum_delta = np.zeros(N, dtype=np.float64)
    n_acc, n_prop = 0, 0
    twopi = 2.0 * math.pi
    for _ in range(n_sweeps):
        for a in range(N):
            b = int(rng.integers(0, N - 1))
            if b >= a:
                b += 1
            delta = float(rng.uniform(-step_g, step_g))
            al_a_new = ((alpha[a] + delta + math.pi) % twopi) - math.pi
            al_b_new = ((alpha[b] - delta + math.pi) % twopi) - math.pi
            n_prop += 1
            dS = _distributed_twist_pair_delta_S(alpha, C_all, L, a, b, delta, al_a_new, al_b_new)
            if dS is None:
                continue
            if dS <= 0.0 or rng.random() < math.exp(-min(dS, 700.0)):
                alpha[a] = al_a_new
                alpha[b] = al_b_new
                cum_delta[a] += delta
                cum_delta[b] -= delta
                om = cmath.exp(1j * (delta / float(L)))
                om_c = om.conjugate()
                C_all[a, :] *= om
                C_all[:, a] *= om_c
                C_all[b, :] *= om_c
                C_all[:, b] *= om
                n_acc += 1

    if np.any(cum_delta != 0.0):
        t_frac = np.arange(L, dtype=np.float64) / float(L)
        W = np.exp(1j * t_frac[:, None] * cum_delta[None, :])
        X = X * (W[:, :, None] * W.conj()[:, None, :])[None, :, :, :]
        X = proj_traceless_hermitian(X)

    return X, alpha, float(n_acc / max(1, n_prop))


def fourier_accel_kernels(L: int, a_lat: float, m_acc: float) -> Tuple[np.ndarray, np.ndarray]:
    """Return (inv_M_k, sqrt_M_k) along Matsubara time k = 0..L-1 for Fourier acceleration."""
    k = np.arange(L, dtype=np.float64)
    H_free_k = a_lat * (m_acc * m_acc) + (4.0 / a_lat) * (np.sin(math.pi * k / float(L)) ** 2)
    inv_M_k = (1.0 / H_free_k)[None, :, None, None]
    sqrt_M_k = np.sqrt(H_free_k)[None, :, None, None]
    return inv_M_k, sqrt_M_k


def _apply_fft_kernel(A: np.ndarray, kernel_k: np.ndarray) -> np.ndarray:
    A_t = np.fft.ifft(np.fft.fft(A, axis=1, norm="ortho") * kernel_k, axis=1, norm="ortho")
    return proj_traceless_hermitian(A_t)


def leapfrog_trajectory(
    X: np.ndarray,
    alpha: np.ndarray,
    m: float,
    g: float,
    a_lat: float,
    rng: np.random.Generator,
    n_leap: int,
    dt: float,
    inv_M_k: np.ndarray,
    sqrt_M_k: np.ndarray,
) -> Tuple[np.ndarray, bool, float, Tuple[float, float, float]]:
    Z0 = sample_suN_momentum(rng, (X.shape[0], X.shape[1]), X.shape[2])
    P0 = _apply_fft_kernel(Z0, sqrt_M_k)
    V0 = _apply_fft_kernel(P0, inv_M_k)
    K0 = 0.5 * float(np.sum(np.real(P0.conj() * V0)))
    S0, Sk0, Sm0, Sq0, grad = action_and_grad(X, alpha, m, g, a_lat)
    H0 = S0 + K0

    Xn = X.copy()
    Pn = P0 - 0.5 * dt * grad
    for step in range(n_leap):
        Vn = _apply_fft_kernel(Pn, inv_M_k)
        Xn = Xn + dt * Vn
        if not np.all(np.isfinite(Xn)) or float(np.max(np.abs(Xn))) > 1e5:
            return X, False, 1e9, (Sk0, Sm0, Sq0)
        _, _, _, _, grad = action_and_grad(Xn, alpha, m, g, a_lat)
        if step < n_leap - 1:
            Pn = Pn - dt * grad
        else:
            Pn = Pn - 0.5 * dt * grad

    Xn = proj_traceless_hermitian(Xn)
    Pn = proj_traceless_hermitian(Pn)
    Sn, Skn, Smn, Sqn, _ = action_and_grad(Xn, alpha, m, g, a_lat)
    Vn = _apply_fft_kernel(Pn, inv_M_k)
    Kn = 0.5 * float(np.sum(np.real(Pn.conj() * Vn)))
    dH = (Sn + Kn) - H0

    if not math.isfinite(dH):
        return X, False, 1e9, (Sk0, Sm0, Sq0)
    if dH <= 0.0 or rng.random() < math.exp(-min(dH, 700.0)):
        return Xn, True, dH, (Skn, Smn, Sqn)
    return X, False, dH, (Sk0, Sm0, Sq0)


# ---------------------------------------------------------------------------
# 2. Calibration Unit Tests (6C-0, 6C-1, 6C-2)
# ---------------------------------------------------------------------------

def run_unit_test_6c0_grad_and_symplectic() -> Dict:
    rng = np.random.default_rng(7)
    max_g_errs = {}
    for d, N, L in ((2, 3, 8), (3, 4, 8)):
        X = sample_suN_momentum(rng, (d, L), N) * 0.4
        alpha = np.linspace(-1.2, 1.2, N)
        alpha = alpha - np.mean(alpha)
        S0, _, _, _, grad = action_and_grad(X, alpha, m=1.0, g=1.0, a_lat=0.15)
        eps = 1e-5
        max_rel = 0.0
        for trial in range(12):
            dir_H = sample_suN_momentum(rng, (d, L), N)
            Sp, _, _, _, _ = action_and_grad(X + eps * dir_H, alpha, m=1.0, g=1.0, a_lat=0.15)
            Sm, _, _, _, _ = action_and_grad(X - eps * dir_H, alpha, m=1.0, g=1.0, a_lat=0.15)
            fd = (Sp - Sm) / (2.0 * eps)
            an = float(np.sum(np.real(grad * dir_H.conj())))
            rel = abs(fd - an) / max(1.0, abs(an))
            max_rel = max(max_rel, rel)
        assert max_rel < 1e-9, f"Gradient check failed ({d},{N}): {max_rel}"
        max_g_errs[f"d{d}_N{N}"] = max_rel

    # Symplectic Fourier-accelerated time-reversibility check (N=3, d=2, L=12)
    X0 = sample_suN_momentum(rng, (2, 12), 3) * 0.3
    Z0 = sample_suN_momentum(rng, (2, 12), 3)
    inv_M_k, sqrt_M_k = fourier_accel_kernels(L=12, a_lat=0.1, m_acc=1.5)
    P0 = _apply_fft_kernel(Z0, sqrt_M_k)
    al0 = np.array([-0.5, 0.1, 0.4])
    dt = 0.14
    n_leap = 8
    Xn, Pn = X0.copy(), P0.copy()
    _, _, _, _, grad = action_and_grad(Xn, al0, 1.0, 1.0, 0.1)
    Pn = Pn - 0.5 * dt * grad
    for s in range(n_leap):
        Xn = Xn + dt * _apply_fft_kernel(Pn, inv_M_k)
        _, _, _, _, grad = action_and_grad(Xn, al0, 1.0, 1.0, 0.1)
        Pn = Pn - (dt if s < n_leap - 1 else 0.5 * dt) * grad
    Pn = -Pn
    _, _, _, _, grad = action_and_grad(Xn, al0, 1.0, 1.0, 0.1)
    Pn = Pn - 0.5 * dt * grad
    for s in range(n_leap):
        Xn = Xn + dt * _apply_fft_kernel(Pn, inv_M_k)
        _, _, _, _, grad = action_and_grad(Xn, al0, 1.0, 1.0, 0.1)
        Pn = Pn - (dt if s < n_leap - 1 else 0.5 * dt) * grad
    rev_err = float(np.max(np.abs(Xn - X0)))
    assert rev_err < 1e-12, f"Fourier-accelerated reversibility failed: {rev_err}"

    # Verify O(N) Polyakov delta_S matches full O(N^2) action difference to < 1e-12 across 20 random proposals
    polyakov_max_err = 0.0
    for N_chk in (3, 6, 12):
        Xk = sample_suN_momentum(rng, (2, 8), N_chk) * 0.25
        Ck = (1.0 / 0.15) * np.einsum("ijk,ikj->jk", Xk[:, 0], Xk[:, 7])
        Ck = 0.5 * (Ck + Ck.conj().T)
        al = np.linspace(-1.4, 1.4, N_chk)
        al = al - np.mean(al)
        ek = np.exp(1j * al)
        for _ in range(8):
            a = int(rng.integers(0, N_chk))
            b = int(rng.integers(0, N_chk - 1))
            if b >= a:
                b += 1
            dl = float(rng.uniform(-0.15, 0.15))
            al_a_n = ((al[a] + dl + math.pi) % (2.0 * math.pi)) - math.pi
            al_b_n = ((al[b] - dl + math.pi) % (2.0 * math.pi)) - math.pi
            fast_dS = _polyakov_pair_delta_S(al, ek, Ck, a, b, al_a_n, al_b_n)
            if fast_dS is None:
                continue
            cand = al.copy()
            cand[a] = al_a_n
            cand[b] = al_b_n
            full_dS = _full_alpha_action(cand, Ck) - _full_alpha_action(al, Ck)
            polyakov_max_err = max(polyakov_max_err, abs(fast_dS - full_dS))
    assert polyakov_max_err < 1e-12, f"O(N) Polyakov delta_S mismatch: {polyakov_max_err}"

    # Verify Jacobian-1 distributed global Polyakov twist delta_S (single + accumulated 3-step, including +-pi wraps)
    twist_max_err = 0.0
    mass_quart_inv_err = 0.0
    twopi = 2.0 * math.pi
    for N_chk in (3, 6):
        L_chk = 12
        a_chk = 0.12
        Xt = sample_suN_momentum(rng, (2, L_chk), N_chk) * 0.25
        alt = np.linspace(-2.9, 2.9, N_chk)
        alt = alt - np.mean(alt)

        for seq_len in (1, 3):
            X_cur = Xt.copy()
            al_cur = alt.copy()
            S0_tot, _, Sm0, Sq0, _ = action_and_grad(X_cur, al_cur, m=1.0, g=1.0, a_lat=a_chk)
            E0_tot = S0_tot + _vandermonde_term(al_cur)

            phase_c = np.exp(1j * (al_cur[:, None] - al_cur[None, :]))
            X_fwd = np.roll(X_cur, -1, axis=1).copy()
            X_fwd[:, L_chk - 1] = phase_c[None, :, :] * X_cur[:, 0]
            C_all = (1.0 / a_chk) * np.einsum("iljk,ilkj->jk", X_fwd, X_cur)
            C_all = 0.5 * (C_all + C_all.conj().T)

            cum_d = np.zeros(N_chk, dtype=np.float64)
            dS_acc = 0.0
            for st in range(seq_len):
                a = int(rng.integers(0, N_chk))
                b = int(rng.integers(0, N_chk - 1))
                if b >= a:
                    b += 1
                dl = float(rng.uniform(-1.8, 1.8))
                al_a_n = ((al_cur[a] + dl + math.pi) % twopi) - math.pi
                al_b_n = ((al_cur[b] - dl + math.pi) % twopi) - math.pi
                dS_step = _distributed_twist_pair_delta_S(al_cur, C_all, L_chk, a, b, dl, al_a_n, al_b_n)
                if dS_step is None:
                    continue
                dS_acc += dS_step
                al_cur[a] = al_a_n
                al_cur[b] = al_b_n
                cum_d[a] += dl
                cum_d[b] -= dl
                om = cmath.exp(1j * (dl / float(L_chk)))
                om_c = om.conjugate()
                C_all[a, :] *= om
                C_all[:, a] *= om_c
                C_all[b, :] *= om_c
                C_all[:, b] *= om

            t_frac = np.arange(L_chk, dtype=np.float64) / float(L_chk)
            W = np.exp(1j * t_frac[:, None] * cum_d[None, :])
            X_rot = proj_traceless_hermitian(X_cur * (W[:, :, None] * W.conj()[:, None, :])[None, :, :, :])
            S1_tot, _, Sm1, Sq1, _ = action_and_grad(X_rot, al_cur, m=1.0, g=1.0, a_lat=a_chk)
            E1_tot = S1_tot + _vandermonde_term(al_cur)
            twist_max_err = max(twist_max_err, abs(dS_acc - (E1_tot - E0_tot)))
            mass_quart_inv_err = max(mass_quart_inv_err, abs(Sm1 - Sm0), abs(Sq1 - Sq0))

    assert twist_max_err < 1e-12, f"Distributed twist delta_S mismatch: {twist_max_err}"
    assert mass_quart_inv_err < 1e-12, f"Distributed twist broke S_mass/S_quart invariance: {mass_quart_inv_err}"

    print(
        f"  [Unit Test 6C-0 PASS] grad_errs={max_g_errs} | fft_rev_err={rev_err:.2e} "
        f"| polyakov_ON_err={polyakov_max_err:.2e} | twist_dist_err={twist_max_err:.2e}"
    )
    return {
        "grad_errs": max_g_errs,
        "leapfrog_rev_err": rev_err,
        "polyakov_ON_max_err": polyakov_max_err,
        "twist_dist_max_err": twist_max_err,
        "mass_quart_inv_err": mass_quart_inv_err,
    }


def _jackknife(vals: np.ndarray, n_blocks: int = 20) -> Tuple[float, float, float]:
    n = len(vals)
    nb = min(n_blocks, n)
    bs = n // nb
    arr = vals[: nb * bs].reshape(nb, bs)
    mean_all = float(np.mean(arr))
    b_means = np.mean(arr, axis=1)
    loo = (np.sum(b_means) - b_means) / max(1, nb - 1)
    err = float(math.sqrt((nb - 1) / float(nb) * float(np.sum((loo - mean_all) ** 2))))
    # Integrated autocorrelation time estimate (cutoff 30)
    xc = vals - mean_all
    v = float(np.var(xc))
    tau_int = 0.5
    if v > 1e-24:
        for k in range(1, min(40, n // 4)):
            rho = float(np.mean(xc[:-k] * xc[k:])) / v
            if rho <= 0.0:
                break
            tau_int += rho
    return mean_all, err, tau_int


def run_single_hmc_point(
    d: int,
    N: int,
    L: int,
    T: float,
    m: float,
    g: float,
    n_burn: int = 400,
    n_meas: int = 1600,
    thin: int = 2,
    n_leap: int = 8,
    seed: int = 123,
    track_runaway: bool = False,
    gauge_active: bool = True,
) -> Dict:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    a_lat = 1.0 / (float(L) * float(T))
    # Compact initial configuration:
    X = sample_suN_momentum(rng, (d, L), N) * (0.25 if m > 0 else 0.18)
    if gauge_active:
        alpha = np.linspace(-0.4, 0.4, N)
        alpha = alpha - np.mean(alpha)
    else:
        alpha = np.zeros(N, dtype=np.float64)

    m_acc = max(1.2, math.sqrt(m * m + 1.5 * g + 0.5 * float(T)))
    inv_M_k, sqrt_M_k = fourier_accel_kernels(L, a_lat, m_acc)

    dt = min(0.14, 0.25 / max(1.0, math.sqrt(float(T)))) if m > 0 else 0.08
    step_a = min(0.5, 0.35 / math.sqrt(N))
    step_g = min(1.2, 0.9 / math.sqrt(N))

    # Burn-in with auto-tuning acceptance targeting 0.68..0.85 (HMC) and 0.30..0.65 (Polyakov)
    acc_buf = []
    acc_a_buf = []
    acc_g_buf = []
    for it in range(n_burn):
        if gauge_active:
            X, alpha, acc_g = distributed_polyakov_twist_sweeps(X, alpha, a_lat, rng, n_sweeps=4, step_g=step_g)
            alpha, acc_a = polyakov_metropolis_sweeps(alpha, X, a_lat, rng, n_sweeps=3, step_a=step_a)
            acc_g_buf.append(acc_g)
            acc_a_buf.append(acc_a)
        X, acc, _, _ = leapfrog_trajectory(X, alpha, m, g, a_lat, rng, n_leap=n_leap, dt=dt, inv_M_k=inv_M_k, sqrt_M_k=sqrt_M_k)
        acc_buf.append(1.0 if acc else 0.0)
        if (it + 1) % 50 == 0:
            rate = float(np.mean(acc_buf[-50:]))
            if rate < 0.65:
                dt *= 0.82
            elif rate > 0.88:
                dt *= 1.15
            if gauge_active:
                rate_a = float(np.mean(acc_a_buf[-50:]))
                if rate_a < 0.30:
                    step_a *= 0.8
                elif rate_a > 0.65:
                    step_a = min(1.2, step_a * 1.15)
                rate_g = float(np.mean(acc_g_buf[-50:]))
                if rate_g < 0.30:
                    step_g *= 0.8
                elif rate_g > 0.65:
                    step_g = min(2.2, step_g * 1.15)

    # Measurement trajectories
    E_suN_arr = []
    sd_arr = []
    P_abs_arr = []
    x2_suN_arr = []
    comm_arr = []
    aligned_angles = []
    corr_sum = np.zeros(L // 2 + 1, dtype=np.float64)
    n_corr = 0
    n_acc_meas = 0
    x2_trace = []
    n_runaway = 0

    denom_sd = float(d * L * (N * N - 1))

    for it in range(n_meas):
        if gauge_active:
            X, alpha, _ = distributed_polyakov_twist_sweeps(X, alpha, a_lat, rng, n_sweeps=4, step_g=step_g)
            alpha, _ = polyakov_metropolis_sweeps(alpha, X, a_lat, rng, n_sweeps=3, step_a=step_a)
        X, acc, _, (Sk, Sm, Sq) = leapfrog_trajectory(X, alpha, m, g, a_lat, rng, n_leap=n_leap, dt=dt, inv_M_k=inv_M_k, sqrt_M_k=sqrt_M_k)
        if acc:
            n_acc_meas += 1
        if it % thin != 0:
            continue

        beta = 1.0 / float(T)
        E_suN_sample = (2.0 * Sm + 3.0 * Sq) / beta
        sd_sample = (2.0 * Sk + 2.0 * Sm + 4.0 * Sq) / denom_sd

        tr_X1_2_mean = float(np.mean(np.real(np.einsum("ljk,lkj->l", X[0], X[0]))))
        x2_suN_sample = tr_X1_2_mean
        comm_sample = (Sq / (a_lat * float(L))) * (2.0 * float(N) / max(1e-12, g * g)) if g > 0 else 0.0

        P_vec = np.mean(np.exp(1j * alpha))
        P_abs = float(abs(P_vec))
        theta_P = math.atan2(float(np.imag(P_vec)), float(np.real(P_vec)))
        al_sh = ((alpha - theta_P + math.pi) % (2.0 * math.pi)) - math.pi
        aligned_angles.append(al_sh)

        E_suN_arr.append(E_suN_sample)
        sd_arr.append(sd_sample)
        P_abs_arr.append(P_abs)
        x2_suN_arr.append(x2_suN_sample)
        comm_arr.append(comm_sample)

        if track_runaway:
            x2_N = tr_X1_2_mean / float(N)
            x2_trace.append(x2_N)
            if x2_N > 15.0:
                n_runaway += 1

        if it % (thin * 2) == 0:
            for tau in range(L // 2 + 1):
                if L - tau >= 2:
                    c_val = float(np.mean(np.real(np.einsum("iljk,ilkj->il", X[:, : L - tau], X[:, tau:]))))
                    corr_sum[tau] += c_val / float(N * N)
            n_corr += 1

    E_suN_arr = np.asarray(E_suN_arr)
    sd_arr = np.asarray(sd_arr)
    P_abs_arr = np.asarray(P_abs_arr)
    x2_suN_arr = np.asarray(x2_suN_arr)

    E_suN_m, E_suN_err, tau_E = _jackknife(E_suN_arr)
    sd_m, sd_err, _ = _jackknife(sd_arr)
    P_m, P_err, tau_P = _jackknife(P_abs_arr)
    P2_m = float(np.mean(P_abs_arr ** 2))
    chi_P = float(N * N) * max(0.0, P2_m - P_m * P_m)
    x2_suN_m, x2_suN_err, _ = _jackknife(x2_suN_arr)

    # Analytic U(1) decoupling:
    if m > 0.0:
        u = m / (2.0 * float(T))
        coth_u = 1.0 / math.tanh(u)
        E_u1 = float(d) * 0.5 * m * coth_u
        x2_u1 = 0.5 * coth_u / m
    else:
        E_u1 = 0.0
        x2_u1 = 0.0

    E_uN_per_N2 = (E_suN_m + E_u1) / float(N * N)
    E_uN_err_per_N2 = E_suN_err / float(N * N)
    x2_uN_per_N2 = (x2_suN_m + x2_u1) / float(N * N)
    R_H = math.sqrt(max(0.0, (3.0 if d == 3 else 1.0) * x2_uN_per_N2))

    ang_flat = np.concatenate(aligned_angles)
    hist, bin_edges = np.histogram(ang_flat, bins=32, range=(-math.pi, math.pi), density=True)
    rho_min = float(np.min(hist))

    G_tau = corr_sum / max(1, n_corr)
    m_eff = None
    if len(G_tau) >= 4 and G_tau[1] > 0 and G_tau[2] > 0 and G_tau[3] > 0:
        if G_tau[1] > G_tau[3]:
            m_eff = float(math.log(G_tau[1] / G_tau[3]) / (2.0 * a_lat))

    res = {
        "d": d, "N": N, "L": L, "T": float(T), "m": float(m), "g": float(g),
        "gauge_active": gauge_active,
        "a_lat": a_lat,
        "hmc_acc": float(n_acc_meas / n_meas),
        "E_SU_N": E_suN_m,
        "E_SU_N_err": E_suN_err,
        "E_UN_per_N2": E_uN_per_N2,
        "E_UN_err_per_N2": E_uN_err_per_N2,
        "SD_ratio": sd_m,
        "SD_err": sd_err,
        "P_abs": P_m,
        "P_err": P_err,
        "chi_P": chi_P,
        "x2_UN_per_N2": x2_uN_per_N2,
        "R_H": R_H,
        "rho_min": rho_min,
        "rho_hist": [float(v) for v in hist],
        "tau_int_E": tau_E,
        "tau_int_P": tau_P,
        "m_eff": m_eff,
        "G_tau": [float(v) for v in G_tau[: min(10, len(G_tau))]],
        "elapsed_sec": time.time() - t0,
    }
    if track_runaway:
        res["runaway_frac"] = float(n_runaway / max(1, len(x2_trace)))
        res["x2_N_trace_downsample"] = [float(v) for v in x2_trace[:: max(1, len(x2_trace) // 40)]]
    return res


def _hmc_worker(kw: Dict) -> Dict:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    return run_single_hmc_point(**kw)


def exact_gauged_su3_free_energy(d: int = 2, m: float = 1.0, T: float = 1.0) -> float:
    """Exact 2D 48x48 Gauss-Legendre Weyl integral for gauged SU(3) free oscillators."""
    u_g, w_g = np.polynomial.legendre.leggauss(48)
    th = math.pi * u_g
    wt = 0.5 * w_g
    t1, t2 = np.meshgrid(th, th, indexing="ij")
    W2 = np.outer(wt, wt)
    angles = [t1, t2, np.zeros_like(t1)]

    def logZ_SU3(beta: float) -> float:
        x = math.exp(-beta * m)
        haar = np.ones_like(t1)
        bos = np.ones_like(t1)
        for a in range(3):
            for b in range(a + 1, 3):
                diff = angles[a] - angles[b]
                haar *= 4.0 * (np.sin(0.5 * diff) ** 2)
                bos /= (1.0 + x * x - 2.0 * x * np.cos(diff)) ** d
        Z_rel = float(np.sum(W2 * haar * bos))
        return -0.5 * 8.0 * d * beta * m - (2.0 * d) * math.log(1.0 - x) + math.log(Z_rel)

    beta0 = 1.0 / float(T)
    db = 1e-6
    return float(-(logZ_SU3(beta0 + db) - logZ_SU3(beta0 - db)) / (2.0 * db))


def run_calibration_tests_6c1_6c2() -> Dict:
    # Unit Test 6C-1a (ungauged) & 6C-1b (gauged) in parallel across 2 workers: d=2, N=3, g=0, m=1.0, L=24, T=1.0
    ut1_jobs = [
        {"d": 2, "N": 3, "L": 24, "T": 1.0, "m": 1.0, "g": 0.0, "n_burn": 500, "n_meas": 8000, "thin": 2, "n_leap": 8, "seed": 11, "gauge_active": False},
        {"d": 2, "N": 3, "L": 24, "T": 1.0, "m": 1.0, "g": 0.0, "n_burn": 500, "n_meas": 8000, "thin": 2, "n_leap": 8, "seed": 12, "gauge_active": True},
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        ut1a, ut1b = list(ex.map(_hmc_worker, ut1_jobs))

    exact_ungauged = 8.0 * (1.0 / math.tanh(0.5))  # 17.311627...
    rel_1a = abs(ut1a["E_SU_N"] - exact_ungauged) / exact_ungauged
    sig_1a = abs(ut1a["E_SU_N"] - exact_ungauged) / max(1e-6, ut1a["E_SU_N_err"])
    sd_1a = abs(ut1a["SD_ratio"] - 1.0)
    assert rel_1a < 0.025 and sig_1a < 3.0, f"Unit Test 6C-1a ungauged E failed: {ut1a['E_SU_N']}+-{ut1a['E_SU_N_err']} vs {exact_ungauged}"
    assert sd_1a < 0.020, f"Unit Test 6C-1a SD failed: {ut1a['SD_ratio']}"
    assert ut1a["tau_int_E"] < 6.0, f"Unit Test 6C-1a tau_int_E too high: {ut1a['tau_int_E']}"
    print(
        f"  [Unit Test 6C-1a PASS (ungauged)] E_SU3={ut1a['E_SU_N']:.4f}+-{ut1a['E_SU_N_err']:.4f} "
        f"(exact={exact_ungauged:.4f}, err={rel_1a:.4f}, z={sig_1a:.2f}s) | SD={ut1a['SD_ratio']:.5f} | tau_E={ut1a['tau_int_E']:.2f}"
    )

    exact_gauged = exact_gauged_su3_free_energy(d=2, m=1.0, T=1.0)  # 9.657319...
    rel_1b = abs(ut1b["E_SU_N"] - exact_gauged) / exact_gauged
    sig_1b = abs(ut1b["E_SU_N"] - exact_gauged) / max(1e-6, ut1b["E_SU_N_err"])
    sd_1b = abs(ut1b["SD_ratio"] - 1.0)
    assert rel_1b < 0.025 and sig_1b < 3.0, f"Unit Test 6C-1b gauged E failed: {ut1b['E_SU_N']}+-{ut1b['E_SU_N_err']} vs {exact_gauged}"
    assert sd_1b < 0.020, f"Unit Test 6C-1b SD failed: {ut1b['SD_ratio']}"
    print(
        f"  [Unit Test 6C-1b PASS (gauged)]   E_SU3={ut1b['E_SU_N']:.4f}+-{ut1b['E_SU_N_err']:.4f} "
        f"(Weyl={exact_gauged:.4f}, err={rel_1b:.4f}, z={sig_1b:.2f}s) | SD={ut1b['SD_ratio']:.5f} | tau_E={ut1b['tau_int_E']:.2f}"
    )

    # Unit Test 6C-2: Exact SU(2) ED cross-validation from Phase 5C across T in {0.5, 1.0, 2.0, 4.0}
    p5c = json.loads(PHASE5C_JSON.read_text())
    m1_ed = next(x for x in p5c["su2_exact_diagonalization"]["models"] if abs(x["m"] - 1.0) < 1e-6)
    ed_by_T = {float(r["T"]): float(r["E_SU2"]) for r in m1_ed["temps_6"]}

    ut2_jobs = [
        {"d": 2, "N": 2, "L": 32, "T": 0.5, "m": 1.0, "g": 1.0, "n_burn": 600, "n_meas": 8000, "thin": 2, "n_leap": 8, "seed": 21},
        {"d": 2, "N": 2, "L": 32, "T": 1.0, "m": 1.0, "g": 1.0, "n_burn": 600, "n_meas": 16000, "thin": 2, "n_leap": 8, "seed": 22},
        {"d": 2, "N": 2, "L": 24, "T": 2.0, "m": 1.0, "g": 1.0, "n_burn": 600, "n_meas": 16000, "thin": 2, "n_leap": 8, "seed": 23},
        {"d": 2, "N": 2, "L": 16, "T": 4.0, "m": 1.0, "g": 1.0, "n_burn": 1000, "n_meas": 20000, "thin": 2, "n_leap": 8, "seed": 24},
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as ex:
        ut2_res = list(ex.map(_hmc_worker, ut2_jobs))
    max_sd_err = 0.0
    max_z = 0.0
    ut2_rows = []
    for r in ut2_res:
        ex_ed = ed_by_T[r["T"]]
        rel_ed = abs(r["E_SU_N"] - ex_ed) / ex_ed
        z_ed = abs(r["E_SU_N"] - ex_ed) / max(1e-6, r["E_SU_N_err"])
        sd_e = abs(r["SD_ratio"] - 1.0)
        max_sd_err = max(max_sd_err, sd_e)
        max_z = max(max_z, z_ed)
        rel_cap = 0.03 if r["T"] <= 2.0 else 0.05
        assert rel_ed < rel_cap and z_ed < 3.0, f"Unit Test 6C-2 T={r['T']} failed: E={r['E_SU_N']}+-{r['E_SU_N_err']} vs ED={ex_ed}"
        ut2_rows.append({"T": r["T"], "L": r["L"], "E_HMC": r["E_SU_N"], "E_err": r["E_SU_N_err"], "E_ED": ex_ed, "rel_err": rel_ed, "z_sigma": z_ed, "SD": r["SD_ratio"], "tau_E": r["tau_int_E"]})
        print(f"    [Unit Test 6C-2 T={r['T']}] HMC={r['E_SU_N']:.4f}+-{r['E_SU_N_err']:.4f} vs ED={ex_ed:.4f} (rel={rel_ed:.4f}, z={z_ed:.2f}s) | SD={r['SD_ratio']:.5f} | tau={r['tau_int_E']:.2f}")
    assert max_sd_err < 0.020, f"Unit Test 6C-2 SD mismatch: max_sd={max_sd_err}"
    return {
        "unit_test_6C_1a_ungauged": {"E_HMC": ut1a["E_SU_N"], "E_err": ut1a["E_SU_N_err"], "exact": exact_ungauged, "rel_err": rel_1a, "z_sigma": sig_1a, "SD": ut1a["SD_ratio"], "tau_E": ut1a["tau_int_E"]},
        "unit_test_6C_1b_gauged": {"E_HMC": ut1b["E_SU_N"], "E_err": ut1b["E_SU_N_err"], "exact_weyl": exact_gauged, "rel_err": rel_1b, "z_sigma": sig_1b, "SD": ut1b["SD_ratio"], "tau_E": ut1b["tau_int_E"]},
        "unit_test_6C_2_ED": ut2_rows,
    }


# ---------------------------------------------------------------------------
# 3. Parallel Sweeps 1, 2, 3
# ---------------------------------------------------------------------------

def _weighted_1overN2_fit(Ns: List[int], ys: List[float], yerrs: List[float]) -> Dict:
    invN2 = np.array([1.0 / (n * n) for n in Ns], dtype=np.float64)
    yv = np.asarray(ys, dtype=np.float64)
    w = 1.0 / np.maximum(1e-5, np.asarray(yerrs, dtype=np.float64))
    # Linear fit y = e0 + e1/N^2 on all points (and N>=3) and quadratic e0 + e1/N^2 + e2/N^4
    A_lin = np.column_stack([np.ones_like(invN2), invN2])
    c_lin, _, _, _ = np.linalg.lstsq(A_lin * w[:, None], yv * w, rcond=None)
    # Linear on N >= 3 if >= 3 points
    mask3 = np.array([n >= 3 for n in Ns])
    if np.sum(mask3) >= 3:
        c_lin3, _, _, _ = np.linalg.lstsq(A_lin[mask3] * w[mask3, None], yv[mask3] * w[mask3], rcond=None)
    else:
        c_lin3 = c_lin
    if len(Ns) >= 4:
        A_q = np.column_stack([np.ones_like(invN2), invN2, invN2 ** 2])
        c_q, _, _, _ = np.linalg.lstsq(A_q * w[:, None], yv * w, rcond=None)
        e0_q, e1_q, e2_q = float(c_q[0]), float(c_q[1]), float(c_q[2])
    else:
        e0_q, e1_q, e2_q = float(c_lin[0]), float(c_lin[1]), 0.0
    return {
        "linear_all": {"e0": float(c_lin[0]), "e1": float(c_lin[1])},
        "linear_Nge3": {"e0": float(c_lin3[0]), "e1": float(c_lin3[1])},
        "quad_all": {"e0": e0_q, "e1": e1_q, "e2": e2_q},
    }


def _choose_L(T: float, track: bool = False) -> int:
    """Choose Matsubara lattice size L keeping physical lattice spacing a_lat controlled."""
    if track:
        return 20
    if T <= 1.05:
        return 32
    if T <= 2.2:
        return 24
    return 16


def exact_gauged_free_haar_scan(d: int = 2, m: float = 1.0, T: float = 4.0) -> Dict:
    """Exact U(N) Haar-boson MC for free gauged g=0 oscillators vs ungauged d*0.5*coth(m/2T)."""
    rng = np.random.default_rng(701)
    x = math.exp(-m / T)
    sh = math.sinh(m / T)
    ch = math.cosh(m / T)
    ungauged_free = d * 0.5 / math.tanh(m / (2.0 * T))
    rows = []
    for N in (2, 3, 4, 6, 8, 12, 20):
        al = np.linspace(-0.2, 0.2, N)
        iu = np.triu_indices(N, 1)
        Es, Ps = [], []
        def logw(vec: np.ndarray) -> float:
            dmat = vec[iu[0]] - vec[iu[1]]
            s2 = np.sin(0.5 * dmat) ** 2
            if np.any(s2 < 1e-18):
                return -1e30
            denom = 1.0 + x * x - 2.0 * x * np.cos(dmat)
            return float(np.sum(np.log(s2)) - d * np.sum(np.log(denom)))
        lw = logw(al)
        for it in range(12000):
            for a in range(N):
                al_p = al.copy()
                al_p[a] = ((al[a] + rng.uniform(-0.35, 0.35) + math.pi) % (2.0 * math.pi)) - math.pi
                lw_p = logw(al_p)
                if math.log(rng.random()) < min(0.0, lw_p - lw):
                    al = al_p
                    lw = lw_p
            if it >= 2500 and it % 5 == 0:
                dmat = al[iu[0]] - al[iu[1]]
                e_off = d * float(np.sum(sh / (ch - np.cos(dmat))))
                e_diag = N * 0.5 * d * (sh / (ch - 1.0))
                Es.append((e_off + e_diag) / (N * N))
                Ps.append(abs(complex(np.mean(np.exp(1j * al)))))
        e_m = float(np.mean(Es))
        e_se = float(np.std(Es) / math.sqrt(len(Es) / 4.0))
        rows.append({"N": N, "E_UN_per_N2": e_m, "E_err": e_se, "P_abs": float(np.mean(Ps))})
        print(f"    [Exact g=0 Gauged Haar d={d} T={T}] N={N:2d}: E_UN/N^2={e_m:.4f}+-{e_se:.4f} |P|={rows[-1]['P_abs']:.4f}")
    return {"d": d, "m": m, "T": T, "ungauged_exact_E_per_N2": ungauged_free, "asymptotic_gauged_limit": (d - 1) * T, "rows": rows}


def run_sweep1b_ungauged_vs_kms(sweep1_gauged: Optional[Dict] = None) -> Dict:
    """Fast Sweep 1B: UNGAUGED (gauge_active=False) HMC vs Phase 4C/5C planar KMS & (d-1)/d singlet reduction."""
    t0 = time.time()
    print("  [Sweep 1B] Running UNGAUGED (gauge_active=False) 2-Mat & 3-Mat HMC (N=2,4,6,8; T=0.5..4.0)...")
    jobs = []
    idx_map = {}
    s_idx = 600
    for d_val in (2, 3):
        for N in (2, 4, 6, 8):
            for Tv in (0.5, 1.0, 2.0, 4.0):
                idx_map[(d_val, N, float(Tv))] = len(jobs)
                jobs.append({
                    "d": d_val, "N": N, "L": _choose_L(Tv), "T": float(Tv), "m": 1.0, "g": 1.0,
                    "n_burn": 450, "n_meas": 1600, "thin": 2, "n_leap": 8, "seed": s_idx, "track_runaway": False, "gauge_active": False,
                })
                s_idx += 1

    n_workers = min(10, os.cpu_count() or 8)
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        raw_res = list(ex.map(_hmc_worker, jobs))

    p4c = json.loads(PHASE4C_JSON.read_text())
    p5c = json.loads(PHASE5C_JSON.read_text())
    m2_inf = {float(r["T"]): r for r in next(x for x in p4c["thermal_2mat_bfss"]["models"] if abs(x["m"] - 1.0) < 1e-6)["temps"]}
    m3_inf = {float(r["T"]): r for r in next(x for x in p5c["thermal_3mat_bfss"]["models"] if abs(x["m"] - 1.0) < 1e-6)["temps"]}

    ung_data = {"2mat": [], "3mat": []}
    for dim_label, d_val, inf_map in (("2mat", 2, m2_inf), ("3mat", 3, m3_inf)):
        for Tv in (0.5, 1.0, 2.0, 4.0):
            pts = [raw_res[idx_map[(d_val, N, float(Tv))]] for N in (2, 4, 6, 8)]
            fit_E = _weighted_1overN2_fit([2, 4, 6, 8], [p["E_UN_per_N2"] for p in pts], [p["E_UN_err_per_N2"] for p in pts])
            fit_RH = _weighted_1overN2_fit([2, 4, 6, 8], [p["R_H"] for p in pts], [max(1e-4, 0.5 * p["E_UN_err_per_N2"] / max(0.5, p["R_H"])) for p in pts])
            eb = inf_map[Tv]["E_bounds"]
            rb = inf_map[Tv]["R_H_bounds"]
            e0_extrap = fit_E["quad_all"]["e0"]
            e0_lin3 = fit_E["linear_Nge3"]["e0"]
            in_kms = bool(eb[0] - 0.15 <= e0_extrap <= eb[1] + 0.15)
            n8_in_kms = bool(eb[0] - 0.10 <= pts[-1]["E_UN_per_N2"] <= eb[1] + 0.10)
            ratio_g_to_u = None
            if sweep1_gauged and dim_label in sweep1_gauged:
                g_row = next((r for r in sweep1_gauged[dim_label] if abs(r["T"] - Tv) < 1e-6), None)
                if g_row is not None:
                    ratio_g_to_u = float(g_row["fit_E_over_N2"]["quad_all"]["e0"] / max(1e-8, e0_extrap))
            ung_data[dim_label].append({
                "T": Tv,
                "points": pts,
                "fit_E_over_N2": fit_E,
                "fit_RH": fit_RH,
                "planar_KMS_E_bounds": eb,
                "planar_KMS_RH_bounds": rb,
                "quad_E0_inside_KMS": in_kms,
                "N8_inside_KMS": n8_in_kms,
                "gauged_over_ungauged_e0_ratio": ratio_g_to_u,
                "free_analytic_singlet_ratio": float(d_val - 1) / float(d_val),
            })
            print(
                f"  [UNGAUGED 1/N^2 {dim_label} T={Tv}] N=8={pts[-1]['E_UN_per_N2']:.4f}, quad_E0={e0_extrap:.4f}, lin3={e0_lin3:.4f} "
                f"(KMS=[{eb[0]:.4f},{eb[1]:.4f}]) | gauged/ung={ratio_g_to_u if ratio_g_to_u is not None else 0:.3f} (free (d-1)/d={(d_val-1)/d_val:.3f}) SD_N8={pts[-1]['SD_ratio']:.4f}"
            )

    free_haar = exact_gauged_free_haar_scan(d=2, m=1.0, T=4.0)
    return {**ung_data, "exact_free_g0_haar_T4": free_haar, "elapsed_sec": time.time() - t0}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--append-ungauged", action="store_true", help="Run Sweep 1B ungauged comparison and merge into existing JSON.")
    args = parser.parse_args()

    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    if args.append_ungauged and OUT_JSON.exists():
        print("=== [Phase 6C] Appending Sweep 1B (Ungauged vs Planar KMS & Exact g=0 Haar Limit) ===")
        out = json.loads(OUT_JSON.read_text())
        out["sweep1b_ungauged_vs_kms"] = run_sweep1b_ungauged_vs_kms(out.get("sweep1_1overN2"))
        OUT_JSON.write_text(json.dumps(out, indent=2))
        print(f"Updated {OUT_JSON} cleanly in {out['sweep1b_ungauged_vs_kms']['elapsed_sec']:.2f}s")
        return

    print("=== [Phase 6C] Finite-N Matrix BH HMC (N=2..12), 1/N^2 Loop Expansion & Hawking-Page ===")

    ut0 = run_unit_test_6c0_grad_and_symplectic()
    uts = run_calibration_tests_6c1_6c2()

    # Deduplicate by (d, N, L, T, m, g, track) so Sweep 1 & Sweep 2 share runs seamlessly!
    unique_specs: Dict[Tuple, Dict] = {}
    def register(d: int, N: int, L: int, T: float, m: float, g: float, n_burn: int, n_meas: int, seed: int, track: bool = False):
        key = (d, N, L, round(T, 6), round(m, 6), round(g, 6), track)
        if key not in unique_specs:
            unique_specs[key] = {
                "d": d, "N": N, "L": L, "T": float(T), "m": float(m), "g": float(g),
                "n_burn": n_burn, "n_meas": n_meas, "thin": 2, "n_leap": 8, "seed": seed, "track_runaway": track, "gauge_active": True,
            }

    # Sweep 1: 2-Mat BMN N in {2,3,4,6,8,12}, 3-Mat BMN N in {2,3,4,6,8} across T in {0.5, 1.0, 2.0, 4.0}
    s_idx = 100
    for N in (2, 3, 4, 6, 8, 12):
        for T in (0.5, 1.0, 2.0, 4.0):
            L = _choose_L(T)
            nb = 500 if N <= 8 else 450
            nm = 1800 if N <= 8 else 1400
            register(2, N, L, T, 1.0, 1.0, nb, nm, s_idx)
            s_idx += 1

    for N in (2, 3, 4, 6, 8):
        for T in (0.5, 1.0, 2.0, 4.0):
            L = _choose_L(T)
            register(3, N, L, T, 1.0, 1.0, 500, 1800, s_idx)
            s_idx += 1

    # Sweep 2: Hawking-Page dense T grid for 2-Mat N in {6,8,12} and 3-Mat N in {6,8}
    T_hp = (0.25, 0.40, 0.55, 0.70, 0.85, 1.00, 1.25, 1.50, 2.00, 3.00)
    for N in (6, 8, 12):
        for T in T_hp:
            L = _choose_L(T)
            nb = 500 if N <= 8 else 450
            nm = 1800 if N <= 8 else 1400
            register(2, N, L, T, 1.0, 1.0, nb, nm, s_idx)
            s_idx += 1

    for N in (6, 8):
        for T in T_hp:
            L = _choose_L(T)
            register(3, N, L, T, 1.0, 1.0, 500, 1800, s_idx)
            s_idx += 1

    # Sweep 3: Massless BFSS (d=3, m=0.0, g=1.0) N in {4, 6, 8} at T in {1.0, 2.0}
    for N in (4, 6, 8):
        for T in (1.0, 2.0):
            register(3, N, _choose_L(T, track=True), T, 0.0, 1.0, 350, 1800, s_idx, track=True)
            s_idx += 1

    keys = list(unique_specs.keys())
    kw_list = [unique_specs[k] for k in keys]
    # Run heaviest N first so tail stays balanced
    order = sorted(range(len(kw_list)), key=lambda i: (-kw_list[i]["N"], -kw_list[i]["d"], -kw_list[i]["L"]))
    kw_sorted = [kw_list[i] for i in order]
    keys_sorted = [keys[i] for i in order]

    print(f"  [HMC Parallel Pool] Running {len(kw_sorted)} unique (d,N,T,m) simulations across 10 workers...")
    results_map: Dict[Tuple, Dict] = {}
    n_workers = min(10, os.cpu_count() or 8)
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        fut_to_k = {ex.submit(_hmc_worker, kw): k for k, kw in zip(keys_sorted, kw_sorted)}
        done_cnt = 0
        for fut in concurrent.futures.as_completed(fut_to_k):
            k = fut_to_k[fut]
            r = fut.result()
            results_map[k] = r
            done_cnt += 1
            if done_cnt % 12 == 0 or done_cnt == len(keys_sorted):
                print(
                    f"    progress {done_cnt}/{len(keys_sorted)} | last d={r['d']},N={r['N']},T={r['T']},m={r['m']}: "
                    f"E/N2={r['E_UN_per_N2']:.4f} |P|={r['P_abs']:.3f} SD={r['SD_ratio']:.4f} tau={r['tau_int_E']:.1f} ({r['elapsed_sec']:.1f}s)"
                )

    def fetch(d: int, N: int, T: float, m: float, g: float, track: bool = False) -> Dict:
        L = _choose_L(T, track=track)
        return results_map[(d, N, L, round(T, 6), round(m, 6), round(g, 6), track)]

    # Assemble Sweep 1: 1/N^2 fits vs Phase 4C & Phase 5C KMS Brackets + Phase 5C SU(2) ED
    p4c = json.loads(PHASE4C_JSON.read_text())
    p5c = json.loads(PHASE5C_JSON.read_text())
    m2_inf = {float(r["T"]): r for r in next(x for x in p4c["thermal_2mat_bfss"]["models"] if abs(x["m"] - 1.0) < 1e-6)["temps"]}
    m3_inf = {float(r["T"]): r for r in next(x for x in p5c["thermal_3mat_bfss"]["models"] if abs(x["m"] - 1.0) < 1e-6)["temps"]}
    m3_m0_inf = {float(r["T"]): r for r in next(x for x in p5c["thermal_3mat_bfss"]["models"] if abs(x["m"] - 0.0) < 1e-6)["temps"]}

    sweep1 = {"2mat": [], "3mat": []}
    for dim_label, d_val, Ns, inf_map in (
        ("2mat", 2, [2, 3, 4, 6, 8, 12], m2_inf),
        ("3mat", 3, [2, 3, 4, 6, 8], m3_inf),
    ):
        for Tv in (0.5, 1.0, 2.0, 4.0):
            pts = [fetch(d_val, N, Tv, 1.0, 1.0) for N in Ns]
            fit_E = _weighted_1overN2_fit(Ns, [p["E_UN_per_N2"] for p in pts], [p["E_UN_err_per_N2"] for p in pts])
            fit_RH = _weighted_1overN2_fit(Ns, [p["R_H"] for p in pts], [max(1e-4, 0.5 * p["E_UN_err_per_N2"] / max(0.5, p["R_H"])) for p in pts])
            eb = inf_map[Tv]["E_bounds"]
            rb = inf_map[Tv]["R_H_bounds"]
            e0_extrap = fit_E["quad_all"]["e0"]
            r0_extrap = fit_RH["quad_all"]["e0"]
            in_E_kms = bool(eb[0] - 0.05 <= e0_extrap <= eb[1] + 0.05)
            in_R_kms = bool(rb[0] - 0.05 <= r0_extrap <= rb[1] + 0.05)
            sweep1[dim_label].append({
                "T": Tv,
                "points": pts,
                "fit_E_over_N2": fit_E,
                "fit_RH": fit_RH,
                "planar_KMS_E_bounds": eb,
                "planar_KMS_RH_bounds": rb,
                "quad_E0_inside_KMS": in_E_kms,
                "quad_R0_inside_KMS": in_R_kms,
            })
            print(
                f"  [1/N^2 {dim_label} T={Tv}] quad_E0={e0_extrap:.4f} (KMS=[{eb[0]:.4f},{eb[1]:.4f}]) | "
                f"e1(N^0)={fit_E['quad_all']['e1']:.4f} | RH0={r0_extrap:.4f} (KMS=[{rb[0]:.4f},{rb[1]:.4f}])"
            )

    # Assemble Sweep 2: Hawking-Page & GWW Transition
    sweep2 = {"2mat": {}, "3mat": {}}
    for d_val, lbl, Ns in ((2, "2mat", (6, 8, 12)), (3, "3mat", (6, 8))):
        for N in Ns:
            curve = [fetch(d_val, N, T, 1.0, 1.0) for T in T_hp]
            pk = max(curve, key=lambda r: r["chi_P"])
            sweep2[lbl][f"N={N}"] = {
                "curve": curve,
                "Tc_peak_chiP": float(pk["T"]),
                "chiP_peak": float(pk["chi_P"]),
            }
            print(f"  [Hawking-Page {lbl} N={N}] Tc(chiP)={pk['T']:.2f}, chiP_max={pk['chi_P']:.3f}, P(0.25)={curve[0]['P_abs']:.3f} -> P(3.0)={curve[-1]['P_abs']:.3f}")

    # Assemble Sweep 3: Massless BFSS (m=0.0, d=3) vs Phase 5C planar m=0 KMS lower floor
    sweep3 = []
    for N in (4, 6, 8):
        for T in (1.0, 2.0):
            r = dict(fetch(3, N, T, 0.0, 1.0, track=True))
            eb_m0 = m3_m0_inf[T]["E_bounds"]
            r["planar_KMS_m0_E_bounds"] = eb_m0
            r["planar_KMS_m0_E_floor"] = float(eb_m0[0])
            sweep3.append(r)
            print(
                f"  [Massless BFSS m=0 N={N} T={T}] E/N2={r['E_UN_per_N2']:.4f}+-{r['E_UN_err_per_N2']:.4f} "
                f"(Planar_floor={eb_m0[0]:.3f}) x2={r['x2_UN_per_N2']:.3f} runaway={r['runaway_frac']:.3f}"
            )

    sweep1b = run_sweep1b_ungauged_vs_kms(sweep1)

    out = {
        "unit_tests": {"unit_test_6C_0": ut0, **uts},
        "sweep1_1overN2": sweep1,
        "sweep1b_ungauged_vs_kms": sweep1b,
        "sweep2_hawking_page": sweep2,
        "sweep3_massless_bfss": sweep3,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    s2_n12 = sweep2["2mat"]["N=12"]
    s1_t2 = next(x for x in sweep1["2mat"] if x["T"] == 2.0)
    s3_t2 = next(x for x in sweep1["3mat"] if x["T"] == 2.0)
    log_decision(
        "Phase6C",
        "Fourier-accelerated Finite-N HMC (N=2..12) + O(N) Polyakov Metropolis + 1/N^2 QG vs Planar KMS + Hawking-Page & m=0 BFSS",
        f"UT_ungauged={uts['unit_test_6C_1a_ungauged']['rel_err']:.4f}; UT_gauged={uts['unit_test_6C_1b_gauged']['rel_err']:.4f}; "
        f"2Mat_T2_E0={s1_t2['fit_E_over_N2']['quad_all']['e0']:.4f}(KMS={s1_t2['planar_KMS_E_bounds'][0]:.3f}-{s1_t2['planar_KMS_E_bounds'][1]:.3f}); "
        f"3Mat_T2_E0={s3_t2['fit_E_over_N2']['quad_all']['e0']:.4f}(KMS={s3_t2['planar_KMS_E_bounds'][0]:.3f}-{s3_t2['planar_KMS_E_bounds'][1]:.3f}); "
        f"HP_Tc_N12={s2_n12['Tc_peak_chiP']:.2f}",
        "VERIFIED",
        "Generate audited Phase 6 figures (fig17-fig19), update master_report.md & decisions.tsv, and commit Phase 6",
    )


if __name__ == "__main__":
    main()
