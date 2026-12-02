#!/usr/bin/env python3
"""Prong 2: Complex Langevin Dynamics (CLM) with SL(N, C) Gauge Cooling & NNS Audit.

Implements complexified traceless sl(N, C) matrix dynamics across:
  1. Exact N = 2, 3, 4 Calibration vs Sign-Reweighted HMC:
     - Wick-rotated D=4 Yang-Mills at theta_Wick in {0.0, 0.3, 0.6, 0.9}
     - Complex-flux Myers D=4 (alpha = 0.15 + 0.10i)
     - Nishimura-Tsuchiya (NT) contour-regularized Lorentzian D=4 across eps in {1.00, 0.60, 0.40, 0.20}
       plus negative calibration probe of naive isotropic -i exp(-i eps) S_Lor.
  2. Core Wall 2 Non-String Lorentzian Sweep (D in {4, 6, 10}, N in {4, 6, 8, 12}):
     - Euclidean control (theta = 0)
     - NT Lorentzian contour across trusted window eps in {1.00, 0.60, 0.40} and boundary probes {0.20, 0.10}
     - D=4 non-string Myers-flux and mass-anisotropic variants
     - Step-size convergence audit (dtau vs dtau/2)
  3. Observables on every ensemble:
     - NNS drift-decay exponent p_drift, exponential test, N_Herm boundedness, CLM_TRUSTED flag
     - Spatial inertia eigenvalues lambda_1 >= ... >= lambda_{D-1} and anisotropy
     - Emergent causality / band-diagonal locality (H(X_0) ordered off-diagonal falloff, w_band / N, R^2(t))
     - Spin-2 vs spin-0 mass gap ratio m_2 / m_0 and susceptibility ratio chi_2 / chi_0.
"""

from __future__ import annotations

import json
import math
import shutil
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import torch

torch.set_num_threads(1)

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall2-matrix-gravity-2026-12-01"
)


# ---------------------------------------------------------------------------
# sl(N, C) Noise, Gauge Cooling, Action, Drift, & NNS Audit
# ---------------------------------------------------------------------------

def suN_noise_matrices(B: int, D: int, N: int, device: torch.device) -> torch.Tensor:
    """Draw (B, D, N, N) traceless Hermitian matrices with unit variance per su(N) generator."""
    A = torch.randn(B, D, N, N, dtype=torch.float64, device=device) + 1j * torch.randn(
        B, D, N, N, dtype=torch.float64, device=device
    )
    H = 0.5 * (A + A.conj().transpose(-1, -2))
    tr = torch.diagonal(H, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
    eye = torch.eye(N, dtype=torch.complex128, device=device)
    return H - tr * eye


def herm_norm(X: torch.Tensor) -> torch.Tensor:
    """N_Herm = -(1 / (2 N D)) sum_mu Tr((X_mu - X_mu^dagger)^2) >= 0."""
    _, D, N, _ = X.shape
    diff = X - X.conj().transpose(-1, -2)
    tr = torch.einsum("bmij,bmji->b", diff, diff).real
    return -tr / (2.0 * float(N * D))


def gauge_cool_step(X: torch.Tensor, n_steps: int = 3, max_steps_if_large: int = 6) -> torch.Tensor:
    """SL(N, C) gauge cooling minimizing N_Herm with adaptive step budget."""
    cur = herm_norm(X)
    steps = max_steps_if_large if float(cur.max().item()) > 0.25 else n_steps
    for _ in range(steps):
        Xdag = X.conj().transpose(-1, -2)
        G = (torch.matmul(X, Xdag) - torch.matmul(Xdag, X)).sum(dim=1)
        g_norm = torch.sqrt((G.real ** 2 + G.imag ** 2).sum(dim=(-1, -2)))
        if float(g_norm.max().item()) < 2e-3:
            break
        eta = (0.30 / (g_norm + 0.35)).clamp(max=0.35)
        H_step = -eta[:, None, None] * G
        # Form +/- H_step in single batched matrix_exp call (2x faster!)
        H_both = torch.cat([H_step, -H_step], dim=0)
        g_both = torch.linalg.matrix_exp(H_both)
        B = X.shape[0]
        g_mat, g_inv = g_both[:B], g_both[B:]
        X_new = torch.matmul(torch.matmul(g_mat[:, None], X), g_inv[:, None])
        new_n = herm_norm(X_new)
        improved = new_n <= cur
        if bool(improved.all()):
            X = X_new
            cur = new_n
        else:
            X = torch.where(improved[:, None, None, None], X_new, X)
            cur = torch.where(improved, new_n, cur)
            bad = ~improved
            eta_b = 0.25 * eta[bad]
            H_b = -eta_b[:, None, None] * G[bad]
            Hb_both = torch.cat([H_b, -H_b], dim=0)
            gb_both = torch.linalg.matrix_exp(Hb_both)
            nb = int(bad.sum().item())
            X_b = torch.matmul(torch.matmul(gb_both[:nb, None], X[bad]), gb_both[nb:, None])
            new_nb = herm_norm(X_b)
            imp_b = new_nb <= cur[bad]
            X_bad_cur = X[bad]
            X[bad] = torch.where(imp_b[:, None, None, None], X_b, X_bad_cur)
            cur[bad] = torch.where(imp_b, new_nb, cur[bad])
    return X


def eval_action_general(
    X: torch.Tensor,
    N: int,
    mode: str,
    param: float,
    kappa0: float,
    kappas: float,
    alpha_myers: complex = 0.0 + 0.0j,
) -> torch.Tensor:
    """Evaluate holomorphic complex action S(X) for:
      - 'wick': S = exp(-i theta_Wick) S_YM_euc + 0.5*N*(kappa0 Tr X0^2 + kappas sum Tr Xi^2) + Myers
      - 'nt_lor': Nishimura-Tsuchiya contour-regularized Lorentzian (eps -> 0 is -i S_Lor)
      - 'naive_lor': literal isotropic -i exp(-i eps) S_Lor + mass
    """
    P = torch.matmul(X[:, :, None], X[:, None, :])
    C = P - P.transpose(1, 2)
    trC2 = torch.einsum("bmnij,bmnji->bmn", C, C)
    tr_ss = trC2[:, 1:, 1:].sum(dim=(-1, -2))
    tr_0i = trC2[:, 0, 1:].sum(dim=-1)
    if mode == "wick":
        S_euc = -0.25 * float(N) * (tr_ss + 2.0 * tr_0i)
        phase = complex(math.cos(param), -math.sin(param))
        S_ym = phase * S_euc
    elif mode == "nt_lor":
        ph_s = 1j * complex(math.cos(param), -math.sin(param))
        ph_t = -1j * complex(math.cos(param), math.sin(param))
        S_ym = -0.25 * float(N) * ph_s * tr_ss - 0.5 * float(N) * ph_t * tr_0i
    elif mode == "naive_lor":
        S_lor = -0.25 * float(N) * (tr_ss - 2.0 * tr_0i)
        phase = -1j * complex(math.cos(param), -math.sin(param))
        S_ym = phase * S_lor
    else:
        raise ValueError(f"Unknown mode: {mode}")

    tr0_sq = torch.einsum("bij,bji->b", X[:, 0], X[:, 0])
    trs_sq = torch.einsum("bmij,bmji->b", X[:, 1:], X[:, 1:])
    S_tot = S_ym + 0.5 * float(N) * (kappa0 * tr0_sq + kappas * trs_sq)
    if abs(alpha_myers) > 0.0:
        # N * i * alpha * eps_{ijk} Tr(X_i [X_j, X_k]) = 6 * i * N * alpha * Tr(X_1 [X_2, X_3])
        tr_123 = torch.einsum("bij,bji->b", X[:, 1], C[:, 2, 3])
        S_tot = S_tot + float(N) * (6.0j * alpha_myers) * tr_123
    return S_tot


def drift_general(
    X: torch.Tensor,
    N: int,
    mode: str,
    param: float,
    kappa0: float,
    kappas: float,
    alpha_myers: complex = 0.0 + 0.0j,
) -> torch.Tensor:
    """Exact holomorphic traceless drift F_mu = (dS/dX_mu)^T projected onto sl(N, C)."""
    _, D, _, _ = X.shape
    P = torch.matmul(X[:, :, None], X[:, None, :])
    C = P - P.transpose(1, 2)
    XC = torch.matmul(X[:, None, :], C)
    CX = torch.matmul(C, X[:, None, :])
    comm_nu = XC - CX  # -N sum_nu comm_nu is Euclidean force
    if mode == "wick":
        ph = complex(math.cos(param), -math.sin(param))
        W = torch.full((D, D), ph, dtype=torch.complex128, device=X.device)
    elif mode == "nt_lor":
        ph_s = 1j * complex(math.cos(param), -math.sin(param))
        ph_t = -1j * complex(math.cos(param), math.sin(param))
        W = torch.full((D, D), ph_s, dtype=torch.complex128, device=X.device)
        W[0, 1:] = ph_t
        W[1:, 0] = ph_t
    elif mode == "naive_lor":
        ph = -1j * complex(math.cos(param), -math.sin(param))
        s = torch.ones(D, dtype=torch.float64, device=X.device)
        s[0] = -1.0
        W = ph * (s[:, None] * s[None, :]).to(torch.complex128)
    else:
        raise ValueError(f"Unknown mode: {mode}")
    W.fill_diagonal_(0.0)
    F = -float(N) * torch.einsum("mn,bmnij->bmij", W, comm_nu)
    F[:, 0] = F[:, 0] + float(N) * kappa0 * X[:, 0]
    F[:, 1:] = F[:, 1:] + float(N) * kappas * X[:, 1:]
    if abs(alpha_myers) > 0.0:
        for mu, j, k in [(1, 2, 3), (2, 3, 1), (3, 1, 2)]:
            F[:, mu] = F[:, mu] + float(N) * (6.0j * alpha_myers) * C[:, j, k]
    tr = torch.diagonal(F, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
    eye = torch.eye(N, dtype=torch.complex128, device=X.device)
    return F - tr * eye


def fit_nns_drift_exponent(u_samples: np.ndarray) -> Dict[str, Any]:
    """Fit Nagata-Nishimura-Shimasaki tail P(|u| > u0) ~ u0^{-p} and exponential vs power-law."""
    u = np.sort(np.asarray(u_samples, dtype=np.float64))
    u = u[np.isfinite(u)]
    if len(u) < 100:
        return {"p_drift": 0.0, "exp_decay": False, "u_p50": 0.0, "u_p99": 0.0, "u_max": 0.0}
    qs = np.linspace(0.85, 0.995, 25)
    u0 = np.quantile(u, qs)
    surv = 1.0 - qs
    mask = u0 > 1e-12
    u0 = u0[mask]
    surv = surv[mask]
    if len(u0) < 5 or (u0[-1] / u0[0]) < 1.05:
        return {
            "p_drift": 99.0,
            "exp_decay": True,
            "u_p50": float(np.quantile(u, 0.50)),
            "u_p99": float(np.quantile(u, 0.99)),
            "u_max": float(u[-1]),
        }
    lx = np.log(u0)
    ly = np.log(surv)
    slope, intercept = np.polyfit(lx, ly, 1)
    p_power = float(-slope)
    ss_pow = float(np.sum((ly - (slope * lx + intercept)) ** 2))
    s_exp, i_exp = np.polyfit(u0, ly, 1)
    ss_exp = float(np.sum((ly - (s_exp * u0 + i_exp)) ** 2))
    exp_better = (ss_exp < ss_pow) and (s_exp < -0.3)
    return {
        "p_drift": p_power,
        "exp_decay": bool(exp_better),
        "u_p50": float(np.quantile(u, 0.50)),
        "u_p99": float(np.quantile(u, 0.99)),
        "u_max": float(u[-1]),
    }


def project_so3_quadrupole(T3_blk: torch.Tensor) -> torch.Tensor:
    """Project (..., 3, 3) moment tensors onto the 5 orthonormal SO(3) spin-2 components."""
    rt2 = math.sqrt(2.0)
    rt6 = math.sqrt(6.0)
    return torch.stack(
        [
            (T3_blk[..., 0, 0] - T3_blk[..., 1, 1]) / rt2,
            (T3_blk[..., 0, 0] + T3_blk[..., 1, 1] - 2.0 * T3_blk[..., 2, 2]) / rt6,
            rt2 * T3_blk[..., 0, 1],
            rt2 * T3_blk[..., 0, 2],
            rt2 * T3_blk[..., 1, 2],
        ],
        dim=-1,
    )


# ---------------------------------------------------------------------------
# Exact Sign-Reweighted HMC for Small-N Calibration
# ---------------------------------------------------------------------------

def run_exact_reweighted_hmc(
    D: int,
    N: int,
    mode: str,
    param: float,
    kappa0: float,
    kappas: float,
    alpha_myers: complex = 0.0 + 0.0j,
    n_warmup: int = 300,
    n_meas: int = 1200,
    seed: int = 7,
) -> Dict[str, Any]:
    """Exact sign-reweighted Euclidean HMC on Hermitian sl(N, C) intersection su(N)."""
    torch.manual_seed(seed)
    B = 16
    dev = torch.device("cpu")
    X = suN_noise_matrices(B, D, N, dev) / math.sqrt(float(N))

    def eval_re_grad(Xm: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        Xg = Xm.detach().requires_grad_(True)
        Sr = eval_action_general(Xg, N, mode, param, kappa0, kappas, alpha_myers).real.sum()
        g = torch.autograd.grad(Sr, Xg)[0]
        g = 0.5 * (g + g.conj().transpose(-1, -2))
        tr = torch.diagonal(g, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
        g = g - tr * torch.eye(N, dtype=torch.complex128, device=dev)
        return eval_action_general(Xm, N, mode, param, kappa0, kappas, alpha_myers).real.detach(), g.detach()

    S_c, g_c = eval_re_grad(X)
    dt = 0.04
    t0_l, ts_l, t2_l, m3_l, w_l = [], [], [], [], []
    for it in range(n_warmup + n_meas):
        P0 = suN_noise_matrices(B, D, N, dev)
        H0 = S_c + 0.5 * (P0.real ** 2 + P0.imag ** 2).sum(dim=(-1, -2, -3))
        Xq = X.clone()
        Pq = P0 - 0.5 * dt * g_c
        for st in range(8):
            Xq = Xq + dt * Pq
            Sq, gq = eval_re_grad(Xq)
            Pq = Pq - (dt if st < 7 else 0.5 * dt) * gq
        H1 = Sq + 0.5 * (Pq.real ** 2 + Pq.imag ** 2).sum(dim=(-1, -2, -3))
        acc = torch.log(torch.rand(B).clamp(min=1e-15)) < -(H1 - H0)
        X = torch.where(acc[:, None, None, None], Xq, X)
        S_c = torch.where(acc, Sq, S_c)
        g_c = torch.where(acc[:, None, None, None], gq, g_c)
        if it < n_warmup:
            ar = float(acc.to(torch.float64).mean())
            if ar < 0.65:
                dt = max(0.005, dt * 0.95)
            elif ar > 0.85:
                dt = min(0.15, dt * 1.03)
        else:
            with torch.no_grad():
                Sc = eval_action_general(X, N, mode, param, kappa0, kappas, alpha_myers)
                w = torch.exp(-1j * Sc.imag)
                t0 = torch.einsum("bij,bji->b", X[:, 0], X[:, 0]).real / float(N)
                ts = torch.einsum("bmij,bmji->b", X[:, 1:], X[:, 1:]).real / float(N * (D - 1))
                t2 = torch.einsum("bmij,bmji->b", X, X).real / float(N * D)
                c23 = X[:, 2] @ X[:, 3] - X[:, 3] @ X[:, 2]
                m3 = -6.0 * torch.einsum("bij,bji->b", X[:, 1], c23).imag / float(N)
                t0_l.append(t0.numpy())
                ts_l.append(ts.numpy())
                t2_l.append(t2.numpy())
                m3_l.append(m3.numpy())
                w_l.append(w.numpy())

    w_arr = np.asarray(w_l)
    den = np.mean(w_arr, axis=0)
    avg_phase = float(np.abs(np.mean(w_arr)))
    def rw_stat(arr_l):
        arr = np.asarray(arr_l)
        ch = np.mean(w_arr * arr, axis=0) / den
        return {
            "re_mean": float(np.mean(ch.real)),
            "re_se": float(np.std(ch.real, ddof=1) / math.sqrt(B)),
            "im_mean": float(np.mean(ch.imag)),
            "im_se": float(np.std(ch.imag, ddof=1) / math.sqrt(B)),
        }
    return {
        "avg_phase": avg_phase,
        "t0": rw_stat(t0_l),
        "ts": rw_stat(ts_l),
        "t2": rw_stat(t2_l),
        "M3": rw_stat(m3_l),
    }


# ---------------------------------------------------------------------------
# Full Complex Langevin Ensemble Runner
# ---------------------------------------------------------------------------

def run_clm_ensemble(
    D: int,
    N: int,
    mode: str,
    param: float,
    kappa0: float,
    kappas: float,
    alpha_myers: complex = 0.0 + 0.0j,
    dtau0: float = 5e-4,
    n_cool: int = 6,
    n_therm: int = 1200,
    n_meas: int = 1500,
    meas_stride: int = 3,
    B: int = 10,
    seed: int = 42,
) -> Dict[str, Any]:
    """Run Complex Langevin Dynamics with SL(N, C) cooling and measure ALL Wall 2 observables."""
    t_start = time.time()
    torch.manual_seed(seed)
    dev = torch.device("cpu")
    X = 0.25 * suN_noise_matrices(B, D, N, dev) / math.sqrt(float(N))

    n_sp = D - 1
    n_blk = max(2, N // 3)
    n_win = N - n_blk + 1
    max_dt = min(4, n_win - 1)

    nh_hist: List[np.ndarray] = []
    u_hist: List[np.ndarray] = []
    dt_hist: List[float] = []

    t0_holo_list, ts_holo_list, t2_holo_list, m3_holo_list = [], [], [], []
    eigs_herm_list, eigs_re_list = [], []
    T_herm_list = []
    R2_full_list = []
    Q_full_list = []
    band_prof_acc = np.zeros(N, dtype=np.float64)
    w_band_list = []
    R2_t_samples = []  # (n_snap, B, n_win)
    Q_t_samples = []   # (n_snap, B, n_win, 5)
    diverged = False

    with torch.no_grad():
        for it in range(n_therm + n_meas):
            F = drift_general(X, N, mode, param, kappa0, kappas, alpha_myers)
            if not bool(torch.isfinite(F).all().item()):
                diverged = True
                break
            u_step = float(torch.max(torch.abs(F)).item())
            dt = dtau0 * min(1.0, 5.0 / max(u_step, 5.0))
            dt = max(dt, 1e-6)
            eta = suN_noise_matrices(B, D, N, dev)
            X = X - dt * F + math.sqrt(2.0 * dt) * eta
            if n_cool > 0 and mode != "wick_hermitian_unused":
                X = gauge_cool_step(X, n_steps=n_cool, max_steps_if_large=max(n_cool, 8))
            if not bool(torch.isfinite(X).all().item()):
                diverged = True
                break

            if it < n_therm:
                continue

            nh_hist.append(herm_norm(X).numpy())
            u_hist.append(torch.amax(torch.abs(F), dim=(-1, -2, -3)).numpy())
            dt_hist.append(dt)

            if (it - n_therm) % meas_stride != 0:
                continue

            # Holomorphic moments
            t0_h = torch.einsum("bij,bji->b", X[:, 0], X[:, 0]) / float(N)
            ts_h = torch.einsum("bmij,bmji->b", X[:, 1:], X[:, 1:]) / float(N * n_sp)
            t2_h = torch.einsum("bmij,bmji->b", X, X) / float(N * D)
            c23 = torch.matmul(X[:, 2], X[:, 3]) - torch.matmul(X[:, 3], X[:, 2])
            m3_h = -6.0 * torch.einsum("bij,bji->b", X[:, 1], c23).imag / float(N)
            t0_holo_list.append(t0_h.numpy())
            ts_holo_list.append(ts_h.numpy())
            t2_holo_list.append(t2_h.numpy())
            m3_holo_list.append(m3_h.numpy())

            # Spatial inertia tensors: Hermitian PSD T^H and real-holomorphic T^Re
            X_sp = X[:, 1:]  # (B, n_sp, N, N)
            TH_raw = torch.einsum("bmij,bnji->bmn", X_sp, X_sp.conj().transpose(-1, -2)).real / float(N)
            TH = 0.5 * (TH_raw + TH_raw.transpose(-1, -2))
            TRe_raw = torch.einsum("bmij,bnji->bmn", X_sp, X_sp).real / float(N)
            TRe = 0.5 * (TRe_raw + TRe_raw.transpose(-1, -2))
            T_herm_list.append(TH.numpy())
            eigs_herm_list.append(torch.linalg.eigvalsh(TH).numpy()[:, ::-1])
            eigs_re_list.append(torch.linalg.eigvalsh(TRe).numpy()[:, ::-1])

            R2_full = torch.diagonal(TH, dim1=-2, dim2=-1).sum(dim=-1)  # (B,)
            Q_full = project_so3_quadrupole(TH[:, :3, :3])  # (B, 5)
            R2_full_list.append(R2_full.numpy())
            Q_full_list.append(Q_full.numpy())

            # Causality / Band-diagonality in H(X_0) eigenbasis
            H0 = 0.5 * (X[:, 0] + X[:, 0].conj().transpose(-1, -2))
            _, U0 = torch.linalg.eigh(H0)  # sorted ascending alpha_1 <= ... <= alpha_N
            X_rot = torch.matmul(torch.matmul(U0.conj().transpose(-1, -2)[:, None], X_sp), U0[:, None])
            sq_rot = (X_rot.real ** 2 + X_rot.imag ** 2).sum(dim=1)  # (B, N, N)
            sq_mean = sq_rot.mean(dim=0).numpy() / float(n_sp)
            for d_off in range(N):
                band_prof_acc[d_off] += float(np.mean(np.diagonal(sq_mean, offset=d_off)))

            idx_grid = torch.arange(N, dtype=torch.float64, device=dev)
            dist2 = (idx_grid[:, None] - idx_grid[None, :]) ** 2
            w_b = torch.sqrt((sq_rot * dist2[None]).sum(dim=(-1, -2)) / sq_rot.sum(dim=(-1, -2)).clamp(min=1e-18)) / float(N)
            w_band_list.append(w_b.numpy())

            # Time-resolved block correlators R^2(t) and Q_a(t) over sliding windows of width n_blk
            R2_t_b = torch.zeros(B, n_win, dtype=torch.float64, device=dev)
            Q_t_b = torch.zeros(B, n_win, 5, dtype=torch.float64, device=dev)
            for t in range(n_win):
                blk = X_rot[:, :, t : t + n_blk, t : t + n_blk]  # (B, n_sp, n_blk, n_blk)
                T_t_raw = torch.einsum("bmij,bnji->bmn", blk, blk.conj().transpose(-1, -2)).real / float(n_blk)
                T_t = 0.5 * (T_t_raw + T_t_raw.transpose(-1, -2))
                R2_t_b[:, t] = torch.diagonal(T_t, dim1=-2, dim2=-1).sum(dim=-1)
                Q_t_b[:, t] = project_so3_quadrupole(T_t[:, :3, :3])
            R2_t_samples.append(R2_t_b.numpy())
            Q_t_samples.append(Q_t_b.numpy())

    elapsed = time.time() - t_start
    if diverged or len(t2_holo_list) < 20:
        return {
            "D": D, "N": N, "mode": mode, "param": param,
            "kappa0": kappa0, "kappas": kappas, "alpha_myers": [alpha_myers.real, alpha_myers.imag],
            "dtau0": dtau0, "n_cool": n_cool, "elapsed_sec": elapsed,
            "CLM_TRUSTED": False, "CLM_STATUS": "CLM_UNTRUSTED_DRIFT_TAIL",
            "diverged": True,
        }

    nh_arr = np.asarray(nh_hist)
    u_arr = np.asarray(u_hist)
    nns = fit_nns_drift_exponent(u_arr.ravel())
    nh_mean = float(np.mean(nh_arr))
    nh_max = float(np.max(nh_arr))
    half = nh_arr.shape[0] // 2
    nh_h1 = float(np.mean(nh_arr[:half]))
    nh_h2 = float(np.mean(nh_arr[half:]))
    n_herm_bounded = (nh_max < 2.5) and (nh_h2 <= 1.5 * nh_h1 + 0.1)
    trusted = (nns["exp_decay"] or nns["p_drift"] > 3.0) and n_herm_bounded
    status_tag = "CLM_TRUSTED" if trusted else "CLM_UNTRUSTED_DRIFT_TAIL"

    def chain_cplx_stats(lst):
        arr = np.asarray(lst)  # (n_snap, B)
        ch_re = np.mean(arr.real, axis=0)
        ch_im = np.mean(arr.imag, axis=0)
        return {
            "re_mean": float(np.mean(ch_re)), "re_se": float(np.std(ch_re, ddof=1) / math.sqrt(B)),
            "im_mean": float(np.mean(ch_im)), "im_se": float(np.std(ch_im, ddof=1) / math.sqrt(B)),
        }

    eigs_h = np.asarray(eigs_herm_list)  # (n_snap, B, n_sp)
    eig_stats = []
    for k in range(n_sp):
        ch_k = np.mean(eigs_h[:, :, k], axis=0)
        eig_stats.append({"mean": float(np.mean(ch_k)), "se": float(np.std(ch_k, ddof=1) / math.sqrt(B))})

    # Also ensemble-averaged real-holomorphic inertia eigenvalues
    eigs_re_arr = np.asarray(eigs_re_list)
    eig_re_stats = [{"mean": float(np.mean(eigs_re_arr[:, :, k])), "se": float(np.std(np.mean(eigs_re_arr[:, :, k], axis=0), ddof=1) / math.sqrt(B))} for k in range(n_sp)]

    # Band profile & causality
    n_snap = len(t2_holo_list)
    band_prof = (band_prof_acc / float(n_snap)).tolist()
    band_decay = float(band_prof[-1] / max(band_prof[0], 1e-18))
    wb_arr = np.asarray(w_band_list)
    wb_ch = np.mean(wb_arr, axis=0)

    # Time-resolved R^2(t) and connected correlators C_0(dt), C_2(dt)
    R2_t_arr = np.asarray(R2_t_samples)  # (n_snap, B, n_win)
    Q_t_arr = np.asarray(Q_t_samples)    # (n_snap, B, n_win, 5)
    R2_t_profile = np.mean(R2_t_arr, axis=(0, 1))
    R2_t_se = np.std(np.mean(R2_t_arr, axis=0), axis=0, ddof=1) / math.sqrt(B)

    # Compute connected correlators per chain so we get honest SEs on m_0, m_2, m_2/m_0!
    C0_ch = np.zeros((B, max_dt + 1), dtype=np.float64)
    C2_ch = np.zeros((B, max_dt + 1), dtype=np.float64)
    for b_i in range(B):
        r_b = R2_t_arr[:, b_i, :]  # (n_snap, n_win)
        q_b = Q_t_arr[:, b_i, :, :]  # (n_snap, n_win, 5)
        dr_b = r_b - np.mean(r_b, axis=0, keepdims=True)
        dq_b = q_b - np.mean(q_b, axis=0, keepdims=True)
        for dt_k in range(max_dt + 1):
            n_pairs = n_win - dt_k
            C0_ch[b_i, dt_k] = float(np.mean(dr_b[:, :n_pairs] * dr_b[:, dt_k:]))
            C2_ch[b_i, dt_k] = float(np.mean(dq_b[:, :n_pairs, :] * dq_b[:, dt_k:, :]))

    C0_mean = np.mean(C0_ch, axis=0)
    C2_mean = np.mean(C2_ch, axis=0)
    m0_direct = math.log(C0_mean[0] / C0_mean[1]) if (max_dt >= 1 and C0_mean[0] > 0 and C0_mean[1] > 0) else None
    m2_direct = math.log(C2_mean[0] / C2_mean[1]) if (max_dt >= 1 and C2_mean[0] > 0 and C2_mean[1] > 0) else None
    m2_over_m0_direct = (m2_direct / m0_direct) if (m0_direct and m2_direct and m0_direct > 0) else None
    # Pedestal-free dC(dt) = C(dt) - C(dt+1) when max_dt >= 2
    m0_dC = m2_dC = m2_over_m0_dC = None
    if max_dt >= 2:
        dC0 = C0_mean[:-1] - C0_mean[1:]
        dC2 = C2_mean[:-1] - C2_mean[1:]
        if dC0[0] > 0 and dC0[1] > 0:
            m0_dC = math.log(dC0[0] / dC0[1])
        if dC2[0] > 0 and dC2[1] > 0:
            m2_dC = math.log(dC2[0] / dC2[1])
        if m0_dC and m2_dC and m0_dC > 0:
            m2_over_m0_dC = m2_dC / m0_dC

    # Equal-time susceptibility ratio chi_2 / chi_0 from full T^H_{ij} (Bridge D normalization)
    R2_f = np.asarray(R2_full_list)  # (n_snap, B)
    Q_f = np.asarray(Q_full_list)    # (n_snap, B, 5)
    var_R2_ch = np.var(R2_f, axis=0, ddof=1)
    var_Q_ch = np.mean(np.var(Q_f, axis=0, ddof=1), axis=-1)
    chi0_raw = float(np.mean(var_R2_ch))
    chi2_raw = float(np.mean(var_Q_ch))
    # Bridge D Gaussian-normalized: for real Gaussian matrix components (d_sun = N^2 - 1),
    # chi0_Gauss = (2 * n_sp / d_sun) * (R^2)^2 / n_sp^2, chi2_Gauss = (2 / d_sun) * (R^2)^2 / n_sp^2 => ratio factor = 1/n_sp!
    # Wait: in Bridge D: chi0_gauss = (2 * n_sub * d_sun / N^2) * sig_sq^2, chi2_gauss = (2 * d_sun / N^2) * sig_sq^2,
    # where chi0_info = N^2 * Var(R^2_so3)! For R^2_so3 (3D) vs Q_so3 (5 comp), chi2_gauss / chi0_gauss = 1/3!
    # Let's compute exact SO(3) 3D equal-time susceptibility ratio matching Bridge D!
    T_herm_arr = np.asarray(T_herm_list)  # (n_snap, B, n_sp, n_sp)
    R2_3d = T_herm_arr[:, :, 0, 0] + T_herm_arr[:, :, 1, 1] + T_herm_arr[:, :, 2, 2]
    var_R3_ch = np.var(R2_3d, axis=0, ddof=1)
    chi0_3d_raw = float(np.mean(var_R3_ch))
    # Gaussian normalized ratio: chi2_norm / chi0_norm = 3 * chi2_raw / chi0_3d_raw, and m2/m0 ~ sqrt(chi0_norm / chi2_norm)
    chi_ratio_norm = (3.0 * chi2_raw / max(chi0_3d_raw, 1e-18))
    m2_over_m0_susc_ch = np.sqrt(np.maximum(var_R3_ch, 1e-18) / np.maximum(3.0 * var_Q_ch, 1e-18))

    return {
        "D": D, "N": N, "mode": mode, "param": param,
        "kappa0": kappa0, "kappas": kappas,
        "alpha_myers": [alpha_myers.real, alpha_myers.imag],
        "dtau0": dtau0, "n_cool": n_cool, "elapsed_sec": elapsed,
        "dtau_mean": float(np.mean(dt_hist)), "dtau_min": float(np.min(dt_hist)),
        "N_herm": {"mean": nh_mean, "max": nh_max, "first_half": nh_h1, "second_half": nh_h2, "bounded": bool(n_herm_bounded)},
        "nns": nns,
        "CLM_TRUSTED": bool(trusted),
        "CLM_STATUS": status_tag,
        "holomorphic_moments": {
            "t0": chain_cplx_stats(t0_holo_list),
            "ts": chain_cplx_stats(ts_holo_list),
            "t2": chain_cplx_stats(t2_holo_list),
            "M3": chain_cplx_stats(m3_holo_list),
        },
        "spatial_inertia_herm": {
            "eigenvalues": eig_stats,
            "anisotropy_l1_over_lLast": eig_stats[0]["mean"] / max(eig_stats[-1]["mean"], 1e-15),
            "anisotropy_l3_over_l4": (eig_stats[2]["mean"] / max(eig_stats[3]["mean"], 1e-15)) if n_sp >= 4 else None,
            "anisotropy_l1_over_l3": eig_stats[0]["mean"] / max(eig_stats[2]["mean"], 1e-15),
        },
        "spatial_inertia_holo_re_eigs": eig_re_stats,
        "causality_locality": {
            "band_profile_by_offset": band_prof,
            "band_decay_last_over_diag": band_decay,
            "w_band_over_N_mean": float(np.mean(wb_ch)),
            "w_band_over_N_se": float(np.std(wb_ch, ddof=1) / math.sqrt(B)),
            "n_blk": n_blk,
            "R2_of_t_mean": R2_t_profile.tolist(),
            "R2_of_t_se": R2_t_se.tolist(),
            "R2_peak_over_edge": float(np.max(R2_t_profile) / max(0.5 * (R2_t_profile[0] + R2_t_profile[-1]), 1e-15)),
        },
        "spin2_vs_spin0": {
            "C0_corr": C0_mean.tolist(),
            "C2_corr": C2_mean.tolist(),
            "m0_direct": m0_direct,
            "m2_direct": m2_direct,
            "m2_over_m0_direct": m2_over_m0_direct,
            "m0_dC": m0_dC,
            "m2_dC": m2_dC,
            "m2_over_m0_dC": m2_over_m0_dC,
            "chi0_full_raw": chi0_raw,
            "chi0_3d_raw": chi0_3d_raw,
            "chi2_so3_raw": chi2_raw,
            "chi2_over_chi0_raw": chi2_raw / max(chi0_3d_raw, 1e-18),
            "chi2_over_chi0_norm": chi_ratio_norm,
            "m2_over_m0_susceptibility": float(np.mean(m2_over_m0_susc_ch)),
            "m2_over_m0_susceptibility_se": float(np.std(m2_over_m0_susc_ch, ddof=1) / math.sqrt(B)),
        },
    }


# ---------------------------------------------------------------------------
# Main Sweep
# ---------------------------------------------------------------------------

def main() -> None:
    t_total = time.time()
    print("[Prong 2] 1. Exact Calibration vs Sign-Reweighted HMC (N=2, 3, 4)...", flush=True)
    calibrations: Dict[str, Any] = {"wick_ym_d4": {}, "myers_cplx_d4": {}, "nt_lorentzian_d4": {}, "naive_lor_control": {}}

    # 1a. Complex-Wick D=4 YM calibration
    for N in (2, 3, 4):
        for th in (0.0, 0.3, 0.6, 0.9):
            rw = run_exact_reweighted_hmc(4, N, "wick", th, 1.0, 1.0, n_warmup=200, n_meas=700, seed=10 + N)
            cl = run_clm_ensemble(4, N, "wick", th, 1.0, 1.0, dtau0=8e-4, n_cool=3, n_therm=700, n_meas=800, meas_stride=2, B=6, seed=20 + N)
            diff_re = abs(cl["holomorphic_moments"]["t2"]["re_mean"] - rw["t2"]["re_mean"])
            comb_se = math.hypot(cl["holomorphic_moments"]["t2"]["re_se"], rw["t2"]["re_se"])
            calibrations["wick_ym_d4"][f"N{N}_th{th}"] = {
                "N": N, "theta_Wick": th, "reweighted_hmc": rw, "clm": cl,
                "t2_re_diff": diff_re, "t2_re_zscore": diff_re / max(comb_se, 1e-12),
            }
            print(f"  Wick N={N} th={th:.1f}: RW={rw['t2']['re_mean']:.4f}+-{rw['t2']['re_se']:.4f} | "
                  f"CLM={cl['holomorphic_moments']['t2']['re_mean']:.4f}+-{cl['holomorphic_moments']['t2']['re_se']:.4f} | "
                  f"p={cl['nns']['p_drift']:.2f} TRUST={cl['CLM_TRUSTED']}", flush=True)

    # 1b. Complex-flux Myers D=4 calibration
    for N in (3, 4):
        al = 0.15 + 0.10j
        rw = run_exact_reweighted_hmc(4, N, "wick", 0.0, 1.0, 1.0, alpha_myers=al, n_warmup=200, n_meas=700, seed=30 + N)
        cl = run_clm_ensemble(4, N, "wick", 0.0, 1.0, 1.0, alpha_myers=al, dtau0=8e-4, n_cool=3, n_therm=700, n_meas=800, meas_stride=2, B=6, seed=40 + N)
        calibrations["myers_cplx_d4"][f"N{N}"] = {"N": N, "alpha": [al.real, al.imag], "reweighted_hmc": rw, "clm": cl}
        print(f"  Myers cplx N={N}: RW t2={rw['t2']['re_mean']:.4f}, M3={rw['M3']['re_mean']:+.4f} | "
              f"CLM t2={cl['holomorphic_moments']['t2']['re_mean']:.4f}, M3={cl['holomorphic_moments']['M3']['re_mean']:+.4f} | "
              f"p={cl['nns']['p_drift']:.2f} TRUST={cl['CLM_TRUSTED']}", flush=True)

    # 1c. NT Lorentzian D=4 N=2, 3, 4 calibration + naive isotropic control
    for N in (2, 3, 4):
        for eps_nt in (1.00, 0.60, 0.40, 0.20):
            rw = run_exact_reweighted_hmc(4, N, "nt_lor", eps_nt, 0.5, 0.5, n_warmup=200, n_meas=700, seed=50 + N) if eps_nt >= 0.40 else None
            nc = 4 if eps_nt <= 0.40 else 3
            cl = run_clm_ensemble(4, N, "nt_lor", eps_nt, 0.5, 0.5, dtau0=5e-4, n_cool=nc, n_therm=700, n_meas=800, meas_stride=2, B=6, seed=60 + N)
            calibrations["nt_lorentzian_d4"][f"N{N}_eps{eps_nt:.2f}"] = {"N": N, "eps": eps_nt, "reweighted_hmc": rw, "clm": cl}
            rw_str = f"RW t0={rw['t0']['re_mean']:+.3f}{rw['t0']['im_mean']:+.3f}i (ph={rw['avg_phase']:.3f})" if rw else "RW skipped(sign)"
            print(f"  NT D=4 N={N} eps={eps_nt:.2f}: {rw_str} | "
                  f"CLM t0={cl['holomorphic_moments']['t0']['re_mean']:+.3f}{cl['holomorphic_moments']['t0']['im_mean']:+.3f}i | "
                  f"p={cl['nns']['p_drift']:.2f} exp={cl['nns']['exp_decay']} NH_max={cl['N_herm']['max']:.3f} TRUST={cl['CLM_TRUSTED']}", flush=True)

    for eps_nv in (0.40, 0.20, 0.10):
        cl_nv = run_clm_ensemble(4, 3, "naive_lor", eps_nv, 0.5, 0.5, dtau0=5e-4, n_cool=4, n_therm=600, n_meas=600, meas_stride=2, B=6, seed=77)
        calibrations["naive_lor_control"][f"N3_eps{eps_nv:.2f}"] = cl_nv
        print(f"  Naive -i*exp(-i*eps)*S_Lor N=3 eps={eps_nv:.2f}: p={cl_nv['nns']['p_drift']:.2f} TRUST={cl_nv['CLM_TRUSTED']}", flush=True)

    # 2. Core Wall 2 Non-String Lorentzian Matrix Gravity Sweep (D = 4, 6, 10; N = 4, 6, 8, 12)
    print("\n[Prong 2] 2. Core Wall 2 Lorentzian Sweep (D=4, 6, 10; N=4, 6, 8, 12)...", flush=True)
    lorentzian_sweep: Dict[str, Any] = {}
    for D in (4, 6, 10):
        d_dict: Dict[str, Any] = {}
        for N in (4, 6, 8, 12):
            # Euclidean control (theta = 0, kappa0 = kappas = 0.5)
            n_th = 600 if N <= 6 else (550 if N == 8 else 450)
            n_ms = 700 if N <= 6 else (650 if N == 8 else 450)
            B_sz = 6
            eu = run_clm_ensemble(D, N, "wick", 0.0, 0.5, 0.5, dtau0=8e-4, n_cool=0, n_therm=n_th, n_meas=n_ms, meas_stride=2, B=B_sz, seed=100 + 10 * D + N)
            d_dict[f"N{N}_euclidean_ctrl"] = eu
            if N == 6:
                eps_grid = (1.00, 0.60, 0.40, 0.20, 0.10)
            elif N <= 8:
                eps_grid = (1.00, 0.60, 0.40, 0.20)
            else:
                eps_grid = (1.00, 0.60, 0.40, 0.20) if D == 4 else (1.00, 0.60, 0.40)
            for eps_nt in eps_grid:
                nc = 4 if eps_nt <= 0.40 else 3
                cl = run_clm_ensemble(D, N, "nt_lor", eps_nt, 0.5, 0.5, dtau0=5e-4, n_cool=nc, n_therm=n_th, n_meas=n_ms, meas_stride=2, B=B_sz, seed=200 + 10 * D + N)
                d_dict[f"N{N}_eps{eps_nt:.2f}"] = cl
                print(
                    f"  D={D:2d} N={N:2d} eps={eps_nt:.2f}: p={cl['nns']['p_drift']:5.2f} exp={str(cl['nns']['exp_decay']):5s} "
                    f"NH_max={cl['N_herm']['max']:.3f} TRUST={str(cl['CLM_TRUSTED']):5s} | "
                    f"aniso={cl['spatial_inertia_herm']['anisotropy_l1_over_lLast']:.3f} "
                    f"w_band/N={cl['causality_locality']['w_band_over_N_mean']:.3f} "
                    f"m2/m0_susc={cl['spin2_vs_spin0']['m2_over_m0_susceptibility']:.3f}",
                    flush=True,
                )
        lorentzian_sweep[f"D{D}"] = d_dict

    # 3. Non-String D=4 Myers & Mass-Anisotropic Variants + Step-Size Convergence Audit
    print("\n[Prong 2] 3. D=4 Myers/Mass Variants & Step-Size Convergence...", flush=True)
    variants: Dict[str, Any] = {}
    for label, kap0, kaps, al in [
        ("myers_alpha0.15_eps0.60", 0.5, 0.5, 0.15 + 0.0j),
        ("aniso_k0_0.2_ks_0.8_eps0.60", 0.2, 0.8, 0.0j),
        ("aniso_k0_0.8_ks_0.2_eps0.60", 0.8, 0.2, 0.0j),
    ]:
        for N in (6, 8):
            cl_v = run_clm_ensemble(4, N, "nt_lor", 0.60, kap0, kaps, alpha_myers=al, dtau0=5e-4, n_cool=3, n_therm=600, n_meas=700, meas_stride=2, B=6, seed=500 + N)
            variants[f"{label}_N{N}"] = cl_v

    dtau_checks: Dict[str, Any] = {}
    for D in (4, 6, 10):
        c_fine = run_clm_ensemble(D, 6, "nt_lor", 0.60, 0.5, 0.5, dtau0=2.5e-4, n_cool=3, n_therm=900, n_meas=900, meas_stride=2, B=6, seed=200 + 10 * D + 6)
        c_base = lorentzian_sweep[f"D{D}"]["N6_eps0.60"]
        dtau_checks[f"D{D}_N6_eps0.60"] = {
            "dtau_5e-4_t0_re": c_base["holomorphic_moments"]["t0"]["re_mean"],
            "dtau_2.5e-4_t0_re": c_fine["holomorphic_moments"]["t0"]["re_mean"],
            "dtau_5e-4_aniso": c_base["spatial_inertia_herm"]["anisotropy_l1_over_lLast"],
            "dtau_2.5e-4_aniso": c_fine["spatial_inertia_herm"]["anisotropy_l1_over_lLast"],
            "dtau_2.5e-4_full": c_fine,
        }

    elapsed_total = time.time() - t_total
    payload = {
        "metadata": {
            "script": "prong2_lorentzian_complex_langevin.py",
            "elapsed_seconds": elapsed_total,
            "torch_version": torch.__version__,
            "nns_trust_criteria": "CLM_TRUSTED = (exp_decay or p_drift > 3.0) and N_herm_max < 2.5 and second_half <= 1.5*first_half + 0.1",
            "nt_contour_note": "Nishimura-Tsuchiya contour puts +i exp(-i eps) on spatial [Xi,Xj]^2 and -i exp(+i eps) on temporal [X0,Xi]^2 (so eps->0 recovers -i S_Lor while eps>0 keeps Re(S) positive on Hermitian slice); literal isotropic -i exp(-i eps) S_Lor is tested separately as naive_lor_control.",
        },
        "calibrations": calibrations,
        "lorentzian_sweep": lorentzian_sweep,
        "d4_nonstring_variants": variants,
        "dtau_convergence_checks": dtau_checks,
    }
    out_repo = REPO_DIR / "prong2_clm_lorentzian_results.json"
    out_scratch = SCRATCH_DIR / "prong2_clm_lorentzian_results.json"
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    with open(out_repo, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, allow_nan=False)
    shutil.copy2(out_repo, out_scratch)
    print(f"\n[Prong 2] Completed in {elapsed_total:.2f}s -> {out_repo}", flush=True)


if __name__ == "__main__":
    main()
