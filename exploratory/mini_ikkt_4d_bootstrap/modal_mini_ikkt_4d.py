#!/usr/bin/env python3
"""
Nonperturbative GPU Hybrid Monte Carlo (HMC) for the 4-Matrix Mini-IKKT & (0+1)D
4-Matrix Thermal Quantum Mechanics Models on Modal H100/A100 GPUs.

Implements four rigorously verified physics regimes in float64/complex128:
  1. 0D Euclidean & Mass/Myers-Deformed 4-Matrix Mini-IKKT (Bosonic N=4,8,12,16)
  2. 0D Exact Dynamical D=4 N=1 Supersymmetric Mini-IKKT with exact Weyl fermion
     determinant det M(X) >= 0 (zero sign problem by quaternionic Kramers symmetry,
     verified to < 1e-12; exact HMC for N=2,3,4,6,8)
  3. 0D Lorentzian-Regulated Kim-Nishimura-Tsuchiya (KNT) Constrained Mini-IKKT
     (1/N Tr(X_0^2) = kappa, causal time-slice band profile, plus explicit complex
     phase diagnostic <exp(i S_L)> quantifying the Lorentzian sign problem honestly)
  4. (0+1)D 4-Matrix Thermal Quantum Mechanics Path-Integral HMC on a thermal circle
     beta = 1/T (N_tau = 32, exact SU(N) Polyakov holonomy + Vandermonde Haar measure,
     virial energy cross-check against Part 2 certified KMS SDP bounds at N=2,3, and
     real Euclidean-time correlator mass gaps m_{J=0}, m_{J=1}, m_{J=2} for N=2,3,4,8)

Usage:
  # Local CPU verification & smoke test (ALWAYS run before Modal GPU):
  python modal_mini_ikkt_4d.py --local-smoke

  # Modal GPU validation (g=0 exact controls + N=2,3 KMS cross-check):
  modal run modal_mini_ikkt_4d.py --mode validate

  # Modal GPU production (0D Bosonic/SUSY/Myers/KNT + 1D Thermal Correlators):
  modal run modal_mini_ikkt_4d.py --mode prod_all
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

try:
    import modal
except ImportError:
    modal = None

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01")

if modal is not None:
    app = modal.App("mini-ikkt-4d-gpu-hmc")
    image = (
        modal.Image.debian_slim(python_version="3.12")
        .uv_pip_install(
            "torch==2.7.0",
            "numpy==2.2.4",
            "scipy==1.15.2",
            extra_index_url="https://download.pytorch.org/whl/cu128",
        )
    )
else:
    app = None
    image = None


# =============================================================================
# Core Exact Algebra & Statistics Helpers (CPU/GPU agnostic PyTorch float64)
# =============================================================================

def build_suN_basis_and_f(N: int, need_f: bool = False):
    """Build exact orthonormal Hermitian traceless su(N) basis T^a (Tr(T^a T^b) = delta_{ab})
    and optionally real totally antisymmetric structure constants f^{abc} = -i Tr([T^a, T^b] T^c).
    """
    import numpy as np

    T_list = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), dtype=np.complex128)
            A[i, j] = A[j, i] = 1.0 / math.sqrt(2.0)
            T_list.append(A)
            B = np.zeros((N, N), dtype=np.complex128)
            B[i, j] = -1j / math.sqrt(2.0)
            B[j, i] = 1j / math.sqrt(2.0)
            T_list.append(B)
    for k in range(1, N):
        Dm = np.zeros((N, N), dtype=np.complex128)
        for i in range(k):
            Dm[i, i] = 1.0
        Dm[k, k] = -float(k)
        Dm /= math.sqrt(k * (k + 1.0))
        T_list.append(Dm)
    T_arr = np.stack(T_list, axis=0)  # (D, N, N)
    D = N * N - 1
    assert T_arr.shape == (D, N, N)

    f_abc = None
    if need_f:
        # Compute f^{abc} = -i Tr([T^a, T^b] T^c) cleanly via batched matmul:
        # comm[a, b] = T[a] @ T[b] - T[b] @ T[a], then trace with T[c]
        prod = np.einsum("aik,bkj->abij", T_arr, T_arr)
        comm = prod - np.swapaxes(prod, 0, 1)
        f_raw = -1j * np.einsum("abij,cji->abc", comm, T_arr)
        assert float(np.max(np.abs(f_raw.imag))) < 1e-13
        f_abc = np.ascontiguousarray(f_raw.real, dtype=np.float64)
    return T_arr, f_abc


def madras_sokal_tau_int(series_2d) -> float:
    """Compute Madras-Sokal automatic-window integrated autocorrelation time across chains.
    series_2d: shape (n_meas, n_chains).
    """
    import numpy as np

    arr = np.asarray(series_2d, dtype=np.float64)
    if arr.ndim == 1:
        arr = arr[:, None]
    n_t, n_c = arr.shape
    if n_t < 16:
        return 0.5
    mean = float(np.mean(arr))
    x = arr - mean
    var = float(np.mean(x * x))
    if var < 1e-18:
        return 0.5
    max_lag = min(n_t // 4, 200)
    tau = 0.5
    for lag in range(1, max_lag):
        c_lag = float(np.mean(x[:-lag] * x[lag:])) / var
        if c_lag <= 0.0:
            break
        tau += c_lag
        if lag >= 6.0 * tau:
            break
    return max(0.5, tau)


def chain_stats(series_2d) -> Dict[str, float]:
    """Return mean, inter-chain SE (robust against intra-chain autocorrelation), tau_int, and ESS."""
    import numpy as np

    arr = np.asarray(series_2d, dtype=np.float64)
    if arr.ndim == 1:
        arr = arr[:, None]
    n_t, n_c = arr.shape
    c_means = np.mean(arr, axis=0)
    mean = float(np.mean(c_means))
    se_chain = float(np.std(c_means, ddof=1) / math.sqrt(n_c)) if n_c > 1 else float(np.std(arr) / math.sqrt(n_t))
    tau = madras_sokal_tau_int(arr)
    se_tau = float(np.std(arr) * math.sqrt(2.0 * tau / (n_t * n_c)))
    return {
        "mean": mean,
        "se": max(se_chain, se_tau),
        "se_chain": se_chain,
        "se_tau": se_tau,
        "tau_int": tau,
        "ess": float((n_t * n_c) / (2.0 * tau)),
    }


def chain_variance_stats(obs_samples) -> Dict[str, float]:
    """Compute connected susceptibility Var(O) with inter-chain SE across chains.
    obs_samples: shape (n_meas, n_chains, K) where we average Var across K components (e.g. K=5 for spin-2).
    """
    import numpy as np

    arr = np.asarray(obs_samples, dtype=np.float64)
    if arr.ndim == 2:
        arr = arr[:, :, None]
    n_t, n_c, K = arr.shape
    # Per-chain connected variance averaged over K components
    c_vars = np.zeros(n_c, dtype=np.float64)
    for c in range(n_c):
        # Use global mean for zero-mean operators? Better: per-chain unbiased variance or pooled mean
        v_k = np.var(arr[:, c, :], axis=0, ddof=1)
        c_vars[c] = float(np.mean(v_k))
    # Global pooled variance (removes small negative bias of per-chain mean subtraction when tau is moderate)
    g_mean = np.mean(arr, axis=(0, 1), keepdims=True)
    c_vars_pooled = np.mean((arr - g_mean) ** 2, axis=(0, 2))
    mean_v = float(np.mean(c_vars_pooled))
    se_v = float(np.std(c_vars_pooled, ddof=1) / math.sqrt(n_c)) if n_c > 1 else 0.0
    return {"mean": mean_v, "se": se_v, "within_chain_mean": float(np.mean(c_vars))}


# =============================================================================
# 0D 4-Matrix Mini-IKKT HMC Engine (Bosonic, Exact SUSY det M, Myers, KNT)
# =============================================================================

def run_ikkt0d_hmc_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    torch.manual_seed(int(cfg.get("seed", 20261201)))
    np.random.seed(int(cfg.get("seed", 20261201)))

    N = int(cfg["N"])
    D = N * N - 1
    B = int(cfg.get("n_chains", 16))
    n_warmup = int(cfg.get("n_warmup", 500))
    n_meas = int(cfg.get("n_meas", 1500))
    n_steps = int(cfg.get("n_steps", 12))
    eps = float(cfg.get("init_eps", 0.08))

    g_ym = float(cfg.get("g_ym", 1.0))
    mu0 = float(cfg.get("mu0", 0.0))
    mus = float(cfg.get("mus", 0.0))
    alpha = float(cfg.get("alpha", 0.0))  # Myers term: +i * N * alpha * eps_{ijk} Tr(X_i X_j X_k)
    susy = bool(cfg.get("susy", False))
    knt_kappa = cfg.get("knt_kappa", None)  # If float, adds (N^2 * gamma / 2) * (1/N Tr X_0^2 - kappa)^2
    knt_gamma = float(cfg.get("knt_gamma", 200.0))
    c_temp_comm = float(cfg.get("c_temp_comm", 1.0))  # +1.0 = Euclidean, <1.0 interpolates toward KNT causal saddle
    measure_lorentzian_phase = bool(cfg.get("measure_lorentzian_phase", False))
    init_fuzzy = bool(cfg.get("init_fuzzy", False))

    T_np, f_np = build_suN_basis_and_f(N, need_f=susy)
    T_t = torch.tensor(T_np, dtype=torch.complex128, device=device)
    f_t = torch.tensor(f_np, dtype=torch.float64, device=device) if susy else None

    def action_and_parts(x: torch.Tensor):
        """x: (B, 4, D) real float64."""
        # Map x -> traceless Hermitian matrices X: (B, 4, N, N) complex128
        X = torch.einsum("bmd,dij->bmij", x.to(torch.complex128), T_t)

        # Commutators:
        # Spatial-spatial [X_i, X_j] for (1,2), (2,3), (3,1):
        C12 = X[:, 1] @ X[:, 2] - X[:, 2] @ X[:, 1]
        C23 = X[:, 2] @ X[:, 3] - X[:, 3] @ X[:, 2]
        C31 = X[:, 3] @ X[:, 1] - X[:, 1] @ X[:, 3]
        # Note: C is anti-Hermitian, so -Tr(C^2) = Tr(C^dag C) = sum |C_{ab}|^2 >= 0!
        tr_ss = (
            (C12.real ** 2 + C12.imag ** 2).sum(dim=(-1, -2))
            + (C23.real ** 2 + C23.imag ** 2).sum(dim=(-1, -2))
            + (C31.real ** 2 + C31.imag ** 2).sum(dim=(-1, -2))
        )
        # Temporal-spatial [X_0, X_i] for i=1,2,3:
        C01 = X[:, 0] @ X[:, 1] - X[:, 1] @ X[:, 0]
        C02 = X[:, 0] @ X[:, 2] - X[:, 2] @ X[:, 0]
        C03 = X[:, 0] @ X[:, 3] - X[:, 3] @ X[:, 0]
        tr_0s = (
            (C01.real ** 2 + C01.imag ** 2).sum(dim=(-1, -2))
            + (C02.real ** 2 + C02.imag ** 2).sum(dim=(-1, -2))
            + (C03.real ** 2 + C03.imag ** 2).sum(dim=(-1, -2))
        )
        # S_YM = -(N/4) sum_{mu,nu} Tr([X_mu, X_nu]^2) = (N/2) * (tr_ss + c_temp_comm * tr_0s)
        S_ym = 0.5 * N * (g_ym ** 2) * (tr_ss + c_temp_comm * tr_0s)

        # Mass term: (N/2) * (mu0^2 Tr X_0^2 + mus^2 sum_i Tr X_i^2)
        tr_x0_sq = (x[:, 0] ** 2).sum(dim=-1)
        tr_xs_sq = (x[:, 1:] ** 2).sum(dim=(-1, -2))
        S_mass = 0.5 * N * ((mu0 ** 2) * tr_x0_sq + (mus ** 2) * tr_xs_sq)

        # Spatial Myers term: i * N * alpha * eps_{ijk} Tr(X_i X_j X_k) = 3 * i * N * alpha * Tr(X_1 [X_2, X_3])
        # Since C23 = [X_2, X_3] is anti-Hermitian and X_1 is Hermitian, Tr(X_1 C23) is pure imaginary:
        # i * Tr(X_1 C23) = -Im Tr(X_1 C23) (check: for X_k = J_k, C23 = i J_1, Tr(J_1 * i J_1) = i Tr(J_1^2), times i = -Tr(J_1^2)!)
        tr_x1_c23 = (X[:, 1] * C23.transpose(-1, -2)).sum(dim=(-1, -2))
        M3_tr = 3.0 * (-tr_x1_c23.imag)  # exact real value of i * eps_{ijk} Tr(X_i X_j X_k)
        S_myers = N * alpha * M3_tr

        # Optional KNT temporal extent constraint: (N^2 * gamma / 2) * (tr_x0_sq / N - kappa)^2
        S_knt = torch.zeros_like(S_ym)
        if knt_kappa is not None:
            S_knt = 0.5 * (N * N) * knt_gamma * ((tr_x0_sq / float(N) - float(knt_kappa)) ** 2)

        # Optional exact D=4 N=1 SUSY Weyl fermion determinant det M(X) >= 0:
        S_ferm = torch.zeros_like(S_ym)
        max_sign_err = 0.0
        if susy:
            A = -torch.einsum("ijk,bmk->bmij", f_t, x)  # (B, 4, D, D) real antisymmetric
            M = torch.empty((B, 2 * D, 2 * D), dtype=torch.complex128, device=device)
            M[:, :D, :D] = -A[:, 0] + 1j * A[:, 3]
            M[:, :D, D:] = 1j * A[:, 1] + A[:, 2]
            M[:, D:, :D] = 1j * A[:, 1] - A[:, 2]
            M[:, D:, D:] = -A[:, 0] - 1j * A[:, 3]
            sign, logabsdet = torch.linalg.slogdet(M)
            max_sign_err = float(torch.max(torch.abs(sign - 1.0)).detach().cpu().item())
            S_ferm = -logabsdet

        S_tot = S_ym + S_mass + S_myers + S_knt + S_ferm
        return S_tot, {
            "S_ym": S_ym, "S_mass": S_mass, "S_myers": S_myers, "S_knt": S_knt, "S_ferm": S_ferm,
            "tr_ss": tr_ss, "tr_0s": tr_0s, "M3_tr": M3_tr, "max_sign_err": max_sign_err,
        }

    def grad_action(x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        x_req = x.detach().requires_grad_(True)
        S_tot, _ = action_and_parts(x_req)
        g = torch.autograd.grad(S_tot.sum(), x_req)[0]
        return S_tot.detach(), g.detach()

    # Initialize chains
    x = 0.4 * torch.randn((B, 4, D), dtype=torch.float64, device=device) / math.sqrt(float(N))
    if init_fuzzy and abs(alpha) > 1e-6:
        # Seed half the chains near spin-(N-1)/2 fuzzy sphere and half hot to detect metastability / ergodicity!
        j0 = 0.5 * (N - 1)
        J1 = np.zeros((N, N), dtype=np.complex128)
        J2 = np.zeros((N, N), dtype=np.complex128)
        J3 = np.diag([j0 - a for a in range(N)]).astype(np.complex128)
        for a in range(N - 1):
            m = j0 - (a + 1)
            val = math.sqrt((j0 - m) * (j0 + m + 1.0))
            J1[a, a + 1] = J1[a + 1, a] = 0.5 * val
            J2[a, a + 1] = -0.5j * val
            J2[a + 1, a] = 0.5j * val
        # Classical fuzzy sphere scale c_star maximizing -(1/2 c^4 - alpha c^3 + (mus^2/2) c^2):
        # 2 c^2 - 3 alpha c + mus^2 = 0 => c = (3 alpha + sqrt(max(0, 9 alpha^2 - 8 mus^2))) / 4
        disc = max(0.0, 9.0 * alpha * alpha - 8.0 * mus * mus)
        c_fs = (3.0 * abs(alpha) + math.sqrt(disc)) / 4.0
        sgn_a = 1.0 if alpha > 0 else -1.0
        J_coords = np.zeros((3, D), dtype=np.float64)
        for k, Jk in enumerate((J1, J2, sgn_a * J3)):
            J_coords[k] = np.einsum("ij,dji->d", c_fs * Jk, T_np).real
        J_t = torch.tensor(J_coords, dtype=torch.float64, device=device)
        x[: B // 2, 1:, :] = J_t[None, :, :] + 0.05 * torch.randn((B // 2, 3, D), dtype=torch.float64, device=device)

    if knt_kappa is not None:
        # Rescale X_0 initially to exact kappa shell
        nrm0 = torch.sqrt((x[:, 0] ** 2).sum(dim=-1, keepdim=True) / float(N)).clamp(min=1e-6)
        x[:, 0] = x[:, 0] * (math.sqrt(float(knt_kappa)) / nrm0)

    # Run warmup + measurement HMC
    total_traj = n_warmup + n_meas
    acc_meas = 0.0
    exp_dH_sum = 0.0
    abs_dH_sum = 0.0
    max_ferm_sign_err = 0.0

    # Measurement buffers
    hist_sd = np.zeros((n_meas, B), dtype=np.float64)
    hist_sym = np.zeros((n_meas, B), dtype=np.float64)
    hist_R0 = np.zeros((n_meas, B), dtype=np.float64)
    hist_Rs = np.zeros((n_meas, B), dtype=np.float64)
    hist_M3 = np.zeros((n_meas, B), dtype=np.float64)
    hist_eigs4 = np.zeros((n_meas, B, 4), dtype=np.float64)
    hist_eigs3 = np.zeros((n_meas, B, 3), dtype=np.float64)
    hist_O0 = np.zeros((n_meas, B, 1), dtype=np.float64)
    hist_A1 = np.zeros((n_meas, B, 3), dtype=np.float64)
    hist_h2 = np.zeros((n_meas, B, 5), dtype=np.float64)
    hist_cos_SL = np.zeros((n_meas, B), dtype=np.float64)
    hist_sin_SL = np.zeros((n_meas, B), dtype=np.float64)
    hist_cos_SL_scaled = np.zeros((n_meas, B), dtype=np.float64)  # scaled by 1/N^2 to show scaling
    # KNT causal band profile in X_0 eigenbasis (off-diagonal distance |a-b| = 0..N-1)
    band_prof_acc = np.zeros(N, dtype=np.float64)
    band_prof_cnt = 0
    time_r2_acc = np.zeros(N, dtype=np.float64)

    S_cur, g_cur = grad_action(x)

    for it in range(total_traj):
        p0 = torch.randn_like(x)
        K0 = 0.5 * (p0 ** 2).sum(dim=(-1, -2))
        H0 = S_cur + K0

        xq = x.clone()
        pq = p0 - 0.5 * eps * g_cur
        finite_ok = torch.ones(B, dtype=torch.bool, device=device)
        for st in range(n_steps):
            xq = xq + eps * pq
            S_q, g_q = grad_action(xq)
            bad = (~torch.isfinite(S_q)) | (~torch.isfinite(g_q).all(dim=(-1, -2)))
            finite_ok = finite_ok & (~bad)
            if not finite_ok.any():
                break
            g_q = torch.where(finite_ok[:, None, None], g_q, torch.zeros_like(g_q))
            if st < n_steps - 1:
                pq = pq - eps * g_q
            else:
                pq = pq - 0.5 * eps * g_q

        K1 = 0.5 * (pq ** 2).sum(dim=(-1, -2))
        H1 = S_q + K1
        dH = H1 - H0
        dH = torch.where(finite_ok & torch.isfinite(dH), dH, torch.full_like(dH, 1e9))
        log_u = torch.log(torch.rand(B, dtype=torch.float64, device=device).clamp(min=1e-15))
        accept = (log_u < -dH) & finite_ok

        x = torch.where(accept[:, None, None], xq, x)
        S_cur = torch.where(accept, S_q, S_cur)
        g_cur = torch.where(accept[:, None, None], g_q, g_cur)
        acc_rate_step = float(accept.to(torch.float64).mean().item())

        if it < n_warmup:
            # Smoothly tune eps during first 80% of warmup, freeze during last 20% + all measurements!
            if it < int(0.8 * n_warmup):
                if acc_rate_step < 0.65:
                    eps = max(1e-4, eps * 0.96)
                elif acc_rate_step > 0.85:
                    eps = min(0.5, eps * 1.03)
            continue

        m = it - n_warmup
        acc_meas += acc_rate_step / n_meas
        dH_np = torch.clamp(dH, -50.0, 50.0).detach().cpu().numpy()
        exp_dH_sum += float(np.mean(np.exp(-dH_np))) / n_meas
        abs_dH_sum += float(np.mean(np.abs(dH_np))) / n_meas

        with torch.no_grad():
            _, parts = action_and_parts(x)
            max_ferm_sign_err = max(max_ferm_sign_err, parts["max_sign_err"])
            sd_lhs = 4.0 * parts["S_ym"] + 2.0 * parts["S_mass"] + 3.0 * parts["S_myers"]
            hist_sd[m] = sd_lhs.cpu().numpy()
            hist_sym[m] = parts["S_ym"].cpu().numpy()
            hist_M3[m] = (parts["M3_tr"] / float(N * N)).cpu().numpy()

            # 4x4 moment of inertia tensor T_{mu,nu} = (1/N) Tr(X_mu X_nu) = (1/N) x_mu . x_nu
            T4 = torch.einsum("bmd,bnd->bmn", x, x) / float(N)  # (B, 4, 4)
            hist_R0[m] = T4[:, 0, 0].cpu().numpy()
            hist_Rs[m] = (T4[:, 1, 1] + T4[:, 2, 2] + T4[:, 3, 3]).cpu().numpy()

            ev4 = torch.linalg.eigvalsh(T4).cpu().numpy()[:, ::-1]  # descending: l1 >= l2 >= l3 >= l4
            ev3 = torch.linalg.eigvalsh(T4[:, 1:, 1:]).cpu().numpy()[:, ::-1]
            hist_eigs4[m] = ev4
            hist_eigs3[m] = ev3

            # Spin-0, Spin-1 (T_{0i}), and Spin-2 (5 orthonormal components of traceless spatial h_{ij})
            Ts = T4[:, 1:, 1:]  # (B, 3, 3)
            tr_s = Ts[:, 0, 0] + Ts[:, 1, 1] + Ts[:, 2, 2]
            hist_O0[m, :, 0] = tr_s.cpu().numpy()
            hist_A1[m] = T4[:, 0, 1:].cpu().numpy()
            # 5 orthonormal real basis components of traceless symmetric 3x3 h_{ij} (sum q_k^2 = Tr(h^2)):
            # q0 = (h00 - h11)/sqrt(2), q1 = (h00 + h11 - 2 h22)/sqrt(6), q2 = sqrt(2) h01, q3 = sqrt(2) h02, q4 = sqrt(2) h12
            rt2 = math.sqrt(2.0)
            rt6 = math.sqrt(6.0)
            q0 = (Ts[:, 0, 0] - Ts[:, 1, 1]) / rt2
            q1 = (Ts[:, 0, 0] + Ts[:, 1, 1] - 2.0 * Ts[:, 2, 2]) / rt6
            q2 = rt2 * Ts[:, 0, 1]
            q3 = rt2 * Ts[:, 0, 2]
            q4 = rt2 * Ts[:, 1, 2]
            hist_h2[m] = torch.stack([q0, q1, q2, q3, q4], dim=-1).cpu().numpy()

            if measure_lorentzian_phase:
                # Lorentzian action S_L = (N/2) * (tr_ss - tr_0s) (since Tr([X0,Xi]^2) = -tr_0s <= 0)
                S_L = 0.5 * N * (parts["tr_ss"] - parts["tr_0s"])
                hist_cos_SL[m] = torch.cos(S_L).cpu().numpy()
                hist_sin_SL[m] = torch.sin(S_L).cpu().numpy()
                hist_cos_SL_scaled[m] = torch.cos(S_L / float(N * N)).cpu().numpy()

            if knt_kappa is not None and (m % 5 == 0):
                # Diagonalize X_0 and measure spatial causal band profile & R^2(t) in X_0 eigenbasis!
                X_mat = torch.einsum("bmd,dij->bmij", x.to(torch.complex128), T_t)
                evals0, evecs0 = torch.linalg.eigh(X_mat[:, 0])  # sorted ascending t_1 < ... < t_N
                U_dag = evecs0.conj().transpose(-1, -2)
                # Rotate spatial matrices into X_0 eigenbasis
                sum_sq = torch.zeros((B, N, N), dtype=torch.float64, device=device)
                for i_sp in (1, 2, 3):
                    Xi_rot = U_dag @ X_mat[:, i_sp] @ evecs0
                    sum_sq += Xi_rot.real ** 2 + Xi_rot.imag ** 2
                sq_np = sum_sq.mean(dim=0).cpu().numpy()  # (N, N)
                time_r2_acc += np.sum(sq_np, axis=1)  # local spatial extent at time slice a
                for d_off in range(N):
                    diag_vals = np.diagonal(sq_np, offset=d_off)
                    band_prof_acc[d_off] += float(np.mean(diag_vals))
                band_prof_cnt += 1

    # Aggregate statistics
    sd_expected = float((4 + (2 if susy else 0)) * D)
    sd_st = chain_stats(hist_sd)
    R0_st = chain_stats(hist_R0)
    Rs_st = chain_stats(hist_Rs)
    M3_st = chain_stats(hist_M3)
    eigs4_st = [chain_stats(hist_eigs4[:, :, k]) for k in range(4)]
    eigs3_st = [chain_stats(hist_eigs3[:, :, k]) for k in range(3)]

    # Susceptibilities & scale-invariant Gaussian normalization
    chi0 = chain_variance_stats(hist_O0)
    chi1 = chain_variance_stats(hist_A1)
    chi2 = chain_variance_stats(hist_h2)

    # Exact scale-invariant Gaussian baselines at measured extents:
    # bar_sigma_0^2 = (N / D) * <T_{00}>, bar_sigma_s^2 = (N / (3 D)) * <Tr(T_s)>
    sig0_sq = (float(N) / float(D)) * R0_st["mean"]
    sigs_sq = (float(N) / (3.0 * float(D))) * Rs_st["mean"]
    chi0_gauss = (6.0 * D / (N * N)) * (sigs_sq ** 2)
    chi1_gauss = (1.0 * D / (N * N)) * (sig0_sq * sigs_sq)
    chi2_gauss = (2.0 * D / (N * N)) * (sigs_sq ** 2)

    chi0_norm = chi0["mean"] / max(chi0_gauss, 1e-18)
    chi1_norm = chi1["mean"] / max(chi1_gauss, 1e-18)
    chi2_norm = chi2["mean"] / max(chi2_gauss, 1e-18)
    m2_over_m0 = math.sqrt(max(chi0_norm, 1e-15) / max(chi2_norm, 1e-15))
    m2_over_m1 = math.sqrt(max(chi1_norm, 1e-15) / max(chi2_norm, 1e-15))

    # Propagate SE on m2/m0 and m2/m1 via inter-chain jackknife on pooled variances
    g0_m = np.mean(hist_O0, axis=(0, 1), keepdims=True)
    g1_m = np.mean(hist_A1, axis=(0, 1), keepdims=True)
    g2_m = np.mean(hist_h2, axis=(0, 1), keepdims=True)
    c_v0 = np.mean((hist_O0 - g0_m) ** 2, axis=(0, 2))
    c_v1 = np.mean((hist_A1 - g1_m) ** 2, axis=(0, 2))
    c_v2 = np.mean((hist_h2 - g2_m) ** 2, axis=(0, 2))
    ratios_20 = np.sqrt(np.maximum(c_v0 / max(chi0_gauss, 1e-18), 1e-12) / np.maximum(c_v2 / max(chi2_gauss, 1e-18), 1e-12))
    ratios_21 = np.sqrt(np.maximum(c_v1 / max(chi1_gauss, 1e-18), 1e-12) / np.maximum(c_v2 / max(chi2_gauss, 1e-18), 1e-12))
    se_m20 = float(np.std(ratios_20, ddof=1) / math.sqrt(B)) if B > 1 else 0.0
    se_m21 = float(np.std(ratios_21, ddof=1) / math.sqrt(B)) if B > 1 else 0.0

    res: Dict[str, Any] = {
        "tag": cfg.get("tag", f"ikkt0d_N{N}"),
        "config": cfg,
        "device": str(device),
        "wall_seconds": time.time() - t0,
        "hmc_diag": {
            "final_eps": eps,
            "acceptance": acc_meas,
            "mean_exp_minus_dH": exp_dH_sum,
            "mean_abs_dH": abs_dH_sum,
            "max_fermion_sign_err": max_ferm_sign_err,
        },
        "sd_ward": {
            "lhs": sd_st,
            "expected": sd_expected,
            "ratio": sd_st["mean"] / sd_expected if sd_expected > 0 else 0.0,
            "z_score": (sd_st["mean"] - sd_expected) / max(sd_st["se"], 1e-12) if knt_kappa is None else None,
        },
        "observables": {
            "S_ym": chain_stats(hist_sym),
            "T00": R0_st,
            "Tr_Ts": Rs_st,
            "M3_per_N2": M3_st,
            "eigs4_desc": eigs4_st,
            "eigs3_desc": eigs3_st,
            "anisotropy_l1_over_l4": eigs4_st[0]["mean"] / max(eigs4_st[3]["mean"], 1e-15),
            "anisotropy_l3_over_l4": eigs4_st[2]["mean"] / max(eigs4_st[3]["mean"], 1e-15),
            "spatial_l1_over_l3": eigs3_st[0]["mean"] / max(eigs3_st[2]["mean"], 1e-15),
        },
        "spin_susceptibilities": {
            "chi0_raw": chi0,
            "chi1_raw": chi1,
            "chi2_raw": chi2,
            "chi0_gauss_ref": chi0_gauss,
            "chi1_gauss_ref": chi1_gauss,
            "chi2_gauss_ref": chi2_gauss,
            "chi0_norm": chi0_norm,
            "chi1_norm": chi1_norm,
            "chi2_norm": chi2_norm,
            "m2_over_m0_eff": m2_over_m0,
            "m2_over_m0_se": se_m20,
            "m2_over_m1_eff": m2_over_m1,
            "m2_over_m1_se": se_m21,
        },
    }
    if measure_lorentzian_phase:
        re_p = chain_stats(hist_cos_SL)
        im_p = chain_stats(hist_sin_SL)
        res["lorentzian_phase_diag"] = {
            "re_exp_iSL": re_p,
            "im_exp_iSL": im_p,
            "abs_avg_phase": math.hypot(re_p["mean"], im_p["mean"]),
            "re_exp_iSL_over_N2": chain_stats(hist_cos_SL_scaled),
        }
    if knt_kappa is not None and band_prof_cnt > 0:
        res["knt_causal_profile"] = {
            "band_profile_by_offset": (band_prof_acc / band_prof_cnt).tolist(),
            "spatial_R2_by_time_index": (time_r2_acc / band_prof_cnt).tolist(),
            "band_decay_ratio_last_over_diag": float((band_prof_acc[-1] / band_prof_acc[0]) if band_prof_acc[0] > 0 else 0.0),
        }
    return res


# =============================================================================
# (0+1)D 4-Matrix Thermal QM Path-Integral HMC (KMS Cross-Check & Real Mass Gaps)
# =============================================================================

def run_qm1d_hmc_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    """Exact (0+1)D gauged SU(N) 4-matrix thermal QM path integral on beta = 1/T
    with static diagonal Polyakov holonomy U = diag(e^{i theta_a}) + exact Vandermonde
    Haar measure, virial energy estimator, and Euclidean-time correlators C_J(tau).
    """
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    torch.manual_seed(int(cfg.get("seed", 20261202)))
    np.random.seed(int(cfg.get("seed", 20261202)))

    N = int(cfg["N"])
    D = N * N - 1
    Nt = int(cfg.get("Nt", 32))
    T = float(cfg.get("T", 1.0))
    beta = 1.0 / T
    a_lat = beta / float(Nt)

    mu0 = float(cfg.get("mu0", 1.0))
    mus = float(cfg.get("mus", 1.0))
    g_ym = float(cfg.get("g_ym", 1.0))
    alpha = float(cfg.get("alpha", 0.0))

    B = int(cfg.get("n_chains", 16))
    n_warmup = int(cfg.get("n_warmup", 600))
    n_meas = int(cfg.get("n_meas", 1600))
    n_steps = int(cfg.get("n_steps", 12))
    eps = float(cfg.get("init_eps", 0.05))

    T_np, _ = build_suN_basis_and_f(N, need_f=False)
    T_t = torch.tensor(T_np, dtype=torch.complex128, device=device)

    # Exact Fourier-accelerated mass matrix M = L_circ / a + a * m_ref^2 * I_{Nt} (Nt x Nt real symmetric)
    # Gives unit condition number across all Matsubara modes while preserving exact symplectic HMC!
    m_ref = max(mu0, mus, 1.5 * g_ym, 1.0)
    L_circ = np.zeros((Nt, Nt), dtype=np.float64)
    for t_i in range(Nt):
        L_circ[t_i, t_i] = 2.0 / a_lat + a_lat * (m_ref ** 2)
        L_circ[t_i, (t_i + 1) % Nt] = -1.0 / a_lat
        L_circ[t_i, (t_i - 1) % Nt] = -1.0 / a_lat
    ev_M, U_M = np.linalg.eigh(L_circ)
    M_sqrt_t = torch.tensor((U_M * np.sqrt(ev_M)[None, :]) @ U_M.T, dtype=torch.float64, device=device)
    M_inv_t = torch.tensor((U_M * (1.0 / ev_M)[None, :]) @ U_M.T, dtype=torch.float64, device=device)

    def action_and_obs(x: torch.Tensor, th: torch.Tensor):
        """x: (B, Nt, 4, D) real; th: (B, N) real with sum(th)=0.
        Uses exact uniform Polyakov link U_step = diag(exp(i theta_a / Nt)) on EVERY time step
        for exact discrete time-translation invariance of all correlators!
        """
        X = torch.einsum("btmd,dij->btmij", x.to(torch.complex128), T_t)  # (B, Nt, 4, N, N)
        # Uniform gauge link per time slice: (U_step X(tau) U_step^dag)_{ab} = exp(i (th_a - th_b)/Nt) X_{ab}
        dth_step = (th[:, :, None] - th[:, None, :]) / float(Nt)  # (B, N, N)
        phase_step = torch.complex(torch.cos(dth_step), torch.sin(dth_step))[:, None, None, :, :]
        X_next = torch.roll(X, shifts=-1, dims=1)
        dX = X_next - X * phase_step
        S_kin = (0.5 / a_lat) * (dX.real ** 2 + dX.imag ** 2).sum(dim=(-1, -2, -3, -4))

        # Potential on all Nt slices:
        R0_sq_t = (x[:, :, 0, :] ** 2).sum(dim=-1)  # (B, Nt)
        Rs_sq_t = (x[:, :, 1:, :] ** 2).sum(dim=(-1, -2))  # (B, Nt)
        V_mass_t = 0.5 * (mu0 ** 2) * R0_sq_t + 0.5 * (mus ** 2) * Rs_sq_t

        if g_ym != 0.0 or alpha != 0.0:
            C12 = X[:, :, 1] @ X[:, :, 2] - X[:, :, 2] @ X[:, :, 1]
            C23 = X[:, :, 2] @ X[:, :, 3] - X[:, :, 3] @ X[:, :, 2]
            C31 = X[:, :, 3] @ X[:, :, 1] - X[:, :, 1] @ X[:, :, 3]
            C01 = X[:, :, 0] @ X[:, :, 1] - X[:, :, 1] @ X[:, :, 0]
            C02 = X[:, :, 0] @ X[:, :, 2] - X[:, :, 2] @ X[:, :, 0]
            C03 = X[:, :, 0] @ X[:, :, 3] - X[:, :, 3] @ X[:, :, 0]
            Yss_t = 2.0 * (
                (C12.real ** 2 + C12.imag ** 2).sum(dim=(-1, -2))
                + (C23.real ** 2 + C23.imag ** 2).sum(dim=(-1, -2))
                + (C31.real ** 2 + C31.imag ** 2).sum(dim=(-1, -2))
            )
            Y0s_t = 2.0 * (
                (C01.real ** 2 + C01.imag ** 2).sum(dim=(-1, -2))
                + (C02.real ** 2 + C02.imag ** 2).sum(dim=(-1, -2))
                + (C03.real ** 2 + C03.imag ** 2).sum(dim=(-1, -2))
            )
            Y4_t = Yss_t + Y0s_t
            tr_x1_c23 = (X[:, :, 1] * C23.transpose(-1, -2)).sum(dim=(-1, -2))
            M3_t = 3.0 * (-tr_x1_c23.imag)
        else:
            Yss_t = torch.zeros_like(R0_sq_t)
            Y0s_t = torch.zeros_like(R0_sq_t)
            Y4_t = torch.zeros_like(R0_sq_t)
            M3_t = torch.zeros_like(R0_sq_t)

        V_tot_t = V_mass_t + 0.25 * (g_ym ** 2) * Y4_t + alpha * M3_t
        S_pot = a_lat * V_tot_t.sum(dim=-1)

        # Exact SU(N) Haar Vandermonde measure: -sum_{a < b} ln(4 sin^2((th_a - th_b)/2))
        iu, ju = torch.triu_indices(N, N, offset=1, device=device)
        diff_ab = 0.5 * (th[:, iu] - th[:, ju])
        s2 = (torch.sin(diff_ab) ** 2).clamp(min=1e-18)
        S_haar = -torch.log(4.0 * s2).sum(dim=-1)

        S_tot = S_kin + S_pot + S_haar
        # Exact virial energy per time slice:
        E_vir_t = (mu0 ** 2) * R0_sq_t + (mus ** 2) * Rs_sq_t + 0.75 * (g_ym ** 2) * Y4_t + 2.5 * alpha * M3_t
        return S_tot, {
            "E_vir": E_vir_t.mean(dim=-1),
            "R0_2": R0_sq_t.mean(dim=-1),
            "Rs_2": Rs_sq_t.mean(dim=-1),
            "Y0s": Y0s_t.mean(dim=-1),
            "Yss": Yss_t.mean(dim=-1),
            "Y4": Y4_t.mean(dim=-1),
            "M3": M3_t.mean(dim=-1),
            "M3_t": M3_t,
        }

    def grad_action(x: torch.Tensor, th: torch.Tensor):
        x_req = x.detach().requires_grad_(True)
        th_req = th.detach().requires_grad_(True)
        S_tot, _ = action_and_obs(x_req, th_req)
        gx, gth = torch.autograd.grad(S_tot.sum(), (x_req, th_req))
        # Project gth onto traceless hyperplane sum(gth) = 0
        gth = gth - gth.mean(dim=-1, keepdim=True)
        return S_tot.detach(), gx.detach(), gth.detach()

    # Initialize x and evenly spaced SU(N) angles theta in (-pi, pi) with sum=0
    x = 0.25 * torch.randn((B, Nt, 4, D), dtype=torch.float64, device=device)
    base_th = np.linspace(-math.pi * (1.0 - 1.0 / N), math.pi * (1.0 - 1.0 / N), N)
    base_th -= np.mean(base_th)
    th = torch.tensor(base_th, dtype=torch.float64, device=device)[None, :].repeat(B, 1)
    th = th + 0.05 * torch.randn_like(th)
    th = th - th.mean(dim=-1, keepdim=True)

    # Pre-warm fuzzy seed on half chains when alpha > 1.2
    if alpha > 1.2:
        j0 = 0.5 * (N - 1)
        J1 = np.zeros((N, N), dtype=np.complex128)
        J2 = np.zeros((N, N), dtype=np.complex128)
        J3 = np.diag([j0 - a for a in range(N)]).astype(np.complex128)
        for a in range(N - 1):
            m_val = j0 - (a + 1)
            val = math.sqrt((j0 - m_val) * (j0 + m_val + 1.0))
            J1[a, a + 1] = J1[a + 1, a] = 0.5 * val
            J2[a, a + 1] = -0.5j * val
            J2[a + 1, a] = 0.5j * val
        disc = max(0.0, 9.0 * alpha * alpha - 8.0 * mus * mus)
        c_fs = (3.0 * abs(alpha) + math.sqrt(disc)) / (4.0 * max(g_ym, 1e-6))
        J_coords = np.zeros((3, D), dtype=np.float64)
        for k, Jk in enumerate((J1, J2, J3)):
            J_coords[k] = np.einsum("ij,dji->d", c_fs * Jk, T_np).real
        J_t = torch.tensor(J_coords, dtype=torch.float64, device=device)
        x[: B // 2, :, 1:, :] = J_t[None, None, :, :] + 0.1 * torch.randn((B // 2, Nt, 3, D), dtype=torch.float64, device=device)

    total_traj = n_warmup + n_meas
    acc_meas = 0.0
    exp_dH_sum = 0.0
    hist_E = np.zeros((n_meas, B), dtype=np.float64)
    hist_R0 = np.zeros((n_meas, B), dtype=np.float64)
    hist_Rs = np.zeros((n_meas, B), dtype=np.float64)
    hist_Y4 = np.zeros((n_meas, B), dtype=np.float64)
    hist_M3 = np.zeros((n_meas, B), dtype=np.float64)

    # Correlator accumulators per chain (shape B, Nt):
    # O0(tau) = Tr(X_i^2), A1(tau) = Tr(X_0 X_i), h2(tau) = 5 spin-2 components of Tr(X_i X_j - 1/3 delta)
    O0_series = np.zeros((n_meas, B, Nt), dtype=np.float64)
    A1_corr_sum = np.zeros((B, Nt), dtype=np.float64)
    h2_corr_sum = np.zeros((B, Nt), dtype=np.float64)
    O0_corr_raw = np.zeros((B, Nt), dtype=np.float64)
    O0_mean_acc = np.zeros(B, dtype=np.float64)

    S_cur, gx_cur, gth_cur = grad_action(x, th)
    th_mass = float(N)

    for it in range(total_traj):
        # Fourier-accelerated momentum: px0 = M_sqrt @ z, K_x = 0.5 * <px0, M_inv @ px0>
        zx0 = torch.randn_like(x)
        px0 = torch.einsum("tu,bumd->btmd", M_sqrt_t, zx0)
        pth0 = torch.randn_like(th) * math.sqrt(th_mass)
        pth0 = pth0 - pth0.mean(dim=-1, keepdim=True)
        K0 = 0.5 * (zx0 ** 2).sum(dim=(-1, -2, -3)) + (0.5 / th_mass) * (pth0 ** 2).sum(dim=-1)
        H0 = S_cur + K0

        xq = x.clone()
        thq = th.clone()
        pxq = px0 - 0.5 * eps * gx_cur
        pthq = pth0 - 0.5 * eps * gth_cur
        pthq = pthq - pthq.mean(dim=-1, keepdim=True)
        finite_ok = torch.ones(B, dtype=torch.bool, device=device)

        for st in range(n_steps):
            vxq = torch.einsum("tu,bumd->btmd", M_inv_t, pxq)
            xq = xq + eps * vxq
            thq = thq + (eps / th_mass) * pthq
            thq = thq - thq.mean(dim=-1, keepdim=True)
            S_q, gx_q, gth_q = grad_action(xq, thq)
            bad = (~torch.isfinite(S_q)) | (~torch.isfinite(gx_q).all(dim=(-1, -2, -3))) | (~torch.isfinite(gth_q).all(dim=-1))
            finite_ok = finite_ok & (~bad)
            if not finite_ok.any():
                break
            gx_q = torch.where(finite_ok[:, None, None, None], gx_q, torch.zeros_like(gx_q))
            gth_q = torch.where(finite_ok[:, None], gth_q, torch.zeros_like(gth_q))
            if st < n_steps - 1:
                pxq = pxq - eps * gx_q
                pthq = pthq - eps * gth_q
            else:
                pxq = pxq - 0.5 * eps * gx_q
                pthq = pthq - 0.5 * eps * gth_q
            pthq = pthq - pthq.mean(dim=-1, keepdim=True)

        vx1 = torch.einsum("tu,bumd->btmd", M_inv_t, pxq)
        K1 = 0.5 * (pxq * vx1).sum(dim=(-1, -2, -3)) + (0.5 / th_mass) * (pthq ** 2).sum(dim=-1)
        H1 = S_q + K1
        dH = torch.where(finite_ok & torch.isfinite(H1 - H0), H1 - H0, torch.full_like(H0, 1e9))
        log_u = torch.log(torch.rand(B, dtype=torch.float64, device=device).clamp(min=1e-15))
        accept = (log_u < -dH) & finite_ok

        x = torch.where(accept[:, None, None, None], xq, x)
        th = torch.where(accept[:, None], thq, th)
        S_cur = torch.where(accept, S_q, S_cur)
        gx_cur = torch.where(accept[:, None, None, None], gx_q, gx_cur)
        gth_cur = torch.where(accept[:, None], gth_q, gth_cur)
        acc_step = float(accept.to(torch.float64).mean().item())

        if it < n_warmup:
            if it < int(0.8 * n_warmup):
                if acc_step < 0.65:
                    eps = max(1e-4, eps * 0.96)
                elif acc_step > 0.85:
                    eps = min(0.6, eps * 1.04)
            continue

        m = it - n_warmup
        acc_meas += acc_step / n_meas
        dH_np = torch.clamp(dH, -50.0, 50.0).detach().cpu().numpy()
        exp_dH_sum += float(np.mean(np.exp(-dH_np))) / n_meas

        with torch.no_grad():
            _, obs = action_and_obs(x, th)
            hist_E[m] = obs["E_vir"].cpu().numpy()
            hist_R0[m] = obs["R0_2"].cpu().numpy()
            hist_Rs[m] = obs["Rs_2"].cpu().numpy()
            hist_Y4[m] = obs["Y4"].cpu().numpy()
            hist_M3[m] = obs["M3"].cpu().numpy()

            # Compute time-translation-averaged Euclidean correlators via FFT!
            T4_t = torch.einsum("btmd,btnd->btmn", x, x)  # (B, Nt, 4, 4)
            O0_t = (T4_t[:, :, 1, 1] + T4_t[:, :, 2, 2] + T4_t[:, :, 3, 3]).cpu().numpy()  # (B, Nt)
            O0_series[m] = O0_t
            O0_mean_acc += np.mean(O0_t, axis=1) / n_meas
            f0 = np.fft.rfft(O0_t, axis=1)
            O0_corr_raw += np.fft.irfft(f0 * np.conj(f0), n=Nt, axis=1) / (Nt * n_meas)

            # Spin-1 A_i(tau) = Tr(X_0 X_i) (exact zero mean by Z_2 x SO(3) symmetry!)
            A1_t = T4_t[:, :, 0, 1:].cpu().numpy()  # (B, Nt, 3)
            f1 = np.fft.rfft(A1_t, axis=1)
            A1_corr_sum += np.mean(np.fft.irfft(f1 * np.conj(f1), n=Nt, axis=1), axis=2) / (Nt * n_meas)

            # Spin-2 quadrupole h_ij(tau) (exact zero mean by SO(3) symmetry!)
            Ts = T4_t[:, :, 1:, 1:]
            rt2 = math.sqrt(2.0)
            rt6 = math.sqrt(6.0)
            h2_t = torch.stack([
                (Ts[:, :, 0, 0] - Ts[:, :, 1, 1]) / rt2,
                (Ts[:, :, 0, 0] + Ts[:, :, 1, 1] - 2.0 * Ts[:, :, 2, 2]) / rt6,
                rt2 * Ts[:, :, 0, 1],
                rt2 * Ts[:, :, 0, 2],
                rt2 * Ts[:, :, 1, 2],
            ], dim=-1).cpu().numpy()  # (B, Nt, 5)
            f2 = np.fft.rfft(h2_t, axis=1)
            h2_corr_sum += np.mean(np.fft.irfft(f2 * np.conj(f2), n=Nt, axis=1), axis=2) / (Nt * n_meas)

    # Subtract disconnected piece <O0>^2 using global mean (consistent across chains)
    O0_global_mean = float(np.mean(O0_mean_acc))
    C0_chains = O0_corr_raw - (O0_global_mean ** 2)
    C1_chains = A1_corr_sum
    C2_chains = h2_corr_sum

    def extract_mass_gap(C_chains: np.ndarray) -> Dict[str, Any]:
        C_mean = np.mean(C_chains, axis=0)
        C_se = np.std(C_chains, axis=0, ddof=1) / math.sqrt(B) if B > 1 else np.zeros(Nt)

        # Exact thermal-pedestal-free effective mass using dC(tau) = C(tau) - C(tau+1):
        # For C(tau) = C_const + A cosh(m(tau - beta/2)), dC(tau) ~ sinh(m(tau+1/2 - beta/2)),
        # so (dC(tau+1) + dC(tau-1)) / (2 dC(tau)) == cosh(m * a_lat) IDENTICALLY at ALL T!
        def diff_meff_from_curve(c_arr: np.ndarray, tau_idx: int) -> float:
            d_m1 = c_arr[tau_idx - 1] - c_arr[tau_idx]
            d_0 = c_arr[tau_idx] - c_arr[tau_idx + 1]
            d_p1 = c_arr[tau_idx + 1] - c_arr[tau_idx + 2]
            if d_0 <= 1e-18:
                return float("nan")
            ratio = (d_p1 + d_m1) / (2.0 * d_0)
            if ratio <= 1.0:
                return float("nan")
            return math.acosh(ratio) / a_lat

        m_eff_list = []
        taus_eff = []
        for tau_idx in range(1, min(6, Nt // 3)):
            d_0 = C_mean[tau_idx] - C_mean[tau_idx + 1]
            d_se = float(np.std(C_chains[:, tau_idx] - C_chains[:, tau_idx + 1], ddof=1) / math.sqrt(B)) if B > 1 else 0.0
            if d_0 > 2.5 * max(d_se, 1e-15):
                val = diff_meff_from_curve(C_mean, tau_idx)
                if math.isfinite(val):
                    taus_eff.append(tau_idx)
                    m_eff_list.append(val)

        # Primary plateau estimator: jackknife pedestal-free effective mass at tau = 2 (or 1)
        tau_pick = 2 if (2 in taus_eff) else (1 if (1 in taus_eff) else (taus_eff[0] if taus_eff else None))
        if tau_pick is not None and B > 2:
            jk_vals = []
            for drop in range(B):
                c_jk = (np.sum(C_chains, axis=0) - C_chains[drop]) / (B - 1)
                v_jk = diff_meff_from_curve(c_jk, tau_pick)
                if math.isfinite(v_jk):
                    jk_vals.append(v_jk)
            m_best = diff_meff_from_curve(C_mean, tau_pick)
            m_se = float(math.sqrt((len(jk_vals) - 1) / max(len(jk_vals), 1)) * np.std(jk_vals, ddof=0)) if len(jk_vals) > 2 else 0.0
        else:
            m_best, m_se = (m_eff_list[0], 0.0) if m_eff_list else (float("nan"), float("nan"))

        return {
            "C_mean": C_mean[: Nt // 2 + 1].tolist(),
            "C_se": C_se[: Nt // 2 + 1].tolist(),
            "tau_pick": tau_pick,
            "m_eff_by_tau": {str(t): float(v) for t, v in zip(taus_eff, m_eff_list)},
            "m_gap": float(m_best) if math.isfinite(m_best) else None,
            "m_gap_se": float(m_se) if math.isfinite(m_se) else None,
        }

    gap0 = extract_mass_gap(C0_chains)
    gap1 = extract_mass_gap(C1_chains)
    gap2 = extract_mass_gap(C2_chains)

    return {
        "tag": cfg.get("tag", f"qm1d_N{N}"),
        "config": cfg,
        "device": str(device),
        "wall_seconds": time.time() - t0,
        "hmc_diag": {
            "final_eps": eps,
            "acceptance": acc_meas,
            "mean_exp_minus_dH": exp_dH_sum,
        },
        "observables": {
            "H_virial": chain_stats(hist_E),
            "R0_2": chain_stats(hist_R0),
            "Rs_2": chain_stats(hist_Rs),
            "Y4": chain_stats(hist_Y4),
            "M3": chain_stats(hist_M3),
        },
        "correlators_and_gaps": {
            "a_lat": a_lat,
            "J0_scalar": gap0,
            "J1_shift": gap1,
            "J2_quadrupole": gap2,
            "ratio_m2_over_m0": (gap2["m_gap"] / gap0["m_gap"]) if (gap2["m_gap"] and gap0["m_gap"]) else None,
            "ratio_m2_over_m1": (gap2["m_gap"] / gap1["m_gap"]) if (gap2["m_gap"] and gap1["m_gap"]) else None,
        },
    }


# =============================================================================
# Local CPU Verification & Smoke Tests (Run BEFORE any Modal GPU dispatch!)
# =============================================================================

def run_local_smoke_tests() -> Dict[str, Any]:
    import numpy as np
    import torch

    print("=== Running Local CPU Verification & Smoke Tests ===")
    torch.set_default_dtype(torch.float64)

    # 1. Exact autograd gradient check + det M(X) >= 0 quaternionic positivity check (N=2, 3, 4)
    grad_errs = {}
    det_checks = {}
    for N in (2, 3, 4):
        D = N * N - 1
        T_np, f_np = build_suN_basis_and_f(N, need_f=True)
        # Check [T^a, T^b] = i f^{abc} T^c
        comm = np.einsum("aik,bkj->abij", T_np, T_np) - np.einsum("bik,akj->abij", T_np, T_np)
        recon = 1j * np.einsum("abc,cij->abij", f_np, T_np)
        f_err = float(np.max(np.abs(comm - recon)))
        assert f_err < 1e-13, f"f_abc error for N={N}: {f_err}"

        T_t = torch.tensor(T_np, dtype=torch.complex128)
        f_t = torch.tensor(f_np, dtype=torch.float64)
        rng = np.random.default_rng(100 + N)
        x_np = rng.normal(size=(4, 4, D))
        x_t = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)

        # Compute exact fermion determinant and check sign == +1 and Im(det) == 0
        A = -torch.einsum("ijk,bmk->bmij", f_t, x_t)
        M = torch.empty((4, 2 * D, 2 * D), dtype=torch.complex128)
        M[:, :D, :D] = -A[:, 0] + 1j * A[:, 3]
        M[:, :D, D:] = 1j * A[:, 1] + A[:, 2]
        M[:, D:, :D] = 1j * A[:, 1] - A[:, 2]
        M[:, D:, D:] = -A[:, 0] - 1j * A[:, 3]
        sign, logabsdet = torch.linalg.slogdet(M)
        sign_err = float(torch.max(torch.abs(sign - 1.0)).item())
        assert sign_err < 1e-11, f"Fermion det not positive real for N={N}: sign_err={sign_err}"
        det_checks[f"N{N}"] = {"f_abc_err": f_err, "max_sign_err": sign_err}

        # Check SU(2) exact formula det M == 4 * det(X^T X) = 4 * sum(minor^2)
        if N == 2:
            # Note: our T^a = sigma_a / sqrt(2) has f^{abc} = sqrt(2) * eps_{abc}!
            # So A_mu = -sqrt(2) eps x_mu => det M_6x6 = (sqrt(2))^6 * 4 * det(x^T x) = 32 * det(x^T x)!
            for b in range(4):
                xm = x_np[b]  # (4, 3)
                d_exact = 32.0 * float(np.linalg.det(xm.T @ xm))
                d_num = float(np.exp(logabsdet[b].item()))
                assert abs(d_num - d_exact) / max(d_exact, 1.0) < 1e-11, f"SU(2) det mismatch: {d_num} vs {d_exact}"

        # Finite-diff gradient check on full bosonic + Myers + SUSY action at a single batch element
        def eval_S(x_in):
            X = torch.einsum("md,dij->mij", x_in.to(torch.complex128), T_t)
            C12 = X[1] @ X[2] - X[2] @ X[1]
            C23 = X[2] @ X[3] - X[3] @ X[2]
            C31 = X[3] @ X[1] - X[1] @ X[3]
            C01 = X[0] @ X[1] - X[1] @ X[0]
            C02 = X[0] @ X[2] - X[2] @ X[0]
            C03 = X[0] @ X[3] - X[3] @ X[0]
            S = 0.5 * N * sum((C.real ** 2 + C.imag ** 2).sum() for C in (C12, C23, C31, C01, C02, C03))
            S = S + 0.5 * N * (1.2 * (x_in[0] ** 2).sum() + 0.7 * (x_in[1:] ** 2).sum())
            tr123 = (X[1] * C23.T).sum()
            S = S + N * 0.4 * 3.0 * (-tr123.imag)
            Am = -torch.einsum("abc,mc->mab", f_t, x_in)
            Mm = torch.empty((2 * D, 2 * D), dtype=torch.complex128)
            Mm[:D, :D] = -Am[0] + 1j * Am[3]
            Mm[:D, D:] = 1j * Am[1] + Am[2]
            Mm[D:, :D] = 1j * Am[1] - Am[2]
            Mm[D:, D:] = -Am[0] - 1j * Am[3]
            _, lad = torch.linalg.slogdet(Mm)
            return S - lad

        x0 = torch.tensor(x_np[0], dtype=torch.float64, requires_grad=True)
        g_auto = torch.autograd.grad(eval_S(x0), x0)[0].detach().numpy()
        eps_fd = 1e-6
        max_ge = 0.0
        for mu in range(4):
            for a_idx in range(min(D, 4)):
                xp = x_np[0].copy(); xp[mu, a_idx] += eps_fd
                xm = x_np[0].copy(); xm[mu, a_idx] -= eps_fd
                g_num = float((eval_S(torch.tensor(xp)) - eval_S(torch.tensor(xm))).item()) / (2.0 * eps_fd)
                max_ge = max(max_ge, abs(g_num - g_auto[mu, a_idx]))
        assert max_ge < 1e-6, f"Gradient mismatch N={N}: {max_ge}"
        grad_errs[f"N{N}"] = max_ge

    print("1. Algebra, det M >= 0, and autograd FD checks PASSED:", grad_errs, det_checks)

    # 2. Fast local CPU g=0 exact analytical control (0D N=4)
    g0_res = run_ikkt0d_hmc_core(
        dict(tag="local_g0_0d_N4", N=4, g_ym=0.0, mu0=1.5, mus=1.0, n_chains=16, n_warmup=200, n_meas=600, n_steps=10, init_eps=0.15, seed=701),
        device_str="cpu",
    )
    # Exact analytical: <T00> = (15)/(16 * 2.25) = 0.416667, <Tr_Ts> = 3*15/(16*1.0) = 2.8125, chi_norm = 1.0!
    t00_ex = 15.0 / (16.0 * 2.25)
    ts_ex = 3.0 * 15.0 / 16.0
    print(
        f"2. Local 0D g=0 control (N=4): T00={g0_res['observables']['T00']['mean']:.4f}+-{g0_res['observables']['T00']['se']:.4f} "
        f"(exact {t00_ex:.4f}), Tr_Ts={g0_res['observables']['Tr_Ts']['mean']:.4f}+-{g0_res['observables']['Tr_Ts']['se']:.4f} "
        f"(exact {ts_ex:.4f}), chi2_norm={g0_res['spin_susceptibilities']['chi2_norm']:.3f}, acc={g0_res['hmc_diag']['acceptance']:.3f}"
    )
    assert abs(g0_res["observables"]["T00"]["mean"] - t00_ex) < 3.5 * g0_res["observables"]["T00"]["se"]
    assert abs(g0_res["observables"]["Tr_Ts"]["mean"] - ts_ex) < 3.5 * g0_res["observables"]["Tr_Ts"]["se"]

    # 3. Fast local CPU SUSY N=3 pure YM SD Ward identity check (expected 6 * 8 = 48.0!)
    susy3_res = run_ikkt0d_hmc_core(
        dict(tag="local_susy_0d_N3", N=3, g_ym=1.0, mu0=0.0, mus=0.0, susy=True, n_chains=16, n_warmup=250, n_meas=500, n_steps=12, init_eps=0.06, seed=702),
        device_str="cpu",
    )
    print(
        f"3. Local 0D SUSY N=3 SD check: 4<S_YM>={susy3_res['sd_ward']['lhs']['mean']:.3f}+-{susy3_res['sd_ward']['lhs']['se']:.3f} "
        f"(exact 48.000, ratio={susy3_res['sd_ward']['ratio']:.4f}), max_sign_err={susy3_res['hmc_diag']['max_fermion_sign_err']:.2e}, "
        f"acc={susy3_res['hmc_diag']['acceptance']:.3f}"
    )
    assert abs(susy3_res["sd_ward"]["ratio"] - 1.0) < 0.05

    # 4. Fast local CPU (0+1)D g=0 N=2 thermal QM control (exact E = 9.5229, exact m_0 = m_1 = m_2 = 2.0!)
    qm_g0 = run_qm1d_hmc_core(
        dict(tag="local_qm1d_g0_N2", N=2, Nt=24, T=1.0, mu0=1.0, mus=1.0, g_ym=0.0, n_chains=16, n_warmup=250, n_meas=800, n_steps=10, init_eps=0.22, seed=703),
        device_str="cpu",
    )
    e_ex_n2 = 9.52289273
    print(
        f"4. Local 1D QM g=0 N=2 T=1.0: E_vir={qm_g0['observables']['H_virial']['mean']:.4f}+-{qm_g0['observables']['H_virial']['se']:.4f} "
        f"(exact {e_ex_n2:.4f}, tau={qm_g0['observables']['H_virial']['tau_int']:.2f}, acc={qm_g0['hmc_diag']['acceptance']:.3f}), "
        f"m0={qm_g0['correlators_and_gaps']['J0_scalar']['m_gap']}, "
        f"m1={qm_g0['correlators_and_gaps']['J1_shift']['m_gap']}, m2={qm_g0['correlators_and_gaps']['J2_quadrupole']['m_gap']}"
    )
    assert abs(qm_g0["observables"]["H_virial"]["mean"] - e_ex_n2) < 0.02 * e_ex_n2

    print("=== ALL LOCAL CPU SMOKE TESTS PASSED ===")
    return {"grad_errs": grad_errs, "det_checks": det_checks, "g0_0d": g0_res, "susy3_0d": susy3_res, "qm_g0_1d": qm_g0}


# =============================================================================
# Modal Remote GPU Functions (Strict timeout <= 1500s per worker!)
# =============================================================================

if modal is not None:
    @app.function(image=image, gpu=["H100", "A100-80GB"], timeout=1500)
    def run_ikkt0d_remote(cfg: Dict[str, Any]) -> Dict[str, Any]:
        return run_ikkt0d_hmc_core(cfg, device_str="cuda")

    @app.function(image=image, gpu=["H100", "A100-80GB"], timeout=1500)
    def run_qm1d_remote(cfg: Dict[str, Any]) -> Dict[str, Any]:
        return run_qm1d_hmc_core(cfg, device_str="cuda")

    @app.local_entrypoint()
    def main(mode: str = "validate"):
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        t_start = time.time()

        if mode == "validate":
            # 1. Exact g=0 0D & 1D controls + N=2,3 1D Thermal QM KMS cross-check!
            cfgs_0d = [
                dict(tag="val_0d_g0_N4", N=4, g_ym=0.0, mu0=1.5, mus=1.0, n_chains=32, n_warmup=500, n_meas=2000, n_steps=12, init_eps=0.14, seed=1001),
                dict(tag="val_0d_g0_N12", N=12, g_ym=0.0, mu0=1.0, mus=1.0, n_chains=32, n_warmup=500, n_meas=2000, n_steps=12, init_eps=0.10, seed=1002),
                dict(tag="val_0d_susy_N2", N=2, g_ym=1.0, mu0=0.0, mus=0.0, susy=True, n_chains=32, n_warmup=600, n_meas=2500, n_steps=12, init_eps=0.08, seed=1003),
                dict(tag="val_0d_susy_N3", N=3, g_ym=1.0, mu0=0.0, mus=0.0, susy=True, n_chains=32, n_warmup=600, n_meas=2500, n_steps=12, init_eps=0.06, seed=1004),
            ]
            cfgs_1d = [
                # g=0 controls N=2, 3 (must match Weyl-Haar < 1% / < 2 sigma!)
                dict(tag="val_1d_g0_N2_T1", N=2, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=0.0, n_chains=32, n_warmup=600, n_meas=2400, n_steps=12, init_eps=0.22, seed=1101),
                dict(tag="val_1d_g0_N3_T1", N=3, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=0.0, n_chains=32, n_warmup=600, n_meas=2400, n_steps=12, init_eps=0.18, seed=1102),
                # Direct Part 2 KMS cross-checks at N=2, 3, T=1.0:
                dict(tag="kms_chk_1d_pureYM_N2_T1", N=2, Nt=32, T=1.0, mu0=0.0, mus=0.0, g_ym=1.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.14, seed=1103),
                dict(tag="kms_chk_1d_pureYM_N3_T1", N=3, Nt=32, T=1.0, mu0=0.0, mus=0.0, g_ym=1.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.10, seed=1104),
                dict(tag="kms_chk_1d_massYM_N2_T1", N=2, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=1.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.14, seed=1105),
                dict(tag="kms_chk_1d_massYM_N3_T1", N=3, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=1.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.10, seed=1106),
                dict(tag="kms_chk_1d_aniso_N2_T1", N=2, Nt=32, T=1.0, mu0=2.0, mus=1.0, g_ym=1.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.12, seed=1107),
                dict(tag="kms_chk_1d_aniso_N3_T1", N=3, Nt=32, T=1.0, mu0=2.0, mus=1.0, g_ym=1.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.09, seed=1108),
                dict(tag="kms_chk_1d_myers15_N2_T1", N=2, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=1.0, alpha=1.5, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.10, seed=1109),
                dict(tag="kms_chk_1d_myers20_N2_T1", N=2, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=1.0, alpha=2.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.08, seed=1110),
                dict(tag="kms_chk_1d_myers20_N3_T1", N=3, Nt=32, T=1.0, mu0=1.0, mus=1.0, g_ym=1.0, alpha=2.0, n_chains=32, n_warmup=800, n_meas=2500, n_steps=12, init_eps=0.06, seed=1111),
            ]
            print(f"Launching Modal GPU VALIDATION batch: {len(cfgs_0d)} 0D + {len(cfgs_1d)} 1D ensembles...")
            fut0 = list(run_ikkt0d_remote.map(cfgs_0d))
            fut1 = list(run_qm1d_remote.map(cfgs_1d))
            payload = {
                "mode": "validate",
                "total_wall_sec": time.time() - t_start,
                "runs_0d": fut0,
                "runs_1d": fut1,
            }
            out_path = OUT_DIR / "results_part3_modal_validation.json"
            out_path.write_text(json.dumps(payload, indent=2))
            print(f"VALIDATION COMPLETE in {payload['total_wall_sec']:.1f}s -> {out_path}")
            return

        if mode == "prod_all":
            cfgs_0d: List[Dict[str, Any]] = []
            # A. Isotropic Pure 4D Euclidean IKKT: Bosonic N=4, 8, 12, 16 vs Exact Dynamical SUSY N=4, 6, 8
            for idx, N in enumerate((4, 8, 12, 16)):
                cfgs_0d.append(dict(
                    tag=f"iso_bos_N{N}", N=N, g_ym=1.0, mu0=0.0, mus=0.0, alpha=0.0, susy=False,
                    n_chains=32, n_warmup=550, n_meas=1600, n_steps=10, init_eps=0.06 / math.sqrt(N / 4.0), seed=2001 + idx,
                ))
            for idx, N in enumerate((4, 6, 8)):
                cfgs_0d.append(dict(
                    tag=f"iso_susy_N{N}", N=N, g_ym=1.0, mu0=0.0, mus=0.0, alpha=0.0, susy=True,
                    n_chains=24 if N <= 6 else 16, n_warmup=500, n_meas=1500 if N <= 6 else 1100,
                    n_steps=10, init_eps=0.05 / math.sqrt(N / 4.0), seed=2101 + idx,
                ))

            # B. Myers-Deformed (3+1)D Fuzzy-Sphere Transition Sweep (mu0=0.5, mus=0.0, scaled alpha*sqrt(N))
            # Bosonic N=4, 8, 12, 16 across transition, plus Exact SUSY N=4, 6, 8 across transition!
            for N in (4, 8, 12, 16):
                a_tilde_list = [0.0, 0.8, 1.4, 1.8, 2.2, 2.8, 3.6] if N in (8, 12) else [0.0, 1.4, 2.2, 3.6]
                for ia, a_t in enumerate(a_tilde_list):
                    al = a_t / math.sqrt(float(N))
                    cfgs_0d.append(dict(
                        tag=f"myers_bos_N{N}_at{a_t:.1f}", N=N, g_ym=1.0, mu0=0.5, mus=0.0, alpha=al, susy=False,
                        init_fuzzy=(a_t >= 1.8), n_chains=32, n_warmup=600, n_meas=1600,
                        n_steps=10, init_eps=0.05 / math.sqrt(N / 4.0), seed=2200 + 10 * N + ia,
                    ))
            for N in (4, 6, 8):
                a_tilde_list = [0.0, 1.4, 2.2, 3.6] if N != 6 else [0.0, 1.0, 1.6, 2.2, 2.8, 3.6]
                for ia, a_t in enumerate(a_tilde_list):
                    al = a_t / math.sqrt(float(N))
                    cfgs_0d.append(dict(
                        tag=f"myers_susy_N{N}_at{a_t:.1f}", N=N, g_ym=1.0, mu0=0.5, mus=0.0, alpha=al, susy=True,
                        init_fuzzy=(a_t >= 1.8), n_chains=16, n_warmup=500, n_meas=1100,
                        n_steps=10, init_eps=0.04 / math.sqrt(N / 4.0), seed=2500 + 10 * N + ia,
                    ))

            # C. Lorentzian-Regulated KNT Constrained 4-Matrix IKKT (N=4, 8, 12, 16)
            for idx, N in enumerate((4, 8, 12, 16)):
                for c0_idx, c0 in enumerate((1.0, 0.25)):
                    cfgs_0d.append(dict(
                        tag=f"knt_lor_N{N}_c0_{c0:.2f}", N=N, g_ym=1.0, mu0=0.0, mus=0.5, alpha=0.0, susy=False,
                        knt_kappa=2.0, knt_gamma=200.0, c_temp_comm=c0, measure_lorentzian_phase=True,
                        n_chains=32, n_warmup=550, n_meas=1500, n_steps=10, init_eps=0.035 / math.sqrt(N / 4.0),
                        seed=2800 + 10 * idx + c0_idx,
                    ))

            # D. (0+1)D Thermal Correlator Spectral Mass Gaps (m_{J=0}, m_{J=1}, m_{J=2}) for N=4, 8 across alpha!
            cfgs_1d = [
                dict(tag="corr_1d_N4_a0.0", N=4, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=1.0, alpha=0.0, n_chains=32, n_warmup=600, n_meas=1600, n_steps=10, init_eps=0.10, seed=3001),
                dict(tag="corr_1d_N4_a1.2", N=4, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=1.0, alpha=1.2, n_chains=32, n_warmup=600, n_meas=1600, n_steps=10, init_eps=0.08, seed=3002),
                dict(tag="corr_1d_N4_a1.8", N=4, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=1.0, alpha=1.8, n_chains=32, n_warmup=600, n_meas=1600, n_steps=10, init_eps=0.06, seed=3003),
                dict(tag="corr_1d_N8_a0.0", N=8, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=1.0, alpha=0.0, n_chains=24, n_warmup=600, n_meas=1400, n_steps=10, init_eps=0.06, seed=3004),
                dict(tag="corr_1d_N8_a1.0", N=8, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=1.0, alpha=1.0, n_chains=24, n_warmup=600, n_meas=1400, n_steps=10, init_eps=0.05, seed=3005),
                dict(tag="corr_1d_N8_a1.5", N=8, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=1.0, alpha=1.5, n_chains=24, n_warmup=600, n_meas=1400, n_steps=10, init_eps=0.04, seed=3006),
            ]

            print(f"Launching Modal GPU PRODUCTION batch CONCURRENTLY: {len(cfgs_0d)} 0D + {len(cfgs_1d)} 1D ensembles...")
            handles_0d = [run_ikkt0d_remote.spawn(c) for c in cfgs_0d]
            handles_1d = [run_qm1d_remote.spawn(c) for c in cfgs_1d]
            res_0d = [h.get() for h in handles_0d]
            res_1d = [h.get() for h in handles_1d]
            payload = {
                "mode": "prod_all",
                "total_wall_sec": time.time() - t_start,
                "n_0d": len(res_0d),
                "n_1d": len(res_1d),
                "runs_0d": res_0d,
                "runs_1d": res_1d,
            }
            out_path = OUT_DIR / "results_part3_modal_production.json"
            out_path.write_text(json.dumps(payload, indent=2))
            print(f"PRODUCTION COMPLETE in {payload['total_wall_sec']:.1f}s -> {out_path}")
            return

        raise ValueError(f"Unknown mode: {mode}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-smoke", action="store_true")
    args = parser.parse_args()
    if args.local_smoke:
        run_local_smoke_tests()
    else:
        print("Use --local-smoke locally or `modal run modal_mini_ikkt_4d.py --mode validate|prod_all`.")
