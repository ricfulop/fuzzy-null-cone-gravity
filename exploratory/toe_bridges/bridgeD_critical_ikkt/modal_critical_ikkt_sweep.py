#!/usr/bin/env python3
"""Part 2 of Bridge D: D=4, 6, 10 IKKT HMC Dimensional Sweep & Correlator Gaps.

Usage:
  python3 modal_critical_ikkt_sweep.py --local-smoke
  modal run modal_critical_ikkt_sweep.py --mode validate|prod_all|bench_d10
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

try:
    import modal
except ImportError:
    modal = None

OUT_DIR = Path(
    os.environ.get(
        "BRIDGE_D_OUT_DIR",
        "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01",
    )
)

if modal is not None:
    app = modal.App("bridgeD-critical-ikkt-d4-d6-d10")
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
            B[i, j] = -1.0j / math.sqrt(2.0)
            B[j, i] = 1.0j / math.sqrt(2.0)
            T_list.append(B)
    for k in range(1, N):
        Dm = np.zeros((N, N), dtype=np.complex128)
        for i in range(k):
            Dm[i, i] = 1.0
        Dm[k, k] = -float(k)
        Dm /= math.sqrt(k * (k + 1.0))
        T_list.append(Dm)
    T_arr = np.stack(T_list, axis=0)
    d = N * N - 1
    assert T_arr.shape == (d, N, N)

    f_abc = None
    if need_f:
        prod = np.einsum("aik,bkj->abij", T_arr, T_arr)
        comm = prod - np.swapaxes(prod, 0, 1)
        f_raw = -1.0j * np.einsum("abij,cji->abc", comm, T_arr)
        assert float(np.max(np.abs(f_raw.imag))) < 1e-13
        f_abc = np.ascontiguousarray(f_raw.real, dtype=np.float64)
    return T_arr, f_abc


def build_weyl_spinor_matrices(D: int):
    """Build D-dimensional Euclidean Weyl/MW spinor matrices Sigma^mu (mu = 0..D-1)
    for D in {4, 6, 10}. Self-contained for remote Modal execution.
    """
    import numpy as np

    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    if D == 4:
        return np.stack([-np.eye(2, dtype=np.complex128), 1.0j * s1, 1.0j * s2, 1.0j * s3], axis=0)
    if D == 6:
        I2 = np.eye(2, dtype=np.complex128)
        sp = [
            np.kron(s1, s3),
            np.kron(s2, s3),
            np.kron(I2, s1),
            np.kron(I2, s2),
            np.kron(s3, s3),
        ]
        return np.stack([1.0j * np.eye(4, dtype=np.complex128)] + sp, axis=0)
    if D == 10:
        I2 = np.eye(2, dtype=np.float64)
        rs1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
        rs3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
        eps = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
        taus = [
            np.kron(np.kron(eps, eps), eps),
            np.kron(np.kron(I2, rs1), eps),
            np.kron(np.kron(I2, rs3), eps),
            np.kron(np.kron(rs1, eps), I2),
            np.kron(np.kron(rs3, eps), I2),
            np.kron(np.kron(eps, I2), rs1),
            np.kron(np.kron(eps, I2), rs3),
        ]
        I8 = np.eye(8, dtype=np.float64)
        g_real = [np.kron(eps, t) for t in taus] + [np.kron(rs1, I8), np.kron(rs3, I8)]
        sigs = [1.0j * np.eye(16, dtype=np.complex128)] + [g.astype(np.complex128) for g in g_real]
        return np.stack(sigs, axis=0)
    raise ValueError(f"Unsupported dimension D={D}; expected 4, 6, or 10.")


def su2_fuzzy_init_coords(N: int, T_np, scale: float, sign_3: float = 1.0):
    """Build su(N) adjoint coordinates for a scaled spin-(N-1)/2 fuzzy sphere."""
    import numpy as np

    d_sun = N * N - 1
    j0 = 0.5 * (N - 1)
    J1 = np.zeros((N, N), dtype=np.complex128)
    J2 = np.zeros((N, N), dtype=np.complex128)
    J3 = np.diag([j0 - a for a in range(N)]).astype(np.complex128)
    for a in range(N - 1):
        m_v = j0 - (a + 1)
        val = math.sqrt((j0 - m_v) * (j0 + m_v + 1.0))
        J1[a, a + 1] = J1[a + 1, a] = 0.5 * val
        J2[a, a + 1] = -0.5j * val
        J2[a + 1, a] = 0.5j * val
    coords = np.zeros((3, d_sun), dtype=np.float64)
    for k, Jk in enumerate((J1, J2, sign_3 * J3)):
        coords[k] = np.einsum("ij,dji->d", scale * Jk, T_np).real
    return coords


def eval_0d_fermion_matrix(x, f_t, sigs_t):
    """Assemble batched 0D IKKT Dirac/Majorana-Weyl fermion operator M(X)."""
    import torch

    k_weyl = sigs_t.shape[1]
    d_sun = x.shape[-1]
    A = -torch.einsum("ijc,bmc->bmij", f_t, x)
    return torch.einsum("msp,bmij->bsipj", sigs_t, A.to(torch.complex128)).reshape(
        x.shape[0], k_weyl * d_sun, k_weyl * d_sun
    )


def eval_0d_action_and_parts(
    x,
    T_t,
    N: int,
    D_dim: int,
    g_ym: float = 1.0,
    c_temp_comm: float = 1.0,
    mu0: float = 0.0,
    mu3: float = 0.0,
    mu_int: float = 0.0,
    alpha: float = 0.0,
    knt_kappa=None,
    knt_gamma: float = 200.0,
    susy: bool = False,
    f_t=None,
    sigs_t=None,
    compute_det_sign: bool = False,
):
    """Compute batched 0D IKKT Euclidean action (bosonic + Myers + KNT + PQ-SUSY)."""
    import torch

    X = torch.einsum("bmd,dij->bmij", x.to(torch.complex128), T_t)
    P = torch.matmul(X[:, :, None, :, :], X[:, None, :, :, :])
    C = P - P.transpose(1, 2)
    pair_norm2 = (C.real ** 2 + C.imag ** 2).sum(dim=(-1, -2))

    tr_0s = pair_norm2[:, 0, 1:].sum(dim=-1)
    tr_ss = 0.5 * pair_norm2[:, 1:, 1:].sum(dim=(-1, -2))
    S_ym = 0.5 * N * (g_ym ** 2) * (tr_ss + c_temp_comm * tr_0s)

    tr_x0_sq = (x[:, 0] ** 2).sum(dim=-1)
    tr_x3_sq = (x[:, 1:4] ** 2).sum(dim=(-1, -2))
    tr_xint_sq = (x[:, 4:] ** 2).sum(dim=(-1, -2)) if D_dim > 4 else torch.zeros_like(tr_x0_sq)
    S_mass = 0.5 * N * ((mu0 ** 2) * tr_x0_sq + (mu3 ** 2) * tr_x3_sq + (mu_int ** 2) * tr_xint_sq)

    C23 = C[:, 2, 3]
    tr_x1_c23 = (X[:, 1] * C23.transpose(-1, -2)).sum(dim=(-1, -2))
    M3_tr = 3.0 * (-tr_x1_c23.imag)
    S_myers = N * alpha * M3_tr

    S_knt = torch.zeros_like(S_ym)
    if knt_kappa is not None:
        S_knt = 0.5 * (N * N) * knt_gamma * ((tr_x0_sq / float(N) - float(knt_kappa)) ** 2)

    S_ferm = torch.zeros_like(S_ym)
    det_sign_re = torch.ones_like(S_ym)
    det_sign_im = torch.zeros_like(S_ym)
    M_ferm = None
    if susy:
        M_ferm = eval_0d_fermion_matrix(x, f_t, sigs_t)
        sign, logabsdet = torch.linalg.slogdet(M_ferm)
        fac = 0.5 if D_dim == 10 else 1.0
        S_ferm = -fac * logabsdet
        if compute_det_sign:
            det_sign_re = sign.real
            det_sign_im = sign.imag

    S_tot = S_ym + S_mass + S_myers + S_knt + S_ferm
    return S_tot, {
        "S_ym": S_ym,
        "S_mass": S_mass,
        "S_myers": S_myers,
        "S_knt": S_knt,
        "S_ferm": S_ferm,
        "tr_ss": tr_ss,
        "tr_0s": tr_0s,
        "M3_tr": M3_tr,
        "det_sign_re": det_sign_re,
        "det_sign_im": det_sign_im,
        "M_ferm": M_ferm,
    }


def project_so3_quadrupole(T3_blk):
    """Project (..., 3, 3) moment tensors onto the 5 orthonormal SO(3) spin-2 components."""
    import torch

    rt2 = math.sqrt(2.0)
    rt6 = math.sqrt(6.0)
    return torch.stack([
        (T3_blk[..., 0, 0] - T3_blk[..., 1, 1]) / rt2,
        (T3_blk[..., 0, 0] + T3_blk[..., 1, 1] - 2.0 * T3_blk[..., 2, 2]) / rt6,
        rt2 * T3_blk[..., 0, 1],
        rt2 * T3_blk[..., 0, 2],
        rt2 * T3_blk[..., 1, 2],
    ], dim=-1)


def pfaffian_slog_np(A) -> Tuple[complex, float]:
    """Exact O(n^3) Parlett-Reid skew-symmetric Pfaffian returning (unit_phase, log_abs_pf).
    Avoids floating-point overflow for large n (e.g. n = 240..1008 in D=10 IKKT).
    """
    import numpy as np

    n = A.shape[0]
    assert n % 2 == 0
    M = np.array(A, dtype=np.complex128, copy=True)
    M = 0.5 * (M - M.T)
    phase = 1.0 + 0.0j
    log_abs = 0.0
    for k in range(0, n, 2):
        sub = np.abs(M[k + 1:, k])
        p = int(np.argmax(sub)) + (k + 1)
        piv = M[p, k]
        apiv = abs(piv)
        if apiv < 1e-30:
            return 0.0 + 0.0j, float("-inf")
        if p != k + 1:
            M[[k + 1, p], :] = M[[p, k + 1], :]
            M[:, [k + 1, p]] = M[:, [p, k + 1]]
            phase = -phase
        a = M[k, k + 1]
        aa = abs(a)
        phase *= a / aa
        log_abs += math.log(aa)
        if k + 2 < n:
            rk = M[k, k + 2:].copy()
            rk1 = M[k + 1, k + 2:].copy()
            M[k + 2:, k + 2:] += (np.outer(rk1, rk) - np.outer(rk, rk1)) / a
    return phase, log_abs


def exact_free_su2_dmat_energy(D: int, T: float, mu0: float = 1.0, mus: float = 1.0, n_grid: int = 120) -> float:
    """Exact Weyl-Haar free thermal energy for g=0 SU(2) D-matrix quantum mechanics.
    Uses pure-Python trapezoidal rule on [0, pi] (exponentially convergent for analytic periodic integrands).
    """
    beta = 1.0 / T
    q0 = math.exp(-beta * mu0)
    qs = math.exp(-beta * mus)
    Z_tot = 0.0
    dZ_tot = 0.0
    for k in range(n_grid):
        th = math.pi * (k + 0.5) / float(n_grid)
        w = math.pi / float(n_grid)
        haar = (2.0 / math.pi) * (math.sin(th) ** 2)
        c2 = math.cos(2.0 * th)
        den0 = (1.0 - q0) * (1.0 - 2.0 * q0 * c2 + q0 * q0)
        dens = (1.0 - qs) * (1.0 - 2.0 * qs * c2 + qs * qs)
        z0 = 1.0 / den0
        zs = 1.0 / dens
        dz0 = -mu0 * (q0 / (1.0 - q0) + (2.0 * q0 * c2 - 2.0 * q0 * q0) / (1.0 - 2.0 * q0 * c2 + q0 * q0))
        dzs = -mus * (qs / (1.0 - qs) + (2.0 * qs * c2 - 2.0 * qs * qs) / (1.0 - 2.0 * qs * c2 + qs * qs))
        term = w * haar * z0 * (zs ** (D - 1))
        Z_tot += term
        dZ_tot += term * (dz0 + (D - 1) * dzs)
    e_zpe = 1.5 * mu0 + 1.5 * (D - 1) * mus
    return e_zpe - (dZ_tot / Z_tot)


def madras_sokal_tau_int(series_2d) -> float:
    import numpy as np

    arr = np.asarray(series_2d, dtype=np.float64)
    if arr.ndim == 1:
        arr = arr[:, None]
    n_t, _ = arr.shape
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


def chain_tensor_variance_stats(obs_samples, dof_scale: float) -> Dict[str, Any]:
    """Compute variance per orthonormal component with pooled & within-chain means.
    obs_samples: shape (n_meas, n_chains, M_entries), where sum_entries Var(entry) = dof_scale * Var_per_comp.
    """
    import numpy as np

    arr = np.asarray(obs_samples, dtype=np.float64)
    if arr.ndim == 2:
        arr = arr[:, :, None]
    _, n_c, _ = arr.shape
    c_vars_within = np.zeros(n_c, dtype=np.float64)
    for c in range(n_c):
        v_k = np.var(arr[:, c, :], axis=0, ddof=1)
        c_vars_within[c] = float(np.sum(v_k) / dof_scale)
    g_mean = np.mean(arr, axis=(0, 1), keepdims=True)
    c_vars_pooled = np.sum(np.mean((arr - g_mean) ** 2, axis=0), axis=-1) / dof_scale
    mean_v = float(np.mean(c_vars_pooled))
    se_v = float(np.std(c_vars_pooled, ddof=1) / math.sqrt(n_c)) if n_c > 1 else 0.0
    return {
        "mean": mean_v,
        "se": se_v,
        "within_chain_mean": float(np.mean(c_vars_within)),
        "per_chain_pooled": c_vars_pooled,
        "per_chain_within": c_vars_within,
    }


def run_critical_0d_hmc_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    seed = int(cfg.get("seed", 20261210))
    torch.manual_seed(seed)
    np.random.seed(seed)

    D_dim = int(cfg["D"])
    assert D_dim in (4, 6, 10)
    N = int(cfg["N"])
    d_sun = N * N - 1
    B = int(cfg.get("n_chains", 16))
    n_warmup = int(cfg.get("n_warmup", 500))
    n_meas = int(cfg.get("n_meas", 1400))
    n_steps = int(cfg.get("n_steps", 10))
    eps = float(cfg.get("init_eps", 0.06))

    g_ym = float(cfg.get("g_ym", 1.0))
    mu0 = float(cfg.get("mu0", 0.0))
    mu3 = float(cfg.get("mu3", cfg.get("mus", 0.0)))
    mu_int = float(cfg.get("mu_int", cfg.get("mus", 0.0)))
    alpha = float(cfg.get("alpha", 0.0))
    susy = bool(cfg.get("susy", False))
    knt_kappa = cfg.get("knt_kappa", None)
    knt_gamma = float(cfg.get("knt_gamma", 200.0))
    c_temp_comm = float(cfg.get("c_temp_comm", 1.0))
    measure_lorentzian_phase = bool(cfg.get("measure_lorentzian_phase", False))
    init_fuzzy = bool(cfg.get("init_fuzzy", False))
    pf_stride = int(cfg.get("pf_stride", 5))

    T_np, f_np = build_suN_basis_and_f(N, need_f=susy)
    T_t = torch.tensor(T_np, dtype=torch.complex128, device=device)
    f_t = torch.tensor(f_np, dtype=torch.float64, device=device) if susy else None
    sigs_t = torch.tensor(build_weyl_spinor_matrices(D_dim), dtype=torch.complex128, device=device) if susy else None

    def action_and_parts(x: torch.Tensor, compute_det_sign: bool = False):
        return eval_0d_action_and_parts(
            x, T_t, N, D_dim, g_ym=g_ym, c_temp_comm=c_temp_comm,
            mu0=mu0, mu3=mu3, mu_int=mu_int, alpha=alpha,
            knt_kappa=knt_kappa, knt_gamma=knt_gamma, susy=susy,
            f_t=f_t, sigs_t=sigs_t, compute_det_sign=compute_det_sign,
        )

    def grad_action(x: torch.Tensor):
        x_req = x.detach().requires_grad_(True)
        S_tot, _ = action_and_parts(x_req, compute_det_sign=False)
        g = torch.autograd.grad(S_tot.sum(), x_req)[0]
        return S_tot.detach(), g.detach()

    init_scale = 0.55 if susy else 0.35
    x = init_scale * torch.randn((B, D_dim, d_sun), dtype=torch.float64, device=device) / math.sqrt(float(N))
    if init_fuzzy and abs(alpha) > 1e-6:
        disc = max(0.0, 9.0 * alpha * alpha - 8.0 * mu3 * mu3)
        c_fs = (3.0 * abs(alpha) + math.sqrt(disc)) / 4.0
        sgn_a = 1.0 if alpha > 0 else -1.0
        J_coords = su2_fuzzy_init_coords(N, T_np, c_fs, sign_3=sgn_a)
        J_t = torch.tensor(J_coords, dtype=torch.float64, device=device)
        x[: B // 2, 1:4, :] = J_t[None, :, :] + 0.05 * torch.randn((B // 2, 3, d_sun), dtype=torch.float64, device=device)

    if knt_kappa is not None:
        nrm0 = torch.sqrt((x[:, 0] ** 2).sum(dim=-1, keepdim=True) / float(N)).clamp(min=1e-6)
        x[:, 0] = x[:, 0] * (math.sqrt(float(knt_kappa)) / nrm0)

    total_traj = n_warmup + n_meas
    acc_meas = 0.0
    exp_dH_sum = 0.0
    abs_dH_sum = 0.0

    n_sp = D_dim - 1
    k_h_sp = (n_sp * (n_sp + 1)) // 2 - 1

    hist_sd = np.zeros((n_meas, B), dtype=np.float64)
    hist_sym = np.zeros((n_meas, B), dtype=np.float64)
    hist_T00 = np.zeros((n_meas, B), dtype=np.float64)
    hist_T3 = np.zeros((n_meas, B), dtype=np.float64)
    hist_Tint = np.zeros((n_meas, B), dtype=np.float64)
    hist_Tsp = np.zeros((n_meas, B), dtype=np.float64)
    hist_M3 = np.zeros((n_meas, B), dtype=np.float64)
    hist_eigsD = np.zeros((n_meas, B, D_dim), dtype=np.float64)
    hist_eigsSp = np.zeros((n_meas, B, n_sp), dtype=np.float64)
    hist_eigs3 = np.zeros((n_meas, B, 3), dtype=np.float64)

    hist_O0_so3 = np.zeros((n_meas, B, 1), dtype=np.float64)
    hist_h2_so3 = np.zeros((n_meas, B, 5), dtype=np.float64)
    hist_O0_sp = np.zeros((n_meas, B, 1), dtype=np.float64)
    hist_h2_sp_flat = np.zeros((n_meas, B, n_sp * n_sp), dtype=np.float64)

    hist_det_re = np.zeros((n_meas, B), dtype=np.float64)
    hist_det_im = np.zeros((n_meas, B), dtype=np.float64)
    pf_phase_re_list: List[float] = []
    pf_phase_im_list: List[float] = []

    hist_cos_SL = np.zeros((n_meas, B), dtype=np.float64)
    hist_sin_SL = np.zeros((n_meas, B), dtype=np.float64)

    band_all_acc = np.zeros(N, dtype=np.float64)
    band_3d_acc = np.zeros(N, dtype=np.float64)
    band_int_acc = np.zeros(N, dtype=np.float64)
    band_cnt = 0

    S_cur, g_cur = grad_action(x)
    early_acc = torch.zeros(B, dtype=torch.int64, device=device)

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
        dH = torch.where(finite_ok & torch.isfinite(H1 - H0), H1 - H0, torch.full_like(H0, 1e9))
        log_u = torch.log(torch.rand(B, dtype=torch.float64, device=device).clamp(min=1e-15))
        accept = (log_u < -dH) & finite_ok

        x = torch.where(accept[:, None, None], xq, x)
        S_cur = torch.where(accept, S_q, S_cur)
        g_cur = torch.where(accept[:, None, None], g_q, g_cur)
        acc_rate_step = float(accept.to(torch.float64).mean().item())

        if it < n_warmup:
            early_acc = early_acc + accept.to(torch.int64)
            if it < int(0.8 * n_warmup):
                if acc_rate_step < 0.65:
                    eps = max(1e-4, eps * 0.96)
                elif acc_rate_step > 0.85:
                    eps = min(0.5, eps * 1.03)
            # Re-seed chains that stayed completely frozen on initial det(M)~0 barriers.
            if it == min(40, int(0.25 * n_warmup)):
                stuck = early_acc == 0
                if int(stuck.sum().item()) > 0 and knt_kappa is None and not init_fuzzy:
                    x_re = 0.55 * torch.randn_like(x) / math.sqrt(float(N))
                    x = torch.where(stuck[:, None, None], x_re, x)
                    S_cur, g_cur = grad_action(x)
            continue

        m = it - n_warmup
        acc_meas += acc_rate_step / n_meas
        dH_np = torch.clamp(dH, -50.0, 50.0).detach().cpu().numpy()
        exp_dH_sum += float(np.mean(np.exp(-dH_np))) / n_meas
        abs_dH_sum += float(np.mean(np.abs(dH_np))) / n_meas

        with torch.no_grad():
            _, parts = action_and_parts(x, compute_det_sign=susy)
            sd_lhs = 4.0 * parts["S_ym"] + 2.0 * parts["S_mass"] + 3.0 * parts["S_myers"]
            hist_sd[m] = sd_lhs.cpu().numpy()
            hist_sym[m] = parts["S_ym"].cpu().numpy()
            hist_M3[m] = (parts["M3_tr"] / float(N * N)).cpu().numpy()

            if susy:
                hist_det_re[m] = parts["det_sign_re"].cpu().numpy()
                hist_det_im[m] = parts["det_sign_im"].cpu().numpy()
                if D_dim == 10 and (m % pf_stride == 0):
                    M_cpu = parts["M_ferm"].cpu().numpy()
                    for b_i in range(min(B, 4)):
                        ph, _ = pfaffian_slog_np(M_cpu[b_i])
                        pf_phase_re_list.append(float(ph.real))
                        pf_phase_im_list.append(float(ph.imag))

            TD = torch.einsum("bmd,bnd->bmn", x, x) / float(N)
            hist_T00[m] = TD[:, 0, 0].cpu().numpy()
            T3_blk = TD[:, 1:4, 1:4]
            tr3 = T3_blk[:, 0, 0] + T3_blk[:, 1, 1] + T3_blk[:, 2, 2]
            Tsp_blk = TD[:, 1:, 1:]
            tr_sp = torch.diagonal(Tsp_blk, dim1=-2, dim2=-1).sum(dim=-1)
            tr_int = tr_sp - tr3
            hist_T3[m] = tr3.cpu().numpy()
            hist_Tint[m] = tr_int.cpu().numpy()
            hist_Tsp[m] = tr_sp.cpu().numpy()

            hist_eigsD[m] = torch.linalg.eigvalsh(TD).cpu().numpy()[:, ::-1]
            hist_eigsSp[m] = torch.linalg.eigvalsh(Tsp_blk).cpu().numpy()[:, ::-1]
            hist_eigs3[m] = torch.linalg.eigvalsh(T3_blk).cpu().numpy()[:, ::-1]

            hist_O0_so3[m, :, 0] = tr3.cpu().numpy()
            hist_h2_so3[m] = project_so3_quadrupole(T3_blk).cpu().numpy()

            hist_O0_sp[m, :, 0] = tr_sp.cpu().numpy()
            I_sp = torch.eye(n_sp, dtype=torch.float64, device=device)[None, :, :]
            h_sp = Tsp_blk - (tr_sp[:, None, None] / float(n_sp)) * I_sp
            hist_h2_sp_flat[m] = h_sp.reshape(B, n_sp * n_sp).cpu().numpy()

            if measure_lorentzian_phase:
                S_L = 0.5 * N * (parts["tr_ss"] - parts["tr_0s"])
                hist_cos_SL[m] = torch.cos(S_L).cpu().numpy()
                hist_sin_SL[m] = torch.sin(S_L).cpu().numpy()

            if knt_kappa is not None and (m % 5 == 0):
                X_mat = torch.einsum("bmd,dij->bmij", x.to(torch.complex128), T_t)
                _, evecs0 = torch.linalg.eigh(X_mat[:, 0])
                U_dag = evecs0.conj().transpose(-1, -2)
                X_rot = torch.einsum("bij,bmjk,bkl->bmil", U_dag, X_mat[:, 1:], evecs0)
                sq_rot = X_rot.real ** 2 + X_rot.imag ** 2
                sq_3d = sq_rot[:, :3].sum(dim=1).mean(dim=0).cpu().numpy()
                sq_int = sq_rot[:, 3:].sum(dim=1).mean(dim=0).cpu().numpy() if D_dim > 4 else np.zeros((N, N))
                sq_all = sq_3d + sq_int
                for d_off in range(N):
                    band_all_acc[d_off] += float(np.mean(np.diagonal(sq_all, offset=d_off)))
                    band_3d_acc[d_off] += float(np.mean(np.diagonal(sq_3d, offset=d_off)))
                    if D_dim > 4:
                        band_int_acc[d_off] += float(np.mean(np.diagonal(sq_int, offset=d_off)))
                band_cnt += 1

    n_ferm_half = (D_dim - 2) if susy else 0
    sd_expected = float((D_dim + n_ferm_half) * d_sun)
    sd_st = chain_stats(hist_sd)
    T00_st = chain_stats(hist_T00)
    T3_st = chain_stats(hist_T3)
    Tint_st = chain_stats(hist_Tint)
    Tsp_st = chain_stats(hist_Tsp)
    M3_st = chain_stats(hist_M3)
    eigsD_st = [chain_stats(hist_eigsD[:, :, k]) for k in range(D_dim)]
    eigsSp_st = [chain_stats(hist_eigsSp[:, :, k]) for k in range(n_sp)]
    eigs3_st = [chain_stats(hist_eigs3[:, :, k]) for k in range(3)]

    def summarize_spin_susceptibility(hist_O0, hist_h2, dof_h2: float, n_sub: int, T_mean: float, include_dims: bool = False) -> Dict[str, Any]:
        chi0_info = chain_tensor_variance_stats(hist_O0, dof_scale=1.0)
        chi2_info = chain_tensor_variance_stats(hist_h2, dof_scale=dof_h2)
        sig_sq = (float(N) / (float(n_sub) * float(d_sun))) * T_mean
        chi0_gauss = (2.0 * float(n_sub) * d_sun / (N * N)) * (sig_sq ** 2)
        chi2_gauss = (2.0 * d_sun / (N * N)) * (sig_sq ** 2)
        chi0_norm = chi0_info["mean"] / max(chi0_gauss, 1e-18)
        chi2_norm = chi2_info["mean"] / max(chi2_gauss, 1e-18)
        m20_pooled = math.sqrt(max(chi0_norm, 1e-15) / max(chi2_norm, 1e-15))
        r20_chains = np.sqrt(
            np.maximum(chi0_info["per_chain_pooled"] / max(chi0_gauss, 1e-18), 1e-12)
            / np.maximum(chi2_info["per_chain_pooled"] / max(chi2_gauss, 1e-18), 1e-12)
        )
        se_m20 = float(np.std(r20_chains, ddof=1) / math.sqrt(B)) if B > 1 else 0.0
        m20_within = math.sqrt(
            max(chi0_info["within_chain_mean"] / max(chi0_gauss, 1e-18), 1e-15)
            / max(chi2_info["within_chain_mean"] / max(chi2_gauss, 1e-18), 1e-15)
        )
        out_s: Dict[str, Any] = {}
        if include_dims:
            out_s["n_sp"] = int(n_sub)
            out_s["k_quad_components"] = int(dof_h2)
        out_s.update({
            "chi0_mean": chi0_info["mean"],
            "chi0_se": chi0_info["se"],
            "chi0_within": chi0_info["within_chain_mean"],
            "chi2_mean": chi2_info["mean"],
            "chi2_se": chi2_info["se"],
            "chi2_within": chi2_info["within_chain_mean"],
            "chi0_gauss_ref": chi0_gauss,
            "chi2_gauss_ref": chi2_gauss,
            "chi0_norm": chi0_norm,
            "chi2_norm": chi2_norm,
            "m2_over_m0_eff": m20_pooled,
            "m2_over_m0_se": se_m20,
            "m2_over_m0_within": m20_within,
        })
        return out_s

    so3_summary = summarize_spin_susceptibility(hist_O0_so3, hist_h2_so3, dof_h2=5.0, n_sub=3, T_mean=T3_st["mean"])
    so_sp_summary = summarize_spin_susceptibility(hist_O0_sp, hist_h2_sp_flat, dof_h2=float(k_h_sp), n_sub=n_sp, T_mean=Tsp_st["mean"], include_dims=True)

    res: Dict[str, Any] = {
        "tag": cfg.get("tag", f"ikkt0d_D{D_dim}_N{N}"),
        "config": cfg,
        "device": str(device),
        "device_name": torch.cuda.get_device_name(0) if device.type == "cuda" else "cpu",
        "wall_seconds": time.time() - t0,
        "hmc_diag": {
            "final_eps": eps,
            "acceptance": acc_meas,
            "mean_exp_minus_dH": exp_dH_sum,
            "mean_abs_dH": abs_dH_sum,
        },
        "sd_ward": {
            "lhs": sd_st,
            "expected": sd_expected,
            "ratio": sd_st["mean"] / sd_expected if sd_expected > 0 else 0.0,
            "z_score": (sd_st["mean"] - sd_expected) / max(sd_st["se"], 1e-12) if knt_kappa is None else None,
        },
        "observables": {
            "S_ym": chain_stats(hist_sym),
            "T00": T00_st,
            "Tr_T3": T3_st,
            "Tr_Tint": Tint_st,
            "Tr_Tall_sp": Tsp_st,
            "M3_per_N2": M3_st,
            "eigsD_desc": eigsD_st,
            "eigsSp_desc": eigsSp_st,
            "eigs3_desc": eigs3_st,
            "anisotropy_l1_over_lD": eigsD_st[0]["mean"] / max(eigsD_st[-1]["mean"], 1e-15),
            "anisotropy_l3_over_l4": eigsD_st[2]["mean"] / max(eigsD_st[3]["mean"], 1e-15),
            "spatial_sp_l1_over_lLast": eigsSp_st[0]["mean"] / max(eigsSp_st[-1]["mean"], 1e-15),
            "spatial_sp_l3_over_l4": (eigsSp_st[2]["mean"] / max(eigsSp_st[3]["mean"], 1e-15)) if n_sp >= 4 else None,
            "spatial_3d_l1_over_l3": eigs3_st[0]["mean"] / max(eigs3_st[2]["mean"], 1e-15),
        },
        "spin_susceptibilities": {
            "so3": so3_summary,
            "so_Dminus1": so_sp_summary,
        },
    }

    if susy:
        re_det = chain_stats(hist_det_re)
        im_det = chain_stats(hist_det_im)
        ferm_diag: Dict[str, Any] = {
            "det_sign_re": re_det,
            "det_sign_im": im_det,
            "abs_avg_det_phase": math.hypot(re_det["mean"], im_det["mean"]),
            "max_abs_det_sign_minus_1": float(np.max(np.hypot(hist_det_re - 1.0, hist_det_im))),
        }
        if D_dim == 10 and pf_phase_re_list:
            n_pf_chains = min(B, 4)
            n_pf = len(pf_phase_re_list)
            pf_re_mat = np.array(pf_phase_re_list, dtype=np.float64).reshape(-1, n_pf_chains)
            pf_im_mat = np.array(pf_phase_im_list, dtype=np.float64).reshape(-1, n_pf_chains)
            re_pf_st = chain_stats(pf_re_mat)
            im_pf_st = chain_stats(pf_im_mat)
            ferm_diag["pfaffian_phase_diag"] = {
                "n_samples": n_pf,
                "re_exp_iGamma10": re_pf_st,
                "im_exp_iGamma10": im_pf_st,
                "abs_avg_pfaffian_phase": math.hypot(re_pf_st["mean"], im_pf_st["mean"]),
                "abs_avg_pfaffian_phase_se": math.hypot(re_pf_st["se"], im_pf_st["se"]),
            }
        res["fermion_phase_diag"] = ferm_diag

    if measure_lorentzian_phase:
        re_p = chain_stats(hist_cos_SL)
        im_p = chain_stats(hist_sin_SL)
        res["lorentzian_phase_diag"] = {
            "re_exp_iSL": re_p,
            "im_exp_iSL": im_p,
            "abs_avg_phase": math.hypot(re_p["mean"], im_p["mean"]),
        }

    if knt_kappa is not None and band_cnt > 0:
        prof_all = band_all_acc / band_cnt
        prof_3d = band_3d_acc / band_cnt
        prof_int = (band_int_acc / band_cnt) if D_dim > 4 else np.zeros(N)
        res["knt_causal_profile"] = {
            "band_all_by_offset": prof_all.tolist(),
            "band_3d_by_offset": prof_3d.tolist(),
            "band_int_by_offset": prof_int.tolist() if D_dim > 4 else None,
            "band_decay_all": float(prof_all[-1] / prof_all[0]) if prof_all[0] > 0 else 0.0,
            "band_decay_3d": float(prof_3d[-1] / prof_3d[0]) if prof_3d[0] > 0 else 0.0,
            "band_decay_int": float(prof_int[-1] / prof_int[0]) if (D_dim > 4 and prof_int[0] > 0) else None,
        }

    return res


def run_critical_1d_qm_hmc_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    """(0+1)D gauged SU(N) D-matrix thermal QM path integral (D in {4, 6, 10})
    with uniform Polyakov holonomy, Haar Vandermonde measure, Fourier acceleration,
    and pedestal-free dC(tau) = C(tau) - C(tau+1) spin-0/1/2 spectral mass gaps.
    """
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    seed = int(cfg.get("seed", 20261220))
    torch.manual_seed(seed)
    np.random.seed(seed)

    D_dim = int(cfg["D"])
    N = int(cfg["N"])
    d_sun = N * N - 1
    Nt = int(cfg.get("Nt", 32))
    T = float(cfg.get("T", 0.5))
    beta = 1.0 / T
    a_lat = beta / float(Nt)

    mu0 = float(cfg.get("mu0", 1.0))
    mus = float(cfg.get("mus", 1.0))
    g_ym = float(cfg.get("g_ym", 1.0))
    alpha = float(cfg.get("alpha", 0.0))

    B = int(cfg.get("n_chains", 24))
    n_warmup = int(cfg.get("n_warmup", 550))
    n_meas = int(cfg.get("n_meas", 1400))
    n_steps = int(cfg.get("n_steps", 10))
    eps = float(cfg.get("init_eps", 0.06))

    T_np, _ = build_suN_basis_and_f(N, need_f=False)
    T_t = torch.tensor(T_np, dtype=torch.complex128, device=device)

    m_ref = max(mu0, mus, 1.5 * g_ym, 1.0)
    L_circ = np.zeros((Nt, Nt), dtype=np.float64)
    for t_i in range(Nt):
        L_circ[t_i, t_i] = 2.0 / a_lat + a_lat * (m_ref ** 2)
        L_circ[t_i, (t_i + 1) % Nt] = -1.0 / a_lat
        L_circ[t_i, (t_i - 1) % Nt] = -1.0 / a_lat
    ev_M, U_M = np.linalg.eigh(L_circ)
    M_sqrt_t = torch.tensor((U_M * np.sqrt(ev_M)[None, :]) @ U_M.T, dtype=torch.float64, device=device)
    M_inv_t = torch.tensor((U_M * (1.0 / ev_M)[None, :]) @ U_M.T, dtype=torch.float64, device=device)

    n_sp = D_dim - 1
    iu, ju = torch.triu_indices(N, N, offset=1, device=device)

    def action_and_obs(x: torch.Tensor, th: torch.Tensor):
        X = torch.einsum("btmd,dij->btmij", x.to(torch.complex128), T_t)
        dth_step = (th[:, :, None] - th[:, None, :]) / float(Nt)
        phase_step = torch.complex(torch.cos(dth_step), torch.sin(dth_step))[:, None, None, :, :]
        X_next = torch.roll(X, shifts=-1, dims=1)
        dX = X_next - X * phase_step
        S_kin = (0.5 / a_lat) * (dX.real ** 2 + dX.imag ** 2).sum(dim=(-1, -2, -3, -4))

        R0_sq_t = (x[:, :, 0, :] ** 2).sum(dim=-1)
        Rs_sq_t = (x[:, :, 1:, :] ** 2).sum(dim=(-1, -2))
        V_mass_t = 0.5 * (mu0 ** 2) * R0_sq_t + 0.5 * (mus ** 2) * Rs_sq_t

        if g_ym != 0.0 or alpha != 0.0:
            P = torch.matmul(X[:, :, :, None, :, :], X[:, :, None, :, :, :])
            C = P - P.transpose(2, 3)
            pair_norm2 = (C.real ** 2 + C.imag ** 2).sum(dim=(-1, -2))
            Y4_t = pair_norm2.sum(dim=(-1, -2))
            C23 = C[:, :, 2, 3]
            tr_x1_c23 = (X[:, :, 1] * C23.transpose(-1, -2)).sum(dim=(-1, -2))
            M3_t = 3.0 * (-tr_x1_c23.imag)
        else:
            Y4_t = torch.zeros_like(R0_sq_t)
            M3_t = torch.zeros_like(R0_sq_t)

        V_tot_t = V_mass_t + 0.25 * (g_ym ** 2) * Y4_t + alpha * M3_t
        S_pot = a_lat * V_tot_t.sum(dim=-1)

        diff_ab = 0.5 * (th[:, iu] - th[:, ju])
        s2 = (torch.sin(diff_ab) ** 2).clamp(min=1e-18)
        S_haar = -torch.log(4.0 * s2).sum(dim=-1)

        S_tot = S_kin + S_pot + S_haar
        E_vir_t = (mu0 ** 2) * R0_sq_t + (mus ** 2) * Rs_sq_t + 0.75 * (g_ym ** 2) * Y4_t + 2.5 * alpha * M3_t
        return S_tot, {
            "E_vir": E_vir_t.mean(dim=-1),
            "R0_2": R0_sq_t.mean(dim=-1),
            "Rs_2": Rs_sq_t.mean(dim=-1),
            "Y4": Y4_t.mean(dim=-1),
            "M3": M3_t.mean(dim=-1),
        }

    def grad_action(x: torch.Tensor, th: torch.Tensor):
        x_req = x.detach().requires_grad_(True)
        th_req = th.detach().requires_grad_(True)
        S_tot, _ = action_and_obs(x_req, th_req)
        gx, gth = torch.autograd.grad(S_tot.sum(), (x_req, th_req))
        gth = gth - gth.mean(dim=-1, keepdim=True)
        return S_tot.detach(), gx.detach(), gth.detach()

    x = 0.22 * torch.randn((B, Nt, D_dim, d_sun), dtype=torch.float64, device=device)
    base_th = np.linspace(-math.pi * (1.0 - 1.0 / N), math.pi * (1.0 - 1.0 / N), N)
    base_th -= np.mean(base_th)
    th = torch.tensor(base_th, dtype=torch.float64, device=device)[None, :].repeat(B, 1)
    th = th + 0.05 * torch.randn_like(th)
    th = th - th.mean(dim=-1, keepdim=True)

    if alpha > 1.2:
        disc = max(0.0, 9.0 * alpha * alpha - 8.0 * mus * mus)
        c_fs = (3.0 * abs(alpha) + math.sqrt(disc)) / (4.0 * max(g_ym, 1e-6))
        J_coords = su2_fuzzy_init_coords(N, T_np, c_fs, sign_3=1.0)
        J_t = torch.tensor(J_coords, dtype=torch.float64, device=device)
        x[: B // 2, :, 1:4, :] = J_t[None, None, :, :] + 0.08 * torch.randn((B // 2, Nt, 3, d_sun), dtype=torch.float64, device=device)

    total_traj = n_warmup + n_meas
    acc_meas = 0.0
    exp_dH_sum = 0.0
    hist_E = np.zeros((n_meas, B), dtype=np.float64)
    hist_R0 = np.zeros((n_meas, B), dtype=np.float64)
    hist_Rs = np.zeros((n_meas, B), dtype=np.float64)
    hist_Y4 = np.zeros((n_meas, B), dtype=np.float64)
    hist_M3 = np.zeros((n_meas, B), dtype=np.float64)

    O0_3_corr = np.zeros((B, Nt), dtype=np.float64)
    O0_3_mean = np.zeros(B, dtype=np.float64)
    h2_3_corr = np.zeros((B, Nt), dtype=np.float64)

    O0_sp_corr = np.zeros((B, Nt), dtype=np.float64)
    O0_sp_mean = np.zeros(B, dtype=np.float64)
    A1_sp_corr = np.zeros((B, Nt), dtype=np.float64)
    h2_sp_corr = np.zeros((B, Nt), dtype=np.float64)

    S_cur, gx_cur, gth_cur = grad_action(x, th)
    th_mass = float(N)
    I_sp = torch.eye(n_sp, dtype=torch.float64, device=device)[None, None, :, :]
    k_h_sp = float((n_sp * (n_sp + 1)) // 2 - 1)

    for it in range(total_traj):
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

            TD_t = torch.einsum("btmd,btnd->btmn", x, x)
            T3_t = TD_t[:, :, 1:4, 1:4]
            O0_3 = (T3_t[:, :, 0, 0] + T3_t[:, :, 1, 1] + T3_t[:, :, 2, 2]).cpu().numpy()
            O0_3_mean += np.mean(O0_3, axis=1) / n_meas
            f0_3 = np.fft.rfft(O0_3, axis=1)
            O0_3_corr += np.fft.irfft(f0_3 * np.conj(f0_3), n=Nt, axis=1) / (Nt * n_meas)

            h2_3 = project_so3_quadrupole(T3_t).cpu().numpy()
            f2_3 = np.fft.rfft(h2_3, axis=1)
            h2_3_corr += np.mean(np.fft.irfft(f2_3 * np.conj(f2_3), n=Nt, axis=1), axis=2) / (Nt * n_meas)

            Tsp_t = TD_t[:, :, 1:, 1:]
            O0_sp_t = torch.diagonal(Tsp_t, dim1=-2, dim2=-1).sum(dim=-1)
            O0_sp_np = O0_sp_t.cpu().numpy()
            O0_sp_mean += np.mean(O0_sp_np, axis=1) / n_meas
            f0_sp = np.fft.rfft(O0_sp_np, axis=1)
            O0_sp_corr += np.fft.irfft(f0_sp * np.conj(f0_sp), n=Nt, axis=1) / (Nt * n_meas)

            A1_sp = TD_t[:, :, 0, 1:].cpu().numpy()
            f1_sp = np.fft.rfft(A1_sp, axis=1)
            A1_sp_corr += np.mean(np.fft.irfft(f1_sp * np.conj(f1_sp), n=Nt, axis=1), axis=2) / (Nt * n_meas)

            h_sp_t = (Tsp_t - (O0_sp_t[:, :, None, None] / float(n_sp)) * I_sp).reshape(B, Nt, n_sp * n_sp).cpu().numpy()
            f2_sp = np.fft.rfft(h_sp_t, axis=1)
            h2_sp_corr += np.sum(np.fft.irfft(f2_sp * np.conj(f2_sp), n=Nt, axis=1), axis=2) / (k_h_sp * Nt * n_meas)

    C0_3_chains = O0_3_corr - (float(np.mean(O0_3_mean)) ** 2)
    C0_sp_chains = O0_sp_corr - (float(np.mean(O0_sp_mean)) ** 2)

    def extract_mass_gap(C_chains) -> Dict[str, Any]:
        C_mean = np.mean(C_chains, axis=0)
        C_se = np.std(C_chains, axis=0, ddof=1) / math.sqrt(B) if B > 1 else np.zeros(Nt)

        def diff_meff(c_arr, tau_idx: int) -> float:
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
                val = diff_meff(C_mean, tau_idx)
                if math.isfinite(val):
                    taus_eff.append(tau_idx)
                    m_eff_list.append(val)

        tau_pick = 2 if (2 in taus_eff) else (1 if (1 in taus_eff) else (taus_eff[0] if taus_eff else None))
        if tau_pick is not None and B > 2:
            jk_vals = []
            for drop in range(B):
                c_jk = (np.sum(C_chains, axis=0) - C_chains[drop]) / (B - 1)
                v_jk = diff_meff(c_jk, tau_pick)
                if math.isfinite(v_jk):
                    jk_vals.append(v_jk)
            m_best = diff_meff(C_mean, tau_pick)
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

    g0_3 = extract_mass_gap(C0_3_chains)
    g2_3 = extract_mass_gap(h2_3_corr)
    g0_sp = extract_mass_gap(C0_sp_chains)
    g1_sp = extract_mass_gap(A1_sp_corr)
    g2_sp = extract_mass_gap(h2_sp_corr)

    return {
        "tag": cfg.get("tag", f"qm1d_D{D_dim}_N{N}"),
        "config": cfg,
        "device": str(device),
        "device_name": torch.cuda.get_device_name(0) if device.type == "cuda" else "cpu",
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
            "J0_so3": g0_3,
            "J2_so3": g2_3,
            "ratio_m2_over_m0_so3": (g2_3["m_gap"] / g0_3["m_gap"]) if (g2_3["m_gap"] and g0_3["m_gap"]) else None,
            "J0_so_Dminus1": g0_sp,
            "J1_so_Dminus1": g1_sp,
            "J2_so_Dminus1": g2_sp,
            "ratio_m2_over_m0_sp": (g2_sp["m_gap"] / g0_sp["m_gap"]) if (g2_sp["m_gap"] and g0_sp["m_gap"]) else None,
            "ratio_m2_over_m1_sp": (g2_sp["m_gap"] / g1_sp["m_gap"]) if (g2_sp["m_gap"] and g1_sp["m_gap"]) else None,
        },
    }


def run_local_smoke_tests() -> Dict[str, Any]:
    import numpy as np
    import torch

    print("=== Running Bridge D Local CPU Verification & Smoke Tests ===")
    prev_dtype = torch.get_default_dtype()
    torch.set_default_dtype(torch.float64)
    try:
        rng = np.random.default_rng(20261210)

        grad_errs: Dict[str, float] = {}
        pf_errs: Dict[str, float] = {}
        for D_dim in (4, 6, 10):
            sigs_t = torch.tensor(build_weyl_spinor_matrices(D_dim), dtype=torch.complex128)
            for N in (2, 3, 4):
                n_check_coords = 2 if (D_dim == 10 and N == 4) else 3
                d_sun = N * N - 1
                T_np, f_np = build_suN_basis_and_f(N, need_f=True)
                T_t = torch.tensor(T_np, dtype=torch.complex128)
                f_t = torch.tensor(f_np, dtype=torch.float64)

                x_np = rng.normal(size=(2, D_dim, d_sun))
                x_t = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)

                def eval_full_action(x_in):
                    return eval_0d_action_and_parts(
                        x_in, T_t, N, D_dim, g_ym=1.0, c_temp_comm=0.7,
                        mu0=math.sqrt(1.1), mu3=math.sqrt(0.6), mu_int=math.sqrt(0.4),
                        alpha=0.35, susy=True, f_t=f_t, sigs_t=sigs_t,
                    )

                S_t, parts_t = eval_full_action(x_t)
                g_auto = torch.autograd.grad(S_t.sum(), x_t)[0].detach().numpy()
                eps_fd = 1e-4
                max_ge = 0.0
                max_rel_ge = 0.0
                for mu in (0, 1, D_dim - 1):
                    for a_i in range(min(d_sun, n_check_coords)):
                        xp = x_np.copy(); xp[0, mu, a_i] += eps_fd
                        xm = x_np.copy(); xm[0, mu, a_i] -= eps_fd
                        sp, _ = eval_full_action(torch.tensor(xp))
                        sm, _ = eval_full_action(torch.tensor(xm))
                        g_fd = float((sp[0] - sm[0]).item()) / (2.0 * eps_fd)
                        err = abs(g_fd - g_auto[0, mu, a_i])
                        max_ge = max(max_ge, err)
                        max_rel_ge = max(max_rel_ge, err / max(abs(g_auto[0, mu, a_i]), 1.0))
                assert max_ge < 1e-6 and max_rel_ge < 1e-8, f"Autograd FD error D={D_dim} N={N}: {max_ge} (rel {max_rel_ge})"
                grad_errs[f"D{D_dim}_N{N}"] = max_ge

                if D_dim == 10:
                    M_t = parts_t["M_ferm"]
                    M0 = M_t[0].detach().numpy()
                    ph, lap = pfaffian_slog_np(M0)
                    sgn_d, lad_d = torch.linalg.slogdet(M_t[0])
                    ph_err = abs(ph * ph - complex(sgn_d.item()))
                    lad_err = abs(2.0 * lap - float(lad_d.item())) / max(abs(float(lad_d.item())), 1.0)
                    assert ph_err < 1e-11 and lad_err < 1e-12, f"Pfaffian mismatch N={N}: {ph_err}, {lad_err}"
                    pf_errs[f"N{N}_ph_err"] = ph_err
                    pf_errs[f"N{N}_lad_err"] = lad_err

        print("1. D=4,6,10 autograd FD & Parlett-Reid Pfaffian checks PASSED:", grad_errs, pf_errs)

        g0_checks: Dict[str, Any] = {}
        for D_dim in (4, 6, 10):
            res_g0 = run_critical_0d_hmc_core(
                dict(tag=f"local_g0_D{D_dim}_N4", D=D_dim, N=4, g_ym=0.0, mu0=1.5, mu3=1.0, mu_int=1.0,
                     n_chains=16, n_warmup=200, n_meas=500, n_steps=10, init_eps=0.14, seed=800 + D_dim),
                device_str="cpu",
            )
            t00_ex = 15.0 / (16.0 * 2.25)
            tsp_ex = (D_dim - 1) * 15.0 / 16.0
            t00_m = res_g0["observables"]["T00"]["mean"]
            t00_se = res_g0["observables"]["T00"]["se"]
            tsp_m = res_g0["observables"]["Tr_Tall_sp"]["mean"]
            tsp_se = res_g0["observables"]["Tr_Tall_sp"]["se"]
            chi2_sp_norm = res_g0["spin_susceptibilities"]["so_Dminus1"]["chi2_norm"]
            m20_sp = res_g0["spin_susceptibilities"]["so_Dminus1"]["m2_over_m0_eff"]
            assert abs(t00_m - t00_ex) < 3.5 * t00_se, f"D={D_dim} g=0 T00 mismatch: {t00_m} vs {t00_ex}"
            assert abs(tsp_m - tsp_ex) < 3.5 * tsp_se, f"D={D_dim} g=0 Tsp mismatch: {tsp_m} vs {tsp_ex}"
            assert 0.85 < m20_sp < 1.15, f"D={D_dim} g=0 m2/m0 out of range: {m20_sp}"
            g0_checks[f"D{D_dim}"] = {
                "T00": t00_m, "T00_ex": t00_ex, "Tsp": tsp_m, "Tsp_ex": tsp_ex,
                "chi2_sp_norm": chi2_sp_norm, "m20_sp": m20_sp,
            }
        print("2. Local 0D g=0 controls (D=4,6,10) PASSED:", g0_checks)

        sd_checks: Dict[str, Any] = {}
        for D_dim in (6, 10):
            r_bos = run_critical_0d_hmc_core(
                dict(tag=f"local_sd_bos_D{D_dim}_N4", D=D_dim, N=4, g_ym=1.0, mu0=0.0, mu3=0.0, mu_int=0.0,
                     susy=False, n_chains=16, n_warmup=250, n_meas=450, n_steps=10, init_eps=0.05, seed=820 + D_dim),
                device_str="cpu",
            )
            assert 0.96 < r_bos["sd_ward"]["ratio"] < 1.04
            n_pq = 3 if D_dim == 6 else 2
            mu_pq = 0.3 if D_dim == 6 else 0.5
            r_pq = run_critical_0d_hmc_core(
                dict(tag=f"local_sd_pq_D{D_dim}_N{n_pq}", D=D_dim, N=n_pq, g_ym=1.0, mu0=mu_pq, mu3=mu_pq, mu_int=mu_pq,
                     susy=True, n_chains=16, n_warmup=250, n_meas=450, n_steps=10, init_eps=0.05, pf_stride=20, seed=840 + D_dim),
                device_str="cpu",
            )
            assert 0.96 < r_pq["sd_ward"]["ratio"] < 1.04
            sd_checks[f"bos_D{D_dim}_N4"] = r_bos["sd_ward"]["ratio"]
            sd_checks[f"pq_D{D_dim}_N{n_pq}"] = r_pq["sd_ward"]["ratio"]
        print("3. Local 0D SD Ward checks (Bosonic & PQ-SUSY D=6,10) PASSED:", sd_checks)

        e_ex_d6 = exact_free_su2_dmat_energy(6, T=1.0, mu0=1.0, mus=1.0)
        qm6 = run_critical_1d_qm_hmc_core(
            dict(tag="local_qm1d_g0_D6_N2", D=6, N=2, Nt=24, T=1.0, mu0=1.0, mus=1.0, g_ym=0.0,
                 n_chains=16, n_warmup=250, n_meas=700, n_steps=10, init_eps=0.22, seed=860),
            device_str="cpu",
        )
        e_m = qm6["observables"]["H_virial"]["mean"]
        rel_e = abs(e_m - e_ex_d6) / e_ex_d6
        print(f"4. Local 1D QM g=0 D=6 N=2: E={e_m:.4f} vs exact {e_ex_d6:.4f} (rel={rel_e:.4e}), m2_sp={qm6['correlators_and_gaps']['J2_so_Dminus1']['m_gap']}")
        assert rel_e < 0.02

        print("=== ALL BRIDGE D LOCAL CPU SMOKE TESTS PASSED ===")
        return {"grad_errs": grad_errs, "pf_errs": pf_errs, "g0_checks": g0_checks, "sd_checks": sd_checks, "qm_g0_D6_rel_err": rel_e}
    finally:
        torch.set_default_dtype(prev_dtype)


if modal is not None:
    @app.function(image=image, gpu=["H100", "B200"], timeout=1500)
    def run_0d_remote(cfg: Dict[str, Any]) -> Dict[str, Any]:
        return run_critical_0d_hmc_core(cfg, device_str="cuda")

    @app.function(image=image, gpu=["H100", "B200"], timeout=1500)
    def run_1d_remote(cfg: Dict[str, Any]) -> Dict[str, Any]:
        return run_critical_1d_qm_hmc_core(cfg, device_str="cuda")

    @app.function(image=image, gpu=["H100", "B200"], timeout=300)
    def bench_d10_pq_remote() -> Dict[str, Any]:
        import torch
        torch.set_default_dtype(torch.float64)
        device = torch.device("cuda")
        sigs_t = torch.tensor(build_weyl_spinor_matrices(10), dtype=torch.complex128, device=device)
        out = {"device_name": torch.cuda.get_device_name(0)}

        def one_step(x_in, f_t_in):
            M = eval_0d_fermion_matrix(x_in, f_t_in, sigs_t)
            _, lad = torch.linalg.slogdet(M)
            torch.autograd.grad((-0.5 * lad).sum(), x_in)

        for N, B_test in [(4, 16), (6, 12), (8, 8)]:
            d = N * N - 1
            _, f_np = build_suN_basis_and_f(N, need_f=True)
            f_t = torch.tensor(f_np, dtype=torch.float64, device=device)
            x = torch.randn((B_test, 10, d), dtype=torch.float64, device=device, requires_grad=True)
            for _ in range(3):
                one_step(x, f_t)
            torch.cuda.synchronize()
            t0 = time.time()
            n_rep = 20
            for _ in range(n_rep):
                one_step(x, f_t)
            torch.cuda.synchronize()
            dt = (time.time() - t0) / n_rep
            out[f"N{N}_B{B_test}_mat{16*d}"] = {"ms_per_step": 1000.0 * dt, "est_10k_steps_sec": 10000.0 * dt}
        return out

    @app.local_entrypoint()
    def main(mode: str = "validate"):
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        t_start = time.time()

        if mode == "bench_d10":
            b_res = bench_d10_pq_remote.remote()
            print("D=10 PQ-SUSY H100/B200 Benchmark:", json.dumps(b_res, indent=2))
            c1d_t05 = [
                dict(tag=f"val_1d_g0_D{D_dim}_N2_T0.5", D=D_dim, N=2, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=0.0,
                     n_chains=32, n_warmup=600, n_meas=2200, n_steps=10, init_eps=0.18, seed=1150 + D_dim)
                for D_dim in (4, 6, 10)
            ]
            r1d = list(run_1d_remote.map(c1d_t05))
            for r in r1d:
                D_dim = r["config"]["D"]
                e_ex = exact_free_su2_dmat_energy(D_dim, T=0.5, mu0=1.0, mus=1.0)
                e_m = r["observables"]["H_virial"]["mean"]
                e_se = r["observables"]["H_virial"]["se"]
                print(
                    f"{r['tag']} ({r['device_name']}): E={e_m:.4f}+-{e_se:.4f} vs exact {e_ex:.4f} "
                    f"({100*abs(e_m-e_ex)/e_ex:.3f}%), m0={r['correlators_and_gaps']['J0_so_Dminus1']['m_gap']:.3f}, "
                    f"m2={r['correlators_and_gaps']['J2_so_Dminus1']['m_gap']:.3f}"
                )
            return

        if mode == "validate":
            cfgs_0d = []
            for idx, D_dim in enumerate((4, 6, 10)):
                cfgs_0d.append(dict(
                    tag=f"val_0d_g0_D{D_dim}_N4", D=D_dim, N=4, g_ym=0.0, mu0=1.5, mu3=1.0, mu_int=1.0,
                    n_chains=32, n_warmup=500, n_meas=2000, n_steps=12, init_eps=0.14, seed=1001 + idx,
                ))
                cfgs_0d.append(dict(
                    tag=f"val_0d_g0_D{D_dim}_N12", D=D_dim, N=12, g_ym=0.0, mu0=1.0, mu3=1.0, mu_int=1.0,
                    n_chains=32, n_warmup=500, n_meas=2000, n_steps=12, init_eps=0.10, seed=1011 + idx,
                ))
                cfgs_0d.append(dict(
                    tag=f"val_0d_bos_sd_D{D_dim}_N8", D=D_dim, N=8, g_ym=1.0, mu0=0.0, mu3=0.0, mu_int=0.0,
                    n_chains=24, n_warmup=500, n_meas=1600, n_steps=10, init_eps=0.04, seed=1021 + idx,
                ))
                cfgs_0d.append(dict(
                    tag=f"val_0d_pqsusy_sd_D{D_dim}_N4", D=D_dim, N=4, g_ym=1.0, mu0=0.5, mu3=0.5, mu_int=0.5,
                    susy=True, n_chains=16, n_warmup=500, n_meas=1200, n_steps=12, init_eps=0.035, pf_stride=10,
                    seed=1031 + idx,
                ))

            cfgs_1d = [
                dict(tag=f"val_1d_g0_D{D_dim}_N2_T0.5", D=D_dim, N=2, Nt=32, T=0.5, mu0=1.0, mus=1.0, g_ym=0.0,
                     n_chains=32, n_warmup=600, n_meas=2200, n_steps=10, init_eps=0.18, seed=1150 + D_dim)
                for D_dim in (4, 6, 10)
            ]
            print(f"Launching Modal GPU VALIDATION batch: {len(cfgs_0d)} 0D + {len(cfgs_1d)} 1D ensembles...")
            h0 = [run_0d_remote.spawn(c) for c in cfgs_0d]
            h1 = [run_1d_remote.spawn(c) for c in cfgs_1d]
            res_0d = [h.get() for h in h0]
            res_1d = [h.get() for h in h1]

            exact_refs = {}
            for r in res_0d:
                if "_g0_" in r["tag"]:
                    D_dim = r["config"]["D"]
                    N = r["config"]["N"]
                    d_sun = N * N - 1
                    mu0 = r["config"]["mu0"]
                    t00_ex = float(d_sun) / (float(N * N) * (mu0 ** 2))
                    tsp_ex = float((D_dim - 1) * d_sun) / float(N * N)
                    exact_refs[r["tag"]] = {
                        "T00_meas": r["observables"]["T00"]["mean"],
                        "T00_exact": t00_ex,
                        "T00_rel_err": abs(r["observables"]["T00"]["mean"] - t00_ex) / t00_ex,
                        "Tsp_meas": r["observables"]["Tr_Tall_sp"]["mean"],
                        "Tsp_exact": tsp_ex,
                        "Tsp_rel_err": abs(r["observables"]["Tr_Tall_sp"]["mean"] - tsp_ex) / tsp_ex,
                    }
            for r in res_1d:
                D_dim = r["config"]["D"]
                T_val = float(r["config"]["T"])
                e_ex = exact_free_su2_dmat_energy(D_dim, T=T_val, mu0=1.0, mus=1.0)
                e_m = r["observables"]["H_virial"]["mean"]
                exact_refs[r["tag"]] = {
                    "E_meas": e_m,
                    "E_exact": e_ex,
                    "E_rel_err": abs(e_m - e_ex) / e_ex,
                }

            payload = {
                "mode": "validate",
                "total_wall_sec": time.time() - t_start,
                "exact_g0_comparisons": exact_refs,
                "runs_0d": res_0d,
                "runs_1d": res_1d,
            }
            out_path = OUT_DIR / "results_part2_modal_validation.json"
            out_path.write_text(json.dumps(payload, indent=2))
            print(f"VALIDATION COMPLETE in {payload['total_wall_sec']:.1f}s -> {out_path}")
            return

        if mode == "prod_all":
            cfgs_0d: List[Dict[str, Any]] = []

            for D_dim in (4, 6, 10):
                for idx, N in enumerate((4, 8, 12, 16)):
                    cfgs_0d.append(dict(
                        tag=f"iso_bos_D{D_dim}_N{N}", D=D_dim, N=N, g_ym=1.0, mu0=0.0, mu3=0.0, mu_int=0.0,
                        alpha=0.0, susy=False, n_chains=32, n_warmup=550, n_meas=1600, n_steps=10,
                        init_eps=0.05 / math.sqrt((N / 4.0) * (D_dim / 4.0)), seed=2000 + 100 * D_dim + idx,
                    ))

            for D_dim in (4, 6, 10):
                for idx, N in enumerate((4, 8, 12, 16)):
                    cfgs_0d.append(dict(
                        tag=f"knt_D{D_dim}_N{N}_c1.00", D=D_dim, N=N, g_ym=1.0, mu0=0.0, mu3=0.5, mu_int=0.5,
                        alpha=0.0, susy=False, knt_kappa=2.0, knt_gamma=200.0, c_temp_comm=1.0,
                        measure_lorentzian_phase=True, n_chains=24, n_warmup=550, n_meas=1500, n_steps=10,
                        init_eps=0.035 / math.sqrt((N / 4.0) * (D_dim / 4.0)), seed=3000 + 100 * D_dim + idx,
                    ))
                cfgs_0d.append(dict(
                    tag=f"knt_D{D_dim}_N16_c0.25", D=D_dim, N=16, g_ym=1.0, mu0=0.0, mu3=0.5, mu_int=0.5,
                    alpha=0.0, susy=False, knt_kappa=2.0, knt_gamma=200.0, c_temp_comm=0.25,
                    measure_lorentzian_phase=True, n_chains=24, n_warmup=550, n_meas=1500, n_steps=10,
                    init_eps=0.035 / math.sqrt(4.0 * (D_dim / 4.0)), seed=3500 + D_dim,
                ))

            for D_dim in (4, 6, 10):
                for N in (4, 8, 12):
                    a_tildes = [0.0, 1.4, 2.2, 3.6]
                    for ia, a_t in enumerate(a_tildes):
                        al = a_t / math.sqrt(float(N))
                        cfgs_0d.append(dict(
                            tag=f"myers_D{D_dim}_N{N}_at{a_t:.1f}", D=D_dim, N=N, g_ym=1.0, mu0=0.5, mu3=0.0, mu_int=0.0,
                            alpha=al, susy=False, init_fuzzy=(a_t >= 1.8), n_chains=24, n_warmup=600, n_meas=1500,
                            n_steps=10, init_eps=0.045 / math.sqrt((N / 4.0) * (D_dim / 4.0)),
                            seed=4000 + 100 * D_dim + 10 * N + ia,
                        ))

            for N in (4, 6, 8):
                cfgs_0d.append(dict(
                    tag=f"susy_exact_D4_N{N}_mu0", D=4, N=N, g_ym=1.0, mu0=0.0, mu3=0.0, mu_int=0.0,
                    susy=True, n_chains=16 if N <= 6 else 12, n_warmup=500, n_meas=1200, n_steps=10,
                    init_eps=0.045 / math.sqrt(N / 4.0), seed=5000 + N,
                ))
                cfgs_0d.append(dict(
                    tag=f"susy_exact_D4_N{N}_mu0.5", D=4, N=N, g_ym=1.0, mu0=0.5, mu3=0.5, mu_int=0.5,
                    susy=True, n_chains=16 if N <= 6 else 12, n_warmup=500, n_meas=1200, n_steps=10,
                    init_eps=0.045 / math.sqrt(N / 4.0), seed=5050 + N,
                ))
                is_d6_n6_mu05 = (N == 6)
                cfgs_0d.append(dict(
                    tag=f"susy_pq_D6_N{N}_mu0.5", D=6, N=N, g_ym=1.0, mu0=0.5, mu3=0.5, mu_int=0.5,
                    susy=True, n_chains=16 if N <= 6 else 12,
                    n_warmup=500 if is_d6_n6_mu05 else 450,
                    n_meas=1100,
                    n_steps=12 if is_d6_n6_mu05 else 10,
                    init_eps=0.022 if is_d6_n6_mu05 else (0.04 / math.sqrt(N / 4.0)),
                    seed=51060 if is_d6_n6_mu05 else (5100 + N),
                ))
                cfgs_0d.append(dict(
                    tag=f"susy_pq_D6_N{N}_mu1.0", D=6, N=N, g_ym=1.0, mu0=1.0, mu3=1.0, mu_int=1.0,
                    susy=True, n_chains=16 if N <= 6 else 12, n_warmup=450, n_meas=1100, n_steps=10,
                    init_eps=0.045 / math.sqrt(N / 4.0), seed=5150 + N,
                ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N4_mu0.25", D=10, N=4, g_ym=1.0, mu0=0.25, mu3=0.25, mu_int=0.25,
                susy=True, n_chains=16, n_warmup=500, n_meas=1100, n_steps=12,
                init_eps=0.03, pf_stride=10, seed=5204,
            ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N4_mu0.5", D=10, N=4, g_ym=1.0, mu0=0.5, mu3=0.5, mu_int=0.5,
                susy=True, n_chains=16, n_warmup=500, n_meas=1100, n_steps=12,
                init_eps=0.035, pf_stride=10, seed=5214,
            ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N4_mu1.0", D=10, N=4, g_ym=1.0, mu0=1.0, mu3=1.0, mu_int=1.0,
                susy=True, n_chains=16, n_warmup=500, n_meas=1100, n_steps=12,
                init_eps=0.04, pf_stride=10, seed=5254,
            ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N6_mu0.5", D=10, N=6, g_ym=1.0, mu0=0.5, mu3=0.5, mu_int=0.5,
                susy=True, n_chains=12, n_warmup=450, n_meas=900, n_steps=10,
                init_eps=0.022, pf_stride=20, seed=5206,
            ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N6_mu1.0", D=10, N=6, g_ym=1.0, mu0=1.0, mu3=1.0, mu_int=1.0,
                susy=True, n_chains=12, n_warmup=450, n_meas=900, n_steps=10,
                init_eps=0.032, pf_stride=20, seed=5256,
            ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N8_mu0.5", D=10, N=8, g_ym=1.0, mu0=0.5, mu3=0.5, mu_int=0.5,
                susy=True, n_chains=8, n_warmup=350, n_meas=600, n_steps=10,
                init_eps=0.024, pf_stride=40, seed=5258,
            ))
            cfgs_0d.append(dict(
                tag="susy_pq_D10_N8_mu1.0", D=10, N=8, g_ym=1.0, mu0=1.0, mu3=1.0, mu_int=1.0,
                susy=True, n_chains=8, n_warmup=400, n_meas=650, n_steps=12,
                init_eps=0.015, pf_stride=40, seed=52680,
            ))

            cfgs_1d: List[Dict[str, Any]] = []
            for D_dim in (4, 6, 10):
                for N, b_c, e_0 in [(4, 32, 0.09), (8, 24, 0.05)]:
                    cfgs_1d.append(dict(
                        tag=f"corr_1d_D{D_dim}_N{N}_a0.0", D=D_dim, N=N, Nt=32, T=0.5,
                        mu0=1.0, mus=1.0, g_ym=1.0, alpha=0.0, n_chains=b_c, n_warmup=600,
                        n_meas=1500, n_steps=10, init_eps=e_0 / math.sqrt(D_dim / 4.0), seed=6000 + 10 * D_dim + N,
                    ))
                cfgs_1d.append(dict(
                    tag=f"corr_1d_D{D_dim}_N4_a1.8", D=D_dim, N=4, Nt=32, T=0.5,
                    mu0=1.0, mus=1.0, g_ym=1.0, alpha=1.8, n_chains=32, n_warmup=600,
                    n_meas=1500, n_steps=10, init_eps=0.05 / math.sqrt(D_dim / 4.0), seed=6200 + D_dim,
                ))

            print(f"Launching Modal GPU PRODUCTION batch CONCURRENTLY: {len(cfgs_0d)} 0D + {len(cfgs_1d)} 1D ensembles...")
            h0 = [run_0d_remote.spawn(c) for c in cfgs_0d]
            h1 = [run_1d_remote.spawn(c) for c in cfgs_1d]
            res_0d = [h.get() for h in h0]
            res_1d = [h.get() for h in h1]

            payload = {
                "mode": "prod_all",
                "total_wall_sec": time.time() - t_start,
                "n_0d": len(res_0d),
                "n_1d": len(res_1d),
                "runs_0d": res_0d,
                "runs_1d": res_1d,
            }
            out_path = OUT_DIR / "results_part2_modal_production.json"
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
        print("Use --local-smoke locally or `modal run modal_critical_ikkt_sweep.py --mode validate|prod_all`.")
