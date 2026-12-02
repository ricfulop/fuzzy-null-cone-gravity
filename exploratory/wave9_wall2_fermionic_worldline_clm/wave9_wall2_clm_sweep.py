#!/usr/bin/env python3
"""Wave 9 Wall 2: Unquenched Dynamical Fermions & Worldline Hopping in Gauge-Cooled NT Lorentzian CLM.

Usage:
  python3 wave9_wall2_clm_sweep.py --local-smoke
  modal run wave9_wall2_clm_sweep.py --mode bench
  modal run wave9_wall2_clm_sweep.py --mode calibrate
  modal run wave9_wall2_clm_sweep.py --mode prod_prong1
  modal run wave9_wall2_clm_sweep.py --mode prod_prong2
  modal run wave9_wall2_clm_sweep.py --mode all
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

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    os.environ.get(
        "WAVE9_WALL2_OUT_DIR",
        "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall2-fermionic-worldline-clm-2026-12-01",
    )
)

if modal is not None:
    app = modal.App("wave9-wall2-fermionic-worldline-clm")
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


# ---------------------------------------------------------------------------
# Strict JSON Sanitization
# ---------------------------------------------------------------------------

def sanitize_json(obj: Any) -> Any:
    """Ensure strict RFC-8259 output: convert non-finite floats to None recursively."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    return obj


def write_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    path.write_text(json.dumps(clean, indent=2, allow_nan=False), encoding="utf-8")


# ---------------------------------------------------------------------------
# Lie Algebra, Weyl/Majorana-Weyl Spinors, and Mass Regulators
# ---------------------------------------------------------------------------

def build_suN_basis_and_f(N: int, need_f: bool = True):
    """Build orthonormal Hermitian traceless su(N) basis T^a (Tr(T^a T^b) = delta_{ab})
    and totally antisymmetric real structure constants f^{abc} = -i Tr([T^a, T^b] T^c).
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
    """Build Euclidean D-dimensional Weyl / Majorana-Weyl spinor matrices Sigma^mu (mu = 0..D-1)
    for D in {4, 6, 10}.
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


def build_fermion_regulator(D: int, ferm_contour: str, sigs_euc):
    """Build invertible spinor mass regulator R_spin and contour-adjusted spinor matrices sigs.

    - ferm_contour == 'euc': keeps Euclidean Weyl spinors sigs_euc directly:
        D=4: R_spin = I_2 (preserves det(M_E + m_f I) >= 0 on real Hermitian slice)
        D=6: R_spin = I_4 (preserves +/- lambda pairing det = prod(m_f^2 - lambda^2))
        D=10: R_spin = i * (gamma^8 gamma^9) (Hermitian & exact skew-symmetric: R^T = -R, R^2 = I_16)
    - ferm_contour == 'nt': consistent NT analytic continuation Sigma^0(eps) = -i exp(i eps) Sigma_E^0:
        D=4: R_spin = i * I_2 (lifts real Hermitian Lorentzian eigenvalues off real axis)
        D=6: R_spin = I_4 (lifts imaginary anti-Hermitian Lorentzian eigenvalues off imaginary axis)
        D=10: R_spin = i * (gamma^8 gamma^9) (Hermitian & exact skew-symmetric: R^T = -R)
    """
    import numpy as np

    k_w = sigs_euc.shape[1]
    if D == 4:
        R_spin = np.eye(k_w, dtype=np.complex128) if ferm_contour == "euc" else 1.0j * np.eye(k_w, dtype=np.complex128)
    elif D == 6:
        R_spin = np.eye(k_w, dtype=np.complex128)
    elif D == 10:
        g8g9 = (sigs_euc[8] @ sigs_euc[9]).real.astype(np.complex128)
        R_spin = 1.0j * g8g9
    else:
        raise ValueError(f"Unsupported dimension D={D}")
    return R_spin


def make_fermion_tensors(D: int, N: int, eps: float, ferm_contour: str, device):
    """Precompute holomorphic spinor, structure, and regulator tensors on target device."""
    import numpy as np
    import torch

    T_np, f_np = build_suN_basis_and_f(N, need_f=True)
    sigs_euc = build_weyl_spinor_matrices(D)
    sigs = sigs_euc.copy()
    if ferm_contour == "nt":
        sigs[0] = (-1.0j * complex(math.cos(eps), math.sin(eps))) * sigs[0]
    elif ferm_contour != "euc":
        raise ValueError(f"Unknown ferm_contour: {ferm_contour}")

    R_spin = build_fermion_regulator(D, ferm_contour, sigs_euc)
    k_w = sigs.shape[1]
    d_su = N * N - 1
    R_full = np.kron(R_spin, np.eye(d_su, dtype=np.complex128))

    T_t = torch.tensor(T_np, dtype=torch.complex128, device=device)
    f_t = torch.tensor(f_np, dtype=torch.complex128, device=device)
    sigs_t = torch.tensor(sigs, dtype=torch.complex128, device=device)
    R_t = torch.tensor(R_full, dtype=torch.complex128, device=device)

    T_mat = T_t.reshape(d_su, N * N)
    f_mat = f_t.reshape(d_su * d_su, d_su).contiguous()
    f_mat_T = f_mat.T.contiguous()
    sigs_flat_T = sigs_t.reshape(D, k_w * k_w).T.contiguous()

    return {
        "D": D,
        "N": N,
        "k_w": k_w,
        "d_su": d_su,
        "dimM": k_w * d_su,
        "T_t": T_t,
        "f_t": f_t,
        "sigs_t": sigs_t,
        "R_t": R_t,
        "T_mat": T_mat,
        "f_mat": f_mat,
        "f_mat_T": f_mat_T,
        "sigs_flat_T": sigs_flat_T,
    }


def build_holomorphic_fermion_matrix(X, ft: Dict[str, Any], mf: float):
    """Build M_reg(X) = M(X) + mf * R purely holomorphically in X (NO .conj())."""
    import torch

    B, D, N, _ = X.shape
    d_su = ft["d_su"]
    dimM = ft["dimM"]
    z = torch.einsum("bmij,cji->bmc", X, ft["T_t"])
    A = -(z.reshape(B * D, d_su) @ ft["f_mat_T"]).reshape(B, D, d_su, d_su)
    M = torch.einsum("msp,bmij->bsipj", ft["sigs_t"], A).reshape(B, dimM, dimM)
    if mf != 0.0:
        M = M + mf * ft["R_t"][None]
    return M


def ferm_action_and_drift(X, ft: Dict[str, Any], mf: float, cf: float, need_action: bool = False):
    """Exact holomorphic S_ferm = -cf * log det M_reg and traceless drift F_ferm = (dS_ferm/dX)^T."""
    import torch

    B, D, N, _ = X.shape
    k_w = ft["k_w"]
    d_su = ft["d_su"]
    M = build_holomorphic_fermion_matrix(X, ft, mf)

    S_ferm = None
    if need_action:
        sign, logabs = torch.linalg.slogdet(M)
        S_ferm = -cf * (logabs + torch.log(sign))

    Minv = torch.linalg.inv(M)
    Minv_reord = Minv.reshape(B, k_w, d_su, k_w, d_su).permute(0, 4, 2, 3, 1).reshape(B * d_su * d_su, k_w * k_w)
    C_color_ij = (Minv_reord @ ft["sigs_flat_T"]).reshape(B, d_su, d_su, D).permute(0, 3, 1, 2)
    grad_z = cf * (C_color_ij.reshape(B * D, d_su * d_su) @ ft["f_mat"]).reshape(B, D, d_su)
    F_ferm = (grad_z.reshape(B * D, d_su) @ ft["T_mat"]).reshape(B, D, N, N)
    return S_ferm, F_ferm, M, Minv


# ---------------------------------------------------------------------------
# Common sl(N, C) Noise, Gauge Cooling, Bosonic Action/Drift, & Trust Audit
# ---------------------------------------------------------------------------

def suN_noise_matrices(B: int, D: int, N: int, device) -> "torch.Tensor":
    import torch

    A = torch.randn(B, D, N, N, dtype=torch.float64, device=device) + 1j * torch.randn(
        B, D, N, N, dtype=torch.float64, device=device
    )
    H = 0.5 * (A + A.conj().transpose(-1, -2))
    tr = torch.diagonal(H, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
    eye = torch.eye(N, dtype=torch.complex128, device=device)
    return H - tr * eye


def herm_norm(X) -> "torch.Tensor":
    import torch

    _, D, N, _ = X.shape
    diff = X - X.conj().transpose(-1, -2)
    tr = torch.einsum("bmij,bmji->b", diff, diff).real
    return -tr / (2.0 * float(N * D))


def gauge_cool_step(X, n_steps: int = 4):
    """Sync-free SL(N, C) gauge cooling minimizing N_Herm across D matrices."""
    import torch

    B = X.shape[0]
    cur = herm_norm(X)
    for _ in range(n_steps):
        Xdag = X.conj().transpose(-1, -2)
        G = (torch.matmul(X, Xdag) - torch.matmul(Xdag, X)).sum(dim=1)
        g_norm = torch.sqrt((G.real ** 2 + G.imag ** 2).sum(dim=(-1, -2)))
        eta = (0.28 / (g_norm + 0.35)).clamp(max=0.32)
        H_step = -eta[:, None, None] * G
        g_both = torch.linalg.matrix_exp(torch.cat([H_step, -H_step], dim=0))
        X_new = torch.matmul(torch.matmul(g_both[:B, None], X), g_both[B:, None])
        new_n = herm_norm(X_new)
        improved = new_n <= cur
        X = torch.where(improved[:, None, None, None], X_new, X)
        cur = torch.where(improved, new_n, cur)
    return X


def eval_0d_bosonic_action(X, N: int, eps: float, kappa0: float = 0.5, kappas: float = 0.5):
    """Holomorphic NT Lorentzian bosonic action S_B(X; eps) (reduces to Euclidean at eps = pi/2)."""
    import torch

    P = torch.matmul(X[:, :, None], X[:, None, :])
    C = P - P.transpose(1, 2)
    trC2 = torch.einsum("bmnij,bmnji->bmn", C, C)
    tr_ss = trC2[:, 1:, 1:].sum(dim=(-1, -2))
    tr_0i = trC2[:, 0, 1:].sum(dim=-1)
    ph_s = 1j * complex(math.cos(eps), -math.sin(eps))
    ph_t = -1j * complex(math.cos(eps), math.sin(eps))
    S_ym = -0.25 * float(N) * ph_s * tr_ss - 0.5 * float(N) * ph_t * tr_0i
    tr0_sq = torch.einsum("bij,bji->b", X[:, 0], X[:, 0])
    trs_sq = torch.einsum("bmij,bmji->b", X[:, 1:], X[:, 1:])
    return S_ym + 0.5 * float(N) * (kappa0 * tr0_sq + kappas * trs_sq)


def drift_0d_bosonic(X, N: int, eps: float, kappa0: float = 0.5, kappas: float = 0.5):
    """Exact holomorphic traceless bosonic NT drift F_mu = (dS_B/dX_mu)^T."""
    import torch

    _, D, _, _ = X.shape
    P = torch.matmul(X[:, :, None], X[:, None, :])
    C = P - P.transpose(1, 2)
    comm_nu = torch.matmul(X[:, None, :], C) - torch.matmul(C, X[:, None, :])
    ph_s = 1j * complex(math.cos(eps), -math.sin(eps))
    ph_t = -1j * complex(math.cos(eps), math.sin(eps))
    W = torch.full((D, D), ph_s, dtype=torch.complex128, device=X.device)
    W[0, 1:] = ph_t
    W[1:, 0] = ph_t
    W.fill_diagonal_(0.0)
    F = -float(N) * torch.einsum("mn,bmnij->bmij", W, comm_nu)
    F[:, 0] = F[:, 0] + float(N) * kappa0 * X[:, 0]
    F[:, 1:] = F[:, 1:] + float(N) * kappas * X[:, 1:]
    tr = torch.diagonal(F, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
    eye = torch.eye(N, dtype=torch.complex128, device=X.device)
    return F - tr * eye


def fit_nns_drift_exponent(u_samples) -> Dict[str, Any]:
    import numpy as np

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


def project_so3_quadrupole(T3_blk):
    import torch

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


def build_dual_trust_audit(
    nns: Dict[str, Any],
    nh_arr,
    ferm_active: bool,
    smin_samples=None,
    ffrac_samples=None,
) -> Dict[str, Any]:
    """Enforce the 3-part Dual Trust Audit:
    1. NNS drift-tail exponent (p_drift > 3 or exp_decay)
    2. N_Herm boundedness (< 2.5 and non-runaway)
    3. Singular-drift fermion audit (sigma_min distribution + fermion drift fraction)
    """
    import numpy as np

    nh_mean = float(np.mean(nh_arr))
    nh_max = float(np.max(nh_arr))
    half = nh_arr.shape[0] // 2
    nh_h1 = float(np.mean(nh_arr[:half]))
    nh_h2 = float(np.mean(nh_arr[half:]))
    n_herm_bounded = bool((nh_max < 2.5) and (nh_h2 <= 1.5 * nh_h1 + 0.1))
    nns_ok = bool(nns["exp_decay"] or (nns["p_drift"] > 3.0))

    ferm_audit: Dict[str, Any] = {"fermions_active": bool(ferm_active)}
    singular_ok = True
    if ferm_active and smin_samples is not None and len(smin_samples) > 0:
        sa = np.asarray(smin_samples, dtype=np.float64).ravel()
        fa = np.asarray(ffrac_samples, dtype=np.float64).ravel()
        s_min = float(np.min(sa))
        s_p01 = float(np.quantile(sa, 0.01))
        s_p10 = float(np.quantile(sa, 0.10))
        s_med = float(np.median(sa))
        frac_lt_1e3 = float(np.mean(sa < 1e-3))
        frac_lt_5e3 = float(np.mean(sa < 5e-3))
        ff_mean = float(np.mean(fa))
        ff_p99 = float(np.quantile(fa, 0.99))
        ff_max = float(np.max(fa))
        singular_ok = bool((s_min >= 1e-3) and (s_p01 >= 5e-3) and (frac_lt_1e3 == 0.0))
        ferm_audit.update(
            {
                "sigma_min_min": s_min,
                "sigma_min_p01": s_p01,
                "sigma_min_p10": s_p10,
                "sigma_min_median": s_med,
                "frac_sigma_min_lt_1e-3": frac_lt_1e3,
                "frac_sigma_min_lt_5e-3": frac_lt_5e3,
                "ferm_drift_frac_mean": ff_mean,
                "ferm_drift_frac_p99": ff_p99,
                "ferm_drift_frac_max": ff_max,
                "singular_drift_free": singular_ok,
            }
        )

    trusted = bool(nns_ok and n_herm_bounded and singular_ok)
    if not n_herm_bounded:
        status = "CLM_UNTRUSTED_NH_RUNAWAY"
    elif ferm_active and not singular_ok:
        status = "CLM_UNTRUSTED_SINGULAR_DRIFT"
    elif not nns_ok:
        status = "CLM_UNTRUSTED_DRIFT_TAIL"
    else:
        status = "CLM_TRUSTED"

    return {
        "N_herm": {
            "mean": nh_mean,
            "max": nh_max,
            "first_half": nh_h1,
            "second_half": nh_h2,
            "bounded": n_herm_bounded,
        },
        "nns": nns,
        "nns_ok": nns_ok,
        "fermion_singular_audit": ferm_audit,
        "CLM_TRUSTED": trusted,
        "CLM_STATUS": status,
    }


def compute_spatial_and_spin2_observables(
    X_sp,
    X_0,
    D: int,
    N: int,
    B: int,
    device,
):
    """Compute spatial inertia, causal band localization, and spin-2 vs spin-0 gaps (both SO(3) and SO(D-1))."""
    import numpy as np
    import torch

    n_sp = D - 1
    n_blk = max(2, N // 3)
    n_win = N - n_blk + 1

    TH_raw = torch.einsum("bmij,bnji->bmn", X_sp, X_sp.conj().transpose(-1, -2)).real / float(N)
    TH = 0.5 * (TH_raw + TH_raw.transpose(-1, -2))
    eigs_h = torch.linalg.eigvalsh(TH).cpu().numpy()[:, ::-1]

    R2_full = torch.diagonal(TH, dim1=-2, dim2=-1).sum(dim=-1)
    R2_3d = TH[:, 0, 0] + TH[:, 1, 1] + TH[:, 2, 2]
    Q_3d = project_so3_quadrupole(TH[:, :3, :3])
    I_sp = torch.eye(n_sp, dtype=torch.float64, device=device)[None]
    h_sp = (TH - (R2_full[:, None, None] / float(n_sp)) * I_sp).reshape(B, n_sp * n_sp)

    H0 = 0.5 * (X_0 + X_0.conj().transpose(-1, -2))
    _, U0 = torch.linalg.eigh(H0)
    X_rot = torch.matmul(torch.matmul(U0.conj().transpose(-1, -2)[:, None], X_sp), U0[:, None])
    sq_rot = (X_rot.real ** 2 + X_rot.imag ** 2).sum(dim=1)
    sq_mean = sq_rot.mean(dim=0).cpu().numpy() / float(n_sp)

    idx_grid = torch.arange(N, dtype=torch.float64, device=device)
    dist2 = (idx_grid[:, None] - idx_grid[None, :]) ** 2
    w_b = torch.sqrt((sq_rot * dist2[None]).sum(dim=(-1, -2)) / sq_rot.sum(dim=(-1, -2)).clamp(min=1e-18)) / float(N)

    R2_t_b = torch.zeros(B, n_win, dtype=torch.float64, device=device)
    Q_t_b = torch.zeros(B, n_win, 5, dtype=torch.float64, device=device)
    R2_sp_t_b = torch.zeros(B, n_win, dtype=torch.float64, device=device)
    h_sp_t_b = torch.zeros(B, n_win, n_sp * n_sp, dtype=torch.float64, device=device)
    I_sp_w = torch.eye(n_sp, dtype=torch.float64, device=device)[None]
    for t in range(n_win):
        blk = X_rot[:, :, t : t + n_blk, t : t + n_blk]
        T_t_raw = torch.einsum("bmij,bnji->bmn", blk, blk.conj().transpose(-1, -2)).real / float(n_blk)
        T_t = 0.5 * (T_t_raw + T_t_raw.transpose(-1, -2))
        R2_t_b[:, t] = T_t[:, 0, 0] + T_t[:, 1, 1] + T_t[:, 2, 2]
        Q_t_b[:, t] = project_so3_quadrupole(T_t[:, :3, :3])
        r_sp = torch.diagonal(T_t, dim1=-2, dim2=-1).sum(dim=-1)
        R2_sp_t_b[:, t] = r_sp
        h_sp_t_b[:, t] = (T_t - (r_sp[:, None, None] / float(n_sp)) * I_sp_w).reshape(B, n_sp * n_sp)

    return {
        "eigs_h": eigs_h,
        "R2_3d": R2_3d.cpu().numpy(),
        "Q_3d": Q_3d.cpu().numpy(),
        "R2_sp": R2_full.cpu().numpy(),
        "h_sp": h_sp.cpu().numpy(),
        "sq_mean": sq_mean,
        "w_b": w_b.cpu().numpy(),
        "R2_t": R2_t_b.cpu().numpy(),
        "Q_t": Q_t_b.cpu().numpy(),
        "R2_sp_t": R2_sp_t_b.cpu().numpy(),
        "h_sp_t": h_sp_t_b.cpu().numpy(),
        "n_blk": n_blk,
        "n_win": n_win,
    }


def summarize_0d_spin2_and_causality(snaps: List[Dict[str, Any]], D: int, N: int, B: int) -> Dict[str, Any]:
    import numpy as np

    n_sp = D - 1
    k_h_sp = (n_sp * (n_sp + 1)) // 2 - 1
    eigs_h = np.stack([s["eigs_h"] for s in snaps], axis=0)
    eig_stats = [
        {"mean": float(np.mean(eigs_h[:, :, k])), "se": float(np.std(np.mean(eigs_h[:, :, k], axis=0), ddof=1) / math.sqrt(B))}
        for k in range(n_sp)
    ]

    band_prof_acc = np.zeros(N, dtype=np.float64)
    for s in snaps:
        sq_m = s["sq_mean"]
        for d_off in range(N):
            band_prof_acc[d_off] += float(np.mean(np.diagonal(sq_m, offset=d_off)))
    band_prof = (band_prof_acc / float(len(snaps))).tolist()
    band_decay = float(band_prof[-1] / max(band_prof[0], 1e-18))
    wb_arr = np.stack([s["w_b"] for s in snaps], axis=0)
    wb_ch = np.mean(wb_arr, axis=0)

    def _susc_and_direct(r_key: str, q_key: str, rt_key: str, qt_key: str, dof_q: float, n_sub: int) -> Dict[str, Any]:
        rf = np.stack([s[r_key] for s in snaps], axis=0)
        qf = np.stack([s[q_key] for s in snaps], axis=0)
        var_r = np.var(rf, axis=0, ddof=1)
        var_q = np.sum(np.var(qf, axis=0, ddof=1), axis=-1) / dof_q
        chi0_raw = float(np.mean(var_r))
        chi2_raw = float(np.mean(var_q))
        chi_ratio_norm = float(n_sub) * chi2_raw / max(chi0_raw, 1e-18)
        m20_ch = np.sqrt(np.maximum(var_r, 1e-18) / np.maximum(float(n_sub) * var_q, 1e-18))

        rt_arr = np.stack([s[rt_key] for s in snaps], axis=0)
        qt_arr = np.stack([s[qt_key] for s in snaps], axis=0)
        n_win = rt_arr.shape[2]
        max_dt = min(4, n_win - 1)
        C0_ch = np.zeros((B, max_dt + 1), dtype=np.float64)
        C2_ch = np.zeros((B, max_dt + 1), dtype=np.float64)
        for b_i in range(B):
            dr = rt_arr[:, b_i, :] - np.mean(rt_arr[:, b_i, :], axis=0, keepdims=True)
            dq = qt_arr[:, b_i, :, :] - np.mean(qt_arr[:, b_i, :, :], axis=0, keepdims=True)
            for dt_k in range(max_dt + 1):
                npairs = n_win - dt_k
                C0_ch[b_i, dt_k] = float(np.mean(dr[:, :npairs] * dr[:, dt_k:]))
                C2_ch[b_i, dt_k] = float(np.sum(np.mean(dq[:, :npairs, :] * dq[:, dt_k:, :], axis=(0, 1))) / dof_q)
        C0_m = np.mean(C0_ch, axis=0)
        C2_m = np.mean(C2_ch, axis=0)
        m0_dir = math.log(C0_m[0] / C0_m[1]) if (max_dt >= 1 and C0_m[0] > 0 and C0_m[1] > 0) else None
        m2_dir = math.log(C2_m[0] / C2_m[1]) if (max_dt >= 1 and C2_m[0] > 0 and C2_m[1] > 0) else None
        m20_dir = (m2_dir / m0_dir) if (m0_dir and m2_dir and m0_dir > 0) else None
        return {
            "chi0_raw": chi0_raw,
            "chi2_raw": chi2_raw,
            "chi2_over_chi0_norm": chi_ratio_norm,
            "m2_over_m0_susceptibility": float(np.mean(m20_ch)),
            "m2_over_m0_susceptibility_se": float(np.std(m20_ch, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
            "C0_corr": C0_m.tolist(),
            "C2_corr": C2_m.tolist(),
            "m0_direct": m0_dir,
            "m2_direct": m2_dir,
            "m2_over_m0_direct": m20_dir,
        }

    so3_s = _susc_and_direct("R2_3d", "Q_3d", "R2_t", "Q_t", dof_q=5.0, n_sub=3)
    so_sp_s = _susc_and_direct("R2_sp", "h_sp", "R2_sp_t", "h_sp_t", dof_q=float(k_h_sp), n_sub=n_sp)

    return {
        "spatial_inertia_herm": {
            "eigenvalues": eig_stats,
            "anisotropy_l1_over_lLast": eig_stats[0]["mean"] / max(eig_stats[-1]["mean"], 1e-15),
            "anisotropy_l3_over_l4": (eig_stats[2]["mean"] / max(eig_stats[3]["mean"], 1e-15)) if n_sp >= 4 else None,
            "anisotropy_l1_over_l3": eig_stats[0]["mean"] / max(eig_stats[2]["mean"], 1e-15),
        },
        "causality_locality": {
            "band_profile_by_offset": band_prof,
            "band_decay_last_over_diag": band_decay,
            "w_band_over_N_mean": float(np.mean(wb_ch)),
            "w_band_over_N_se": float(np.std(wb_ch, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
        },
        "spin2_vs_spin0": so3_s,
        "spin2_vs_spin0_so_Dminus1": so_sp_s,
    }


# ---------------------------------------------------------------------------
# Prong 1 Engines: Unquenched Fermionic 0D CLM & Exact Reweighted HMC
# ---------------------------------------------------------------------------

def run_0d_fermionic_clm_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    seed = int(cfg.get("seed", 101))
    torch.manual_seed(seed)
    np.random.seed(seed)

    D = int(cfg["D"])
    N = int(cfg["N"])
    eps = float(cfg["eps"])
    mf = float(cfg.get("m_f", 0.5))
    cf = float(cfg.get("c_f", 0.5 if D == 10 else 1.0))
    ferm_contour = str(cfg.get("ferm_contour", "nt"))
    kappa0 = float(cfg.get("kappa0", 0.5))
    kappas = float(cfg.get("kappas", 0.5))
    dtau0 = float(cfg.get("dtau0", 4e-4))
    u_cap = float(cfg.get("u_cap", 8.0))
    n_cool = int(cfg.get("n_cool", 5))
    n_therm = int(cfg.get("n_therm", 1500))
    n_meas = int(cfg.get("n_meas", 2500))
    meas_stride = int(cfg.get("meas_stride", 5))
    B = int(cfg.get("B", 12))

    ferm_active = cf > 0.0
    ft = make_fermion_tensors(D, N, eps, ferm_contour, device) if ferm_active else None

    X = 0.30 * suN_noise_matrices(B, D, N, device) / math.sqrt(float(N))
    nh_t_list: List["torch.Tensor"] = []
    u_t_list: List["torch.Tensor"] = []
    dt_t_list: List["torch.Tensor"] = []
    smin_hist: List[np.ndarray] = []
    ffrac_hist: List[np.ndarray] = []
    t0_list, ts_list, t2_list = [], [], []
    snaps: List[Dict[str, Any]] = []
    diverged = False

    with torch.no_grad():
        for it in range(n_therm + n_meas):
            Fb = drift_0d_bosonic(X, N, eps, kappa0=kappa0, kappas=kappas)
            if ferm_active:
                _, Ff, M, _ = ferm_action_and_drift(X, ft, mf, cf, need_action=False)
                Ft = Fb + Ff
            else:
                Ff = None
                M = None
                Ft = Fb

            u_per_chain = torch.amax(torch.abs(Ft), dim=(-1, -2, -3))
            u_step_t = torch.max(u_per_chain)
            dt_t = torch.clamp(dtau0 * torch.clamp(u_cap / u_step_t.clamp(min=u_cap), max=1.0), min=1e-6)
            eta = suN_noise_matrices(B, D, N, device)
            X = X - dt_t * Ft + torch.sqrt(2.0 * dt_t) * eta
            X = gauge_cool_step(X, n_steps=n_cool)

            if (it % 100 == 99) and (not bool(torch.isfinite(X).all().item())):
                diverged = True
                break

            if it < n_therm:
                continue

            nh_t_list.append(herm_norm(X))
            u_t_list.append(u_per_chain)
            dt_t_list.append(dt_t)

            if (it - n_therm) % meas_stride != 0:
                continue

            t0_h = torch.einsum("bij,bji->b", X[:, 0], X[:, 0]) / float(N)
            ts_h = torch.einsum("bmij,bmji->b", X[:, 1:], X[:, 1:]) / float(N * (D - 1))
            t2_h = torch.einsum("bmij,bmji->b", X, X) / float(N * D)
            t0_list.append(t0_h.cpu().numpy())
            ts_list.append(ts_h.cpu().numpy())
            t2_list.append(t2_h.cpu().numpy())

            if ferm_active and (((it - n_therm) // meas_stride) % (2 if (D == 10 and N >= 6) else 1) == 0):
                svals = torch.linalg.svdvals(M)[:, -1].cpu().numpy()
                smin_hist.append(svals)
                nf = torch.sqrt((Ff.real ** 2 + Ff.imag ** 2).sum(dim=(-1, -2, -3)))
                nt = torch.sqrt((Ft.real ** 2 + Ft.imag ** 2).sum(dim=(-1, -2, -3))).clamp(min=1e-12)
                ffrac_hist.append((nf / nt).cpu().numpy())

            snaps.append(compute_spatial_and_spin2_observables(X[:, 1:], X[:, 0], D, N, B, device))

    elapsed = time.time() - t0
    if diverged or len(t2_list) < 20:
        return {
            "tag": cfg.get("tag", f"p1_D{D}_N{N}_eps{eps:.2f}_mf{mf:.2f}"),
            "config": cfg,
            "device": str(device),
            "device_name": torch.cuda.get_device_name(0) if device.type == "cuda" else "cpu",
            "elapsed_sec": elapsed,
            "diverged": True,
            "CLM_TRUSTED": False,
            "CLM_STATUS": "CLM_UNTRUSTED_SINGULAR_DRIFT" if ferm_active else "CLM_UNTRUSTED_DRIFT_TAIL",
        }

    nh_arr = torch.stack(nh_t_list, dim=0).cpu().numpy()
    u_arr = torch.stack(u_t_list, dim=0).cpu().numpy()
    dt_arr = torch.stack(dt_t_list, dim=0).cpu().numpy()
    nns = fit_nns_drift_exponent(u_arr.ravel())
    audit = build_dual_trust_audit(
        nns=nns,
        nh_arr=nh_arr,
        ferm_active=ferm_active,
        smin_samples=np.asarray(smin_hist) if ferm_active else None,
        ffrac_samples=np.asarray(ffrac_hist) if ferm_active else None,
    )

    def _cplx_stats(lst):
        arr = np.asarray(lst)
        ch_re = np.mean(arr.real, axis=0)
        ch_im = np.mean(arr.imag, axis=0)
        return {
            "re_mean": float(np.mean(ch_re)),
            "re_se": float(np.std(ch_re, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
            "im_mean": float(np.mean(ch_im)),
            "im_se": float(np.std(ch_im, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
        }

    phys = summarize_0d_spin2_and_causality(snaps, D=D, N=N, B=B)
    res: Dict[str, Any] = {
        "tag": cfg.get("tag", f"p1_D{D}_N{N}_eps{eps:.2f}_mf{mf:.2f}"),
        "config": cfg,
        "device": str(device),
        "device_name": torch.cuda.get_device_name(0) if device.type == "cuda" else "cpu",
        "elapsed_sec": elapsed,
        "diverged": False,
        "dtau_mean": float(np.mean(dt_hist)),
        "dtau_min": float(np.min(dt_hist)),
        "holomorphic_moments": {
            "t0": _cplx_stats(t0_list),
            "ts": _cplx_stats(ts_list),
            "t2": _cplx_stats(t2_list),
        },
    }
    res.update(audit)
    res.update(phys)
    return res


def run_0d_fermionic_rw_hmc_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    """Exact sign-reweighted HMC on Hermitian su(N) for D=4 small-N calibration (<O det(M) e^{-S_B}> / <det(M) e^{-S_B}>)."""
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    seed = int(cfg.get("seed", 42))
    torch.manual_seed(seed)
    np.random.seed(seed)

    D = int(cfg["D"])
    N = int(cfg["N"])
    eps = float(cfg["eps"])
    mf = float(cfg.get("m_f", 0.5))
    cf = float(cfg.get("c_f", 1.0))
    ferm_contour = str(cfg.get("ferm_contour", "nt"))
    kappa0 = float(cfg.get("kappa0", 0.5))
    kappas = float(cfg.get("kappas", 0.5))
    B = int(cfg.get("B", 32))
    n_warmup = int(cfg.get("n_warmup", 400))
    n_meas = int(cfg.get("n_meas", 1600))
    n_steps = int(cfg.get("n_steps", 8))

    ft = make_fermion_tensors(D, N, eps, ferm_contour, device)
    eye_N = torch.eye(N, dtype=torch.complex128, device=device)

    def eval_re_grad(Xm):
        Xg = Xm.detach().requires_grad_(True)
        Sb = eval_0d_bosonic_action(Xg, N, eps, kappa0=kappa0, kappas=kappas)
        M = build_holomorphic_fermion_matrix(Xg, ft, mf)
        _, lad = torch.linalg.slogdet(M)
        S_re = (Sb.real - cf * lad)
        g = torch.autograd.grad(S_re.sum(), Xg)[0]
        g = 0.5 * (g + g.conj().transpose(-1, -2))
        tr = torch.diagonal(g, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
        g = g - tr * eye_N
        return S_re.detach(), g.detach()

    X = 0.35 * suN_noise_matrices(B, D, N, device) / math.sqrt(float(N))
    Sc, gc = eval_re_grad(X)
    dt = 0.04
    t0_l, ts_l, t2_l, w_l = [], [], [], []
    acc_meas = 0.0

    for it in range(n_warmup + n_meas):
        P0 = suN_noise_matrices(B, D, N, device)
        H0 = Sc + 0.5 * (P0.real ** 2 + P0.imag ** 2).sum(dim=(-1, -2, -3))
        Xq = X.clone()
        Pq = P0 - 0.5 * dt * gc
        for st in range(n_steps):
            Xq = Xq + dt * Pq
            Sq, gq = eval_re_grad(Xq)
            Pq = Pq - (dt if st < n_steps - 1 else 0.5 * dt) * gq
        H1 = Sq + 0.5 * (Pq.real ** 2 + Pq.imag ** 2).sum(dim=(-1, -2, -3))
        acc = torch.log(torch.rand(B, device=device).clamp(min=1e-15)) < -(H1 - H0)
        X = torch.where(acc[:, None, None, None], Xq, X)
        Sc = torch.where(acc, Sq, Sc)
        gc = torch.where(acc[:, None, None, None], gq, gc)
        ar = float(acc.to(torch.float64).mean().item())
        if it < n_warmup:
            if it < int(0.8 * n_warmup):
                if ar < 0.65:
                    dt = max(0.004, dt * 0.95)
                elif ar > 0.85:
                    dt = min(0.12, dt * 1.03)
        else:
            acc_meas += ar / float(n_meas)
            if (it - n_warmup) % 2 == 0:
                with torch.no_grad():
                    Sb = eval_0d_bosonic_action(X, N, eps, kappa0=kappa0, kappas=kappas)
                    M = build_holomorphic_fermion_matrix(X, ft, mf)
                    sgn, _ = torch.linalg.slogdet(M)
                    Sf_im = -cf * torch.angle(sgn)
                    w = torch.exp(-1j * (Sb.imag + Sf_im))
                    t0_v = torch.einsum("bij,bji->b", X[:, 0], X[:, 0]).real / float(N)
                    ts_v = torch.einsum("bmij,bmji->b", X[:, 1:], X[:, 1:]).real / float(N * (D - 1))
                    t2_v = torch.einsum("bmij,bmji->b", X, X).real / float(N * D)
                    t0_l.append(t0_v.cpu().numpy())
                    ts_l.append(ts_v.cpu().numpy())
                    t2_l.append(t2_v.cpu().numpy())
                    w_l.append(w.cpu().numpy())

    w_arr = np.asarray(w_l)
    den = np.mean(w_arr, axis=0)
    avg_phase = float(np.abs(np.mean(w_arr)))
    avg_phase_se = float(np.std(np.mean(w_arr.real, axis=0), ddof=1) / math.sqrt(B))

    def _rw_stat(arr_l):
        arr = np.asarray(arr_l)
        ch = np.mean(w_arr * arr, axis=0) / den
        return {
            "re_mean": float(np.mean(ch.real)),
            "re_se": float(np.std(ch.real, ddof=1) / math.sqrt(B)),
            "im_mean": float(np.mean(ch.imag)),
            "im_se": float(np.std(ch.imag, ddof=1) / math.sqrt(B)),
        }

    return {
        "tag": cfg.get("tag", f"hmc_D{D}_N{N}_eps{eps:.2f}_mf{mf:.2f}"),
        "config": cfg,
        "device": str(device),
        "elapsed_sec": time.time() - t0,
        "acceptance": acc_meas,
        "avg_phase": avg_phase,
        "avg_phase_se": avg_phase_se,
        "t0": _rw_stat(t0_l),
        "ts": _rw_stat(ts_l),
        "t2": _rw_stat(t2_l),
    }


# ---------------------------------------------------------------------------
# Prong 2 Engines: (0+1)D Worldline Hopping Causal Chain (Nt in {8, 16})
# ---------------------------------------------------------------------------

def exact_free_worldline_chain(
    D: int,
    N: int,
    Nt: int,
    eps: float,
    kappa0: float,
    kappas: float,
    kappa_hop: float,
) -> Dict[str, Any]:
    """Exact closed-form complex-contour propagator and connected correlators for g_ym = 0 worldline chain."""
    import cmath

    phi0 = 1.0j * complex(math.cos(eps), -math.sin(eps))
    phis = -1.0j * complex(math.cos(eps), math.sin(eps))
    d_su = N * N - 1
    G0_p = [
        1.0 / (float(N) * (kappa0 + kappa_hop * phi0 * 4.0 * (math.sin(math.pi * p / float(Nt)) ** 2)))
        for p in range(Nt)
    ]
    Gs_p = [
        1.0 / (float(N) * (kappas + kappa_hop * phis * 4.0 * (math.sin(math.pi * p / float(Nt)) ** 2)))
        for p in range(Nt)
    ]
    G0_0 = sum(G0_p) / float(Nt)
    Gs_t = [
        sum(Gs_p[p] * cmath.exp(2.0j * math.pi * p * dt / float(Nt)) for p in range(Nt)) / float(Nt)
        for dt in range(Nt)
    ]
    t0_exact = (float(d_su) / float(N)) * G0_0
    ts_exact = (float(d_su) / float(N)) * Gs_t[0]
    return {
        "t0_re": float(t0_exact.real),
        "t0_im": float(t0_exact.imag),
        "ts_re": float(ts_exact.real),
        "ts_im": float(ts_exact.imag),
        "Gs_modes_abs": [abs(z) for z in Gs_t],
    }


def eval_worldline_action(
    X,
    N: int,
    eps: float,
    kappa0: float,
    kappas: float,
    kappa_hop: float,
    g_ym: float = 1.0,
):
    """Evaluate holomorphic (0+1)D NT-contour worldline action:
    - Potential: S_pot = sum_t S_0D_NT(X(t); eps)
    - Kinetic: S_kin = 0.5 * N * kappa_hop * sum_t (phi_0 Tr(dX_0^2) + phi_s sum_i Tr(dX_i^2))
      where phi_0 = +i exp(-i eps) (target-space eta_00=-1), phi_s = -i exp(+i eps) (eta_ii=+1).
      At eps -> 0: exp(-S) -> exp(+i S_Lor); at eps = pi/2: exp(-S) -> exp(-S_Euc);
      for all eps in (0, pi/2], Re(phi_0) = Re(phi_s) = sin(eps) > 0.
    """
    import torch

    if g_ym != 0.0:
        P = torch.matmul(X[:, :, :, None], X[:, :, None, :])
        C = P - P.transpose(2, 3)
        trC2 = torch.einsum("btmnij,btmnji->btmn", C, C)
        tr_ss = trC2[:, :, 1:, 1:].sum(dim=(-1, -2))
        tr_0i = trC2[:, :, 0, 1:].sum(dim=-1)
        ph_s = 1.0j * complex(math.cos(eps), -math.sin(eps))
        ph_t = -1.0j * complex(math.cos(eps), math.sin(eps))
        S_ym = (g_ym * g_ym) * (-0.25 * float(N) * ph_s * tr_ss - 0.5 * float(N) * ph_t * tr_0i).sum(dim=1)
    else:
        S_ym = torch.zeros(X.shape[0], dtype=torch.complex128, device=X.device)

    tr0 = torch.einsum("btij,btji->bt", X[:, :, 0], X[:, :, 0]).sum(dim=1)
    trs = torch.einsum("btmij,btmji->bt", X[:, :, 1:], X[:, :, 1:]).sum(dim=1)
    S_mass = 0.5 * float(N) * (kappa0 * tr0 + kappas * trs)

    if kappa_hop != 0.0:
        phi0 = 1.0j * complex(math.cos(eps), -math.sin(eps))
        phis = -1.0j * complex(math.cos(eps), math.sin(eps))
        dX = torch.roll(X, shifts=-1, dims=1) - X
        d0 = torch.einsum("btij,btji->bt", dX[:, :, 0], dX[:, :, 0]).sum(dim=1)
        ds = torch.einsum("btmij,btmji->bt", dX[:, :, 1:], dX[:, :, 1:]).sum(dim=1)
        S_kin = 0.5 * float(N) * kappa_hop * (phi0 * d0 + phis * ds)
    else:
        S_kin = torch.zeros_like(S_mass)

    return S_ym + S_mass + S_kin


def drift_worldline(
    X,
    N: int,
    eps: float,
    kappa0: float,
    kappas: float,
    kappa_hop: float,
    g_ym: float = 1.0,
):
    import torch

    _, _, D, _, _ = X.shape
    if g_ym != 0.0:
        P = torch.matmul(X[:, :, :, None], X[:, :, None, :])
        C = P - P.transpose(2, 3)
        comm_nu = torch.matmul(X[:, :, None, :], C) - torch.matmul(C, X[:, :, None, :])
        ph_s = 1.0j * complex(math.cos(eps), -math.sin(eps))
        ph_t = -1.0j * complex(math.cos(eps), math.sin(eps))
        W = torch.full((D, D), ph_s, dtype=torch.complex128, device=X.device)
        W[0, 1:] = ph_t
        W[1:, 0] = ph_t
        W.fill_diagonal_(0.0)
        F = -float(N) * (g_ym * g_ym) * torch.einsum("mn,btmnij->btmij", W, comm_nu)
    else:
        F = torch.zeros_like(X)

    F[:, :, 0] = F[:, :, 0] + float(N) * kappa0 * X[:, :, 0]
    F[:, :, 1:] = F[:, :, 1:] + float(N) * kappas * X[:, :, 1:]
    if kappa_hop != 0.0:
        phi0 = 1.0j * complex(math.cos(eps), -math.sin(eps))
        phis = -1.0j * complex(math.cos(eps), math.sin(eps))
        lap = 2.0 * X - torch.roll(X, shifts=-1, dims=1) - torch.roll(X, shifts=1, dims=1)
        F[:, :, 0] = F[:, :, 0] + float(N) * kappa_hop * phi0 * lap[:, :, 0]
        F[:, :, 1:] = F[:, :, 1:] + float(N) * kappa_hop * phis * lap[:, :, 1:]

    tr = torch.diagonal(F, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
    eye = torch.eye(N, dtype=torch.complex128, device=X.device)
    return F - tr * eye


def worldline_herm_norm(X) -> "torch.Tensor":
    import torch

    _, Nt, D, N, _ = X.shape
    diff = X - X.conj().transpose(-1, -2)
    return -torch.einsum("btmij,btmji->b", diff, diff).real / (2.0 * float(N * D * Nt))


def global_gauge_cool_worldline(X, n_steps: int = 3):
    """Sync-free global SL(N, C) gauge cooling X_mu(t) -> g X_mu(t) g^{-1} preserving S_kin + S_pot."""
    import torch

    B = X.shape[0]
    cur = worldline_herm_norm(X)
    for _ in range(n_steps):
        Xdag = X.conj().transpose(-1, -2)
        G = (torch.matmul(X, Xdag) - torch.matmul(Xdag, X)).sum(dim=(1, 2))
        gn = torch.sqrt((G.real ** 2 + G.imag ** 2).sum(dim=(-1, -2)))
        eta = (0.28 / (gn + 0.35)).clamp(max=0.32)
        H_step = -eta[:, None, None] * G
        g_both = torch.linalg.matrix_exp(torch.cat([H_step, -H_step], dim=0))
        X_new = torch.matmul(torch.matmul(g_both[:B, None, None], X), g_both[B:, None, None])
        new_n = worldline_herm_norm(X_new)
        imp = new_n <= cur
        X = torch.where(imp[:, None, None, None, None], X_new, X)
        cur = torch.where(imp, new_n, cur)
    return X


def extract_periodic_gap(C_chains, Nt: int) -> Dict[str, Any]:
    """Extract effective spin-0/spin-2 mass gaps from periodic worldline two-point correlators."""
    import numpy as np

    B = C_chains.shape[0]
    C_mean = np.mean(C_chains, axis=0)
    C_se = np.std(C_chains, axis=0, ddof=1) / math.sqrt(B) if B > 1 else np.zeros(Nt)

    def _log_gap(c_arr, dt_idx: int) -> float:
        if c_arr[dt_idx] <= 1e-18 or c_arr[dt_idx + 1] <= 1e-18:
            return float("nan")
        if c_arr[dt_idx + 1] >= c_arr[dt_idx]:
            return float("nan")
        return math.log(c_arr[dt_idx] / c_arr[dt_idx + 1])

    def _acosh_dC_gap(c_arr, dt_idx: int) -> float:
        if dt_idx < 1 or dt_idx + 2 >= len(c_arr):
            return float("nan")
        d0 = c_arr[dt_idx] - c_arr[dt_idx + 1]
        dm = c_arr[dt_idx - 1] - c_arr[dt_idx]
        dp = c_arr[dt_idx + 1] - c_arr[dt_idx + 2]
        if d0 <= 1e-18:
            return float("nan")
        ratio = (dm + dp) / (2.0 * d0)
        if ratio <= 1.0:
            return float("nan")
        return math.acosh(ratio)

    def _jk_gap(fn, dt_idx: int):
        v_m = fn(C_mean, dt_idx)
        if not math.isfinite(v_m):
            return None, None
        if B <= 2:
            return float(v_m), 0.0
        jks = []
        for drop in range(B):
            c_jk = (np.sum(C_chains, axis=0) - C_chains[drop]) / float(B - 1)
            vj = fn(c_jk, dt_idx)
            if math.isfinite(vj):
                jks.append(vj)
        se = float(math.sqrt((len(jks) - 1) / max(len(jks), 1)) * np.std(jks, ddof=0)) if len(jks) > 2 else 0.0
        return float(v_m), se

    def _acosh_raw_gap(c_arr, dt_idx: int) -> float:
        if dt_idx < 1 or dt_idx + 1 >= len(c_arr) or c_arr[dt_idx] <= 1e-18:
            return float("nan")
        ratio = (c_arr[dt_idx - 1] + c_arr[dt_idx + 1]) / (2.0 * c_arr[dt_idx])
        if ratio <= 1.0:
            return float("nan")
        return math.acosh(ratio)

    m_dir_01, se_dir_01 = _jk_gap(_log_gap, 0)
    m_dir_12, se_dir_12 = _jk_gap(_log_gap, 1)
    m_acosh_1, se_acosh_1 = _jk_gap(_acosh_dC_gap, 1)
    m_acosh_raw_1, se_acosh_raw_1 = _jk_gap(_acosh_raw_gap, 1)
    m_best = m_acosh_1 if m_acosh_1 is not None else (m_dir_12 if m_dir_12 is not None else m_dir_01)
    se_best = se_acosh_1 if m_acosh_1 is not None else (se_dir_12 if m_dir_12 is not None else se_dir_01)
    return {
        "C_mean": C_mean[: Nt // 2 + 1].tolist(),
        "C_se": C_se[: Nt // 2 + 1].tolist(),
        "m_dir_01": m_dir_01,
        "m_dir_01_se": se_dir_01,
        "m_dir_12": m_dir_12,
        "m_dir_12_se": se_dir_12,
        "m_acosh_1": m_acosh_1,
        "m_acosh_1_se": se_acosh_1,
        "m_acosh_raw_1": m_acosh_raw_1,
        "m_acosh_raw_1_se": se_acosh_raw_1,
        "m_eff": m_best,
        "m_eff_se": se_best,
    }


def run_worldline_clm_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    seed = int(cfg.get("seed", 303))
    torch.manual_seed(seed)
    np.random.seed(seed)

    D = int(cfg.get("D", 4))
    N = int(cfg["N"])
    Nt = int(cfg["Nt"])
    eps = float(cfg["eps"])
    kappa0 = float(cfg.get("kappa0", 0.5))
    kappas = float(cfg.get("kappas", 0.5))
    kappa_hop = float(cfg["kappa_hop"])
    g_ym = float(cfg.get("g_ym", 1.0))
    dtau0 = float(cfg.get("dtau0", 5e-4))
    n_cool = int(cfg.get("n_cool", 4))
    n_therm = int(cfg.get("n_therm", 1200))
    n_meas = int(cfg.get("n_meas", 2000))
    meas_stride = int(cfg.get("meas_stride", 4))
    B = int(cfg.get("B", 12))

    X = 0.25 * suN_noise_matrices(B, Nt * D, N, device).reshape(B, Nt, D, N, N) / math.sqrt(float(N))
    nh_t_list: List["torch.Tensor"] = []
    u_t_list: List["torch.Tensor"] = []
    t0_list, ts_list, t2_list = [], [], []
    wb_list = []
    band_prof_acc = np.zeros(N, dtype=np.float64)
    n_snap = 0

    O0_corr = np.zeros((B, Nt), dtype=np.float64)
    O0_mean = np.zeros(B, dtype=np.float64)
    h2_corr = np.zeros((B, Nt), dtype=np.float64)
    R2_snap_list = []
    Q_snap_list = []
    eigs_h_list = []
    diverged = False

    idx_grid = torch.arange(N, dtype=torch.float64, device=device)
    dist2 = (idx_grid[:, None] - idx_grid[None, :]) ** 2

    with torch.no_grad():
        for it in range(n_therm + n_meas):
            F = drift_worldline(X, N, eps, kappa0=kappa0, kappas=kappas, kappa_hop=kappa_hop, g_ym=g_ym)
            u_per_chain = torch.amax(torch.abs(F), dim=(-1, -2, -3, -4))
            u_step_t = torch.max(u_per_chain)
            dt_t = torch.clamp(dtau0 * torch.clamp(8.0 / u_step_t.clamp(min=8.0), max=1.0), min=1e-6)
            eta = suN_noise_matrices(B, Nt * D, N, device).reshape(B, Nt, D, N, N)
            X = X - dt_t * F + torch.sqrt(2.0 * dt_t) * eta
            if n_cool > 0:
                X = global_gauge_cool_worldline(X, n_steps=n_cool)
            if (it % 100 == 99) and (not bool(torch.isfinite(X).all().item())):
                diverged = True
                break

            if it < n_therm:
                continue

            nh_t_list.append(worldline_herm_norm(X))
            u_t_list.append(u_per_chain)

            if (it - n_therm) % meas_stride != 0:
                continue

            t0_v = torch.einsum("btij,btji->b", X[:, :, 0], X[:, :, 0]) / float(Nt * N)
            ts_v = torch.einsum("btmij,btmji->b", X[:, :, 1:], X[:, :, 1:]) / float(Nt * (D - 1) * N)
            t2_v = torch.einsum("btmij,btmji->b", X, X) / float(Nt * D * N)
            t0_list.append(t0_v.cpu().numpy())
            ts_list.append(ts_v.cpu().numpy())
            t2_list.append(t2_v.cpu().numpy())

            # Slice-resolved Hermitian spatial inertia tensor T^H_{ij}(t)
            X_sp = X[:, :, 1:]
            TH_t_raw = torch.einsum("btmij,btnji->btmn", X_sp, X_sp.conj().transpose(-1, -2)).real / float(N)
            TH_t = 0.5 * (TH_t_raw + TH_t_raw.transpose(-1, -2))
            TH_avg = TH_t.mean(dim=1)
            eigs_h_list.append(torch.linalg.eigvalsh(TH_avg).cpu().numpy()[:, ::-1])

            T3_t = TH_t[:, :, :3, :3]
            O0_t = (T3_t[:, :, 0, 0] + T3_t[:, :, 1, 1] + T3_t[:, :, 2, 2]).cpu().numpy()
            Q2_t = project_so3_quadrupole(T3_t).cpu().numpy()

            R2_snap_list.append(O0_t)
            Q_snap_list.append(Q2_t)

            O0_mean += np.mean(O0_t, axis=1)
            f0 = np.fft.rfft(O0_t, axis=1)
            O0_corr += np.fft.irfft(f0 * np.conj(f0), n=Nt, axis=1) / float(Nt)

            f2 = np.fft.rfft(Q2_t, axis=1)
            h2_corr += np.mean(np.fft.irfft(f2 * np.conj(f2), n=Nt, axis=1), axis=2) / float(Nt)

            # Slice-by-slice H0(t) eigenbasis band localization w_band / N
            H0_t = 0.5 * (X[:, :, 0] + X[:, :, 0].conj().transpose(-1, -2))
            _, U0_t = torch.linalg.eigh(H0_t)
            X_rot = torch.matmul(torch.matmul(U0_t.conj().transpose(-1, -2)[:, :, None], X_sp), U0_t[:, :, None])
            sq_rot = (X_rot.real ** 2 + X_rot.imag ** 2).sum(dim=2)  # (B, Nt, N, N)
            w_bt = torch.sqrt((sq_rot * dist2[None, None]).sum(dim=(-1, -2)) / sq_rot.sum(dim=(-1, -2)).clamp(min=1e-18)) / float(N)
            wb_list.append(w_bt.mean(dim=1).cpu().numpy())

            sq_mean = sq_rot.mean(dim=(0, 1)).cpu().numpy() / float(D - 1)
            for d_off in range(N):
                band_prof_acc[d_off] += float(np.mean(np.diagonal(sq_mean, offset=d_off)))
            n_snap += 1

    elapsed = time.time() - t0
    if diverged or n_snap < 20:
        return {
            "tag": cfg.get("tag", f"wl_D{D}_N{N}_Nt{Nt}_kh{kappa_hop:.2f}_eps{eps:.2f}"),
            "config": cfg,
            "device": str(device),
            "elapsed_sec": elapsed,
            "diverged": True,
            "CLM_TRUSTED": False,
            "CLM_STATUS": "CLM_UNTRUSTED_DRIFT_TAIL",
        }

    nh_arr = torch.stack(nh_t_list, dim=0).cpu().numpy()
    u_arr = torch.stack(u_t_list, dim=0).cpu().numpy()
    nns = fit_nns_drift_exponent(u_arr.ravel())
    audit = build_dual_trust_audit(nns=nns, nh_arr=nh_arr, ferm_active=False)

    O0_corr /= float(n_snap)
    O0_mean /= float(n_snap)
    h2_corr /= float(n_snap)
    C0_chains = O0_corr - (O0_mean[:, None] ** 2)
    C2_chains = h2_corr

    gap0 = extract_periodic_gap(C0_chains, Nt)
    gap2 = extract_periodic_gap(C2_chains, Nt)
    m2_over_m0_dir01 = (gap2["m_dir_01"] / gap0["m_dir_01"]) if (gap2["m_dir_01"] and gap0["m_dir_01"]) else None
    m2_over_m0_eff = (gap2["m_eff"] / gap0["m_eff"]) if (gap2["m_eff"] and gap0["m_eff"]) else None

    # var_q already averages across all 5 quadrupole components; factor 3 normalizes SO(3) trace vs spin-2 channel
    R2_snaps = np.asarray(R2_snap_list)
    Q_snaps = np.asarray(Q_snap_list)
    var_r = np.mean(np.var(R2_snaps, axis=0, ddof=1), axis=1)
    var_q = np.mean(np.var(Q_snaps, axis=0, ddof=1), axis=(1, 2))
    m20_susc_ch = np.sqrt(np.maximum(var_r, 1e-18) / np.maximum(3.0 * var_q, 1e-18))

    band_prof = (band_prof_acc / float(n_snap)).tolist()
    wb_arr = np.asarray(wb_list)
    wb_ch = np.mean(wb_arr, axis=0)
    eigs_h = np.asarray(eigs_h_list)
    eig_stats = [
        {"mean": float(np.mean(eigs_h[:, :, k])), "se": float(np.std(np.mean(eigs_h[:, :, k], axis=0), ddof=1) / math.sqrt(B))}
        for k in range(D - 1)
    ]

    def _cplx_stats(lst):
        arr = np.asarray(lst)
        ch_re = np.mean(arr.real, axis=0)
        ch_im = np.mean(arr.imag, axis=0)
        return {
            "re_mean": float(np.mean(ch_re)),
            "re_se": float(np.std(ch_re, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
            "im_mean": float(np.mean(ch_im)),
            "im_se": float(np.std(ch_im, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
        }

    res: Dict[str, Any] = {
        "tag": cfg.get("tag", f"wl_D{D}_N{N}_Nt{Nt}_kh{kappa_hop:.2f}_eps{eps:.2f}"),
        "config": cfg,
        "device": str(device),
        "device_name": torch.cuda.get_device_name(0) if device.type == "cuda" else "cpu",
        "elapsed_sec": elapsed,
        "diverged": False,
        "holomorphic_moments": {
            "t0": _cplx_stats(t0_list),
            "ts": _cplx_stats(ts_list),
            "t2": _cplx_stats(t2_list),
        },
        "spatial_inertia_herm": {
            "eigenvalues": eig_stats,
            "anisotropy_l1_over_l3": eig_stats[0]["mean"] / max(eig_stats[2]["mean"], 1e-15),
        },
        "causality_locality": {
            "band_profile_by_offset": band_prof,
            "band_decay_last_over_diag": float(band_prof[-1] / max(band_prof[0], 1e-18)),
            "w_band_over_N_mean": float(np.mean(wb_ch)),
            "w_band_over_N_se": float(np.std(wb_ch, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
        },
        "worldline_correlators": {
            "J0_so3": gap0,
            "J2_so3": gap2,
            "m2_over_m0_dir01": m2_over_m0_dir01,
            "m2_over_m0_eff": m2_over_m0_eff,
            "chi2_over_chi0_norm": float(3.0 * np.mean(var_q) / max(float(np.mean(var_r)), 1e-18)),
            "m2_over_m0_susceptibility": float(np.mean(m20_susc_ch)),
            "m2_over_m0_susceptibility_se": float(np.std(m20_susc_ch, ddof=1) / math.sqrt(B)) if B > 1 else 0.0,
        },
    }
    res.update(audit)
    return res


def run_worldline_rw_hmc_core(cfg: Dict[str, Any], device_str: str = "cuda") -> Dict[str, Any]:
    """Exact sign-reweighted HMC for (0+1)D worldline chain at N=3,4, Nt=8."""
    import numpy as np
    import torch

    t0 = time.time()
    torch.set_default_dtype(torch.float64)
    device = torch.device(device_str if (device_str == "cuda" and torch.cuda.is_available()) else "cpu")
    seed = int(cfg.get("seed", 77))
    torch.manual_seed(seed)
    np.random.seed(seed)

    D = int(cfg.get("D", 4))
    N = int(cfg["N"])
    Nt = int(cfg["Nt"])
    eps = float(cfg["eps"])
    kappa0 = float(cfg.get("kappa0", 0.5))
    kappas = float(cfg.get("kappas", 0.5))
    kappa_hop = float(cfg["kappa_hop"])
    g_ym = float(cfg.get("g_ym", 1.0))
    B = int(cfg.get("B", 32))
    n_warmup = int(cfg.get("n_warmup", 350))
    n_meas = int(cfg.get("n_meas", 1400))
    n_steps = int(cfg.get("n_steps", 8))

    eye_N = torch.eye(N, dtype=torch.complex128, device=device)

    def eval_re_grad(Xm):
        Xg = Xm.detach().requires_grad_(True)
        Sr = eval_worldline_action(Xg, N, eps, kappa0, kappas, kappa_hop, g_ym).real
        g = torch.autograd.grad(Sr.sum(), Xg)[0]
        g = 0.5 * (g + g.conj().transpose(-1, -2))
        tr = torch.diagonal(g, dim1=-2, dim2=-1).sum(dim=-1, keepdim=True)[..., None] / float(N)
        g = g - tr * eye_N
        return Sr.detach(), g.detach()

    X = 0.30 * suN_noise_matrices(B, Nt * D, N, device).reshape(B, Nt, D, N, N) / math.sqrt(float(N))
    Sc, gc = eval_re_grad(X)
    dt = 0.04
    t0_l, ts_l, w_l = [], [], []
    acc_meas = 0.0

    for it in range(n_warmup + n_meas):
        P0 = suN_noise_matrices(B, Nt * D, N, device).reshape(B, Nt, D, N, N)
        H0 = Sc + 0.5 * (P0.real ** 2 + P0.imag ** 2).sum(dim=(-1, -2, -3, -4))
        Xq = X.clone()
        Pq = P0 - 0.5 * dt * gc
        for st in range(n_steps):
            Xq = Xq + dt * Pq
            Sq, gq = eval_re_grad(Xq)
            Pq = Pq - (dt if st < n_steps - 1 else 0.5 * dt) * gq
        H1 = Sq + 0.5 * (Pq.real ** 2 + Pq.imag ** 2).sum(dim=(-1, -2, -3, -4))
        acc = torch.log(torch.rand(B, device=device).clamp(min=1e-15)) < -(H1 - H0)
        X = torch.where(acc[:, None, None, None, None], Xq, X)
        Sc = torch.where(acc, Sq, Sc)
        gc = torch.where(acc[:, None, None, None, None], gq, gc)
        ar = float(acc.to(torch.float64).mean().item())
        if it < n_warmup:
            if it < int(0.8 * n_warmup):
                if ar < 0.65:
                    dt = max(0.004, dt * 0.95)
                elif ar > 0.85:
                    dt = min(0.12, dt * 1.03)
        else:
            acc_meas += ar / float(n_meas)
            if (it - n_warmup) % 2 == 0:
                with torch.no_grad():
                    S_tot = eval_worldline_action(X, N, eps, kappa0, kappas, kappa_hop, g_ym)
                    w = torch.exp(-1j * S_tot.imag)
                    t0_v = torch.einsum("btij,btji->b", X[:, :, 0], X[:, :, 0]).real / float(Nt * N)
                    ts_v = torch.einsum("btmij,btmji->b", X[:, :, 1:], X[:, :, 1:]).real / float(Nt * (D - 1) * N)
                    t0_l.append(t0_v.cpu().numpy())
                    ts_l.append(ts_v.cpu().numpy())
                    w_l.append(w.cpu().numpy())

    w_arr = np.asarray(w_l)
    den = np.mean(w_arr, axis=0)
    avg_phase = float(np.abs(np.mean(w_arr)))

    def _rw_stat(arr_l):
        arr = np.asarray(arr_l)
        ch = np.mean(w_arr * arr, axis=0) / den
        return {
            "re_mean": float(np.mean(ch.real)),
            "re_se": float(np.std(ch.real, ddof=1) / math.sqrt(B)),
            "im_mean": float(np.mean(ch.imag)),
            "im_se": float(np.std(ch.imag, ddof=1) / math.sqrt(B)),
        }

    return {
        "tag": cfg.get("tag", f"wl_hmc_N{N}_Nt{Nt}_kh{kappa_hop:.2f}_eps{eps:.2f}"),
        "config": cfg,
        "device": str(device),
        "elapsed_sec": time.time() - t0,
        "acceptance": acc_meas,
        "avg_phase": avg_phase,
        "t0": _rw_stat(t0_l),
        "ts": _rw_stat(ts_l),
    }


# ---------------------------------------------------------------------------
# Mandatory Local Pre-Flight Checks (--local-smoke, 100% CPU Offline)
# ---------------------------------------------------------------------------

def run_local_smoke_tests() -> Dict[str, Any]:
    import numpy as np
    import torch

    print("=== Wave 9 Wall 2 Local CPU Pre-Flight Checks ===")
    prev_dtype = torch.get_default_dtype()
    torch.set_default_dtype(torch.float64)
    try:
        device = torch.device("cpu")
        torch.manual_seed(20261202)
        fd_errs: Dict[str, float] = {}
        gauge_errs: Dict[str, float] = {}
        sym_errs: Dict[str, float] = {}

        for D in (4, 6, 10):
            N = 3
            d_su = N * N - 1
            for contour in ("euc", "nt"):
                ft = make_fermion_tensors(D, N, eps=0.60, ferm_contour=contour, device=device)
                X = 0.35 * (suN_noise_matrices(2, D, N, device) + 0.4j * suN_noise_matrices(2, D, N, device))
                S0, F0, M0, _ = ferm_action_and_drift(X, ft, mf=0.35, cf=(0.5 if D == 10 else 1.0), need_action=True)

                # Compare fast BLAS drift against explicit einsum
                Minv = torch.linalg.inv(M0).reshape(2, ft["k_w"], d_su, ft["k_w"], d_su)
                C_ref = torch.einsum("bpjsi,msp->bmji", Minv, ft["sigs_t"])
                gz_ref = (0.5 if D == 10 else 1.0) * torch.einsum("bmji,ijc->bmc", C_ref, ft["f_t"])
                F_ref = torch.einsum("bmc,cij->bmij", gz_ref, ft["T_t"])
                assert float(torch.max(torch.abs(F0 - F_ref)).item()) < 1e-12

                # Complex central finite-difference check on z = z_R + i z_I
                h = 2e-6 * (1.0 + 0.5j)
                max_fd = 0.0
                cf_val = 0.5 if D == 10 else 1.0
                for mu in (0, 1, D - 1):
                    for c_i in (0, d_su - 1):
                        Xp = X.clone(); Xp[0, mu] += h * ft["T_t"][c_i]
                        Xm = X.clone(); Xm[0, mu] -= h * ft["T_t"][c_i]
                        Mp = build_holomorphic_fermion_matrix(Xp, ft, mf=0.35)
                        Mm = build_holomorphic_fermion_matrix(Xm, ft, mf=0.35)
                        sp_s, lp_s = torch.linalg.slogdet(Mp[0])
                        sm_s, lm_s = torch.linalg.slogdet(Mm[0])
                        dS = -cf_val * ((lp_s - lm_s) + torch.log(sp_s / sm_s))
                        fd_val = dS / (2.0 * h)
                        an_val = torch.einsum("ij,ji->", F0[0, mu], ft["T_t"][c_i])
                        err = float(abs((fd_val - an_val).item()))
                        max_fd = max(max_fd, err)
                assert max_fd < 1e-8, f"FD error D={D} {contour}: {max_fd}"
                fd_errs[f"D{D}_{contour}"] = max_fd

                # Exact SL(N, C) gauge-cooling / conjugation invariance of log det M_reg(X)
                A_sl = 0.25 * (suN_noise_matrices(2, 1, N, device)[:, 0] + 0.3j * suN_noise_matrices(2, 1, N, device)[:, 0])
                g = torch.linalg.matrix_exp(A_sl)
                ginv = torch.linalg.matrix_exp(-A_sl)
                X_g = torch.matmul(torch.matmul(g[:, None], X), ginv[:, None])
                Sg, _, _, _ = ferm_action_and_drift(X_g, ft, mf=0.35, cf=(0.5 if D == 10 else 1.0), need_action=True)
                g_err = float(torch.max(torch.abs(Sg - S0)).item())
                assert g_err < 1e-10, f"SL(N,C) invariance error D={D} {contour}: {g_err}"
                gauge_errs[f"D{D}_{contour}"] = g_err

                if D == 10:
                    skew_err = float(torch.max(torch.abs(M0 + M0.transpose(-1, -2))).item())
                    assert skew_err < 1e-12
                    sym_errs[f"D10_skew_{contour}"] = skew_err

        print("1. Holomorphic FD (< 1e-8) & SL(N,C) gauge invariance (< 1e-10) PASSED:", fd_errs, gauge_errs, sym_errs)

        # Worldline free-chain complex calibration + global gauge cooling invariance
        Xw = 0.3 * (suN_noise_matrices(2, 8 * 4, 3, device) + 0.4j * suN_noise_matrices(2, 8 * 4, 3, device)).reshape(2, 8, 4, 3, 3)
        Sw0 = eval_worldline_action(Xw, 3, 0.6, 0.5, 0.5, 1.0, g_ym=1.0)
        Xw_c = global_gauge_cool_worldline(Xw, n_steps=6)
        wl_gerr = float(torch.max(torch.abs(eval_worldline_action(Xw_c, 3, 0.6, 0.5, 0.5, 1.0, g_ym=1.0) - Sw0)).item())
        assert wl_gerr < 1e-12, f"Worldline global cooling invariance error: {wl_gerr}"

        # Free worldline chain analytic vs CLM smoke check
        ex_wl = exact_free_worldline_chain(4, 3, 8, 0.6, 0.5, 0.5, 1.0)
        clm_wl = run_worldline_clm_core(
            dict(tag="smoke_wl_free", D=4, N=3, Nt=8, eps=0.6, kappa0=0.5, kappas=0.5, kappa_hop=1.0, g_ym=0.0,
                 dtau0=1e-3, n_cool=0, n_therm=1000, n_meas=1600, meas_stride=2, B=16, seed=77),
            device_str="cpu",
        )
        t0_diff = abs(clm_wl["holomorphic_moments"]["t0"]["re_mean"] - ex_wl["t0_re"])
        ts_diff = abs(clm_wl["holomorphic_moments"]["ts"]["re_mean"] - ex_wl["ts_re"])
        assert t0_diff < 0.05 and ts_diff < 0.05, f"Free WL mismatch: t0={t0_diff}, ts={ts_diff}"
        print(f"2. Worldline global cooling err={wl_gerr:.2e}, g=0 complex CLM diff=(t0={t0_diff:.4f}, ts={ts_diff:.4f}) PASSED")

        out = {
            "fd_errs": fd_errs,
            "gauge_errs": gauge_errs,
            "sym_errs": sym_errs,
            "wl_global_cooling_err": wl_gerr,
            "wl_free_smoke_t0_diff": t0_diff,
            "wl_free_smoke_ts_diff": ts_diff,
        }
        print("=== ALL WAVE 9 WALL 2 LOCAL PRE-FLIGHT CHECKS PASSED ===")
        return out
    finally:
        torch.set_default_dtype(prev_dtype)


# ---------------------------------------------------------------------------
# Modal Remote Workers (GPU-Accelerated Parallel Map / Spawn)
# ---------------------------------------------------------------------------

if modal is not None:
    @app.function(image=image, gpu=["H100", "A100"], timeout=900)
    def bench_gpu_steps_remote() -> Dict[str, Any]:
        import torch

        torch.set_default_dtype(torch.float64)
        device = torch.device("cuda")
        out: Dict[str, Any] = {"device_name": torch.cuda.get_device_name(0)}
        for D, N, B_test in [(10, 8, 8), (10, 6, 12), (4, 12, 10), (6, 8, 10)]:
            ft = make_fermion_tensors(D, N, 0.6, "nt", device)
            X = 0.3 * (suN_noise_matrices(B_test, D, N, device) + 0.1j * suN_noise_matrices(B_test, D, N, device))
            for _ in range(3):
                Fb = drift_0d_bosonic(X, N, 0.6)
                _, Ff, _, _ = ferm_action_and_drift(X, ft, 0.5, 0.5 if D == 10 else 1.0)
                _ = gauge_cool_step(X - 4e-4 * (Fb + Ff), n_steps=4)
            torch.cuda.synchronize()
            t_s = time.time()
            n_rep = 20
            for _ in range(n_rep):
                Fb = drift_0d_bosonic(X, N, 0.6)
                _, Ff, _, _ = ferm_action_and_drift(X, ft, 0.5, 0.5 if D == 10 else 1.0)
                _ = gauge_cool_step(X - 4e-4 * (Fb + Ff), n_steps=4)
            torch.cuda.synchronize()
            dt = (time.time() - t_s) / float(n_rep)
            out[f"D{D}_N{N}_B{B_test}_dim{ft['dimM']}"] = {
                "ms_per_step": 1000.0 * dt,
                "est_3000_steps_sec": 3000.0 * dt,
            }
        # Also benchmark worldline D=4 N=12 Nt=16 B=10
        Xw = 0.25 * suN_noise_matrices(10, 16 * 4, 12, device).reshape(10, 16, 4, 12, 12)
        for _ in range(3):
            F = drift_worldline(Xw, 12, 0.6, 0.5, 0.5, 2.5, 1.0)
            _ = global_gauge_cool_worldline(Xw - 5e-4 * F, n_steps=3)
        torch.cuda.synchronize()
        t_s = time.time()
        for _ in range(25):
            F = drift_worldline(Xw, 12, 0.6, 0.5, 0.5, 2.5, 1.0)
            _ = global_gauge_cool_worldline(Xw - 5e-4 * F, n_steps=3)
        torch.cuda.synchronize()
        dt_w = (time.time() - t_s) / 25.0
        out["WL_D4_N12_Nt16_B10"] = {"ms_per_step": 1000.0 * dt_w, "est_3000_steps_sec": 3000.0 * dt_w}
        return out

    @app.function(image=image, gpu=["H100", "A100"], timeout=1800)
    def run_task_chunk_remote(kind: str, cfgs: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        runners = {
            "0d_ferm": run_0d_fermionic_clm_core,
            "0d_hmc": run_0d_fermionic_rw_hmc_core,
            "wl": run_worldline_clm_core,
            "wl_hmc": run_worldline_rw_hmc_core,
        }
        fn = runners[kind]
        return [fn(c, device_str="cuda") for c in cfgs]


    def _run_batch_with_checkpoints(
        kind: str,
        cfgs: List[Dict[str, Any]],
        ckpt_dir: Path,
        chunk_size_fn=None,
        force: bool = False,
    ) -> List[Dict[str, Any]]:
        from concurrent.futures import ThreadPoolExecutor, as_completed

        ckpt_dir.mkdir(parents=True, exist_ok=True)
        results_by_tag: Dict[str, Dict[str, Any]] = {}
        pending: List[Dict[str, Any]] = []
        for c in cfgs:
            tag = c["tag"]
            cp = ckpt_dir / f"{tag}.json"
            if cp.exists() and not force:
                results_by_tag[tag] = json.loads(cp.read_text(encoding="utf-8"))
            else:
                pending.append(c)
        if pending:
            chunks: List[List[Dict[str, Any]]] = []
            cur: List[Dict[str, Any]] = []
            cur_lim = 3
            for c in pending:
                lim = int(chunk_size_fn(c)) if chunk_size_fn else 3
                if cur and (len(cur) >= cur_lim or lim != cur_lim):
                    chunks.append(cur)
                    cur = []
                cur_lim = lim
                cur.append(c)
                if len(cur) >= cur_lim:
                    chunks.append(cur)
                    cur = []
            if cur:
                chunks.append(cur)
            print(f"  Spawning {len(chunks)} Modal H100/A100 chunk workers for {len(pending)} pending tasks ({len(results_by_tag)} cached)...", flush=True)
            handles = [run_task_chunk_remote.spawn(kind, ch) for ch in chunks]
            with ThreadPoolExecutor(max_workers=min(32, len(handles))) as ex:
                fut_map = {ex.submit(h.get): idx for idx, h in enumerate(handles)}
                for fut in as_completed(fut_map):
                    res_list = fut.result()
                    for res in res_list:
                        tag = res["tag"]
                        write_strict_json(ckpt_dir / f"{tag}.json", res)
                        results_by_tag[tag] = res
                        st = res.get("CLM_STATUS", f"ph={res.get('avg_phase', 0.0):.3f}")
                        print(f"    [ckpt saved] {tag} -> {st} ({res.get('elapsed_sec', 0.0):.1f}s)", flush=True)
        return [results_by_tag[c["tag"]] for c in cfgs]


    def _build_calibration_cfgs() -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]]]:
        """D=4 N=2,3,4 fermionic calibration + small-m_f singular-drift negative controls + worldline calibrations."""
        clm_cfgs: List[Dict[str, Any]] = []
        hmc_cfgs: List[Dict[str, Any]] = []
        for N in (2, 3, 4):
            for contour in ("euc", "nt"):
                for eps in (1.0, 0.6, 0.4):
                    for mf in (0.5, 0.2):
                        tag = f"cal_D4_N{N}_{contour}_eps{eps:.2f}_mf{mf:.2f}"
                        clm_cfgs.append(
                            dict(
                                tag=tag, D=4, N=N, eps=eps, m_f=mf, c_f=1.0, ferm_contour=contour,
                                dtau0=5e-4, n_cool=4, n_therm=1200, n_meas=2000, meas_stride=5,
                                B=20 if N == 2 else 16, seed=100 + 10 * N,
                            )
                        )
                        hmc_cfgs.append(
                            dict(
                                tag=f"hmc_{tag}", D=4, N=N, eps=eps, m_f=mf, c_f=1.0, ferm_contour=contour,
                                B=48 if N <= 3 else 32, n_warmup=300, n_meas=1200, n_steps=8, seed=200 + 10 * N,
                            )
                        )
                for mf_neg in (0.02, 0.01):
                    tag_n = f"neg_sing_D4_N{N}_{contour}_eps0.60_mf{mf_neg:.2f}"
                    clm_cfgs.append(
                        dict(
                            tag=tag_n, D=4, N=N, eps=0.60, m_f=mf_neg, c_f=1.0, ferm_contour=contour,
                            dtau0=5e-4, n_cool=4, n_therm=1200, n_meas=1800, meas_stride=5, B=16, seed=300 + N,
                        )
                    )

        wl_clm_cfgs: List[Dict[str, Any]] = []
        wl_hmc_cfgs: List[Dict[str, Any]] = []
        for N in (3, 4):
            for eps_val, lbl in [(math.pi / 2.0, "euc"), (1.0, "eps1.00")]:
                for kh in (0.25, 1.0):
                    tag_w = f"cal_wl_N{N}_Nt8_{lbl}_kh{kh:.2f}"
                    wl_clm_cfgs.append(
                        dict(
                            tag=tag_w, D=4, N=N, Nt=8, eps=eps_val, kappa0=0.5, kappas=0.5,
                            kappa_hop=kh, g_ym=1.0, dtau0=5e-4, n_cool=3, n_therm=1200,
                            n_meas=2000, meas_stride=4, B=16, seed=400 + N,
                        )
                    )
                    wl_hmc_cfgs.append(
                        dict(
                            tag=f"hmc_{tag_w}", D=4, N=N, Nt=8, eps=eps_val, kappa0=0.5, kappas=0.5,
                            kappa_hop=kh, g_ym=1.0, B=48, n_warmup=300, n_meas=1200, n_steps=8, seed=500 + N,
                        )
                    )
            wl_clm_cfgs.append(
                dict(
                    tag=f"cal_wl_free_N{N}_Nt8_eps0.60_kh1.00", D=4, N=N, Nt=8, eps=0.60,
                    kappa0=0.5, kappas=0.5, kappa_hop=1.0, g_ym=0.0, dtau0=8e-4, n_cool=0,
                    n_therm=1200, n_meas=2000, meas_stride=4, B=24, seed=600 + N,
                )
            )
        return clm_cfgs, hmc_cfgs, wl_clm_cfgs, wl_hmc_cfgs


    def _build_prong1_prod_cfgs() -> List[Dict[str, Any]]:
        """D=4, 6, 10 unquenched SUSY vs bosonic sweep across N, eps, m_f (both 'nt' and 'euc' contours)."""
        cfgs: List[Dict[str, Any]] = []

        # 1. D=4 Unquenched SUSY (c_f = 1) vs Bosonic (c_f = 0)
        for N in (4, 6, 8, 12):
            B_sz = 12 if N <= 8 else 8
            n_th = 1100 if N <= 8 else 900
            n_ms = 1800 if N <= 8 else 1400
            for eps in (1.0, 0.6, 0.4, 0.2):
                cfgs.append(
                    dict(
                        tag=f"bos_D4_N{N}_eps{eps:.2f}", D=4, N=N, eps=eps, m_f=0.0, c_f=0.0,
                        ferm_contour="nt", dtau0=6e-4, n_cool=4, n_therm=n_th, n_meas=n_ms,
                        meas_stride=5, B=B_sz, seed=1000 + N,
                    )
                )
                for mf in (1.0, 0.5, 0.2, 0.05):
                    cfgs.append(
                        dict(
                            tag=f"susy_D4_N{N}_nt_eps{eps:.2f}_mf{mf:.2f}",
                            D=4, N=N, eps=eps, m_f=mf, c_f=1.0, ferm_contour="nt",
                            dtau0=5e-4, n_cool=4, n_therm=n_th, n_meas=n_ms,
                            meas_stride=5, B=B_sz, seed=1100 + N,
                        )
                    )
                if eps in (1.0, 0.6, 0.4):
                    for mf in (1.0, 0.5, 0.2):
                        cfgs.append(
                            dict(
                                tag=f"susy_D4_N{N}_euc_eps{eps:.2f}_mf{mf:.2f}",
                                D=4, N=N, eps=eps, m_f=mf, c_f=1.0, ferm_contour="euc",
                                dtau0=5e-4, n_cool=4, n_therm=n_th, n_meas=n_ms,
                                meas_stride=5, B=B_sz, seed=1200 + N,
                            )
                        )

        # 2. D=6 (c_f = 1) and Critical D=10 IKKT (c_f = 0.5)
        for D, cf_val in [(6, 1.0), (10, 0.5)]:
            for N in (4, 6, 8):
                B_sz = 10 if (D == 6 or N <= 6) else 6
                n_th = 950 if (D == 10 and N == 8) else 1100
                n_ms = 1250 if (D == 10 and N == 8) else 1600
                for eps in (1.0, 0.6, 0.4):
                    cfgs.append(
                        dict(
                            tag=f"bos_D{D}_N{N}_eps{eps:.2f}", D=D, N=N, eps=eps, m_f=0.0, c_f=0.0,
                            ferm_contour="nt", dtau0=6e-4, n_cool=4, n_therm=n_th, n_meas=n_ms,
                            meas_stride=5, B=B_sz, seed=2000 + 10 * D + N,
                        )
                    )
                    m_nt = (2.0, 1.0, 0.5, 0.2, 0.05) if D == 10 else (1.0, 0.5, 0.2, 0.05)
                    for mf in m_nt:
                        cfgs.append(
                            dict(
                                tag=f"susy_D{D}_N{N}_nt_eps{eps:.2f}_mf{mf:.2f}",
                                D=D, N=N, eps=eps, m_f=mf, c_f=cf_val, ferm_contour="nt",
                                dtau0=5e-4, n_cool=4, n_therm=n_th, n_meas=n_ms,
                                meas_stride=5, B=B_sz, seed=2200 + 10 * D + N,
                            )
                        )
                    m_euc = (2.0, 1.0, 0.5) if (D == 10 and N == 8) else ((2.0, 1.0, 0.5, 0.2) if D == 10 else (1.0, 0.5, 0.2))
                    for mf in m_euc:
                        cfgs.append(
                            dict(
                                tag=f"susy_D{D}_N{N}_euc_eps{eps:.2f}_mf{mf:.2f}",
                                D=D, N=N, eps=eps, m_f=mf, c_f=cf_val, ferm_contour="euc",
                                dtau0=5e-4, n_cool=4, n_therm=n_th, n_meas=n_ms,
                                meas_stride=5, B=B_sz, seed=2300 + 10 * D + N,
                            )
                        )
        return cfgs


    def _build_prong2_prod_cfgs() -> List[Dict[str, Any]]:
        """D=4 Worldline Hopping sweep: N in {4, 6, 8, 12}, Nt in {8, 16}, kappa_hop in {0, 0.25, 1, 2.5, 5}, eps in {1.0, 0.6, 0.4}."""
        cfgs: List[Dict[str, Any]] = []
        for N in (4, 6, 8, 12):
            for Nt in (8, 16):
                B_sz = 12 if N <= 8 else 8
                n_th = 1000 if N <= 8 else 900
                n_ms = 1800 if N <= 8 else 1400
                for eps in (1.0, 0.6, 0.4):
                    for kh in (0.0, 0.25, 1.0, 2.5, 5.0):
                        dt0 = 4e-4 if kh >= 2.5 else 6e-4
                        cfgs.append(
                            dict(
                                tag=f"wl_D4_N{N}_Nt{Nt}_kh{kh:.2f}_eps{eps:.2f}",
                                D=4, N=N, Nt=Nt, eps=eps, kappa0=0.5, kappas=0.5,
                                kappa_hop=kh, g_ym=1.0, dtau0=dt0, n_cool=3,
                                n_therm=n_th, n_meas=n_ms, meas_stride=4, B=B_sz,
                                seed=3000 + 100 * Nt + N,
                            )
                        )
        return cfgs


    @app.local_entrypoint()
    def main(mode: str = "all", force: bool = False):
        SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
        REPO_DIR.mkdir(parents=True, exist_ok=True)
        ckpt_dir = SCRATCH_DIR / "checkpoints"
        t_start = time.time()

        if mode == "bench":
            b_res = bench_gpu_steps_remote.remote()
            write_strict_json(SCRATCH_DIR / "bench_gpu_timing.json", b_res)
            write_strict_json(REPO_DIR / "bench_gpu_timing.json", b_res)
            print("GPU Step Benchmark:", json.dumps(b_res, indent=2))
            return

        if mode in ("calibrate", "all"):
            print("[Modal] Running Calibration Batch (Prong 1 D=4 N=2,3,4 + Sing-Drift Neg Ctrl + Prong 2 WL)...", flush=True)
            clm_c, hmc_c, wl_clm_c, wl_hmc_c = _build_calibration_cfgs()
            res_p1_clm = _run_batch_with_checkpoints("0d_ferm", clm_c, ckpt_dir / "cal", chunk_size_fn=lambda c: 3, force=force)
            res_p1_hmc = _run_batch_with_checkpoints("0d_hmc", hmc_c, ckpt_dir / "cal", chunk_size_fn=lambda c: 3, force=force)
            res_wl_clm = _run_batch_with_checkpoints("wl", wl_clm_c, ckpt_dir / "cal", chunk_size_fn=lambda c: 3, force=force)
            res_wl_hmc = _run_batch_with_checkpoints("wl_hmc", wl_hmc_c, ckpt_dir / "cal", chunk_size_fn=lambda c: 3, force=force)

            free_refs = {}
            for N in (3, 4):
                free_refs[f"N{N}"] = exact_free_worldline_chain(4, N, 8, 0.60, 0.5, 0.5, 1.0)

            cal_payload = {
                "metadata": {
                    "script": "wave9_wall2_clm_sweep.py",
                    "mode": "calibrate",
                    "elapsed_sec": time.time() - t_start,
                },
                "prong1_fermion_clm_calibrations": res_p1_clm,
                "prong1_fermion_rw_hmc": res_p1_hmc,
                "prong2_worldline_clm_calibrations": res_wl_clm,
                "prong2_worldline_rw_hmc": res_wl_hmc,
                "prong2_free_analytic_refs": free_refs,
            }
            write_strict_json(REPO_DIR / "wave9_wall2_calibration_results.json", cal_payload)
            write_strict_json(SCRATCH_DIR / "wave9_wall2_calibration_results.json", cal_payload)
            print(f"[Modal] Calibration complete in {time.time() - t_start:.1f}s", flush=True)

        if mode in ("prod_prong1", "all"):
            t_p1 = time.time()
            p1_cfgs = _build_prong1_prod_cfgs()
            print(f"[Modal] Running Prong 1 Fermionic Sweep ({len(p1_cfgs)} ensembles)...", flush=True)
            def _p1_chunk_sz(c):
                if c.get("c_f", 0.0) == 0.0:
                    return 3
                if c["D"] in (6, 10) or c["N"] == 12:
                    return 1
                return 2
            p1_res = _run_batch_with_checkpoints("0d_ferm", p1_cfgs, ckpt_dir / "prong1", chunk_size_fn=_p1_chunk_sz, force=force)
            n_trusted = sum(1 for r in p1_res if r.get("CLM_TRUSTED", False))
            p1_payload = {
                "metadata": {
                    "script": "wave9_wall2_clm_sweep.py",
                    "mode": "prod_prong1",
                    "n_ensembles": len(p1_res),
                    "n_trusted": n_trusted,
                    "elapsed_sec": time.time() - t_p1,
                },
                "runs": p1_res,
            }
            write_strict_json(REPO_DIR / "prong1_fermionic_clm_results.json", p1_payload)
            write_strict_json(SCRATCH_DIR / "prong1_fermionic_clm_results.json", p1_payload)
            print(f"[Modal] Prong 1 complete: {n_trusted}/{len(p1_res)} CLM_TRUSTED in {time.time() - t_p1:.1f}s", flush=True)

        if mode in ("prod_prong2", "all"):
            t_p2 = time.time()
            p2_cfgs = _build_prong2_prod_cfgs()
            print(f"[Modal] Running Prong 2 Worldline Hopping Sweep ({len(p2_cfgs)} ensembles)...", flush=True)
            def _p2_chunk_sz(c):
                return 2 if c["N"] == 12 else 3
            p2_res = _run_batch_with_checkpoints("wl", p2_cfgs, ckpt_dir / "prong2", chunk_size_fn=_p2_chunk_sz, force=force)
            n_trusted = sum(1 for r in p2_res if r.get("CLM_TRUSTED", False))
            p2_payload = {
                "metadata": {
                    "script": "wave9_wall2_clm_sweep.py",
                    "mode": "prod_prong2",
                    "n_ensembles": len(p2_res),
                    "n_trusted": n_trusted,
                    "elapsed_sec": time.time() - t_p2,
                },
                "runs": p2_res,
            }
            write_strict_json(REPO_DIR / "prong2_worldline_clm_results.json", p2_payload)
            write_strict_json(SCRATCH_DIR / "prong2_worldline_clm_results.json", p2_payload)
            print(f"[Modal] Prong 2 complete: {n_trusted}/{len(p2_res)} CLM_TRUSTED in {time.time() - t_p2:.1f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--local-smoke", action="store_true")
    args = parser.parse_args()
    if args.local_smoke:
        run_local_smoke_tests()
    else:
        print("Use --local-smoke locally or `modal run wave9_wall2_clm_sweep.py --mode bench|calibrate|prod_prong1|prod_prong2|all`.")
