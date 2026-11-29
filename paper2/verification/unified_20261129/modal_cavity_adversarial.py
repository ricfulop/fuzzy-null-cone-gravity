#!/usr/bin/env python3
"""B1-GPU: Multi-Mode Brown-York Cavity Compactness Falsification on Modal GPU.

Builds a batched FP64 PyTorch 3D Lichnerowicz + Brown-York solver on the unit ball
B_{R_*} (R_* = 1, 16 pi G = 1, H_BY_max = 16 pi) with exact Dirichlet-TT modes:
  - 10 j=2 modes (5 electric + 5 magnetic, matching cavity_ray_check.py on modes 0 & 5)
  - 14 j=3 modes (7 electric + 7 magnetic, exact SymPy-verified STF rank-3 formulas)
  - Full 3D L2-orthonormal Jacobi-solid-harmonic ball basis (zero symmetry assumption)
  - Exact Loewner divided-difference Frechet derivatives of exp(+-Q)
  - Exact Hellmann-Feynman / envelope-theorem gradients via smooth 6x6 matrix_exp
  - Exact 3D Dirichlet York projection + nonlinear Newton Lichnerowicz solver for mixed (q, p)

Usage:
  Local CPU smoke test:
    python3 -B modal_cavity_adversarial.py --mode smoke
  Modal GPU full adversarial campaign (timeout=900):
    modal run modal_cavity_adversarial.py --mode gpu
"""
from __future__ import annotations

import argparse
import json
import math
import os
import platform
import sys
import time
from pathlib import Path
from typing import Any

try:
    import numpy as np
    import torch
    from numpy.polynomial.legendre import leggauss
    from scipy.optimize import brentq
    from scipy.special import eval_jacobi
    torch.set_default_dtype(torch.float64)
except ImportError:
    # Modal CLI host venv only needs modal + stdlib to launch remote GPU containers.
    np = None  # type: ignore
    torch = None  # type: ignore
    leggauss = None  # type: ignore
    brentq = None  # type: ignore
    eval_jacobi = None  # type: ignore

H_BY_MAX = 16.0 * math.pi  # R_* = 1, 16 pi G = 1
FLAT_MU1_EXACT = math.pi ** 2

# Reference values from cavity_ray_check.py (fine: nr=16, nl=10, qr=48, qx=48)
# Note: ultra-fine (24,14,64,64) confirms E- converged lam_BY = -1.9332634936, lam_crit = -5.5166934299
CAVITY_RAY_REFS = {
    "E+": {"mode_idx": 0, "sign": +1.0, "lam_BY": +1.1506508711358214, "lam_crit": +1.6564519862839502,
           "mu1_at_BY": 6.7652635600479005},
    "E-": {"mode_idx": 0, "sign": -1.0, "lam_BY": -1.9320437303035929, "lam_crit": -5.518040252329194,
           "mu1_at_BY": 8.357393686885182, "lam_BY_ultrafine": -1.9332634936, "lam_crit_ultrafine": -5.5166934299},
    "B+": {"mode_idx": 5, "sign": +1.0, "lam_BY": +1.2146686399411404, "lam_crit": +2.1662571674928546,
           "mu1_at_BY": 7.984668453301223},
    "B-": {"mode_idx": 5, "sign": -1.0, "lam_BY": -1.2146686399409400, "lam_crit": -2.1662571674922350,
           "mu1_at_BY": 7.984668453300008},
}


# =============================================================================
# 1. Exact Full-3D Spectral Ball Basis (Zero Pole Singularities)
# =============================================================================
def solid_harmonics_real(pts: np.ndarray, Lmax: int) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Exact orthonormal real solid harmonics r^l Y_{lm}^{real}(rhat) via Cartesian recurrence."""
    x, y, z = pts[..., 0], pts[..., 1], pts[..., 2]
    r2 = x * x + y * y + z * z
    C: dict[tuple[int, int], np.ndarray] = {(0, 0): np.full_like(x, 1.0 / math.sqrt(4.0 * math.pi))}
    S: dict[tuple[int, int], np.ndarray] = {}
    for m in range(1, Lmax + 1):
        fac = math.sqrt((2.0 * m + 1.0) / (2.0 * m)) * (math.sqrt(2.0) if m == 1 else 1.0)
        if m == 1:
            C[(1, 1)] = -fac * x * C[(0, 0)]
            S[(1, 1)] = -fac * y * C[(0, 0)]
        else:
            C[(m, m)] = -fac * (x * C[(m - 1, m - 1)] - y * S[(m - 1, m - 1)])
            S[(m, m)] = -fac * (y * C[(m - 1, m - 1)] + x * S[(m - 1, m - 1)])
    for m in range(0, Lmax):
        fac1 = math.sqrt(2.0 * m + 3.0)
        C[(m + 1, m)] = fac1 * z * C[(m, m)]
        if m > 0:
            S[(m + 1, m)] = fac1 * z * S[(m, m)]
        for l in range(m + 2, Lmax + 1):
            a = math.sqrt((4.0 * l * l - 1.0) / (l * l - m * m))
            b = math.sqrt(((2.0 * l + 1.0) * ((l - 1) ** 2 - m * m)) / ((2.0 * l - 3.0) * (l * l - m * m)))
            C[(l, m)] = a * z * C[(l - 1, m)] - b * r2 * C[(l - 2, m)]
            if m > 0:
                S[(l, m)] = a * z * S[(l - 1, m)] - b * r2 * S[(l - 2, m)]
    out, meta = [], []
    for l in range(Lmax + 1):
        out.append(C[(l, 0)])
        meta.append((l, 0))
        for m in range(1, l + 1):
            out.append(C[(l, m)])
            meta.append((l, m))
            out.append(S[(l, m)])
            meta.append((l, -m))
    return np.stack(out, axis=0), meta


def build_3d_ball_basis(D_max: int, Qr: int, Qth: int, Qph: int, L_cap: int | None = None) -> dict[str, Any]:
    """L2-orthonormal 3D ball basis: (1-r^2) P_n^{(2, l+1/2)}(2r^2-1) H_{lm}(x) for 2n+l <= D_max."""
    Lmax = D_max if L_cap is None else min(D_max, L_cap)
    if Qph < 2 * Lmax + 2:
        raise ValueError(f"Azimuthal aliasing: require Qph >= {2 * Lmax + 2}, got {Qph}")
    tr, wr0 = leggauss(Qr)
    r = 0.5 * (tr + 1.0)
    wr = 0.5 * wr0
    mu, wmu = leggauss(Qth)
    phi_a = np.linspace(0.0, 2.0 * math.pi, Qph, endpoint=False)
    wph = 2.0 * math.pi / Qph
    st = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))

    R = r[:, None, None]
    MU = mu[None, :, None]
    ST = st[None, :, None]
    X = (R * ST * np.cos(phi_a)[None, None, :]).ravel()
    Y = (R * ST * np.sin(phi_a)[None, None, :]).ravel()
    Z = np.broadcast_to(R * MU, (Qr, Qth, Qph)).ravel()
    pts = np.stack([X, Y, Z], axis=-1)
    W = ((r * r * wr)[:, None, None] * wmu[None, :, None] * np.full((1, 1, Qph), wph)).ravel()
    r2 = X * X + Y * Y + Z * Z
    xi = 2.0 * r2 - 1.0

    H, meta_H = solid_harmonics_real(pts, Lmax)
    dH = np.zeros((3, len(meta_H), pts.shape[0]), dtype=np.float64)
    h_cs = 1e-30
    for k in range(3):
        pc = pts.astype(np.complex128)
        pc[:, k] += 1j * h_cs
        dH[k] = np.imag(solid_harmonics_real(pc, Lmax)[0]) / h_cs

    tr1, wr1 = leggauss(max(Qr + 16, D_max + 24))
    r1 = 0.5 * (tr1 + 1.0)
    wr1 = 0.5 * wr1
    xi1 = 2.0 * r1 * r1 - 1.0

    phi_list, dx_l, dy_l, dz_l, bdy_list = [], [], [], [], []
    for h_idx, (l, m) in enumerate(meta_H):
        n_max = (D_max - l) // 2
        beta = l + 0.5
        Hl, dHx, dHy, dHz = H[h_idx], dH[0, h_idx], dH[1, h_idx], dH[2, h_idx]
        for n in range(n_max + 1):
            Pn1 = eval_jacobi(n, 2.0, beta, xi1)
            nrm = math.sqrt(float(np.sum((((1.0 - r1 * r1) * (r1 ** l) * Pn1) ** 2) * (r1 * r1) * wr1)))
            Pn = eval_jacobi(n, 2.0, beta, xi)
            dPn = 0.5 * (n + beta + 3.0) * eval_jacobi(n - 1, 3.0, beta + 1.0, xi) if n > 0 else np.zeros_like(xi)
            f = (1.0 - r2) * Pn / nrm
            df = (-Pn + 2.0 * (1.0 - r2) * dPn) / nrm
            phi_list.append(f * Hl)
            dx_l.append(2.0 * df * X * Hl + f * dHx)
            dy_l.append(2.0 * df * Y * Hl + f * dHy)
            dz_l.append(2.0 * df * Z * Hl + f * dHz)
            bdy_list.append(8.0 * math.sqrt(4.0 * math.pi) * (n + 1) * (n + 2) / nrm if (l == 0 and m == 0) else 0.0)

    Phi = np.stack(phi_list, axis=0)
    dPhi = np.stack([np.stack(dx_l, axis=0), np.stack(dy_l, axis=0), np.stack(dz_l, axis=0)], axis=0)
    bdy_vec = np.array(bdy_list, dtype=np.float64)
    M = (Phi * W[None, :]) @ Phi.T
    orth_err = float(np.max(np.abs(M - np.eye(Phi.shape[0]))))
    if orth_err > 1e-11:
        raise RuntimeError(f"Basis mass-matrix orthonormality failed: max|M-I|={orth_err:.3e}")
    return {
        "pts": pts, "W": W, "Phi": Phi, "dPhi": dPhi, "bdy_vec": bdy_vec,
        "orth_err": orth_err, "Nb": int(Phi.shape[0]), "Nq": int(pts.shape[0]),
        "D_max": D_max, "L_cap": Lmax, "quad": [Qr, Qth, Qph],
    }


# =============================================================================
# 2. Exact 24-Mode Dirichlet-TT Basis on B_1 (10 j=2 + 14 j=3)
# =============================================================================
def _stf_rank2_basis() -> list[tuple[str, np.ndarray]]:
    """5 pairwise-orthogonal real symmetric trace-free 3x3 tensors (mode 0 matches cavity_ray_check.py)."""
    mats = [
        ("E2_m0", np.diag([-0.5, -0.5, 1.0])),
        ("E2_m2c", np.diag([1.0, -1.0, 0.0])),
        ("E2_m2s", np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])),
        ("E2_m1c", np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])),
        ("E2_m1s", np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])),
    ]
    return mats


def _stf_rank3_basis() -> list[tuple[str, np.ndarray]]:
    """7 pairwise-orthogonal real totally symmetric trace-free rank-3 tensors S_{ijk} = d_i d_j d_k H_{3,m}."""
    def _make_from_sym_terms(terms: list[tuple[tuple[int, int, int], float]]) -> np.ndarray:
        S = np.zeros((3, 3, 3), dtype=np.float64)
        for (i, j, k), val in terms:
            # Place into all distinct permutations? No, specify coefficient of symmetric tensor directly:
            for p in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
                S[p] += val
        return S

    # Exact derivatives of the 7 orthogonal real degree-3 solid harmonics:
    # m=0:  z^3 - 3/2 z (x^2+y^2) -> S_zzz=6, S_zxx=S_zyy=-3 (scale by 1/6 -> 1, -1/2)
    # m=1c: x (4 z^2 - x^2 - y^2) -> S_xxx=-6, S_xyy=-2, S_xzz=8 -> scale 1/2: -3, -1, 4
    # m=1s: y (4 z^2 - x^2 - y^2) -> S_yyy=-6, S_yxx=-2, S_yzz=8 -> scale 1/2: -3, -1, 4
    # m=2c: z (x^2 - y^2)         -> S_zxx=2, S_zyy=-2 -> scale 1/2: 1, -1
    # m=2s: x y z                 -> S_xyz=1
    # m=3c: x (x^2 - 3 y^2)       -> S_xxx=6, S_xyy=-6 -> scale 1/6: 1, -1
    # m=3s: y (3 x^2 - y^2)       -> S_yxx=6, S_yyy=-6 -> scale 1/6: 1, -1
    specs = [
        ("m0",  [((2, 2, 2), 1.0), ((2, 0, 0), -0.5), ((2, 1, 1), -0.5)]),
        ("m1c", [((0, 0, 0), -3.0), ((0, 1, 1), -1.0), ((0, 2, 2), 4.0)]),
        ("m1s", [((1, 1, 1), -3.0), ((1, 0, 0), -1.0), ((1, 2, 2), 4.0)]),
        ("m2c", [((2, 0, 0), 1.0), ((2, 1, 1), -1.0)]),
        ("m2s", [((0, 1, 2), 1.0)]),
        ("m3c", [((0, 0, 0), 1.0), ((0, 1, 1), -1.0)]),
        ("m3s", [((1, 0, 0), 1.0), ((1, 1, 1), -1.0)]),
    ]
    out = []
    for name, terms in specs:
        S = _make_from_sym_terms(terms)
        # Verify exact symmetry and tracelessness:
        assert np.max(np.abs(S - np.transpose(S, (1, 0, 2)))) < 1e-15
        assert np.max(np.abs(S - np.transpose(S, (0, 2, 1)))) < 1e-15
        assert np.max(np.abs(np.einsum("iik->k", S))) < 1e-15
        out.append((name, S))
    # Verify exact pairwise orthogonality of all 7 tensors:
    G = np.array([[float(np.sum(a * b)) for _, b in out] for _, a in out])
    off = G - np.diag(np.diag(G))
    assert float(np.max(np.abs(off))) < 1e-14
    return out


def eval_j2_mode(pts: np.ndarray, kind: str, E_mat: np.ndarray) -> np.ndarray:
    """Exact polynomial j=2 Dirichlet-TT mode on B_1 from F(t) = (1 - t)^6."""
    x, y, z = pts[..., 0], pts[..., 1], pts[..., 2]
    t = x * x + y * y + z * z
    u = 1.0 - t
    f2, f3, f4, f5 = 30.0 * u ** 4, -120.0 * u ** 3, 360.0 * u ** 2, -720.0 * u
    Ex = np.einsum("ij,...j->...i", E_mat, pts)
    xEx = np.einsum("...i,...i->...", pts, Ex)
    if kind == "electric":
        A = 24.0 * f2 + 64.0 * t * f3 + 16.0 * t * t * f4
        B = -48.0 * f3 - 16.0 * t * f4
        C = 8.0 * f4
        D = 32.0 * f3 + 8.0 * t * f4
        return (
            A[..., None, None] * E_mat
            + B[..., None, None] * (pts[..., :, None] * Ex[..., None, :] + pts[..., None, :] * Ex[..., :, None])
            + C[..., None, None] * pts[..., :, None] * pts[..., None, :] * xEx[..., None, None]
            + D[..., None, None] * np.eye(3) * xEx[..., None, None]
        )
    p1 = 112.0 * f3 + 104.0 * t * f4 + 16.0 * t * t * f5
    p2 = -72.0 * f4 - 16.0 * t * f5
    v = np.cross(pts, Ex)
    M_half = np.stack([np.cross(pts, np.broadcast_to(E_mat[:, j], pts.shape)) for j in range(3)], axis=-1)
    M = M_half + np.swapaxes(M_half, -1, -2)
    return p1[..., None, None] * M + p2[..., None, None] * (pts[..., :, None] * v[..., None, :] + pts[..., None, :] * v[..., :, None])


def eval_j3_mode(pts: np.ndarray, kind: str, S_ten: np.ndarray) -> np.ndarray:
    """Exact SymPy-verified polynomial j=3 Dirichlet-TT mode on B_1 from F(t) = (1 - t)^7."""
    x, y, z = pts[..., 0], pts[..., 1], pts[..., 2]
    t = x * x + y * y + z * z
    u = 1.0 - t
    # Derivatives of (1 - t)^7:
    # f2 = 42 u^5, f3 = -210 u^4, f4 = 840 u^3, f5 = -2520 u^2
    f2, f3, f4, f5 = 42.0 * u ** 5, -210.0 * u ** 4, 840.0 * u ** 3, -2520.0 * u ** 2
    Sx = np.einsum("ijk,...k->...ij", S_ten, pts)
    Sxx = np.einsum("...ij,...j->...i", Sx, pts)
    Sxxx = np.einsum("...i,...i->...", Sxx, pts)
    if kind == "electric":
        A = 40.0 * f2 + 80.0 * t * f3 + 16.0 * t * t * f4
        B = -60.0 * f3 - 16.0 * t * f4
        C = 8.0 * f4
        D = 40.0 * f3 + 8.0 * t * f4
        return (
            A[..., None, None] * Sx
            + B[..., None, None] * (pts[..., :, None] * Sxx[..., None, :] + pts[..., None, :] * Sxx[..., :, None])
            + C[..., None, None] * pts[..., :, None] * pts[..., None, :] * Sxxx[..., None, None]
            + D[..., None, None] * np.eye(3) * Sxxx[..., None, None]
        )
    p1 = 180.0 * f3 + 128.0 * t * f4 + 16.0 * t * t * f5
    p2 = -88.0 * f4 - 16.0 * t * f5
    v3 = np.cross(pts, Sxx)
    M_half = np.stack([np.cross(pts, Sx[..., :, j]) for j in range(3)], axis=-1)
    M3 = M_half + np.swapaxes(M_half, -1, -2)
    return p1[..., None, None] * M3 + p2[..., None, None] * (pts[..., :, None] * v3[..., None, :] + pts[..., None, :] * v3[..., :, None])


def build_dirichlet_tt_modes(pts: np.ndarray, W: np.ndarray, include_j3: bool = True) -> dict[str, Any]:
    """Build exact L2(B_1)-orthonormal 10 (j=2) or 24 (j=2+3) Dirichlet-TT modes + exact gradients."""
    stf2 = _stf_rank2_basis()
    stf3 = _stf_rank3_basis() if include_j3 else []

    specs: list[tuple[str, int, str, np.ndarray]] = []
    for name, E_mat in stf2:
        specs.append((name, 2, "electric", E_mat))
    for name, E_mat in stf2:
        specs.append((name.replace("E2", "B2"), 2, "magnetic", E_mat))
    if include_j3:
        for name, S_ten in stf3:
            specs.append((f"E3_{name}", 3, "electric", S_ten))
        for name, S_ten in stf3:
            specs.append((f"B3_{name}", 3, "magnetic", S_ten))

    def _eval_spec(p: np.ndarray, j_ord: int, kind: str, tensor: np.ndarray) -> np.ndarray:
        return eval_j2_mode(p, kind, tensor) if j_ord == 2 else eval_j3_mode(p, kind, tensor)

    E_list, dE_list, scales, names = [], [], [], []
    for name, j_ord, kind, tensor in specs:
        T = _eval_spec(pts, j_ord, kind, tensor)
        l2 = float(np.sum(np.einsum("...ij,...ij->...", T, T) * W))
        sc = 1.0 / math.sqrt(l2)
        E_list.append(sc * T)
        dT = np.zeros(pts.shape[:-1] + (3, 3, 3), dtype=np.float64)
        for k in range(3):
            pc = pts.astype(np.complex128)
            pc[:, k] += 1j * 1e-30
            dT[..., k, :, :] = np.imag(sc * _eval_spec(pc, j_ord, kind, tensor)) / 1e-30
        dE_list.append(dT)
        scales.append(sc)
        names.append(name)

    E_arr = np.stack(E_list, axis=0)   # (M, Nq, 3, 3)
    dE_arr = np.stack(dE_list, axis=0) # (M, Nq, 3, 3, 3)

    # Verify exact L2(B_1) orthonormality, trace=0, div=0, and boundary=0!
    G = np.einsum("mqij,nqij,q->mn", E_arr, E_arr, W)
    gram_err = float(np.max(np.abs(G - np.eye(len(specs)))))
    max_tr = float(np.max(np.abs(np.einsum("mqii->mq", E_arr))))
    max_div = float(np.max(np.abs(np.einsum("mqkjk->mqj", dE_arr))))

    # Check exact boundary vanishing on 64 points of S^2:
    rng_bdy = np.random.default_rng(12345)
    bpts = rng_bdy.normal(size=(64, 3))
    bpts /= np.linalg.norm(bpts, axis=-1, keepdims=True)
    max_bdy = max(
        float(np.max(np.abs(sc * _eval_spec(bpts, j_ord, kind, tensor))))
        for (_, j_ord, kind, tensor), sc in zip(specs, scales)
    )
    if gram_err > 1e-11 or max_tr > 1e-13 or max_div > 1e-12 or max_bdy > 1e-13:
        raise RuntimeError(
            f"Mode verification failed: gram={gram_err:.2e}, tr={max_tr:.2e}, div={max_div:.2e}, bdy={max_bdy:.2e}"
        )
    return {
        "E": E_arr, "dE": dE_arr, "names": names, "scales": scales, "n_modes": len(specs),
        "checks": {"gram_orth_err": gram_err, "max_tr": max_tr, "max_div": max_div, "max_bdy": max_bdy},
    }


# =============================================================================
# 3. Batched PyTorch 3D Lichnerowicz + Brown-York Solver (CPU or CUDA GPU)
# =============================================================================
def _sinhc_torch(x: torch.Tensor) -> torch.Tensor:
    small = x.abs() < 1e-3
    xs = torch.where(small, torch.ones_like(x), x)
    x2 = x * x
    taylor = 1.0 + x2 * (1.0 / 6.0 + x2 * (1.0 / 120.0 + x2 / 5040.0))
    return torch.where(small, taylor, torch.sinh(xs) / xs)


class CavityLichnerowiczSolver:
    """Batched FP64 PyTorch 3D Lichnerowicz, Brown-York, and York-Gram solver on B_1."""

    def __init__(self, basis: dict[str, Any], modes: dict[str, Any], device: str | torch.device = "cpu"):
        self.device = torch.device(device)
        self.basis_meta = {k: basis[k] for k in ("Nb", "Nq", "D_max", "L_cap", "quad", "orth_err")}
        self.mode_names = modes["names"]
        self.mode_checks = modes["checks"]
        self.M = int(modes["n_modes"])
        self.Nb = int(basis["Nb"])
        self.Nq = int(basis["Nq"])

        self.W = torch.tensor(basis["W"], dtype=torch.float64, device=self.device)
        self.Phi = torch.tensor(basis["Phi"], dtype=torch.float64, device=self.device)
        self.dPhi = torch.tensor(basis["dPhi"], dtype=torch.float64, device=self.device)
        # Stacked [Phi, dPhi_x, dPhi_y, dPhi_z] of shape (4, Nb, Nq) for 4-GEMM assembly (2.5x faster than 10 GEMMs!)
        self.Psi4 = torch.cat([self.Phi.unsqueeze(0), self.dPhi], dim=0).contiguous()
        self.Psi4_T = self.Psi4.transpose(-1, -2).contiguous()  # (4, Nq, Nb)
        self.bdy_vec = torch.tensor(basis["bdy_vec"], dtype=torch.float64, device=self.device)
        self.E = torch.tensor(modes["E"], dtype=torch.float64, device=self.device)
        self.dE = torch.tensor(modes["dE"], dtype=torch.float64, device=self.device)

    def _pad_q(self, q_batch: torch.Tensor) -> torch.Tensor:
        if q_batch.ndim == 1:
            q_batch = q_batch.unsqueeze(0)
        q_batch = q_batch.to(device=self.device, dtype=torch.float64)
        if q_batch.shape[1] < self.M:
            pad = torch.zeros((q_batch.shape[0], self.M - q_batch.shape[1]), dtype=torch.float64, device=self.device)
            return torch.cat([q_batch, pad], dim=1)
        return q_batch

    def _frechet_exp_3x3_pair(self, Q: torch.Tensor, dQ: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Exact adaptive scaling-and-squaring 3x3 matrix exp + Frechet derivative for both +Q and -Q.

        Pure batched 3x3 matmuls: zero cuSOLVER eigh overhead on GPU, 100% smooth for autograd even at Q=0
        or degenerate eigenvalues, and accurate to < 1e-14 up to arbitrarily large ||Q||.
        """
        C_b = Q.shape[0]
        # Stack +Q and -Q along batch dim so we do ONE batched loop for both exp(+Q) and exp(-Q)!
        A_both = torch.cat([Q, -Q], dim=0)        # (2C, Nq, 3, 3)
        dA_both = torch.cat([dQ, -dQ], dim=0)     # (2C, Nq, 3, 3, 3)
        with torch.no_grad():
            max_abs = float(Q.abs().amax().item()) * 3.0
        s = max(4, int(math.ceil(math.log2(max(1.0, max_abs / 0.15)))))
        inv = 2.0 ** (-s)
        X = A_both * inv
        dX = dA_both * inv
        I3 = torch.eye(3, dtype=Q.dtype, device=Q.device)
        M = I3 + X
        dM = dX.clone()
        Xk = X
        dXk = dX
        fac = 1.0
        for k in range(2, 10):
            fac *= k
            dXk = torch.matmul(dX, Xk.unsqueeze(-3)) + torch.matmul(X.unsqueeze(-3), dXk)
            Xk = torch.matmul(Xk, X)
            inv_f = 1.0 / fac
            M = M + Xk * inv_f
            dM = dM + dXk * inv_f
        for _ in range(s):
            Mu = M.unsqueeze(-3)
            dM = torch.matmul(Mu, dM) + torch.matmul(dM, Mu)
            M = torch.matmul(M, M)
        return M[:C_b], dM[:C_b], M[C_b:], dM[C_b:]

    def metric_invariants_loewner(self, q_batch: torch.Tensor) -> tuple[torch.Tensor, ...]:
        """Fast GPU-native exact gi, I1, I2, D via adaptive 3x3 scaling-and-squaring Frechet exp."""
        q_full = self._pad_q(q_batch)
        Q = torch.einsum("cm,mqij->cqij", q_full, self.E)
        dQ = torch.einsum("cm,mqkij->cqkij", q_full, self.dE)
        _, dg, gi, dgi = self._frechet_exp_3x3_pair(Q, dQ)
        A = torch.matmul(gi.unsqueeze(2), dg)  # A[c, q, k, l, m] = gi[l, p] dg[k, p, m]
        M1 = torch.einsum("cqiln,cqjnl->cqij", A, A)
        I1 = torch.sum(gi * M1, dim=(-2, -1))
        M2 = torch.einsum("cqilm,cqlin->cqmn", A, A)
        I2 = torch.sum(gi * M2, dim=(-2, -1))
        D = torch.einsum("cqjij->cqi", dgi)
        return gi, I1, I2, D

    def metric_invariants_smooth_exp(self, q_batch: torch.Tensor) -> tuple[torch.Tensor, ...]:
        """Smooth degenerate-safe Frechet derivatives via 3x3 scaling-and-squaring (autograd-exact!)."""
        return self.metric_invariants_loewner(q_batch)

    def assemble_K_rhs(self, gi: torch.Tensor, I1: torch.Tensor, I2: torch.Tensor, D: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Exact 4-GEMM block assembly of K_{ab} = sum_q Psi4_a(q)^T C(q) Psi4_b(q) (2.5x fewer GEMMs)."""
        Batch = gi.shape[0]
        W = self.W[None, :]
        potW = -0.03125 * (I1 - 2.0 * I2) * W        # (B, Nq)
        DW = 0.125 * D * W[:, :, None]                # (B, Nq, 3)
        gW = gi * W[:, :, None, None]                 # (B, Nq, 3, 3)

        # Build 4x4 symmetric local coefficient matrix C of shape (B, Nq, 4, 4):
        # row 0: [potW, DW_x, DW_y, DW_z]; rows 1..3: [DW_i, gW_{ij}]
        C = torch.empty((Batch, self.Nq, 4, 4), dtype=torch.float64, device=self.device)
        C[:, :, 0, 0] = potW
        C[:, :, 0, 1:] = DW
        C[:, :, 1:, 0] = DW
        C[:, :, 1:, 1:] = gW

        K = torch.zeros((Batch, self.Nb, self.Nb), dtype=torch.float64, device=self.device)
        for i in range(4):
            # Accumulate weighted basis row A_i[b, a, q] = sum_j C[b, q, i, j] * Psi4[j, a, q]
            Ai = self.Psi4[0][None, :, :] * C[:, :, i, 0][:, None, :]
            for j in range(1, 4):
                Ai = Ai + self.Psi4[j][None, :, :] * C[:, :, i, j][:, None, :]
            K = K + torch.matmul(Ai, self.Psi4_T[i])
        K = 0.5 * (K + K.transpose(-1, -2))

        rhs = -torch.matmul(potW, self.Phi.T)
        for i in range(3):
            rhs = rhs - torch.matmul(DW[..., i], self.dPhi[i].T)
        H0 = 0.25 * torch.sum((I1 - 2.0 * I2) * W, dim=-1)
        return K, rhs, H0

    def solve_p0_batch(self, q_batch: torch.Tensor, mu_only: bool = False, need_vecs: bool = False,
                       tweak_pot: float = 1.0, fast_pd: bool = False) -> dict[str, torch.Tensor]:
        """Batched p=0 Lichnerowicz + Brown-York evaluation.
        When fast_pd=True, uses batched Cholesky (info==0 <=> mu1>0) instead of eigvalsh (~30x faster on GPU!).
        """
        with torch.no_grad():
            return self._solve_p0_batch_impl(
                q_batch, mu_only=mu_only, need_vecs=need_vecs, tweak_pot=tweak_pot, fast_pd=fast_pd
            )

    def _solve_p0_batch_impl(self, q_batch: torch.Tensor, mu_only: bool = False, need_vecs: bool = False,
                             tweak_pot: float = 1.0, fast_pd: bool = False) -> dict[str, torch.Tensor]:
        gi, I1, I2, D = self.metric_invariants_loewner(q_batch)
        if tweak_pot != 1.0:
            I1 = I1 * tweak_pot
            I2 = I2 * tweak_pot
        K, rhs, H0 = self.assemble_K_rhs(gi, I1, I2, D)
        Batch = K.shape[0]

        if fast_pd and (not need_vecs):
            L, info = torch.linalg.cholesky_ex(K)
            is_pd = info == 0
            if mu_only:
                return {"is_pd": is_pd, "mu1": torch.where(is_pd, torch.ones(Batch, device=self.device), -torch.ones(Batch, device=self.device))}
            H_weak = torch.full((Batch,), float("inf"), dtype=torch.float64, device=self.device)
            H_bdy = torch.full((Batch,), float("inf"), dtype=torch.float64, device=self.device)
            psi_min = torch.full((Batch,), float("nan"), dtype=torch.float64, device=self.device)
            u_out = torch.zeros((Batch, self.Nb), dtype=torch.float64, device=self.device)
            if torch.any(is_pd):
                idx_ok = torch.nonzero(is_pd, as_tuple=False).squeeze(-1)
                u_ok = torch.cholesky_solve(rhs[idx_ok].unsqueeze(-1), L[idx_ok]).squeeze(-1)
                u_out[idx_ok] = u_ok
                H_weak[idx_ok] = H0[idx_ok] + 8.0 * torch.sum(u_ok * rhs[idx_ok], dim=-1)
                H_bdy[idx_ok] = torch.matmul(u_ok, self.bdy_vec)
                u_val = torch.matmul(u_ok, self.Phi)
                psi_min[idx_ok] = (1.0 + u_val).min(dim=-1).values
            return {"is_pd": is_pd, "mu1": torch.where(is_pd, torch.ones(Batch, device=self.device), -torch.ones(Batch, device=self.device)),
                    "H_weak": H_weak, "H_bdy": H_bdy, "psi_min": psi_min, "u": u_out, "v1": None}

        if need_vecs:
            evals, evecs = torch.linalg.eigh(K)
            mu1 = evals[:, 0]
            v1 = evecs[:, :, 0]
        else:
            mu1 = torch.linalg.eigvalsh(K)[:, 0]
            v1 = None
        if mu_only:
            return {"mu1": mu1, "is_pd": mu1 > 0.0, "v1": v1}

        H_weak = torch.full((Batch,), float("inf"), dtype=torch.float64, device=self.device)
        H_bdy = torch.full((Batch,), float("inf"), dtype=torch.float64, device=self.device)
        psi_min = torch.full((Batch,), float("nan"), dtype=torch.float64, device=self.device)
        u_out = torch.zeros((Batch, self.Nb), dtype=torch.float64, device=self.device)

        pos = mu1 > 1e-10
        if torch.any(pos):
            Kp = K[pos]
            rp = rhs[pos]
            # Cholesky solve on strictly Yamabe-positive subset
            L, info = torch.linalg.cholesky_ex(Kp)
            ok = info == 0
            if torch.any(ok):
                idx_pos = torch.nonzero(pos, as_tuple=False).squeeze(-1)
                idx_ok = idx_pos[ok]
                u_ok = torch.cholesky_solve(rp[ok].unsqueeze(-1), L[ok]).squeeze(-1)
                u_out[idx_ok] = u_ok
                H_weak[idx_ok] = H0[idx_ok] + 8.0 * torch.sum(u_ok * rp[ok], dim=-1)
                H_bdy[idx_ok] = torch.matmul(u_ok, self.bdy_vec)
                u_val = torch.matmul(u_ok, self.Phi)
                psi_min[idx_ok] = (1.0 + u_val).min(dim=-1).values
        return {"mu1": mu1, "is_pd": mu1 > 0.0, "H_weak": H_weak, "H_bdy": H_bdy, "psi_min": psi_min, "u": u_out, "v1": v1}

    def value_and_grad_p0(self, q_batch: torch.Tensor, target: str = "H_weak") -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Exact Hellmann-Feynman / envelope-theorem gradient wrt q_batch (zero NaN at degeneracy)."""
        q_in = q_batch.detach().clone().to(device=self.device, dtype=torch.float64)
        sol = self.solve_p0_batch(
            q_in, mu_only=(target == "mu1"), need_vecs=(target == "mu1"), fast_pd=(target != "mu1")
        )
        mu1 = sol["mu1"]
        H_weak = sol.get("H_weak", torch.zeros_like(mu1))

        q_req = q_in.clone().requires_grad_(True)
        gi, I1, I2, D = self.metric_invariants_smooth_exp(q_req)
        if target == "mu1":
            v1 = sol["v1"].detach()
            v_val = torch.matmul(v1, self.Phi)
            dv = torch.stack([torch.matmul(v1, self.dPhi[i]) for i in range(3)], dim=-1)
            grad_term = torch.einsum("cqij,cqi,cqj->cq", gi, dv, dv)
            cross_term = 0.25 * v_val * torch.einsum("cqi,cqi->cq", D, dv)
            pot_term = -0.03125 * (I1 - 2.0 * I2) * (v_val * v_val)
            surr = torch.sum((grad_term + cross_term + pot_term) * self.W[None, :], dim=-1)
            (grad_q,) = torch.autograd.grad(surr.sum(), q_req)
            return mu1, H_weak, surr.detach(), grad_q.detach()
        else:
            u = sol["u"].detach()
            u_val = torch.matmul(u, self.Phi)
            du = torch.stack([torch.matmul(u, self.dPhi[i]) for i in range(3)], dim=-1)
            psi = 1.0 + u_val
            grad_term = -8.0 * torch.einsum("cqij,cqi,cqj->cq", gi, du, du)
            cross_term = -2.0 * psi * torch.einsum("cqi,cqi->cq", D, du)
            pot_term = 0.25 * (I1 - 2.0 * I2) * (psi * psi)
            surr = torch.sum((grad_term + cross_term + pot_term) * self.W[None, :], dim=-1)
            (grad_q,) = torch.autograd.grad(surr.sum(), q_req)
            return mu1, H_weak, surr.detach(), grad_q.detach()

    def find_rays_batched(self, directions: np.ndarray, batch_size: int = 32,
                          max_lam: float = 60.0, n_bisect: int = 24) -> dict[str, Any]:
        """Batched GPU/CPU bracketing + bisection for BOTH lam_BY and lam_crit along all unit rays."""
        with torch.no_grad():
            return self._find_rays_batched_impl(directions, batch_size=batch_size, max_lam=max_lam, n_bisect=n_bisect)

    def _find_rays_batched_impl(self, directions: np.ndarray, batch_size: int = 32,
                                max_lam: float = 60.0, n_bisect: int = 24) -> dict[str, Any]:
        dirs = np.asarray(directions, dtype=np.float64)
        dirs = dirs / np.linalg.norm(dirs, axis=-1, keepdims=True)
        N_rays, d_dim = dirs.shape
        lam_by_all = np.zeros(N_rays, dtype=np.float64)
        lam_cr_all = np.zeros(N_rays, dtype=np.float64)
        mu1_by_all = np.zeros(N_rays, dtype=np.float64)
        psi_min_all = np.zeros(N_rays, dtype=np.float64)
        hb_rel_all = np.zeros(N_rays, dtype=np.float64)
        escaped_by = np.zeros(N_rays, dtype=bool)
        escaped_cr = np.zeros(N_rays, dtype=bool)

        t_ray0 = time.perf_counter()
        for b_idx, s0 in enumerate(range(0, N_rays, batch_size)):
            s1 = min(N_rays, s0 + batch_size)
            u_dir = torch.tensor(dirs[s0:s1], dtype=torch.float64, device=self.device)
            B = s1 - s0

            # 1. Bracket lam_crit (mu1 <= 0) using fast batched Cholesky PD check (30x faster than eigvalsh on GPU!)
            lo_c = torch.zeros(B, dtype=torch.float64, device=self.device)
            hi_c = torch.full((B,), 0.8, dtype=torch.float64, device=self.device)
            found_c = torch.zeros(B, dtype=torch.bool, device=self.device)
            for _ in range(18):
                active = ~found_c
                if not torch.any(active):
                    break
                idx = torch.nonzero(active, as_tuple=False).squeeze(-1)
                is_pd = self.solve_p0_batch(hi_c[idx, None] * u_dir[idx], mu_only=True, fast_pd=True)["is_pd"]
                crossed = ~is_pd
                found_c[idx[crossed]] = True
                still = idx[is_pd]
                if still.numel() > 0:
                    lo_c[still] = hi_c[still]
                    hi_c[still] = torch.minimum(hi_c[still] * 1.45, torch.full_like(hi_c[still], max_lam))
                    if torch.all(lo_c[still] >= max_lam - 1e-9):
                        break

            # Bisect lam_crit on found rays
            idx_fc = torch.nonzero(found_c, as_tuple=False).squeeze(-1)
            if idx_fc.numel() > 0:
                a_c, b_c = lo_c[idx_fc].clone(), hi_c[idx_fc].clone()
                for _ in range(n_bisect):
                    mid = 0.5 * (a_c + b_c)
                    pos = self.solve_p0_batch(mid[:, None] * u_dir[idx_fc], mu_only=True, fast_pd=True)["is_pd"]
                    a_c = torch.where(pos, mid, a_c)
                    b_c = torch.where(pos, b_c, mid)
                lam_c = 0.5 * (a_c + b_c)
            else:
                lam_c = torch.empty(0, dtype=torch.float64, device=self.device)

            full_lam_c = torch.full((B,), max_lam, dtype=torch.float64, device=self.device)
            full_lam_c[idx_fc] = lam_c

            # 2. Bracket lam_BY (H_weak >= 16 pi) strictly inside (0, lam_crit) using fast batched Cholesky
            a_b = torch.zeros(B, dtype=torch.float64, device=self.device)
            b_b = torch.where(found_c, 0.995 * full_lam_c, torch.full((B,), max_lam, dtype=torch.float64, device=self.device))
            res_hi = self.solve_p0_batch(b_b[:, None] * u_dir, mu_only=False, fast_pd=True)
            ok_hi = (res_hi["H_weak"] >= H_BY_MAX) | (~res_hi["is_pd"])
            for _ in range(8):
                need = found_c & (~ok_hi)
                if not torch.any(need):
                    break
                idx_n = torch.nonzero(need, as_tuple=False).squeeze(-1)
                b_b[idx_n] = 0.5 * (b_b[idx_n] + full_lam_c[idx_n])
                rh = self.solve_p0_batch(b_b[idx_n, None] * u_dir[idx_n], mu_only=False, fast_pd=True)
                ok_hi[idx_n] = (rh["H_weak"] >= H_BY_MAX) | (~rh["is_pd"])

            idx_fb = torch.nonzero(ok_hi, as_tuple=False).squeeze(-1)
            if idx_fb.numel() > 0:
                lo_b, hi_b = a_b[idx_fb].clone(), b_b[idx_fb].clone()
                for _ in range(n_bisect):
                    mid = 0.5 * (lo_b + hi_b)
                    rm = self.solve_p0_batch(mid[:, None] * u_dir[idx_fb], mu_only=False, fast_pd=True)
                    below = rm["is_pd"] & (rm["H_weak"] < H_BY_MAX)
                    lo_b = torch.where(below, mid, lo_b)
                    hi_b = torch.where(below, hi_b, mid)
                lam_b = 0.5 * (lo_b + hi_b)
                # Final evaluation computes exact mu1 via eigvalsh ONCE per ray!
                at_b = self.solve_p0_batch(lam_b[:, None] * u_dir[idx_fb], mu_only=False, fast_pd=False)
                idx_np = idx_fb.cpu().numpy()
                lam_by_all[s0 + idx_np] = lam_b.cpu().numpy()
                mu1_by_all[s0 + idx_np] = at_b["mu1"].cpu().numpy()
                psi_min_all[s0 + idx_np] = at_b["psi_min"].cpu().numpy()
                hw_np = at_b["H_weak"].cpu().numpy()
                hb_np = at_b["H_bdy"].cpu().numpy()
                hb_rel_all[s0 + idx_np] = np.abs(hb_np - hw_np) / np.maximum(1e-30, np.abs(hw_np))

            lam_cr_all[s0:s1] = full_lam_c.cpu().numpy()
            escaped_cr[s0:s1] = (~found_c).cpu().numpy()
            escaped_by[s0:s1] = (~ok_hi).cpu().numpy()
            if N_rays >= 100 and ((b_idx + 1) % 8 == 0 or s1 == N_rays):
                print(f"    [rays {d_dim}D] {s1}/{N_rays} done in {time.perf_counter()-t_ray0:.1f}s "
                      f"(max lam_BY so far={float(np.max(lam_by_all[:s1])):.5f}, "
                      f"max lam_crit={float(np.max(lam_cr_all[:s1])):.5f})", flush=True)

        ratios = lam_by_all / np.maximum(1e-12, lam_cr_all)
        return {
            "directions": dirs,
            "lam_BY": lam_by_all,
            "lam_crit": lam_cr_all,
            "ratio_BY_over_crit": ratios,
            "mu1_at_BY": mu1_by_all,
            "psi_min_at_BY": psi_min_all,
            "bdy_weak_rel_at_BY": hb_rel_all,
            "escaped_BY": escaped_by,
            "escaped_crit": escaped_cr,
        }

    def adversarial_optimize_sphere(
        self,
        init_dirs: np.ndarray,
        objective: str,
        n_steps: int = 50,
        lr: float = 0.08,
        init_bisect: int = 18,
        final_bisect: int = 24,
    ) -> dict[str, Any]:
        """Batched Riemannian Adam on S^{d-1} with exact Hellmann-Feynman gradients.

        Objectives:
          - 'max_lam_BY': ratchet r upward while minimizing H_weak(r * u_hat) on S^{d-1}
          - 'min_H_over_norm': optimize q directly (||q|| >= 0.5) to minimize H_weak(q) / ||q||
          - 'max_lam_crit': ratchet r upward while maximizing mu1(r * u_hat) on S^{d-1}
        """
        dirs = np.asarray(init_dirs, dtype=np.float64)
        dirs = dirs / np.linalg.norm(dirs, axis=-1, keepdims=True)
        B, d_dim = dirs.shape

        # First measure exact initial ray thresholds:
        init_rays = self.find_rays_batched(dirs, batch_size=min(B, 32), n_bisect=init_bisect)
        u = torch.tensor(dirs, dtype=torch.float64, device=self.device)

        if objective == "max_lam_BY":
            r = torch.tensor(init_rays["lam_BY"] * 0.96, dtype=torch.float64, device=self.device)
        elif objective == "max_lam_crit":
            r = torch.tensor(init_rays["lam_crit"] * 0.92, dtype=torch.float64, device=self.device)
        elif objective == "min_H_over_norm":
            r = torch.tensor(init_rays["lam_BY"] * 0.65, dtype=torch.float64, device=self.device)
        else:
            raise ValueError(f"Unknown objective: {objective}")

        m_u = torch.zeros_like(u)
        v_u = torch.zeros_like(u)
        best_dirs = dirs.copy()
        best_q = (r[:, None] * u).cpu().numpy()
        best_metric = np.full(B, -1e30 if objective != "min_H_over_norm" else 1e30, dtype=np.float64)
        history = []

        for step in range(1, n_steps + 1):
            q = r[:, None] * u
            u_eval = u.detach().cpu().numpy()
            r_eval = r.detach().cpu().numpy()
            q_eval = q.detach().cpu().numpy()
            if objective == "max_lam_crit":
                mu1, _, _, g_q = self.value_and_grad_p0(q, target="mu1")
                mu_np = mu1.detach().cpu().numpy()
                for i in range(B):
                    score = float(r_eval[i]) if mu_np[i] > 0.0 else -1.0
                    if score > best_metric[i]:
                        best_metric[i] = score
                        best_dirs[i] = u_eval[i]
                # Maximize mu1 on S^{d-1}: ascend g_u = r * g_q projected tangent to S^{d-1}
                g_u = r[:, None] * g_q
                g_tan = g_u - torch.sum(g_u * u, dim=-1, keepdim=True) * u
                # Normalize gradient per restart so step size is scale-free
                gn = torch.linalg.norm(g_tan, dim=-1, keepdim=True).clamp(min=1e-12)
                g_dir = g_tan / gn
                m_u = 0.7 * m_u + 0.3 * g_dir
                v_u = 0.9 * v_u + 0.1 * (g_dir * g_dir)
                step_u = (lr / (1.0 + 0.02 * step)) * m_u / (torch.sqrt(v_u) + 1e-8)
                u = u + step_u
                u = u / torch.linalg.norm(u, dim=-1, keepdim=True)
                # Ratchet r up if mu1 > 0.15, pull back slightly if mu1 <= 0.02
                r = torch.where(mu1 > 0.25, r * 1.045, torch.where(mu1 > 0.05, r * 1.015, r * 0.96))
                r = torch.clamp(r, min=0.5, max=60.0)
                if step in (1, n_steps // 2, n_steps):
                    history.append({"step": step, "max_r_pos_mu1": float(np.max(best_metric)),
                                    "median_mu1": float(np.median(mu_np))})

            elif objective == "max_lam_BY":
                mu1, Hw, _, g_q = self.value_and_grad_p0(q, target="H_weak")
                hw_np = Hw.detach().cpu().numpy()
                mu_np = mu1.detach().cpu().numpy()
                for i in range(B):
                    if mu_np[i] > 0.0 and np.isfinite(hw_np[i]) and hw_np[i] <= H_BY_MAX:
                        if float(r_eval[i]) > best_metric[i]:
                            best_metric[i] = float(r_eval[i])
                            best_dirs[i] = u_eval[i]
                # If any trajectory slipped across mu1 <= 0, pull r back and step toward mu1 ascent
                bad = (mu1 <= 0.05) | (~torch.isfinite(Hw))
                g_u = -r[:, None] * g_q  # descend H_weak on S^{d-1}
                if torch.any(bad):
                    _, _, _, g_mu = self.value_and_grad_p0(q[bad], target="mu1")
                    g_u[bad] = r[bad, None] * g_mu
                g_tan = g_u - torch.sum(g_u * u, dim=-1, keepdim=True) * u
                gn = torch.linalg.norm(g_tan, dim=-1, keepdim=True).clamp(min=1e-12)
                g_dir = g_tan / gn
                m_u = 0.7 * m_u + 0.3 * g_dir
                v_u = 0.9 * v_u + 0.1 * (g_dir * g_dir)
                step_u = (lr / (1.0 + 0.02 * step)) * m_u / (torch.sqrt(v_u) + 1e-8)
                u = u + step_u
                u = u / torch.linalg.norm(u, dim=-1, keepdim=True)
                # Ratchet r toward H_weak == 16 pi
                under = (~bad) & (Hw < H_BY_MAX * 0.98)
                close = (~bad) & (Hw >= H_BY_MAX * 0.98) & (Hw <= H_BY_MAX * 1.02)
                r = torch.where(under, r * 1.035, torch.where(close, r * 1.003, r * 0.955))
                r = torch.clamp(r, min=0.5, max=60.0)
                if step in (1, n_steps // 2, n_steps):
                    history.append({"step": step, "max_r_under_BY": float(np.max(best_metric)),
                                    "min_H_at_r": float(np.nanmin(np.where(mu_np > 0, hw_np, np.inf)))})

            elif objective == "min_H_over_norm":
                mu1, Hw, _, g_q = self.value_and_grad_p0(q, target="H_weak")
                # Objective f(q) = H_weak(q) / ||q|| for ||q|| >= 0.5
                # grad f = g_q / r - (Hw / r^2) * u
                f_val = Hw / r
                fv_np = f_val.detach().cpu().numpy()
                mu_np = mu1.detach().cpu().numpy()
                for i in range(B):
                    if mu_np[i] > 0.0 and np.isfinite(fv_np[i]) and float(fv_np[i]) < best_metric[i]:
                        best_metric[i] = float(fv_np[i])
                        best_dirs[i] = u_eval[i]
                        best_q[i] = q_eval[i]
                bad = (mu1 <= 0.05) | (~torch.isfinite(Hw))
                g_f = g_q / r[:, None] - (Hw / (r * r))[:, None] * u
                if torch.any(bad):
                    _, _, _, g_mu = self.value_and_grad_p0(q[bad], target="mu1")
                    g_f[bad] = -g_mu
                gn = torch.linalg.norm(g_f, dim=-1, keepdim=True).clamp(min=1e-12)
                q_next = q - (lr * 0.8 / (1.0 + 0.02 * step)) * (g_f / gn)
                r_next = torch.linalg.norm(q_next, dim=-1).clamp(min=0.5, max=60.0)
                u = q_next / torch.linalg.norm(q_next, dim=-1, keepdim=True).clamp(min=1e-12)
                r = torch.where(bad, r * 0.90, r_next)
                if step in (1, n_steps // 2, n_steps):
                    history.append({"step": step, "min_H_over_norm": float(np.min(best_metric))})

        # Exact ray re-evaluation of all final & best adversarial directions
        cand_dirs = np.vstack([best_dirs, u.detach().cpu().numpy()])
        final_rays = self.find_rays_batched(cand_dirs, batch_size=min(len(cand_dirs), 32), n_bisect=final_bisect)
        # Compute exact min(H_weak / ||q||) over retained best_q samples AND (0.25..1.0)*lam_BY along cand_dirs!
        best_slope_val = float("inf")
        best_slope_info: dict[str, Any] = {}
        if objective == "min_H_over_norm":
            chk_batches = [
                torch.tensor(best_q, dtype=torch.float64, device=self.device),
            ] + [
                torch.tensor(cand_dirs * (frac * final_rays["lam_BY"])[:, None], dtype=torch.float64, device=self.device)
                for frac in (0.25, 0.5, 0.75, 0.95, 1.0)
            ]
            for q_chk in chk_batches:
                q_chk_np = q_chk.detach().cpu().numpy()
                r_chk = self.solve_p0_batch(q_chk, mu_only=False)
                norms = np.linalg.norm(q_chk_np, axis=-1)
                hw = r_chk["H_weak"].detach().cpu().numpy()
                mu = r_chk["mu1"].detach().cpu().numpy()
                valid = (mu > 0.0) & np.isfinite(hw) & (norms >= 0.5)
                if np.any(valid):
                    slopes = np.where(valid, hw / norms, np.inf)
                    j_min = int(np.argmin(slopes))
                    if float(slopes[j_min]) < best_slope_val:
                        best_slope_val = float(slopes[j_min])
                        best_slope_info = {
                            "H_over_norm": best_slope_val,
                            "H_over_norm_sq": float(hw[j_min] / (norms[j_min] ** 2)),
                            "norm_q": float(norms[j_min]),
                            "H_weak": float(hw[j_min]),
                            "mu1": float(mu[j_min]),
                            "direction": (q_chk_np[j_min] / norms[j_min]).tolist(),
                        }
        return {
            "objective": objective,
            "n_restarts": B,
            "n_steps": n_steps,
            "history": history,
            "final_rays": final_rays,
            "best_slope_info": best_slope_info,
        }

    # -------------------------------------------------------------------------
    # Exact 3D Dirichlet York Projection + Nonlinear Mixed (q, p) Solver
    # -------------------------------------------------------------------------
    def solve_york_gram(self, q_vec: np.ndarray, n_modes_sub: int = 10,
                        york_basis: dict[str, Any] | None = None) -> dict[str, Any]:
        """Exact 3D Dirichlet York projection T_a = E_a - L_g W_a (W_a|_{S_1}=0) and Gram G_{ab}(q)."""
        with torch.no_grad():
            return self._solve_york_gram_impl(q_vec, n_modes_sub=n_modes_sub, york_basis=york_basis)

    def _solve_york_gram_impl(self, q_vec: np.ndarray, n_modes_sub: int = 10,
                              york_basis: dict[str, Any] | None = None) -> dict[str, Any]:
        # Use a dedicated moderate-Nb basis for the 3*Nb x 3*Nb vector York solve if provided, else self
        Phi_y = self.Phi if york_basis is None else torch.tensor(york_basis["Phi"], dtype=torch.float64, device=self.device)
        dPhi_y = self.dPhi if york_basis is None else torch.tensor(york_basis["dPhi"], dtype=torch.float64, device=self.device)
        Nb_y = Phi_y.shape[0]

        q_t = self._pad_q(torch.tensor(q_vec, dtype=torch.float64, device=self.device))
        Q = torch.einsum("cm,mqij->cqij", q_t, self.E)[0]       # (Nq, 3, 3)
        dQ = torch.einsum("cm,mqkij->cqkij", q_t, self.dE)[0]   # (Nq, 3, 3, 3)
        w, V = torch.linalg.eigh(Q)
        g = torch.einsum("qik,qk,qjk->qij", V, torch.exp(w), V)
        gh_inv = torch.einsum("qik,qk,qjk->qij", V, torch.exp(-0.5 * w), V)
        w_mean = 0.5 * (w[:, :, None] + w[:, None, :])
        w_diff = 0.5 * (w[:, :, None] - w[:, None, :])
        L_pos = torch.exp(w_mean) * _sinhc_torch(w_diff)
        # Frechet derivative dg_k = D exp_Q[dQ_k]:
        dQ_t = torch.einsum("qia,qkij,qjb->qkab", V, dQ, V)
        dg = torch.einsum("qia,qab,qkab,qjb->qkij", V, L_pos, dQ_t, V)

        # Tangent modes E_alpha = D exp_Q[e_alpha] in g^{-1/2} . g^{-1/2} frame:
        # Note: tilde_E_alpha = g^{-1/2} (D exp_Q[e_alpha]) g^{-1/2} = V (sinhc(w_diff) * e_tilde_alpha) V^T!
        shc = _sinhc_torch(w_diff)
        E_sub = self.E[:n_modes_sub]  # (d, Nq, 3, 3)
        E_t = torch.einsum("qia,mqij,qjb->mqab", V, E_sub, V)
        tilde_E = torch.einsum("qia,qab,mqab,qjb->mqij", V, shc, E_t, V)  # (d, Nq, 3, 3)

        # Pack 6 symmetric components with sqrt(2) on off-diagonals so dot product = Frobenius inner product:
        s2 = math.sqrt(2.0)
        def _pack6(M: torch.Tensor) -> torch.Tensor:
            return torch.stack([
                M[..., 0, 0], M[..., 1, 1], M[..., 2, 2],
                s2 * M[..., 0, 1], s2 * M[..., 0, 2], s2 * M[..., 1, 2],
            ], dim=-1)

        sqrtW = torch.sqrt(self.W)  # (Nq,)
        E6 = (_pack6(tilde_E) * sqrtW[None, :, None]).reshape(n_modes_sub, 6 * self.Nq)  # (d, 6*Nq)

        # Build B of shape (3*Nb_y, 6*Nq): for W^c = delta_{ca} Phi_n:
        # (L_g W)_{ij} = Phi_n * dg[a, i, j] + g[a, j] d_i Phi_n + g[a, i] d_j Phi_n - (2/3) g[i, j] d_a Phi_n
        # Transform to g^{-1/2} (L_g W) g^{-1/2} = Phi_n * (gh_inv dg[a] gh_inv)
        #   + (gh_inv[i,k] g[a,l] gh_inv[j,l] d_k Phi_n + sym) - (2/3) delta_{ij} d_a Phi_n
        # Simplify: g[a, l] gh_inv[l, j] = g^{1/2}_{a, j}!
        gh_pos = torch.einsum("qik,qk,qjk->qij", V, torch.exp(0.5 * w), V)
        # C0[a, q, i, j] = gh_inv[i,k] dg[q, a, k, l] gh_inv[l, j]
        C0 = torch.einsum("qik,qakl,qlj->aqij", gh_inv, dg, gh_inv)  # (3, Nq, 3, 3)
        # C1[a, k, q, i, j] = gh_inv[q, i, k] gh_pos[q, a, j] + gh_inv[q, j, k] gh_pos[q, a, i] - (2/3) delta_{ak} delta_{ij}
        I3 = torch.eye(3, dtype=torch.float64, device=self.device)
        C1 = (
            torch.einsum("qik,qaj->akqij", gh_inv, gh_pos)
            + torch.einsum("qjk,qai->akqij", gh_inv, gh_pos)
            - (2.0 / 3.0) * I3[:, :, None, None, None] * I3[None, None, None, :, :]
        )  # (3, 3, Nq, 3, 3)
        C0_6 = _pack6(C0) * sqrtW[None, :, None]        # (3, Nq, 6)
        C1_6 = _pack6(C1) * sqrtW[None, None, :, None]  # (3, 3, Nq, 6)

        # Assemble B directly in chunks over a in {0, 1, 2}:
        B_rows = []
        for a in range(3):
            # (Nb_y, Nq, 6)
            Ba = Phi_y[:, :, None] * C0_6[a][None, :, :]
            for k in range(3):
                Ba = Ba + dPhi_y[k][:, :, None] * C1_6[a, k][None, :, :]
            B_rows.append(Ba.reshape(Nb_y, 6 * self.Nq))
        B_mat = torch.cat(B_rows, dim=0)  # (3*Nb_y, 6*Nq)

        A_york = B_mat @ B_mat.T
        A_york = 0.5 * (A_york + A_york.T)
        rhs_york = B_mat @ E6.T  # (3*Nb_y, d)
        # Solve SPD York system
        L_y = torch.linalg.cholesky(A_york)
        W_coeff = torch.cholesky_solve(rhs_york, L_y)  # (3*Nb_y, d)
        T6 = E6 - (W_coeff.T @ B_mat)                  # (d, 6*Nq)
        G_mat = T6 @ T6.T
        G_mat = 0.5 * (G_mat + G_mat.T)
        g_eigs = torch.linalg.eigvalsh(G_mat)
        # Verify exact York orthogonality ||B_mat @ T6.T|| / ||B_mat @ E6.T||:
        orth_res = float(torch.linalg.norm(B_mat @ T6.T).item() / max(1e-30, float(torch.linalg.norm(E6).item())))
        # Unweight T6 back to pointwise Frobenius tensor components (d, Nq, 6):
        T6_pt = T6.reshape(n_modes_sub, self.Nq, 6) / sqrtW[None, :, None]
        return {
            "G": G_mat,
            "T6_pt": T6_pt,
            "g_min": float(g_eigs[0].item()),
            "g_max": float(g_eigs[-1].item()),
            "cond_G": float((g_eigs[-1] / g_eigs[0]).item()),
            "york_orth_res": orth_res,
            "W_norm": float(torch.linalg.norm(W_coeff).item()),
        }

    def solve_mixed_qp(
        self,
        q_vec: np.ndarray,
        p_vec: np.ndarray,
        york_data: dict[str, Any],
        max_iter: int = 30,
        tol: float = 1e-11,
    ) -> dict[str, Any]:
        """Exact damped Newton solver for nonlinear 3D Dirichlet Lichnerowicz: L_q psi = (1/8) sigma^2 psi^{-7}."""
        with torch.no_grad():
            return self._solve_mixed_qp_impl(q_vec, p_vec, york_data, max_iter=max_iter, tol=tol)

    def _solve_mixed_qp_impl(
        self,
        q_vec: np.ndarray,
        p_vec: np.ndarray,
        york_data: dict[str, Any],
        max_iter: int = 30,
        tol: float = 1e-11,
    ) -> dict[str, Any]:
        p_t = torch.tensor(p_vec, dtype=torch.float64, device=self.device)
        G = york_data["G"]
        T6_pt = york_data["T6_pt"]  # (d, Nq, 6)
        s_coeff = torch.linalg.solve(G, p_t.unsqueeze(-1)).squeeze(-1)  # G^{-1} p
        sig6 = torch.einsum("m,mqc->qc", s_coeff, T6_pt)
        sigma_sq = torch.sum(sig6 * sig6, dim=-1)  # (Nq,) >= 0

        q_t = self._pad_q(torch.tensor(q_vec, dtype=torch.float64, device=self.device))
        gi, I1, I2, D = self.metric_invariants_loewner(q_t)
        K, rhs, H0 = self.assemble_K_rhs(gi, I1, I2, D)
        K0, rhs0, H0_0 = K[0], rhs[0], float(H0[0].item())
        mu1 = float(torch.linalg.eigvalsh(K0)[0].item())
        if mu1 <= 0.0:
            return {"mu1": mu1, "converged": False, "H_weak_vol": float("inf"), "H_bdy": float("inf")}

        # Start from p=0 linear solution psi_0 = 1 + u_0 > 0:
        u = torch.linalg.solve(K0, rhs0.unsqueeze(-1)).squeeze(-1)
        H_p0 = H0_0 + 8.0 * float(torch.dot(u, rhs0).item())
        u_val = torch.matmul(u, self.Phi)
        if float((1.0 + u_val).min().item()) <= 0.0:
            u = torch.zeros_like(u)

        # Damped Newton on F(u) = K0 u - rhs0 - (1/8) int Phi sigma^2 (1+u)^{-7} W = 0:
        res_norm = float("inf")
        iters = 0
        for it in range(1, max_iter + 1):
            iters = it
            psi = 1.0 + torch.matmul(u, self.Phi)
            psi_m7 = psi.pow(-7.0)
            psi_m8 = psi_m7 / psi
            src_w = 0.125 * sigma_sq * psi_m7 * self.W
            F_vec = torch.matmul(K0, u) - rhs0 - torch.matmul(self.Phi, src_w)
            res_norm = float(torch.linalg.norm(F_vec).item())
            if res_norm < tol:
                break
            jac_w = (0.875 * sigma_sq * psi_m8 * self.W)
            J = K0 + torch.matmul(self.Phi * jac_w[None, :], self.Phi.T)
            J = 0.5 * (J + J.T)
            du = torch.linalg.solve(J, (-F_vec).unsqueeze(-1)).squeeze(-1)
            # Backtracking line search preserving psi > 0 and decreasing residual norm
            alpha = 1.0
            for _ in range(25):
                u_try = u + alpha * du
                psi_try = 1.0 + torch.matmul(u_try, self.Phi)
                if float(psi_try.min().item()) > 1e-4:
                    F_try = torch.matmul(K0, u_try) - rhs0 - torch.matmul(self.Phi, 0.125 * sigma_sq * psi_try.pow(-7.0) * self.W)
                    if float(torch.linalg.norm(F_try).item()) < res_norm * (1.0 - 1e-4 * alpha) or alpha < 1e-4:
                        u = u_try
                        break
                alpha *= 0.5
            else:
                u = u + alpha * du

        psi = 1.0 + torch.matmul(u, self.Phi)
        # Exact weak+volume identity: H_BY = int (sigma^2 psi^{-7} - R_bar psi) d^3x
        # Note: int (-R_bar) (1+u) = int [ 1/4(I1-2I2)(1+u) - D^i d_i u ] d^3x
        duD = torch.zeros_like(psi)
        for i in range(3):
            duD += torch.matmul(u, self.dPhi[i]) * D[0, :, i]
        H_curv = float(torch.sum((0.25 * (I1[0] - 2.0 * I2[0]) * psi - duD) * self.W).item())
        H_mom = float(torch.sum((sigma_sq * psi.pow(-7.0)) * self.W).item())
        H_vol_weak = H_curv + H_mom
        H_bdy = float(torch.dot(u, self.bdy_vec).item())
        return {
            "mu1": mu1,
            "converged": res_norm < 1e-8,
            "newton_iters": iters,
            "newton_res": res_norm,
            "H_p0": H_p0,
            "H_curv_part": H_curv,
            "H_mom_part": H_mom,
            "H_weak_vol": H_vol_weak,
            "H_bdy": H_bdy,
            "bdy_vol_rel_diff": abs(H_bdy - H_vol_weak) / max(1e-30, abs(H_vol_weak)),
            "psi_min": float(psi.min().item()),
            "psi_max": float(psi.max().item()),
            "p_norm": float(np.linalg.norm(p_vec)),
        }


# =============================================================================
# 4. Validation & Full Adversarial Campaign Drivers
# =============================================================================
def validate_single_modes(solver: CavityLichnerowiczSolver, label: str = "search", n_bisect: int = 24) -> dict[str, Any]:
    """Validate 3D solver against cavity_ray_check.py's exact single-mode values."""
    t0 = time.perf_counter()
    # Flat space check
    q0 = torch.zeros((1, solver.M), dtype=torch.float64, device=solver.device)
    flat = solver.solve_p0_batch(q0, mu_only=False)
    flat_mu1_err = abs(float(flat["mu1"][0].item()) - FLAT_MU1_EXACT)

    # All 4 reference rays (E+, E-, B+, B-) simultaneously in one batch!
    names = ["E+", "E-", "B+", "B-"]
    dirs = np.zeros((4, solver.M), dtype=np.float64)
    for idx, nm in enumerate(names):
        ref = CAVITY_RAY_REFS[nm]
        dirs[idx, ref["mode_idx"]] = ref["sign"]
    rays = solver.find_rays_batched(dirs, batch_size=4, n_bisect=n_bisect)

    # Also test exact gradient vs central FD at a mixed multi-mode point!
    q_fd = torch.zeros((1, solver.M), dtype=torch.float64, device=solver.device)
    q_fd[0, 0] = 0.45
    q_fd[0, 5] = -0.35
    if solver.M >= 11:
        q_fd[0, 10] = 0.25
    _, _, _, g_h = solver.value_and_grad_p0(q_fd, target="H_weak")
    _, _, _, g_m = solver.value_and_grad_p0(q_fd, target="mu1")
    eps = 1e-6
    g_h_fd, g_m_fd = [], []
    test_idxs = [0, 1, 5, 10] if solver.M >= 11 else [0, 1, 5]
    for ci in test_idxs:
        qp = q_fd.clone(); qp[0, ci] += eps
        qm = q_fd.clone(); qm[0, ci] -= eps
        rp = solver.solve_p0_batch(qp, mu_only=False)
        rm = solver.solve_p0_batch(qm, mu_only=False)
        g_h_fd.append(float((rp["H_weak"][0] - rm["H_weak"][0]).item()) / (2.0 * eps))
        g_m_fd.append(float((rp["mu1"][0] - rm["mu1"][0]).item()) / (2.0 * eps))
    g_h_an = [float(g_h[0, ci].item()) for ci in test_idxs]
    g_m_an = [float(g_m[0, ci].item()) for ci in test_idxs]
    grad_H_rel_err = float(np.max(np.abs(np.array(g_h_an) - np.array(g_h_fd))) / max(1e-12, float(np.max(np.abs(g_h_fd)))))
    grad_mu_rel_err = float(np.max(np.abs(np.array(g_m_an) - np.array(g_m_fd))) / max(1e-12, float(np.max(np.abs(g_m_fd)))))

    out_rays = {}
    max_by_err_ref = 0.0
    max_by_err_uf = 0.0
    max_cr_err = 0.0
    max_mu_err = 0.0
    for idx, nm in enumerate(names):
        ref = CAVITY_RAY_REFS[nm]
        sgn = ref["sign"]
        l_by = sgn * float(rays["lam_BY"][idx])
        l_cr = sgn * float(rays["lam_crit"][idx])
        mu_by = float(rays["mu1_at_BY"][idx])
        err_by_ref = abs(l_by - ref["lam_BY"]) / abs(ref["lam_BY"])
        ref_by_uf = ref.get("lam_BY_ultrafine", ref["lam_BY"])
        ref_cr_uf = ref.get("lam_crit_ultrafine", ref["lam_crit"])
        err_by_uf = abs(l_by - ref_by_uf) / abs(ref_by_uf)
        err_cr = abs(l_cr - ref_cr_uf) / abs(ref_cr_uf)
        err_mu = abs(mu_by - ref["mu1_at_BY"]) / abs(ref["mu1_at_BY"])
        max_by_err_ref = max(max_by_err_ref, err_by_ref)
        max_by_err_uf = max(max_by_err_uf, err_by_uf)
        max_cr_err = max(max_cr_err, err_cr)
        max_mu_err = max(max_mu_err, err_mu)
        out_rays[nm] = {
            "lam_BY": l_by,
            "lam_BY_ref_cavity_ray": ref["lam_BY"],
            "lam_BY_ref_ultrafine": ref_by_uf,
            "rel_err_lam_BY_vs_ref": err_by_ref,
            "rel_err_lam_BY_vs_ultrafine": err_by_uf,
            "lam_crit": l_cr,
            "lam_crit_ref": ref_cr_uf,
            "rel_err_lam_crit": err_cr,
            "mu1_at_BY": mu_by,
            "rel_err_mu1_at_BY": err_mu,
            "psi_min_at_BY": float(rays["psi_min_at_BY"][idx]),
            "bdy_weak_rel_at_BY": float(rays["bdy_weak_rel_at_BY"][idx]),
        }
    return {
        "label": label,
        "basis": solver.basis_meta,
        "mode_checks": solver.mode_checks,
        "flat_mu1_err": flat_mu1_err,
        "grad_H_rel_err": grad_H_rel_err,
        "grad_mu_rel_err": grad_mu_rel_err,
        "max_rel_err_lam_BY_vs_ref": max_by_err_ref,
        "max_rel_err_lam_BY_vs_ultrafine": max_by_err_uf,
        "max_rel_err_lam_crit": max_cr_err,
        "max_rel_err_mu1_at_BY": max_mu_err,
        "rays": out_rays,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _summarize_ray_distribution(rays: dict[str, Any], top_k: int = 5) -> dict[str, Any]:
    lby = rays["lam_BY"]
    lcr = rays["lam_crit"]
    rat = rays["ratio_BY_over_crit"]
    esc_by = rays["escaped_BY"]
    esc_cr = rays["escaped_crit"]
    dirs = rays["directions"]

    idx_by_desc = np.argsort(-lby)[:top_k]
    idx_cr_desc = np.argsort(-lcr)[:top_k]
    return {
        "n_rays": int(len(lby)),
        "n_escaped_BY": int(np.sum(esc_by)),
        "n_escaped_crit": int(np.sum(esc_cr)),
        "lam_BY_stats": {
            "min": float(np.min(lby)),
            "p50": float(np.percentile(lby, 50)),
            "p95": float(np.percentile(lby, 95)),
            "p99": float(np.percentile(lby, 99)),
            "max": float(np.max(lby)),
        },
        "lam_crit_stats": {
            "min": float(np.min(lcr)),
            "p50": float(np.percentile(lcr, 50)),
            "p95": float(np.percentile(lcr, 95)),
            "p99": float(np.percentile(lcr, 99)),
            "max": float(np.max(lcr)),
        },
        "ratio_BY_over_crit_stats": {
            "min": float(np.min(rat)),
            "p50": float(np.percentile(rat, 50)),
            "max": float(np.max(rat)),
        },
        "psi_min_global": float(np.nanmin(rays["psi_min_at_BY"])),
        "top_lam_BY": [
            {
                "lam_BY": float(lby[i]),
                "lam_crit": float(lcr[i]),
                "ratio": float(rat[i]),
                "mu1_at_BY": float(rays["mu1_at_BY"][i]),
                "psi_min": float(rays["psi_min_at_BY"][i]),
                "direction": dirs[i].tolist(),
            }
            for i in idx_by_desc
        ],
        "top_lam_crit": [
            {
                "lam_BY": float(lby[i]),
                "lam_crit": float(lcr[i]),
                "ratio": float(rat[i]),
                "mu1_at_BY": float(rays["mu1_at_BY"][i]),
                "direction": dirs[i].tolist(),
            }
            for i in idx_cr_desc
        ],
    }


def _generate_adversarial_directions(d_dim: int, n_random: int, seed: int) -> np.ndarray:
    """Generate axis rays + structured subspaces (pure E, pure B, equal E+B, j=3) + Haar-random rays."""
    rng = np.random.default_rng(seed)
    blocks = []
    # All signed coordinate axes (+-e_alpha)
    eye = np.eye(d_dim, dtype=np.float64)
    blocks.append(eye)
    blocks.append(-eye)
    # Structured slices
    if d_dim >= 10:
        # Pure j=2 electric (5D), pure j=2 magnetic (5D), balanced E+B (10D)
        for mask in (slice(0, 5), slice(5, 10)):
            z = np.zeros((20, d_dim))
            z[:, mask] = rng.normal(size=(20, 5))
            blocks.append(z)
    if d_dim == 24:
        # Pure j=3 electric (7D), pure j=3 magnetic (7D), balanced j=2 + j=3
        for mask in (slice(10, 17), slice(17, 24)):
            z = np.zeros((20, d_dim))
            z[:, mask] = rng.normal(size=(20, 7))
            blocks.append(z)
        z_bal = np.zeros((40, d_dim))
        a = rng.normal(size=(40, 10)); a /= np.linalg.norm(a, axis=-1, keepdims=True)
        b = rng.normal(size=(40, 14)); b /= np.linalg.norm(b, axis=-1, keepdims=True)
        z_bal[:, :10] = a / math.sqrt(2.0)
        z_bal[:, 10:] = b / math.sqrt(2.0)
        blocks.append(z_bal)
    # Uniform Haar-random directions on S^{d-1}
    rand = rng.normal(size=(n_random, d_dim))
    blocks.append(rand)
    all_d = np.vstack(blocks)
    all_d /= np.linalg.norm(all_d, axis=-1, keepdims=True)
    return all_d


def run_mixed_qp_campaign(solver: CavityLichnerowiczSolver, extremal_q_10d: np.ndarray,
                          extremal_q_24d: np.ndarray) -> dict[str, Any]:
    """Exact mixed (q, p) Dirichlet York + nonlinear Lichnerowicz check."""
    t0 = time.perf_counter()
    # Moderate-Nb York basis on the SAME quadrature grid for fast exact 3*Nb x 3*Nb vector solve
    york_basis = build_3d_ball_basis(
        D_max=min(8, solver.basis_meta["D_max"]),
        Qr=solver.basis_meta["quad"][0],
        Qth=solver.basis_meta["quad"][1],
        Qph=solver.basis_meta["quad"][2],
        L_cap=min(8, solver.basis_meta["L_cap"]),
    )
    rng = np.random.default_rng(777)

    # 1. q = 0 momentum coercivity & |p|^{1/4} scaling across 5 multi-mode momentum rays
    yk0 = solver.solve_york_gram(np.zeros(solver.M), n_modes_sub=10, york_basis=york_basis)
    G0_err = float(torch.max(torch.abs(yk0["G"] - torch.eye(10, device=solver.device))).item())
    p_dirs = rng.normal(size=(5, 10))
    p_dirs /= np.linalg.norm(p_dirs, axis=-1, keepdims=True)
    # Also include mode 0 (E2_m0) as ray 0:
    p_dirs[0] = np.eye(10)[0]

    q0_p_scaling = []
    for p_mag in (1.0, 5.0, 20.0, 100.0, 500.0, 2000.0, 20000.0, 200000.0, 2000000.0):
        res = solver.solve_mixed_qp(np.zeros(solver.M), p_mag * p_dirs[0], yk0, max_iter=50)
        q0_p_scaling.append({
            "p_norm": p_mag, "H_weak_vol": res["H_weak_vol"], "H_bdy": res["H_bdy"],
            "bdy_vol_rel_diff": res["bdy_vol_rel_diff"], "psi_max": res["psi_max"],
            "converged": res["converged"], "newton_iters": res["newton_iters"],
        })
    # Fit asymptotic large-|p| exponent on p_norm in {2e4, 2e5, 2e6}: expect ~0.25 (exact |p|^{1/4} law)!
    ps_hi = np.array([r["p_norm"] for r in q0_p_scaling[-3:]])
    hs_hi = np.array([r["H_weak_vol"] for r in q0_p_scaling[-3:]])
    p_exp_q0 = float(np.polyfit(np.log(ps_hi), np.log(hs_hi), 1)[0])

    # Find |p|_BY at q=0 for all 5 momentum directions
    p_by_q0 = []
    for idx in range(5):
        p_hat = p_dirs[idx]
        p_hi = 10.0
        while solver.solve_mixed_qp(np.zeros(solver.M), p_hi * p_hat, yk0)["H_weak_vol"] < H_BY_MAX:
            p_hi *= 2.0
        p_by = brentq(lambda s: solver.solve_mixed_qp(np.zeros(solver.M), s * p_hat, yk0)["H_weak_vol"] - H_BY_MAX,
                      0.0, p_hi, xtol=1e-6)
        at_p = solver.solve_mixed_qp(np.zeros(solver.M), p_by * p_hat, yk0)
        p_by_q0.append({"ray": idx, "p_BY": float(p_by), "H_weak_vol": at_p["H_weak_vol"],
                        "bdy_vol_rel_diff": at_p["bdy_vol_rel_diff"], "psi_max": at_p["psi_max"]})

    # 2. Nonzero q (generic multi-mode + extremal adversarial 10D & 24D q at 50% and 90% of lam_BY!)
    q_generic = np.zeros(solver.M)
    g10 = rng.normal(size=10); g10 /= np.linalg.norm(g10)
    q_generic[:10] = 0.8 * g10

    q_cases = [
        ("generic_multimode_10D", q_generic),
        ("extremal_10D_50pct", 0.50 * extremal_q_10d),
        ("extremal_10D_90pct", 0.90 * extremal_q_10d),
        ("extremal_24D_50pct", 0.50 * extremal_q_24d),
        ("extremal_24D_90pct", 0.90 * extremal_q_24d),
    ]
    mixed_cases = []
    any_monotonicity_violation = False
    for cname, qv in q_cases:
        yk = solver.solve_york_gram(qv, n_modes_sub=10, york_basis=york_basis)
        # Test 3 distinct momentum directions at moderate & large |p|, plus exact |p|_BY!
        p_hat = p_dirs[1]
        r_p0 = solver.solve_mixed_qp(qv, np.zeros(10), yk)
        r_p_small = solver.solve_mixed_qp(qv, 2.0 * p_hat, yk)
        r_p_big = solver.solve_mixed_qp(qv, 100.0 * p_hat, yk)
        r_p_huge = solver.solve_mixed_qp(qv, 1000.0 * p_hat, yk)
        # Check strict monotonicity across 8 random momentum directions at |p|=5.0:
        mono_deltas = []
        for k_dir in range(8):
            ph = rng.normal(size=10); ph /= np.linalg.norm(ph)
            rk = solver.solve_mixed_qp(qv, 5.0 * ph, yk)
            delta = rk["H_weak_vol"] - r_p0["H_weak_vol"]
            mono_deltas.append(delta)
            if delta <= 0.0:
                any_monotonicity_violation = True
        # Find exact |p|_BY along p_hat if H(q, 0) < 16 pi
        p_by_val = 0.0
        if r_p0["H_weak_vol"] < H_BY_MAX:
            p_hi = 5.0
            while solver.solve_mixed_qp(qv, p_hi * p_hat, yk)["H_weak_vol"] < H_BY_MAX:
                p_hi *= 2.0
                if p_hi > 1e6:
                    break
            p_by_val = float(brentq(
                lambda s: solver.solve_mixed_qp(qv, s * p_hat, yk)["H_weak_vol"] - H_BY_MAX,
                0.0, p_hi, xtol=1e-5,
            ))
        p_exp_q = float(math.log(r_p_huge["H_weak_vol"] / r_p_big["H_weak_vol"]) / math.log(10.0))
        mixed_cases.append({
            "case": cname,
            "q_norm": float(np.linalg.norm(qv)),
            "mu1": r_p0["mu1"],
            "H_q_0": r_p0["H_weak_vol"],
            "york_gram_min_eig": yk["g_min"],
            "york_gram_max_eig": yk["g_max"],
            "york_gram_cond": yk["cond_G"],
            "york_orth_res": yk["york_orth_res"],
            "min_H_increase_at_p5": float(min(mono_deltas)),
            "p_BY_along_phat": p_by_val,
            "H_at_p2": r_p_small["H_weak_vol"],
            "H_at_p100": r_p_big["H_weak_vol"],
            "H_at_p1000": r_p_huge["H_weak_vol"],
            "large_p_exponent": p_exp_q,
            "all_converged": bool(r_p0["converged"] and r_p_small["converged"] and r_p_big["converged"] and r_p_huge["converged"]),
        })

    return {
        "q0_gram_identity_err": G0_err,
        "q0_large_p_exponent": p_exp_q0,
        "q0_p_scaling": q0_p_scaling,
        "q0_p_BY_rays": p_by_q0,
        "mixed_cases": mixed_cases,
        "any_monotonicity_violation": any_monotonicity_violation,
        "all_york_gram_spd": all(c["york_gram_min_eig"] > 0.0 for c in mixed_cases),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def execute_full_b1_campaign(device: str = "cuda", n_random_10d: int = 1000, n_random_24d: int = 1000,
                             n_opt_restarts: int = 32, n_opt_steps: int = 60,
                             fine_D: int = 18, fine_L: int = 14, seed: int = 20261129) -> dict[str, Any]:
    """Run the full 5-campaign B1-GPU adversarial compactness falsification suite."""
    t_total = time.perf_counter()
    gpu_name = torch.cuda.get_device_name(0) if (device == "cuda" and torch.cuda.is_available()) else "CPU"
    print(f"[B1-GPU] Starting on device={device} ({gpu_name}), torch={torch.__version__}", flush=True)

    # 1. Build search-resolution 3D solver (D=12, L_cap=10, Nb=407, Nq=9504)
    t0 = time.perf_counter()
    basis_search = build_3d_ball_basis(D_max=12, Qr=22, Qth=18, Qph=24, L_cap=10)
    modes_search = build_dirichlet_tt_modes(basis_search["pts"], basis_search["W"], include_j3=True)
    solver = CavityLichnerowiczSolver(basis_search, modes_search, device=device)
    print(f"[B1-GPU] Search solver built in {time.perf_counter()-t0:.2f}s (Nb={solver.Nb}, Nq={solver.Nq}, M={solver.M})", flush=True)

    val_search = validate_single_modes(solver, label="search_D12_L10")
    print(f"[B1-GPU] Search validation: max_lam_BY_err(uf)={val_search['max_rel_err_lam_BY_vs_ultrafine']:.2e}, "
          f"grad_H_err={val_search['grad_H_rel_err']:.2e}, grad_mu_err={val_search['grad_mu_rel_err']:.2e}", flush=True)

    # 2. Campaign 1: 10D (j=2: 5 E2 + 5 B2) random + axis + structured ray sweep
    t1 = time.perf_counter()
    dirs_10d = _generate_adversarial_directions(10, n_random_10d, seed=seed)
    rays_10d = solver.find_rays_batched(dirs_10d, batch_size=32 if device == "cuda" else 8, n_bisect=20)
    sum_10d = _summarize_ray_distribution(rays_10d, top_k=5)
    t_c1 = round(time.perf_counter() - t1, 3)
    print(f"[B1-GPU] Campaign 1 (10D j=2, {len(dirs_10d)} rays) in {t_c1}s: "
          f"max lam_BY={sum_10d['lam_BY_stats']['max']:.6f}, max lam_crit={sum_10d['lam_crit_stats']['max']:.6f}, "
          f"escaped_BY={sum_10d['n_escaped_BY']}, escaped_crit={sum_10d['n_escaped_crit']}", flush=True)

    # 3. Campaign 2: 24D (j=2 + j=3) random + axis + structured ray sweep
    t2 = time.perf_counter()
    dirs_24d = _generate_adversarial_directions(24, n_random_24d, seed=seed + 1)
    rays_24d = solver.find_rays_batched(dirs_24d, batch_size=32 if device == "cuda" else 8, n_bisect=20)
    sum_24d = _summarize_ray_distribution(rays_24d, top_k=5)
    t_c2 = round(time.perf_counter() - t2, 3)
    print(f"[B1-GPU] Campaign 2 (24D j=2+3, {len(dirs_24d)} rays) in {t_c2}s: "
          f"max lam_BY={sum_24d['lam_BY_stats']['max']:.6f}, max lam_crit={sum_24d['lam_crit_stats']['max']:.6f}, "
          f"escaped_BY={sum_24d['n_escaped_BY']}, escaped_crit={sum_24d['n_escaped_crit']}", flush=True)

    # 4. Campaign 3: Batched Riemannian Adversarial Gradient Optimization (10D and 24D)
    t3 = time.perf_counter()
    rng_opt = np.random.default_rng(seed + 2)
    def _seed_restarts(rays_dict: dict[str, Any], d_dim: int, key: str, n_tot: int) -> np.ndarray:
        n_top = min(n_tot // 2, len(rays_dict[key]))
        top_idx = np.argsort(-rays_dict[key])[:n_top]
        top_d = rays_dict["directions"][top_idx]
        # Add small perturbations + fresh random directions
        pert = top_d[:n_top // 2] + 0.15 * rng_opt.normal(size=(n_top // 2, d_dim))
        rem = n_tot - len(top_d) - len(pert)
        fresh = rng_opt.normal(size=(max(0, rem), d_dim))
        arr = np.vstack([top_d, pert, fresh])[:n_tot]
        arr /= np.linalg.norm(arr, axis=-1, keepdims=True)
        return arr

    opt_results: dict[str, Any] = {}
    for space_name, d_dim, base_rays in (("10D_j2", 10, rays_10d), ("24D_j2_j3", 24, rays_24d)):
        opt_results[space_name] = {}
        for obj, seed_key in (("max_lam_BY", "lam_BY"), ("min_H_over_norm", "lam_BY"), ("max_lam_crit", "lam_crit")):
            init_d = _seed_restarts(base_rays, d_dim, seed_key, n_opt_restarts)
            ores = solver.adversarial_optimize_sphere(init_d, objective=obj, n_steps=n_opt_steps, lr=0.08)
            fr_sum = _summarize_ray_distribution(ores["final_rays"], top_k=3)
            opt_results[space_name][obj] = {
                "n_restarts": ores["n_restarts"],
                "n_steps": ores["n_steps"],
                "history": ores["history"],
                "best_slope_info": ores["best_slope_info"],
                "summary": fr_sum,
            }
            print(f"[B1-GPU] Opt {space_name}/{obj}: max lam_BY={fr_sum['lam_BY_stats']['max']:.6f}, "
                  f"max lam_crit={fr_sum['lam_crit_stats']['max']:.6f}, "
                  f"escaped_BY={fr_sum['n_escaped_BY']}, escaped_crit={fr_sum['n_escaped_crit']}", flush=True)
    t_c3 = round(time.perf_counter() - t3, 3)

    # Collect extremal candidate directions (padded to 24D) for fine-grid verification!
    def _pad24(vec: list[float]) -> np.ndarray:
        a = np.zeros(24, dtype=np.float64)
        a[:len(vec)] = vec
        return a / np.linalg.norm(a)

    ext_10_by_rec = max(
        [sum_10d["top_lam_BY"][0], opt_results["10D_j2"]["max_lam_BY"]["summary"]["top_lam_BY"][0]],
        key=lambda r: r["lam_BY"],
    )
    ext_10_cr_rec = max(
        [sum_10d["top_lam_crit"][0], opt_results["10D_j2"]["max_lam_crit"]["summary"]["top_lam_crit"][0]],
        key=lambda r: r["lam_crit"],
    )
    ext_24_by_rec = max(
        [sum_24d["top_lam_BY"][0], opt_results["24D_j2_j3"]["max_lam_BY"]["summary"]["top_lam_BY"][0]],
        key=lambda r: r["lam_BY"],
    )
    ext_24_cr_rec = max(
        [sum_24d["top_lam_crit"][0], opt_results["24D_j2_j3"]["max_lam_crit"]["summary"]["top_lam_crit"][0]],
        key=lambda r: r["lam_crit"],
    )

    # 5. Campaign 4: Fine-grid (D=18, L_cap=14) single-mode validation + extremal candidate re-verification!
    t4 = time.perf_counter()
    Qr_f, Qth_f, Qph_f = max(32, fine_D + 14), max(24, fine_L + 10), 2 * fine_L + 4
    basis_fine = build_3d_ball_basis(D_max=fine_D, Qr=Qr_f, Qth=Qth_f, Qph=Qph_f, L_cap=fine_L)
    modes_fine = build_dirichlet_tt_modes(basis_fine["pts"], basis_fine["W"], include_j3=True)
    solver_fine = CavityLichnerowiczSolver(basis_fine, modes_fine, device=device)
    print(f"[B1-GPU] Fine solver built (Nb={solver_fine.Nb}, Nq={solver_fine.Nq}) in {time.perf_counter()-t4:.2f}s", flush=True)

    val_fine = validate_single_modes(solver_fine, label=f"fine_D{fine_D}_L{fine_L}")
    print(f"[B1-GPU] Fine validation: max_lam_BY_err(uf)={val_fine['max_rel_err_lam_BY_vs_ultrafine']:.2e}, "
          f"max_lam_crit_err={val_fine['max_rel_err_lam_crit']:.2e}", flush=True)

    ext_names = ["ext_10D_max_BY", "ext_10D_max_crit", "ext_24D_max_BY", "ext_24D_max_crit"]
    ext_dirs = np.stack([
        _pad24(ext_10_by_rec["direction"]),
        _pad24(ext_10_cr_rec["direction"]),
        _pad24(ext_24_by_rec["direction"]),
        _pad24(ext_24_cr_rec["direction"]),
    ], axis=0)
    fine_ext_rays = solver_fine.find_rays_batched(ext_dirs, batch_size=4, n_bisect=26)
    fine_extremals = {}
    for idx, nm in enumerate(ext_names):
        fine_extremals[nm] = {
            "lam_BY_fine": float(fine_ext_rays["lam_BY"][idx]),
            "lam_crit_fine": float(fine_ext_rays["lam_crit"][idx]),
            "ratio_fine": float(fine_ext_rays["ratio_BY_over_crit"][idx]),
            "mu1_at_BY_fine": float(fine_ext_rays["mu1_at_BY"][idx]),
            "psi_min_at_BY_fine": float(fine_ext_rays["psi_min_at_BY"][idx]),
            "bdy_weak_rel_at_BY_fine": float(fine_ext_rays["bdy_weak_rel_at_BY"][idx]),
            "escaped_BY": bool(fine_ext_rays["escaped_BY"][idx]),
            "escaped_crit": bool(fine_ext_rays["escaped_crit"][idx]),
            "direction_24d": ext_dirs[idx].tolist(),
        }
        print(f"[B1-GPU] Fine {nm}: lam_BY={fine_extremals[nm]['lam_BY_fine']:.6f}, "
              f"lam_crit={fine_extremals[nm]['lam_crit_fine']:.6f}, "
              f"ratio={fine_extremals[nm]['ratio_fine']:.5f}, bdy-wk={fine_extremals[nm]['bdy_weak_rel_at_BY_fine']:.2e}", flush=True)
    t_c4 = round(time.perf_counter() - t4, 3)

    # 6. Campaign 5: Mixed (q, p) exact Dirichlet York + nonlinear Lichnerowicz check!
    ext_q10 = fine_extremals["ext_10D_max_BY"]["lam_BY_fine"] * ext_dirs[0]
    ext_q24 = fine_extremals["ext_24D_max_BY"]["lam_BY_fine"] * ext_dirs[2]
    mixed_qp = run_mixed_qp_campaign(solver, ext_q10, ext_q24)
    print(f"[B1-GPU] Campaign 5 mixed (q,p) in {mixed_qp['elapsed_sec']}s: "
          f"q0_p_exp={mixed_qp['q0_large_p_exponent']:.4f}, mono_viol={mixed_qp['any_monotonicity_violation']}, "
          f"all_G_spd={mixed_qp['all_york_gram_spd']}", flush=True)

    # Final PASS / FALSIFY verdict
    total_escaped_BY = (
        sum_10d["n_escaped_BY"] + sum_24d["n_escaped_BY"]
        + sum(opt_results[sp][ob]["summary"]["n_escaped_BY"] for sp in opt_results for ob in opt_results[sp])
        + sum(int(v["escaped_BY"]) for v in fine_extremals.values())
    )
    total_escaped_crit = (
        sum_10d["n_escaped_crit"] + sum_24d["n_escaped_crit"]
        + sum(opt_results[sp][ob]["summary"]["n_escaped_crit"] for sp in opt_results for ob in opt_results[sp])
        + sum(int(v["escaped_crit"]) for v in fine_extremals.values())
    )
    verdict = "PASS" if (
        total_escaped_BY == 0
        and total_escaped_crit == 0
        and (not mixed_qp["any_monotonicity_violation"])
        and mixed_qp["all_york_gram_spd"]
    ) else "FALSIFY"

    return {
        "schema": "b1-gpu-cavity-adversarial-v1",
        "verdict": verdict,
        "device": device,
        "gpu_name": gpu_name,
        "torch_version": torch.__version__,
        "platform": platform.platform(),
        "H_BY_max": H_BY_MAX,
        "seed": seed,
        "validation_search": val_search,
        "validation_fine": val_fine,
        "campaign1_10D_random": {**sum_10d, "elapsed_sec": t_c1},
        "campaign2_24D_random": {**sum_24d, "elapsed_sec": t_c2},
        "campaign3_adversarial_opt": {**opt_results, "elapsed_sec": t_c3},
        "campaign4_fine_extremals": {"extremals": fine_extremals, "elapsed_sec": t_c4},
        "campaign5_mixed_qp": mixed_qp,
        "summary": {
            "verdict": verdict,
            "total_rays_evaluated": int(
                sum_10d["n_rays"] + sum_24d["n_rays"]
                + sum(opt_results[sp][ob]["summary"]["n_rays"] for sp in opt_results for ob in opt_results[sp])
            ),
            "total_escaped_BY": int(total_escaped_BY),
            "total_escaped_crit": int(total_escaped_crit),
            "global_max_lam_BY_10D_fine": fine_extremals["ext_10D_max_BY"]["lam_BY_fine"],
            "global_max_lam_crit_10D_fine": fine_extremals["ext_10D_max_crit"]["lam_crit_fine"],
            "global_max_lam_BY_24D_fine": fine_extremals["ext_24D_max_BY"]["lam_BY_fine"],
            "global_max_lam_crit_24D_fine": fine_extremals["ext_24D_max_crit"]["lam_crit_fine"],
            "min_H_over_norm_10D": opt_results["10D_j2"]["min_H_over_norm"]["best_slope_info"].get("H_over_norm"),
            "min_H_over_norm_24D": opt_results["24D_j2_j3"]["min_H_over_norm"]["best_slope_info"].get("H_over_norm"),
            "mixed_qp_monotonicity_ok": not mixed_qp["any_monotonicity_violation"],
            "mixed_qp_all_york_gram_spd": mixed_qp["all_york_gram_spd"],
            "q0_large_p_exponent": mixed_qp["q0_large_p_exponent"],
            "total_elapsed_sec": round(time.perf_counter() - t_total, 3),
        },
    }


def run_local_smoke() -> dict[str, Any]:
    """Fast local CPU smoke test validating single-mode values + small multi-mode + mixed (q,p)."""
    t0 = time.perf_counter()
    basis = build_3d_ball_basis(D_max=12, Qr=22, Qth=18, Qph=24, L_cap=10)
    modes = build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=True)
    solver = CavityLichnerowiczSolver(basis, modes, device="cpu")
    print(f"[smoke] built basis Nb={solver.Nb}, Nq={solver.Nq}, M={solver.M} in {time.perf_counter()-t0:.2f}s", flush=True)
    val = validate_single_modes(solver, label="local_smoke_D12_L10", n_bisect=20)
    print(f"[smoke] single-mode validated in {val['elapsed_sec']}s: max_lam_BY_err(uf)={val['max_rel_err_lam_BY_vs_ultrafine']:.2e}, "
          f"grad_H_err={val['grad_H_rel_err']:.2e}, grad_mu_err={val['grad_mu_rel_err']:.2e}", flush=True)

    # Small multi-mode ray smoke (4 rays in 24D) + 2-step adversarial gradient check + mixed (q,p) check
    rng = np.random.default_rng(42)
    dirs = rng.normal(size=(4, 24))
    dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
    rays = solver.find_rays_batched(dirs, batch_size=4, n_bisect=12)
    print(f"[smoke] 4 random 24D rays done at t={time.perf_counter()-t0:.1f}s, max lam_BY={np.max(rays['lam_BY']):.5f}", flush=True)
    opt_smoke = solver.adversarial_optimize_sphere(
        dirs[:2], objective="max_lam_BY", n_steps=2, lr=0.06, init_bisect=10, final_bisect=10
    )
    print(f"[smoke] adversarial opt smoke done at t={time.perf_counter()-t0:.1f}s", flush=True)

    york_b = build_3d_ball_basis(D_max=6, Qr=22, Qth=18, Qph=24, L_cap=6)
    qv = np.zeros(24); qv[0] = 0.5; qv[5] = -0.3; qv[10] = 0.2
    yk = solver.solve_york_gram(qv, n_modes_sub=10, york_basis=york_b)
    p0 = solver.solve_mixed_qp(qv, np.zeros(10), yk)
    p5 = solver.solve_mixed_qp(qv, np.array([3.0] + [0.0] * 9), yk)
    print(f"[smoke] mixed (q,p) done at t={time.perf_counter()-t0:.1f}s: H(q,0)={p0['H_weak_vol']:.4f} -> H(q,p)={p5['H_weak_vol']:.4f}", flush=True)
    return {
        "mode": "local_smoke",
        "validation": val,
        "multimode_smoke": _summarize_ray_distribution(rays, top_k=2),
        "opt_smoke_max_lam_BY": float(np.max(opt_smoke["final_rays"]["lam_BY"])),
        "mixed_qp_smoke": {
            "york_g_min": yk["g_min"], "york_cond": yk["cond_G"], "york_orth_res": yk["york_orth_res"],
            "H_p0": p0["H_weak_vol"], "H_p3": p5["H_weak_vol"],
            "strictly_increased": p5["H_weak_vol"] > p0["H_weak_vol"],
            "converged": p5["converged"],
        },
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _pure_py_generate_directions(d_dim: int, n_random: int, seed: int) -> list[list[float]]:
    """Pure-stdlib (zero numpy) deterministic generator of axis + structured + Haar-random unit vectors."""
    import random
    rng = random.Random(seed)
    vecs: list[list[float]] = []

    def _norm(v: list[float]) -> list[float]:
        nrm = math.sqrt(sum(x * x for x in v))
        return [x / nrm for x in v]

    # Signed coordinate axes (+-e_a)
    for i in range(d_dim):
        vp = [0.0] * d_dim; vp[i] = 1.0; vecs.append(vp)
        vm = [0.0] * d_dim; vm[i] = -1.0; vecs.append(vm)
    # Structured subspaces
    if d_dim >= 10:
        for lo, hi in ((0, 5), (5, 10)):
            for _ in range(20):
                v = [0.0] * d_dim
                for k in range(lo, hi):
                    v[k] = rng.gauss(0.0, 1.0)
                vecs.append(_norm(v))
    if d_dim == 24:
        for lo, hi in ((10, 17), (17, 24)):
            for _ in range(20):
                v = [0.0] * d_dim
                for k in range(lo, hi):
                    v[k] = rng.gauss(0.0, 1.0)
                vecs.append(_norm(v))
        for _ in range(40):
            a = _norm([rng.gauss(0.0, 1.0) for _ in range(10)])
            b = _norm([rng.gauss(0.0, 1.0) for _ in range(14)])
            s2 = 1.0 / math.sqrt(2.0)
            vecs.append([x * s2 for x in a] + [x * s2 for x in b])
    # Haar-random unit directions on S^{d-1}
    for _ in range(n_random):
        vecs.append(_norm([rng.gauss(0.0, 1.0) for _ in range(d_dim)]))
    return vecs


def _pure_py_percentile(vals: list[float], pct: float) -> float:
    s = sorted(vals)
    if not s:
        return 0.0
    pos = (pct / 100.0) * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = min(len(s) - 1, lo + 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def _pure_py_merge_ray_shards(shards: list[dict[str, Any]], top_k: int = 5) -> dict[str, Any]:
    dirs, lby, lcr, rat, muby, pmin, eby, ecr = [], [], [], [], [], [], [], []
    gpu_names = set()
    wall_sum = 0.0
    for sh in shards:
        gpu_names.add(sh["gpu_name"])
        wall_sum += sh["elapsed_sec"]
        dirs.extend(sh["directions"])
        lby.extend(sh["lam_BY"])
        lcr.extend(sh["lam_crit"])
        rat.extend(sh["ratio_BY_over_crit"])
        muby.extend(sh["mu1_at_BY"])
        pmin.extend(sh["psi_min_at_BY"])
        eby.extend(sh["escaped_BY"])
        ecr.extend(sh["escaped_crit"])
    idx_by = sorted(range(len(lby)), key=lambda i: -lby[i])[:top_k]
    idx_cr = sorted(range(len(lcr)), key=lambda i: -lcr[i])[:top_k]
    return {
        "n_rays": len(lby),
        "n_escaped_BY": sum(int(bool(x)) for x in eby),
        "n_escaped_crit": sum(int(bool(x)) for x in ecr),
        "gpu_names": sorted(gpu_names),
        "sum_gpu_sec": round(wall_sum, 3),
        "lam_BY_stats": {
            "min": min(lby), "p50": _pure_py_percentile(lby, 50),
            "p95": _pure_py_percentile(lby, 95), "p99": _pure_py_percentile(lby, 99), "max": max(lby),
        },
        "lam_crit_stats": {
            "min": min(lcr), "p50": _pure_py_percentile(lcr, 50),
            "p95": _pure_py_percentile(lcr, 95), "p99": _pure_py_percentile(lcr, 99), "max": max(lcr),
        },
        "ratio_BY_over_crit_stats": {
            "min": min(rat), "p50": _pure_py_percentile(rat, 50), "max": max(rat),
        },
        "psi_min_global": min(x for x in pmin if not math.isnan(x)),
        "top_lam_BY": [
            {"lam_BY": lby[i], "lam_crit": lcr[i], "ratio": rat[i], "mu1_at_BY": muby[i],
             "psi_min": pmin[i], "direction": dirs[i]}
            for i in idx_by
        ],
        "top_lam_crit": [
            {"lam_BY": lby[i], "lam_crit": lcr[i], "ratio": rat[i], "mu1_at_BY": muby[i],
             "direction": dirs[i]}
            for i in idx_cr
        ],
        "_all_dirs": dirs, "_all_lby": lby, "_all_lcr": lcr,
    }


# =============================================================================
# 5. Modal GPU App & Parallel .map() Entrypoints (timeout=900 on every function!)
# =============================================================================
try:
    import modal
except ImportError:
    modal = None

if modal is not None and (
    any(k.startswith("MODAL_") for k in os.environ)
    or Path(sys.argv[0]).name == "modal"
    or "--modal" in sys.argv
):
    app = modal.App("cavity-compactness-adversarial-b1")
    image = (
        modal.Image.debian_slim(python_version="3.12")
        .uv_pip_install(
            "torch==2.7.0",
            "numpy==2.2.4",
            "scipy==1.15.2",
            extra_index_url="https://download.pytorch.org/whl/cu128",
        )
    )

    @app.function(
        image=image,
        gpu=["H100", "A100-80GB", "A100-40GB"],
        cpu=4.0,
        memory=32768,
        timeout=900,
    )
    def run_ray_shard_remote(payload: dict[str, Any]) -> str:
        t0 = time.perf_counter()
        shard_id = payload["shard_id"]
        dirs = np.asarray(payload["directions"], dtype=np.float64)
        n_bisect = int(payload.get("n_bisect", 20))
        gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
        basis = build_3d_ball_basis(D_max=12, Qr=22, Qth=18, Qph=24, L_cap=10)
        modes = build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=True)
        solver = CavityLichnerowiczSolver(basis, modes, device="cuda")
        rays = solver.find_rays_batched(dirs, batch_size=32, n_bisect=n_bisect)
        dt = round(time.perf_counter() - t0, 3)
        print(f"[shard {shard_id}] {len(dirs)} rays on {gpu_name} in {dt}s: "
              f"max lam_BY={float(np.max(rays['lam_BY'])):.6f}, max lam_crit={float(np.max(rays['lam_crit'])):.6f}, "
              f"esc_BY={int(np.sum(rays['escaped_BY']))}, esc_crit={int(np.sum(rays['escaped_crit']))}", flush=True)
        return json.dumps({
            "shard_id": shard_id,
            "gpu_name": gpu_name,
            "elapsed_sec": dt,
            "directions": rays["directions"].tolist(),
            "lam_BY": rays["lam_BY"].tolist(),
            "lam_crit": rays["lam_crit"].tolist(),
            "ratio_BY_over_crit": rays["ratio_BY_over_crit"].tolist(),
            "mu1_at_BY": rays["mu1_at_BY"].tolist(),
            "psi_min_at_BY": rays["psi_min_at_BY"].tolist(),
            "escaped_BY": rays["escaped_BY"].tolist(),
            "escaped_crit": rays["escaped_crit"].tolist(),
        })

    @app.function(
        image=image,
        gpu=["H100", "A100-80GB", "A100-40GB"],
        cpu=4.0,
        memory=32768,
        timeout=900,
    )
    def run_opt_job_remote(payload: dict[str, Any]) -> str:
        t0 = time.perf_counter()
        space_name = payload["space_name"]
        objective = payload["objective"]
        init_dirs = np.asarray(payload["init_dirs"], dtype=np.float64)
        n_steps = int(payload.get("n_steps", 60))
        gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
        basis = build_3d_ball_basis(D_max=12, Qr=22, Qth=18, Qph=24, L_cap=10)
        modes = build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=True)
        solver = CavityLichnerowiczSolver(basis, modes, device="cuda")
        ores = solver.adversarial_optimize_sphere(
            init_dirs, objective=objective, n_steps=n_steps, lr=0.08, init_bisect=18, final_bisect=22
        )
        fr_sum = _summarize_ray_distribution(ores["final_rays"], top_k=3)
        dt = round(time.perf_counter() - t0, 3)
        print(f"[opt {space_name}/{objective}] on {gpu_name} in {dt}s: "
              f"max lam_BY={fr_sum['lam_BY_stats']['max']:.6f}, max lam_crit={fr_sum['lam_crit_stats']['max']:.6f}, "
              f"esc_BY={fr_sum['n_escaped_BY']}, esc_crit={fr_sum['n_escaped_crit']}", flush=True)
        return json.dumps({
            "space_name": space_name,
            "objective": objective,
            "gpu_name": gpu_name,
            "elapsed_sec": dt,
            "n_restarts": ores["n_restarts"],
            "n_steps": ores["n_steps"],
            "history": ores["history"],
            "best_slope_info": ores["best_slope_info"],
            "summary": fr_sum,
        })

    @app.function(
        image=image,
        gpu=["H100", "A100-80GB", "A100-40GB"],
        cpu=4.0,
        memory=32768,
        timeout=900,
    )
    def run_fine_and_mixed_remote(payload: dict[str, Any]) -> str:
        t0 = time.perf_counter()
        ext_specs = payload["ext_specs"]
        fine_D = int(payload.get("fine_D", 20))
        fine_L = int(payload.get("fine_L", 16))
        gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
        print(f"[fine+mixed] Starting on {gpu_name}, fine D={fine_D}, L={fine_L}", flush=True)

        basis_search = build_3d_ball_basis(D_max=12, Qr=22, Qth=18, Qph=24, L_cap=10)
        modes_search = build_dirichlet_tt_modes(basis_search["pts"], basis_search["W"], include_j3=True)
        solver = CavityLichnerowiczSolver(basis_search, modes_search, device="cuda")
        val_search = validate_single_modes(solver, label="search_D12_L10", n_bisect=24)
        print(f"[fine+mixed] Search val: max_BY_err(uf)={val_search['max_rel_err_lam_BY_vs_ultrafine']:.2e}, "
              f"grad_H={val_search['grad_H_rel_err']:.2e}", flush=True)

        t_f = time.perf_counter()
        Qr_f, Qth_f, Qph_f = max(32, fine_D + 14), max(24, fine_L + 10), 2 * fine_L + 4
        basis_fine = build_3d_ball_basis(D_max=fine_D, Qr=Qr_f, Qth=Qth_f, Qph=Qph_f, L_cap=fine_L)
        modes_fine = build_dirichlet_tt_modes(basis_fine["pts"], basis_fine["W"], include_j3=True)
        solver_fine = CavityLichnerowiczSolver(basis_fine, modes_fine, device="cuda")
        val_fine = validate_single_modes(solver_fine, label=f"fine_D{fine_D}_L{fine_L}", n_bisect=24)
        print(f"[fine+mixed] Fine val (Nb={solver_fine.Nb}, Nq={solver_fine.Nq}): "
              f"max_BY_err(uf)={val_fine['max_rel_err_lam_BY_vs_ultrafine']:.2e}, "
              f"max_crit_err={val_fine['max_rel_err_lam_crit']:.2e}", flush=True)

        ext_names = list(ext_specs.keys())
        ext_dirs = np.stack([np.asarray(ext_specs[nm], dtype=np.float64) for nm in ext_names], axis=0)
        ext_dirs /= np.linalg.norm(ext_dirs, axis=-1, keepdims=True)
        fine_rays = solver_fine.find_rays_batched(ext_dirs, batch_size=4, n_bisect=24)
        fine_extremals = {}
        for idx, nm in enumerate(ext_names):
            fine_extremals[nm] = {
                "lam_BY_fine": float(fine_rays["lam_BY"][idx]),
                "lam_crit_fine": float(fine_rays["lam_crit"][idx]),
                "ratio_fine": float(fine_rays["ratio_BY_over_crit"][idx]),
                "mu1_at_BY_fine": float(fine_rays["mu1_at_BY"][idx]),
                "psi_min_at_BY_fine": float(fine_rays["psi_min_at_BY"][idx]),
                "bdy_weak_rel_at_BY_fine": float(fine_rays["bdy_weak_rel_at_BY"][idx]),
                "escaped_BY": bool(fine_rays["escaped_BY"][idx]),
                "escaped_crit": bool(fine_rays["escaped_crit"][idx]),
                "direction_24d": ext_dirs[idx].tolist(),
            }
            print(f"[fine+mixed] {nm}: lam_BY={fine_extremals[nm]['lam_BY_fine']:.6f}, "
                  f"lam_crit={fine_extremals[nm]['lam_crit_fine']:.6f}, "
                  f"ratio={fine_extremals[nm]['ratio_fine']:.5f}", flush=True)
        t_fine_el = round(time.perf_counter() - t_f, 3)

        # Release fine GPU tensors before mixed (q, p) campaign
        del solver_fine
        torch.cuda.empty_cache()

        ext_q10 = fine_extremals["ext_10D_max_BY"]["lam_BY_fine"] * ext_dirs[ext_names.index("ext_10D_max_BY")]
        ext_q24 = fine_extremals["ext_24D_max_BY"]["lam_BY_fine"] * ext_dirs[ext_names.index("ext_24D_max_BY")]
        mixed_qp = run_mixed_qp_campaign(solver, ext_q10, ext_q24)
        print(f"[fine+mixed] Mixed (q,p) done in {mixed_qp['elapsed_sec']}s: "
              f"q0_p_exp={mixed_qp['q0_large_p_exponent']:.4f}, mono_viol={mixed_qp['any_monotonicity_violation']}, "
              f"all_G_spd={mixed_qp['all_york_gram_spd']}", flush=True)
        return json.dumps({
            "gpu_name": str(gpu_name),
            "torch_version": str(torch.__version__),
            "platform": str(platform.platform()),
            "validation_search": val_search,
            "validation_fine": val_fine,
            "campaign4_fine_extremals": {"extremals": fine_extremals, "elapsed_sec": t_fine_el},
            "campaign5_mixed_qp": mixed_qp,
            "elapsed_sec": round(time.perf_counter() - t0, 3),
        })

    @app.local_entrypoint()
    def modal_main(
        mode: str = "gpu",
        n_random_10d: int = 1000,
        n_random_24d: int = 1000,
        n_opt_restarts: int = 32,
        n_opt_steps: int = 60,
        fine_d: int = 20,
        fine_l: int = 16,
        n_shards: int = 4,
        out_json: str = "",
    ):
        import random
        t_wall = time.perf_counter()
        out_dir = Path(__file__).resolve().parent
        target = Path(out_json) if out_json else (out_dir / "results_b1_gpu.json")
        if mode == "smoke":
            res = run_local_smoke()
            print(json.dumps(res["validation"], indent=2))
            return

        seed = 20261129
        dirs_10d = _pure_py_generate_directions(10, n_random_10d, seed=seed)
        dirs_24d = _pure_py_generate_directions(24, n_random_24d, seed=seed + 1)

        # Stage 1: Fan out 2*n_shards parallel GPU containers for all 10D + 24D rays!
        shard_jobs = []
        for label, dlist in (("10D", dirs_10d), ("24D", dirs_24d)):
            chunk = (len(dlist) + n_shards - 1) // n_shards
            for k in range(n_shards):
                sub = dlist[k * chunk : (k + 1) * chunk]
                if sub:
                    shard_jobs.append({"shard_id": f"{label}_{k+1}of{n_shards}", "directions": sub, "n_bisect": 20})

        print(f"[B1-GPU] Stage 1: fanning out {len(shard_jobs)} parallel GPU containers ({len(dirs_10d)} 10D + {len(dirs_24d)} 24D rays)...", flush=True)
        t_s1 = time.perf_counter()
        shard_out = [json.loads(s) for s in run_ray_shard_remote.map(shard_jobs)]
        dt_s1 = round(time.perf_counter() - t_s1, 3)
        shards_10 = [s for s in shard_out if s["shard_id"].startswith("10D_")]
        shards_24 = [s for s in shard_out if s["shard_id"].startswith("24D_")]
        sum_10d = _pure_py_merge_ray_shards(shards_10, top_k=5)
        sum_24d = _pure_py_merge_ray_shards(shards_24, top_k=5)
        print(f"[B1-GPU] Stage 1 done in {dt_s1}s wall: 10D max BY={sum_10d['lam_BY_stats']['max']:.5f} crit={sum_10d['lam_crit_stats']['max']:.5f} | "
              f"24D max BY={sum_24d['lam_BY_stats']['max']:.5f} crit={sum_24d['lam_crit_stats']['max']:.5f}", flush=True)

        # Stage 2: Fan out all 6 adversarial Riemannian optimizers in parallel across 6 GPU containers!
        rng_opt = random.Random(seed + 2)
        def _seed_restarts_py(merged: dict[str, Any], d_dim: int, key_vals: list[float], n_tot: int) -> list[list[float]]:
            dirs = merged["_all_dirs"]
            n_top = min(n_tot // 2, len(dirs))
            top_idx = sorted(range(len(dirs)), key=lambda i: -key_vals[i])[:n_top]
            out_v = [list(dirs[i]) for i in top_idx]
            for i in top_idx[: n_top // 2]:
                v = [x + 0.15 * rng_opt.gauss(0.0, 1.0) for x in dirs[i]]
                nrm = math.sqrt(sum(x * x for x in v))
                out_v.append([x / nrm for x in v])
            while len(out_v) < n_tot:
                v = [rng_opt.gauss(0.0, 1.0) for _ in range(d_dim)]
                nrm = math.sqrt(sum(x * x for x in v))
                out_v.append([x / nrm for x in v])
            return out_v[:n_tot]

        opt_jobs = []
        for space_name, d_dim, merged in (("10D_j2", 10, sum_10d), ("24D_j2_j3", 24, sum_24d)):
            for obj, kv in (("max_lam_BY", merged["_all_lby"]), ("min_H_over_norm", merged["_all_lby"]), ("max_lam_crit", merged["_all_lcr"])):
                opt_jobs.append({
                    "space_name": space_name, "objective": obj,
                    "init_dirs": _seed_restarts_py(merged, d_dim, kv, n_opt_restarts),
                    "n_steps": n_opt_steps,
                })
        print(f"[B1-GPU] Stage 2: fanning out {len(opt_jobs)} parallel adversarial GPU optimizers...", flush=True)
        t_s2 = time.perf_counter()
        opt_out = [json.loads(s) for s in run_opt_job_remote.map(opt_jobs)]
        dt_s2 = round(time.perf_counter() - t_s2, 3)
        opt_results: dict[str, Any] = {"10D_j2": {}, "24D_j2_j3": {}, "elapsed_wall_sec": dt_s2}
        for rec in opt_out:
            opt_results[rec["space_name"]][rec["objective"]] = rec
        print(f"[B1-GPU] Stage 2 done in {dt_s2}s wall.", flush=True)

        # Select global extremal directions AND hardest genuinely multi-mode (non-single-axis) + pure-j3 directions!
        def _pad24_py(vec: list[float]) -> list[float]:
            a = list(vec) + [0.0] * (24 - len(vec))
            nrm = math.sqrt(sum(x * x for x in a))
            return [x / nrm for x in a]

        def _hardest_multimode(merged: dict[str, Any], max_coord_cap: float = 0.85) -> list[float]:
            best_i = max(
                (i for i, d in enumerate(merged["_all_dirs"]) if max(abs(x) for x in d) <= max_coord_cap),
                key=lambda i: merged["_all_lby"][i],
            )
            return merged["_all_dirs"][best_i]

        def _hardest_pure_j3(merged24: dict[str, Any]) -> list[float]:
            best_i = max(
                (i for i, d in enumerate(merged24["_all_dirs"]) if sum(x * x for x in d[:10]) < 1e-12),
                key=lambda i: merged24["_all_lby"][i],
            )
            return merged24["_all_dirs"][best_i]

        ext_10_by = max([sum_10d["top_lam_BY"][0], opt_results["10D_j2"]["max_lam_BY"]["summary"]["top_lam_BY"][0]], key=lambda r: r["lam_BY"])
        ext_10_cr = max([sum_10d["top_lam_crit"][0], opt_results["10D_j2"]["max_lam_crit"]["summary"]["top_lam_crit"][0]], key=lambda r: r["lam_crit"])
        ext_24_by = max([sum_24d["top_lam_BY"][0], opt_results["24D_j2_j3"]["max_lam_BY"]["summary"]["top_lam_BY"][0]], key=lambda r: r["lam_BY"])
        ext_24_cr = max([sum_24d["top_lam_crit"][0], opt_results["24D_j2_j3"]["max_lam_crit"]["summary"]["top_lam_crit"][0]], key=lambda r: r["lam_crit"])

        ext_specs = {
            "ext_10D_max_BY": _pad24_py(ext_10_by["direction"]),
            "ext_10D_max_crit": _pad24_py(ext_10_cr["direction"]),
            "ext_24D_max_BY": _pad24_py(ext_24_by["direction"]),
            "ext_24D_max_crit": _pad24_py(ext_24_cr["direction"]),
            "ext_10D_multimode_max_BY": _pad24_py(_hardest_multimode(sum_10d)),
            "ext_24D_multimode_max_BY": _pad24_py(_hardest_multimode(sum_24d)),
            "ext_pure_j3_max_BY": _pad24_py(_hardest_pure_j3(sum_24d)),
        }

        print(f"[B1-GPU] Stage 3: fine D={fine_d}, L={fine_l} validation + 7 extremal re-verifications + mixed (q,p)...", flush=True)
        t_s3 = time.perf_counter()
        fm = json.loads(run_fine_and_mixed_remote.remote({"ext_specs": ext_specs, "fine_D": fine_d, "fine_L": fine_l}))
        dt_s3 = round(time.perf_counter() - t_s3, 3)

        # Strip huge raw arrays from sum_10d / sum_24d before JSON export
        for s in (sum_10d, sum_24d):
            for k in ("_all_dirs", "_all_lby", "_all_lcr"):
                s.pop(k, None)

        fine_ext = fm["campaign4_fine_extremals"]["extremals"]
        mixed_qp = fm["campaign5_mixed_qp"]
        total_escaped_BY = (
            sum_10d["n_escaped_BY"] + sum_24d["n_escaped_BY"]
            + sum(r["summary"]["n_escaped_BY"] for r in opt_out)
            + sum(int(v["escaped_BY"]) for v in fine_ext.values())
        )
        total_escaped_crit = (
            sum_10d["n_escaped_crit"] + sum_24d["n_escaped_crit"]
            + sum(r["summary"]["n_escaped_crit"] for r in opt_out)
            + sum(int(v["escaped_crit"]) for v in fine_ext.values())
        )
        verdict = "PASS" if (
            total_escaped_BY == 0
            and total_escaped_crit == 0
            and (not mixed_qp["any_monotonicity_violation"])
            and mixed_qp["all_york_gram_spd"]
        ) else "FALSIFY"

        res = {
            "schema": "b1-gpu-cavity-adversarial-v1",
            "verdict": verdict,
            "device": "cuda",
            "gpu_name": fm["gpu_name"],
            "torch_version": fm["torch_version"],
            "platform": fm["platform"],
            "H_BY_max": H_BY_MAX,
            "seed": seed,
            "modal_parallel_stages": {
                "stage1_ray_shards": len(shard_jobs), "stage1_wall_sec": dt_s1,
                "stage2_opt_containers": len(opt_jobs), "stage2_wall_sec": dt_s2,
                "stage3_fine_mixed_wall_sec": dt_s3,
            },
            "validation_search": fm["validation_search"],
            "validation_fine": fm["validation_fine"],
            "campaign1_10D_random": {**sum_10d, "elapsed_wall_sec": dt_s1},
            "campaign2_24D_random": {**sum_24d, "elapsed_wall_sec": dt_s1},
            "campaign3_adversarial_opt": opt_results,
            "campaign4_fine_extremals": fm["campaign4_fine_extremals"],
            "campaign5_mixed_qp": mixed_qp,
            "summary": {
                "verdict": verdict,
                "total_rays_evaluated": int(sum_10d["n_rays"] + sum_24d["n_rays"] + sum(r["summary"]["n_rays"] for r in opt_out)),
                "total_escaped_BY": int(total_escaped_BY),
                "total_escaped_crit": int(total_escaped_crit),
                "global_max_lam_BY_10D_fine": fine_ext["ext_10D_max_BY"]["lam_BY_fine"],
                "global_max_lam_crit_10D_fine": fine_ext["ext_10D_max_crit"]["lam_crit_fine"],
                "global_max_lam_BY_24D_fine": fine_ext["ext_24D_max_BY"]["lam_BY_fine"],
                "global_max_lam_crit_24D_fine": fine_ext["ext_24D_max_crit"]["lam_crit_fine"],
                "min_H_over_norm_10D": opt_results["10D_j2"]["min_H_over_norm"]["best_slope_info"].get("H_over_norm"),
                "min_H_over_norm_24D": opt_results["24D_j2_j3"]["min_H_over_norm"]["best_slope_info"].get("H_over_norm"),
                "mixed_qp_monotonicity_ok": not mixed_qp["any_monotonicity_violation"],
                "mixed_qp_all_york_gram_spd": mixed_qp["all_york_gram_spd"],
                "q0_large_p_exponent": mixed_qp["q0_large_p_exponent"],
                "total_elapsed_sec": round(time.perf_counter() - t_wall, 3),
            },
        }
        target.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(f"[B1-GPU] Wrote {target} in {res['summary']['total_elapsed_sec']}s wall!", flush=True)
        print(json.dumps(res["summary"], indent=2), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="B1-GPU multi-mode Brown-York cavity compactness falsification.")
    ap.add_argument("--mode", choices=("smoke", "cpu-fallback"), default="smoke")
    ap.add_argument("--modal", action="store_true", help="Launch Modal GPU campaign cleanly via modal CLI.")
    ap.add_argument("--out", default="")
    ap.add_argument("--overwrite-archive", action="store_true", help="Allow overwriting archived results_b1_gpu.json.")
    args = ap.parse_args()
    out_dir = Path(__file__).resolve().parent
    if args.modal:
        if modal is None:
            raise RuntimeError("Modal client requested via --modal, but modal is not installed.")
        import subprocess
        subprocess.run(["modal", "run", str(Path(__file__).resolve()), "--mode", "gpu"], check=True)
    elif args.mode == "smoke":
        res = run_local_smoke()
        print(json.dumps(res, indent=2))
        if args.out:
            target = Path(args.out)
            if target.resolve() == (out_dir / "results_b1_gpu.json").resolve() and not args.overwrite_archive:
                raise SystemExit("Refusing to overwrite archived GPU fixture results_b1_gpu.json without --overwrite-archive.")
            target.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    else:
        res = execute_full_b1_campaign(
            device="cpu", n_random_10d=120, n_random_24d=120,
            n_opt_restarts=8, n_opt_steps=20, fine_D=16, fine_L=12,
        )
        target = Path(args.out) if args.out else (out_dir / "results_b1_cpu_local.json")
        if target.resolve() == (out_dir / "results_b1_gpu.json").resolve() and not args.overwrite_archive:
            raise SystemExit("Refusing to overwrite archived GPU fixture results_b1_gpu.json without --overwrite-archive.")
        target.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(res["summary"], indent=2))
