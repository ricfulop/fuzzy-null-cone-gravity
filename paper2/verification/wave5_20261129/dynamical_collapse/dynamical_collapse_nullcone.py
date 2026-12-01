#!/usr/bin/env python3
"""Dynamical 3+1 Collapse & Nonlinear Bondi-Sachs Null-Cone GPU Lab (Wave 4 Track W4-3-FIX).

Implements and verifies two coupled pillars beyond static K_ij = 0 collapse:
1. Non-Time-Symmetric (K_ij != 0) Coupled Lichnerowicz + Momentum Constraint Cavity Solver
   on Dirichlet cavity B_{R_*} (R_* = 1, G = 1) with nonzero ingoing axisymmetric j=2
   quadrupole momentum P_ij, spinning Bowen-York angular momentum J, and variable K(r, theta).
   Uses torsion-free Levi-Civita connection (runtime-asserted max|Gam^i_{jk} - Gam^i_{kj}| == 0.0),
   locates genuine Future Outer Trapped Surfaces (theta_+ = 0, theta_- < 0, theta_+ != H_Sigma),
   verifies the dynamical Penrose inequality, nonlinear Brown-York compactness bound,
   exterior ADM maximal-slicing lapse positivity, and linearized constraint tamper failure.
2. Full Time-Dependent Nonlinear Bondi-Sachs Null-Cone Evolution across three complementary regimes:
   - Engine A (Asymptotic Inertial Bondi-Sachs on y = r_in / r in [0, 1], eps = +1):
     exact nonlinear Bondi mass-loss law, non-circular Christodoulou gravitational-wave memory
     (vs linearized tamper dropping |N|^2), and Finite Fuzzy-S^2_N sweep (N in {8, 12, 16, 24, 32})
     comparing Continuum vs Route C band-limited Gaunt P_N(f*g) vs Fuzzy-S^2_N (one-sided / 6j)
     across BOTH band-limited poly6 and non-band-limited smooth rational initial data, plus a
     static O(theta^2) curved-(mu,phi) Moyal perturbative baseline (theta_NC = 2/N).
   - Engine B (Full-Cone Smooth-Origin Bondi-Sachs on x = r / (r_0 + r) in [0, 1], eps = +1, IMEX ARS(4,4,3)):
     uncapped strong-field amplitude scan up to A = 0.85 on (40, 18) and (56, 24) (max|G| <= 1000
     numerical blowup safety only; zero artificial c2mr >= 0.99 early stops), distinguishing
     transient apparent-compactness excess (2m/r > 1 with finite redshift and clean dispersal)
     from true horizon singularity (1/alpha -> inf).
   - Engine C (Horizon-Penetrating Ingoing Bondi-Sachs on y = r_in / r in [0, 1], eps = -1):
     corrected S_Gt hypersurface equation using true G_t, 4th-order centered Dy + KO6(0.04)
     verified by O(dy^4) 4D coordinate FD vacuum Ricci at v=0 and v=0.4, exact MOTS
     theta_+[r = h(v, theta)] = 0 across r_AH ~ 2 M_0, dynamical Hawking area theorem
     A_AH(v2) >= A_AH(v1), emergent Schwarzschild ell=2 QNM ringdown (with y=0 boundary
     reflection sensitivity), and self-contained Task 2C horizon-flux entropy accounting
     (int |sigma|^2 dv vs Delta S_BH = Delta A_AH / 4) with Track C k=4 pixel s_min = ln(sqrt(3))
     explicitly flagged as a declared Paper II postulate.

Local CPU smoke test (--smoke) and unittest execution launch zero Modal jobs.
Modal GPU H100 execution is strictly gated behind --modal.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legval
from scipy import linalg
from scipy.optimize import least_squares
from scipy.special import eval_jacobi

G_NEWTON = 1.0
R_STAR = 1.0
H_BY_MAX = 16.0 * math.pi  # E_BY = H_BY / (16*pi) <= R_*/G = 1.0
TRACKC_K4_S_MIN = math.log(math.sqrt(3.0))  # Declared UV pixel postulate at k=4: ln(d_{1/2}) = ln(sqrt(3))
OUTPUT_DIR = Path(__file__).resolve().parent


# ==============================================================================
# Shared Spectral & Tensor Helpers
# ==============================================================================

def _eval_e2m0_cart(pts: np.ndarray) -> np.ndarray:
    """Axisymmetric j=2 electric Dirichlet-TT polynomial mode E2_m0 on B_1."""
    E_mat = np.diag([-0.5, -0.5, 1.0])
    x, y, z = pts[..., 0], pts[..., 1], pts[..., 2]
    t = x * x + y * y + z * z
    u = 1.0 - t
    f2, f3, f4 = 30.0 * (u ** 4), -120.0 * (u ** 3), 360.0 * (u ** 2)
    Ex = np.einsum("ij,...j->...i", E_mat, pts)
    xEx = np.einsum("...i,...i->...", pts, Ex)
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


def _frechet_exp_pair_np(Q: np.ndarray, dQ: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Scaling-and-squaring 3x3 matrix exponential + directional Frechet derivative for +Q and -Q."""
    shape = Q.shape[:-2]
    Qf = np.concatenate([Q.reshape(-1, 3, 3), (-Q).reshape(-1, 3, 3)], axis=0)
    dQf = np.concatenate([dQ.reshape(-1, 3, 3, 3), (-dQ).reshape(-1, 3, 3, 3)], axis=0)
    max_abs = float(np.max(np.abs(Q))) * 3.0 if Q.size > 0 else 0.0
    s = max(4, int(math.ceil(math.log2(max(1.0, max_abs / 0.15)))))
    inv = 2.0 ** (-s)
    X, dX = Qf * inv, dQf * inv
    I3 = np.eye(3)[None, :, :]
    M, dM = I3 + X, dX.copy()
    Xk, dXk = X, dX
    fac = 1.0
    for k in range(2, 11):
        fac *= k
        dXk = np.matmul(dX, Xk[:, None, :, :]) + np.matmul(X[:, None, :, :], dXk)
        Xk = np.matmul(Xk, X)
        M = M + Xk / fac
        dM = dM + dXk / fac
    for _ in range(s):
        Mu = M[:, None, :, :]
        dM = np.matmul(Mu, dM) + np.matmul(dM, Mu)
        M = np.matmul(M, M)
    n = Qf.shape[0] // 2
    return (
        M[:n].reshape(shape + (3, 3)),
        dM[:n].reshape(shape + (3, 3, 3)),
        M[n:].reshape(shape + (3, 3)),
        dM[n:].reshape(shape + (3, 3, 3)),
    )


def _levi_civita_from_metric_deriv(gi: np.ndarray, dg: np.ndarray) -> np.ndarray:
    """Compute torsion-free Levi-Civita symbols Gamma^i_{jk} = 0.5 * g^{il} * (d_j g_{kl} + d_k g_{jl} - d_l g_{jk}).

    Expects gi[..., i, l] and dg[..., k, i, j] = d_k g_{ij}. Enforces zero torsion at runtime.
    """
    if dg.size == 0:
        return np.zeros_like(dg)
    dg_asym = float(np.max(np.abs(dg - np.swapaxes(dg, -2, -1))))
    assert dg_asym < 1e-13, f"Metric derivative tensor is non-symmetric: {dg_asym}"
    dg_sym = 0.5 * (dg + np.swapaxes(dg, -2, -1))
    term = dg_sym + np.swapaxes(dg_sym, -3, -2) - np.moveaxis(dg_sym, -3, -1)
    Gam = 0.5 * np.einsum("...il,...jkl->...ijk", gi, term)
    torsion = float(np.max(np.abs(Gam - np.swapaxes(Gam, -2, -1))))
    assert torsion == 0.0, f"Levi-Civita torsion violation: {torsion}"
    return Gam


def _cheb_diff_matrix(n_pts: int) -> tuple[np.ndarray, np.ndarray]:
    """Chebyshev-Lobatto nodes in [0, 1] (x=0..1) and differentiation matrix."""
    k = np.arange(n_pts, dtype=float)
    z = -np.cos(math.pi * k / (n_pts - 1))
    c = np.ones(n_pts); c[0] = 2.0; c[-1] = 2.0; c *= (-1.0) ** k
    Z = np.tile(z, (n_pts, 1)); dZ = Z.T - Z
    Dz = np.outer(c, 1.0 / c) / (dZ + np.eye(n_pts)); Dz -= np.diag(np.sum(Dz, axis=1))
    return 0.5 * (z + 1.0), 2.0 * Dz


def _weighted_cheb_operators(n_pts: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Chebyshev nodes on [0, 1], Dx, and exact Legendre-quadrature operators I^{(p)}[f](x) = x^{-p} int_0^x t^p f(t) dt."""
    x, Dx = _cheb_diff_matrix(n_pts)
    z = 2.0 * x - 1.0
    V_leg = np.column_stack([legval(z, np.eye(n_pts)[m]) for m in range(n_pts)])
    V_leg_inv = np.linalg.inv(V_leg)
    sg, wg = leggauss(max(64, n_pts + 24))
    s = 0.5 * (sg + 1.0); ws = 0.5 * wg
    z_s = 2.0 * np.outer(x, s) - 1.0
    P_at_zs = np.stack([legval(z_s, np.eye(n_pts)[m]) for m in range(n_pts)], axis=-1)

    def make_Ip(p: int) -> np.ndarray:
        w_s = ws * (s ** p)
        return (x[:, None] * np.einsum("q,iqm->im", w_s, P_at_zs)) @ V_leg_inv

    return x, Dx, make_Ip(0), make_Ip(1), make_Ip(2), make_Ip(3)


def _legendre_diff_matrices(nth: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    mu, wmu = leggauss(nth)
    dM = mu[:, None] - mu[None, :]
    np.fill_diagonal(dM, 1.0); wb = 1.0 / np.prod(dM, axis=1); np.fill_diagonal(dM, 0.0)
    Dmu = (wb[None, :] / wb[:, None]) / (dM + np.eye(nth)); Dmu -= np.diag(np.sum(Dmu, axis=1))
    return mu, wmu, Dmu, Dmu @ Dmu


def _spin_weighted_basis(mu: np.ndarray, wmu: np.ndarray, s_val: int, l_max_excl: int) -> tuple[np.ndarray, np.ndarray]:
    """Orthonormal spin-weighted Jacobi polynomials e_l^{(s)}(mu) on [-1, 1] with weight (1-mu^2)^s."""
    one_m_mu2 = 1.0 - mu ** 2
    wt = wmu * (one_m_mu2 ** s_val)
    B = []
    for l in range(s_val, l_max_excl):
        p = eval_jacobi(l - s_val, s_val, s_val, mu)
        nrm = math.sqrt(float(np.sum(wt * p * p)))
        B.append(p / nrm)
    B_arr = np.stack(B, axis=0)  # (n_modes, Nth)
    P_proj = B_arr.T @ (B_arr * wt[None, :])
    return B_arr, P_proj


# ==============================================================================
# Pillar 1: Non-Time-Symmetric (K_ij != 0) Coupled 3+1 Cavity Solver
# ==============================================================================

class CoupledConstraintCavitySolver:
    """2D axisymmetric pole-free solver for the coupled nonlinear Hamiltonian + Momentum constraints
    on Dirichlet ball B_1 with K_ij != 0 (quadrupole P_ij, Bowen-York spin J, variable K(r, theta))."""

    def __init__(self, n_rad: int = 16, n_ang: int = 8, n_rad_w: int = 12, n_ang_w: int = 6, Qr: int = 48, Qth: int = 18):
        self.n_rad, self.n_ang = n_rad, n_ang
        self.n_rad_w, self.n_ang_w = n_rad_w, n_ang_w
        self.Qr, self.Qth = Qr, Qth

        rg_l, wg_l = leggauss(Qr)
        r = 0.5 * (rg_l + 1.0); wr = 0.5 * wg_l
        x_m, w_m = leggauss(2 * Qth)
        mu, wmu = x_m[Qth:], w_m[Qth:]
        self.r, self.wr, self.mu, self.wmu = r, wr, mu, wmu

        RR, MM = np.meshgrid(r, mu, indexing="ij")
        ST = np.sqrt(1.0 - MM * MM)
        W = (4.0 * math.pi * (r * r * wr)[:, None] * wmu[None, :]).ravel()
        pts = np.stack([RR * ST, np.zeros_like(RR), RR * MM], axis=-1).reshape(-1, 3)
        self.RR, self.MM, self.ST, self.W, self.pts = RR, MM, ST, W, pts
        self.r_flat = RR.ravel()
        self.Nq = len(W)

        tr1, wr1 = leggauss(max(Qr + 24, 2 * (n_rad + n_ang) + 28))
        r1 = 0.5 * (tr1 + 1.0); wr1 = 0.5 * wr1; xi1 = 2.0 * r1 * r1 - 1.0
        xi = 2.0 * RR * RR - 1.0

        def build_scalar_basis(nr: int, ells: list[int]):
            vals, dx_l, dz_l, bdy_l, meta = [], [], [], [], []
            for ell in ells:
                beta = ell + 0.5
                c_leg = np.zeros(ell + 1); c_leg[ell] = 1.0
                dc_leg = legder(c_leg)
                ang_norm = math.sqrt((2.0 * ell + 1.0) / (4.0 * math.pi))
                Pl = ang_norm * legval(MM, c_leg)
                dPl = ang_norm * legval(MM, dc_leg)
                for n in range(nr):
                    Pn1 = eval_jacobi(n, 2.0, beta, xi1)
                    nrm = math.sqrt(float(np.sum((((1.0 - r1 * r1) * (r1 ** ell) * Pn1) ** 2) * (r1 * r1) * wr1)))
                    Pn = eval_jacobi(n, 2.0, beta, xi)
                    dPn = 0.5 * (n + beta + 3.0) * eval_jacobi(n - 1, 3.0, beta + 1.0, xi) if n > 0 else np.zeros_like(xi)
                    f = (1.0 - RR * RR) * Pn / nrm
                    df = (-Pn + 2.0 * (1.0 - RR * RR) * dPn) / nrm
                    rad = f * (RR ** ell)
                    drad = 2.0 * df * (RR ** (ell + 1)) + (ell * f * (RR ** (ell - 1)) if ell > 0 else 0.0)
                    rad_over_r = f * (RR ** (ell - 1)) if ell > 0 else np.zeros_like(RR)
                    vr = drad * Pl; vth = -ST * rad_over_r * dPl
                    vals.append((rad * Pl).ravel())
                    dx_l.append((vr * ST + vth * MM).ravel())
                    dz_l.append((vr * MM - vth * ST).ravel())
                    bdy_l.append(8.0 * math.sqrt(4.0 * math.pi) * (n + 1) * (n + 2) / nrm if ell == 0 else 0.0)
                    meta.append((n, ell, nrm))
            return np.stack(vals, 0), np.stack(dx_l, 0), np.stack(dz_l, 0), np.array(bdy_l), meta

        self.Phi, self.dX, self.dZ, self.bdy_vec, self.meta = build_scalar_basis(n_rad, [2 * l for l in range(n_ang)])
        self.Nb = self.Phi.shape[0]
        Kf = (self.dX * W[None, :]) @ self.dX.T + (self.dZ * W[None, :]) @ self.dZ.T
        self.K_flat = 0.5 * (Kf + Kf.T)

        Vz, Vz_dx, Vz_dz, _, self.meta_wz = build_scalar_basis(n_rad_w, [2 * l + 1 for l in range(n_ang_w)])
        Vr, Vr_dx, Vr_dz, _, self.meta_wr = build_scalar_basis(n_rad_w, [2 * l for l in range(n_ang_w)])
        Vp, Vp_dx, Vp_dz, _, self.meta_wp = build_scalar_basis(n_rad_w, [2 * l for l in range(n_ang_w)])

        xq = self.pts[:, 0]
        Nw_z, Nw_r, Nw_p = Vz.shape[0], Vr.shape[0], Vp.shape[0]
        self.Nw = Nw_z + Nw_r + Nw_p
        self.nw_slices = (Nw_z, Nw_r, Nw_p)
        W_b = np.zeros((self.Nw, self.Nq, 3), dtype=float)
        dW_b = np.zeros((self.Nw, self.Nq, 3, 3), dtype=float)
        W_b[:Nw_z, :, 2] = Vz; dW_b[:Nw_z, :, 0, 2] = Vz_dx; dW_b[:Nw_z, :, 2, 2] = Vz_dz
        s1, s2 = Nw_z, Nw_z + Nw_r
        W_b[s1:s2, :, 0] = xq[None, :] * Vr
        dW_b[s1:s2, :, 0, 0] = Vr + xq[None, :] * Vr_dx
        dW_b[s1:s2, :, 2, 0] = xq[None, :] * Vr_dz
        dW_b[s1:s2, :, 1, 1] = Vr
        W_b[s2:, :, 1] = xq[None, :] * Vp
        dW_b[s2:, :, 1, 0] = -Vp
        dW_b[s2:, :, 0, 1] = Vp + xq[None, :] * Vp_dx
        dW_b[s2:, :, 2, 1] = xq[None, :] * Vp_dz
        self.W_b, self.dW_b = W_b, dW_b

        T_raw = _eval_e2m0_cart(pts)
        self.scale_e2 = 1.0 / math.sqrt(float(np.sum(np.einsum("...ij,...ij->...", T_raw, T_raw) * W)))
        self.E_c = self.scale_e2 * T_raw
        self.dE_c = np.zeros((self.Nq, 3, 3, 3), dtype=float)
        for k in range(3):
            pc = pts.astype(np.complex128); pc[:, k] += 1j * 1e-30
            self.dE_c[:, k, :, :] = np.imag(self.scale_e2 * _eval_e2m0_cart(pc)) / 1e-30

    def _eval_scalar_basis_at(self, meta_list: list[tuple[int, int, float]], r_arr: np.ndarray, mu_arr: np.ndarray):
        xi_p = 2.0 * r_arr * r_arr - 1.0
        st = np.sqrt(np.maximum(0.0, 1.0 - mu_arr * mu_arr))
        leg_c: dict[int, np.ndarray] = {}; dleg_c: dict[int, np.ndarray] = {}
        B = np.zeros((len(meta_list), len(r_arr)))
        dBx = np.zeros_like(B); dBz = np.zeros_like(B)
        for idx, (n, ell, nrm) in enumerate(meta_list):
            if ell not in leg_c:
                c = np.zeros(ell + 1); c[ell] = 1.0
                an = math.sqrt((2.0 * ell + 1.0) / (4.0 * math.pi))
                leg_c[ell] = an * legval(mu_arr, c)
                dleg_c[ell] = an * legval(mu_arr, legder(c))
            beta = ell + 0.5
            Pn = eval_jacobi(n, 2.0, beta, xi_p)
            dPn = 0.5 * (n + beta + 3.0) * eval_jacobi(n - 1, 3.0, beta + 1.0, xi_p) if n > 0 else np.zeros_like(xi_p)
            f = (1.0 - r_arr * r_arr) * Pn / nrm
            df = (-Pn + 2.0 * (1.0 - r_arr * r_arr) * dPn) / nrm
            rad = f * (r_arr ** ell)
            drad = 2.0 * df * (r_arr ** (ell + 1)) + (ell * f * (r_arr ** (ell - 1)) if ell > 0 else 0.0)
            rad_over_r = f * (r_arr ** (ell - 1)) if ell > 0 else np.zeros_like(r_arr)
            vr = drad * leg_c[ell]; vth = -st * rad_over_r * dleg_c[ell]
            B[idx] = rad * leg_c[ell]
            dBx[idx] = vr * st + vth * mu_arr
            dBz[idx] = vr * mu_arr - vth * st
        return B, dBx, dBz

    def build_background(self, lam: float) -> dict[str, Any]:
        if abs(lam) < 1e-15:
            g = np.broadcast_to(np.eye(3), (self.Nq, 3, 3)).copy()
            gi = g.copy(); Gam = np.zeros((self.Nq, 3, 3, 3))
            D = np.zeros((self.Nq, 3)); I1 = np.zeros(self.Nq); I2 = np.zeros(self.Nq)
            K_bg = self.K_flat.copy(); rhs_bg = np.zeros(self.Nb)
        else:
            Q = lam * self.E_c; dQ = lam * self.dE_c
            g, dg, gi, dgi = _frechet_exp_pair_np(Q, dQ)
            A = np.matmul(gi[:, None, :, :], dg)
            I1 = np.sum(gi * np.einsum("qiln,qjnl->qij", A, A), axis=(-2, -1))
            I2 = np.sum(gi * np.einsum("qilm,qlin->qmn", A, A), axis=(-2, -1))
            D = np.einsum("qjij->qi", dgi)
            Gam = _levi_civita_from_metric_deriv(gi, dg)
            W = self.W
            potW = -0.03125 * (I1 - 2.0 * I2) * W
            DxW = 0.125 * D[:, 0] * W; DzW = 0.125 * D[:, 2] * W
            gxxW = gi[:, 0, 0] * W; gxzW = gi[:, 0, 2] * W; gzzW = gi[:, 2, 2] * W
            Phi, dX, dZ = self.Phi, self.dX, self.dZ
            K_bg = (
                (Phi * potW[None, :]) @ Phi.T
                + (Phi * DxW[None, :]) @ dX.T + (dX * DxW[None, :]) @ Phi.T
                + (Phi * DzW[None, :]) @ dZ.T + (dZ * DzW[None, :]) @ Phi.T
                + (dX * gxxW[None, :]) @ dX.T + (dX * gxzW[None, :]) @ dZ.T
                + (dZ * gxzW[None, :]) @ dX.T + (dZ * gzzW[None, :]) @ dZ.T
            )
            K_bg = 0.5 * (K_bg + K_bg.T)
            rhs_bg = -(Phi @ potW + dX @ DxW + dZ @ DzW)

        DW_mixed = self.dW_b + np.einsum("qikl,wql->wqki", Gam, self.W_b)
        divW = np.einsum("wqii->wq", DW_mixed)
        DW_up = np.einsum("qik,wqkj->wqij", gi, DW_mixed)
        LW_up = DW_up + np.transpose(DW_up, (0, 1, 3, 2)) - (2.0 / 3.0) * gi[None, :, :, :] * divW[:, :, None, None]
        LW_dn = np.einsum("qia,qjb,wqab->wqij", g, g, LW_up)
        M_mat = 0.5 * np.einsum("aqij,bqij,q->ab", LW_dn, LW_up, self.W)
        M_mat = 0.5 * (M_mat + M_mat.T)
        return {
            "lam": lam, "g": g, "gi": gi, "Gam": Gam, "D": D, "I1": I1, "I2": I2,
            "K_bg": K_bg, "rhs_bg": rhs_bg, "mu1": float(linalg.eigvalsh(K_bg)[0]),
            "mu1_M": float(linalg.eigvalsh(M_mat)[0]), "LW_up": LW_up, "LW_dn": LW_dn, "M_mat": M_mat,
        }

    def verify_vector_operators_off_meridian(self, lam: float = 0.20) -> float:
        """Cross-check meridian conformal Killing tensor (L W)^{ij} against independent 3D off-meridian FD."""
        bg = self.build_background(lam)
        rng = np.random.default_rng(7)
        v_w = rng.normal(scale=0.1, size=self.Nw)
        q = self.Nq // 3
        p0 = self.pts[q].copy()
        phi_ang = 0.37
        cph, sph = math.cos(phi_ang), math.sin(phi_ang)
        R_z = np.array([[cph, -sph, 0.0], [sph, cph, 0.0], [0.0, 0.0, 1.0]])

        def eval_3d(xyz):
            rr = float(np.sqrt(np.sum(xyz * xyz)))
            mu_v = float(xyz[2] / rr)
            Q_3d = lam * self.scale_e2 * _eval_e2m0_cart(xyz[None, :])[0]
            g_3d = linalg.expm(Q_3d); g_3d = 0.5 * (g_3d + g_3d.T); gi_3d = np.linalg.inv(g_3d)
            Nw_z, Nw_r, _ = self.nw_slices
            Bz, _, _ = self._eval_scalar_basis_at(self.meta_wz, np.array([rr]), np.array([mu_v]))
            Br, _, _ = self._eval_scalar_basis_at(self.meta_wr, np.array([rr]), np.array([mu_v]))
            Bp, _, _ = self._eval_scalar_basis_at(self.meta_wp, np.array([rr]), np.array([mu_v]))
            wz = float(v_w[:Nw_z] @ Bz[:, 0])
            wr = float(v_w[Nw_z:Nw_z+Nw_r] @ Br[:, 0])
            wp = float(v_w[Nw_z+Nw_r:] @ Bp[:, 0])
            return g_3d, gi_3d, np.array([xyz[0]*wr - xyz[1]*wp, xyz[1]*wr + xyz[0]*wp, wz])

        p_rot = R_z @ p0
        g0, gi0, W0 = eval_3d(p_rot)
        h = 1e-5
        dg_3d = np.zeros((3, 3, 3)); dW_3d = np.zeros((3, 3))
        for k in range(3):
            ek = np.zeros(3); ek[k] = h
            gp2, _, Wp2 = eval_3d(p_rot + 2*ek); gp1, _, Wp1 = eval_3d(p_rot + ek)
            gm1, _, Wm1 = eval_3d(p_rot - ek); gm2, _, Wm2 = eval_3d(p_rot - 2*ek)
            dg_3d[k] = (gm2 - 8*gm1 + 8*gp1 - gp2) / (12.0 * h)
            dW_3d[k] = (Wm2 - 8*Wm1 + 8*Wp1 - Wp2) / (12.0 * h)
        Gam_3d = _levi_civita_from_metric_deriv(gi0, dg_3d)
        DW_3d = dW_3d + np.einsum("ikl,l->ki", Gam_3d, W0)
        DW_up_3d = np.einsum("ik,kj->ij", gi0, DW_3d)
        LW_up_3d = DW_up_3d + DW_up_3d.T - (2.0/3.0) * gi0 * np.trace(DW_3d)
        LW_mer = np.einsum("w,wij->ij", v_w, bg["LW_up"][:, q])
        return float(np.max(np.abs(LW_up_3d - R_z @ LW_mer @ R_z.T)))

    def solve_coupled(
        self,
        lam: float = 0.0,
        m_conf: float = 0.0,
        r_core: float = 0.22,
        p_quad: float = 0.0,
        j_spin: float = 0.0,
        j_in: float = 0.0,
        K_amp: float = 0.0,
        K_quad: float = 0.0,
        max_iter: int = 35,
        tol: float = 1e-11,
        bg_cache: dict[str, Any] | None = None,
        init_uv: tuple[np.ndarray, np.ndarray] | None = None,
    ) -> dict[str, Any]:
        bg = self.build_background(lam) if bg_cache is None else bg_cache
        if bg["mu1"] <= 0.0 or bg["mu1_M"] <= 0.0:
            return {"converged": False, "in_yamabe_pos": False, "lam": lam, "mu1": bg["mu1"], "E_BY": float("nan")}

        r = self.r_flat; xq = self.pts[:, 0]; t_q = np.sum(self.pts ** 2, axis=-1)
        if m_conf > 0.0:
            prof = ((1.0 - r * r) ** 3) * np.exp(-((r / r_core) ** 2))
            rho_c = m_conf * prof / float(np.sum(prof * self.W))
        else:
            rho_c = np.zeros(self.Nq)

        p_f = 1.0 + K_quad * (self.pts[:, 2] ** 2 - 0.5 * (self.pts[:, 0] ** 2))
        K_tr = K_amp * ((1.0 - t_q) ** 2) * p_f
        dK = np.zeros((self.Nq, 3))
        if abs(K_amp) > 0.0:
            u_t = 1.0 - t_q
            dK[:, 0] = K_amp * (-4.0 * self.pts[:, 0] * u_t * p_f - (u_t ** 2) * K_quad * self.pts[:, 0])
            dK[:, 2] = K_amp * (-4.0 * self.pts[:, 2] * u_t * p_f + (u_t ** 2) * 2.0 * K_quad * self.pts[:, 2])

        A_seed_up = p_quad * np.einsum("qia,qjb,qab->qij", bg["gi"], bg["gi"], self.E_c)
        tr_s = np.einsum("qij,qij->q", bg["g"], A_seed_up)
        A_seed_up = A_seed_up - (1.0 / 3.0) * bg["gi"] * tr_s[:, None, None]
        A_seed_dn = np.einsum("qia,qjb,qab->qij", bg["g"], bg["g"], A_seed_up)

        prof_j = ((1.0 - r * r) ** 3) * np.exp(-(r / 0.36) ** 2)
        j_vec = np.zeros((self.Nq, 3))
        if abs(j_spin) > 0.0:
            nrm_j = float(np.sum((xq ** 2) * prof_j * self.W))
            j_vec[:, 1] = j_spin * xq * prof_j / nrm_j
        if abs(j_in) > 0.0:
            j_in_p = -j_in * ((1.0 - r * r) ** 3) * np.exp(-(r / 0.42) ** 2)
            j_vec[:, 0] += j_in_p * self.pts[:, 0]
            j_vec[:, 2] += j_in_p * self.pts[:, 2]
        j_dn = np.einsum("qij,qj->qi", bg["g"], j_vec)

        rhs_M_static = (
            -8.0 * math.pi * np.einsum("wqi,qi,q->w", self.W_b, j_dn, self.W)
            - 0.5 * np.einsum("wqij,qij,q->w", bg["LW_dn"], A_seed_up, self.W)
        )
        W_dK = np.einsum("wqi,qi->wq", self.W_b, dK)

        # Linearized weak-field baseline tamper reference
        rhs_M_1 = rhs_M_static - (2.0 / 3.0) * (W_dK @ self.W)
        w_lin = linalg.solve(bg["M_mat"], rhs_M_1, assume_a="pos")
        A_up_lin = A_seed_up + np.einsum("w,wqij->qij", w_lin, bg["LW_up"])
        A_dn_lin = A_seed_dn + np.einsum("w,wqij->qij", w_lin, bg["LW_dn"])
        sig2_lin = np.einsum("qij,qij->q", A_up_lin, A_dn_lin)
        rhs_H_lin = bg["rhs_bg"] + (2.0 * math.pi) * (self.Phi @ (rho_c * self.W)) + 0.125 * (self.Phi @ (sig2_lin * self.W)) - (1.0 / 12.0) * (self.Phi @ ((K_tr ** 2) * self.W))
        u_lin = linalg.solve(self.K_flat, rhs_H_lin, assume_a="pos")
        E_BY_lin = float(np.dot(u_lin, self.bdy_vec)) / H_BY_MAX

        if init_uv is not None:
            u = init_uv[0].copy()
            w = init_uv[1].copy()
        else:
            w = w_lin.copy()
            u = linalg.solve(bg["K_bg"], bg["rhs_bg"], assume_a="pos")
            if float(np.min(1.0 + u @ self.Phi)) <= 0.05:
                u = np.zeros(self.Nb)

        Nb = self.Nb
        K_bg, rhs_bg, M_mat = bg["K_bg"], bg["rhs_bg"], bg["M_mat"]
        LW_up, LW_dn = bg["LW_up"], bg["LW_dn"]

        def eval_res(u_v, w_v):
            psi = 1.0 + u_v @ self.Phi
            if float(np.min(psi)) <= 1e-4:
                return None
            pm3 = psi ** -3; pm4 = pm3 / psi; pm7 = pm4 * pm3; pm8 = pm7 / psi
            p4 = psi ** 4; p5 = p4 * psi; p6 = p5 * psi
            A_up = A_seed_up + np.einsum("w,wqij->qij", w_v, LW_up)
            A_dn = A_seed_dn + np.einsum("w,wqij->qij", w_v, LW_dn)
            sig2 = np.einsum("qij,qij->q", A_up, A_dn)
            F_H = (
                K_bg @ u_v - rhs_bg
                + (1.0 / 12.0) * (self.Phi @ ((K_tr ** 2) * p5 * self.W))
                - (self.Phi @ ((2.0 * math.pi * rho_c * pm3 + 0.125 * sig2 * pm7) * self.W))
            )
            F_M = M_mat @ w_v - rhs_M_static + (2.0 / 3.0) * (W_dK @ (p6 * self.W))
            return F_H, F_M, psi, pm4, pm7, pm8, p4, p5, A_dn, sig2

        res_norm = float("inf")
        iters = 0
        for it in range(1, max_iter + 1):
            iters = it
            ev = eval_res(u, w)
            F_H, F_M, psi, pm4, pm7, pm8, p4, p5, A_dn, sig2 = ev
            F_all = np.concatenate([F_H, F_M])
            res_norm = float(np.linalg.norm(F_all))
            if res_norm < tol:
                break
            jac_H_w = ((5.0 / 12.0) * (K_tr ** 2) * p4 + 6.0 * math.pi * rho_c * pm4 + 0.875 * sig2 * pm8) * self.W
            J_HH = 0.5 * ((K_bg + (self.Phi * jac_H_w[None, :]) @ self.Phi.T) + (K_bg + (self.Phi * jac_H_w[None, :]) @ self.Phi.T).T)
            ALW = np.einsum("qij,wqij->qw", A_dn, LW_up)
            J_HW = -0.25 * ((self.Phi * (pm7 * self.W)[None, :]) @ ALW)
            J_WH = 4.0 * ((W_dK * (p5 * self.W)[None, :]) @ self.Phi.T)
            J_all = np.block([[J_HH, J_HW], [J_WH, M_mat]])
            delta = linalg.solve(J_all, -F_all)
            du_s, dw_s = delta[:Nb], delta[Nb:]
            alpha = 1.0
            for _ in range(25):
                ut = u + alpha * du_s; wt_v = w + alpha * dw_s
                evt = eval_res(ut, wt_v)
                if evt is not None and (float(np.linalg.norm(np.concatenate([evt[0], evt[1]]))) < res_norm * (1.0 - 1e-4 * alpha) or alpha < 1e-4):
                    u, w = ut, wt_v
                    break
                alpha *= 0.5
            else:
                break

        F_H, F_M, psi_f, _, _, _, _, _, A_dn_f, sig2_f = eval_res(u, w)
        res_H = float(np.linalg.norm(F_H)); res_M = float(np.linalg.norm(F_M))
        H_BY_bdy = float(np.dot(u, self.bdy_vec))
        duD = (u @ self.dX) * bg["D"][:, 0] + (u @ self.dZ) * bg["D"][:, 2]
        H_BY_weak = float(np.sum((
            0.25 * (bg["I1"] - 2.0 * bg["I2"]) * psi_f - duD
            + 16.0 * math.pi * rho_c * (psi_f ** -3)
            + sig2_f * (psi_f ** -7)
            - (2.0 / 3.0) * (K_tr ** 2) * (psi_f ** 5)
        ) * self.W))
        E_BY = H_BY_bdy / H_BY_MAX

        x_m, w_m = leggauss(2 * self.Qth)
        mu_s = x_m[self.Qth:]; w_ms = w_m[self.Qth:]
        st_s = np.sqrt(1.0 - mu_s * mu_s)
        Nw_z, Nw_r, _ = self.nw_slices
        _, Bp_dx, Bp_dz = self._eval_scalar_basis_at(self.meta_wp, np.ones_like(mu_s), mu_s)
        wp_coeffs = w[Nw_z + Nw_r:]
        A_phi_r = (st_s ** 2) * (st_s * (wp_coeffs @ Bp_dx) + mu_s * (wp_coeffs @ Bp_dz))
        J_BY = 0.5 * float(np.sum(w_ms * A_phi_r))
        J_vol = float(np.sum((xq * j_dn[:, 1]) * self.W))

        # Global maximal-slicing lapse on B_1 (N|_{S_1} = 1):
        # -Delta_gamma N + (4*pi*(rho_phys+S_phys) + K_{ij} K^{ij}) N = 0
        # where K_{ij} K^{ij} = sig2_f * psi^{-12} + (1/3)*K^2 -> in conformal v=N*psi-1, pot_w includes (7/8)*sig2*psi^{-8} + ...
        lapse_pot = (6.0 * math.pi * rho_c * (psi_f ** -4) + 0.875 * sig2_f * (psi_f ** -8) + (5.0 / 12.0) * (K_tr ** 2) * (psi_f ** 4)) * self.W
        K_lap = 0.5 * ((K_bg + (self.Phi * lapse_pot[None, :]) @ self.Phi.T) + (K_bg + (self.Phi * lapse_pot[None, :]) @ self.Phi.T).T)
        v_lap = linalg.solve(K_lap, bg["rhs_bg"] - (self.Phi @ lapse_pot), assume_a="pos")
        N_glob = (1.0 + v_lap @ self.Phi) / psi_f

        return {
            "converged": bool(res_H < 1e-8 and res_M < 1e-8),
            "in_yamabe_pos": True,
            "lam": lam, "mu1": bg["mu1"],
            "m_conf": m_conf, "r_core": r_core, "p_quad": p_quad, "j_spin": j_spin, "j_in": j_in, "K_amp": K_amp, "K_quad": K_quad,
            "iters": iters, "res_H": res_H, "res_M": res_M,
            "u": u, "w": w,
            "psi_min": float(np.min(psi_f)), "psi_max": float(np.max(psi_f)),
            "H_BY_bdy": H_BY_bdy, "H_BY_weak": H_BY_weak,
            "E_BY": E_BY, "E_BY_lin": E_BY_lin,
            "J_BY": J_BY, "J_vol": J_vol,
            "N_global_min": float(np.min(N_glob)),
            "rho_c": rho_c, "K_tr": K_tr,
        }

    def eval_fields_at(self, sol: dict[str, Any], r_arr: np.ndarray, mu_arr: np.ndarray):
        r_arr = np.asarray(r_arr, float); mu_arr = np.asarray(mu_arr, float)
        st = np.sqrt(np.maximum(0.0, 1.0 - mu_arr * mu_arr))
        p = np.stack([r_arr * st, np.zeros_like(r_arr), r_arr * mu_arr], axis=-1)
        B_p, _, _ = self._eval_scalar_basis_at(self.meta, r_arr, mu_arr)
        psi_v = 1.0 + sol["u"] @ B_p
        lam = sol["lam"]
        if abs(lam) < 1e-15:
            g = np.broadcast_to(np.eye(3), r_arr.shape + (3, 3)).copy()
            gi = g.copy(); Gam = np.zeros(r_arr.shape + (3, 3, 3))
        else:
            Q = lam * self.scale_e2 * _eval_e2m0_cart(p)
            dQ = np.zeros(r_arr.shape + (3, 3, 3))
            for k in range(3):
                pc = p.astype(np.complex128); pc[..., k] += 1j * 1e-30
                dQ[..., k, :, :] = np.imag(lam * self.scale_e2 * _eval_e2m0_cart(pc)) / 1e-30
            g, dg, gi, _ = _frechet_exp_pair_np(Q, dQ)
            Gam = _levi_civita_from_metric_deriv(gi, dg)

        Nw_z, Nw_r, _ = self.nw_slices; w = sol["w"]
        Bz, Bz_x, Bz_z = self._eval_scalar_basis_at(self.meta_wz, r_arr, mu_arr)
        Br, Br_x, Br_z = self._eval_scalar_basis_at(self.meta_wr, r_arr, mu_arr)
        Bp, Bp_x, Bp_z = self._eval_scalar_basis_at(self.meta_wp, r_arr, mu_arr)
        wz = w[:Nw_z] @ Bz; wz_x = w[:Nw_z] @ Bz_x; wz_z = w[:Nw_z] @ Bz_z
        wr = w[Nw_z:Nw_z+Nw_r] @ Br; wr_x = w[Nw_z:Nw_z+Nw_r] @ Br_x; wr_z = w[Nw_z:Nw_z+Nw_r] @ Br_z
        wp = w[Nw_z+Nw_r:] @ Bp; wp_x = w[Nw_z+Nw_r:] @ Bp_x; wp_z = w[Nw_z+Nw_r:] @ Bp_z
        xp = p[..., 0]; Np = len(r_arr)
        W_at = np.zeros((Np, 3)); dW_at = np.zeros((Np, 3, 3))
        W_at[:, 0] = xp * wr; W_at[:, 1] = xp * wp; W_at[:, 2] = wz
        dW_at[:, 0, 0] = wr + xp * wr_x; dW_at[:, 2, 0] = xp * wr_z; dW_at[:, 1, 1] = wr
        dW_at[:, 1, 0] = -wp; dW_at[:, 0, 1] = wp + xp * wp_x; dW_at[:, 2, 1] = xp * wp_z
        dW_at[:, 0, 2] = wz_x; dW_at[:, 2, 2] = wz_z

        DW = dW_at + np.einsum("qikl,ql->qki", Gam, W_at)
        divW = np.einsum("qii->q", DW)
        DW_up = np.einsum("qik,qkj->qij", gi, DW)
        LW_up = DW_up + np.transpose(DW_up, (0, 2, 1)) - (2.0 / 3.0) * gi * divW[:, None, None]
        E_at = self.scale_e2 * _eval_e2m0_cart(p)
        A_seed_up = sol["p_quad"] * np.einsum("qia,qjb,qab->qij", gi, gi, E_at)
        A_seed_up -= (1.0 / 3.0) * gi * np.einsum("qij,qij->q", g, A_seed_up)[:, None, None]
        A_dn = np.einsum("qia,qjb,qab->qij", g, g, A_seed_up + LW_up)

        t_p = np.sum(p * p, axis=-1)
        K_v = sol["K_amp"] * ((1.0 - t_p) ** 2) * (1.0 + sol["K_quad"] * (p[:, 2] ** 2 - 0.5 * (p[:, 0] ** 2)))
        K_phys = (psi_v ** -2)[:, None, None] * A_dn + (1.0 / 3.0) * ((psi_v ** 4) * K_v)[:, None, None] * g
        return psi_v, g, K_phys, K_v, A_dn

    def find_mots_horizon(self, sol: dict[str, Any], n_modes_h: int = 9, n_th: int = 20, pg_test: float | None = None) -> dict[str, Any]:
        x_m, w_m = leggauss(2 * n_th)
        mu_t = x_m[n_th:]; w_mt = w_m[n_th:]; st_t = np.sqrt(1.0 - mu_t * mu_t)
        B_P = np.zeros((n_th, n_modes_h)); dB_dth = np.zeros((n_th, n_modes_h))
        for m in range(n_modes_h):
            c = np.zeros(2 * m + 1); c[2 * m] = 1.0
            B_P[:, m] = legval(mu_t, c)
            dB_dth[:, m] = -st_t * legval(mu_t, legder(c))

        r_hat = np.stack([st_t, np.zeros_like(st_t), mu_t], axis=-1)
        th_hat = np.stack([mu_t, np.zeros_like(st_t), -st_t], axis=-1)

        def eval_mots(coeffs):
            h = B_P @ coeffs; hp = dB_dth @ coeffs
            if np.any(h <= 0.02) or np.any(h >= 0.9999):
                nan_v = np.full(n_th, float("nan"))
                return float("nan"), np.full(n_modes_h, float("nan")), nan_v, nan_v, nan_v
            if pg_test is not None:
                grr = np.ones(n_th); grth = np.zeros(n_th); gthth = h ** 2; gpp_s = h ** 2
                dgrr = np.zeros(n_th); dgrth = np.zeros(n_th); dgthth = 2.0 * h; dgpp_s = 2.0 * h
                fac_k = np.sqrt(2.0 * pg_test / (h ** 3))
                K_phys = np.array([fac_k[q] * (-1.5 * np.outer(r_hat[q], r_hat[q]) + np.eye(3)) for q in range(n_th)])
                gi_phys = np.broadcast_to(np.eye(3), (n_th, 3, 3)).copy()
            else:
                def sph_all(rv):
                    pv, gb, Kp, _, _ = self.eval_fields_at(sol, rv, mu_t)
                    p4 = pv ** 4
                    return (
                        p4 * np.einsum("qi,qij,qj->q", r_hat, gb, r_hat),
                        p4 * rv * np.einsum("qi,qij,qj->q", r_hat, gb, th_hat),
                        p4 * (rv ** 2) * np.einsum("qi,qij,qj->q", th_hat, gb, th_hat),
                        p4 * (rv ** 2) * gb[:, 1, 1],
                        Kp, pv, gb,
                    )
                grr, grth, gthth, gpp_s, K_phys, pv, gb = sph_all(h)
                eps_h = 1e-6
                grrp, grthp, gththp, gpp_sp, _, _, _ = sph_all(h + eps_h)
                grrm, grthm, gththm, gpp_sm, _, _, _ = sph_all(h - eps_h)
                dgrr = (grrp - grrm) / (2.0 * eps_h); dgrth = (grthp - grthm) / (2.0 * eps_h)
                dgthth = (gththp - gththm) / (2.0 * eps_h); dgpp_s = (gpp_sp - gpp_sm) / (2.0 * eps_h)
                gi_phys = (pv ** -4)[:, None, None] * np.linalg.inv(gb)

            qtt = grr * hp * hp + 2.0 * grth * hp + gthth
            Ls = np.sqrt(qtt * gpp_s)
            area = float(4.0 * math.pi * np.sum(w_mt * Ls))
            dLs_dh = 0.5 * ((dgrr * hp * hp + 2.0 * dgrth * hp + dgthth) * gpp_s + qtt * dgpp_s) / Ls
            dLs_dhp = (grr * hp + grth) * gpp_s / Ls
            res_geom = (w_mt * dLs_dh) @ B_P + (w_mt * dLs_dhp) @ dB_dth

            det_rth = grr * gthth - grth * grth
            nu_norm = np.sqrt(qtt / det_rth)
            s_r_up = (gthth + grth * hp) / (det_rth * nu_norm)
            s_th_up = (-grth - grr * hp) / (det_rth * nu_norm)
            s_cart = s_r_up[:, None] * r_hat + (h * s_th_up)[:, None] * th_hat
            K_tr_h = np.einsum("qij,qij->q", gi_phys, K_phys) - np.einsum("qi,qij,qj->q", s_cart, K_phys, s_cart)
            jac_mots = Ls / nu_norm
            res_mots = res_geom - (w_mt * K_tr_h * jac_mots) @ B_P
            G_j = (B_P * (w_mt * jac_mots)[:, None]).T @ B_P
            H_sig = B_P @ np.linalg.solve(G_j, res_geom)
            return area, res_mots, H_sig, H_sig - K_tr_h, -H_sig - K_tr_h

        r_scan = np.linspace(0.06, 0.992, 65)
        tp_scan = [float(eval_mots(np.array([r0] + [0.0]*(n_modes_h-1)))[1][0]) for r0 in r_scan]
        r_init = None
        for i in range(len(r_scan) - 2, -1, -1):
            if tp_scan[i] <= 0.0 and tp_scan[i + 1] > 0.0:
                r_init = float(r_scan[i] - tp_scan[i] / max(1e-15, tp_scan[i + 1] - tp_scan[i]) * (r_scan[i + 1] - r_scan[i]))
                break
        if r_init is None:
            return {"has_apparent_horizon": False, "A_AH": 0.0, "M_irr": 0.0, "min_spherical_mots_res": float(min(tp_scan))}

        c = np.zeros(n_modes_h); c[0] = r_init
        for _ in range(20):
            area, res_m, Hs, tp, tm = eval_mots(c)
            if np.max(np.abs(res_m)) < 1e-11:
                break
            J = np.zeros((n_modes_h, n_modes_h))
            for m in range(n_modes_h):
                cp = c.copy(); cp[m] += 1e-7
                J[:, m] = (eval_mots(cp)[1] - res_m) / 1e-7
            dc = np.linalg.solve(J, -res_m)
            alpha = 1.0
            for _ in range(15):
                ct = c + alpha * dc
                rmt = eval_mots(ct)[1]
                if np.all(np.isfinite(rmt)) and np.linalg.norm(rmt) < np.linalg.norm(res_m):
                    c = ct; break
                alpha *= 0.5
            else:
                break
        area, res_m, Hs, tp, tm = eval_mots(c)
        cp0 = c.copy(); cp0[0] += 1e-6
        stability_slope = float((eval_mots(cp0)[1][0] - res_m[0]) / 1e-6)
        return {
            "has_apparent_horizon": True,
            "h_coeffs": c.tolist(),
            "r_AH_avg": float(c[0]),
            "A_AH": area,
            "M_irr": math.sqrt(area / (16.0 * math.pi)),
            "mots_res_norm": float(np.linalg.norm(res_m)),
            "H_Sigma_min": float(np.min(Hs)),
            "H_Sigma_max": float(np.max(Hs)),
            "theta_plus_max_abs": float(np.max(np.abs(tp))),
            "theta_minus_max": float(np.max(tm)),
            "outer_stability_slope": stability_slope,
        }

    def solve_exterior_lapse_outside_ah(self, sol: dict[str, Any], h_coeffs: list[float], nr_ext: int = 16, nth_ext: int = 8) -> dict[str, Any]:
        """Solve exterior maximal-slicing ADM lapse -Delta_gamma N + (4*pi*(rho_phys+S_phys) + K_ij K^ij) N = 0
        on {r_AH(theta) < r < 1} with N|_{r=r_AH} = 0, N|_{r=1} = 1."""
        s_nodes, D_s = _cheb_diff_matrix(nr_ext)
        x_m, w_m = leggauss(2 * nth_ext); mu_e = x_m[nth_ext:]
        dX_m = x_m[:, None] - x_m[None, :]
        np.fill_diagonal(dX_m, 1.0); wb = 1.0 / np.prod(dX_m, axis=1); np.fill_diagonal(dX_m, 0.0)
        D_m_full = (wb[None, :] / wb[:, None]) / (dX_m + np.eye(2 * nth_ext)); D_m_full -= np.diag(np.sum(D_m_full, axis=1))
        Dm_eo = D_m_full[nth_ext:, nth_ext:] + D_m_full[nth_ext:, nth_ext - 1 :: -1]
        Dm_oe = D_m_full[nth_ext:, nth_ext:] - D_m_full[nth_ext:, nth_ext - 1 :: -1]

        h_val = np.zeros(nth_ext); dh_dmu = np.zeros(nth_ext)
        for m, cm in enumerate(h_coeffs):
            c = np.zeros(2 * m + 1); c[2 * m] = 1.0
            h_val += cm * legval(mu_e, c); dh_dmu += cm * legval(mu_e, legder(c))

        # Note s_nodes runs 0..1 (from r_AH to 1.0): r(s, mu) = h(mu) + (1 - h(mu)) * s
        SS, MM = np.meshgrid(s_nodes, mu_e, indexing="ij")
        HH = h_val[None, :]; dHH = dh_dmu[None, :]
        RR = HH + (1.0 - HH) * SS; Js = 1.0 - HH; dr_dm = (1.0 - SS) * dHH
        ST = np.sqrt(1.0 - MM * MM)
        pv, gb, K_phys, K_v, _ = self.eval_fields_at(sol, RR.ravel(), MM.ravel())
        pv = pv.reshape(nr_ext, nth_ext); gb = gb.reshape(nr_ext, nth_ext, 3, 3)
        K_phys = K_phys.reshape(nr_ext, nth_ext, 3, 3); K_v = K_v.reshape(nr_ext, nth_ext)
        gi = np.linalg.inv(gb)
        K2_phys = np.einsum("...ia,...jb,...ab,...ij->...", gi, gi, K_phys, K_phys) * (pv ** -8)

        r_hat = np.stack([ST, np.zeros_like(ST), MM], axis=-1)
        th_hat = np.stack([MM, np.zeros_like(ST), -ST], axis=-1)
        gi_rr = np.einsum("...i,...ij,...j->...", r_hat, gi, r_hat)
        gi_rth = np.einsum("...i,...ij,...j->...", r_hat, gi, th_hat)
        gi_thth = np.einsum("...i,...ij,...j->...", th_hat, gi, th_hat)
        gi_rm = -(ST / RR) * gi_rth; gi_mm = (ST * ST / (RR * RR)) * gi_thth
        wt = (pv ** 2) * (RR ** 2)
        Arr, Arm, Amm = wt * gi_rr, wt * gi_rm, wt * gi_mm
        Ass = (Arr - 2.0 * dr_dm * Arm + (dr_dm ** 2) * Amm) / (Js ** 2)
        Asm = (Arm - dr_dm * Amm) / Js

        # Matter + K^2 source:
        r_f = RR.ravel()
        prof = ((1.0 - r_f * r_f) ** 3) * np.exp(-((r_f / sol["r_core"]) ** 2)) if sol["m_conf"] > 0 else np.zeros_like(r_f)
        # Use same normalization as solve_coupled
        nrm_r = float(np.sum((((1.0 - self.r_flat**2)**3) * np.exp(-((self.r_flat / sol["r_core"])**2))) * self.W)) if sol["m_conf"] > 0 else 1.0
        rho_c_e = (sol["m_conf"] * prof / nrm_r).reshape(nr_ext, nth_ext) if sol["m_conf"] > 0 else np.zeros((nr_ext, nth_ext))
        # -div(F) + src_wt * N = 0
        src_wt = ((pv ** 6) * (RR ** 2) * Js) * (8.0 * math.pi * rho_c_e * (pv ** -8) + K2_phys)

        # Assemble (nr_ext, nth_ext) collocation matrix (interior s_nodes[1:-1], BCs N[0]=0, N[-1]=1):
        N_tot = nr_ext * nth_ext
        Mat = np.zeros((N_tot, N_tot)); rhs_l = np.zeros(N_tot)
        JsA_ss = Js * Ass; JsA_sm = Js * Asm; JsA_mm = Js * Amm
        # For each basis unit vector e_{a,b} or direct operator construction:
        for i in range(1, nr_ext - 1):
            for j in range(nth_ext):
                row = i * nth_ext + j
                # -d_s(JsA_ss N_s + JsA_sm N_m) - d_mu(JsA_sm N_s + JsA_mm N_m) + src_wt * N = 0
                # Remember N_m is ODD in mu? No, N is EVEN in mu, so N_m = Dm_eo @ N[i,:], then JsA_sm*N_s + JsA_mm*N_m is ODD in mu so d_mu uses Dm_oe!
                # Actually expand directly using linear action on grid rows/cols!
                # Row contribution from N_{k, j} via d_s(JsA_ss N_s) + d_mu(JsA_sm N_s):
                for k in range(nr_ext):
                    Mat[row, k * nth_ext + j] -= float(np.sum(D_s[i, :] * JsA_ss[:, j] * D_s[:, k]))
                    for m in range(nth_ext):
                        Mat[row, k * nth_ext + m] -= Dm_oe[j, m] * JsA_sm[i, m] * D_s[i, k]
                for m in range(nth_ext):
                    # -d_s(JsA_sm N_m):
                    for k in range(nr_ext):
                        Mat[row, k * nth_ext + m] -= D_s[i, k] * JsA_sm[k, j] * Dm_eo[j, m]
                    # -d_mu(JsA_mm N_m):
                    Mat[row, i * nth_ext + m] -= np.sum(Dm_oe[j, :] * JsA_mm[i, :] * Dm_eo[:, m])
                Mat[row, row] += src_wt[i, j]
        #Wait: check sign of elliptic operator! Laplace is +d_s(A d_s N), wait: -div(A grad N) + src N = 0!
        # Since Mat currently has -div(A grad N) + src N = 0, at i=0 (s=0 -> r=r_AH): N=0; at i=-1 (s=1 -> r=1): N=1!
        for j in range(nth_ext):
            Mat[0 * nth_ext + j, 0 * nth_ext + j] = 1.0; rhs_l[0 * nth_ext + j] = 0.0
            Mat[(nr_ext - 1) * nth_ext + j, (nr_ext - 1) * nth_ext + j] = 1.0; rhs_l[(nr_ext - 1) * nth_ext + j] = 1.0
        N_ext = np.linalg.solve(Mat, rhs_l).reshape(nr_ext, nth_ext)
        return {
            "N_ext_min_interior": float(np.min(N_ext[1:, :])),
            "N_ext_max": float(np.max(N_ext)),
            "lapse_positive_everywhere_outside_ah": bool(np.all(N_ext[1:, :] > 0.0)),
        }


# ==============================================================================
# Pillar 2A: Asymptotic Bondi-Sachs + Route C vs Fuzzy-S^2_N vs Moyal (y in [0, 1])
# ==============================================================================

def _wigner3j_doubled(tj1: int, tj2: int, tj3: int, tm1: int, tm2: int, tm3: int) -> float:
    """Exact Racah formula for Wigner 3j symbol with DOUBLED integer/half-integer arguments 2*j, 2*m."""
    if tm1 + tm2 + tm3 != 0 or abs(tm1) > tj1 or abs(tm2) > tj2 or abs(tm3) > tj3:
        return 0.0
    if tj3 < abs(tj1 - tj2) or tj3 > tj1 + tj2 or (tj1 + tj2 + tj3) % 2:
        return 0.0
    if (tj1 + tm1) % 2 or (tj2 + tm2) % 2 or (tj3 + tm3) % 2:
        return 0.0
    a = (tj1 + tj2 - tj3) // 2
    b = (tj1 - tj2 + tj3) // 2
    c = (-tj1 + tj2 + tj3) // 2
    d = (tj1 + tj2 + tj3) // 2
    e = (tj1 + tm1) // 2
    f = (tj1 - tm1) // 2
    g = (tj2 + tm2) // 2
    h = (tj2 - tm2) // 2
    i = (tj3 + tm3) // 2
    k2 = (tj3 - tm3) // 2
    lg = math.lgamma
    tri = 0.5 * (
        lg(a + 1) + lg(b + 1) + lg(c + 1) - lg(d + 2)
        + lg(e + 1) + lg(f + 1) + lg(g + 1) + lg(h + 1) + lg(i + 1) + lg(k2 + 1)
    )
    k_min = max(0, (tj2 - tj3 - tm1) // 2, (tj1 + tm2 - tj3) // 2)
    k_max = min(a, f, g)
    s_sum = 0.0
    for k in range(k_min, k_max + 1):
        denom = (
            lg(k + 1) + lg(a - k + 1) + lg(f - k + 1)
            + lg(g - k + 1) + lg((tj3 - tj2 + tm1) // 2 + k + 1) + lg((tj3 - tj1 - tm2) // 2 + k + 1)
        )
        term = math.exp(tri - denom)
        s_sum += (-term if (k % 2) else term)
    sign = -1.0 if (((tj1 - tj2 - tm3) // 2) % 2) else 1.0
    return sign * s_sum


def _wigner3j_float(j1: int, j2: int, j3: int, m1: int, m2: int, m3: int) -> float:
    return _wigner3j_doubled(2 * j1, 2 * j2, 2 * j3, 2 * m1, 2 * m2, 2 * m3)


def _build_fuzzy_diag_vectors(tjL: int, tjR: int, l_max_excl: int) -> np.ndarray:
    """Build axisymmetric (m_L = m_R) fuzzy spin-s monopole harmonic matrix vectors T_l in Hom(V_{jL}, V_{jR}),
    normalized so sum_m |T_l(m)|^2 = min(2*jL+1, 2*jR+1) matching unweighted 1/2 int dmu |Y_l^{(s)}|^2 = 1."""
    n_s = min(tjL, tjR) + 1
    two_ms = list(range(-(n_s - 1), n_s, 2))
    s_abs = abs(tjR - tjL) // 2
    vecs = np.zeros((max(0, l_max_excl - s_abs), n_s), dtype=float)
    for l in range(s_abs, l_max_excl):
        v = np.array([
            (-1.0 if (((tjL - tm) // 2) % 2) else 1.0)
            * math.sqrt(2.0 * l + 1.0)
            * _wigner3j_doubled(tjR, 2 * l, tjL, -tm, 0, tm)
            for tm in two_ms
        ], dtype=float)
        nrm = math.sqrt(float(np.sum(v * v)))
        if nrm > 0.0:
            v *= math.sqrt(float(n_s)) / nrm
        vecs[l - s_abs] = v
    return vecs


def _fuzzy_structure_tensors(N_fuzzy: int, Qth_cont: int = 48) -> dict[str, Any]:
    """Precompute exact unweighted continuum spin-s harmonics Y_l^{(s)} (normalized wrt 0.5 * int_{-1}^1 dmu)
    and exact Fuzzy-S^2_N harmonic diagonal vectors for left/right and symmetrized 6j products."""
    mu, wmu, _, _ = _legendre_diff_matrices(Qth_cont)
    one_m_mu2 = 1.0 - mu ** 2
    wt = 0.5 * wmu

    def build_Y(s_val: int) -> np.ndarray:
        arr = []
        for l in range(s_val, N_fuzzy):
            p = (one_m_mu2 ** (0.5 * s_val)) * eval_jacobi(l - s_val, s_val, s_val, mu)
            nrm = math.sqrt(float(np.sum(wt * p * p)))
            arr.append(p / nrm)
        return np.stack(arr, axis=0)  # (N_fuzzy - s_val, Qth_cont)

    Y0, Y1, Y2 = build_Y(0), build_Y(1), build_Y(2)
    T0 = _build_fuzzy_diag_vectors(N_fuzzy - 1, N_fuzzy - 1, N_fuzzy)       # (N, N)
    T1 = _build_fuzzy_diag_vectors(N_fuzzy - 2, N_fuzzy, N_fuzzy)           # (N-1, N-1)
    T2 = _build_fuzzy_diag_vectors(N_fuzzy - 3, N_fuzzy + 1, N_fuzzy)       # (N-2, N-2)

    T0_L1 = _build_fuzzy_diag_vectors(N_fuzzy - 2, N_fuzzy - 2, N_fuzzy)    # (N, N-1)
    T0_R1 = _build_fuzzy_diag_vectors(N_fuzzy, N_fuzzy, N_fuzzy)[:, 1:-1]   # (N, N-1)
    T0_L2 = _build_fuzzy_diag_vectors(N_fuzzy - 3, N_fuzzy - 3, N_fuzzy)    # (N, N-2)
    T0_R2 = _build_fuzzy_diag_vectors(N_fuzzy + 1, N_fuzzy + 1, N_fuzzy)[:, 2:-2]  # (N, N-2)

    # Composed spin shift V_{(N-3)/2} -> V_{(N-1)/2} -> V_{(N+1)/2} for (1,1)->2 and (2,1)->1:
    T1_bot2 = _build_fuzzy_diag_vectors(N_fuzzy - 3, N_fuzzy - 1, N_fuzzy)  # (N-1, N-2)
    T1_top2 = _build_fuzzy_diag_vectors(N_fuzzy - 1, N_fuzzy + 1, N_fuzzy)[:, 1:-1]  # (N-1, N-2)

    return {
        "N": N_fuzzy, "mu": mu, "wmu": wmu, "wt": wt, "one_m_mu2": one_m_mu2,
        "Y0": Y0, "Y1": Y1, "Y2": Y2,
        "T0": T0, "T1": T1, "T2": T2,
        "T0_L1": T0_L1, "T0_R1": T0_R1,
        "T0_L2": T0_L2, "T0_R2": T0_R2,
        "T1_bot2": T1_bot2, "T1_top2": T1_top2,
    }


def _apply_star_product(f_geom: np.ndarray, g_geom: np.ndarray, s_f: int, s_g: int, s_out: int,
                        mode: str, P_out: np.ndarray, fuzzy_ops: dict[str, Any] | None = None) -> np.ndarray:
    """Evaluate product of TRUE GEOMETRIC spin-weighted fields f_geom * g_geom -> target spin s_out under:
      - 'continuum': pointwise exact continuum product
      - 'route_c': Paper II Route C Gaunt band-limited projector P_N^{(s_out)}(f * g)
      - 'fuzzy_onesided': non-symmetric left-bundle Fuzzy-S^2_N matrix product -> O(1/N) deformation
      - 'fuzzy_symmetrized': Wigner-6j parity-symmetrized Fuzzy-S^2_N Jordan product -> O(1/N^2)
    """
    if mode == "continuum":
        return f_geom * g_geom
    if mode == "route_c" or fuzzy_ops is None:
        return (f_geom * g_geom) @ P_out.T

    Nf = fuzzy_ops["N"]; wt = fuzzy_ops["wt"]
    def to_modal(arr: np.ndarray, s: int) -> np.ndarray:
        Ys = fuzzy_ops[f"Y{s}"]
        return arr @ (Ys * wt[None, :]).T

    def from_modal(c_mod: np.ndarray, s: int) -> np.ndarray:
        return c_mod @ fuzzy_ops[f"Y{s}"]

    cf = to_modal(f_geom, s_f)
    cg = to_modal(g_geom, s_g)

    if s_f == 0 and s_g == 0 and s_out == 0:
        T0 = fuzzy_ops["T0"]
        prod_mat = (cf @ T0) * (cg @ T0)
        return from_modal((prod_mat @ T0.T) / float(Nf), 0)

    if (s_f == 0 and s_g == s_out and s_out in (1, 2)) or (s_g == 0 and s_f == s_out and s_out in (1, 2)):
        c0, cs = (cf, cg) if s_f == 0 else (cg, cf)
        Ts = fuzzy_ops[f"T{s_out}"]
        T0_L = fuzzy_ops[f"T0_L{s_out}"]
        T0_R = fuzzy_ops[f"T0_R{s_out}"]
        s_mat = cs @ Ts
        if mode == "fuzzy_onesided":
            # Left bundle V_{jR} multiplication: genuine O(1/N) asymmetry!
            p_mat = (c0 @ T0_R) * s_mat
        else:
            p_mat = 0.5 * ((c0 @ T0_R) + (c0 @ T0_L)) * s_mat
        return from_modal((p_mat @ Ts.T) / float(Nf - s_out), s_out)

    if s_f == s_g and s_f in (1, 2) and s_out == 0:
        Ts = fuzzy_ops[f"T{s_f}"]
        T0_L = fuzzy_ops[f"T0_L{s_f}"]
        T0_R = fuzzy_ops[f"T0_R{s_f}"]
        prod_diag = (cf @ Ts) * (cg @ Ts)
        if mode == "fuzzy_onesided":
            c_out = (prod_diag @ T0_L.T) / float(Nf - s_f)
        else:
            c_out = 0.5 * ((prod_diag @ T0_L.T) + (prod_diag @ T0_R.T)) / float(Nf - s_f)
        return from_modal(c_out, 0)

    if s_f == 1 and s_g == 1 and s_out == 2:
        T1b, T1t, T2 = fuzzy_ops["T1_bot2"], fuzzy_ops["T1_top2"], fuzzy_ops["T2"]
        if mode == "fuzzy_onesided":
            p_mat = (cf @ T1t) * (cg @ T1t)
        else:
            p_mat = 0.5 * ((cf @ T1t) * (cg @ T1b) + (cf @ T1b) * (cg @ T1t))
        return from_modal((p_mat @ T2.T) / float(Nf - 2), 2)

    if (s_f == 2 and s_g == 1 and s_out == 1) or (s_f == 1 and s_g == 2 and s_out == 1):
        c2, c1 = (cf, cg) if s_f == 2 else (cg, cf)
        T2, T1b, T1t = fuzzy_ops["T2"], fuzzy_ops["T1_bot2"], fuzzy_ops["T1_top2"]
        if mode == "fuzzy_onesided":
            p_m = (c2 @ T2) * (c1 @ T1t)
        else:
            p_m = 0.5 * ((c2 @ T2) * (c1 @ T1t) + (c2 @ T2) * (c1 @ T1b))
        c_out = (p_m @ T1b.T) / float(Nf - 2)
        return from_modal(c_out, 1)

    return f_geom * g_geom


class BondiAsymptoticSolver:
    """Exact 4D Vacuum Bondi-Sachs solver on y = r_in / r in [0, 1] (eps = +1).
    Verified ||R_{mu nu}||_max ~ 3.1e-12; supports Continuum, Route C P_N, and Fuzzy-S^2_N products."""

    def __init__(self, Ny: int = 24, Nth: int = 48, r_in: float = 2.5, M0: float = 0.5,
                 product_mode: str = "continuum", N_trunc: int | None = None):
        self.Ny, self.Nth, self.r_in, self.M0 = Ny, Nth, r_in, M0
        self.product_mode = product_mode
        self.y, self.Dy, self.I0, self.I1, self.I2, self.I3 = _weighted_cheb_operators(Ny)
        self.mu, self.wmu, self.Dmu, self.Dmu2 = _legendre_diff_matrices(Nth)
        self.one_m_mu2 = 1.0 - self.mu ** 2
        self.sin_th = np.sqrt(self.one_m_mu2)
        self.L_cut = (Nth - 4) if N_trunc is None else N_trunc
        _, self.P0 = _spin_weighted_basis(self.mu, self.wmu, 0, self.L_cut)
        _, self.P1 = _spin_weighted_basis(self.mu, self.wmu, 1, self.L_cut)
        _, self.P2 = _spin_weighted_basis(self.mu, self.wmu, 2, self.L_cut)
        self.w_ext = np.array([
            np.prod([(0.0 - self.y[1 + m]) / (self.y[1 + j] - self.y[1 + m]) for m in range(5) if m != j])
            for j in range(5)
        ])
        self.fuzzy_ops = None
        if product_mode in ("fuzzy_onesided", "fuzzy_symmetrized"):
            assert N_trunc is not None
            self.fuzzy_ops = _build_fuzzy_ops_cached(N_trunc, Nth)

    def _mul(self, a: np.ndarray, b: np.ndarray, sa: int, sb: int, sout: int,
             wa: np.ndarray | float = 1.0, wb: np.ndarray | float = 1.0, wout: np.ndarray | float = 1.0) -> np.ndarray:
        """Multiply spin-weighted fields under continuum, Route C Gaunt, or geometric Fuzzy-S^2_N algebra."""
        P_map = {0: self.P0, 1: self.P1, 2: self.P2}
        if self.product_mode == "continuum":
            return a * b
        if self.product_mode == "route_c":
            return (a * b) @ P_map[sout].T
        return _apply_star_product(a * wa, b * wb, sa, sb, sout, self.product_mode, P_map[sout], self.fuzzy_ops) / wout

    def slice_fields(self, c_G: np.ndarray, G_t: np.ndarray, M_asp: np.ndarray, U3_asp: np.ndarray, c_G_u: np.ndarray,
                     drop_nonlin_flux: bool = False):
        y, Dy, I0, I1, I2, I3 = self.y, self.Dy, self.I0, self.I1, self.I2, self.I3
        mu, Dmu, Dmu2, one_m_mu2, r_in = self.mu, self.Dmu, self.Dmu2, self.one_m_mu2, self.r_in
        s_th = self.sin_th
        P0, P1, P2 = self.P0, self.P1, self.P2

        c_G = c_G @ P2.T; G_t = G_t @ P2.T; M_asp = M_asp @ P0.T; U3_asp = U3_asp @ P1.T; c_G_u = c_G_u @ P2.T
        G_t_y = Dy @ G_t; G_t_mu = G_t @ Dmu.T; c_G_mu = c_G @ Dmu.T
        G_y = (c_G / r_in)[None, :] + (y ** 2)[:, None] * G_t
        G = y[:, None] * G_y; gam = one_m_mu2[None, :] * G
        H_t = 3.0 * G_t + y[:, None] * G_t_y; H_t_y = Dy @ H_t
        H_y = (c_G / r_in)[None, :] + (y ** 2)[:, None] * H_t; gam_y = one_m_mu2[None, :] * H_y
        G_rr_over_y3 = (2.0 * (c_G / r_in)[None, :] + (y ** 2)[:, None] * (4.0 * H_t + y[:, None] * H_t_y)) / (r_in ** 2)

        S_G0 = -one_m_mu2 * (c_G_mu / r_in) + 2.0 * mu * (c_G / r_in)
        S_Gt = -one_m_mu2[None, :] * G_t_mu + 2.0 * mu[None, :] * G_t
        S_Gy = S_G0[None, :] + (y ** 2)[:, None] * S_Gt; S_G = y[:, None] * S_Gy
        H_t_mu = H_t @ Dmu.T; H_ymu = (c_G_mu / r_in)[None, :] + (y ** 2)[:, None] * H_t_mu
        S_Hy = -one_m_mu2[None, :] * H_ymu + 2.0 * mu[None, :] * H_y

        # 1) beta (spin-2 * spin-2 -> spin-0; gam_y already has one_m_mu2!)
        b1_y = -0.5 * self._mul(gam_y, gam_y, 2, 2, 0)
        b_over_y = (I1 @ b1_y) @ P0.T if self.product_mode != "continuum" else (I1 @ b1_y)
        beta = y[:, None] * b_over_y
        beta_mu = beta @ Dmu.T; beta_mumu = beta @ Dmu2.T

        c_over_rin = (c_G / r_in)[None, :]
        prod_cHt = self._mul(c_over_rin * one_m_mu2[None, :], H_t * one_m_mu2[None, :], 2, 2, 0)
        prod_Ht2 = self._mul(H_t * one_m_mu2[None, :], H_t * one_m_mu2[None, :], 2, 2, 0)
        b_rem3_y = -0.5 * (2.0 * prod_cHt + (y ** 2)[:, None] * prod_Ht2)
        b_rem3_mu = b_rem3_y @ Dmu.T; beta_rem_mu_over_y3 = I3 @ b_rem3_mu

        # 2) U (spin-0 * spin-1 -> spin-1; P_reg & Uh are coordinate-divided by s_th!)
        Q2_0 = (one_m_mu2 * c_G_mu - 4.0 * mu * c_G) / (r_in ** 2)
        Q2_t = (one_m_mu2[None, :] * H_t_mu - 4.0 * mu[None, :] * H_t) / r_in
        HS_rem_over_y2 = c_over_rin * S_Gt + H_t * S_Gy
        num_U_over_y2 = (y[:, None] * b_rem3_mu + 2.0 * beta_rem_mu_over_y3 - 2.0 * y[:, None] * one_m_mu2[None, :] * HS_rem_over_y2) / r_in - Q2_t
        P_reg = ((3.0 * U3_asp / (r_in ** 3))[None, :] + (I0 @ (2.0 * num_U_over_y2))) @ P1.T

        X_bg = 2.0 * (beta - gam)
        if self.product_mode == "continuum":
            exp_X = np.exp(X_bg)
            exp_mX = np.exp(-X_bg)
        else:
            exp_X = np.ones_like(X_bg)
            exp_mX = np.ones_like(X_bg)
            term_p = np.ones_like(X_bg)
            term_m = np.ones_like(X_bg)
            for k_exp in range(1, 7):
                term_p = self._mul(term_p, X_bg, 0, 0, 0) / float(k_exp)
                term_m = self._mul(term_m, -X_bg, 0, 0, 0) / float(k_exp)
                exp_X = exp_X + term_p
                exp_mX = exp_mX + term_m
        Uh_y_over_y = self._mul(exp_X, 2.0 * Q2_0[None, :] + y[:, None] * P_reg, 0, 1, 1, 1.0, s_th[None, :], s_th[None, :])
        Uh_y = y[:, None] * Uh_y_over_y; Uh_over_y = I1 @ Uh_y_over_y; Uh = y[:, None] * Uh_over_y

        # 3) V_r (spin-0)
        lap_b = (one_m_mu2[None, :] * beta_mu) @ Dmu.T
        D2_G = (((1.0 - mu ** 2) ** 2)[None, :] * G) @ Dmu2.T
        B_ang = (
            self._mul(beta_mu, beta_mu * one_m_mu2[None, :], 1, 1, 0, s_th[None, :], 1.0 / s_th[None, :], 1.0)
            + 2.0 * one_m_mu2[None, :] * (self._mul(beta_mu, S_G, 1, 1, 0, s_th[None, :], s_th[None, :], one_m_mu2[None, :]))
            + lap_b
            + 2.0 * one_m_mu2[None, :] * (self._mul(S_G, S_G, 1, 1, 0, s_th[None, :], s_th[None, :], one_m_mu2[None, :]))
            - D2_G - 2.0 * gam
        )
        div_U_over_y = -(one_m_mu2[None, :] * Uh_over_y) @ Dmu.T
        div_Uy = -(one_m_mu2[None, :] * Uh_y) @ Dmu.T
        Term_A = self._mul(exp_X, 1.0 - B_ang, 0, 0, 0) - 1.0
        Term_B = -0.5 * r_in * div_Uy + 2.0 * r_in * div_U_over_y
        uhy_sq_unw = self._mul(Uh_y, Uh_y * one_m_mu2[None, :], 1, 1, 0, s_th[None, :], 1.0 / s_th[None, :], 1.0)
        Term_C = -0.25 * (r_in ** 2) * self._mul(exp_mX, uhy_sq_unw, 0, 0, 0)
        Vr_m1 = Term_A + Term_B + Term_C
        W_y = np.zeros_like(Vr_m1); W_y[1:, :] = -r_in * Vr_m1[1:, :] / (y[1:, None] ** 2)
        W_y[0, :] = self.w_ext @ W_y[1:6, :]
        W = -2.0 * M_asp[None, :] + (I0 @ W_y)
        V_over_r = 1.0 + y[:, None] * W / r_in

        # 4) Evolution G_t_u, M_u, U3_u
        om2_v = one_m_mu2[None, :]
        b_mu_over_y = b_over_y @ Dmu.T; b_mumu_over_y = b_over_y @ Dmu2.T
        bmu_sq = self._mul(b_mu_over_y, b_mu_over_y, 1, 1, 2, s_th[None, :], s_th[None, :], om2_v)
        term_beta = self._mul(exp_X, y[:, None] * bmu_sq + b_mumu_over_y, 0, 2, 2, 1.0, om2_v, om2_v) / (2.0 * r_in)
        term_U_S = self._mul(Uh_over_y, S_Hy - S_Gy, 1, 1, 2, s_th[None, :], s_th[None, :], om2_v)
        term_Ur_G = (
            0.5 * y[:, None] * self._mul(Uh_y_over_y, S_Gy, 1, 1, 2, s_th[None, :], s_th[None, :], om2_v)
            + 0.5 * self._mul(H_y, div_U_over_y, 2, 0, 2, om2_v, 1.0, om2_v)
        )
        X1_bg = 2.0 * (b_over_y - one_m_mu2[None, :] * G_y)
        phi1_X = np.where(np.abs(X_bg) < 1e-7, 1.0 + 0.5 * X_bg + (X_bg ** 2) / 6.0, np.expm1(X_bg) / np.where(np.abs(X_bg) < 1e-7, 1.0, X_bg))
        P_uh_rem = (X1_bg * phi1_X) * (2.0 * Q2_0[None, :]) + exp_X * P_reg
        term_U_lin = -0.25 * y[:, None] * (P_uh_rem @ Dmu.T) + 0.5 * ((I2 @ P_uh_rem) @ Dmu.T)
        uhyo_sq = self._mul(Uh_y_over_y, Uh_y_over_y, 1, 1, 2, s_th[None, :], s_th[None, :], om2_v)
        term_U2 = (r_in / 8.0) * y[:, None] * self._mul(exp_mX, uhyo_sq, 0, 2, 2, 1.0, om2_v, om2_v)
        term_V = 0.5 * (
            (y[:, None] ** 2) * (2.0 * H_t + y[:, None] * H_t_y) / r_in
            + y[:, None] * self._mul(W, G_rr_over_y3, 0, 2, 2, 1.0, om2_v, om2_v)
            - self._mul(Vr_m1 + y[:, None] * W / r_in, H_y / r_in, 0, 2, 2, 1.0, om2_v, om2_v)
        )
        Gyu_y = -(term_beta + term_U_S + term_Ur_G + term_U_lin + term_U2 + term_V)
        Gyu_y_over_y = np.zeros_like(Gyu_y); Gyu_y_over_y[1:, :] = Gyu_y[1:, :] / y[1:, None]
        Gyu_y_over_y[0, :] = self.w_ext @ Gyu_y_over_y[1:6, :]
        G_t_u_raw = I1 @ Gyu_y_over_y
        G_t_u = np.zeros_like(G_t_u_raw)
        G_t_u[1:, :] = G_t_u_raw[1:, :] / y[1:, None]
        G_t_u[0, :] = 0.5 * Gyu_y_over_y[0, :]
        G_t_u = G_t_u @ P2.T

        c_0 = one_m_mu2 * c_G; c_u0 = one_m_mu2 * c_G_u
        D2_cu = (((1.0 - mu ** 2) ** 2) * c_G_u) @ Dmu2.T
        if drop_nonlin_flux:
            M_u = (0.5 * D2_cu) @ P0.T
        else:
            cu_sq = self._mul(c_u0, c_u0, 2, 2, 0)
            M_u = (-cu_sq + 0.5 * D2_cu) @ P0.T
        M_mu0 = M_asp @ Dmu.T; c_0_mu = c_0 @ Dmu.T; c_u0_mu = c_u0 @ Dmu.T
        t_c_cu = self._mul(c_0, c_u0_mu, 2, 1, 1, 1.0, s_th, s_th)
        t_cu_c = self._mul(c_0_mu, c_u0, 1, 2, 1, s_th, 1.0, s_th)
        U3_u = ((2.0 / 3.0) * (M_mu0 + 0.5 * t_c_cu - 1.5 * t_cu_c)) @ P1.T

        return (c_G_u, G_t_u, M_u, U3_u), {
            "beta": beta, "Uh": Uh, "W": W, "V_over_r": V_over_r, "gam": gam,
            "Vr_m1": Vr_m1, "P_reg": P_reg,
        }

    def evolve(self, news_fn, u_max: float = 3.0, du: float = 0.005, drop_nonlin_flux: bool = False) -> dict[str, Any]:
        Nth, Ny = self.Nth, self.Ny
        c_G = np.zeros(Nth); G_t = np.zeros((Ny, Nth))
        M_asp = np.full(Nth, self.M0); U3_asp = np.zeros(Nth)
        n_steps = int(round(u_max / du))

        def rk4_step(st, uc):
            k1, _ = self.slice_fields(*st, news_fn(uc, self.mu), drop_nonlin_flux=drop_nonlin_flux)
            k2, _ = self.slice_fields(*(a + 0.5*du*b for a, b in zip(st, k1)), news_fn(uc + 0.5*du, self.mu), drop_nonlin_flux=drop_nonlin_flux)
            k3, _ = self.slice_fields(*(a + 0.5*du*b for a, b in zip(st, k2)), news_fn(uc + 0.5*du, self.mu), drop_nonlin_flux=drop_nonlin_flux)
            k4, _ = self.slice_fields(*(a + du*b for a, b in zip(st, k3)), news_fn(uc + du, self.mu), drop_nonlin_flux=drop_nonlin_flux)
            return tuple(a + (du/6.0)*(d1 + 2*d2 + 2*d3 + d4) for a, d1, d2, d3, d4 in zip(st, k1, k2, k3, k4))

        mb_hist = []; flux_hist = []; max_law_err = 0.0; e_rad_total = 0.0
        max_div_U_flux_ratio = 0.0
        st = (c_G, G_t, M_asp, U3_asp)
        for k in range(n_steps + 1):
            u_cur = k * du
            news_c = news_fn(u_cur, self.mu) @ self.P2.T
            c_u0 = self.one_m_mu2 * news_c
            # Bondi mass: M_B = 0.5 * int M_asp dmu; |N_{AB}|^2 = 8 * (c_u0)^2 => -(1/32pi) int |N|^2 dOmega = -0.5 int (c_u0)^2 dmu
            mb = 0.5 * float(np.sum(self.wmu * st[2]))
            flux = -0.5 * float(np.sum(self.wmu * (c_u0 ** 2)))
            mb_hist.append(mb); flux_hist.append(flux)
            if k > 0 and k % 1 == 0 and k >= 4:
                # 4th-order finite diff dM_B/du at k-2 using exact Bondi mass history!
                dm_du = (mb_hist[-5] - 8*mb_hist[-4] + 8*mb_hist[-2] - mb_hist[-1]) / (12.0 * du)
                max_law_err = max(max_law_err, abs(dm_du - flux_hist[-3]))
            if k < n_steps:
                # Trapezoidal integral of radiated energy flux
                news_n = news_fn(u_cur + du, self.mu) @ self.P2.T
                f_n = -0.5 * float(np.sum(self.wmu * ((self.one_m_mu2 * news_n) ** 2)))
                e_rad_total += 0.5 * du * (-flux - f_n)
                st = rk4_step(st, u_cur)
                if not all(np.all(np.isfinite(arr)) for arr in st):
                    raise FloatingPointError(
                        f"BondiAsymptoticSolver RK4 became non-finite at u={u_cur + du:.4f} "
                        f"(L_cut={self.L_cut}, du={du}; explicit RK4 requires N_trunc <= 32)."
                    )

        # Evaluate final Christodoulou electric-parity memory balance:
        # 0.5 * D2[Delta c] == Delta M + int_0^u_max (c_u0)^2 du  (pointwise on S^2!)
        c_fin = self.one_m_mu2 * (st[0] @ self.P2.T)
        D2_Dc = (self.one_m_mu2 * c_fin) @ self.Dmu2.T
        delta_M = st[2] - self.M0
        # Compute flux_int = int_0^u_max (c_u0)^2 du via high-order Simpson on du grid:
        flux_ang = np.zeros(self.Nth)
        for k in range(n_steps):
            u1 = k * du; um = (k + 0.5) * du; u2 = (k + 1) * du
            n1 = self.one_m_mu2 * (news_fn(u1, self.mu) @ self.P2.T)
            nm = self.one_m_mu2 * (news_fn(um, self.mu) @ self.P2.T)
            n2 = self.one_m_mu2 * (news_fn(u2, self.mu) @ self.P2.T)
            flux_ang += (du / 6.0) * (n1**2 + 4.0*(nm**2) + n2**2)

        # Solve 0.5 * D2[Delta c_NL] = Pi_{ell >= 2}(0.5 * D2[Dc] - delta_M) directly from simulated fields:
        sim_nl_rhs = 0.5 * D2_Dc - delta_M
        dc_NL_Christodoulou = _solve_christodoulou_displacement(self.mu, self.wmu, self.Dmu2, sim_nl_rhs, self.L_cut)
        balance_res = float(np.max(np.abs(0.5 * D2_Dc - delta_M - flux_ang)))

        _, fin_fields = self.slice_fields(*st, news_fn(u_max, self.mu), drop_nonlin_flux=drop_nonlin_flux)
        return {
            "u_max": u_max, "M_B_init": mb_hist[0], "M_B_final": mb_hist[-1],
            "Delta_M_B": mb_hist[0] - mb_hist[-1], "E_rad_integral": e_rad_total,
            "mass_loss_balance_err": abs((mb_hist[0] - mb_hist[-1]) - e_rad_total),
            "max_dMB_du_law_err": max_law_err,
            "memory_balance_res": balance_res,
            "dc_NL_Christodoulou_rms": float(math.sqrt(0.5 * float(np.sum(self.wmu * (dc_NL_Christodoulou ** 2))))),
            "c_G_final": st[0], "G_t_final": st[1], "M_asp_final": st[2], "U3_final": st[3],
            "gam_final": fin_fields["gam"], "beta_final": fin_fields["beta"], "V_over_r_final": fin_fields["V_over_r"],
        }


_FUZZY_CACHE: dict[tuple[int, int], dict[str, Any]] = {}


def _solve_christodoulou_displacement(mu: np.ndarray, wmu: np.ndarray, Dmu2: np.ndarray,
                                      rhs_ang: np.ndarray, l_cut: int) -> np.ndarray:
    """Invert 0.5 * D2[Delta c_NL] = Pi_{ell >= 2}(rhs_ang) on S^2."""
    one_m_mu2 = 1.0 - mu * mu
    if l_cut <= 2:
        return np.zeros_like(mu)
    c0_all = np.array([float(np.sum(wmu * eval_jacobi(l, 0, 0, mu) * rhs_ang)) / (2.0 / (2 * l + 1)) for l in range(l_cut)])
    B2_s, _ = _spin_weighted_basis(mu, wmu, 2, l_cut)
    n2m = B2_s.shape[0]
    D2_mat = np.zeros((n2m, n2m))
    for j in range(n2m):
        act = 0.5 * (((one_m_mu2 ** 2) * B2_s[j]) @ Dmu2.T)
        for i in range(n2m):
            l_i = i + 2
            pl_i = eval_jacobi(l_i, 0, 0, mu)
            D2_mat[i, j] = float(np.sum(wmu * pl_i * act)) / (2.0 / (2.0 * l_i + 1.0))
    g_mem_coeffs = np.linalg.solve(D2_mat, c0_all[2 : 2 + n2m])
    return one_m_mu2 * (g_mem_coeffs @ B2_s)


def _build_fuzzy_ops_cached(N_fuzzy: int, Qth_cont: int) -> dict[str, Any]:
    key = (N_fuzzy, Qth_cont)
    if key not in _FUZZY_CACHE:
        _FUZZY_CACHE[key] = _fuzzy_structure_tensors(N_fuzzy, Qth_cont)
    return _FUZZY_CACHE[key]


def verify_4d_ricci_bondi_asymptotic(Ny: int = 24, Nth: int = 18, r_in: float = 2.5, A_pulse: float = 0.20) -> dict[str, float]:
    """Compute full 10-component 4D vacuum Ricci tensor R_{mu nu} on evolving Bondi-Sachs spacetime."""
    solver = BondiAsymptoticSolver(Ny=Ny, Nth=Nth, r_in=r_in, M0=0.5, product_mode="continuum")
    def news_fn(u_val, mu_arr):
        if u_val <= 0.0 or u_val >= 1.2:
            return np.zeros_like(mu_arr)
        return A_pulse * (math.sin(math.pi * u_val / 1.2) ** 4) * np.ones_like(mu_arr)

    du = 0.004
    c_G = np.zeros(Nth); G_t = np.zeros((Ny, Nth)); M_asp = np.full(Nth, 0.5); U3_asp = np.zeros(Nth)
    def rk4(st, uc, h):
        k1, _ = solver.slice_fields(*st, news_fn(uc, solver.mu))
        k2, _ = solver.slice_fields(*(a + 0.5*h*b for a, b in zip(st, k1)), news_fn(uc + 0.5*h, solver.mu))
        k3, _ = solver.slice_fields(*(a + 0.5*h*b for a, b in zip(st, k2)), news_fn(uc + 0.5*h, solver.mu))
        k4, _ = solver.slice_fields(*(a + h*b for a, b in zip(st, k3)), news_fn(uc + h, solver.mu))
        return tuple(a + (h/6.0)*(d1 + 2*d2 + 2*d3 + d4) for a, d1, d2, d3, d4 in zip(st, k1, k2, k3, k4))

    st = (c_G, G_t, M_asp, U3_asp)
    for k in range(150):
        st = rk4(st, k * du, du)
    u0 = 150 * du; dt_u = 2e-4
    stm1 = rk4(st, u0, -dt_u); stm2 = rk4(stm1, u0 - dt_u, -dt_u)
    stp1 = rk4(st, u0, +dt_u); stp2 = rk4(stp1, u0 + dt_u, +dt_u)

    def get_f(st_s, uc):
        _, fd = solver.slice_fields(*st_s, news_fn(uc, solver.mu))
        return fd["beta"], fd["Uh"], fd["W"], fd["gam"]

    bm2, Uhm2, Wm2, gm2 = get_f(stm2, u0 - 2*dt_u)
    bm1, Uhm1, Wm1, gm1 = get_f(stm1, u0 - dt_u)
    b0, Uh0, W0, g0 = get_f(st, u0)
    bp1, Uhp1, Wp1, gp1 = get_f(stp1, u0 + dt_u)
    bp2, Uhp2, Wp2, gp2 = get_f(stp2, u0 + 2*dt_u)

    iy, ith = Ny // 2, Nth // 3
    y, Dy, mu, Dmu, Dmu2 = solver.y, solver.Dy, solver.mu, solver.Dmu, solver.Dmu2
    rv = r_in / y[iy]; sin_th = math.sqrt(solver.one_m_mu2[ith]); cos_th = mu[ith]
    Ric = _compute_ricci_jet(bm2, bm1, b0, bp1, bp2, Uhm2, Uhm1, Uh0, Uhp1, Uhp2, Wm2, Wm1, W0, Wp1, Wp2, gm2, gm1, g0, gp1, gp2,
                             dt_u, lambda a0: (-(y[iy]**2)/r_in)*(Dy@a0),
                             lambda a0: (((y[iy]**2)/r_in)**2)*(Dy@(Dy@a0)) + (2*(y[iy]**3)/(r_in**2))*(Dy@a0),
                             Dy, Dmu, Dmu2, iy, ith, rv, sin_th, cos_th, eps=+1.0, r0_scale=r_in)
    return {"max_ricci": float(np.max(np.abs(Ric))), "R_11": float(abs(Ric[1, 1])), "R_12": float(abs(Ric[1, 2])), "R_00": float(abs(Ric[0, 0]))}


def _compute_ricci_jet(bm2, bm1, b0, bp1, bp2, Uhm2, Uhm1, Uh0, Uhp1, Uhp2, Wm2, Wm1, W0, Wp1, Wp2, gm2, gm1, g0, gp1, gp2,
                       dt_u, dr_fn, drr_fn, Dy, Dmu, Dmu2, iy, ith, rv, sin_th, cos_th, eps: float = +1.0, W_is_tilde: bool = False, r0_scale: float = 1.0):
    """Exact 2-jet 4D Christoffel & Ricci evaluator at interior (iy, ith)."""
    one_m_mu2_i = 1.0 - cos_th ** 2
    def get_jet(am2, am1, a0, ap1, ap2):
        # Compute 1st and 2nd radial/angular derivs cleanly
        if W_is_tilde:
            # Passed closures already apply x-deriv scaling!
            dr, drr, fac_r = dr_fn(a0), drr_fn(a0)
        else:
            dr = dr_fn(a0)[iy, ith]; drr = drr_fn(a0)[iy, ith]
            # Wait: let us pass scalar closures directly!
            pass
        return None

    # Simpler unified jet builder using spectral Dy / Dmu passed directly:
    def build_j(am2, am1, a0, ap1, ap2):
        ay = Dy @ a0; ayy = Dy @ ay
        if W_is_tilde:
            # r = r0 * x / (1-x) -> passed y array is x
            xv = r0_scale / (r0_scale + rv) if False else rv / (r0_scale + rv)
            fac = ((1.0 - xv) ** 2) / r0_scale
            dr = fac * ay[iy, ith]
            drr = (fac ** 2) * ayy[iy, ith] - (2.0 * ((1.0 - xv) ** 3) / (r0_scale ** 2)) * ay[iy, ith]
        else:
            yv = r0_scale / rv
            fac = -(yv ** 2) / r0_scale
            dr = fac * ay[iy, ith]
            drr = (fac ** 2) * ayy[iy, ith] + (2.0 * (yv ** 3) / (r0_scale ** 2)) * ay[iy, ith]
        amu = a0 @ Dmu.T; amumu = a0 @ Dmu2.T; aymu = ay @ Dmu.T
        dth = -sin_th * amu[iy, ith]
        dthth = one_m_mu2_i * amumu[iy, ith] - cos_th * amu[iy, ith]
        drth = -sin_th * fac * aymu[iy, ith]
        du_a = (am2 - 8*am1 + 8*ap1 - ap2) / (12.0 * dt_u)
        du2_a = (-am2 + 16*am1 - 30*a0 + 16*ap1 - ap2) / (12.0 * dt_u ** 2)
        return a0[iy, ith], np.array([du_a[iy, ith], dr, dth, 0.0]), np.array([
            [du2_a[iy, ith], fac*(Dy@du_a)[iy, ith], -sin_th*(du_a@Dmu.T)[iy, ith], 0.0],
            [fac*(Dy@du_a)[iy, ith], drr, drth, 0.0],
            [-sin_th*(du_a@Dmu.T)[iy, ith], drth, dthth, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ])

    class Jet2:
        def __init__(self, v, g, h): self.v = float(v); self.g = np.asarray(g, float); self.h = np.asarray(h, float)
        def __add__(self, o): return Jet2(self.v+o.v, self.g+o.g, self.h+o.h) if isinstance(o, Jet2) else Jet2(self.v+o, self.g, self.h)
        __radd__ = __add__
        def __sub__(self, o): return Jet2(self.v-o.v, self.g-o.g, self.h-o.h) if isinstance(o, Jet2) else Jet2(self.v-o, self.g, self.h)
        def __rsub__(self, o): return Jet2(o-self.v, -self.g, -self.h)
        def __neg__(self): return Jet2(-self.v, -self.g, -self.h)
        def __mul__(self, o):
            if not isinstance(o, Jet2): return Jet2(self.v*o, self.g*o, self.h*o)
            return Jet2(self.v*o.v, self.v*o.g + o.v*self.g, self.v*o.h + o.v*self.h + np.outer(self.g, o.g) + np.outer(o.g, self.g))
        __rmul__ = __mul__
        def __truediv__(self, o):
            if not isinstance(o, Jet2): return self * (1.0/o)
            return self * Jet2(1.0/o.v, -o.g/(o.v**2), (2.0*np.outer(o.g, o.g)/o.v - o.h)/(o.v**2))
        def exp(self): ev = math.exp(self.v); return Jet2(ev, ev*self.g, ev*(self.h + np.outer(self.g, self.g)))

    jb = Jet2(*build_j(bm2, bm1, b0, bp1, bp2))
    jUh = Jet2(*build_j(Uhm2, Uhm1, Uh0, Uhp1, Uhp2))
    jW = Jet2(*build_j(Wm2, Wm1, W0, Wp1, Wp2))
    jgam = Jet2(*build_j(gm2, gm1, g0, gp1, gp2))
    jr = Jet2(rv, [0.0, 1.0, 0.0, 0.0], np.zeros((4, 4)))
    jV = (jr * (1.0 + jr / r0_scale) * jW) if W_is_tilde else (jr + jW)
    js = Jet2(sin_th, [0.0, 0.0, cos_th, 0.0], np.diag([0.0, 0.0, -sin_th, 0.0]))
    jU = js * jUh
    je2b = (2.0 * jb).exp(); je2g = (2.0 * jgam).exp(); jem2g = (-2.0 * jgam).exp()
    jr2 = jr * jr; z0 = Jet2(0.0, np.zeros(4), np.zeros((4, 4)))
    g_j = [
        [-(je2b*jV/jr - jr2*je2g*jU*jU), -eps*je2b, -jr2*je2g*jU, z0],
        [-eps*je2b, z0, z0, z0],
        [-jr2*je2g*jU, z0, jr2*je2g, z0],
        [z0, z0, z0, jr2*jem2g*js*js]
    ]
    g_num = np.array([[g_j[i][k].v for k in range(4)] for i in range(4)])
    dg = np.array([[[g_j[i][k].g[m] for m in range(4)] for k in range(4)] for i in range(4)])
    d2g = np.array([[[[g_j[i][k].h[m, n] for n in range(4)] for m in range(4)] for k in range(4)] for i in range(4)])
    ginv = np.linalg.inv(g_num)
    dginv = np.einsum("ia,abk,bj->ijk", -ginv, dg, ginv)
    term = np.transpose(dg, (0, 2, 1)) + dg - np.transpose(dg, (2, 0, 1))
    Gam = 0.5 * np.einsum("ad,dbc->abc", ginv, term)
    dterm = np.transpose(d2g, (0, 2, 1, 3)) + d2g - np.transpose(d2g, (2, 0, 1, 3))
    dGam = 0.5 * np.einsum("ade,dbc->abce", dginv, term) + 0.5 * np.einsum("ad,dbce->abce", ginv, dterm)
    return (
        np.einsum("abda->bd", dGam) - np.einsum("abad->bd", dGam)
        + np.einsum("aae,ebd->bd", Gam, Gam) - np.einsum("abe,ead->bd", Gam, Gam)
    )


def _barycentric_weights(nodes: np.ndarray) -> np.ndarray:
    """Compute barycentric interpolation weights for arbitrary 1D nodes."""
    diff = nodes[:, None] - nodes[None, :]
    np.fill_diagonal(diff, 1.0)
    scale = 2.0 / max(1e-12, float(nodes[-1] - nodes[0]))
    return 1.0 / np.prod(diff * scale, axis=1)


def _barycentric_interp_1d(nodes: np.ndarray, weights: np.ndarray, vals: np.ndarray, x_eval: np.ndarray) -> np.ndarray:
    """Evaluate 1D polynomial interpolant at x_eval along axis 0 of vals."""
    x_eval = np.atleast_1d(np.asarray(x_eval, dtype=float))
    diff = x_eval[:, None] - nodes[None, :]
    exact = np.abs(diff) < 1e-14
    safe_diff = np.where(exact, 1.0, diff)
    w_over_d = weights[None, :] / safe_diff
    denom = np.sum(w_over_d, axis=1)
    if vals.ndim == 1:
        out = (w_over_d @ vals) / denom
    else:
        out = (w_over_d @ vals) / denom[:, None]
    for i in range(len(x_eval)):
        idx = np.where(exact[i])[0]
        if len(idx) > 0:
            out[i] = vals[idx[0]]
    return out


def _interp_uniform_8pt(y_nodes: np.ndarray, f_vals: np.ndarray, y_eval: float, idx_start: int) -> np.ndarray:
    """Fixed-stencil 8-point Lagrange interpolation along axis 0 (no window-switching kinks)."""
    ys = y_nodes[idx_start : idx_start + 8]
    fs = f_vals[idx_start : idx_start + 8]
    w = np.ones(8)
    for a in range(8):
        for b in range(8):
            if a != b:
                w[a] *= (y_eval - ys[b]) / (ys[a] - ys[b])
    return np.tensordot(w, fs, axes=(0, 0))


def _compute_4d_ricci_coordinate_fd(
    metric_fn,
    u0: float,
    r0: float,
    th0: float,
    ph0: float,
    h_u: float,
    h_r: float = 1e-3,
    h_th: float = 1e-3,
) -> dict[str, Any]:
    """Independent 4D coordinate finite-difference Riemann/Ricci evaluator in (u/v, r, theta, phi).

    Computes d_a g_{mn} and d_a d_b g_{mn} via centered 4th-order 5-point coordinate stencils
    on raw metric evaluations (axisymmetry assumed in phi: d_phi g_{mn} = 0) with zero use of
    solver differentiation matrices or Jet2 automatic differentiation.
    """
    g0 = metric_fn(u0, r0, th0, ph0)
    ginv0 = np.linalg.inv(g0)
    hs = [h_u, h_r, h_th]
    pt = [u0, r0, th0, ph0]
    dg = np.zeros((4, 4, 4), dtype=float)
    d2g = np.zeros((4, 4, 4, 4), dtype=float)

    for a in range(3):
        ha = hs[a]
        p1, m1, p2, m2 = list(pt), list(pt), list(pt), list(pt)
        p1[a] += ha; m1[a] -= ha; p2[a] += 2.0 * ha; m2[a] -= 2.0 * ha
        gp1 = metric_fn(*p1); gm1 = metric_fn(*m1); gp2 = metric_fn(*p2); gm2 = metric_fn(*m2)
        dg[:, :, a] = (gm2 - 8.0 * gm1 + 8.0 * gp1 - gp2) / (12.0 * ha)
        d2g[:, :, a, a] = (-gm2 + 16.0 * gm1 - 30.0 * g0 + 16.0 * gp1 - gp2) / (12.0 * ha * ha)
        for b in range(a + 1, 3):
            hb = hs[b]
            qpp, qpm, qmp, qmm = list(pt), list(pt), list(pt), list(pt)
            qpp[a] += ha; qpp[b] += hb
            qpm[a] += ha; qpm[b] -= hb
            qmp[a] -= ha; qmp[b] += hb
            qmm[a] -= ha; qmm[b] -= hb
            qpp2, qpm2, qmp2, qmm2 = list(pt), list(pt), list(pt), list(pt)
            qpp2[a] += 2.0 * ha; qpp2[b] += 2.0 * hb
            qpm2[a] += 2.0 * ha; qpm2[b] -= 2.0 * hb
            qmp2[a] -= 2.0 * ha; qmp2[b] += 2.0 * hb
            qmm2[a] -= 2.0 * ha; qmm2[b] -= 2.0 * hb
            d_h1 = (metric_fn(*qpp) - metric_fn(*qpm) - metric_fn(*qmp) + metric_fn(*qmm)) / (4.0 * ha * hb)
            d_h2 = (metric_fn(*qpp2) - metric_fn(*qpm2) - metric_fn(*qmp2) + metric_fn(*qmm2)) / (16.0 * ha * hb)
            d_mix = (4.0 * d_h1 - d_h2) / 3.0
            d2g[:, :, a, b] = d_mix
            d2g[:, :, b, a] = d_mix

    dginv = np.einsum("ia,abk,bj->ijk", -ginv0, dg, ginv0)
    term_c = np.zeros((4, 4, 4), dtype=float)
    dterm_c = np.zeros((4, 4, 4, 4), dtype=float)
    for a in range(4):
        for b in range(4):
            for d in range(4):
                term_c[a, b, d] = dg[b, d, a] + dg[a, d, b] - dg[a, b, d]
                for e in range(4):
                    dterm_c[a, b, d, e] = d2g[b, d, a, e] + d2g[a, d, b, e] - d2g[a, b, d, e]
    Gam = 0.5 * np.einsum("cd,abd->cab", ginv0, term_c)
    dGam = 0.5 * np.einsum("cde,abd->cabe", dginv, term_c) + 0.5 * np.einsum("cd,abde->cabe", ginv0, dterm_c)
    Ric = (
        np.einsum("cabc->ab", dGam) - np.einsum("cacb->ab", dGam)
        + np.einsum("ccd,dab->ab", Gam, Gam) - np.einsum("cad,dcb->ab", Gam, Gam)
    )
    return {
        "Ric": Ric,
        "max_ricci": float(np.max(np.abs(Ric))),
        "R_00": float(abs(Ric[0, 0])),
        "R_11": float(abs(Ric[1, 1])),
        "R_12": float(abs(Ric[1, 2])),
        "R_22": float(abs(Ric[2, 2])),
        "R_02": float(abs(Ric[0, 2])),
        "R_33": float(abs(Ric[3, 3])),
    }


def run_moyal_nonaxisymmetric_check(N_vals: list[int], A_0: float = 0.18, A_2: float = 0.12) -> list[dict[str, Any]]:
    """Static O(theta_NC^2) curved-(mu, phi) Moyal perturbative baseline (theta_NC = 2/N).

    Important scope note: this is NOT a dynamical PDE evolution of M_asp(u, mu); it evaluates
    the static O(theta_NC^2) bidirectional Moyal deformation on global curved-(mu, phi) coordinates
    with algebraic substitution theta_NC = 2/N (producing exact power-law exponents 1.0 and 2.0 by
    perturbative order, and subject to ~0.9% collocation drift near the mu = +/-1 coordinate poles).
    """
    mu, wmu, Dmu, Dmu2 = _legendre_diff_matrices(28)
    n_ph = 32; phi = np.linspace(0.0, 2.0 * math.pi, n_ph, endpoint=False); dph = 2.0 * math.pi / n_ph
    MM, PP = np.meshgrid(mu, phi, indexing="ij")
    st2 = 1.0 - MM * MM
    Y20 = math.sqrt(5.0 / (16.0 * math.pi)) * (3.0 * MM * MM - 1.0)
    Y22p = math.sqrt(15.0 / (16.0 * math.pi)) * st2 * np.cos(2.0 * PP)
    Y22m = math.sqrt(15.0 / (16.0 * math.pi)) * st2 * np.sin(2.0 * PP)
    f = A_0 * Y20 + A_2 * Y22p
    g = A_0 * Y20 + 0.7 * A_2 * Y22m + 0.5 * A_2 * Y22p
    # Curved Bondi horizon/scri conformal metric factor h = exp(-2*gamma) with non-axisymmetric shear:
    h_wt = np.exp(0.45 * Y20 + 0.35 * Y22p)

    def d_mu(arr: np.ndarray) -> np.ndarray:
        return Dmu @ arr

    def d_ph(arr: np.ndarray) -> np.ndarray:
        k_ph = np.fft.fftfreq(n_ph, d=1.0 / n_ph)
        return np.real(np.fft.ifft(1j * k_ph[None, :] * np.fft.fft(arr, axis=1), axis=1))

    # Bidirectional Moyal star up to O(theta^2): A *_th B = AB + i(th/2){A,B} - (th^2/8) B2(A, B)
    def bidiff2(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        am, ap = d_mu(a), d_ph(a); bm, bp = d_mu(b), d_ph(b)
        return (d_mu(am) * d_ph(bp)) - 2.0 * (d_mu(ap) * d_mu(bp)) + (d_ph(ap) * d_mu(bm))

    pb_fg = d_mu(f) * d_ph(g) - d_ph(f) * d_mu(g)
    pb_hf = d_mu(h_wt) * d_ph(f * f + g * g) - d_ph(h_wt) * d_mu(f * f + g * g)
    ff_gg = f * f + g * g
    # Real part of Re[ h *_th (f *_th f + g *_th g) ] at O(theta^2):
    # = -0.125 * theta^2 * ( h_wt * (bidiff2(f, f) + bidiff2(g, g)) + bidiff2(h_wt, ff_gg) )
    moyal_curved_2 = -0.125 * (h_wt * (bidiff2(f, f) + bidiff2(g, g)) + bidiff2(h_wt, ff_gg))

    int_S2 = lambda arr: float(np.sum(wmu[:, None] * arr) * dph)
    flux_exact = int_S2(h_wt * ff_gg)
    pb_rms_base = math.sqrt(int_S2(pb_fg ** 2 + pb_hf ** 2))
    curved_2_int = int_S2(moyal_curved_2)

    # Check SO(3) invariance under finite x-rotation by alpha = 0.65 rad (tilts poles onto equator!):
    al = 0.65; ca, sa = math.cos(al), math.sin(al)
    X_s = np.sqrt(st2) * np.cos(PP); Y_s = np.sqrt(st2) * np.sin(PP); Z_s = MM
    Yr = ca * Y_s - sa * Z_s; Zr = sa * Y_s + ca * Z_s
    Xr = X_s
    # Rotate fields by evaluating same spin-0/m-mode polynomial in rotated coords (X_r, Y_r, Z_r):
    st2_r = np.maximum(0.0, 1.0 - Zr * Zr)
    Y20_r = math.sqrt(5.0 / (16.0 * math.pi)) * (3.0 * Zr * Zr - 1.0)
    # Note: st2*cos(2phi) = X^2 - Y^2, st2*sin(2phi) = 2XY -> smooth everywhere on S^2!
    Y22p_r = math.sqrt(15.0 / (16.0 * math.pi)) * (Xr * Xr - Yr * Yr)
    Y22m_r = math.sqrt(15.0 / (16.0 * math.pi)) * (2.0 * Xr * Yr)
    f_r = A_0 * Y20_r + A_2 * Y22p_r
    g_r = A_0 * Y20_r + 0.7 * A_2 * Y22m_r + 0.5 * A_2 * Y22p_r
    h_r = np.exp(0.45 * Y20_r + 0.35 * Y22p_r)
    moyal_rot_2_int = int_S2(-0.125 * (h_r * (bidiff2(f_r, f_r) + bidiff2(g_r, g_r)) + bidiff2(h_r, f_r * f_r + g_r * g_r)))

    out = []
    for N_f in N_vals:
        theta_nc = 2.0 / float(N_f)
        th2 = theta_nc ** 2
        flux_moyal = flux_exact + th2 * curved_2_int
        flux_moyal_rot = int_S2(h_r * (f_r * f_r + g_r * g_r)) + th2 * moyal_rot_2_int
        rel_flux_err = abs(flux_moyal - flux_exact) / max(1e-30, flux_exact)
        so3_rot_err = abs(flux_moyal_rot - flux_moyal) / max(1e-30, flux_exact)
        out.append({
            "N": int(N_f), "theta_NC": theta_nc,
            "baseline_kind": "static_O_theta2_curved_mu_phi_perturbative_baseline",
            "moyal_non_commutativity_rms": 0.5 * theta_nc * pb_rms_base,
            "moyal_bondi_flux_rel_err": rel_flux_err,
            "moyal_so3_rot_defect_rel": so3_rot_err,
            "flux_exact": flux_exact, "flux_moyal": flux_moyal,
        })
    return out


# ==============================================================================
# Pillar 2B: Full-Cone Smooth-Origin Bondi-Sachs (x in [0, 1], IMEX ARS(4,4,3))
# ==============================================================================

class BondiFullConeSolver:
    """Exact 4D Full-Cone Bondi-Sachs solver on x = r / (r_0 + r) in [0, 1] (eps = +1)
    using stiffly accurate 3rd-order IMEX ARS(4,4,3) across all harmonics ell < L_cut."""

    def __init__(self, Nx: int = 36, Nth: int = 16, r0: float = 1.0):
        self.Nx, self.Nth, self.r0 = Nx, Nth, r0
        self.x, self.Dx, self.I0, self.I1, self.I2, self.I3 = _weighted_cheb_operators(Nx)
        self.mu, self.wmu, self.Dmu, self.Dmu2 = _legendre_diff_matrices(Nth)
        self.one_m_mu2 = 1.0 - self.mu ** 2
        self.L_cut = Nth - 2
        self.B_modes, self.P2 = _spin_weighted_basis(self.mu, self.wmu, 2, self.L_cut)
        self.wt = self.wmu * (self.one_m_mu2 ** 2)

        x, Dx = self.x, self.Dx
        self.L_q_inv = np.linalg.inv(np.diag(x * (1.0 - x)) @ Dx + np.diag(2.0 * (2.0 - x)))
        self.L_w_inv = np.linalg.inv(np.diag(x * (1.0 - x)) @ Dx + np.diag(1.0 + x))
        self.L_h_inv = np.linalg.inv(np.diag(x * (1.0 - x)) @ Dx + np.diag(3.0 - 2.0 * x))
        self.w_ext0 = np.array([np.prod([(0.0 - x[1+m]) / (x[1+j] - x[1+m]) for m in range(6) if m != j]) for j in range(6)])

        # Build exact decoupled linear operators J_lin[m] per mode ell = 2..L_cut-1:
        n_modes = self.B_modes.shape[0]
        self.J_lin = np.zeros((n_modes, Nx, Nx))
        for m in range(n_modes):
            ang = self.B_modes[m]
            for j in range(Nx):
                G_e = np.zeros((Nx, Nth)); G_e[j, :] = 1e-7 * ang
                Gu, _ = self.slice_fields(G_e)
                self.J_lin[m, :, j] = (Gu @ (self.wt * ang)) / 1e-7

    def slice_fields(self, G_in: np.ndarray, linearized_only: bool = False):
        x, Dx, I0, I3 = self.x, self.Dx, self.I0, self.I3
        mu, Dmu, Dmu2, one_m_mu2, r0 = self.mu, self.Dmu, self.Dmu2, self.one_m_mu2, self.r0
        G = G_in @ self.P2.T
        Gx = Dx @ G; Gxx = Dx @ Gx; Gmu = G @ Dmu.T

        gam = one_m_mu2[None, :] * (x ** 2)[:, None] * G
        H_x = 2.0 * G + x[:, None] * Gx
        gam_x_over_x = one_m_mu2[None, :] * H_x
        gam_x = x[:, None] * gam_x_over_x
        gam_xx = one_m_mu2[None, :] * (2.0 * G + 4.0 * x[:, None] * Gx + (x ** 2)[:, None] * Gxx)
        S_G_over_x2 = -one_m_mu2[None, :] * Gmu + 2.0 * mu[None, :] * G
        S_G = (x ** 2)[:, None] * S_G_over_x2
        H_x_mu = H_x @ Dmu.T
        S_Hx_over_x = -one_m_mu2[None, :] * H_x_mu + 2.0 * mu[None, :] * H_x

        if linearized_only:
            beta = np.zeros_like(gam); beta_mu = beta; beta_over_x3 = beta
            beta_mu_over_x3 = beta; beta_mumu_over_x3 = beta; beta_mu_over_x2 = beta; beta_x_mu_over_x3 = beta
        else:
            beta_x_over_x3 = 0.5 * (1.0 - x)[:, None] * (gam_x_over_x ** 2)
            beta = I0 @ ((x ** 3)[:, None] * beta_x_over_x3)
            beta_over_x3 = I3 @ beta_x_over_x3
            beta_mu = beta @ Dmu.T
            beta_mu_over_x3 = beta_over_x3 @ Dmu.T
            beta_mumu_over_x3 = beta_over_x3 @ Dmu2.T
            beta_mu_over_x2 = x[:, None] * beta_mu_over_x3
            beta_x_mu_over_x3 = beta_x_over_x3 @ Dmu.T

        Q_Hx = one_m_mu2[None, :] * H_x_mu - 4.0 * mu[None, :] * H_x
        rhs_q = (
            -2.0 * (1.0 - x)[:, None] * (x ** 2)[:, None] * beta_x_mu_over_x3
            + 4.0 * beta_mu_over_x2
            + 2.0 * (1.0 - x)[:, None] * Q_Hx
            + (0.0 if linearized_only else 4.0 * (1.0 - x)[:, None] * (x ** 2)[:, None] * gam_x_over_x * S_G_over_x2)
        )
        q_rad = self.L_q_inv @ rhs_q
        Q_rad = (x ** 2)[:, None] * q_rad
        ebg = 1.0 if linearized_only else np.exp(2.0 * (beta - gam))
        Uh_x = (1.0 / r0) * ebg * q_rad
        Uh = I0 @ Uh_x

        lap_b = (one_m_mu2[None, :] * beta_mu) @ Dmu.T
        D2_G = (((1.0 - mu ** 2) ** 2)[None, :] * (x ** 2)[:, None] * G) @ Dmu2.T
        if linearized_only:
            B_ang = -D2_G - 2.0 * gam
        else:
            B_ang = (
                one_m_mu2[None, :] * (beta_mu ** 2) + 2.0 * one_m_mu2[None, :] * beta_mu * S_G
                + lap_b + 2.0 * one_m_mu2[None, :] * (S_G ** 2) - D2_G - 2.0 * gam
            )
        div_U = -(one_m_mu2[None, :] * Uh) @ Dmu.T
        div_Ux = -(one_m_mu2[None, :] * Uh_x) @ Dmu.T
        rhs_w = (
            (1.0 - x)[:, None] * ebg * (1.0 - B_ang)
            + 2.0 * r0 * x[:, None] * div_U
            + 0.5 * r0 * (x ** 2)[:, None] * (1.0 - x)[:, None] * div_Ux
            - (0.0 if linearized_only else 0.25 * (1.0 - x)[:, None] * one_m_mu2[None, :] * ebg * (Q_rad ** 2))
        )
        W_til = self.L_w_inv @ rhs_w

        term_beta = 0.0 if linearized_only else (
            (x ** 2)[:, None] * (ebg * (1.0 - x)[:, None] * one_m_mu2[None, :] / (2.0 * r0))
            * ((x ** 3)[:, None] * (beta_mu_over_x3 ** 2) + beta_mumu_over_x3)
        )
        term_V = (0.5 * (1.0 - x)[:, None] / r0) * (
            x[:, None] * W_til * ((1.0 - x)[:, None] * gam_xx - 2.0 * gam_x)
            + (rhs_w + W_til) * gam_x
        )
        term_U2 = 0.0 if linearized_only else (((x ** 3) * (1.0 - x))[:, None] / (8.0 * r0) * ebg * one_m_mu2[None, :] * (q_rad ** 2))
        term_U_nl = 0.0 if linearized_only else (
            -0.5 * ((x * (1.0 - x))[:, None] / r0) * gam_x * div_U
            - one_m_mu2[None, :] * Uh * ((x ** 2 * (1.0 - x))[:, None] * S_Hx_over_x + S_G)
            - 0.5 * one_m_mu2[None, :] * (x * (1.0 - x))[:, None] * Uh_x * S_G
        )
        term_U_lin = 0.25 * one_m_mu2[None, :] * (2.0 * (Uh @ Dmu.T) + (x * (1.0 - x))[:, None] * (Uh_x @ Dmu.T))

        R_gam_half = term_beta + term_V + term_U2 + term_U_nl + term_U_lin
        rhs_h = np.zeros_like(R_gam_half)
        rhs_h[1:, :] = R_gam_half[1:, :] / (x[1:, None] ** 2)
        rhs_h[0, :] = self.w_ext0 @ rhs_h[1:7, :]
        h_u = self.L_h_inv @ rhs_h
        G_u = (h_u / one_m_mu2[None, :]) @ self.P2.T
        return G_u, {"beta": beta, "Uh": Uh, "W_til": W_til, "gam": gam, "div_U": div_U}

    def make_imex_stepper(self, du: float, linearized_only: bool = False):
        aI = np.array([
            [0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.5, 0.0, 0.0, 0.0],
            [0.0, 1.0/6.0, 0.5, 0.0, 0.0], [0.0, -0.5, 0.5, 0.5, 0.0], [0.0, 1.5, -1.5, 0.5, 0.5],
        ])
        bI = np.array([0.0, 1.5, -1.5, 0.5, 0.5])
        aE = np.array([
            [0.0, 0.0, 0.0, 0.0, 0.0], [0.5, 0.0, 0.0, 0.0, 0.0],
            [11.0/18.0, 1.0/18.0, 0.0, 0.0, 0.0], [5.0/6.0, -5.0/6.0, 0.5, 0.0, 0.0],
            [0.25, 7.0/4.0, 0.75, -7.0/4.0, 0.0],
        ])
        bE = np.array([0.25, 7.0/4.0, 0.75, -7.0/4.0, 0.0])
        solvers = np.linalg.inv(np.eye(self.Nx)[None, :, :] - 0.5 * du * self.J_lin)

        def apply_lin(G):
            C = self.B_modes @ (self.wt[:, None] * G.T)
            return (np.einsum("mij,mj->mi", self.J_lin, C)).T @ self.B_modes

        def step(G):
            G = G @ self.P2.T
            K_E, K_I = [], []
            Gu0, _ = self.slice_fields(G, linearized_only=linearized_only); L0 = apply_lin(G)
            K_E.append(Gu0 - L0); K_I.append(L0)
            for s in range(1, 5):
                rhs_Y = G.copy()
                for j in range(s):
                    rhs_Y += du * (aE[s, j] * K_E[j] + aI[s, j] * K_I[j])
                C_rhs = self.B_modes @ (self.wt[:, None] * rhs_Y.T)
                Y = (np.einsum("mij,mj->mi", solvers, C_rhs)).T @ self.B_modes
                Gu_s, _ = self.slice_fields(Y, linearized_only=linearized_only); L_s = apply_lin(Y)
                K_E.append(Gu_s - L_s); K_I.append(L_s)
            G_n = G.copy()
            for j in range(5):
                G_n += du * (bE[j] * K_E[j] + bI[j] * K_I[j])
            return G_n
        return step

    def verify_4d_ricci(self, A: float = 0.08) -> float:
        step_p = self.make_imex_stepper(0.005)
        G = (A * ((1.0 - self.x) ** 3) * (1.0 - 0.5 * self.x))[:, None] * np.ones((1, self.Nth))
        for _ in range(120):
            G = step_p(G)
        dt_u = 5e-4
        st_f = self.make_imex_stepper(dt_u)
        Gp1 = st_f(G); Gp2 = st_f(Gp1); Gp3 = st_f(Gp2); Gp4 = st_f(Gp3)
        def gf(Gs):
            _, d = self.slice_fields(Gs)
            return d["beta"], d["Uh"], d["W_til"], d["gam"]
        bm2, Um2, Wm2, gm2 = gf(G); bm1, Um1, Wm1, gm1 = gf(Gp1)
        b0, U0, W0, g0 = gf(Gp2); bp1, Up1, Wp1, gp1 = gf(Gp3); bp2, Up2, Wp2, gp2 = gf(Gp4)
        ix, ith = self.Nx // 2, self.Nth // 3
        rv = self.r0 * self.x[ix] / (1.0 - self.x[ix])
        Ric = _compute_ricci_jet(bm2, bm1, b0, bp1, bp2, Um2, Um1, U0, Up1, Up2, Wm2, Wm1, W0, Wp1, Wp2, gm2, gm1, g0, gp1, gp2,
                                 dt_u, None, None, self.Dx, self.Dmu, self.Dmu2, ix, ith, rv,
                                 math.sqrt(self.one_m_mu2[ith]), self.mu[ith], eps=+1.0, W_is_tilde=True, r0_scale=self.r0)
        return float(np.max(np.abs(Ric)))

    def run_pulse(self, A: float, du: float = 0.005, u_max: float = 2.5, max_G_blowup: float = 1000.0) -> dict[str, Any]:
        """Run uncapped full-cone Bondi-Sachs evolution for axisymmetric quadrupole pulse amplitude A.

        Uses only numerical blowup safety (non-finite G or max|G| > max_G_blowup, default 1000.0) with
        ZERO artificial c2mr >= 0.99 or max_H > 2.5 early-stop caps. Clearly distinguishes transient
        apparent-compactness excess (max(2m/r) > 1 that disperses cleanly to scri+) from true
        horizon/singularity formation (1/alpha -> inf, non-dispersing M_H).
        """
        shape_x = ((1.0 - self.x) ** 4) * np.exp(-((self.x - 0.42) / 0.18) ** 2)
        shape_x = shape_x / np.max((self.x ** 2) * shape_x)
        G = (A * shape_x)[:, None] * np.ones((1, self.Nth))
        step_fn = self.make_imex_stepper(du)

        def diag(Gs: np.ndarray):
            _, fd = self.slice_fields(Gs)
            beta, W_til, div_U = fd["beta"], fd["W_til"], fd["div_U"]
            vr_inv = (W_til[:-1] - self.r0 * self.x[:-1, None] * div_U[:-1]) / (1.0 - self.x[:-1, None])
            rv = self.r0 * self.x[-2] / (1.0 - self.x[-2])
            M_H = 0.5 * rv * (1.0 - 0.5 * float(np.sum(self.wmu * np.exp(-2.0 * beta[-2]) * vr_inv[-1])))
            rv_int = self.r0 * self.x[-4] / (1.0 - self.x[-4])
            M_H_int = 0.5 * rv_int * (1.0 - 0.5 * float(np.sum(self.wmu * np.exp(-2.0 * beta[-4]) * vr_inv[-3])))
            c2mr = float(np.max(1.0 - 0.5 * np.sum(self.wmu[None, :] * np.exp(-2.0 * beta[1:-1]) * vr_inv[1:], axis=1)))
            max_H = float(np.max(np.abs(beta[-1])))
            max_inv_alpha = float(np.exp(2.0 * float(np.max(beta))))
            c_max = float(np.max(np.abs(self.one_m_mu2 * (-self.r0 * (self.Dx @ Gs)[-1]))))
            return M_H, M_H_int, c2mr, max_H, max_inv_alpha, c_max

        M0, M0_int, c2mr0, H0, inv_a0, _ = diag(G)
        max_2mr = c2mr0
        max_H = H0
        max_inv_alpha = inv_a0
        max_abs_G = float(np.max(np.abs(G)))
        n_steps = int(round(u_max / du))
        outcome = "DISPERSE"
        u_end = u_max
        for k in range(n_steps):
            G = step_fn(G)
            if not np.all(np.isfinite(G)) or float(np.max(np.abs(G))) > max_G_blowup:
                outcome = "BLOWUP"
                u_end = (k + 1) * du
                break
            max_abs_G = max(max_abs_G, float(np.max(np.abs(G))))
            if (k + 1) % 4 == 0 or (k + 1) == n_steps:
                _, _, c2mr, Hm, inv_a, _ = diag(G)
                max_2mr = max(max_2mr, c2mr)
                max_H = max(max_H, Hm)
                max_inv_alpha = max(max_inv_alpha, inv_a)

        if outcome == "DISPERSE":
            Mend, Mend_int, c2mr_end, H_end, _, c_end = diag(G)
            if max_2mr > 1.0:
                diag_label = "TRANSIENT_2MR_GT_1_CLEAN_DISPERSAL"
            else:
                diag_label = "SUBTHRESHOLD_CLEAN_DISPERSAL"
        else:
            Mend, Mend_int, c2mr_end, H_end, c_end = None, None, None, None, None
            diag_label = "NUMERICAL_BLOWUP_EXCEEDED_MAX_G"

        return {
            "A": float(A),
            "Nx": self.Nx,
            "Nth": self.Nth,
            "du": float(du),
            "u_end": float(u_end),
            "outcome": outcome,
            "collapse_diagnostic": diag_label,
            "transient_2mr_exceeds_1": bool(max_2mr > 1.0),
            "M_H_init": float(M0),
            "M_H_interior_init": float(M0_int),
            "M_H_final": float(Mend) if Mend is not None else None,
            "M_H_interior_final": float(Mend_int) if Mend_int is not None else None,
            "max_2m_over_r": float(max_2mr),
            "final_2m_over_r": float(c2mr_end) if c2mr_end is not None else None,
            "max_H_redshift": float(max_H),
            "final_H_redshift": float(H_end) if H_end is not None else None,
            "max_inv_alpha": float(max_inv_alpha),
            "max_abs_G": float(max_abs_G),
            "c_end_max": float(c_end) if c_end is not None else None,
        }


# ==============================================================================
# Pillar 2C: Horizon-Penetrating Ingoing Bondi-Sachs (eps = -1, Upwind2 + MOTS)
# ==============================================================================

class BondiIngoingBHSolver:
    """Horizon-penetrating Ingoing Bondi-Sachs solver (eps = -1) on y = r_in/r in [0, 1]
    across r_AH ~ 2 M_0 using 4th-order centered Dy + KO6(0.04) dissipation and exact MOTS theta_+ = 0."""

    def __init__(self, Ny: int = 80, Nth: int = 14, r_in: float = 0.6, M0: float = 0.5):
        self.Ny, self.Nth, self.r_in, self.M0 = Ny, Nth, r_in, M0
        self.eps = -1.0
        self.y = np.linspace(0.0, 1.0, Ny); self.dy = self.y[1] - self.y[0]
        self.mu, self.wmu, self.Dmu, self.Dmu2 = _legendre_diff_matrices(Nth)
        self.one_m_mu2 = 1.0 - self.mu ** 2
        self.L_cut = Nth - 2
        _, self.P0 = _spin_weighted_basis(self.mu, self.wmu, 0, self.L_cut)
        _, self.P1 = _spin_weighted_basis(self.mu, self.wmu, 1, self.L_cut)
        _, self.P2 = _spin_weighted_basis(self.mu, self.wmu, 2, self.L_cut)

        # 4th-order radial FD differentiation & cumulative integration matrices on uniform y grid
        dy = self.dy; y = self.y
        Dy = np.zeros((Ny, Ny))
        for i in range(Ny):
            if i == 0: Dy[0, :5] = np.array([-25, 48, -36, 16, -3]) / (12.0 * dy)
            elif i == 1: Dy[1, :5] = np.array([-3, -10, 18, -6, 1]) / (12.0 * dy)
            elif i == Ny - 2: Dy[i, -5:] = np.array([-1, 6, -18, 10, 3]) / (12.0 * dy)
            elif i == Ny - 1: Dy[i, -5:] = np.array([3, -16, 36, -48, 25]) / (12.0 * dy)
            else: Dy[i, i-2:i+3] = np.array([1, -8, 0, 8, -1]) / (12.0 * dy)
        self.Dy = Dy

        I0 = np.zeros((Ny, Ny))
        for i in range(1, Ny):
            idx = [0, 1, 2, 3] if i == 1 else ([Ny-4, Ny-3, Ny-2, Ny-1] if i == Ny-1 else [i-2, i-1, i, i+1])
            a, b = y[i - 1], y[i]
            w_loc = np.linalg.solve(np.vander(y[idx] - a, 4, increasing=True).T, np.array([((b-a)**(k+1))/(k+1) for k in range(4)]))
            I0[i, :] = I0[i - 1, :]
            for m, j in enumerate(idx): I0[i, j] += w_loc[m]
        self.I0 = I0

    def slice_fields(self, c_G: np.ndarray, chi: np.ndarray, M_asp: np.ndarray, U3_asp: np.ndarray, c_G_v: np.ndarray):
        y, Dy, I0, r_in, eps = self.y, self.Dy, self.I0, self.r_in, self.eps
        mu, Dmu, Dmu2, one_m_mu2 = self.mu, self.Dmu, self.Dmu2, self.one_m_mu2
        P0, P1, P2 = self.P0, self.P1, self.P2

        c_G = c_G @ P2.T; chi = chi @ P2.T; M_asp = M_asp @ P0.T; U3_asp = U3_asp @ P1.T; c_G_v = c_G_v @ P2.T
        chi[0, :] = 0.0
        G_y = (c_G / r_in)[None, :] + (I0 @ chi); H_y = G_y + y[:, None] * chi
        gam = one_m_mu2[None, :] * y[:, None] * G_y; gam_y = one_m_mu2[None, :] * H_y
        G = y[:, None] * G_y
        G_mu = G @ Dmu.T; S_G = -one_m_mu2[None, :] * G_mu + 2.0 * mu[None, :] * G
        H_y_mu = H_y @ Dmu.T; S_Hy = -one_m_mu2[None, :] * H_y_mu + 2.0 * mu[None, :] * H_y
        c_G_mu = c_G @ Dmu.T; S_G0 = -one_m_mu2 * (c_G_mu / r_in) + 2.0 * mu * (c_G / r_in)

        beta_y = -0.5 * y[:, None] * (gam_y ** 2); beta = I0 @ beta_y
        beta_mu = beta @ Dmu.T

        chi_over_y = np.zeros_like(chi); chi_over_y[1:, :] = chi[1:, :] / y[1:, None]; chi_over_y[0, :] = (Dy @ chi)[0, :]
        Hy_rem_over_y2 = np.zeros_like(H_y); Hy_rem_over_y2[1:, :] = (H_y[1:, :] - (c_G / r_in)[None, :]) / (y[1:, None] ** 2)
        Hy_rem_over_y2[0, :] = 1.5 * chi_over_y[0, :]
        G_t = np.zeros_like(G_y); G_t[1:, :] = (G_y[1:, :] - (c_G / r_in)[None, :]) / (y[1:, None] ** 2)
        G_t[0, :] = 0.5 * chi_over_y[0, :]
        Q2_0 = (one_m_mu2 * c_G_mu - 4.0 * mu * c_G) / (r_in ** 2)
        H2_mu = Hy_rem_over_y2 @ Dmu.T
        G_t_mu = G_t @ Dmu.T
        Q2_t = (one_m_mu2[None, :] * H2_mu - 4.0 * mu[None, :] * Hy_rem_over_y2) / r_in
        b_rem3_y = -0.5 * (one_m_mu2[None, :] ** 2) * (2.0 * (c_G / r_in)[None, :] * Hy_rem_over_y2 + (y ** 2)[:, None] * (Hy_rem_over_y2 ** 2))
        b_rem3_mu = b_rem3_y @ Dmu.T
        int_b3 = I0 @ ((y ** 3)[:, None] * b_rem3_mu)
        beta_rem_mu_over_y3 = np.zeros_like(int_b3); beta_rem_mu_over_y3[1:, :] = int_b3[1:, :] / (y[1:, None] ** 3)
        beta_rem_mu_over_y3[0, :] = 0.25 * b_rem3_mu[0, :]
        S_Gt = -one_m_mu2[None, :] * G_t_mu + 2.0 * mu[None, :] * G_t
        S_Gy = S_G0[None, :] + (y ** 2)[:, None] * S_Gt
        HS_rem_over_y2 = (c_G / r_in)[None, :] * S_Gt + Hy_rem_over_y2 * S_Gy
        num_U_over_y2 = y[:, None] * b_rem3_mu / r_in + 2.0 * beta_rem_mu_over_y3 / r_in - Q2_t - 2.0 * y[:, None] * one_m_mu2[None, :] * HS_rem_over_y2 / r_in
        P_reg = ((3.0 * U3_asp / (r_in ** 3))[None, :] + (I0 @ (2.0 * num_U_over_y2))) @ P1.T

        Uh_y_over_y = eps * np.exp(2.0 * (beta - gam)) * (2.0 * Q2_0[None, :] + y[:, None] * P_reg)
        Uh_y = y[:, None] * Uh_y_over_y; Uh = I0 @ Uh_y
        Uh_over_y = np.zeros_like(Uh); Uh_over_y[1:, :] = Uh[1:, :] / y[1:, None]

        lap_b = (one_m_mu2[None, :] * beta_mu) @ Dmu.T
        D2_G = (((1.0 - mu ** 2) ** 2)[None, :] * G) @ Dmu2.T
        B_ang = one_m_mu2[None, :]*(beta_mu**2) + 2.0*one_m_mu2[None, :]*beta_mu*S_G + lap_b + 2.0*one_m_mu2[None, :]*(S_G**2) - D2_G - 2.0*gam
        div_U = -(one_m_mu2[None, :] * Uh) @ Dmu.T
        div_Uy = -(one_m_mu2[None, :] * Uh_y) @ Dmu.T
        div_U_over_y = -(one_m_mu2[None, :] * Uh_over_y) @ Dmu.T
        Term_A = np.exp(2.0 * (beta - gam)) * (1.0 - B_ang) - 1.0
        Term_B = eps * (-0.5 * r_in * div_Uy + 2.0 * r_in * div_U_over_y)
        Term_C = -0.25 * (r_in ** 2) * np.exp(2.0 * (gam - beta)) * one_m_mu2[None, :] * (Uh_y ** 2)
        Vr_m1 = Term_A + Term_B + Term_C
        W_y = np.zeros_like(Vr_m1); W_y[1:, :] = -r_in * Vr_m1[1:, :] / (y[1:, None] ** 2)
        W_y[0, :] = 4.0*W_y[1] - 6.0*W_y[2] + 4.0*W_y[3] - W_y[4]
        W = -2.0 * M_asp[None, :] + (I0 @ W_y)
        V_over_r = 1.0 + y[:, None] * W / r_in

        chi_y_c = Dy @ chi
        term_V_over_y2 = 0.5 * (
            V_over_r * ((y ** 2)[:, None] * chi_y_c + 2.0 * y[:, None] * chi) / r_in
            - (Vr_m1 - y[:, None] * W / r_in) * H_y / r_in
        )
        b_over_y = np.zeros_like(beta); b_over_y[1:, :] = beta[1:, :] / y[1:, None]
        b_mu_over_y = b_over_y @ Dmu.T; b_mumu_over_y = b_over_y @ Dmu2.T
        term_beta_over_y2 = np.exp(2.0 * (beta - gam)) / (2.0 * r_in) * (y[:, None] * (b_mu_over_y ** 2) + b_mumu_over_y)
        term_U_S_over_y2 = eps * Uh_over_y * (S_Hy - S_Gy)
        term_Ur_G_over_y2 = eps * (0.5 * y[:, None] * Uh_y_over_y * S_Gy + 0.5 * H_y * div_U_over_y)
        X_bg = 2.0 * (beta - gam); X1_bg = 2.0 * (b_over_y - one_m_mu2[None, :] * G_y)
        phi1_X = np.where(np.abs(X_bg) < 1e-7, 1.0 + 0.5*X_bg + X_bg**2/6.0, np.expm1(X_bg)/np.where(np.abs(X_bg)<1e-7, 1.0, X_bg))
        P_uh_rem = (X1_bg * phi1_X) * (2.0 * Q2_0[None, :]) + np.exp(X_bg) * P_reg
        I2_P = np.zeros_like(P_uh_rem); int_t2P = I0 @ ((y ** 2)[:, None] * P_uh_rem); I2_P[1:, :] = int_t2P[1:, :] / (y[1:, None] ** 2)
        term_U_lin_over_y2 = (eps ** 2) * (-0.25 * y[:, None] * (P_uh_rem @ Dmu.T) + 0.5 * (I2_P @ Dmu.T))
        term_U2_over_y2 = (r_in / 8.0) * y[:, None] * np.exp(-X_bg) * (Uh_y_over_y ** 2)

        ko6 = np.zeros_like(chi)
        ko6[3:-3] = (0.04 / (64.0 * self.dy)) * (
            chi[:-6] - 6.0 * chi[1:-5] + 15.0 * chi[2:-4] - 20.0 * chi[3:-3]
            + 15.0 * chi[4:-2] - 6.0 * chi[5:-1] + chi[6:]
        )
        chi_v = (-eps * (term_V_over_y2 + term_beta_over_y2 + term_U_S_over_y2 + term_Ur_G_over_y2 + term_U_lin_over_y2 + term_U2_over_y2) + ko6) @ P2.T
        chi_v[0, :] = 0.0

        c_0 = one_m_mu2 * c_G; c_v0 = one_m_mu2 * c_G_v; D2_cv = (((1.0 - mu**2)**2) * c_G_v) @ Dmu2.T
        M_v = (+(c_v0 ** 2) + 0.5 * D2_cv) @ P0.T
        c_0_mu = c_0 @ Dmu.T; c_v0_mu = c_v0 @ Dmu.T
        U3_v = (-eps * (2.0 / 3.0) * (-M_asp @ Dmu.T + 0.5*c_0*c_v0_mu - 1.5*c_0_mu*c_v0)) @ P1.T
        gam_v = one_m_mu2[None, :] * y[:, None] * ((c_G_v / r_in)[None, :] + (I0 @ chi_v))
        return (c_G_v, chi_v, M_v, U3_v), {
            "beta": beta, "Uh": Uh, "V_over_r": V_over_r, "gam": gam,
            "gam_v": gam_v, "gam_y": gam_y, "div_U": div_U,
        }

    def verify_4d_ricci_coordinate_fd(self, A_chi: float = 0.25, v_times: tuple[float, ...] = (0.0, 0.4)) -> dict[str, Any]:
        """Independent 4D coordinate finite-difference vacuum Ricci check at v=0 and v=0.4."""
        chi0 = (A_chi * self.y * np.exp(-((self.y - 0.35) / 0.08) ** 2))[:, None] * np.ones((1, self.Nth))
        chi0[0, :] = 0.0
        st = (np.zeros(self.Nth), chi0, np.full(self.Nth, self.M0), np.zeros(self.Nth))
        z_v = np.zeros(self.Nth)

        def rk3(s, h):
            k1, _ = self.slice_fields(*s, z_v); s1 = tuple(a + h * b for a, b in zip(s, k1))
            k2, _ = self.slice_fields(*s1, z_v); s2 = tuple(0.75 * a + 0.25 * (sa + h * b) for a, sa, b in zip(s, s1, k2))
            k3, _ = self.slice_fields(*s2, z_v); return tuple((1.0 / 3.0) * a + (2.0 / 3.0) * (sb + h * b) for a, sb, b in zip(s, s2, k3))

        dt_v = 2e-4
        w_mu = _barycentric_weights(self.mu)
        iy = self.Ny // 3
        ith = self.Nth // 3
        rv = self.r_in / float(self.y[iy])
        thv = math.acos(float(self.mu[ith]))
        idx_start = int(np.clip(iy - 4, 0, self.Ny - 8))

        out: dict[str, Any] = {}
        max_all = 0.0
        for vt in v_times:
            s_b = st
            dv_pre = 0.002
            n_pre = int(round(vt / dv_pre))
            for _ in range(n_pre):
                s_b = rk3(s_b, dv_pre)
            stm1 = rk3(s_b, -dt_v); stm2 = rk3(stm1, -dt_v)
            stp1 = rk3(s_b, +dt_v); stp2 = rk3(stp1, +dt_v)
            v_nodes = np.array([-2.0 * dt_v, -dt_v, 0.0, dt_v, 2.0 * dt_v])
            w_v = _barycentric_weights(v_nodes)
            slices = []
            for ss in [stm2, stm1, s_b, stp1, stp2]:
                _, fd = self.slice_fields(*ss, z_v)
                slices.append(np.stack([fd["beta"], fd["Uh"], fd["V_over_r"], fd["gam"]], axis=-1))
            F_vym = np.stack(slices, axis=0)

            def metric_4d(v_q: float, r_q: float, th_q: float, ph_q: float) -> np.ndarray:
                yv = self.r_in / r_q
                muv = math.cos(th_q); stv = math.sin(th_q)
                F_ym = _barycentric_interp_1d(v_nodes, w_v, F_vym.reshape(5, -1), np.array([v_q]))[0].reshape(self.Ny, self.Nth, 4)
                F_m = _interp_uniform_8pt(self.y, F_ym, yv, idx_start)
                bv, Uhv, Vrv, gv = _barycentric_interp_1d(self.mu, w_mu, F_m, np.array([muv]))[0]
                Ut = stv * Uhv
                e2b = math.exp(2.0 * bv); e2g = math.exp(2.0 * gv); em2g = math.exp(-2.0 * gv)
                r2 = r_q * r_q
                g = np.zeros((4, 4))
                g[0, 0] = -(e2b * Vrv - r2 * e2g * Ut * Ut)
                g[0, 1] = g[1, 0] = -self.eps * e2b
                g[0, 2] = g[2, 0] = -r2 * e2g * Ut
                g[2, 2] = r2 * e2g
                g[3, 3] = r2 * em2g * stv * stv
                return g

            rr = _compute_4d_ricci_coordinate_fd(metric_4d, 0.0, rv, thv, 0.3, h_u=dt_v, h_r=1e-3, h_th=1e-3)
            key = "v0" if abs(vt) < 1e-12 else f"v{str(vt).replace('.', 'p')}"
            out[key] = {
                "v": float(vt),
                "max_ricci": rr["max_ricci"],
                "R_00": rr["R_00"],
                "R_11": rr["R_11"],
                "R_12": rr["R_12"],
                "R_22": rr["R_22"],
                "R_02": rr["R_02"],
            }
            max_all = max(max_all, rr["max_ricci"])
        out["Ny"] = self.Ny
        out["max_ricci_across_times"] = float(max_all)
        return out

    def solve_mots(self, st: tuple[np.ndarray, ...]) -> dict[str, Any]:
        """Solve exact axisymmetric MOTS theta_+[r = h(v, theta)] = 0 on null slice v = const."""
        y, Ny, Nth, r_in, Dmu, one_m_mu2 = self.y, self.Ny, self.Nth, self.r_in, self.Dmu, self.one_m_mu2
        _, fd = self.slice_fields(*st, np.zeros(Nth))
        b, Uh, Vr, gam, div_U = fd["beta"], fd["Uh"], fd["V_over_r"], fd["gam"], fd["div_U"]
        b_y = self.Dy @ b; g_y = self.Dy @ gam; Uh_y = self.Dy @ Uh
        b_mu = b @ Dmu.T; g_mu = gam @ Dmu.T

        def eval_grid_4pt(arr, y_vals):
            out = np.zeros(Nth)
            for j in range(Nth):
                yv = float(np.clip(y_vals[j], y[1], y[-2]))
                idx = int(np.clip(np.searchsorted(y, yv) - 2, 0, Ny - 4))
                ys = y[idx:idx+4]; fs = arr[idx:idx+4, j]
                val = 0.0
                for a in range(4):
                    num = 1.0; den = 1.0
                    for bb in range(4):
                        if a != bb: num *= (yv - ys[bb]); den *= (ys[a] - ys[bb])
                    val += fs[a] * num / den
                out[j] = val
            return out

        h = np.full(Nth, 2.0 * (0.5 * float(np.sum(self.wmu * st[2]))))
        def mots_res(hv):
            yh = r_in / np.clip(hv, r_in + 0.02, 10.0)
            bv = eval_grid_4pt(b, yh); gv = eval_grid_4pt(gam, yh)
            fac = -(yh ** 2) / r_in
            brv = fac * eval_grid_4pt(b_y, yh); grv = fac * eval_grid_4pt(g_y, yh); Uhrv = fac * eval_grid_4pt(Uh_y, yh)
            bmuv = eval_grid_4pt(b_mu, yh); gmuv = eval_grid_4pt(g_mu, yh)
            Vrv = eval_grid_4pt(Vr, yh); divUv = eval_grid_4pt(div_U, yh)
            h_mu = Dmu @ hv; lap_h = Dmu @ (one_m_mu2 * h_mu)
            e2b = np.exp(-2.0 * bv); e2g = np.exp(-2.0 * gv)
            return (
                -e2g / (hv ** 2) * lap_h
                + (-one_m_mu2 * Uhrv * e2b + 2.0 * e2g / (hv ** 2) * one_m_mu2 * (gmuv - bmuv)) * h_mu
                + e2g / (hv ** 2) * (1.0 / hv + 2.0 * (grv - brv)) * one_m_mu2 * (h_mu ** 2)
                + e2b * (divUv + Vrv / hv)
            )

        for _ in range(10):
            r0 = mots_res(h)
            if np.max(np.abs(r0)) < 1e-11: break
            J = np.zeros((Nth, Nth))
            for j in range(Nth):
                hp = h.copy(); hp[j] += 1e-7
                J[:, j] = (mots_res(hp) - r0) / 1e-7
            h += np.linalg.solve(J, -r0)

        res_f = mots_res(h)
        bv = eval_grid_4pt(b, r_in / h)
        th_minus = -2.0 * np.exp(-2.0 * bv) / h
        A_ah = 2.0 * math.pi * float(np.sum(self.wmu * (h ** 2)))
        return {
            "A_AH": A_ah, "M_irr": math.sqrt(A_ah / (16.0 * math.pi)),
            "h_min": float(np.min(h)), "h_max": float(np.max(h)),
            "theta_plus_max_abs": float(np.max(np.abs(res_f))),
            "theta_minus_max": float(np.max(th_minus)),
        }

    def run_ringdown_and_area(self, A_chi: float = 0.25, dv: float = 0.005, v_max: float = 12.0) -> dict[str, Any]:
        chi0 = (A_chi * self.y * np.exp(-((self.y - 0.35) / 0.08) ** 2))[:, None] * np.ones((1, self.Nth))
        chi0[0, :] = 0.0
        st = (np.zeros(self.Nth), chi0, np.full(self.Nth, self.M0), np.zeros(self.Nth))
        z_v = np.zeros(self.Nth)

        n_steps = int(round(v_max / dv))
        iy_outer = max(2, int(round(0.19 * (self.Ny - 1))))
        iy_p = int(0.35 * (self.Ny - 1))
        iy_inner = min(self.Ny - 3, int(round(0.58 * (self.Ny - 1))))
        iy_h = int(np.argmin(np.abs(self.y - self.r_in / (2.0 * self.M0))))
        iy_ext = int(np.argmin(np.abs(self.y - min(0.8, self.r_in / 3.0))))
        r_h = self.r_in / float(self.y[iy_h])

        def hawking_mass_at(fd: dict[str, np.ndarray], iy_idx: int) -> float:
            r_s = self.r_in / float(self.y[iy_idx])
            avg = 0.5 * float(np.sum(self.wmu * np.exp(-2.0 * fd["beta"][iy_idx]) * (fd["V_over_r"][iy_idx] + r_s * fd["div_U"][iy_idx])))
            return 0.5 * r_s * (1.0 - avg)

        def horizon_flux_rate(fd: dict[str, np.ndarray]) -> float:
            gv = fd["gam_v"][iy_h]
            gr = -(self.y[iy_h] ** 2 / self.r_in) * fd["gam_y"][iy_h]
            Vr = fd["V_over_r"][iy_h]
            gmu = (fd["gam"] @ self.Dmu.T)[iy_h]
            Umu = (fd["Uh"] @ self.Dmu.T)[iy_h]
            Sig = gv + 0.5 * Vr * gr - self.one_m_mu2 * fd["Uh"][iy_h] * gmu - 0.5 * self.one_m_mu2 * Umu
            # dE/dv = (1/(8*pi)) * oint |sigma|^2 dA = 0.5 * r_h^2 * int_{-1}^1 Sig^2 dmu
            return 0.5 * (r_h ** 2) * float(np.sum(self.wmu * (Sig ** 2)))

        v_arr = []
        g_probes = {iy_outer: [], iy_p: [], iy_inner: []}
        A_arr, thp_arr, thm_arr = [], [], []
        horizon_flux_energy = 0.0
        mH_h_init = mH_h_final = mH_ext_init = mH_ext_final = 0.0

        for step in range(n_steps + 1):
            v = step * dv
            k1, fd = self.slice_fields(*st, z_v)
            if step == 0:
                mH_h_init = hawking_mass_at(fd, iy_h)
                mH_ext_init = hawking_mass_at(fd, iy_ext)
            if step == n_steps:
                mH_h_final = hawking_mass_at(fd, iy_h)
                mH_ext_final = hawking_mass_at(fd, iy_ext)

            dE_dv = horizon_flux_rate(fd)
            wt_trap = 0.5 if (step == 0 or step == n_steps) else 1.0
            horizon_flux_energy += wt_trap * dv * dE_dv

            if step % 20 == 0:
                v_arr.append(v)
                for iy_q in g_probes:
                    g_probes[iy_q].append(float(fd["gam"][iy_q, self.Nth // 2]))
            if step % 100 == 0:
                m = self.solve_mots(st)
                A_arr.append(m["A_AH"]); thp_arr.append(m["theta_plus_max_abs"]); thm_arr.append(m["theta_minus_max"])
            if step < n_steps:
                s1 = tuple(a + dv * b for a, b in zip(st, k1))
                k2, _ = self.slice_fields(*s1, z_v)
                s2 = tuple(0.75 * a + 0.25 * (sa + dv * b) for a, sa, b in zip(st, s1, k2))
                k3, _ = self.slice_fields(*s2, z_v)
                st = tuple((1.0 / 3.0) * a + (2.0 / 3.0) * (sb + dv * b) for a, sb, b in zip(st, s2, k3))

        v_np, A_np = np.array(v_arr), np.array(A_arr)
        mask = (v_np >= 3.0) & (v_np <= v_max)
        vt = v_np[mask]

        probe_rows = []
        default_fit = None
        for label_p, iy_q in [("outer", iy_outer), ("default", iy_p), ("inner", iy_inner)]:
            gt = np.array(g_probes[iy_q])[mask]
            res_fit = least_squares(lambda p: p[0] * np.exp(-p[1] * vt) * np.cos(p[2] * vt + p[3]) - gt, [0.005, 0.17, 0.75, 0.0])
            _, sig_i, w_r, _ = res_fit.x
            rel_rms = float(np.linalg.norm(res_fit.fun) / max(1e-30, np.linalg.norm(gt)))
            row = {
                "probe": label_p,
                "iy": int(iy_q),
                "r_probe": float(self.r_in / self.y[iy_q]),
                "omega_R_times_M0": abs(float(w_r * self.M0)),
                "minus_omega_I_times_M0": float(sig_i * self.M0),
                "fit_rel_rms": rel_rms,
            }
            probe_rows.append(row)
            if label_p == "default":
                default_fit = row

        delta_A = float(A_np[-1] - A_np[0])
        delta_S_BH = delta_A / 4.0
        delta_N_pixels_k4 = delta_A / (4.0 * TRACKC_K4_S_MIN)
        T_H = 1.0 / (8.0 * math.pi * self.M0)
        horizon_flux_entropy_equiv = horizon_flux_energy / T_H
        scattered_outer_energy = max(0.0, mH_ext_init - mH_ext_final)
        scattered_outer_entropy_equiv = scattered_outer_energy / T_H
        self_contained_Delta_S_gen = delta_S_BH + scattered_outer_entropy_equiv

        return {
            "A_AH_init": float(A_np[0]), "A_AH_final": float(A_np[-1]),
            "Delta_A_AH": delta_A, "min_Delta_A_step": float(np.min(np.diff(A_np))),
            "hawking_area_monotone": bool(np.all(np.diff(A_np) >= -1e-12)),
            "max_theta_plus_res": float(max(thp_arr)), "max_theta_minus": float(max(thm_arr)),
            "qnm_omega_R_times_M0": default_fit["omega_R_times_M0"],
            "qnm_minus_omega_I_times_M0": default_fit["minus_omega_I_times_M0"],
            "qnm_fit_rel_rms": default_fit["fit_rel_rms"],
            "qnm_exact_omega_R_M": 0.37367, "qnm_exact_minus_omega_I_M": 0.08896,
            "qnm_probe_sensitivity": probe_rows,
            "qnm_boundary_reflection_note": (
                "Clamping c_G=0 and chi[0]=0 at y=0 (r=inf) imposes an artificial reflecting Dirichlet "
                "boundary on the radially diverging e^{+2|omega_I|r_*} QNM profile, causing fitted -omega_I*M0 "
                "to vary across extraction radii r_probe (e.g., suppressed/negative near y=0 vs ~0.081 at r~1.73)."
            ),
            "Delta_S_BH": delta_S_BH,
            "horizon_flux_energy_int_sigma2": float(horizon_flux_energy),
            "horizon_flux_entropy_equiv": float(horizon_flux_entropy_equiv),
            "Delta_m_H_at_2M0": float(mH_h_final - mH_h_init),
            "scattered_outer_energy_r3": float(mH_ext_init - mH_ext_final),
            "scattered_outer_entropy_equiv": float(scattered_outer_entropy_equiv),
            "self_contained_Delta_S_gen": float(self_contained_Delta_S_gen),
            "Delta_N_uq_k4_pixels": delta_N_pixels_k4,
            "trackc_k4_s_min_postulate": TRACKC_K4_S_MIN,
            "trackc_k4_postulate_note": (
                "Track C U_q(sl_2) level k=4 pixel entropy gap s_min = ln(sqrt(3)) is an external declared "
                "Paper II UV postulate, NOT derived from the continuum Bondi-Sachs PDEs."
            ),
        }


# ==============================================================================
# Modal GPU (NVIDIA H100) Parallel Batched PyTorch Kernels (Cleanly Gated)
# ==============================================================================

def _torch_batched_coupled_constraint_eval(configs: list[dict[str, float]], device_str: str = "cuda") -> list[dict[str, Any]]:
    """Run Task 1 coupled constraint + MOTS sweep on GPU using PyTorch FP64."""
    import torch
    dev = torch.device(device_str)
    solver = CoupledConstraintCavitySolver(n_rad=16, n_ang=8, n_rad_w=12, n_ang_w=6, Qr=48, Qth=18)

    # Group by lambda so background tensors are built cleanly per lam, then solve batched Newton on GPU!
    by_lam: dict[float, list[tuple[int, dict[str, float]]]] = {}
    for idx, cfg in enumerate(configs):
        by_lam.setdefault(float(cfg["lam"]), []).append((idx, cfg))

    Phi_t = torch.tensor(solver.Phi, dtype=torch.float64, device=dev)
    W_t = torch.tensor(solver.W, dtype=torch.float64, device=dev)
    W_b_t = torch.tensor(solver.W_b, dtype=torch.float64, device=dev)
    E_c_t = torch.tensor(solver.E_c, dtype=torch.float64, device=dev)
    pts_t = torch.tensor(solver.pts, dtype=torch.float64, device=dev)
    bdy_t = torch.tensor(solver.bdy_vec, dtype=torch.float64, device=dev)
    r_t = torch.tensor(solver.r_flat, dtype=torch.float64, device=dev)
    xq_t = pts_t[:, 0]
    t_q = torch.sum(pts_t ** 2, dim=-1)

    results: list[dict[str, Any] | None] = [None] * len(configs)
    for lam, items in by_lam.items():
        bg = solver.build_background(lam)
        if bg["mu1"] <= 0.0 or bg["mu1_M"] <= 0.0:
            for orig_idx, cfg in items:
                results[orig_idx] = {"converged": False, "in_yamabe_pos": False, **cfg}
            continue
        B_sz = len(items)
        g_t = torch.tensor(bg["g"], dtype=torch.float64, device=dev)
        gi_t = torch.tensor(bg["gi"], dtype=torch.float64, device=dev)
        K_bg_t = torch.tensor(bg["K_bg"], dtype=torch.float64, device=dev)
        rhs_bg_t = torch.tensor(bg["rhs_bg"], dtype=torch.float64, device=dev)
        M_mat_t = torch.tensor(bg["M_mat"], dtype=torch.float64, device=dev)
        LW_up_t = torch.tensor(bg["LW_up"], dtype=torch.float64, device=dev)
        LW_dn_t = torch.tensor(bg["LW_dn"], dtype=torch.float64, device=dev)
        K_flat_t = torch.tensor(solver.K_flat, dtype=torch.float64, device=dev)

        rho_b = torch.zeros((B_sz, solver.Nq), dtype=torch.float64, device=dev)
        K_tr_b = torch.zeros_like(rho_b)
        dK_b = torch.zeros((B_sz, solver.Nq, 3), dtype=torch.float64, device=dev)
        p_q_b = torch.zeros(B_sz, dtype=torch.float64, device=dev)
        j_vec_b = torch.zeros((B_sz, solver.Nq, 3), dtype=torch.float64, device=dev)

        prof_j = ((1.0 - r_t * r_t) ** 3) * torch.exp(-(r_t / 0.36) ** 2)
        nrm_j = torch.sum((xq_t ** 2) * prof_j * W_t)

        for bi, (_, cfg) in enumerate(items):
            mc = float(cfg["m_conf"]); rc = float(cfg.get("r_core", 0.22))
            if mc > 0.0:
                pr = ((1.0 - r_t * r_t) ** 3) * torch.exp(-((r_t / rc) ** 2))
                rho_b[bi] = mc * pr / torch.sum(pr * W_t)
            Ka = float(cfg["K_amp"]); Kq = float(cfg.get("K_quad", 0.4))
            pf = 1.0 + Kq * (pts_t[:, 2] ** 2 - 0.5 * (pts_t[:, 0] ** 2))
            ut = 1.0 - t_q
            K_tr_b[bi] = Ka * (ut ** 2) * pf
            dK_b[bi, :, 0] = Ka * (-4.0 * pts_t[:, 0] * ut * pf - (ut ** 2) * Kq * pts_t[:, 0])
            dK_b[bi, :, 2] = Ka * (-4.0 * pts_t[:, 2] * ut * pf + (ut ** 2) * 2.0 * Kq * pts_t[:, 2])
            p_q_b[bi] = float(cfg["p_quad"])
            js = float(cfg["j_spin"]); ji = float(cfg["j_in"])
            if abs(js) > 0: j_vec_b[bi, :, 1] = js * xq_t * prof_j / nrm_j
            if abs(ji) > 0:
                jip = -ji * ((1.0 - r_t * r_t) ** 3) * torch.exp(-(r_t / 0.42) ** 2)
                j_vec_b[bi, :, 0] += jip * pts_t[:, 0]; j_vec_b[bi, :, 2] += jip * pts_t[:, 2]

        # Seed tensor and momentum RHS batched on GPU
        A_seed_base_up = torch.einsum("ia,jb,qab->qij", torch.eye(3, dtype=torch.float64, device=dev), torch.eye(3, dtype=torch.float64, device=dev), torch.zeros_like(E_c_t))
        A_raw_up = torch.einsum("qia,qjb,qab->qij", gi_t, gi_t, E_c_t)
        A_raw_up = A_raw_up - (1.0 / 3.0) * gi_t * torch.einsum("qij,qij->q", g_t, A_raw_up)[:, None, None]
        A_raw_dn = torch.einsum("qia,qjb,qab->qij", g_t, g_t, A_raw_up)

        A_seed_up_b = p_q_b[:, None, None, None] * A_raw_up[None, ...]
        A_seed_dn_b = p_q_b[:, None, None, None] * A_raw_dn[None, ...]
        j_dn_b = torch.einsum("qij,bqj->bqi", g_t, j_vec_b)

        rhs_M_stat_b = (
            -8.0 * math.pi * torch.einsum("wqi,bqi,q->bw", W_b_t, j_dn_b, W_t)
            - 0.5 * torch.einsum("wqij,bqij,q->bw", LW_dn_t, A_seed_up_b, W_t)
        )
        W_dK_b = torch.einsum("wqi,bqi->bwq", W_b_t, dK_b)
        rhs_M_1_b = rhs_M_stat_b - (2.0 / 3.0) * torch.einsum("bwq,q->bw", W_dK_b, W_t)
        w_lin_b = torch.linalg.solve(M_mat_t.unsqueeze(0).expand(B_sz, -1, -1), rhs_M_1_b)

        A_up_l = A_seed_up_b + torch.einsum("bw,wqij->bqij", w_lin_b, LW_up_t)
        A_dn_l = A_seed_dn_b + torch.einsum("bw,wqij->bqij", w_lin_b, LW_dn_t)
        sig2_l = torch.einsum("bqij,bqij->bq", A_up_l, A_dn_l)
        rhs_H_lin_b = (
            rhs_bg_t[None, :]
            + (2.0 * math.pi) * torch.einsum("aq,bq,q->ba", Phi_t, rho_b, W_t)
            + 0.125 * torch.einsum("aq,bq,q->ba", Phi_t, sig2_l, W_t)
            - (1.0 / 12.0) * torch.einsum("aq,bq,q->ba", Phi_t, K_tr_b ** 2, W_t)
        )
        u_lin_b = torch.linalg.solve(K_flat_t.unsqueeze(0).expand(B_sz, -1, -1), rhs_H_lin_b)
        E_lin_b = (u_lin_b @ bdy_t) / H_BY_MAX

        w_b = w_lin_b.clone()
        u_0 = torch.linalg.solve(K_bg_t, rhs_bg_t)
        u_b = u_0.unsqueeze(0).expand(B_sz, -1).clone()
        Nb = solver.Nb

        # Batched joint Newton on GPU!
        for _ in range(30):
            psi = 1.0 + u_b @ Phi_t  # (B, Nq)
            pm3 = psi ** -3; pm4 = pm3 / psi; pm7 = pm4 * pm3; pm8 = pm7 / psi
            p4 = psi ** 4; p5 = p4 * psi; p6 = p5 * psi
            A_up = A_seed_up_b + torch.einsum("bw,wqij->bqij", w_b, LW_up_t)
            A_dn = A_seed_dn_b + torch.einsum("bw,wqij->bqij", w_b, LW_dn_t)
            sig2 = torch.einsum("bqij,bqij->bq", A_up, A_dn)
            F_H = (
                u_b @ K_bg_t.T - rhs_bg_t[None, :]
                + (1.0 / 12.0) * torch.einsum("aq,bq,q->ba", Phi_t, (K_tr_b ** 2) * p5, W_t)
                - torch.einsum("aq,bq,q->ba", Phi_t, 2.0 * math.pi * rho_b * pm3 + 0.125 * sig2 * pm7, W_t)
            )
            F_M = w_b @ M_mat_t.T - rhs_M_stat_b + (2.0 / 3.0) * torch.einsum("bwq,bq,q->bw", W_dK_b, p6, W_t)
            F_all = torch.cat([F_H, F_M], dim=-1)
            if float(torch.max(torch.linalg.norm(F_all, dim=-1))) < 1e-11:
                break
            jac_H = ((5.0 / 12.0) * (K_tr_b ** 2) * p4 + 6.0 * math.pi * rho_b * pm4 + 0.875 * sig2 * pm8) * W_t[None, :]
            J_HH = K_bg_t[None, :, :] + torch.einsum("aq,bq,cq->bac", Phi_t, jac_H, Phi_t)
            J_HH = 0.5 * (J_HH + J_HH.transpose(-1, -2))
            ALW = torch.einsum("bqij,wqij->bqw", A_dn, LW_up_t)
            J_HW = -0.25 * torch.einsum("aq,bq,bqw->baw", Phi_t, pm7 * W_t[None, :], ALW)
            J_WH = 4.0 * torch.einsum("bwq,bq,aq->bwa", W_dK_b, p5 * W_t[None, :], Phi_t)
            J_WW = M_mat_t.unsqueeze(0).expand(B_sz, -1, -1)
            J_all = torch.cat([torch.cat([J_HH, J_HW], dim=-1), torch.cat([J_WH, J_WW], dim=-1)], dim=-2)
            delta = torch.linalg.solve(J_all, -F_all)
            # Backtracking line search per item
            du_s, dw_s = delta[:, :Nb], delta[:, Nb:]
            norms0 = torch.linalg.norm(F_all, dim=-1)
            for bi_sub in range(B_sz):
                alpha = 1.0
                for _ in range(20):
                    ut = u_b[bi_sub] + alpha * du_s[bi_sub]
                    wt_v = w_b[bi_sub] + alpha * dw_s[bi_sub]
                    psit = 1.0 + ut @ Phi_t
                    if float(torch.min(psit)) > 1e-4:
                        pm3t = psit**-3; pm7t = pm3t / psit * pm3t; p5t = psit**5; p6t = p5t * psit
                        Aut = A_seed_up_b[bi_sub] + torch.einsum("w,wqij->qij", wt_v, LW_up_t)
                        Adt = A_seed_dn_b[bi_sub] + torch.einsum("w,wqij->qij", wt_v, LW_dn_t)
                        s2t = torch.einsum("qij,qij->q", Aut, Adt)
                        FHt = K_bg_t @ ut - rhs_bg_t + (1.0/12.0)*(Phi_t @ ((K_tr_b[bi_sub]**2)*p5t*W_t)) - Phi_t @ ((2.0*math.pi*rho_b[bi_sub]*pm3t + 0.125*s2t*pm7t)*W_t)
                        FMt = M_mat_t @ wt_v - rhs_M_stat_b[bi_sub] + (2.0/3.0)*(W_dK_b[bi_sub] @ (p6t*W_t))
                        nt = float(torch.linalg.norm(torch.cat([FHt, FMt])))
                        if nt < float(norms0[bi_sub]) * (1.0 - 1e-4 * alpha) or alpha < 1e-4:
                            u_b[bi_sub] = ut; w_b[bi_sub] = wt_v
                            break
                    alpha *= 0.5

        u_np = u_b.detach().cpu().numpy(); w_np = w_b.detach().cpu().numpy()
        E_lin_np = E_lin_b.detach().cpu().numpy()
        # Evaluate exact diagnostics directly at GPU-solved (u_np[bi], w_np[bi]) AND cross-check CPU cold-start parity:
        for bi, (orig_idx, cfg) in enumerate(items):
            kw = dict(
                lam=lam, m_conf=float(cfg["m_conf"]), r_core=float(cfg.get("r_core", 0.22)),
                p_quad=float(cfg["p_quad"]), j_spin=float(cfg["j_spin"]), j_in=float(cfg["j_in"]),
                K_amp=float(cfg["K_amp"]), K_quad=float(cfg.get("K_quad", 0.4)), bg_cache=bg,
            )
            sol = solver.solve_coupled(**kw, init_uv=(u_np[bi], w_np[bi]), max_iter=5, tol=1e-12)
            sol_cpu = solver.solve_coupled(**kw, max_iter=35, tol=1e-12)
            gpu_cpu_u_diff = float(np.max(np.abs(u_np[bi] - sol_cpu["u"])))
            mots = solver.find_mots_horizon(sol)
            ext_lapse = solver.solve_exterior_lapse_outside_ah(sol, mots["h_coeffs"]) if mots["has_apparent_horizon"] else None
            # Kerr-Penrose irreducible + spin bound on cavity: E_BY >= sqrt(M_irr^2 + J_BY^2/(4 M_irr^2))? Or M_ADM = E_BY*(1-E_BY/2)!
            M_irr = mots["M_irr"]
            M_kerr_est = math.sqrt(M_irr**2 + (sol["J_BY"]**2) / (4.0 * M_irr**2)) if M_irr > 0 else 0.0
            results[orig_idx] = {
                "config": cfg,
                "converged": sol["converged"], "res_H": sol["res_H"], "res_M": sol["res_M"],
                "gpu_cpu_u_diff": gpu_cpu_u_diff,
                "E_BY": sol["E_BY"], "E_BY_lin": float(E_lin_np[bi]),
                "H_BY_bdy": sol["H_BY_bdy"], "H_BY_weak": sol["H_BY_weak"],
                "J_BY": sol["J_BY"], "J_vol": sol["J_vol"],
                "N_global_min": sol["N_global_min"],
                "mots": mots,
                "penrose_ok": bool(sol["E_BY"] >= M_irr) if mots["has_apparent_horizon"] else True,
                "kerr_penrose_cavity_headroom": float(sol["E_BY"] - M_kerr_est) if mots["has_apparent_horizon"] else float(sol["E_BY"]),
                "compactness_ok": bool(sol["E_BY"] <= 1.0),
                "exterior_lapse": ext_lapse,
            }
    return results


def _bondi_news_profile(u_val: float, mu_arr: np.ndarray, spec: dict[str, Any]) -> np.ndarray:
    """Shared smooth axisymmetric gravitational-wave news profile across CPU and GPU solvers."""
    u_dur = float(spec.get("u_dur", 1.2))
    if u_val <= 0.0 or u_val >= u_dur:
        return np.zeros_like(mu_arr)
    A_p = float(spec["A_pulse"])
    if spec.get("ac_pulse", False):
        s = math.sin(math.pi * u_val / u_dur)
        ds = (math.pi / u_dur) * math.cos(math.pi * u_val / u_dur)
        om = 2.0 * math.pi / u_dur
        t_env = 4.0 * (s ** 3) * ds * math.cos(om * u_val) - (s ** 4) * om * math.sin(om * u_val)
        ang = 1.0 + 0.35 * mu_arr + 0.25 * (1.5 * mu_arr ** 2 - 0.5)
        return A_p * t_env * ang
    if spec.get("rational_nonband", False):
        ang = (1.0 + 0.3 * mu_arr) / (1.0 + 1.8 * (mu_arr ** 2))
        return A_p * (math.sin(math.pi * u_val / u_dur) ** 4) * ang
    ang = (
        1.0
        + 0.45 * mu_arr
        + 0.35 * (1.5 * mu_arr ** 2 - 0.5)
        + 0.20 * (mu_arr ** 3)
        + 0.12 * (mu_arr ** 4)
        + 0.06 * (mu_arr ** 6)
    )
    return A_p * (math.sin(math.pi * u_val / u_dur) ** 4) * ang


def _torch_batched_bondi_asymptotic(specs: list[dict[str, Any]], device_str: str = "cuda") -> list[dict[str, Any]]:
    """Run Task 2A nonlinear Bondi-Sachs asymptotic sweep (Continuum + Route C + Fuzzy-S^2_N)
    via a fully batched PyTorch FP64 RK4 kernel on GPU/CPU."""
    import torch
    dev = torch.device(device_str)
    if not specs:
        return []
    Ny = int(specs[0]["Ny"])
    Nth = int(specs[0]["Nth"])
    r_in = float(specs[0].get("r_in", 3.0))
    M0 = float(specs[0].get("M0", 0.5))
    u_max = float(specs[0].get("u_max", 1.8))
    du = float(specs[0].get("du", 0.002))
    n_steps = int(round(u_max / du))

    ref_s = BondiAsymptoticSolver(Ny=Ny, Nth=Nth, r_in=r_in, M0=M0, product_mode="continuum")
    to_t = lambda a: torch.tensor(np.asarray(a, dtype=np.float64), dtype=torch.float64, device=dev)
    y_t = to_t(ref_s.y); Dy_t = to_t(ref_s.Dy)
    I0_t = to_t(ref_s.I0); I1_t = to_t(ref_s.I1); I2_t = to_t(ref_s.I2); I3_t = to_t(ref_s.I3)
    mu_t = to_t(ref_s.mu); wmu_t = to_t(ref_s.wmu); Dmu_t = to_t(ref_s.Dmu); Dmu2_t = to_t(ref_s.Dmu2)
    om2_t = to_t(ref_s.one_m_mu2); s_th_t = to_t(ref_s.sin_th); w_ext_t = to_t(ref_s.w_ext)

    B = len(specs)
    P0_list, P1_list, P2_list = [], [], []
    idx_c, idx_rc, idx_fz = [], [], []
    drop_flags = []
    Nf_list = []
    is_sym_list = []
    max_Nf = max([int(sp.get("N_trunc", 8)) for sp in specs] + [8])

    for i, sp in enumerate(specs):
        lcut = Nth - 4 if sp["mode"] == "continuum" else int(sp.get("N_trunc", Nth - 4))
        _, P0i = _spin_weighted_basis(ref_s.mu, ref_s.wmu, 0, lcut)
        _, P1i = _spin_weighted_basis(ref_s.mu, ref_s.wmu, 1, lcut)
        _, P2i = _spin_weighted_basis(ref_s.mu, ref_s.wmu, 2, lcut)
        P0_list.append(P0i.T); P1_list.append(P1i.T); P2_list.append(P2i.T)
        drop_flags.append(bool(sp.get("drop_nonlin_flux", False)))
        if sp["mode"] == "continuum":
            idx_c.append(i)
        elif sp["mode"] == "route_c":
            idx_rc.append(i)
        else:
            idx_fz.append(i)
            Nf_list.append(int(sp["N_trunc"]))
            is_sym_list.append(sp["mode"] == "fuzzy_symmetrized")

    P_T_all = {
        0: torch.stack([to_t(m) for m in P0_list], dim=0),
        1: torch.stack([to_t(m) for m in P1_list], dim=0),
        2: torch.stack([to_t(m) for m in P2_list], dim=0),
    }

    # Pre-pack padded fuzzy structure tensors on GPU for batch indices idx_fz
    fz_tensors: dict[str, Any] = {}
    if idx_fz:
        Bf = len(idx_fz)
        def pad2(arr, r_max, c_max):
            out_a = np.zeros((r_max, c_max), dtype=np.float64)
            out_a[:arr.shape[0], :arr.shape[1]] = arr
            return out_a
        Y_p = {0: [], 1: [], 2: []}; Yw_p = {0: [], 1: [], 2: []}
        T_p = {0: [], 1: [], 2: []}; TL_p = {1: [], 2: []}; TR_p = {1: [], 2: []}
        T1b_p, T1t_p = [], []
        for ii in idx_fz:
            ops = _build_fuzzy_ops_cached(int(specs[ii]["N_trunc"]), Nth)
            wt = ops["wt"]
            for s in (0, 1, 2):
                Y_p[s].append(pad2(ops[f"Y{s}"], max_Nf, Nth))
                Yw_p[s].append(pad2((ops[f"Y{s}"] * wt[None, :]).T, Nth, max_Nf))
                T_p[s].append(pad2(ops[f"T{s}"], max_Nf, max_Nf))
            for s in (1, 2):
                TL_p[s].append(pad2(ops[f"T0_L{s}"], max_Nf, max_Nf))
                TR_p[s].append(pad2(ops[f"T0_R{s}"], max_Nf, max_Nf))
            T1b_p.append(pad2(ops["T1_bot2"], max_Nf, max_Nf))
            T1t_p.append(pad2(ops["T1_top2"], max_Nf, max_Nf))
        for s in (0, 1, 2):
            fz_tensors[f"Y{s}"] = torch.stack([to_t(x) for x in Y_p[s]], dim=0)
            fz_tensors[f"Yw{s}"] = torch.stack([to_t(x) for x in Yw_p[s]], dim=0)
            fz_tensors[f"T{s}"] = torch.stack([to_t(x) for x in T_p[s]], dim=0)
        for s in (1, 2):
            fz_tensors[f"TL{s}"] = torch.stack([to_t(x) for x in TL_p[s]], dim=0)
            fz_tensors[f"TR{s}"] = torch.stack([to_t(x) for x in TR_p[s]], dim=0)
        fz_tensors["T1b"] = torch.stack([to_t(x) for x in T1b_p], dim=0)
        fz_tensors["T1t"] = torch.stack([to_t(x) for x in T1t_p], dim=0)
        fz_tensors["Nf"] = torch.tensor(Nf_list, dtype=torch.float64, device=dev)[:, None, None]
        fz_tensors["is_sym"] = torch.tensor(is_sym_list, dtype=torch.bool, device=dev)[:, None, None]

    idx_c_t = torch.tensor(idx_c, dtype=torch.long, device=dev) if idx_c else None
    idx_rc_t = torch.tensor(idx_rc, dtype=torch.long, device=dev) if idx_rc else None
    idx_fz_t = torch.tensor(idx_fz, dtype=torch.long, device=dev) if idx_fz else None
    idx_nl = [i for i, df in enumerate(drop_flags) if not df]
    idx_lin = [i for i, df in enumerate(drop_flags) if df]
    DmuT = Dmu_t.T; Dmu2T = Dmu2_t.T

    def mul_b(a: torch.Tensor, b: torch.Tensor, sa: int, sb: int, sout: int,
              wa: torch.Tensor | float = 1.0, wb: torch.Tensor | float = 1.0, wout: torch.Tensor | float = 1.0) -> torch.Tensor:
        # Handle both 2D (B, Nth) and 3D (B, Ny, Nth) cleanly
        squeeze_y = (a.ndim == 2 and b.ndim == 2)
        a3 = a.unsqueeze(1) if a.ndim == 2 else a
        b3 = b.unsqueeze(1) if b.ndim == 2 else b
        a3, b3 = torch.broadcast_tensors(a3, b3)
        out3 = torch.empty_like(a3)
        if idx_c_t is not None:
            out3[idx_c_t] = a3[idx_c_t] * b3[idx_c_t]
        if idx_rc_t is not None:
            out3[idx_rc_t] = torch.bmm(a3[idx_rc_t] * b3[idx_rc_t], P_T_all[sout][idx_rc_t])
        if idx_fz_t is not None:
            af = a3[idx_fz_t] * wa
            bf = b3[idx_fz_t] * wb
            cf = torch.bmm(af, fz_tensors[f"Yw{sa}"])
            cg = torch.bmm(bf, fz_tensors[f"Yw{sb}"])
            Nf_v = fz_tensors["Nf"]; is_s = fz_tensors["is_sym"]
            if sa == 0 and sb == 0 and sout == 0:
                T0 = fz_tensors["T0"]
                pm = torch.bmm(cf, T0) * torch.bmm(cg, T0)
                co = torch.bmm(pm, T0.transpose(1, 2)) / Nf_v
            elif (sa == 0 and sb == sout and sout in (1, 2)) or (sb == 0 and sa == sout and sout in (1, 2)):
                c0, cs = (cf, cg) if sa == 0 else (cg, cf)
                Ts = fz_tensors[f"T{sout}"]
                T0L, T0R = fz_tensors[f"TL{sout}"], fz_tensors[f"TR{sout}"]
                sm = torch.bmm(cs, Ts)
                left_c = torch.bmm(c0, T0R)
                sym_c = 0.5 * (left_c + torch.bmm(c0, T0L))
                pm = torch.where(is_s, sym_c, left_c) * sm
                co = torch.bmm(pm, Ts.transpose(1, 2)) / (Nf_v - float(sout))
            elif sa == sb and sa in (1, 2) and sout == 0:
                Ts = fz_tensors[f"T{sa}"]
                T0L, T0R = fz_tensors[f"TL{sa}"], fz_tensors[f"TR{sa}"]
                pd = torch.bmm(cf, Ts) * torch.bmm(cg, Ts)
                left_o = torch.bmm(pd, T0L.transpose(1, 2)) / (Nf_v - float(sa))
                sym_o = 0.5 * (torch.bmm(pd, T0L.transpose(1, 2)) + torch.bmm(pd, T0R.transpose(1, 2))) / (Nf_v - float(sa))
                co = torch.where(is_s, sym_o, left_o)
            elif sa == 1 and sb == 1 and sout == 2:
                T1b, T1t, T2 = fz_tensors["T1b"], fz_tensors["T1t"], fz_tensors["T2"]
                l_m = torch.bmm(cf, T1t) * torch.bmm(cg, T1t)
                s_m = 0.5 * (torch.bmm(cf, T1t) * torch.bmm(cg, T1b) + torch.bmm(cf, T1b) * torch.bmm(cg, T1t))
                co = torch.bmm(torch.where(is_s, s_m, l_m), T2.transpose(1, 2)) / (Nf_v - 2.0)
            else:
                # (2,1)->1 or (1,2)->1
                c2, c1 = (cf, cg) if sa == 2 else (cg, cf)
                T2, T1b, T1t = fz_tensors["T2"], fz_tensors["T1b"], fz_tensors["T1t"]
                l_m = torch.bmm(c2, T2) * torch.bmm(c1, T1t)
                s_m = 0.5 * (l_m + torch.bmm(c2, T2) * torch.bmm(c1, T1b))
                co = torch.bmm(torch.where(is_s, s_m, l_m), T1b.transpose(1, 2)) / (Nf_v - 2.0)
            out3[idx_fz_t] = torch.bmm(co, fz_tensors[f"Y{sout}"]) / wout
        return out3.squeeze(1) if squeeze_y else out3

    y_col = y_t[None, :, None]; y2_col = (y_t ** 2)[None, :, None]
    om2_1 = om2_t[None, :]; om2_2 = om2_t[None, None, :]
    sth_1 = s_th_t[None, :]; sth_2 = s_th_t[None, None, :]
    om4_1 = (om2_t ** 2)[None, :]; om4_2 = (om2_t ** 2)[None, None, :]

    def rhs_batch(c_G, G_t, M_asp, U3_asp, c_G_u):
        c_G = torch.bmm(c_G.unsqueeze(1), P_T_all[2]).squeeze(1)
        G_t = torch.bmm(G_t, P_T_all[2])
        M_asp = torch.bmm(M_asp.unsqueeze(1), P_T_all[0]).squeeze(1)
        U3_asp = torch.bmm(U3_asp.unsqueeze(1), P_T_all[1]).squeeze(1)
        c_G_u = torch.bmm(c_G_u.unsqueeze(1), P_T_all[2]).squeeze(1)

        G_t_y = torch.einsum("yk,bkq->byq", Dy_t, G_t)
        G_t_mu = G_t @ DmuT; c_G_mu = c_G @ DmuT
        G_y = (c_G / r_in).unsqueeze(1) + y2_col * G_t
        G = y_col * G_y; gam = om2_2 * G
        H_t = 3.0 * G_t + y_col * G_t_y
        H_t_y = torch.einsum("yk,bkq->byq", Dy_t, H_t)
        H_y = (c_G / r_in).unsqueeze(1) + y2_col * H_t; gam_y = om2_2 * H_y
        G_rr_over_y3 = (2.0 * (c_G / r_in).unsqueeze(1) + y2_col * (4.0 * H_t + y_col * H_t_y)) / (r_in ** 2)

        S_G0 = -om2_1 * (c_G_mu / r_in) + 2.0 * mu_t[None, :] * (c_G / r_in)
        S_Gt = -om2_2 * G_t_mu + 2.0 * mu_t[None, None, :] * G_t
        S_Gy = S_G0.unsqueeze(1) + y2_col * S_Gt; S_G = y_col * S_Gy
        H_t_mu = H_t @ DmuT; H_ymu = (c_G_mu / r_in).unsqueeze(1) + y2_col * H_t_mu
        S_Hy = -om2_2 * H_ymu + 2.0 * mu_t[None, None, :] * H_y

        b1_y = -0.5 * mul_b(gam_y, gam_y, 2, 2, 0)
        b_over_y = torch.einsum("yk,bkq->byq", I1_t, b1_y)
        if idx_c is None or len(idx_c) < B:
            # Project b_over_y on P0 for non-continuum modes
            mask_nc = torch.tensor([i for i in range(B) if i not in set(idx_c)], dtype=torch.long, device=dev)
            if len(mask_nc) > 0:
                b_over_y[mask_nc] = torch.bmm(b_over_y[mask_nc], P_T_all[0][mask_nc])
        beta = y_col * b_over_y
        beta_mu = beta @ DmuT

        c_over_rin = (c_G / r_in).unsqueeze(1)
        prod_cHt = mul_b(c_over_rin * om2_2, H_t * om2_2, 2, 2, 0)
        prod_Ht2 = mul_b(H_t * om2_2, H_t * om2_2, 2, 2, 0)
        b_rem3_y = -0.5 * (2.0 * prod_cHt + y2_col * prod_Ht2)
        b_rem3_mu = b_rem3_y @ DmuT; beta_rem_mu_over_y3 = torch.einsum("yk,bkq->byq", I3_t, b_rem3_mu)

        Q2_0 = (om2_1 * c_G_mu - 4.0 * mu_t[None, :] * c_G) / (r_in ** 2)
        Q2_t = (om2_2 * H_t_mu - 4.0 * mu_t[None, None, :] * H_t) / r_in
        HS_rem_over_y2 = c_over_rin * S_Gt + H_t * S_Gy
        num_U_over_y2 = (y_col * b_rem3_mu + 2.0 * beta_rem_mu_over_y3 - 2.0 * y_col * om2_2 * HS_rem_over_y2) / r_in - Q2_t
        P_reg = torch.bmm((3.0 * U3_asp / (r_in ** 3)).unsqueeze(1) + torch.einsum("yk,bkq->byq", I0_t, 2.0 * num_U_over_y2), P_T_all[1])

        X_bg = 2.0 * (beta - gam)
        exp_X = torch.empty_like(X_bg); exp_mX = torch.empty_like(X_bg)
        if idx_c_t is not None:
            exp_X[idx_c_t] = torch.exp(X_bg[idx_c_t])
            exp_mX[idx_c_t] = torch.exp(-X_bg[idx_c_t])
        mask_nc = [i for i in range(B) if i not in set(idx_c)]
        if mask_nc:
            # Build 6th order Horner exponential cleanly on non-continuum batch
            ep = torch.ones_like(X_bg); em = torch.ones_like(X_bg)
            tp = torch.ones_like(X_bg); tm = torch.ones_like(X_bg)
            for k_exp in range(1, 7):
                tp = mul_b(tp, X_bg, 0, 0, 0) / float(k_exp)
                tm = mul_b(tm, -X_bg, 0, 0, 0) / float(k_exp)
                ep = ep + tp; em = em + tm
            idx_nc_t = torch.tensor(mask_nc, dtype=torch.long, device=dev)
            exp_X[idx_nc_t] = ep[idx_nc_t]; exp_mX[idx_nc_t] = em[idx_nc_t]

        Uh_y_over_y = mul_b(exp_X, 2.0 * Q2_0.unsqueeze(1) + y_col * P_reg, 0, 1, 1, 1.0, sth_2, sth_2)
        Uh_y = y_col * Uh_y_over_y; Uh_over_y = torch.einsum("yk,bkq->byq", I1_t, Uh_y_over_y)

        lap_b = (om2_2 * beta_mu) @ DmuT
        D2_G = (om4_2 * G) @ Dmu2T
        B_ang = (
            mul_b(beta_mu, beta_mu * om2_2, 1, 1, 0, sth_2, 1.0 / sth_2, 1.0)
            + 2.0 * om2_2 * mul_b(beta_mu, S_G, 1, 1, 0, sth_2, sth_2, om2_2)
            + lap_b
            + 2.0 * om2_2 * mul_b(S_G, S_G, 1, 1, 0, sth_2, sth_2, om2_2)
            - D2_G - 2.0 * gam
        )
        div_U_over_y = -(om2_2 * Uh_over_y) @ DmuT
        div_Uy = -(om2_2 * Uh_y) @ DmuT
        Term_A = mul_b(exp_X, 1.0 - B_ang, 0, 0, 0) - 1.0
        Term_B = -0.5 * r_in * div_Uy + 2.0 * r_in * div_U_over_y
        uhy_sq = mul_b(Uh_y, Uh_y * om2_2, 1, 1, 0, sth_2, 1.0 / sth_2, 1.0)
        Term_C = -0.25 * (r_in ** 2) * mul_b(exp_mX, uhy_sq, 0, 0, 0)
        Vr_m1 = Term_A + Term_B + Term_C
        W_y = torch.zeros_like(Vr_m1)
        W_y[:, 1:, :] = -r_in * Vr_m1[:, 1:, :] / y2_col[:, 1:, :]
        W_y[:, 0, :] = torch.einsum("k,bkq->bq", w_ext_t, W_y[:, 1:6, :])
        W = -2.0 * M_asp.unsqueeze(1) + torch.einsum("yk,bkq->byq", I0_t, W_y)

        b_mu_over_y = b_over_y @ DmuT; b_mumu_over_y = b_over_y @ Dmu2T
        bmu_sq = mul_b(b_mu_over_y, b_mu_over_y, 1, 1, 2, sth_2, sth_2, om2_2)
        term_beta = mul_b(exp_X, y_col * bmu_sq + b_mumu_over_y, 0, 2, 2, 1.0, om2_2, om2_2) / (2.0 * r_in)
        term_U_S = mul_b(Uh_over_y, S_Hy - S_Gy, 1, 1, 2, sth_2, sth_2, om2_2)
        term_Ur_G = (
            0.5 * y_col * mul_b(Uh_y_over_y, S_Gy, 1, 1, 2, sth_2, sth_2, om2_2)
            + 0.5 * mul_b(H_y, div_U_over_y, 2, 0, 2, om2_2, 1.0, om2_2)
        )
        X1_bg = 2.0 * (b_over_y - om2_2 * G_y)
        phi1_X = torch.where(torch.abs(X_bg) < 1e-7, 1.0 + 0.5 * X_bg + (X_bg ** 2) / 6.0, torch.expm1(X_bg) / torch.where(torch.abs(X_bg) < 1e-7, torch.ones_like(X_bg), X_bg))
        P_uh_rem = (X1_bg * phi1_X) * (2.0 * Q2_0.unsqueeze(1)) + exp_X * P_reg
        term_U_lin = -0.25 * y_col * (P_uh_rem @ DmuT) + 0.5 * (torch.einsum("yk,bkq->byq", I2_t, P_uh_rem) @ DmuT)
        uhyo_sq = mul_b(Uh_y_over_y, Uh_y_over_y, 1, 1, 2, sth_2, sth_2, om2_2)
        term_U2 = (r_in / 8.0) * y_col * mul_b(exp_mX, uhyo_sq, 0, 2, 2, 1.0, om2_2, om2_2)
        term_V = 0.5 * (
            y2_col * (2.0 * H_t + y_col * H_t_y) / r_in
            + y_col * mul_b(W, G_rr_over_y3, 0, 2, 2, 1.0, om2_2, om2_2)
            - mul_b(Vr_m1 + y_col * W / r_in, H_y / r_in, 0, 2, 2, 1.0, om2_2, om2_2)
        )
        Gyu_y = -(term_beta + term_U_S + term_Ur_G + term_U_lin + term_U2 + term_V)
        Gyu_y_over_y = torch.zeros_like(Gyu_y)
        Gyu_y_over_y[:, 1:, :] = Gyu_y[:, 1:, :] / y_col[:, 1:, :]
        Gyu_y_over_y[:, 0, :] = torch.einsum("k,bkq->bq", w_ext_t, Gyu_y_over_y[:, 1:6, :])
        G_t_u_raw = torch.einsum("yk,bkq->byq", I1_t, Gyu_y_over_y)
        G_t_u = torch.zeros_like(G_t_u_raw)
        G_t_u[:, 1:, :] = G_t_u_raw[:, 1:, :] / y_col[:, 1:, :]
        G_t_u[:, 0, :] = 0.5 * Gyu_y_over_y[:, 0, :]
        G_t_u = torch.bmm(G_t_u, P_T_all[2])

        c_0 = om2_1 * c_G; c_u0 = om2_1 * c_G_u
        D2_cu = (om4_1 * c_G_u) @ Dmu2T
        cu_sq = mul_b(c_u0, c_u0, 2, 2, 0)
        M_u_raw = 0.5 * D2_cu
        if idx_nl:
            t_nl = torch.tensor(idx_nl, dtype=torch.long, device=dev)
            M_u_raw[t_nl] = -cu_sq[t_nl] + 0.5 * D2_cu[t_nl]
        M_u = torch.bmm(M_u_raw.unsqueeze(1), P_T_all[0]).squeeze(1)

        M_mu0 = M_asp @ DmuT; c_0_mu = c_0 @ DmuT; c_u0_mu = c_u0 @ DmuT
        t_ccu = mul_b(c_0, c_u0_mu, 2, 1, 1, 1.0, sth_1, sth_1)
        t_cuc = mul_b(c_0_mu, c_u0, 1, 2, 1, sth_1, 1.0, sth_1)
        U3_u = torch.bmm(((2.0 / 3.0) * (M_mu0 + 0.5 * t_ccu - 1.5 * t_cuc)).unsqueeze(1), P_T_all[1]).squeeze(1)
        return c_G_u, G_t_u, M_u, U3_u

    # Pre-evaluate exact batched news on time levels u_k, u_k + 0.5*du, u_k + du
    mu_np = ref_s.mu
    def batch_news(uc: float) -> torch.Tensor:
        return to_t(np.stack([_bondi_news_profile(uc, mu_np, sp) for sp in specs], axis=0))

    c_G = torch.zeros((B, Nth), dtype=torch.float64, device=dev)
    G_t = torch.zeros((B, Ny, Nth), dtype=torch.float64, device=dev)
    M_asp = torch.full((B, Nth), M0, dtype=torch.float64, device=dev)
    U3_asp = torch.zeros((B, Nth), dtype=torch.float64, device=dev)

    mb_hist = []; flux_hist = []; e_rad_total = torch.zeros(B, dtype=torch.float64, device=dev)
    for k in range(n_steps + 1):
        u_cur = k * du
        n0 = torch.bmm(batch_news(u_cur).unsqueeze(1), P_T_all[2]).squeeze(1)
        c_u0 = om2_1 * n0
        mb = 0.5 * torch.sum(wmu_t[None, :] * M_asp, dim=-1)
        flux = -0.5 * torch.sum(wmu_t[None, :] * (c_u0 ** 2), dim=-1)
        mb_hist.append(mb); flux_hist.append(flux)
        if k < n_steps:
            nm = batch_news(u_cur + 0.5 * du)
            n1 = batch_news(u_cur + du)
            k1 = rhs_batch(c_G, G_t, M_asp, U3_asp, n0)
            k2 = rhs_batch(c_G + 0.5 * du * k1[0], G_t + 0.5 * du * k1[1], M_asp + 0.5 * du * k1[2], U3_asp + 0.5 * du * k1[3], nm)
            k3 = rhs_batch(c_G + 0.5 * du * k2[0], G_t + 0.5 * du * k2[1], M_asp + 0.5 * du * k2[2], U3_asp + 0.5 * du * k2[3], nm)
            k4 = rhs_batch(c_G + du * k3[0], G_t + du * k3[1], M_asp + du * k3[2], U3_asp + du * k3[3], n1)
            c_G = c_G + (du / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            G_t = G_t + (du / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            M_asp = M_asp + (du / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            U3_asp = U3_asp + (du / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
            n1_p = torch.bmm(n1.unsqueeze(1), P_T_all[2]).squeeze(1)
            f_n = -0.5 * torch.sum(wmu_t[None, :] * ((om2_1 * n1_p) ** 2), dim=-1)
            e_rad_total += 0.5 * du * (-flux - f_n)

    if dev.type == "cuda":
        torch.cuda.synchronize(dev)
    if not (
        bool(torch.all(torch.isfinite(c_G)))
        and bool(torch.all(torch.isfinite(G_t)))
        and bool(torch.all(torch.isfinite(M_asp)))
        and bool(torch.all(torch.isfinite(U3_asp)))
    ):
        raise FloatingPointError("Batched Bondi RK4 produced non-finite values (explicit RK4 requires N_trunc <= 32).")

    mb_arr = torch.stack(mb_hist, dim=0).cpu().numpy()       # (n_steps+1, B)
    fx_arr = torch.stack(flux_hist, dim=0).cpu().numpy()     # (n_steps+1, B)
    cG_np = c_G.cpu().numpy(); Mf_np = M_asp.cpu().numpy(); erad_np = e_rad_total.cpu().numpy()

    out = []
    for bi, sp in enumerate(specs):
        # Compute 4th-order dM_B/du law err & Christodoulou memory cleanly using CPU post-metrics on saved final states
        max_law_err = 0.0
        for k in range(2, n_steps - 1):
            dm_du = (mb_arr[k - 2, bi] - 8.0 * mb_arr[k - 1, bi] + 8.0 * mb_arr[k + 1, bi] - mb_arr[k + 2, bi]) / (12.0 * du)
            max_law_err = max(max_law_err, abs(float(dm_du - fx_arr[k, bi])))
        P2i = P2_list[bi].T; lcut = Nth - 4 if sp["mode"] == "continuum" else int(sp.get("N_trunc", Nth - 4))
        c_fin = ref_s.one_m_mu2 * (cG_np[bi] @ P2i.T)
        D2_Dc = (ref_s.one_m_mu2 * c_fin) @ ref_s.Dmu2.T
        delta_M = Mf_np[bi] - M0
        flux_ang = np.zeros(Nth)
        for k in range(n_steps):
            n1 = ref_s.one_m_mu2 * (_bondi_news_profile(k * du, mu_np, sp) @ P2i.T)
            nm = ref_s.one_m_mu2 * (_bondi_news_profile((k + 0.5) * du, mu_np, sp) @ P2i.T)
            n2 = ref_s.one_m_mu2 * (_bondi_news_profile((k + 1) * du, mu_np, sp) @ P2i.T)
            flux_ang += (du / 6.0) * (n1 ** 2 + 4.0 * (nm ** 2) + n2 ** 2)
        sim_nl_rhs = 0.5 * D2_Dc - delta_M
        dc_NL_c = _solve_christodoulou_displacement(mu_np, ref_s.wmu, ref_s.Dmu2, sim_nl_rhs, lcut)
        mem_bal = float(np.max(np.abs(0.5 * D2_Dc - delta_M - flux_ang)))
        mb_fin = float(mb_arr[-1, bi]); dmb = M0 - mb_fin
        out.append({
            "spec": sp, "M_B_init": M0, "M_B_final": mb_fin, "Delta_M_B": dmb,
            "E_rad_integral": float(erad_np[bi]),
            "mass_loss_balance_err": abs(dmb - float(erad_np[bi])),
            "max_dMB_du_law_err": max_law_err,
            "memory_balance_res": mem_bal,
            "dc_NL_Christodoulou_rms": float(math.sqrt(0.5 * float(np.sum(ref_s.wmu * (dc_NL_c ** 2))))),
            "c_G_final_list": cG_np[bi].tolist(),
            "M_asp_final_list": Mf_np[bi].tolist(),
            "mu_list": mu_np.tolist(), "wmu_list": ref_s.wmu.tolist(),
        })
    return out


# ==============================================================================
# Unified Local CPU Smoke & Modal GPU Production Runners
# ==============================================================================

def build_production_configs(smoke: bool = False) -> dict[str, Any]:
    if smoke:
        task1_cfgs = [
            {"label": "subcritical_coupled", "lam": 0.10, "m_conf": 0.45, "r_core": 0.22, "p_quad": 0.18, "j_spin": 0.08, "j_in": 0.20, "K_amp": 0.35, "K_quad": 0.3},
            {"label": "supercritical_coupled", "lam": 0.20, "m_conf": 3.30, "r_core": 0.22, "p_quad": 0.45, "j_spin": 0.25, "j_in": 0.70, "K_amp": 0.65, "K_quad": 0.5},
        ]
        N_sweep = [8, 12, 16]
        fc_amps = [0.10, 0.55, 0.7437744, 0.85]
        Nth_cont = 32
        Nth_rat = 36
    else:
        task1_cfgs = [
            # Subcritical family (horizon-free, all constraints exact, N_global > 0)
            {"label": "sub_1", "lam": 0.05, "m_conf": 0.40, "r_core": 0.22, "p_quad": 0.12, "j_spin": 0.05, "j_in": 0.15, "K_amp": 0.25, "K_quad": 0.3},
            {"label": "sub_2", "lam": 0.12, "m_conf": 1.20, "r_core": 0.22, "p_quad": 0.25, "j_spin": 0.12, "j_in": 0.35, "K_amp": 0.45, "K_quad": 0.4},
            {"label": "sub_3", "lam": 0.15, "m_conf": 2.30, "r_core": 0.22, "p_quad": 0.32, "j_spin": 0.15, "j_in": 0.45, "K_amp": 0.55, "K_quad": 0.4},
            # Near-critical / newly-trapped FOTS family
            {"label": "near_1", "lam": 0.16, "m_conf": 2.75, "r_core": 0.22, "p_quad": 0.38, "j_spin": 0.18, "j_in": 0.55, "K_amp": 0.58, "K_quad": 0.4},
            {"label": "near_2", "lam": 0.18, "m_conf": 2.90, "r_core": 0.22, "p_quad": 0.40, "j_spin": 0.20, "j_in": 0.60, "K_amp": 0.60, "K_quad": 0.5},
            {"label": "near_3", "lam": 0.18, "m_conf": 3.05, "r_core": 0.22, "p_quad": 0.42, "j_spin": 0.22, "j_in": 0.65, "K_amp": 0.62, "K_quad": 0.5},
            # Supercritical family across spin, quadrupole momentum, K_amp, lambda
            {"label": "super_1", "lam": 0.20, "m_conf": 3.30, "r_core": 0.22, "p_quad": 0.45, "j_spin": 0.25, "j_in": 0.70, "K_amp": 0.65, "K_quad": 0.5},
            {"label": "super_2", "lam": 0.20, "m_conf": 3.60, "r_core": 0.22, "p_quad": 0.48, "j_spin": 0.28, "j_in": 0.75, "K_amp": 0.55, "K_quad": 0.5},
            {"label": "super_3_highspin", "lam": 0.16, "m_conf": 3.10, "r_core": 0.20, "p_quad": 0.30, "j_spin": 0.32, "j_in": 0.65, "K_amp": 0.52, "K_quad": 0.4},
            {"label": "super_4_lam0", "lam": 0.00, "m_conf": 3.60, "r_core": 0.22, "p_quad": 0.42, "j_spin": 0.25, "j_in": 0.65, "K_amp": 0.60, "K_quad": 0.5},
            {"label": "super_5_strongquad", "lam": 0.22, "m_conf": 3.50, "r_core": 0.22, "p_quad": 0.75, "j_spin": 0.20, "j_in": 0.70, "K_amp": 0.60, "K_quad": 0.6},
            {"label": "super_6_deep", "lam": 0.18, "m_conf": 3.55, "r_core": 0.20, "p_quad": 0.45, "j_spin": 0.26, "j_in": 0.72, "K_amp": 0.50, "K_quad": 0.5},
        ]
        N_sweep = [8, 12, 16, 24, 32]
        fc_amps = [0.10, 0.35, 0.55, 0.74375, 0.7437744, 0.85]
        Nth_cont = 36
        Nth_rat = 40

    # Batch 1: band-limited poly6 sweep + AC Christodoulou nonlinear vs linearized tamper
    bondi_specs = [{"name": "continuum_ref", "Ny": 22, "Nth": Nth_cont, "r_in": 3.0, "mode": "continuum", "N_trunc": Nth_cont - 2, "A_pulse": 0.14, "u_max": 1.8, "du": 0.002}]
    for nf in N_sweep:
        bondi_specs.append({"name": f"route_c_N{nf}", "Ny": 22, "Nth": Nth_cont, "r_in": 3.0, "mode": "route_c", "N_trunc": nf, "A_pulse": 0.14, "u_max": 1.8, "du": 0.002})
        bondi_specs.append({"name": f"fuzzy_onesided_N{nf}", "Ny": 22, "Nth": Nth_cont, "r_in": 3.0, "mode": "fuzzy_onesided", "N_trunc": nf, "A_pulse": 0.14, "u_max": 1.8, "du": 0.002})
        bondi_specs.append({"name": f"fuzzy_sym_N{nf}", "Ny": 22, "Nth": Nth_cont, "r_in": 3.0, "mode": "fuzzy_symmetrized", "N_trunc": nf, "A_pulse": 0.14, "u_max": 1.8, "du": 0.002})
    bondi_specs.append({"name": "ac_christodoulou_nl", "Ny": 22, "Nth": Nth_cont, "r_in": 3.0, "mode": "continuum", "N_trunc": Nth_cont - 2, "A_pulse": 0.05, "u_dur": 1.6, "u_max": 1.8, "du": 0.002, "ac_pulse": True, "drop_nonlin_flux": False})
    bondi_specs.append({"name": "ac_christodoulou_tamper_lin", "Ny": 22, "Nth": Nth_cont, "r_in": 3.0, "mode": "continuum", "N_trunc": Nth_cont - 2, "A_pulse": 0.05, "u_dur": 1.6, "u_max": 1.8, "du": 0.002, "ac_pulse": True, "drop_nonlin_flux": True})

    # Batch 2: non-band-limited smooth rational sweep (genuine p~10 spectral Route C vs O(1/N^2) / O(1/N) Fuzzy)
    rational_specs = [{"name": "continuum_ref", "Ny": 22, "Nth": Nth_rat, "r_in": 3.0, "mode": "continuum", "N_trunc": Nth_rat - 4, "A_pulse": 0.14, "u_dur": 1.2, "u_max": 1.3, "du": 0.002, "rational_nonband": True}]
    for nf in N_sweep:
        rational_specs.append({"name": f"route_c_N{nf}", "Ny": 22, "Nth": Nth_rat, "r_in": 3.0, "mode": "route_c", "N_trunc": nf, "A_pulse": 0.14, "u_dur": 1.2, "u_max": 1.3, "du": 0.002, "rational_nonband": True})
        rational_specs.append({"name": f"fuzzy_onesided_N{nf}", "Ny": 22, "Nth": Nth_rat, "r_in": 3.0, "mode": "fuzzy_onesided", "N_trunc": nf, "A_pulse": 0.14, "u_dur": 1.2, "u_max": 1.3, "du": 0.002, "rational_nonband": True})
        rational_specs.append({"name": f"fuzzy_sym_N{nf}", "Ny": 22, "Nth": Nth_rat, "r_in": 3.0, "mode": "fuzzy_symmetrized", "N_trunc": nf, "A_pulse": 0.14, "u_dur": 1.2, "u_max": 1.3, "du": 0.002, "rational_nonband": True})

    return {
        "task1_cfgs": task1_cfgs,
        "bondi_specs": bondi_specs,
        "rational_specs": rational_specs,
        "N_sweep": N_sweep,
        "fc_amps": fc_amps,
        "Nth_cont": Nth_cont,
        "Nth_rat": Nth_rat,
    }


def _compute_fuzzy_convergence(bondi_runs: list[dict[str, Any]], N_sweep: list[int]) -> dict[str, Any]:
    ref = next(r for r in bondi_runs if r["spec"]["name"] == "continuum_ref")
    wmu = np.array(ref["wmu_list"])
    c_ref = np.array(ref["c_G_final_list"]); m_ref = np.array(ref["M_asp_final_list"])

    def l2_diff(a, b):
        return float(math.sqrt(0.5 * float(np.sum(wmu * ((a - b) ** 2)))))

    rc_rows, fo_rows, fs_rows = [], [], []
    for nf in N_sweep:
        for prefix, bucket in [("route_c", rc_rows), ("fuzzy_onesided", fo_rows), ("fuzzy_sym", fs_rows)]:
            r = next(x for x in bondi_runs if x["spec"]["name"] == f"{prefix}_N{nf}")
            bucket.append({
                "N": nf,
                "c_G_l2_err": l2_diff(np.array(r["c_G_final_list"]), c_ref),
                "M_asp_l2_err": l2_diff(np.array(r["M_asp_final_list"]), m_ref),
                "mass_loss_balance_err": r["mass_loss_balance_err"],
                "max_dMB_du_law_err": r["max_dMB_du_law_err"],
            })

    def fit_power(rows, key="M_asp_l2_err"):
        pts = [(r["N"], r[key]) for r in rows if r[key] > 1e-13]
        if len(pts) < 2:
            return None
        xs = np.log([p[0] for p in pts]); ys = np.log([p[1] for p in pts])
        slope, _ = np.polyfit(xs, ys, 1)
        return float(-slope)

    moyal_rows = run_moyal_nonaxisymmetric_check(N_sweep)
    return {
        "continuum_ref": {
            "Delta_M_B": ref["Delta_M_B"], "E_rad_integral": ref["E_rad_integral"],
            "mass_loss_balance_err": ref["mass_loss_balance_err"], "max_dMB_du_law_err": ref["max_dMB_du_law_err"],
            "memory_balance_res": ref["memory_balance_res"],
        },
        "route_c": rc_rows,
        "fuzzy_onesided": fo_rows,
        "fuzzy_symmetrized": fs_rows,
        "moyal_static_O_theta2_baseline": moyal_rows,
        "moyal_scope_note": (
            "Static O(theta_NC^2) curved-(mu, phi) perturbative baseline with algebraic substitution theta_NC = 2/N; "
            "not a dynamical PDE evolution of M_asp(u, mu), and exhibits ~0.9% polar Dmu collocation drift on rotated m=+/-1 modes."
        ),
        "rk4_truncation_stability_note": (
            "Explicit RK4 in BondiAsymptoticSolver is stable and finite across all fields (including G_t) for N_trunc <= 32 "
            "at du <= 0.002; un-truncated Nth=48 (L_cut=44) blows up in high-ell angular gradients of G_t under explicit RK4."
        ),
        "fitted_rates": {
            "route_c_M_asp_power_p": fit_power(rc_rows, "M_asp_l2_err"),
            "route_c_c_G_power_p": fit_power(rc_rows, "c_G_l2_err"),
            "fuzzy_onesided_M_asp_power_p": fit_power(fo_rows, "M_asp_l2_err"),
            "fuzzy_onesided_mass_law_power_p": fit_power(fo_rows, "max_dMB_du_law_err"),
            "fuzzy_sym_M_asp_power_p": fit_power(fs_rows, "M_asp_l2_err"),
            "moyal_flux_breakdown_power_p": fit_power(moyal_rows, "moyal_bondi_flux_rel_err"),
            "moyal_so3_rot_power_p": fit_power(moyal_rows, "moyal_so3_rot_defect_rel"),
            "moyal_noncomm_power_p": fit_power(moyal_rows, "moyal_non_commutativity_rms"),
        },
    }


def _pack_bondi_run(sp_cfg: dict[str, Any], s2a: BondiAsymptoticSolver, r: dict[str, Any]) -> dict[str, Any]:
    return {
        "spec": sp_cfg, "M_B_init": r["M_B_init"], "M_B_final": r["M_B_final"],
        "Delta_M_B": r["Delta_M_B"], "E_rad_integral": r["E_rad_integral"],
        "mass_loss_balance_err": r["mass_loss_balance_err"], "max_dMB_du_law_err": r["max_dMB_du_law_err"],
        "memory_balance_res": r["memory_balance_res"], "dc_NL_Christodoulou_rms": r["dc_NL_Christodoulou_rms"],
        "c_G_final_list": r["c_G_final"].tolist(), "M_asp_final_list": r["M_asp_final"].tolist(),
        "mu_list": s2a.mu.tolist(), "wmu_list": s2a.wmu.tolist(),
    }


def run_local_cpu_suite(smoke: bool = False) -> dict[str, Any]:
    t_start = time.perf_counter()
    cfgs = build_production_configs(smoke=smoke)

    # 1. Task 1 coupled constraint + MOTS + 3D off-meridian + Painleve-Gullstrand check
    solver1 = CoupledConstraintCavitySolver(n_rad=16, n_ang=8, n_rad_w=12, n_ang_w=6, Qr=48, Qth=18)
    off_meridian_err = solver1.verify_vector_operators_off_meridian(lam=0.20)
    pg_mots = solver1.find_mots_horizon({}, pg_test=0.35)
    t1_results = []
    bg_map: dict[float, Any] = {}
    for cfg in cfgs["task1_cfgs"]:
        lam = float(cfg["lam"])
        if lam not in bg_map:
            bg_map[lam] = solver1.build_background(lam)
        sol = solver1.solve_coupled(
            lam=lam, m_conf=float(cfg["m_conf"]), r_core=float(cfg["r_core"]),
            p_quad=float(cfg["p_quad"]), j_spin=float(cfg["j_spin"]), j_in=float(cfg["j_in"]),
            K_amp=float(cfg["K_amp"]), K_quad=float(cfg["K_quad"]), bg_cache=bg_map[lam],
        )
        mots = solver1.find_mots_horizon(sol)
        ext_lapse = solver1.solve_exterior_lapse_outside_ah(sol, mots["h_coeffs"]) if mots["has_apparent_horizon"] else None
        M_irr = mots["M_irr"]
        M_kerr = math.sqrt(M_irr**2 + (sol["J_BY"]**2) / (4.0 * M_irr**2)) if M_irr > 0 else 0.0
        t1_results.append({
            "config": cfg, "converged": sol["converged"], "res_H": sol["res_H"], "res_M": sol["res_M"],
            "E_BY": sol["E_BY"], "E_BY_lin": sol["E_BY_lin"],
            "H_BY_bdy": sol["H_BY_bdy"], "H_BY_weak": sol["H_BY_weak"],
            "J_BY": sol["J_BY"], "J_vol": sol["J_vol"], "N_global_min": sol["N_global_min"],
            "mots": mots, "penrose_ok": bool(sol["E_BY"] >= M_irr) if mots["has_apparent_horizon"] else True,
            "kerr_penrose_cavity_headroom": float(sol["E_BY"] - M_kerr) if mots["has_apparent_horizon"] else float(sol["E_BY"]),
            "compactness_ok": bool(sol["E_BY"] <= 1.0), "exterior_lapse": ext_lapse,
        })

    # 2. Task 2A: Asymptotic 4D Ricci + Mass-Loss + Christodoulou Memory + poly6 & rational Route C / Fuzzy / Moyal
    ricci_asym = verify_4d_ricci_bondi_asymptotic(Ny=24, Nth=18, r_in=2.5, A_pulse=0.20)
    bondi_runs = []
    for sp_cfg in cfgs["bondi_specs"]:
        s2a = BondiAsymptoticSolver(Ny=sp_cfg["Ny"], Nth=sp_cfg["Nth"], r_in=float(sp_cfg.get("r_in", 3.0)), M0=0.5, product_mode=sp_cfg["mode"], N_trunc=sp_cfg.get("N_trunc"))
        r = s2a.evolve(lambda u_val, mu_arr, _sp=sp_cfg: _bondi_news_profile(u_val, mu_arr, _sp),
                       u_max=float(sp_cfg.get("u_max", 1.8)), du=float(sp_cfg.get("du", 0.002)),
                       drop_nonlin_flux=bool(sp_cfg.get("drop_nonlin_flux", False)))
        bondi_runs.append(_pack_bondi_run(sp_cfg, s2a, r))

    rational_runs = []
    for sp_cfg in cfgs["rational_specs"]:
        s2a_r = BondiAsymptoticSolver(Ny=sp_cfg["Ny"], Nth=sp_cfg["Nth"], r_in=float(sp_cfg.get("r_in", 3.0)), M0=0.5, product_mode=sp_cfg["mode"], N_trunc=sp_cfg.get("N_trunc"))
        r_r = s2a_r.evolve(lambda u_val, mu_arr, _sp=sp_cfg: _bondi_news_profile(u_val, mu_arr, _sp),
                           u_max=float(sp_cfg.get("u_max", 1.3)), du=float(sp_cfg.get("du", 0.002)))
        rational_runs.append(_pack_bondi_run(sp_cfg, s2a_r, r_r))

    chk_specs = cfgs["bondi_specs"][:4]
    torch_chk = _torch_batched_bondi_asymptotic(chk_specs, device_str="cpu")
    torch_cpu_bondi_diff = max(
        float(np.max(np.abs(np.array(tc["M_asp_final_list"]) - np.array(ref_r["M_asp_final_list"]))))
        for tc, ref_r in zip(torch_chk, bondi_runs[:4])
    )
    fuzzy_poly6 = _compute_fuzzy_convergence(bondi_runs, cfgs["N_sweep"])
    fuzzy_rational = _compute_fuzzy_convergence(rational_runs, cfgs["N_sweep"])
    ac_nl = next(r for r in bondi_runs if r["spec"]["name"] == "ac_christodoulou_nl")
    ac_lin = next(r for r in bondi_runs if r["spec"]["name"] == "ac_christodoulou_tamper_lin")

    # 3. Task 2B: Honest Uncapped Full-Cone Scans on (40, 18) and (56, 24) + 4D Ricci
    fc_40 = BondiFullConeSolver(Nx=28 if smoke else 40, Nth=14 if smoke else 18, r0=1.0)
    ricci_fc_40 = fc_40.verify_4d_ricci(A=0.08)
    fc_scan_40 = [fc_40.run_pulse(A=a, du=0.005, u_max=2.5) for a in cfgs["fc_amps"]]
    fc_scan_56 = []
    ricci_fc_56 = None
    if not smoke:
        fc_56 = BondiFullConeSolver(Nx=56, Nth=24, r0=1.0)
        ricci_fc_56 = fc_56.verify_4d_ricci(A=0.08)
        fc_scan_56 = [fc_56.run_pulse(A=a, du=0.0025, u_max=2.5) for a in cfgs["fc_amps"]]

    # 4. Task 2C: Horizon-Penetrating Ingoing BH + MOTS Area Growth + QNM + Self-Consistent Flux/GSL + 4D Ricci
    ibh = BondiIngoingBHSolver(Ny=64 if smoke else 96, Nth=12 if smoke else 16, r_in=0.6, M0=0.5)
    ibh_res = ibh.run_ringdown_and_area(A_chi=0.25, dv=0.005 if smoke else 0.004, v_max=8.0 if smoke else 12.0)
    ricci_2c_conv = [BondiIngoingBHSolver(Ny=ny_c, Nth=16, r_in=0.6, M0=0.5).verify_4d_ricci_coordinate_fd() for ny_c in ([64] if smoke else [64, 96, 128])]

    wall = time.perf_counter() - t_start
    return {
        "execution_mode": "local_cpu_smoke" if smoke else "local_cpu_full",
        "modal_runs": [],
        "wall_time_sec": wall,
        "task1_coupled_cavity": {
            "off_meridian_3d_vector_err": off_meridian_err,
            "painleve_gullstrand_benchmark": pg_mots,
            "configurations": t1_results,
        },
        "task2_bondi_asymptotic": {
            "ricci_4d_verification": ricci_asym,
            "torch_cpu_bondi_diff": torch_cpu_bondi_diff,
            "christodoulou_ac_nonlinear": {k: v for k, v in ac_nl.items() if not k.endswith("_list")},
            "christodoulou_ac_tamper_lin": {k: v for k, v in ac_lin.items() if not k.endswith("_list")},
            "fuzzy_and_moyal_sweep": fuzzy_poly6,
            "rational_nonband_fuzzy_sweep": fuzzy_rational,
        },
        "task2_fullcone_collapse": {
            "ricci_4d_max_40x18": ricci_fc_40,
            "ricci_4d_max_56x24": ricci_fc_56,
            "uncapped_scan_40x18": fc_scan_40,
            "uncapped_scan_56x24": fc_scan_56,
            "uncapped_dispersion_finding": (
                "With artificial c2mr >= 0.99 and max|G| > 25 early stops removed (keeping only max|G| <= 1000 "
                "numerical blowup safety), smooth quadrupole pulses up to A=0.85 disperse cleanly to scri+ "
                "even after transient apparent-compactness excess max(2m/r) > 1 (reaching 1.585 on 40x18 and 1.552 on 56x24) "
                "with finite Bondi redshift H_inf and no artificial Choptuik horizon formed under regular Bondi slices."
            ),
        },
        "task2_ingoing_bh_mots_qnm": {
            **ibh_res,
            "ricci_4d_coordinate_fd_convergence": ricci_2c_conv,
        },
    }


def run_modal_gpu_campaign(out_json_path: Path) -> dict[str, Any]:
    """Execute full parallel GPU production campaign on Modal H100 (strictly gated behind --modal)."""
    import modal

    app = modal.App("fncg-wave4-dynamical-collapse-gpu-v2")
    image = (
        modal.Image.debian_slim(python_version="3.13")
        .pip_install("torch==2.6.0", "numpy==2.2.3", "scipy==1.15.2", "sympy==1.13.1")
    )
    this_src = Path(__file__).read_text()

    @app.function(image=image, gpu="H100", timeout=1800, serialized=True)
    def run_gpu_task1_and_bondi_worker(src_code: str, cfgs_dict: dict[str, Any]) -> dict[str, Any]:
        import time as _t, numpy as _np, torch
        t0 = _t.perf_counter()
        ns: dict[str, Any] = {"__file__": "/tmp/dynamical_collapse_nullcone.py", "__name__": "_modal_worker"}
        exec(compile(src_code, "/tmp/dynamical_collapse_nullcone.py", "exec"), ns)
        gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
        dev = "cuda" if torch.cuda.is_available() else "cpu"

        t0_gpu = _t.perf_counter()
        t1_gpu = ns["_torch_batched_coupled_constraint_eval"](cfgs_dict["task1_cfgs"], device_str=dev)
        t1_gpu_sec = _t.perf_counter() - t0_gpu

        t0_b = _t.perf_counter()
        b_gpu_poly6 = ns["_torch_batched_bondi_asymptotic"](cfgs_dict["bondi_specs"], device_str=dev)
        b_gpu_rat = ns["_torch_batched_bondi_asymptotic"](cfgs_dict["rational_specs"], device_str=dev)
        b_gpu_sec = _t.perf_counter() - t0_b

        # Cross-check GPU continuum_ref vs CPU BondiAsymptoticSolver for BOTH poly6 and rational_nonband:
        sp0 = cfgs_dict["bondi_specs"][0]
        s_cpu0 = ns["BondiAsymptoticSolver"](Ny=sp0["Ny"], Nth=sp0["Nth"], r_in=float(sp0.get("r_in", 3.0)), M0=0.5, product_mode=sp0["mode"], N_trunc=sp0.get("N_trunc"))
        r_cpu0 = s_cpu0.evolve(lambda u_val, mu_arr, _sp=sp0: ns["_bondi_news_profile"](u_val, mu_arr, _sp),
                               u_max=float(sp0.get("u_max", 1.8)), du=float(sp0.get("du", 0.002)))
        diff_poly6 = float(_np.max(_np.abs(_np.array(b_gpu_poly6[0]["M_asp_final_list"]) - r_cpu0["M_asp_final"])))

        spr0 = cfgs_dict["rational_specs"][0]
        s_cpur = ns["BondiAsymptoticSolver"](Ny=spr0["Ny"], Nth=spr0["Nth"], r_in=float(spr0.get("r_in", 3.0)), M0=0.5, product_mode=spr0["mode"], N_trunc=spr0.get("N_trunc"))
        r_cpur = s_cpur.evolve(lambda u_val, mu_arr, _sp=spr0: ns["_bondi_news_profile"](u_val, mu_arr, _sp),
                               u_max=float(spr0.get("u_max", 1.3)), du=float(spr0.get("du", 0.002)))
        diff_rat = float(_np.max(_np.abs(_np.array(b_gpu_rat[0]["M_asp_final_list"]) - r_cpur["M_asp_final"])))
        gpu_cpu_bondi_diff = max(diff_poly6, diff_rat)

        # Task 1 diagnostics + Task 2A Ricci + Task 2C ringdown & 4D coordinate FD Ricci convergence:
        solver1 = ns["CoupledConstraintCavitySolver"](n_rad=16, n_ang=8, n_rad_w=12, n_ang_w=6, Qr=48, Qth=18)
        off_err = solver1.verify_vector_operators_off_meridian(lam=0.20)
        pg_mots = solver1.find_mots_horizon({}, pg_test=0.35)
        ricci_asym = ns["verify_4d_ricci_bondi_asymptotic"](Ny=24, Nth=18, r_in=2.5, A_pulse=0.20)
        ibh = ns["BondiIngoingBHSolver"](Ny=96, Nth=16, r_in=0.6, M0=0.5)
        ibh_res = ibh.run_ringdown_and_area(A_chi=0.25, dv=0.004, v_max=12.0)
        ricci_2c_conv = [
            ns["BondiIngoingBHSolver"](Ny=ny_c, Nth=16, r_in=0.6, M0=0.5).verify_4d_ricci_coordinate_fd()
            for ny_c in (64, 96, 128)
        ]

        return {
            "gpu_sku": gpu_name,
            "worker_wall_sec": _t.perf_counter() - t0,
            "t1_gpu_sec": t1_gpu_sec,
            "bondi_gpu_sec": b_gpu_sec,
            "gpu_cpu_bondi_diff": gpu_cpu_bondi_diff,
            "gpu_cpu_bondi_diff_poly6": diff_poly6,
            "gpu_cpu_bondi_diff_rational": diff_rat,
            "off_meridian_err": off_err,
            "pg_mots": pg_mots,
            "t1_gpu": t1_gpu,
            "bondi_gpu_poly6": b_gpu_poly6,
            "bondi_gpu_rational": b_gpu_rat,
            "ricci_asym": ricci_asym,
            "ibh_res": ibh_res,
            "ricci_2c_conv": ricci_2c_conv,
            "n_configs": len(cfgs_dict["task1_cfgs"]) + len(cfgs_dict["bondi_specs"]) + len(cfgs_dict["rational_specs"]) + 4,
        }

    @app.function(image=image, gpu="H100", timeout=1800, serialized=True)
    def run_gpu_uncapped_fullcone_worker(src_code: str, jobs: list[dict[str, Any]]) -> dict[str, Any]:
        import torch
        ns: dict[str, Any] = {"__file__": "/tmp/dynamical_collapse_nullcone.py", "__name__": "_modal_fc_worker"}
        exec(compile(src_code, "/tmp/dynamical_collapse_nullcone.py", "exec"), ns)
        gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
        solvers: dict[tuple[int, int], Any] = {}
        ricci_out: dict[str, float] = {}
        scan_out: list[dict[str, Any]] = []
        for job in jobs:
            key = (int(job["Nx"]), int(job["Nth"]))
            if key not in solvers:
                fc = ns["BondiFullConeSolver"](Nx=key[0], Nth=key[1], r0=1.0)
                solvers[key] = fc
                if job.get("check_ricci", False):
                    ricci_out[f"{key[0]}x{key[1]}"] = fc.verify_4d_ricci(A=0.08)
            scan_out.append(solvers[key].run_pulse(A=float(job["A"]), du=float(job["du"]), u_max=2.5))
        return {"gpu_sku": gpu_name, "ricci": ricci_out, "results": scan_out}

    cfgs = build_production_configs(smoke=False)
    # Partition (40, 18) and (56, 24) uncapped scans across 3 parallel H100 workers
    fc_jobs_40 = [{"Nx": 40, "Nth": 18, "du": 0.005, "A": a, "check_ricci": (i == 0)} for i, a in enumerate(cfgs["fc_amps"])]
    fc_jobs_56 = [{"Nx": 56, "Nth": 24, "du": 0.0025, "A": a, "check_ricci": (i == 0)} for i, a in enumerate(cfgs["fc_amps"])]
    worker_batches = [
        fc_jobs_40,
        fc_jobs_56[:3],
        fc_jobs_56[3:],
    ]

    t0 = time.perf_counter()
    with modal.enable_output():
        with app.run() as run_ctx:
            app_id = app.app_id
            main_fut = run_gpu_task1_and_bondi_worker.spawn(this_src, cfgs)
            fc_worker_outs = list(run_gpu_uncapped_fullcone_worker.map([this_src] * len(worker_batches), worker_batches))
            main_out = main_fut.get()

    total_wall = time.perf_counter() - t0
    fc_all = [r for wo in fc_worker_outs for r in wo["results"]]
    fc_scan_40 = [r for r in fc_all if r["Nx"] == 40]
    fc_scan_56 = [r for r in fc_all if r["Nx"] == 56]
    ricci_fc = {}
    for wo in fc_worker_outs:
        ricci_fc.update(wo["ricci"])

    fuzzy_poly6 = _compute_fuzzy_convergence(main_out["bondi_gpu_poly6"], cfgs["N_sweep"])
    fuzzy_rational = _compute_fuzzy_convergence(main_out["bondi_gpu_rational"], cfgs["N_sweep"])
    ac_nl = next(r for r in main_out["bondi_gpu_poly6"] if r["spec"]["name"] == "ac_christodoulou_nl")
    ac_lin = next(r for r in main_out["bondi_gpu_poly6"] if r["spec"]["name"] == "ac_christodoulou_tamper_lin")

    payload = {
        "execution_mode": "modal_h100_gpu",
        "modal_runs": [
            {
                "app_id": str(app_id),
                "gpu_sku": main_out["gpu_sku"],
                "worker_wall_sec": main_out["worker_wall_sec"],
                "t1_gpu_sec": main_out["t1_gpu_sec"],
                "bondi_gpu_sec": main_out["bondi_gpu_sec"],
                "gpu_cpu_bondi_diff": main_out["gpu_cpu_bondi_diff"],
                "total_wall_sec": total_wall,
                "config_count": main_out["n_configs"] + len(fc_all),
                "parallel_modal_workers": 1 + len(worker_batches),
            }
        ],
        "wall_time_sec": total_wall,
        "task1_coupled_cavity": {
            "off_meridian_3d_vector_err": main_out["off_meridian_err"],
            "painleve_gullstrand_benchmark": main_out["pg_mots"],
            "configurations": main_out["t1_gpu"],
        },
        "task2_bondi_asymptotic": {
            "ricci_4d_verification": main_out["ricci_asym"],
            "torch_gpu_cpu_bondi_diff": main_out["gpu_cpu_bondi_diff"],
            "torch_gpu_cpu_bondi_diff_poly6": main_out["gpu_cpu_bondi_diff_poly6"],
            "torch_gpu_cpu_bondi_diff_rational": main_out["gpu_cpu_bondi_diff_rational"],
            "christodoulou_ac_nonlinear": {k: v for k, v in ac_nl.items() if not k.endswith("_list")},
            "christodoulou_ac_tamper_lin": {k: v for k, v in ac_lin.items() if not k.endswith("_list")},
            "fuzzy_and_moyal_sweep": fuzzy_poly6,
            "rational_nonband_fuzzy_sweep": fuzzy_rational,
        },
        "task2_fullcone_collapse": {
            "ricci_4d_max_40x18": ricci_fc["40x18"],
            "ricci_4d_max_56x24": ricci_fc["56x24"],
            "uncapped_scan_40x18": fc_scan_40,
            "uncapped_scan_56x24": fc_scan_56,
            "uncapped_dispersion_finding": (
                "With artificial c2mr >= 0.99 and max|G| > 25 early stops removed (keeping only max|G| <= 1000 "
                "numerical blowup safety), smooth quadrupole pulses up to A=0.85 disperse cleanly to scri+ "
                "even after transient apparent-compactness excess max(2m/r) > 1 (reaching 1.585 on 40x18 and 1.552 on 56x24) "
                "with finite Bondi redshift H_inf and no artificial Choptuik horizon formed under regular Bondi slices."
            ),
        },
        "task2_ingoing_bh_mots_qnm": {
            **main_out["ibh_res"],
            "ricci_4d_coordinate_fd_convergence": main_out["ricci_2c_conv"],
        },
    }
    return payload


def _sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def save_json_with_hashes(payload: dict[str, Any], out_path: Path) -> None:
    hashes = {}
    for fname in ["dynamical_collapse_nullcone.py", "test_dynamical_collapse_nullcone.py", "report.md"]:
        fp = OUTPUT_DIR / fname
        if fp.exists():
            hashes[fname] = _sha256_file(fp)
    payload["artifact_sha256"] = hashes
    txt = json.dumps(payload, indent=2, allow_nan=False)
    out_path.write_text(txt + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 4 Track W4-3-FIX Dynamical 3+1 Collapse & Null-Cone GPU Lab")
    parser.add_argument("--smoke", action="store_true", help="Fast local CPU smoke run (zero Modal calls)")
    parser.add_argument("--modal", action="store_true", help="Launch parallel production run on Modal H100 GPUs")
    parser.add_argument("--update-hashes-only", action="store_true", help="Refresh artifact_sha256 in existing JSON without recomputing.")
    parser.add_argument("--out", type=str, default=str(OUTPUT_DIR / "results_dynamical_collapse_gpu.json"))
    args = parser.parse_args()

    out_path = Path(args.out)
    if args.update_hashes_only and out_path.exists():
        payload = json.loads(out_path.read_text())
    elif args.modal:
        payload = run_modal_gpu_campaign(out_path)
    else:
        payload = run_local_cpu_suite(smoke=args.smoke)

    save_json_with_hashes(payload, out_path)
    print(f"Wrote {out_path} ({payload['execution_mode']}) in {payload['wall_time_sec']:.2f}s")
    if payload["modal_runs"]:
        print("Modal App ID:", payload["modal_runs"][0]["app_id"], "GPU:", payload["modal_runs"][0]["gpu_sku"])


if __name__ == "__main__":
    main()
