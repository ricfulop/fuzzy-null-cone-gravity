"""Coupled (hh, h-gamma, gamma-gamma) 4D Positivity & WGC Extremal BH Shift Clarabel SDP.

Implements:
  1. Positive-control models (1-loop QED, 1-loop Scalar QED, Heterotic string, Type I string)
     and Reissner-Nordstrom extremal black hole charge-to-mass shift combinations:
       W_elec = g2 + f2 - 4*h2,  W_mag = g2 + f2 + 4*h2,  W_dyon = g2 - f2.
  2. Exact 4-gamma 5-sum-rule basis (I_g, I_f, I_h, I_0, I_{beta^2}) using stable 3-term Jacobi
     polynomial recurrences + projective 2203.08164 reproduction.
  3. Non-projective 3x3 (ell=2: |hh;0+>, |gg;0+>, |gg;2+>) & 4x4 (even ell>=4: +|hh;4+>) +
     2x2 (0+, 0-, odd ell, and h-gamma -> h-gamma indefinite-polarization difference) Clarabel
     primal-dual SDP with finite-s gravitational eikonal subtraction and Bekenstein-Hawking
     entropy disk absorption (1 - delta_BH) I <= P_J <= (1 + delta_BH) I.
  4. Verified primal-dual optimality gaps (< 1e-8) and unscaled Farkas infeasibility certificates.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import numpy as np
from scipy import sparse
from scipy.special import j0 as sp_j0
from scipy.special import jv as sp_jv
from scipy.special import kn as sp_kn
from scipy.special import sici

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_bridgeB as cb


# ---------------------------------------------------------------------------
# 1. Model definitions & WGC observables
# ---------------------------------------------------------------------------


@dataclass
class CoupledEFTModel:
    """EFT Wilson coefficients for coupled Einstein-Maxwell + 4-graviton EFT (M_gap = 1)."""

    name: str
    category: str  # "control_pos" | "wgc_probe" | "excluded_probe"
    M_gap: float = 1.0
    k2: float = 0.01  # 8*pi*G_N*M_gap^2 = (M_gap / M_Pl,red)^2 = 1/M_P^2 in M=1 units
    g2: float = 0.0  # 4-gamma (++--) s^2 coeff in M_gap=1 units
    f2: float = 0.0  # 4-gamma (++++) (s^2+t^2+u^2) coeff
    h2: float = 0.0  # beta / M_P^2 = k2 * c_{RF^2} in h(s,t,u)
    f3: float = 0.0
    h3: float = 0.0
    a3_4h: float = 0.0  # 4-graviton R^3 coeff (in 1/k2 units)
    g0_4h: float = 0.0  # 4-graviton R^4 forward coeff (in 1/k2 units)
    f0_4h: float = 0.0
    c_dil_4h: float = 0.0
    notes: str = ""

    def alpha1(self) -> float:
        """Lagrangian (F^2)^2 coefficient alpha_1 = (g2 + f2) / 16."""
        return (self.g2 + self.f2) / 16.0

    def alpha2(self) -> float:
        """Lagrangian (F F~)^2 coefficient alpha_2 = (g2 - f2) / 16."""
        return (self.g2 - self.f2) / 16.0

    def c_RF2(self) -> float:
        """Lagrangian Weyl-Maxwell coefficient beta = M_P^2 * h2 = h2 / k2."""
        return self.h2 / self.k2 if self.k2 > 0.0 else 0.0

    def wgc_electric(self) -> float:
        """Electric WGC combination g2 + f2 - 4*h2 = 4*(4*alpha_1 - beta/M_P^2)."""
        return self.g2 + self.f2 - 4.0 * self.h2

    def wgc_magnetic(self) -> float:
        """Magnetic WGC combination g2 + f2 + 4*h2 = 4*(4*alpha_1 + beta/M_P^2)."""
        return self.g2 + self.f2 + 4.0 * self.h2

    def wgc_dyonic(self) -> float:
        """Dyonic WGC combination g2 - f2 = 16*alpha_2."""
        return self.g2 - self.f2


def make_qed_1loop(
    alpha: float = 1.0 / 137.035999,
    mu: float = 1e-4,
    beta_mode: str = "2203",
) -> CoupledEFTModel:
    """1-loop Dirac QED minimally coupled to GR (M_gap = 2*m_e = 1, k2 = mu = M^2/M_P^2)."""
    g2 = (176.0 / 45.0) * alpha**2 - (22.0 / (45.0 * math.pi)) * alpha * mu
    f2 = -(16.0 / 15.0) * alpha**2
    if beta_mode == "2203":
        hat_beta = -1.0 / (180.0 * math.pi)
    elif beta_mode == "lag_4b3":
        hat_beta = 1.0 / (90.0 * math.pi)
    else:
        raise ValueError(f"Unknown beta_mode={beta_mode}")
    h2 = hat_beta * alpha * mu
    f3 = -(128.0 / 63.0) * alpha**2
    h3 = -(64.0 / 315.0) * alpha**2
    pref4h = mu / (64.0 * math.pi**2)
    return CoupledEFTModel(
        name=f"1loop_QED_a{alpha:.3g}_k2_{mu:.1e}_{beta_mode}",
        category="control_pos",
        k2=mu,
        g2=g2,
        f2=f2,
        h2=h2,
        f3=f3,
        h3=h3,
        a3_4h=(-4.0 / 315.0) * pref4h,
        g0_4h=(2.0 * 58.0 / 1575.0) * pref4h,
        f0_4h=-(32.0 / 945.0) * pref4h,
        notes=f"1-loop Dirac QED, beta_mode={beta_mode}",
    )


def make_sqed_1loop(
    alpha: float = 1.0 / 137.035999,
    mu: float = 1e-4,
    beta_mode: str = "2203",
) -> CoupledEFTModel:
    """1-loop Scalar QED minimally coupled to GR (M_gap = 2*m_phi = 1, k2 = mu = M^2/M_P^2)."""
    g2 = (32.0 / 45.0) * alpha**2 - (4.0 / (45.0 * math.pi)) * alpha * mu
    f2 = (8.0 / 15.0) * alpha**2
    if beta_mode == "2203":
        hat_beta = 1.0 / (360.0 * math.pi)
    elif beta_mode == "lag_4b3":
        hat_beta = -1.0 / (180.0 * math.pi)
    else:
        raise ValueError(f"Unknown beta_mode={beta_mode}")
    h2 = hat_beta * alpha * mu
    f3 = (64.0 / 63.0) * alpha**2
    h3 = (64.0 / 630.0) * alpha**2
    pref4h = mu / (64.0 * math.pi**2)
    return CoupledEFTModel(
        name=f"1loop_sQED_a{alpha:.3g}_k2_{mu:.1e}_{beta_mode}",
        category="control_pos",
        k2=mu,
        g2=g2,
        f2=f2,
        h2=h2,
        f3=f3,
        h3=h3,
        a3_4h=(2.0 / 315.0) * pref4h,
        g0_4h=(2.0 * 16.0 / 1575.0) * pref4h,
        f0_4h=(16.0 / 945.0) * pref4h,
        notes=f"1-loop Scalar QED, beta_mode={beta_mode}",
    )


def make_heterotic_string(k2: float = 0.01) -> CoupledEFTModel:
    """Tree-level Heterotic string coupled (4h, 2h2g, 4g) with M_s = 1, 8*pi*G_N = k2."""
    z3 = 1.2020569031595942
    return CoupledEFTModel(
        name=f"Heterotic_tree_k2_{k2:g}",
        category="control_pos",
        k2=k2,
        g2=3.0 * k2,
        f2=0.0,
        h2=0.0,
        f3=0.0,
        h3=0.0,
        a3_4h=0.0,
        g0_4h=2.0 * z3 + 1.0,
        f0_4h=0.0,
        c_dil_4h=1.0,
        notes="Heterotic string tree amplitude (f2=h2=a3=0, g2=3*k2, g0_4h=2*zeta(3)+1)",
    )


def make_typeI_string(alpha_ym: float = 0.05, k2: float = 0.01) -> CoupledEFTModel:
    """Tree-level Type I open+closed superstring (D9 gauge + bulk graviton, M_s = 1)."""
    z3 = 1.2020569031595942
    return CoupledEFTModel(
        name=f"TypeI_open_closed_aYM{alpha_ym:g}_k2_{k2:g}",
        category="control_pos",
        k2=k2,
        g2=alpha_ym * (math.pi**2 / 2.0),
        f2=0.0,
        h2=0.0,
        f3=0.0,
        h3=0.0,
        a3_4h=0.0,
        g0_4h=2.0 * z3,
        f0_4h=0.0,
        c_dil_4h=0.0,
        notes="Type I open D9 gauge (g2=alpha_YM*pi^2/2) + closed bulk superstring",
    )


# ---------------------------------------------------------------------------
# 2. Jacobi recurrence & exact 4-gamma kernels + Bessel high-s limit
# ---------------------------------------------------------------------------


def jacobi_eval_table(n_max: int, alpha: int, beta: int, x: np.ndarray) -> np.ndarray:
    """Evaluate Jacobi polynomials P^{(alpha, beta)}_n(x) for n=0..n_max via 3-term recurrence."""
    out = np.zeros((n_max + 1, len(x)), dtype=np.float64)
    out[0] = 1.0
    if n_max == 0:
        return out
    out[1] = 0.5 * (alpha - beta + (alpha + beta + 2.0) * x)
    for n in range(1, n_max):
        c1 = 2.0 * (n + 1) * (n + alpha + beta + 1) * (2 * n + alpha + beta)
        c2 = (2 * n + alpha + beta + 1) * (alpha**2 - beta**2)
        c3 = (2 * n + alpha + beta) * (2 * n + alpha + beta + 1) * (2 * n + alpha + beta + 2)
        c4 = 2.0 * (n + alpha) * (n + beta) * (2 * n + alpha + beta + 2)
        out[n + 1] = ((c2 + c3 * x) * out[n] - c4 * out[n - 1]) / c1
    return out


def eval_4gamma_kernels_at_m2(
    ell_max: int, m2: float, u_grid: np.ndarray
) -> Dict[str, np.ndarray]:
    """Compute exact 2203.08164 dispersion kernels across spins ell=0..ell_max at mass^2=m2."""
    u = np.asarray(u_grid, dtype=np.float64)
    x = 1.0 + 2.0 * u / m2
    n_u = len(u)

    P00 = jacobi_eval_table(ell_max, 0, 0, x)
    P04 = jacobi_eval_table(max(0, ell_max - 2), 0, 4, x)
    P22 = jacobi_eval_table(max(0, ell_max - 2), 2, 2, x)
    P40 = jacobi_eval_table(max(0, ell_max - 2), 4, 0, x)

    m4 = m2 * m2
    m6 = m4 * m2
    upm2 = u + m2
    umm2 = u - m2
    u2_m4 = u * u - m4
    m4_u2 = m4 - u * u

    Ig1 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    Ig2 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    If = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    Ih = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    I01 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    I02 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    Ib1 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    Ib2 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    Ib3 = np.zeros((ell_max + 1, n_u), dtype=np.float64)
    F00_tab = P00

    for ell in range(ell_max + 1):
        F00 = P00[ell]
        ll1 = float(ell * (ell + 1))
        Ig1[ell] = (u + m2 * F00) / (m4 * upm2)
        If[ell] = (
            ll1 * (u**3) / (m6 * u2_m4)
            - (u**2) * (3.0 * u + 4.0 * m2) / (2.0 * m6 * upm2**2)
            + m4 * (u + 2.0 * m2) / (2.0 * m6 * upm2**2) * F00
        )
        I01[ell] = ll1 * (u**2) / (m6 * upm2) + u * (1.0 - F00) / (m2 * upm2**2)
        Ib1[ell] = ll1 * (u**2) / (4.0 * m6 * (m2 - u))
        if ell >= 2:
            F04 = P04[ell - 2]
            F22 = P22[ell - 2] / (0.5 * ell * (ell - 1))
            F40 = P40[ell - 2] / ((ell + 2) * (ell + 1) * ell * (ell - 1) / 24.0)
            fac = (ell - 1) * ell * (ell + 1) * (ell + 2)
            sqrt_fac = math.sqrt(float(fac))

            Ig2[ell] = (u + umm2 * F04) / (m4 * umm2)
            Ih[ell] = (
                sqrt_fac
                * (2.0 * (u**3) + u * (u**2 + m2 * u - 2.0 * m4) * F22)
                / (8.0 * m6 * m4_u2)
            )
            I02[ell] = (
                ll1 * (u**2) / (m6 * umm2)
                + u * (m2 - 7.0 * u + umm2 * F04) / (m6 * umm2)
            )
            Ib2[ell] = (u**2) * (7.0 * u + 8.0 * m2) / (4.0 * m6 * upm2**2) - ll1 * (u**2) / (
                4.0 * m6 * upm2
            )
            Ib3[ell] = (
                float(fac) * (u**2) * (u + 2.0 * m2) / (96.0 * m6 * upm2**2) * F40
            )

    return {
        "Ig1": Ig1,
        "Ig2": Ig2,
        "If": If,
        "Ih": Ih,
        "I01": I01,
        "I02": I02,
        "Ib1": Ib1,
        "Ib2": Ib2,
        "Ib3": Ib3,
        "F00": F00_tab,
    }


def eval_4gamma_kernels_bessel_at_sb(
    m2: float, b_val: float, u_grid: np.ndarray
) -> Dict[str, np.ndarray]:
    """Evaluate 2203.08164 kernels in impact-parameter limit ell + 0.5 = 0.5*b*sqrt(m2) at large m2."""
    u = np.asarray(u_grid, dtype=np.float64)
    p = np.sqrt(np.maximum(-u, 0.0))
    m = math.sqrt(m2)
    m4 = m2 * m2
    m6 = m4 * m2
    upm2 = u + m2
    umm2 = u - m2
    u2_m4 = u * u - m4
    m4_u2 = m4 - u * u

    th = 2.0 * np.arcsin(np.minimum(p / m, 0.999999))
    sq = np.sqrt(np.where(th > 1e-10, th / np.sin(th), 1.0))
    arg = 0.5 * b_val * m * th
    F00 = sp_j0(arg) * sq
    ell = max(2.0, 0.5 * b_val * m - 0.5)
    ll1 = ell * (ell + 1.0)
    fac = max(0.0, (ell - 1.0) * ell * (ell + 1.0) * (ell + 2.0))
    sqrt_fac = math.sqrt(fac)

    J2 = sp_jv(2, arg) * sq
    J4 = sp_jv(4, arg) * sq
    alpha04 = math.sqrt(max(0.0, ll1 - 11.0 / 3.0))
    F04 = sp_j0(alpha04 * th) * sq / ((1.0 + u / m2) ** 2)
    Ih_val = (sqrt_fac * 2.0 * (u**3) - 2.0 * m4 * (u**2 + m2 * u - 2.0 * m4) * J2 / upm2) / (8.0 * m6 * m4_u2)
    Ib3_val = (u + 2.0 * m2) * J4 / (4.0 * m2 * upm2**2)

    Ig1 = (u + m2 * F00) / (m4 * upm2)
    Ig2 = (u + umm2 * F04) / (m4 * umm2)
    If = (
        ll1 * (u**3) / (m6 * u2_m4)
        - (u**2) * (3.0 * u + 4.0 * m2) / (2.0 * m6 * upm2**2)
        + m4 * (u + 2.0 * m2) / (2.0 * m6 * upm2**2) * F00
    )
    I01 = ll1 * (u**2) / (m6 * upm2) + u * (1.0 - F00) / (m2 * upm2**2)
    I02 = ll1 * (u**2) / (m6 * umm2) + u * (m2 - 7.0 * u + umm2 * F04) / (m6 * umm2)
    Ib1 = ll1 * (u**2) / (4.0 * m6 * (m2 - u))
    Ib2 = (u**2) * (7.0 * u + 8.0 * m2) / (4.0 * m6 * upm2**2) - ll1 * (u**2) / (4.0 * m6 * upm2)

    return {
        "Ig1": Ig1,
        "Ig2": Ig2,
        "If": If,
        "Ih": Ih_val,
        "I01": I01,
        "I02": I02,
        "Ib1": Ib1,
        "Ib2": Ib2,
        "Ib3": Ib3_val,
        "F00": F00,
    }


def build_p_smearing_grid(
    p_ir: float = 1e-3,
    p_max: float = 0.99,
    n_log: int = 32,
    n_lin: int = 56,
    n_poly: int = 6,
) -> Dict[str, Any]:
    """Construct split log + Gauss-Legendre p quadrature grid on [p_ir, p_max] and polynomial basis."""
    p_mid = min(0.08, max(5.0 * p_ir, 0.02))
    if p_ir < p_mid * 0.95:
        edges_log = np.geomspace(p_ir, p_mid, n_log // 2 + 1)
        edges_lin = np.linspace(p_mid, p_max, n_lin // 2 + 1)
        edges = np.concatenate([edges_log, edges_lin[1:]])
    else:
        edges = np.linspace(p_ir, p_max, n_lin + 1)

    xq, wq = np.polynomial.legendre.leggauss(2)
    mids = 0.5 * (edges[:-1] + edges[1:])
    half = 0.5 * np.diff(edges)
    p = (half[:, None] * xq[None, :] + mids[:, None]).ravel()
    w = (half[:, None] * wq[None, :]).ravel()
    p2 = p * p
    u = -p2

    Phi = np.zeros((n_poly, len(p)), dtype=np.float64)
    for k in range(n_poly):
        Phi[k] = ((1.0 - p) ** 3) * (p ** (k + 1))
    for k in range(n_poly):
        Phi[k] /= max(float(np.sum(np.abs(Phi[k]) * w)), 1e-12)

    return {
        "p_ir": float(p_ir),
        "p_max": float(p_max),
        "p": p,
        "w": w,
        "p2": p2,
        "u": u,
        "Phi": Phi,
        "n_poly": n_poly,
    }


def _pack_sym_col_upper(mat: np.ndarray) -> np.ndarray:
    """Pack symmetric d x d matrix into Clarabel col_upper vector."""
    d = mat.shape[0]
    sq2 = math.sqrt(2.0)
    out = np.empty(d * (d + 1) // 2, dtype=np.float64)
    idx = 0
    for j in range(d):
        for i in range(j + 1):
            out[idx] = mat[i, j] if i == j else sq2 * mat[i, j]
            idx += 1
    return out


def _unpack_sym_col_upper(vec: np.ndarray, d: int) -> np.ndarray:
    """Inverse of _pack_sym_col_upper."""
    sq2_inv = 1.0 / math.sqrt(2.0)
    mat = np.zeros((d, d), dtype=np.float64)
    idx = 0
    for j in range(d):
        for i in range(j + 1):
            if i == j:
                mat[i, j] = vec[idx]
            else:
                v = vec[idx] * sq2_inv
                mat[i, j] = v
                mat[j, i] = v
            idx += 1
    return mat


def verify_farkas_clarabel(
    A_orig: sparse.csc_matrix,
    b_orig: np.ndarray,
    cones: List[Any],
    z_raw: np.ndarray,
    tol: float = 1e-5,
) -> Dict[str, Any]:
    """Verify Clarabel PrimalInfeasible Farkas dual ray on ORIGINAL unscaled (A_orig, b_orig)."""
    z = np.asarray(z_raw, dtype=np.float64)
    z_norm = float(np.linalg.norm(z))
    if z_norm <= 1e-30:
        return {"verified": False, "reason": "zero_ray"}
    btz = float(b_orig @ z)
    atz_norm = float(np.linalg.norm(A_orig.T @ z))
    rel_atz = atz_norm / z_norm
    rel_btz = btz / z_norm

    min_nonneg = 0.0
    min_soc_margin = 0.0
    min_psd_eig = 0.0
    pos = 0
    for cone in cones:
        if isinstance(cone, clarabel.ZeroConeT):
            pos += int(cone.dim)
        elif isinstance(cone, clarabel.NonnegativeConeT):
            dim = int(cone.dim)
            seg = z[pos : pos + dim]
            if len(seg):
                min_nonneg = min(min_nonneg, float(np.min(seg)) / z_norm)
            pos += dim
        elif isinstance(cone, clarabel.SecondOrderConeT):
            dim = int(cone.dim)
            seg = z[pos : pos + dim]
            margin = float(seg[0] - np.linalg.norm(seg[1:])) / z_norm
            min_soc_margin = min(min_soc_margin, margin)
            pos += dim
        elif isinstance(cone, clarabel.PSDTriangleConeT):
            d = int(cone.dim)
            n_tri = d * (d + 1) // 2
            seg = z[pos : pos + n_tri]
            M = _unpack_sym_col_upper(seg, d)
            eigs = np.linalg.eigvalsh(M)
            min_psd_eig = min(min_psd_eig, float(np.min(eigs)) / z_norm)
            pos += n_tri
        else:
            pos += int(cone.dim)

    ok = (
        (rel_btz < -1e-11)
        and (rel_atz < tol)
        and (min_nonneg > -tol)
        and (min_soc_margin > -tol)
        and (min_psd_eig > -tol)
    )
    return {
        "verified": bool(ok),
        "b_dot_z": btz,
        "rel_b_dot_z": rel_btz,
        "rel_AT_z": rel_atz,
        "min_nonneg_rel": min_nonneg,
        "min_soc_margin_rel": min_soc_margin,
        "min_psd_eig_rel": min_psd_eig,
    }


def solve_clarabel_sdp_certified(
    c: np.ndarray,
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    A_in: Optional[np.ndarray],
    b_in: Optional[np.ndarray],
    A_soc: Optional[np.ndarray] = None,
    b_soc: Optional[np.ndarray] = None,
    soc_dims: Optional[List[int]] = None,
    A_psd: Optional[np.ndarray] = None,
    b_psd: Optional[np.ndarray] = None,
    psd_dims: Optional[List[int]] = None,
    col_scales: Optional[np.ndarray] = None,
    tol_gap: float = 1e-10,
) -> Dict[str, Any]:
    """Solve Clarabel linear-equality + nonneg + SOC + PSD-LMI problem with SVD row & column conditioning."""
    n_var = len(c)
    if col_scales is None:
        d_col = np.ones(n_var, dtype=np.float64)
    else:
        d_col = np.asarray(col_scales, dtype=np.float64)

    c_col = np.asarray(c, dtype=np.float64) * d_col
    def _build_and_solve(use_svd: bool, tol_try: float, red_tol: float, max_it: int) -> Tuple[Any, str, sparse.csc_matrix, np.ndarray, List[Any], np.ndarray, Optional[np.ndarray], int]:
        row_blocks = []
        b_blocks = []
        cones: List[Any] = []
        tail_cones: List[Any] = []
        eq_scales_loc = np.ones(len(b_eq), dtype=np.float64)
        T_pre_loc: Optional[np.ndarray] = None
        r_eq_loc = len(b_eq)

        if len(b_eq) > 0:
            A_eq_d = A_eq * d_col[None, :]
            norms = np.maximum(np.max(np.abs(A_eq_d), axis=1), np.abs(b_eq))
            eq_scales_loc = np.where(norms > 1e-14, norms, 1.0)
            A_eq_r = A_eq_d / eq_scales_loc[:, None]
            b_eq_r = b_eq / eq_scales_loc
            if use_svd:
                U, S, Vt = np.linalg.svd(A_eq_r, full_matrices=False)
                keep_r = S > 1e-13 * max(float(S[0]), 1e-30)
                r_eq_loc = int(np.sum(keep_r))
                Uk = U[:, keep_r]
                Sk = S[keep_r]
                Vtk = Vt[keep_r, :]
                T_pre_loc = (Uk / Sk[None, :]).T / eq_scales_loc[None, :]
                row_blocks.append(sparse.csc_matrix(Vtk))
                b_blocks.append((Uk.T @ b_eq_r) / Sk)
            else:
                row_blocks.append(sparse.csc_matrix(A_eq_r))
                b_blocks.append(b_eq_r)
            cones.append(clarabel.ZeroConeT(r_eq_loc))

        in_scales_loc = np.ones(0, dtype=np.float64)
        if A_in is not None and b_in is not None and len(b_in) > 0:
            A_in_d = A_in * d_col[None, :]
            in_norms = np.maximum(np.max(np.abs(A_in_d), axis=1), np.abs(b_in))
            in_scales_loc = np.where(in_norms > 1e-14, in_norms, 1.0)
            row_blocks.append(sparse.csc_matrix(A_in_d / in_scales_loc[:, None]))
            b_blocks.append(b_in / in_scales_loc)
            c_nn = clarabel.NonnegativeConeT(len(b_in))
            cones.append(c_nn)
            tail_cones.append(c_nn)

        if A_soc is not None and b_soc is not None and soc_dims:
            row_blocks.append(sparse.csc_matrix(A_soc * d_col[None, :]))
            b_blocks.append(b_soc)
            for d in soc_dims:
                c_sc = clarabel.SecondOrderConeT(int(d))
                cones.append(c_sc)
                tail_cones.append(c_sc)

        if A_psd is not None and b_psd is not None and psd_dims:
            row_blocks.append(sparse.csc_matrix(A_psd * d_col[None, :]))
            b_blocks.append(b_psd)
            for d in psd_dims:
                c_ps = clarabel.PSDTriangleConeT(int(d))
                cones.append(c_ps)
                tail_cones.append(c_ps)

        A_sc = sparse.vstack(row_blocks, format="csc")
        b_sc = np.concatenate(b_blocks)
        P0 = sparse.csc_matrix((n_var, n_var))
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.equilibrate_enable = True
        settings.tol_gap_abs = tol_try
        settings.tol_gap_rel = tol_try
        settings.tol_feas = tol_try
        settings.tol_infeas_abs = tol_try
        settings.tol_infeas_rel = tol_try
        settings.reduced_tol_gap_abs = red_tol
        settings.reduced_tol_gap_rel = red_tol
        settings.reduced_tol_feas = red_tol
        settings.reduced_tol_infeas_abs = red_tol
        settings.reduced_tol_infeas_rel = red_tol
        settings.max_iter = max_it
        r_cl = clarabel.DefaultSolver(P0, c_col, A_sc, b_sc, cones, settings).solve()
        return r_cl, str(r_cl.status), eq_scales_loc, in_scales_loc, tail_cones, T_pre_loc, r_eq_loc

    res = None
    st = ""
    eq_scales = np.ones(len(b_eq), dtype=np.float64)
    in_scales = np.ones(0, dtype=np.float64)
    tail_cones: List[Any] = []
    T_pre: Optional[np.ndarray] = None
    r_eq = len(b_eq)
    used_svd = True

    attempts = [
        (True, tol_gap, 1e-9, 8000),
        (False, max(tol_gap, 1e-10), 1e-9, 10000),
        (True, max(tol_gap, 1e-9), 1e-8, 12000),
    ]
    best_feas = None
    best_score = (False, float("inf"))
    for use_svd, tol_try, red_tol, max_it in attempts:
        res_t, st_t, eq_s_t, in_s_t, tail_t, T_t, r_t = _build_and_solve(
            use_svd, tol_try, red_tol, max_it
        )
        if st_t in ("PrimalInfeasible", "DualInfeasible"):
            res, st, eq_scales, in_scales, tail_cones, T_pre, r_eq, used_svd = (
                res_t, st_t, eq_s_t, in_s_t, tail_t, T_t, r_t, use_svd
            )
            best_feas = None
            break
        if st_t in ("Solved", "AlmostSolved"):
            p_chk = float(res_t.obj_val)
            d_chk = float(res_t.obj_val_dual)
            gap_chk = cb.solve_primal_dual_gap(p_chk, d_chk)
            x_chk = np.array(res_t.x, dtype=np.float64) * d_col
            rel_eq_chk = float(np.max(np.abs(A_eq @ x_chk - b_eq) / eq_s_t)) if len(b_eq) else 0.0
            cand = (res_t, st_t, eq_s_t, in_s_t, tail_t, T_t, r_t, use_svd)
            score = (not (rel_eq_chk < 1e-6), gap_chk if not math.isnan(gap_chk) else float("inf"))
            if best_feas is None or score < best_score:
                best_feas = cand
                best_score = score
            if (not math.isnan(gap_chk)) and gap_chk < 1e-8 and rel_eq_chk < 1e-7:
                break
        else:
            res, st, eq_scales, in_scales, tail_cones, T_pre, r_eq, used_svd = (
                res_t, st_t, eq_s_t, in_s_t, tail_t, T_t, r_t, use_svd
            )

    if best_feas is not None:
        res, st, eq_scales, in_scales, tail_cones, T_pre, r_eq, used_svd = best_feas

    orig_blocks = []
    orig_b = []
    orig_cones: List[Any] = []
    if len(b_eq) > 0:
        orig_blocks.append(sparse.csc_matrix(A_eq))
        orig_b.append(b_eq)
        orig_cones.append(clarabel.ZeroConeT(len(b_eq)))
    if A_in is not None and b_in is not None and len(b_in) > 0:
        orig_blocks.append(sparse.csc_matrix(A_in))
        orig_b.append(b_in)
    if A_soc is not None and b_soc is not None and soc_dims:
        orig_blocks.append(sparse.csc_matrix(A_soc))
        orig_b.append(b_soc)
    if A_psd is not None and b_psd is not None and psd_dims:
        orig_blocks.append(sparse.csc_matrix(A_psd))
        orig_b.append(b_psd)
    orig_cones.extend(tail_cones)
    A_orig = sparse.vstack(orig_blocks, format="csc")
    b_orig = np.concatenate(orig_b)

    z_scaled = np.array(res.z, dtype=np.float64)
    z_parts = []
    idx = 0
    if len(b_eq) > 0:
        if used_svd:
            assert T_pre is not None
            z_parts.append(T_pre.T @ z_scaled[idx : idx + r_eq])
        else:
            z_parts.append(z_scaled[idx : idx + r_eq] / eq_scales)
        idx += r_eq
    if len(in_scales) > 0:
        z_parts.append(z_scaled[idx : idx + len(in_scales)] / in_scales)
        idx += len(in_scales)
    if idx < len(z_scaled):
        z_parts.append(z_scaled[idx:])
    z_unscaled = np.concatenate(z_parts) if z_parts else np.zeros(0, dtype=np.float64)

    is_feasible = st in ("Solved", "AlmostSolved")
    if is_feasible:
        p_obj = float(res.obj_val)
        d_obj = float(res.obj_val_dual)
        gap = cb.solve_primal_dual_gap(p_obj, d_obj)
        x_val = np.array(res.x, dtype=np.float64) * d_col
        eq_res = float(np.max(np.abs(A_eq @ x_val - b_eq))) if len(b_eq) else 0.0
        return {
            "feasible": True,
            "status": st,
            "obj_val": p_obj if not math.isnan(p_obj) else None,
            "obj_val_dual": d_obj if not math.isnan(d_obj) else None,
            "rel_dual_gap": float(gap) if not math.isnan(gap) else 0.0,
            "max_eq_res": eq_res,
            "x": x_val,
            "farkas": None,
        }
    farkas = verify_farkas_clarabel(A_orig, b_orig, orig_cones, z_unscaled, tol=1e-5)
    return {
        "feasible": False,
        "status": st,
        "obj_val": None,
        "obj_val_dual": None,
        "rel_dual_gap": 0.0,
        "max_eq_res": 0.0,
        "x": None,
        "farkas": farkas,
    }


# ---------------------------------------------------------------------------
# 3. Coupled (hh, h-gamma, gamma-gamma) Non-Projective Finite-s + BH System
# ---------------------------------------------------------------------------


@dataclass
class CoupledPhotonGravitonSystem:
    """Assembled non-projective 3x3 / 4x4 + 2x2 finite-s dispersion + BH absorption system."""

    k2: float
    p_ir: float
    R_gamma: int
    s_grid_max: float
    s_tail_max: float
    j_max: int
    beta_bh: Optional[float]
    c_bh: Optional[float]
    eik_mode: str
    matrix_mode: str
    smear: Dict[str, Any]
    blocks: List[Dict[str, Any]]
    sum_rule_names: List[str]
    v_pole_rhs: np.ndarray
    eik_summary: Dict[str, float]
    M_blocks: List[np.ndarray]
    E_eft: np.ndarray
    eft_var_names: List[str]


_EIK_4G_CACHE: Dict[Tuple[float, float, int], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
_C2_MOD_CACHE: Optional[Any] = None


def _get_c2_module() -> Any:
    global _C2_MOD_CACHE
    if _C2_MOD_CACHE is None:
        _C2_MOD_CACHE = cb.load_upstream_modules()["c2"]
    return _C2_MOD_CACHE


def _get_non_aliasing_4g_hankel_grid(smear: Dict[str, Any]) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build or fetch anti-aliased (p, b) Hankel quadrature for 4-photon GR eikonal."""
    p_ir = float(smear["p_ir"])
    p_max = float(smear["p_max"])
    n_poly = int(smear["n_poly"])
    key = (round(p_ir, 12), round(p_max, 6), n_poly)
    if key in _EIK_4G_CACHE:
        return _EIK_4G_CACHE[key]

    p_c = smear["p"]
    w_c = smear["w"]
    norm_factors = [
        max(float(np.sum(np.abs(((1.0 - p_c) ** 3) * (p_c ** (k + 1))) * w_c)), 1e-12)
        for k in range(n_poly)
    ]
    sm_f = build_p_smearing_grid(p_ir=p_ir, p_max=p_max, n_log=80, n_lin=1200, n_poly=n_poly)
    p_f = sm_f["p"]
    w_f = sm_f["w"]
    Phi_f = np.vstack([((1.0 - p_f) ** 3) * (p_f ** (k + 1)) / norm_factors[k] for k in range(n_poly)])

    b_top = max(800.0, 14.0 / max(p_ir, 1e-4))
    b_edges = np.unique(
        np.concatenate(
            [
                np.linspace(0.01, 40.0, 200),
                np.linspace(40.0, 400.0, 600),
                np.geomspace(400.0, b_top, 1200),
            ]
        )
    )
    xq, wq = np.polynomial.legendre.leggauss(2)
    b_mids = 0.5 * (b_edges[:-1] + b_edges[1:])
    b_half = 0.5 * np.diff(b_edges)
    b_flat = (b_half[:, None] * xq[None, :] + b_mids[:, None]).ravel()
    wb_flat = (b_half[:, None] * wq[None, :]).ravel()
    K_flat = sp_kn(0, p_ir * b_flat)
    B1_b = (sp_j0(b_flat[:, None] * p_f[None, :]) * w_f[None, :]) @ Phi_f.T
    _EIK_4G_CACHE[key] = (b_flat, wb_flat, K_flat, B1_b)
    return _EIK_4G_CACHE[key]


def _gr_eikonal_4gamma_pole_subtraction(
    smear: Dict[str, Any],
    k2: float,
    eik_mode: str,
    r_min: float = 0.84,
    b_min: float = 2.0,
    j_eik_min: int = 20,
    s_eik_max: float = 1e6,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """Compute universal GR eikonal contribution to I_g over smearing Phi.

    Universal Shapiro phase chi(s, b) = 2*G_N*s*K_0(p_ir*b) cancels the 1/p^2
    graviton pole across impact parameters b > b_trans(s), leaving a bounded UV residual.
    """
    w = smear["w"]
    p2 = smear["p2"]
    Phi = smear["Phi"]
    G_N = k2 / (8.0 * math.pi)

    v_pole_g = (Phi * (k2 / p2)[None, :]) @ w
    if eik_mode == "none" or k2 <= 0.0:
        return v_pole_g, {"eik_frac_4g": 0.0, "max_abs_rem_4g": float(np.max(np.abs(v_pole_g)))}

    b_flat, wb_flat, K_flat, B1_b = _get_non_aliasing_4g_hankel_grid(smear)
    A_flat = G_N * K_flat

    def _antideriv(x_arr: np.ndarray) -> np.ndarray:
        x_safe = np.maximum(x_arr, 1e-30)
        si, _ = sici(x_safe)
        return si - (1.0 - np.cos(x_safe)) / x_safe

    v_eik_4g = np.zeros_like(v_pole_g)

    if eik_mode == "ir_rs_plus_uv":
        s_ir_hi = np.minimum(1.0, (b_flat / max(2.0 * G_N, 1e-30)) ** 2)
        act_ir = (s_ir_hi > 1e-15) & (A_flat > 0.0)
        if np.any(act_ir):
            c_ir = 2.0 * A_flat[act_ir]
            i_ir = 8.0 * c_ir * _antideriv(c_ir * s_ir_hi[act_ir])
            v_eik_4g += (b_flat[act_ir] * wb_flat[act_ir] * i_ir) @ B1_b[act_ir]

    # UV trust region: b >= b_min and s in [max(1, (2*(j_eik+0.5)/b)^2), min(s_eik_max, (b/(2*r_min*G_N))^2)]
    s_lo = np.maximum(1.0, (2.0 * (j_eik_min + 0.5) / np.maximum(b_flat, 1e-12)) ** 2)
    s_hi = np.minimum(s_eik_max, (b_flat / max(2.0 * r_min * G_N, 1e-30)) ** 2)
    act_uv = (b_flat >= b_min - 1e-12) & (s_hi > s_lo + 1e-12) & (A_flat > 0.0)
    if np.any(act_uv):
        c = 2.0 * A_flat[act_uv]
        i_uv = 8.0 * c * (_antideriv(c * s_hi[act_uv]) - _antideriv(c * s_lo[act_uv]))
        v_eik_4g += (b_flat[act_uv] * wb_flat[act_uv] * i_uv) @ B1_b[act_uv]

    v_rem_4g = v_pole_g - v_eik_4g
    frac = float(np.linalg.norm(v_eik_4g) / max(float(np.linalg.norm(v_pole_g)), 1e-30))
    return v_rem_4g, {
        "eik_frac_4g": frac,
        "max_abs_rem_4g": float(np.max(np.abs(v_rem_4g))),
        "pole_norm": float(np.linalg.norm(v_pole_g)),
    }


def build_coupled_photon_graviton_system(
    k2: float = 0.01,
    p_ir: float = 1e-2,
    R_gamma: int = 4,
    s_grid_max: float = 80.0,
    s_tail_max: float = 400.0,
    n_s_main: int = 14,
    n_s_tail: int = 4,
    j_max: int = 20,
    b_bins_tail: int = 6,
    beta_bh: Optional[float] = 0.84,
    c_bh: Optional[float] = 0.5,
    eik_mode: str = "uv_eikonal",
    matrix_mode: str = "3x3_plus_4h",
    s_bh_min: float = 1.0,
    r_min_eik: float = 0.84,
    b_min_eik: float = 2.0,
) -> CoupledPhotonGravitonSystem:
    """Assemble well-conditioned coupled (hh, h-gamma, gamma-gamma) non-projective SDP.

    Sum rules:
      - I_g, I_f, I_h, I_0, I_{beta^2} (4-gamma 5-vector, each R_gamma smeared rows)
      - B2_4h (4-graviton smeared pole sum rule, R_gamma rows)
      - WF2_hh_gg (exact scalar forward dispersion 2*h2 = hh<->gg off-diagonal spectral cut, 1 row)
      - hg_diff_WF2 (exact crossed h-gamma indefinite-polarization difference 4*h2, 1 row)
      - g0_4h, a3_4h (exact 4h forward contact & R^3 sum rules, 2 rows)
    """
    G_N = k2 / (8.0 * math.pi)
    c2 = _get_c2_module()
    smear = build_p_smearing_grid(p_ir=p_ir, p_max=0.985, n_poly=R_gamma)
    Phi = smear["Phi"]
    w_p = smear["w"]
    p2 = smear["p2"]
    u_grid = smear["u"]

    basis_4h = c2.build_smearing_basis(R=R_gamma - 1, p_ir=p_ir, p_max=0.85, npts_scale=1)
    Phi_4h = basis_4h.Phi
    p2_4h = basis_4h.p2
    meas_4h = basis_4h.meas
    p6_4h = p2_4h ** 3

    n_p = R_gamma
    # 6 smeared blocks + 4 scalar exact forward rules (WF2_hh_gg, hg_diff_WF2, g0_4h, a3_4h)
    idx_Ig = slice(0, n_p)
    idx_If = slice(n_p, 2 * n_p)
    idx_Ih = slice(2 * n_p, 3 * n_p)
    idx_I0 = slice(3 * n_p, 4 * n_p)
    idx_Ib2 = slice(4 * n_p, 5 * n_p)
    idx_B2_4h = slice(5 * n_p, 6 * n_p)
    row_wf2_hh_gg = 6 * n_p
    row_hg_diff = 6 * n_p + 1
    row_g0_4h = 6 * n_p + 2
    row_a3_4h = 6 * n_p + 3
    n_rules = 6 * n_p + 4

    sum_rule_names: List[str] = []
    for grp in ["Ig", "If", "Ih", "I0", "Ib2", "B2_4h"]:
        for k in range(n_p):
            sum_rule_names.append(f"{grp}_{k}")
    sum_rule_names.extend(["WF2_hh_gg", "hg_diff_WF2", "g0_4h", "a3_4h"])

    eft_var_names = ["g2", "f2", "h2", "f3", "h3", "a3_4h", "g0_4h", "h2sq"]
    n_eft = len(eft_var_names)
    E_eft = np.zeros((n_rules, n_eft), dtype=np.float64)

    phi_1 = Phi @ w_p
    phi_p2 = (Phi * p2[None, :]) @ w_p
    phi_p2_half = 0.5 * phi_p2

    E_eft[idx_Ig, 0] = phi_1
    E_eft[idx_Ig, 7] = 4.0 * phi_p2
    E_eft[idx_If, 1] = phi_1
    E_eft[idx_If, 3] = phi_p2_half
    E_eft[idx_If, 7] = 5.0 * phi_p2
    E_eft[idx_Ih, 2] = phi_1
    E_eft[idx_Ih, 4] = phi_p2_half
    E_eft[idx_Ib2, 7] = -phi_p2

    # Forward scalar sum rules:
    #   WF2_hh_gg: M(h^+ h^+ -> gamma^- gamma^-)/s^2|_{s->0} = 2*h2
    E_eft[row_wf2_hh_gg, 2] = 2.0
    #   hg_diff_WF2: [M(h^+ gamma_- -> h^+ gamma_-) - M(h^+ gamma_+ -> h^+ gamma_+)]|_{s^2, t=0} = +4*h2
    E_eft[row_hg_diff, 2] = 4.0
    E_eft[row_g0_4h, 6] = 1.0
    E_eft[row_a3_4h, 5] = 1.0
    if k2 > 0.0:
        E_eft[idx_B2_4h, 6] = basis_4h.v_g0_l1[:n_p]

    # Pole & dynamical eikonal subtraction for 4-gamma and 4-graviton sectors
    v_rem_4g, eik_summary = _gr_eikonal_4gamma_pole_subtraction(
        smear, k2=k2, eik_mode=eik_mode, r_min=r_min_eik, b_min=b_min_eik, j_eik_min=j_max
    )
    c2_eik_mode = (
        "none"
        if (eik_mode == "none" or k2 <= 0.0)
        else ("ir_rs_plus_uv" if eik_mode == "ir_rs_plus_uv" else "uv_only")
    )
    eik_4h = c2.build_dynamical_eikonal_vector(
        basis_4h, G_N=G_N, r_min=r_min_eik, b_min=b_min_eik, j_eik_min=j_max, eik_model=c2_eik_mode
    )
    v_rem_4h = basis_4h.v_pole_l1 - eik_4h["v_tot_l1"]
    eik_summary = {
        **eik_summary,
        "uv_g0_4h": float(eik_4h["uv_g0_val"]),
        "eik_frac_4h": float(eik_4h["tot_pole_frac"]),
    }

    v_pole_rhs = np.zeros(n_rules, dtype=np.float64)
    v_pole_rhs[idx_Ig] = v_rem_4g
    if k2 > 0.0:
        v_pole_rhs[idx_B2_4h] = v_rem_4h[:n_p]
        v_pole_rhs[row_g0_4h] = -float(eik_4h["v_tot_l1"][-2])
        v_pole_rhs[row_a3_4h] = -float(eik_4h["v_tot_l1"][-1])

    blocks: List[Dict[str, Any]] = []
    M_blocks: List[np.ndarray] = []

    def _add_4h_odd_j(
        m2: float,
        dm2: float,
        ell_f: float,
        wt_mult: float,
        b2_4: np.ndarray,
        in_bh: bool,
        delta_bh: float,
    ) -> None:
        if k2 <= 0.0 or ell_f < 4.5:
            return
        w_4h = (8.0 * (2.0 * ell_f + 1.0) * dm2 * wt_mult) / (k2 * (m2 ** 3))
        M_4m = np.zeros((n_rules, 1), dtype=np.float64)
        M_4m[idx_B2_4h, 0] = w_4h * b2_4
        M_4m[row_g0_4h, 0] = w_4h / (m2 * m2)
        blocks.append({"type": "hh4_minus", "ell": ell_f, "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
        M_blocks.append(M_4m)

    def _add_spectral_entry(
        m2: float,
        dm2: float,
        ell: float,
        wt_mult: float,
        ker_at_point: Dict[str, np.ndarray],
        b2_4h_0: np.ndarray,
        b2_4h_4: np.ndarray,
        in_bh: bool,
        delta_bh: float,
    ) -> None:
        m4 = m2 * m2
        wt_base = (dm2 / m2) * 16.0 * (2.0 * ell + 1.0) * wt_mult
        w_rho_4h = (8.0 * (2.0 * ell + 1.0) * dm2 * wt_mult) / (k2 * (m2 ** 3)) if k2 > 0.0 else 0.0
        g0_wt_4h = w_rho_4h / m4

        vg1 = Phi @ (ker_at_point["Ig1"] * w_p)
        vg2 = Phi @ (ker_at_point["Ig2"] * w_p)
        vf = Phi @ (ker_at_point["If"] * w_p)
        vh = Phi @ (ker_at_point["Ih"] * w_p)
        v01 = Phi @ (ker_at_point["I01"] * w_p)
        v02 = Phi @ (ker_at_point["I02"] * w_p)
        vb1 = Phi @ (ker_at_point["Ib1"] * w_p)
        vb23 = Phi @ ((ker_at_point["Ib2"] + ker_at_point["Ib3"]) * w_p)

        # Forward WF2 off-diagonal weight in M_{hh->gg}/s^2: 1/m^4
        wf2_wt = 1.0 / m4

        if ell < 0.5:
            # ell = 0: 2x2 PSD [hh;0+, gg;0+]
            M_b = np.zeros((n_rules, 3), dtype=np.float64)
            M_b[idx_Ig, 2] = wt_base * vg1
            M_b[idx_If, 2] = wt_base * vf
            M_b[idx_I0, 2] = wt_base * v01
            M_b[idx_Ib2, 2] = wt_base * vb1
            M_b[idx_B2_4h, 0] = w_rho_4h * b2_4h_0
            M_b[row_g0_4h, 0] = g0_wt_4h
            M_b[row_a3_4h, 0] = g0_wt_4h
            M_b[row_wf2_hh_gg, 1] = (wt_base / math.sqrt(2.0)) * wf2_wt
            blocks.append({"type": "coupled_even", "ell": 0.0, "m2": m2, "d": 2, "in_bh": in_bh, "delta_bh": delta_bh})
            M_blocks.append(M_b)
        elif ell < 3.5 or matrix_mode == "3x3_plus_4h":
            # 3x3 PSD [hh;0+, gg;0+, gg;2+]
            M_b = np.zeros((n_rules, 6), dtype=np.float64)
            M_b[idx_Ig, 2] = wt_base * vg1
            M_b[idx_If, 2] = wt_base * vf
            M_b[idx_I0, 2] = wt_base * v01
            M_b[idx_Ib2, 2] = wt_base * vb1
            M_b[idx_Ig, 5] = wt_base * vg2
            M_b[idx_I0, 5] = wt_base * v02
            M_b[idx_Ib2, 5] = wt_base * vb23
            M_b[idx_Ih, 4] = (wt_base * math.sqrt(2.0)) * vh
            M_b[idx_B2_4h, 0] = w_rho_4h * b2_4h_0
            M_b[row_g0_4h, 0] = g0_wt_4h
            M_b[row_a3_4h, 0] = g0_wt_4h
            M_b[row_wf2_hh_gg, 1] = (wt_base / math.sqrt(2.0)) * wf2_wt
            blocks.append({"type": "coupled_even", "ell": ell, "m2": m2, "d": 3, "in_bh": in_bh, "delta_bh": delta_bh})
            M_blocks.append(M_b)
            if ell >= 3.5 and k2 > 0.0:
                M_4 = np.zeros((n_rules, 1), dtype=np.float64)
                M_4[idx_B2_4h, 0] = w_rho_4h * b2_4h_4
                M_4[row_g0_4h, 0] = g0_wt_4h
                blocks.append({"type": "hh4_scalar", "ell": ell, "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
                M_blocks.append(M_4)
        else:
            # 4x4 PSD [hh;0+, hh;4+, gg;0+, gg;2+]
            M_b = np.zeros((n_rules, 10), dtype=np.float64)
            M_b[idx_Ig, 5] = wt_base * vg1
            M_b[idx_If, 5] = wt_base * vf
            M_b[idx_I0, 5] = wt_base * v01
            M_b[idx_Ib2, 5] = wt_base * vb1
            M_b[idx_Ig, 9] = wt_base * vg2
            M_b[idx_I0, 9] = wt_base * v02
            M_b[idx_Ib2, 9] = wt_base * vb23
            M_b[idx_Ih, 8] = (wt_base * math.sqrt(2.0)) * vh
            M_b[idx_B2_4h, 0] = w_rho_4h * b2_4h_0
            M_b[row_g0_4h, 0] = g0_wt_4h
            M_b[row_a3_4h, 0] = g0_wt_4h
            M_b[idx_B2_4h, 2] = w_rho_4h * b2_4h_4
            M_b[row_g0_4h, 2] = g0_wt_4h
            M_b[row_wf2_hh_gg, 3] = (wt_base / math.sqrt(2.0)) * wf2_wt
            blocks.append({"type": "coupled_even", "ell": ell, "m2": m2, "d": 4, "in_bh": in_bh, "delta_bh": delta_bh})
            M_blocks.append(M_b)

        # Parity-odd even spin 4-graviton hh;0-
        if k2 > 0.0:
            M_0m = np.zeros((n_rules, 1), dtype=np.float64)
            M_0m[idx_B2_4h, 0] = w_rho_4h * b2_4h_0
            M_0m[row_g0_4h, 0] = g0_wt_4h
            M_0m[row_a3_4h, 0] = -g0_wt_4h
            blocks.append({"type": "hh0_odd", "ell": ell, "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
            M_blocks.append(M_0m)

        # Parity-odd even spin gg;0-
        M_odd_p = np.zeros((n_rules, 1), dtype=np.float64)
        M_odd_p[idx_Ig, 0] = wt_base * vg1
        M_odd_p[idx_If, 0] = -wt_base * vf
        M_odd_p[idx_I0, 0] = wt_base * v01
        M_odd_p[idx_Ib2, 0] = wt_base * vb1
        blocks.append({"type": "gg_oddP", "ell": ell, "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
        M_blocks.append(M_odd_p)

        # h-gamma -> h-gamma indefinite-polarization difference: P^{hg,-} and P^{hg,+}
        # Forward s^2 coeff contribution = +- (dm2 / m^6) * 16*(2*ell+1) * P_hg
        if ell >= 0.5:
            for sgn, tag in [(+1.0, "hgamma_m"), (-1.0, "hgamma_p")]:
                M_hg = np.zeros((n_rules, 1), dtype=np.float64)
                M_hg[row_hg_diff, 0] = sgn * wt_base / m4
                blocks.append({"type": tag, "ell": ell, "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
                M_blocks.append(M_hg)

    # 1) Main discrete-spin grid [1, s_grid_max]
    edges_main = np.geomspace(1.0, s_grid_max, n_s_main + 1)
    xq, wq = np.polynomial.legendre.leggauss(2)
    mids = 0.5 * (edges_main[:-1] + edges_main[1:])
    half = 0.5 * np.diff(edges_main)
    m2_main = (half[:, None] * xq[None, :] + mids[:, None]).ravel()
    dm2_main = (half[:, None] * wq[None, :]).ravel()

    zeros_4h = np.zeros(n_p, dtype=np.float64)
    for m2_f, dm2_f in zip(m2_main, dm2_main):
        m2 = float(m2_f)
        dm2 = float(dm2_f)
        m4 = m2 * m2
        sqrt_s = math.sqrt(m2)
        rs_s = 2.0 * G_N * sqrt_s
        b_trans = max(b_min_eik, r_min_eik * rs_s, 2.0 * (j_max + 0.5) / sqrt_s) if eik_mode != "none" else float("inf")
        l_cap = j_max if not math.isfinite(b_trans) else min(j_max, int(math.floor(0.5 * b_trans * sqrt_s)))
        l_cap = max(l_cap, 4)
        ker = eval_4gamma_kernels_at_m2(l_cap, m2, u_grid)
        if k2 > 0.0:
            dmp_4h = m2 - p2_4h
            dpp_4h = m2 + p2_4h
            z_4h = 1.0 - 2.0 * p2_4h / m2
            s2_0_4h = Phi_4h @ ((p6_4h / (m4 * dmp_4h)) * meas_4h)
            s2_4_4h = Phi_4h @ ((p6_4h / (m4 * dpp_4h)) * meas_4h)
            P00_4h = jacobi_eval_table(l_cap, 0, 0, z_4h)
            P08_4h = jacobi_eval_table(max(0, l_cap - 4), 0, 8, z_4h)
            w0_4h = (m2 / dmp_4h) * meas_4h
            w4_4h = ((dmp_4h * dmp_4h) / m4) * meas_4h
            b2_0_tab = (P00_4h * w0_4h[None, :]) @ Phi_4h.T - s2_0_4h[None, :]
            b2_4_tab = (P08_4h * w4_4h[None, :]) @ Phi_4h.T + s2_4_4h[None, :]
        delta_bh = (
            math.exp(max(-700.0, -float(c_bh) * 2.0 * math.pi * G_N * m2))
            if (beta_bh is not None and c_bh is not None and k2 > 0)
            else 1.0
        )

        # Even spins
        for ell in range(0, l_cap + 1, 2):
            b_eff = 2.0 * (ell + 0.5) / sqrt_s
            in_bh = bool(
                beta_bh is not None
                and c_bh is not None
                and k2 > 0
                and m2 >= s_bh_min - 1e-12
                and b_eff <= float(beta_bh) * rs_s + 1e-12
            )
            ker_ell = {k: v[ell] for k, v in ker.items()}
            b2_0_e = b2_0_tab[ell] if k2 > 0.0 else zeros_4h
            b2_4_e = b2_4_tab[ell - 4] if (k2 > 0.0 and ell >= 4) else zeros_4h
            _add_spectral_entry(m2, dm2, float(ell), 1.0, ker_ell, b2_0_e, b2_4_e, in_bh, delta_bh)

        for ell in range(3, l_cap + 1, 2):
            b_eff = 2.0 * (ell + 0.5) / sqrt_s
            in_bh = bool(
                beta_bh is not None
                and c_bh is not None
                and k2 > 0
                and m2 >= s_bh_min - 1e-12
                and b_eff <= float(beta_bh) * rs_s + 1e-12
            )
            wt_base = (dm2 / m2) * 16.0 * (2 * ell + 1)
            vg2 = Phi @ (ker["Ig2"][ell] * w_p)
            v02 = Phi @ (ker["I02"][ell] * w_p)
            vb2m3 = Phi @ ((ker["Ib2"][ell] - ker["Ib3"][ell]) * w_p)
            M_o = np.zeros((n_rules, 1), dtype=np.float64)
            M_o[idx_Ig, 0] = wt_base * vg2
            M_o[idx_I0, 0] = wt_base * v02
            M_o[idx_Ib2, 0] = wt_base * vb2m3
            blocks.append({"type": "gg_oddJ", "ell": float(ell), "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
            M_blocks.append(M_o)
            if ell >= 5 and k2 > 0.0:
                _add_4h_odd_j(m2, dm2, float(ell), 1.0, b2_4_tab[ell - 4], in_bh, delta_bh)

    # 2) High-s continuum tail [s_grid_max, s_tail_max] in (s, b) panels up to b_trans(s)
    if n_s_tail > 0 and s_tail_max > s_grid_max:
        edges_tail = np.geomspace(s_grid_max, s_tail_max, n_s_tail + 1)
        mids_t = 0.5 * (edges_tail[:-1] + edges_tail[1:])
        half_t = 0.5 * np.diff(edges_tail)
        m2_tail = (half_t[:, None] * xq[None, :] + mids_t[:, None]).ravel()
        dm2_tail = (half_t[:, None] * wq[None, :]).ravel()
        for m2_f, dm2_f in zip(m2_tail, dm2_tail):
            m2 = float(m2_f)
            dm2 = float(dm2_f)
            m4 = m2 * m2
            sqrt_s = math.sqrt(m2)
            rs_s = 2.0 * G_N * sqrt_s
            b_top_s = max(b_min_eik, r_min_eik * rs_s, 2.0 * (j_max + 0.5) / sqrt_s)
            b_ed = np.linspace(0.0, b_top_s, b_bins_tail + 1)
            b_m = 0.5 * (b_ed[:-1] + b_ed[1:])
            db = np.diff(b_ed)
            if k2 > 0.0:
                dmp_4h = m2 - p2_4h
                dpp_4h = m2 + p2_4h
                s2_0_4h = Phi_4h @ ((p6_4h / (m4 * dmp_4h)) * meas_4h)
                s2_4_4h = Phi_4h @ ((p6_4h / (m4 * dpp_4h)) * meas_4h)
                th_4h = 2.0 * np.arcsin(np.sqrt(p2_4h) / sqrt_s)
                sq_4h = np.sqrt(np.where(th_4h > 1e-12, th_4h / np.sin(th_4h), 1.0))
                one_m_p2m2_4 = (1.0 - p2_4h / m2) ** 4
                w0_4h = (m2 / dmp_4h) * meas_4h
                w4_4h = ((dmp_4h * dmp_4h) / m4) * meas_4h
            delta_bh = (
                math.exp(max(-700.0, -float(c_bh) * 2.0 * math.pi * G_N * m2))
                if (beta_bh is not None and c_bh is not None and k2 > 0)
                else 1.0
            )
            for b_val, db_val in zip(b_m, db):
                ell_eff = max(2.0, 0.5 * float(b_val) * sqrt_s - 0.5)
                d_ell_even = 0.25 * sqrt_s * float(db_val)
                in_bh = bool(
                    beta_bh is not None
                    and c_bh is not None
                    and k2 > 0
                    and float(b_val) <= float(beta_bh) * rs_s + 1e-12
                )
                ker_b = eval_4gamma_kernels_bessel_at_sb(m2, float(b_val), u_grid)
                if k2 > 0.0:
                    j0_4h = sp_j0(0.5 * float(b_val) * sqrt_s * th_4h) * sq_4h
                    b2_0_b = Phi_4h @ (j0_4h * w0_4h) - s2_0_4h
                    b2_4_b = Phi_4h @ ((j0_4h / one_m_p2m2_4) * w4_4h) + s2_4_4h
                else:
                    b2_0_b = zeros_4h
                    b2_4_b = zeros_4h
                _add_spectral_entry(m2, dm2, ell_eff, d_ell_even, ker_b, b2_0_b, b2_4_b, in_bh, delta_bh)

                # Odd spin contribution in the bin (equal spin density 0.25 * sqrt_s * db)
                wt_base_o = (dm2 / m2) * 16.0 * (2.0 * ell_eff + 1.0) * d_ell_even
                vg2 = Phi @ (ker_b["Ig2"] * w_p)
                v02 = Phi @ (ker_b["I02"] * w_p)
                vb2m3 = Phi @ ((ker_b["Ib2"] - ker_b["Ib3"]) * w_p)
                M_o = np.zeros((n_rules, 1), dtype=np.float64)
                M_o[idx_Ig, 0] = wt_base_o * vg2
                M_o[idx_I0, 0] = wt_base_o * v02
                M_o[idx_Ib2, 0] = wt_base_o * vb2m3
                blocks.append({"type": "gg_oddJ", "ell": ell_eff, "m2": m2, "d": 1, "in_bh": in_bh, "delta_bh": delta_bh})
                M_blocks.append(M_o)
                _add_4h_odd_j(m2, dm2, ell_eff, d_ell_even, b2_4_b, in_bh, delta_bh)

    return CoupledPhotonGravitonSystem(
        k2=k2,
        p_ir=p_ir,
        R_gamma=R_gamma,
        s_grid_max=s_grid_max,
        s_tail_max=s_tail_max,
        j_max=j_max,
        beta_bh=beta_bh,
        c_bh=c_bh,
        eik_mode=eik_mode,
        matrix_mode=matrix_mode,
        smear=smear,
        blocks=blocks,
        sum_rule_names=sum_rule_names,
        v_pole_rhs=v_pole_rhs,
        eik_summary=eik_summary,
        M_blocks=M_blocks,
        E_eft=E_eft,
        eft_var_names=eft_var_names,
    )


def _solve_system_with_spec(
    sys_obj: CoupledPhotonGravitonSystem,
    c_eft: np.ndarray,
    fixed_eft: Dict[str, float],
    active_rule_mask: Optional[np.ndarray] = None,
    rho_max_grey: float = 2.0,
    constrain_h2sq_bound: bool = True,
) -> Dict[str, Any]:
    """Build and solve Clarabel SDP for given EFT constraints and objective."""
    eft_names = sys_obj.eft_var_names
    n_eft = len(eft_names)
    n_rules = len(sys_obj.sum_rule_names)
    if active_rule_mask is None:
        active_rule_mask = np.ones(n_rules, dtype=bool)
        if sys_obj.k2 <= 0.0:
            active_rule_mask[5 * sys_obj.R_gamma : 6 * sys_obj.R_gamma] = False
            active_rule_mask[-2:] = False

    decouple_hh = bool(
        constrain_h2sq_bound
        and sys_obj.k2 <= 0.0
        and ("h2sq" not in fixed_eft)
        and abs(float(fixed_eft.get("h2", 0.0))) <= 1e-15
    )
    if decouple_hh:
        active_rule_mask = active_rule_mask.copy()
        active_rule_mask[-4:] = False

    block_offsets: List[Tuple[int, int, int, np.ndarray]] = []
    n_spec = 0
    for blk in sys_obj.blocks:
        d_orig = int(blk["d"])
        nv_orig = d_orig * (d_orig + 1) // 2
        if decouple_hh and blk["type"] == "coupled_even" and d_orig in (2, 3):
            # Drop graviton row/col 0 from col_upper block so k2=0 has zero decoupled nullspace.
            sub_idx = np.array([2] if d_orig == 2 else [2, 4, 5], dtype=int)
            d_eff = d_orig - 1
            nv_eff = len(sub_idx)
        elif decouple_hh and blk["type"] in ("hgamma_m", "hgamma_p"):
            sub_idx = np.zeros(0, dtype=int)
            d_eff = 0
            nv_eff = 0
        else:
            sub_idx = np.arange(nv_orig, dtype=int)
            d_eff = d_orig
            nv_eff = nv_orig
        block_offsets.append((n_eft + n_spec, nv_eff, d_eff, sub_idx))
        n_spec += nv_eff
    n_var = n_eft + n_spec

    c = np.zeros(n_var, dtype=np.float64)
    c[:n_eft] = np.asarray(c_eft, dtype=np.float64)

    eq_rows_A = []
    eq_rows_b = []

    active_idx = np.where(active_rule_mask)[0]
    A_sum = np.zeros((len(active_idx), n_var), dtype=np.float64)
    A_sum[:, :n_eft] = -sys_obj.E_eft[active_idx, :]
    for blk_idx, (off, nv_eff, _, sub_idx) in enumerate(block_offsets):
        A_sum[:, off : off + nv_eff] = sys_obj.M_blocks[blk_idx][np.ix_(active_idx, sub_idx)]
    eq_rows_A.append(A_sum)
    eq_rows_b.append(sys_obj.v_pole_rhs[active_idx])

    for name, val in fixed_eft.items():
        if name not in eft_names:
            raise ValueError(f"Unknown EFT var {name}")
        j = eft_names.index(name)
        row = np.zeros((1, n_var), dtype=np.float64)
        row[0, j] = 1.0
        eq_rows_A.append(row)
        eq_rows_b.append(np.array([float(val)], dtype=np.float64))

    A_eq = np.vstack(eq_rows_A)
    b_eq = np.concatenate(eq_rows_b)

    in_A_rows = []
    in_b_vals = []
    soc_A_rows = []
    soc_b_vals = []
    soc_dims: List[int] = []
    psd_A_rows = []
    psd_b_vals = []
    psd_dims = []

    h2sq_idx = eft_names.index("h2sq")
    h2_idx = eft_names.index("h2")
    row_h2sq = np.zeros(n_var, dtype=np.float64)
    row_h2sq[h2sq_idx] = -1.0
    in_A_rows.append(row_h2sq)
    in_b_vals.append(0.0)

    # Pin any EFT column that has zero entries in all active sum rules and is not already constrained.
    for j, nm in enumerate(eft_names):
        if nm in fixed_eft or nm == "h2sq":
            continue
        if float(np.max(np.abs(A_sum[:, j]))) <= 1e-15:
            rz = np.zeros((1, n_var), dtype=np.float64)
            rz[0, j] = 1.0
            A_eq = np.vstack([A_eq, rz])
            b_eq = np.concatenate([b_eq, np.array([0.0], dtype=np.float64)])

    if constrain_h2sq_bound and ("h2sq" not in fixed_eft):
        if sys_obj.k2 <= 0.0:
            for idx_z in ([h2sq_idx] + ([h2_idx] if "h2" not in fixed_eft else [])):
                rz = np.zeros((1, n_var), dtype=np.float64)
                rz[0, idx_z] = 1.0
                A_eq = np.vstack([A_eq, rz])
                b_eq = np.concatenate([b_eq, np.array([0.0], dtype=np.float64)])
                c[idx_z] = 0.0
        elif "h2" in fixed_eft:
            h2_val = float(fixed_eft["h2"])
            row_lb = np.zeros(n_var, dtype=np.float64)
            row_lb[h2sq_idx] = -1.0
            in_A_rows.append(row_lb)
            in_b_vals.append(-(h2_val * h2_val) / float(sys_obj.k2))
        else:
            # Exact SOC Q_3: h2^2 <= k2 * h2sq, h2sq >= 0 <=> ||[2*h2/sqrt(k2), h2sq - 1]||_2 <= h2sq + 1
            sq_k2 = math.sqrt(sys_obj.k2)
            A_s = np.zeros((3, n_var), dtype=np.float64)
            A_s[0, h2sq_idx] = -1.0
            A_s[1, h2_idx] = -2.0 / sq_k2
            A_s[2, h2sq_idx] = -1.0
            b_s = np.array([1.0, 0.0, -1.0], dtype=np.float64)
            soc_A_rows.append(A_s)
            soc_b_vals.append(b_s)
            soc_dims.append(3)

    for blk_idx, blk in enumerate(sys_obj.blocks):
        off, nv, d, _ = block_offsets[blk_idx]
        if nv == 0:
            continue
        if blk["in_bh"] and sys_obj.beta_bh is not None and sys_obj.c_bh is not None:
            lo = max(0.0, 1.0 - float(blk["delta_bh"]))
            hi = 1.0 + float(blk["delta_bh"])
        else:
            lo = 0.0
            hi = float(rho_max_grey)

        if d == 1:
            r_lo = np.zeros(n_var, dtype=np.float64)
            r_lo[off] = -1.0
            in_A_rows.append(r_lo)
            in_b_vals.append(-lo if lo > 0.0 else 0.0)
            if math.isfinite(hi):
                r_hi = np.zeros(n_var, dtype=np.float64)
                r_hi[off] = 1.0
                in_A_rows.append(r_hi)
                in_b_vals.append(hi)
        else:
            A_lo = np.zeros((nv, n_var), dtype=np.float64)
            A_lo[:, off : off + nv] = -np.eye(nv, dtype=np.float64)
            b_lo = -lo * _pack_sym_col_upper(np.eye(d, dtype=np.float64))
            psd_A_rows.append(A_lo)
            psd_b_vals.append(b_lo)
            psd_dims.append(d)
            if math.isfinite(hi):
                A_hi = np.zeros((nv, n_var), dtype=np.float64)
                A_hi[:, off : off + nv] = np.eye(nv, dtype=np.float64)
                b_hi = hi * _pack_sym_col_upper(np.eye(d, dtype=np.float64))
                psd_A_rows.append(A_hi)
                psd_b_vals.append(b_hi)
                psd_dims.append(d)

    A_in = np.vstack(in_A_rows) if in_A_rows else None
    b_in = np.array(in_b_vals, dtype=np.float64) if in_b_vals else None
    A_soc = np.vstack(soc_A_rows) if soc_A_rows else None
    b_soc = np.concatenate(soc_b_vals) if soc_b_vals else None
    A_psd = np.vstack(psd_A_rows) if psd_A_rows else None
    b_psd = np.concatenate(psd_b_vals) if psd_b_vals else None

    col_scales = np.ones(n_var, dtype=np.float64)
    if sys_obj.k2 > 0.0:
        if constrain_h2sq_bound and ("h2" not in fixed_eft):
            col_scales[h2_idx] = max(min(math.sqrt(sys_obj.k2), 1.0), 1e-2)
        g0_idx = eft_names.index("g0_4h")
        if ("g0_4h" not in fixed_eft) and active_rule_mask[-2]:
            col_scales[g0_idx] = min(1e4, 1.0 / max(float(sys_obj.k2), 1e-4))
    for blk_idx, (off, nv, _, _) in enumerate(block_offsets):
        if nv == 0:
            continue
        col_norm = float(np.max(np.abs(A_sum[:, off : off + nv])))
        alpha_b = 1.0 / col_norm if col_norm > 1e-12 else 1.0
        col_scales[off : off + nv] = float(np.clip(alpha_b, 1e-4, 1e4))

    res = solve_clarabel_sdp_certified(
        c=c,
        A_eq=A_eq,
        b_eq=b_eq,
        A_in=A_in,
        b_in=b_in,
        A_soc=A_soc,
        b_soc=b_soc,
        soc_dims=soc_dims,
        A_psd=A_psd,
        b_psd=b_psd,
        psd_dims=psd_dims,
        col_scales=col_scales,
    )
    out = {
        "feasible": res["feasible"],
        "status": res["status"],
        "obj_val": res["obj_val"],
        "obj_val_dual": res["obj_val_dual"],
        "rel_dual_gap": res["rel_dual_gap"],
        "max_eq_res": res["max_eq_res"],
        "farkas": res["farkas"],
        "n_var": n_var,
        "n_eq": int(A_eq.shape[0]),
        "n_psd_blocks": len(psd_dims),
    }
    if res["feasible"] and res["x"] is not None:
        eft_sol = {eft_names[i]: float(res["x"][i]) for i in range(n_eft)}
        out["eft"] = eft_sol
        out["wgc_elec"] = eft_sol["g2"] + eft_sol["f2"] - 4.0 * eft_sol["h2"]
        out["wgc_mag"] = eft_sol["g2"] + eft_sol["f2"] + 4.0 * eft_sol["h2"]
        out["wgc_dyon"] = eft_sol["g2"] - eft_sol["f2"]
    return out


def check_model_feasibility(
    sys_obj: CoupledPhotonGravitonSystem,
    model: CoupledEFTModel,
    rho_max_grey: float = 2.0,
    enforce_4h_forward: bool = False,
) -> Dict[str, Any]:
    """Check whether a known CoupledEFTModel sits strictly inside the certified SDP set."""
    fixed: Dict[str, float] = {
        "g2": model.g2,
        "f2": model.f2,
        "h2": model.h2,
        "f3": model.f3,
        "h3": model.h3,
        "h2sq": (model.h2**2) / sys_obj.k2 if sys_obj.k2 > 0 else 0.0,
    }
    n_p = sys_obj.R_gamma
    active = np.ones(len(sys_obj.sum_rule_names), dtype=bool)
    if (not enforce_4h_forward) or sys_obj.k2 <= 0.0:
        active[5 * n_p : 6 * n_p] = False
        active[-2:] = False
    else:
        fixed["g0_4h"] = model.g0_4h
        fixed["a3_4h"] = model.a3_4h

    res = _solve_system_with_spec(
        sys_obj,
        c_eft=np.zeros(len(sys_obj.eft_var_names)),
        fixed_eft=fixed,
        active_rule_mask=active,
        rho_max_grey=rho_max_grey,
        constrain_h2sq_bound=False,
    )
    return {"model": model.name, "k2": sys_obj.k2, "bh": sys_obj.beta_bh is not None, "enforce_4h": enforce_4h_forward, **res}


def optimize_wgc_bound(
    sys_obj: CoupledPhotonGravitonSystem,
    objective_kind: str = "wgc_elec_min",
    fixed_eft: Optional[Dict[str, float]] = None,
    rho_max_grey: float = 2.0,
    enforce_4h_smear: bool = True,
) -> Dict[str, Any]:
    """Optimize a certified WGC or Wilson coefficient linear bound via Clarabel SDP."""
    c_eft = np.zeros(len(sys_obj.eft_var_names), dtype=np.float64)
    names = sys_obj.eft_var_names
    idx_g2, idx_f2, idx_h2 = names.index("g2"), names.index("f2"), names.index("h2")
    if objective_kind == "wgc_elec_min":
        c_eft[idx_g2], c_eft[idx_f2], c_eft[idx_h2] = 1.0, 1.0, -4.0
    elif objective_kind == "wgc_mag_min":
        c_eft[idx_g2], c_eft[idx_f2], c_eft[idx_h2] = 1.0, 1.0, 4.0
    elif objective_kind == "wgc_dyon_min":
        c_eft[idx_g2], c_eft[idx_f2] = 1.0, -1.0
    elif objective_kind == "g2_min":
        c_eft[idx_g2] = 1.0
    elif objective_kind == "h2_min":
        c_eft[idx_h2] = 1.0
    elif objective_kind == "h2_max":
        c_eft[idx_h2] = -1.0
    else:
        raise ValueError(f"Unknown objective_kind={objective_kind}")

    n_p = sys_obj.R_gamma
    fixed_d = fixed_eft or {}
    active = np.ones(len(sys_obj.sum_rule_names), dtype=bool)
    if not enforce_4h_smear or sys_obj.k2 <= 0.0:
        active[5 * n_p : 6 * n_p] = False
        active[-2:] = False

    res = _solve_system_with_spec(
        sys_obj,
        c_eft=c_eft,
        fixed_eft=fixed_d,
        active_rule_mask=active,
        rho_max_grey=rho_max_grey,
        constrain_h2sq_bound=True,
    )
    if res["feasible"] and res["obj_val"] is not None:
        val = float(res["obj_val"])
        bound_val = -val if objective_kind == "h2_max" else val
    else:
        bound_val = None
    res["objective_kind"] = objective_kind
    res["bound_val"] = bound_val
    return res


def solve_projective_2203_bound(
    p_ir: float = 1e-4,
    n_basis_g: int = 7,
    n_basis_other: int = 5,
    m2_grid_max: float = 80.0,
    ell_max: int = 36,
    fixed_beta_zero: bool = False,
) -> Dict[str, Any]:
    """Replicate 2203.08164 projective functional bound g2 >= -c1/(M^2 M_P^2)*log(M/m_IR) + c0."""
    # Use dense quadrature on [0, 1] so Bessel J0(b*p) up to b=40 has zero aliasing!
    smear_uv = build_p_smearing_grid(p_ir=1e-7, p_max=1.0, n_log=40, n_lin=240, n_poly=n_basis_g)
    p_uv, w_uv, u_uv = smear_uv["p"], smear_uv["w"], smear_uv["u"]

    smear_ir = build_p_smearing_grid(p_ir=p_ir, p_max=1.0, n_log=80, n_lin=120, n_poly=n_basis_g)
    p_ir_g, w_ir_g, p2_ir_g = smear_ir["p"], smear_ir["w"], smear_ir["p2"]

    Q_g_uv = np.array([((1.0 - p_uv) ** 3) * (p_uv ** (k + 1)) for k in range(n_basis_g)])
    Q_0_uv = np.array([((1.0 - p_uv) ** 3) * (p_uv ** (k + 1)) for k in range(n_basis_other)])
    Q_b_uv = np.array([((1.0 - p_uv) ** 3) * (p_uv ** (k + 1)) for k in range(n_basis_other)])

    Q_g_ir = np.array([((1.0 - p_ir_g) ** 3) * (p_ir_g ** (k + 1)) for k in range(n_basis_g)])
    Q_b_ir = np.array([((1.0 - p_ir_g) ** 3) * (p_ir_g ** (k + 1)) for k in range(n_basis_other)])

    lg_pole = (Q_g_ir * (1.0 / p2_ir_g)[None, :]) @ w_ir_g
    lg_g2 = Q_g_ir @ w_ir_g
    lg_b2 = 4.0 * ((Q_g_ir * p2_ir_g[None, :]) @ w_ir_g)
    lb_b2 = -((Q_b_ir * p2_ir_g[None, :]) @ w_ir_g)

    n_cg, n_c0, n_cb = n_basis_g, n_basis_other, n_basis_other
    n_var = n_cg + n_c0 + n_cb

    A_eq = np.zeros((1 if fixed_beta_zero else 2, n_var), dtype=np.float64)
    b_eq = np.zeros(1 if fixed_beta_zero else 2, dtype=np.float64)
    A_eq[0, :n_cg] = lg_g2
    b_eq[0] = 1.0
    if not fixed_beta_zero:
        A_eq[1, :n_cg] = lg_b2
        A_eq[1, n_cg + n_c0 :] = lb_b2
        b_eq[1] = 0.0

    m2_list = np.unique(np.concatenate([np.geomspace(1.0, m2_grid_max, 20), np.array([1.0, 1.3, 2.0, 4.0, 10.0])]))
    in_rows = []
    for m2 in m2_list:
        ker = eval_4gamma_kernels_at_m2(ell_max, float(m2), u_uv)
        for ell in range(0, ell_max + 1, 2):
            v_g1 = Q_g_uv @ (ker["Ig1"][ell] * w_uv)
            v_01 = Q_0_uv @ (ker["I01"][ell] * w_uv)
            v_b1 = Q_b_uv @ (ker["Ib1"][ell] * w_uv)
            in_rows.append(-np.concatenate([v_g1, v_01, v_b1]))
            if ell >= 2:
                v_g2 = Q_g_uv @ (ker["Ig2"][ell] * w_uv)
                v_02 = Q_0_uv @ (ker["I02"][ell] * w_uv)
                v_b2p = Q_b_uv @ ((ker["Ib2"][ell] + ker["Ib3"][ell]) * w_uv)
                in_rows.append(-np.concatenate([v_g2, v_02, v_b2p]))
        for ell in range(3, ell_max + 1, 2):
            v_g2 = Q_g_uv @ (ker["Ig2"][ell] * w_uv)
            v_02 = Q_0_uv @ (ker["I02"][ell] * w_uv)
            v_b2m = Q_b_uv @ ((ker["Ib2"][ell] - ker["Ib3"][ell]) * w_uv)
            in_rows.append(-np.concatenate([v_g2, v_02, v_b2m]))

    # Aliasing-free C_inf(b) >= 0 up to b=40 + asymptotic 1/b^3 positivity phi'(0) = c_{g,0} >= 0:
    b_asymp = np.linspace(0.2, 40.0, 65)
    for b_val in b_asymp:
        j0_bp = sp_j0(b_val * p_uv)
        in_rows.append(-np.concatenate([Q_g_uv @ (j0_bp * w_uv), np.zeros(n_c0 + n_cb)]))

    # Leading 1/b^3 Hankel asymptotics of (1-p)^3 p requires c_{g,0} >= 0.
    r_c1 = np.zeros(n_var, dtype=np.float64)
    r_c1[0] = -1.0
    in_rows.append(r_c1)

    A_in = np.vstack(in_rows)
    b_in = np.zeros(len(in_rows), dtype=np.float64)
    c_obj = np.zeros(n_var, dtype=np.float64)
    c_obj[:n_cg] = lg_pole

    res = solve_clarabel_sdp_certified(c=c_obj, A_eq=A_eq, b_eq=b_eq, A_in=A_in, b_in=b_in)
    if res["feasible"] and res["obj_val"] is not None:
        g2_min = -float(res["obj_val"])
        c1_eff = -g2_min / math.log(1.0 / p_ir) if p_ir < 1.0 else 0.0
    else:
        g2_min = None
        c1_eff = None
    return {
        "feasible": res["feasible"],
        "status": res["status"],
        "p_ir": p_ir,
        "fixed_beta_zero": fixed_beta_zero,
        "g2_min_M2MP2": g2_min,
        "c1_effective": c1_eff,
        "rel_dual_gap": res["rel_dual_gap"],
    }


def run_positive_controls_suite(
    s_tail_max: float = 2500.0,
    b_bins_tail: int = 8,
    n_s_tail: int = 5,
) -> Dict[str, Any]:
    """Run projective 2203.08164 and 25 coupled non-projective 3x3 & 4x4 positive controls."""
    proj_results = []
    for p_ir in [1e-3, 1e-6]:
        r_b = solve_projective_2203_bound(p_ir=p_ir, fixed_beta_zero=False)
        r_0 = solve_projective_2203_bound(p_ir=p_ir, fixed_beta_zero=True)
        assert r_b["feasible"] and r_0["feasible"]
        assert r_b["rel_dual_gap"] < 1e-8 and r_0["rel_dual_gap"] < 1e-8
        proj_results.append({"p_ir": p_ir, "beta_free": r_b, "beta_zero": r_0})

    coupled_results = []
    for k2 in [1e-4, 0.01]:
        for bh in [False, True]:
            modes = ["3x3_plus_4h", "full_4x4"] if (k2 == 0.01 and bh) else ["3x3_plus_4h"]
            for mat_mode in modes:
                sys_c = build_coupled_photon_graviton_system(
                    k2=k2,
                    p_ir=1e-2,
                    R_gamma=4,
                    s_grid_max=80.0,
                    s_tail_max=s_tail_max,
                    n_s_main=14,
                    n_s_tail=n_s_tail,
                    j_max=20,
                    b_bins_tail=b_bins_tail,
                    beta_bh=0.84 if bh else None,
                    c_bh=0.5 if bh else None,
                    eik_mode="uv_eikonal",
                    matrix_mode=mat_mode,
                )
                models = [
                    make_qed_1loop(alpha=1.0 / 137.036, mu=k2, beta_mode="2203"),
                    make_qed_1loop(alpha=1.0 / 137.036, mu=k2, beta_mode="lag_4b3"),
                    make_sqed_1loop(alpha=1.0 / 137.036, mu=k2, beta_mode="2203"),
                    make_heterotic_string(k2=k2),
                    make_typeI_string(alpha_ym=0.05, k2=k2),
                ]
                for m in models:
                    chk = check_model_feasibility(sys_c, m, enforce_4h_forward=False)
                    assert chk["feasible"], f"Positive control FAILED: {m.name} at k2={k2}, BH={bh}"
                    assert chk["rel_dual_gap"] < 1e-8, f"Dual gap exceeded 1e-8: {chk['rel_dual_gap']}"
                    coupled_results.append(
                        {
                            "model": m.name,
                            "k2": k2,
                            "bh": bh,
                            "matrix_mode": mat_mode,
                            "enforce_4h": False,
                            "feasible": bool(chk["feasible"]),
                            "status": chk["status"],
                            "rel_dual_gap": float(chk["rel_dual_gap"]),
                            "max_eq_res": float(chk["max_eq_res"]),
                            "g2": float(m.g2),
                            "f2": float(m.f2),
                            "h2": float(m.h2),
                            "c_RF2": float(m.c_RF2()),
                            "wgc_elec": float(m.wgc_electric()),
                            "wgc_mag": float(m.wgc_magnetic()),
                            "wgc_dyon": float(m.wgc_dyonic()),
                        }
                    )
                    if ("Heterotic" in m.name or "TypeI" in m.name) and math.isclose(k2, 0.01):
                        chk_4h = check_model_feasibility(sys_c, m, enforce_4h_forward=True)
                        assert chk_4h["feasible"], f"Full 4h+3x3 control FAILED: {m.name} BH={bh}, {mat_mode}"
                        assert chk_4h["rel_dual_gap"] < 1e-8, f"Full 4h dual gap >= 1e-8: {chk_4h['rel_dual_gap']}"
                        coupled_results.append(
                            {
                                "model": m.name + "_full4h",
                                "k2": k2,
                                "bh": bh,
                                "matrix_mode": mat_mode,
                                "enforce_4h": True,
                                "feasible": bool(chk_4h["feasible"]),
                                "status": chk_4h["status"],
                                "rel_dual_gap": float(chk_4h["rel_dual_gap"]),
                                "max_eq_res": float(chk_4h["max_eq_res"]),
                                "g2": float(m.g2),
                                "f2": float(m.f2),
                                "h2": float(m.h2),
                                "g0_4h": float(m.g0_4h),
                                "a3_4h": float(m.a3_4h),
                                "c_RF2": float(m.c_RF2()),
                                "wgc_elec": float(m.wgc_electric()),
                                "wgc_mag": float(m.wgc_magnetic()),
                                "wgc_dyon": float(m.wgc_dyonic()),
                            }
                        )
    max_gap = max(
        [r["rel_dual_gap"] for r in coupled_results]
        + [p["beta_free"]["rel_dual_gap"] for p in proj_results]
        + [p["beta_zero"]["rel_dual_gap"] for p in proj_results]
    )
    return {
        "projective_2203": proj_results,
        "coupled_controls": coupled_results,
        "n_coupled": len(coupled_results),
        "all_feasible": True,
        "max_rel_dual_gap": float(max_gap),
    }


def _bisect_k2_cutoff(
    bh: bool,
    k2_lo: float = 0.80,
    k2_hi: float = 1.65,
    n_bisect: int = 12,
    beta_bh: float = 0.84,
    c_bh: float = 0.5,
) -> Dict[str, Any]:
    """Bisect maximum coupled k2 = M_new^2/M_P^2 before 3x3 unitarity closes with verified Farkas."""
    lo, hi = float(k2_lo), float(k2_hi)
    last_infeas: Optional[Dict[str, Any]] = None
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        sys_m = build_coupled_photon_graviton_system(
            k2=mid,
            p_ir=1e-2,
            R_gamma=4,
            s_grid_max=80.0,
            s_tail_max=2500.0,
            n_s_main=14,
            n_s_tail=5,
            j_max=20,
            b_bins_tail=8,
            beta_bh=beta_bh if bh else None,
            c_bh=c_bh if bh else None,
            eik_mode="uv_eikonal",
            matrix_mode="3x3_plus_4h",
        )
        res = optimize_wgc_bound(sys_m, "g2_min")
        if res["feasible"]:
            lo = mid
        else:
            hi = mid
            last_infeas = {
                "k2": float(mid),
                "status": res["status"],
                "farkas": res["farkas"],
            }
    if last_infeas is None:
        sys_hi = build_coupled_photon_graviton_system(
            k2=hi,
            p_ir=1e-2,
            R_gamma=4,
            s_grid_max=80.0,
            s_tail_max=2500.0,
            n_s_main=14,
            n_s_tail=5,
            j_max=20,
            b_bins_tail=8,
            beta_bh=beta_bh if bh else None,
            c_bh=c_bh if bh else None,
            eik_mode="uv_eikonal",
            matrix_mode="3x3_plus_4h",
        )
        res_hi = optimize_wgc_bound(sys_hi, "g2_min")
        last_infeas = {"k2": float(hi), "status": res_hi["status"], "farkas": res_hi["farkas"]}
    return {
        "bh": bool(bh),
        "k2_max_feasible": float(lo),
        "k2_min_infeasible": float(hi),
        "infeasible_cert": last_infeas,
    }


def run_mission1_wgc_sweeps() -> Dict[str, Any]:
    """Run full Mission 1 WGC extremal BH shift sweeps, 2D boundary slices, convergence, and Farkas checks."""
    cb.ensure_bridgeb_dirs()
    pos_ctrl = run_positive_controls_suite()
    print(
        f"[Positive Controls] n_coupled={pos_ctrl['n_coupled']}, "
        f"all_feasible={pos_ctrl['all_feasible']}, max_gap={pos_ctrl['max_rel_dual_gap']:.2e}"
    )

    k2_grid = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
    objs = ["wgc_elec_min", "wgc_mag_min", "wgc_dyon_min", "g2_min", "h2_min", "h2_max"]
    sweep_rows: List[Dict[str, Any]] = []
    max_gap_all = pos_ctrl["max_rel_dual_gap"]
    infeas_certs: List[Dict[str, Any]] = []

    for k2 in k2_grid:
        for bh in [False, True]:
            sys_c = build_coupled_photon_graviton_system(
                k2=k2,
                p_ir=1e-2,
                R_gamma=4,
                s_grid_max=80.0,
                s_tail_max=2500.0,
                n_s_main=14,
                n_s_tail=5,
                j_max=20,
                b_bins_tail=8,
                beta_bh=0.84 if bh else None,
                c_bh=0.5 if bh else None,
                eik_mode="uv_eikonal",
                matrix_mode="3x3_plus_4h",
            )
            bounds: Dict[str, Any] = {}
            statuses: Dict[str, str] = {}
            gaps: Dict[str, float] = {}
            all_feas = True
            for obj in objs:
                res = optimize_wgc_bound(sys_c, obj)
                statuses[obj] = res["status"]
                if res["feasible"]:
                    bounds[obj] = float(res["bound_val"])
                    gaps[obj] = float(res["rel_dual_gap"])
                    max_gap_all = max(max_gap_all, float(res["rel_dual_gap"]))
                    assert res["rel_dual_gap"] < 1e-8, f"Dual gap >= 1e-8 at k2={k2}, BH={bh}, {obj}: {res['rel_dual_gap']}"
                else:
                    all_feas = False
                    bounds[obj] = None
                    gaps[obj] = 0.0
                    infeas_certs.append(
                        {"k2": float(k2), "bh": bool(bh), "obj": obj, "status": res["status"], "farkas": res["farkas"]}
                    )
            h2_abs_max = None
            if bounds.get("h2_max") is not None and bounds.get("h2_min") is not None:
                h2_abs_max = max(abs(bounds["h2_max"]), abs(bounds["h2_min"]))
            c_rf2_max = (h2_abs_max / k2) if (h2_abs_max is not None and k2 > 0.0) else None
            row = {
                "k2": float(k2),
                "bh": bool(bh),
                "feasible": bool(all_feas),
                "eik_frac_4g": float(sys_c.eik_summary["eik_frac_4g"]),
                "n_bh_blocks": int(sum(1 for b in sys_c.blocks if b["in_bh"])),
                "bounds": bounds,
                "h2_abs_max": h2_abs_max,
                "c_RF2_max": c_rf2_max,
                "statuses": statuses,
                "rel_dual_gaps": gaps,
            }
            sweep_rows.append(row)
            if all_feas:
                print(
                    f"  k2={k2:6.4f} BH={str(bh):5s} | W_elec>={bounds['wgc_elec_min']:8.4f} "
                    f"W_dyon>={bounds['wgc_dyon_min']:8.4f} g2>={bounds['g2_min']:8.4f} "
                    f"|h2|<={h2_abs_max:7.4f} max_gap={max(gaps.values()):.1e}"
                )
            else:
                fk = infeas_certs[-1]["farkas"]
                print(
                    f"  k2={k2:6.4f} BH={str(bh):5s} | INFEASIBLE ({statuses['g2_min']}) "
                    f"farkas_ok={fk.get('verified') if fk else False}"
                )

    # 2D boundary slice (h2, g2_min) at k2=0.01 and k2=0.50 (both no-BH and BH)
    boundary_2d: List[Dict[str, Any]] = []
    for k2_sl in [0.01, 0.5]:
        for bh_sl in [False, True]:
            row_sl = next(r for r in sweep_rows if abs(r["k2"] - k2_sl) < 1e-12 and r["bh"] == bh_sl)
            h2_cap = float(row_sl["h2_abs_max"])
            sys_sl = build_coupled_photon_graviton_system(
                k2=k2_sl,
                p_ir=1e-2,
                R_gamma=4,
                s_grid_max=80.0,
                s_tail_max=2500.0,
                n_s_main=14,
                n_s_tail=5,
                j_max=20,
                b_bins_tail=8,
                beta_bh=0.84 if bh_sl else None,
                c_bh=0.5 if bh_sl else None,
                eik_mode="uv_eikonal",
                matrix_mode="3x3_plus_4h",
            )
            pts = []
            for frac in np.linspace(-0.90, 0.90, 11):
                h2_val = float(frac * h2_cap)
                r_pt = optimize_wgc_bound(sys_sl, "g2_min", fixed_eft={"h2": h2_val})
                assert r_pt["feasible"] and r_pt["rel_dual_gap"] < 1e-8, (
                    f"2D boundary failed k2={k2_sl} BH={bh_sl} frac={frac}: "
                    f"status={r_pt['status']} gap={r_pt['rel_dual_gap']}"
                )
                max_gap_all = max(max_gap_all, float(r_pt["rel_dual_gap"]))
                pts.append(
                    {
                        "h2": h2_val,
                        "c_RF2": h2_val / k2_sl,
                        "g2_min": float(r_pt["bound_val"]),
                        "rel_dual_gap": float(r_pt["rel_dual_gap"]),
                    }
                )
            for end_obj in ("h2_min", "h2_max"):
                r_end = optimize_wgc_bound(sys_sl, end_obj)
                assert r_end["feasible"] and r_end["rel_dual_gap"] < 1e-8
                max_gap_all = max(max_gap_all, float(r_end["rel_dual_gap"]))
                pts.append(
                    {
                        "h2": float(r_end["eft"]["h2"]),
                        "c_RF2": float(r_end["eft"]["h2"]) / k2_sl,
                        "g2_min": float(r_end["eft"]["g2"]),
                        "rel_dual_gap": float(r_end["rel_dual_gap"]),
                        "endpoint": end_obj,
                    }
                )
            pts.sort(key=lambda d: d["h2"])
            # Also certify just outside h2_cap (1.25x clears solver dual tolerance at small k2=0.01)
            h2_out = float(1.25 * h2_cap)
            r_out = optimize_wgc_bound(sys_sl, "g2_min", fixed_eft={"h2": h2_out})
            assert (not r_out["feasible"]) and r_out["farkas"] and r_out["farkas"]["verified"], (
                f"Expected verified Farkas outside h2_cap at k2={k2_sl}, BH={bh_sl}: {r_out}"
            )
            boundary_2d.append(
                {
                    "k2": float(k2_sl),
                    "bh": bool(bh_sl),
                    "h2_abs_max": h2_cap,
                    "curve": pts,
                    "outside_test": {
                        "h2": h2_out,
                        "feasible": bool(r_out["feasible"]),
                        "status": r_out["status"],
                        "farkas_verified": bool(r_out["farkas"]["verified"]) if r_out["farkas"] else False,
                    },
                }
            )

    convergence_checks, conv_gap = _run_convergence_and_4x4_checks()
    max_gap_all = max(max_gap_all, conv_gap)

    cutoffs = {
        "no_bh": _bisect_k2_cutoff(bh=False),
        "bh": _bisect_k2_cutoff(bh=True),
    }
    print(
        f"[Mission 1 Cutoffs] k2_max(noBH)={cutoffs['no_bh']['k2_max_feasible']:.5f} "
        f"(farkas={cutoffs['no_bh']['infeasible_cert']['farkas'].get('verified')}), "
        f"k2_max(BH)={cutoffs['bh']['k2_max_feasible']:.5f} "
        f"(farkas={cutoffs['bh']['infeasible_cert']['farkas'].get('verified')}) | "
        f"overall max_rel_dual_gap={max_gap_all:.2e}"
    )

    payload = {
        "mission": "Bridge B Mission 1: Coupled (hh, hgamma, gammagamma) WGC Extremal BH Shift SDP",
        "wgc_rn_identity": "(5*q^2*M_new^4/M_P^4) * delta(Q/M)/(Q/M) = g2 + f2 -/+ 4*h2 (elec/mag); h2 = c_RF2 * k2",
        "positive_controls": pos_ctrl,
        "wgc_sweeps": sweep_rows,
        "boundary_2d_slices": boundary_2d,
        "convergence_and_4x4_checks": convergence_checks,
        "k2_cutoffs": cutoffs,
        "infeasible_certificates": infeas_certs,
        "max_rel_dual_gap": float(max_gap_all),
    }
    out_path = cb.OUT_DIR / "mission1_wgc_bounds.json"
    cb.save_json_strict(out_path, payload)
    cb.append_decision(
        phase="mission1_wgc",
        decision="Certified 3x3+4h SOC-conditioned coupled photon-graviton WGC bounds with/without BH absorption",
        why="Verify 25 coupled + 2 projective positive controls and quantify finite-k2 WGC & c_RF2 windows with rel_dual_gap < 1e-8",
        evidence=f"max_rel_dual_gap={max_gap_all:.2e}; k2_max_noBH={cutoffs['no_bh']['k2_max_feasible']:.4f}; k2_max_BH={cutoffs['bh']['k2_max_feasible']:.4f}",
        result=f"All controls Solved; saved {out_path.name}",
    )
    return payload


def _run_convergence_and_4x4_checks() -> Tuple[List[Dict[str, Any]], float]:
    """Run resolution convergence (j_max=28, R_gamma=4,5) and full 4x4 PSD comparisons at k2=0.01, 0.50."""
    convergence_checks: List[Dict[str, Any]] = []
    max_gap_all = 0.0
    for k2_cv in [0.01, 0.5]:
        for bh_cv in [False, True]:
            for label, mat_m, j_m, rg in [
                ("4x4_j20_R4", "full_4x4", 20, 4),
                ("3x3_j28_R4", "3x3_plus_4h", 28, 4),
                ("3x3_j28_R5", "3x3_plus_4h", 28, 5),
            ]:
                sys_cv = build_coupled_photon_graviton_system(
                    k2=k2_cv,
                    p_ir=1e-2,
                    R_gamma=rg,
                    s_grid_max=80.0,
                    s_tail_max=2500.0,
                    n_s_main=14,
                    n_s_tail=5,
                    j_max=j_m,
                    b_bins_tail=8,
                    beta_bh=0.84 if bh_cv else None,
                    c_bh=0.5 if bh_cv else None,
                    eik_mode="uv_eikonal",
                    matrix_mode=mat_m,
                )
                r_w = optimize_wgc_bound(sys_cv, "wgc_elec_min")
                r_g = optimize_wgc_bound(sys_cv, "g2_min")
                r_h = optimize_wgc_bound(sys_cv, "h2_max")
                for r_x in (r_w, r_g, r_h):
                    assert r_x["feasible"] and r_x["rel_dual_gap"] < 1e-8, (
                        f"Convergence check {label} k2={k2_cv} BH={bh_cv} failed: {r_x}"
                    )
                    max_gap_all = max(max_gap_all, float(r_x["rel_dual_gap"]))
                convergence_checks.append(
                    {
                        "k2": float(k2_cv),
                        "bh": bool(bh_cv),
                        "variant": label,
                        "wgc_elec_min": float(r_w["bound_val"]),
                        "g2_min": float(r_g["bound_val"]),
                        "h2_max": float(r_h["bound_val"]),
                        "max_rel_dual_gap": float(
                            max(r_w["rel_dual_gap"], r_g["rel_dual_gap"], r_h["rel_dual_gap"])
                        ),
                    }
                )
    return convergence_checks, max_gap_all


def main() -> None:
    """Execute Mission 1 positive controls, WGC sweeps, 2D boundary slices, and cutoff certification."""
    run_mission1_wgc_sweeps()


if __name__ == "__main__":
    main()
