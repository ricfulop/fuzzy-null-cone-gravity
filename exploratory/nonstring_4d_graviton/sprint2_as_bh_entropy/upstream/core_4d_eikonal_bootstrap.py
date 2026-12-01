#!/usr/bin/env python3
"""Core 4D finite-s dynamical eikonal + helicity partial-wave SDR bootstrap module.

Conventions (units M = M_EFT = 1, lambda_Pl = G_N * M^2 = G_N):
  - Low-energy MHV / non-MHV Wilson coefficients divided by 8*pi*G_N:
      g_0   = g_4 / (8*pi*G_N)         [Type II VS: 2*zeta(3) = 2.4041138063...]
      a_3^2 = (1/4) * |g_hat_3|^2      [CEMZ / R^3 coupling squared]
      a_3   = (1/2) * Re(g_hat_3)      [Parity-even R^3 coupling]
      f_0   = Re(g_hat_4) / (16*pi*G_N) [Same-helicity R^4 coupling; |2*f_0| <= g_0]
  - Exact 4D helicity partial-wave absorptive densities rho_J^{(c)}(s) = 1 - Re S_J^{(c)}(s) in [0, 2]:
      * 0+ (even J >= 0), 0- (even J >= 0), 4+ (even J >= 4), 4- (odd J >= 5).
      * Even J >= 4 parity-even coupled 2x2 PSD matrix:
            P_J^{(+)} = [[rho_J^{0+}, rho_J^{mix}], [rho_J^{mix}, rho_J^{4+}]],
            0 <= P_J^{(+)} <= 2 * I_2.
  - Exact 4D tree-level eikonal phase shift (2201.06602 Eq. 2.7a; 2410.21499 Eq. 2.19):
      delta_eik(s, b) = kappa_phase * G_N * s * K_0(m_IR * b)   [exact Einstein-Hilbert kappa_phase = 1.0],
      or regulated log: kappa_phase * G_N * s * ln(L_IR / b) * 1_{b < L_IR}, L_IR = 2 * exp(-gamma_E) / m_IR.
      rho^{eik}(s, b) = 1 - cos(2 * delta_eik(s, b)) = 2 * sin^2(delta_eik(s, b)).
      (kappa_phase = 4.0 is exposed solely for the pole-overshoot diagnostic control.)
  - Dynamic transition scale:
      R_S(s) = 2 * G_N * sqrt(s),   b_eik(s) = max(b_min, r_min * R_S(s)).
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi, j0 as sp_j0, j1 as sp_j1, jv as sp_jv, k0 as sp_k0, sici as sp_sici

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack2-4d-dynamical-eikonal-bh-2026-11-30"
)
DECISIONS_TSV = ART_DIR / "decisions.tsv"
G0_VS = 2.0 * float(mp.zeta(3))  # 2.4041138063191885


def append_decision(stage: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    """Append a structured decision-trail row to ART_DIR/decisions.tsv."""
    ART_DIR.mkdir(parents=True, exist_ok=True)
    header = "timestamp\tstage\thypothesis\tmetric\tverdict\tnext_action\n"
    if not DECISIONS_TSV.exists() or DECISIONS_TSV.stat().st_size == 0:
        DECISIONS_TSV.write_text(header)
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{stage}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


@dataclass
class SmearingBasis:
    """Composite Gauss-Legendre p-quadrature and improved sum-rule basis."""

    R: int
    p_ir: float
    p_max: float
    p: np.ndarray
    w: np.ndarray
    meas: np.ndarray
    p2: np.ndarray
    p4: np.ndarray
    p6: np.ndarray
    Phi: np.ndarray       # shape (R+1, nq)
    Phi4: np.ndarray      # shape (R+1, nq) = p^3 * Phi
    nvar_l1: int          # [B2_imp (R+1), F2 (R+1), c_fwd3, c_fwd4] -> 2*(R+1)+2
    nvar_l2: int          # [B2_imp, F2, B3_uns, B2^{(3)}, B2^{(4)}, c_fwd3, c_fwd4] -> 5*(R+1)+2
    v_pole_l1: np.ndarray
    v_g0_l1: np.ndarray
    v_a3sq_l1: np.ndarray
    v_f0_l1: np.ndarray
    v_pole_l2: np.ndarray
    v_g0_l2: np.ndarray
    v_g2_l2: np.ndarray
    v_a3_l2: np.ndarray
    v_a3sq_l2: np.ndarray
    v_f0_l2: np.ndarray
    higher_t_eqs_l2: Dict[int, np.ndarray]  # k_zero_max -> (n_eq, nvar_l2)


def build_smearing_basis(
    R: int = 8,
    p_ir: float = 0.01,
    p_max: float = 0.85,
    npts_scale: int = 1,
) -> SmearingBasis:
    """Construct composite Gauss-Legendre smearing basis on [0, p_max]."""
    assert 0.1 < p_max < 1.0, f"Invalid p_max={p_max}"
    edges = [0.0, min(0.05, 0.2 * p_max), 0.25 * p_max, 0.5 * p_max, 0.75 * p_max, p_max]
    base_npts = [24, 32, 32, 32, 32]
    npts = [n * npts_scale for n in base_npts]
    p_segs, w_segs = [], []
    for a, b, ne in zip(edges[:-1], edges[1:], npts):
        xq, wq = leggauss(ne)
        p_segs.append(0.5 * (b - a) * xq + 0.5 * (b + a))
        w_segs.append(0.5 * (b - a) * wq)
    p = np.concatenate(p_segs)
    w = np.concatenate(w_segs)
    meas = p * w
    p2 = p * p
    p4 = p2 * p2
    p6 = p4 * p2
    u = 2.0 * p / p_max - 1.0
    pm4 = (p_max - p) ** 4
    Phi = np.vstack([pm4 * eval_jacobi(r, 0, 0, u) for r in range(R + 1)])
    Phi4 = (p ** 3)[None, :] * Phi

    nvar_l1 = 2 * (R + 1) + 2
    vp_l1 = np.zeros(nvar_l1)
    vg0_l1 = np.zeros(nvar_l1)
    va3sq_l1 = np.zeros(nvar_l1)
    vf0_l1 = np.zeros(nvar_l1)

    vp_l1[: R + 1] = Phi @ (meas / (p2 + p_ir * p_ir))
    vg0_l1[: R + 1] = Phi @ (meas * p4)
    vg0_l1[-2] = 1.0
    va3sq_l1[R + 1 : 2 * (R + 1)] = Phi @ (meas * p4)
    vf0_l1[-1] = 2.0

    # Level 2: 5*(R+1) + 2 (Curve 1=B2_imp, 2=F2, 3=B3_uns, 4=B2^{(3)}, 5=B2^{(4)}, + fwd3, fwd4)
    nvar_l2 = 5 * (R + 1) + 2
    vp_l2 = np.zeros(nvar_l2)
    vg0_l2 = np.zeros(nvar_l2)
    vg2_l2 = np.zeros(nvar_l2)
    va3_l2 = np.zeros(nvar_l2)
    va3sq_l2 = np.zeros(nvar_l2)
    vf0_l2 = np.zeros(nvar_l2)

    vp_l2[: R + 1] = vp_l1[: R + 1]
    vg0_l2[: R + 1] = Phi @ (meas * p4)
    vg0_l2[2 * (R + 1) : 3 * (R + 1)] = Phi @ meas
    vg0_l2[-2] = 1.0
    vg2_l2[2 * (R + 1) : 3 * (R + 1)] = Phi @ (meas * 2.0 * p4)
    va3_l2[3 * (R + 1) : 4 * (R + 1)] = Phi4 @ meas
    va3_l2[4 * (R + 1) : 5 * (R + 1)] = Phi @ (meas * 10.0 * p2)
    va3sq_l2[R + 1 : 2 * (R + 1)] = Phi @ (meas * p4)
    va3sq_l2[2 * (R + 1) : 3 * (R + 1)] = Phi @ (meas * p2)
    vf0_l2[4 * (R + 1) : 5 * (R + 1)] = Phi @ (meas * 12.0 * p4)
    vf0_l2[-1] = 2.0

    higher_t_eqs_l2: Dict[int, np.ndarray] = {}
    for kz in (1, 2, 3, 4):
        eqs = [vg2_l2.copy()]
        for k in range(2, kz + 1):
            rw3 = np.zeros(nvar_l2)
            rw3[2 * (R + 1) : 3 * (R + 1)] = Phi @ (meas * (p2 ** (2 * k)))
            eqs.append(rw3)
        for k in range(1, kz + 1):
            rw4 = np.zeros(nvar_l2)
            rw4[3 * (R + 1) : 4 * (R + 1)] = Phi4 @ (meas * (p2 ** (2 * k)))
            eqs.append(rw4)
        m_hi = {1: 3, 2: 4, 3: 6, 4: 8}[kz]
        for m_pow in range(3, m_hi + 1):
            rw5 = np.zeros(nvar_l2)
            rw5[4 * (R + 1) : 5 * (R + 1)] = Phi @ (meas * (p2 ** m_pow))
            eqs.append(rw5)
        higher_t_eqs_l2[kz] = np.vstack(eqs)

    return SmearingBasis(
        R=R,
        p_ir=p_ir,
        p_max=p_max,
        p=p,
        w=w,
        meas=meas,
        p2=p2,
        p4=p4,
        p6=p6,
        Phi=Phi,
        Phi4=Phi4,
        nvar_l1=nvar_l1,
        nvar_l2=nvar_l2,
        v_pole_l1=vp_l1,
        v_g0_l1=vg0_l1,
        v_a3sq_l1=va3sq_l1,
        v_f0_l1=vf0_l1,
        v_pole_l2=vp_l2,
        v_g0_l2=vg0_l2,
        v_g2_l2=vg2_l2,
        v_a3_l2=va3_l2,
        v_a3sq_l2=va3sq_l2,
        v_f0_l2=vf0_l2,
        higher_t_eqs_l2=higher_t_eqs_l2,
    )


def schwarzschild_radius_4d(s: float, G_N: float) -> float:
    """4D Schwarzschild radius R_S(s) = 2 * G_N * sqrt(s)."""
    return 2.0 * G_N * math.sqrt(s)


def b_eik_transition(
    s: float,
    G_N: float,
    r_min: float = 3.0,
    b_min: float = 2.0,
    j_eik_min: int = 20,
    s_eik_min: float = 1.0,
) -> float:
    """Dynamic eikonal inner transition scale b_trans(s) = max(b_min, r_min*R_S(s), 2*(J_min+0.5)/sqrt(s))."""
    if s < s_eik_min - 1e-12:
        return 1400.0
    b_spin = (2.0 * (j_eik_min + 0.5) / math.sqrt(s)) if j_eik_min >= 0 else 0.0
    b_grav = r_min * schwarzschild_radius_4d(s, G_N) if r_min > 0.0 else 0.0
    return max(b_min, b_grav, b_spin)


def _ir_cut_length(m_ir: float) -> float:
    """Regulated log cutoff L_IR = 2 * exp(-gamma_E) / m_IR matching K_0(m_IR * b) at small b."""
    return 2.0 * math.exp(-0.5772156649015329) / m_ir


def _eikonal_k_profile(b: np.ndarray, m_ir: float, phase_mode: str) -> np.ndarray:
    """Spatial profile K(b) entering delta_eik(s, b) = kappa_phase * G_N * s * K(b)."""
    if phase_mode == "k0":
        return sp_k0(m_ir * b)
    if phase_mode == "log_reg":
        L_ir = _ir_cut_length(m_ir)
        return np.where(b < L_ir, np.log(np.maximum(L_ir / np.maximum(b, 1e-12), 1.0)), 0.0)
    raise ValueError(f"Unknown phase_mode={phase_mode}")


def _sici_antideriv(u: np.ndarray) -> np.ndarray:
    """Exact antiderivative F(u) = Si(2*u) - sin^2(u)/u of sin^2(u)/u^2."""
    u_arr = np.asarray(u, dtype=np.float64)
    out = np.empty_like(u_arr)
    inf_m = np.isinf(u_arr)
    small = u_arr < 1e-7
    mid = (~inf_m) & (~small)
    out[inf_m] = 0.5 * math.pi
    out[small] = u_arr[small] - (u_arr[small] ** 3) / 9.0
    if np.any(mid):
        ub = u_arr[mid]
        si, _ = sp_sici(2.0 * ub)
        out[mid] = si - (np.sin(ub) ** 2) / ub
    return out


def _discrete_even_b_edge(j_even_max: int, m: float) -> float:
    """Exact b-boundary matching sum_{J=0,2..j_even_max} (2J+1) = (s/8) * b_edge^2."""
    if j_even_max < 0:
        return 0.0
    sum_w = sum(2 * J + 1 for J in range(0, j_even_max + 1, 2))
    return 2.0 * math.sqrt(2.0 * sum_w) / m


def _discrete_odd_b_edge(j_odd_max: int, m: float) -> float:
    """Exact b-boundary matching sum_{J=5,7..j_odd_max} (2J+1) + 8 = (s/8) * b_edge^2."""
    if j_odd_max < 5:
        return math.sqrt(64.0) / m  # 8/m
    sum_w = 8 + sum(2 * J + 1 for J in range(5, j_odd_max + 1, 2))
    return 2.0 * math.sqrt(2.0 * sum_w) / m


def _panel_b_j0_integral(bl: float, br: float, p: np.ndarray) -> np.ndarray:
    """Exact integral int_{bl}^{br} b * J0(b*p) db = (br*J1(br*p) - bl*J1(bl*p)) / p."""
    out = np.empty_like(p)
    small = p < 1e-8
    out[small] = 0.5 * (br * br - bl * bl) * (1.0 - 0.125 * (p[small] ** 2) * (br * br + bl * bl))
    if np.any(~small):
        pb = p[~small]
        out[~small] = (br * sp_j1(br * pb) - bl * sp_j1(bl * pb)) / pb
    return out


def _build_b_panels(b_lo: float, b_hi: float, max_step: float = 0.5) -> Tuple[np.ndarray, np.ndarray]:
    """Generate adaptive Gauss-Legendre-ready panels between b_lo and b_hi avoiding Bessel aliasing."""
    if b_hi <= b_lo + 1e-12:
        return np.array([]), np.array([])
    edges = [b_lo]
    cur = b_lo
    while cur < b_hi - 1e-12:
        step = min(max_step, max(0.25, 0.15 * max(cur, 1.0)))
        nxt = min(b_hi, cur + step)
        if b_hi - nxt < 0.25 * step:
            nxt = b_hi
        edges.append(nxt)
        cur = nxt
    ea = np.array(edges[:-1], dtype=np.float64)
    eb = np.array(edges[1:], dtype=np.float64)
    return ea, eb


def _compute_discrete_eik_contrib(
    basis: SmearingBasis,
    s_edges: np.ndarray,
    s_pts: int,
    G_N: float,
    r_min: float,
    b_min: float,
    phase_mode: str,
    kappa_phase: float,
    j_disc_eik_cap: int,
    include_l2: bool = True,
) -> Tuple[np.ndarray, np.ndarray, Dict[float, float], Dict[float, float]]:
    """Compute exact discrete partial-wave eikonal contributions up to j_disc_eik_cap for s >= 1.

    Returns (vec_l1, vec_l2, b_edge_even_by_s, b_edge_odd_by_s) over the panel grid.
    Wait: since s_pts panels cover s in [s_edges[0], s_edges[-1]], we instead return exact
    eikonal contribution over discrete spins J > J_eik_start(s) up to j_disc_eik_cap, AND the exact
    transition impact parameter b_eik_disc_end(s) above which continuum takes over!
    """
    # Actually let's evaluate s-quadrature directly inside build_dynamical_eikonal_vector
    raise NotImplementedError


def _make_s_panels(s_lo: float, s_hi: float, n_panels: int, n_gl: int = 3) -> Tuple[np.ndarray, np.ndarray]:
    """Log-spaced composite Gauss-Legendre nodes/weights on [s_lo, s_hi]."""
    edges = np.geomspace(s_lo, s_hi, n_panels + 1)
    xq, wq = leggauss(n_gl)
    s_nodes, s_weights = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s_nodes.append(0.5 * (b - a) * xq + 0.5 * (b + a))
        s_weights.append(0.5 * (b - a) * wq)
    return np.concatenate(s_nodes), np.concatenate(s_weights)


def build_dynamical_eikonal_vector(
    basis: SmearingBasis,
    G_N: float,
    r_min: float = 3.0,
    b_min: float = 2.0,
    j_eik_min: int = 20,
    s_eik_min: float = 1.0,
    phase_mode: str = "k0",
    eik_model: str = "ir_full_plus_uv",
    kappa_phase: float = 1.0,
    quad_mult: int = 1,
) -> Dict[str, Any]:
    """Compute exact finite-s dynamical eikonal dispersive vector for Level 1 and Level 2.

    Trust region in the UV (s >= s_eik_min):
      b > b_trans(s) = max(b_min, r_min * 2 * G_N * sqrt(s), 2*(j_eik_min + 0.5)/sqrt(s))
      <=> b > b_min AND s_lo(b) < s < s_hi(b) where:
          s_lo(b) = max(s_eik_min, (2*(j_eik_min + 0.5)/b)^2)
          s_hi(b) = (b / (2 * r_min * G_N))^2   (+inf if r_min <= 0).

    IR models (0 < s < 1):
      - 'ir_full_plus_uv': full IR graviton cut 0 < s < 1 over all b > 0.
      - 'ir_rs_plus_uv':   IR cut 0 < s < 1 restricted outside b >= R_S(s) = 2 * G_N * sqrt(s).
      - 'uv_only':         strict massive UV gap (zero IR eikonal contribution).
      - 'none':            no fixed eikonal anywhere.
    """
    R = basis.R
    p, meas, p2, p6, Phi = basis.p, basis.meas, basis.p2, basis.p6, basis.Phi

    v_ir_l1 = np.zeros(basis.nvar_l1, dtype=np.float64)
    v_ir_l2 = np.zeros(basis.nvar_l2, dtype=np.float64)
    v_uv_l1 = np.zeros(basis.nvar_l1, dtype=np.float64)
    v_uv_l2 = np.zeros(basis.nvar_l2, dtype=np.float64)

    if eik_model == "none" or G_N <= 0.0 or not math.isfinite(r_min):
        return {
            "v_ir_l1": v_ir_l1,
            "v_ir_l2": v_ir_l2,
            "v_uv_l1": v_uv_l1,
            "v_uv_l2": v_uv_l2,
            "v_tot_l1": v_ir_l1 + v_uv_l1,
            "v_tot_l2": v_ir_l2 + v_uv_l2,
            "uv_pole_frac": 0.0,
            "tot_pole_frac": 0.0,
            "uv_g0_val": 0.0,
            "uv_f2_l2_norm": 0.0,
        }

    # Impact-parameter quadrature grid
    if phase_mode == "log_reg":
        b_top = _ir_cut_length(basis.p_ir)
    else:
        b_top = max(1800.0, 18.0 / basis.p_ir)

    b_lo_grid = min(1e-4, b_min) if eik_model in ("ir_full_plus_uv", "ir_rs_plus_uv") else max(b_min, 1e-4)
    b_parts = []
    if b_lo_grid < 1.0:
        b_parts.append(np.geomspace(max(b_lo_grid, 1e-5), min(b_top, 1.0), 40 * quad_mult + 1))
    b_lin_lo = max(b_lo_grid, 1.0)
    if b_lin_lo < min(b_top, 40.0):
        b_parts.append(np.linspace(b_lin_lo, min(b_top, 40.0), 90 * quad_mult + 1))
    if b_top > 40.0:
        b_parts.append(np.geomspace(max(b_lin_lo, 40.0), min(b_top, 300.0), 55 * quad_mult + 1))
    if b_top > 300.0:
        b_parts.append(np.geomspace(max(b_lin_lo, 300.0), b_top, 50 * quad_mult + 1))
    b_edges = np.unique(np.concatenate(b_parts))
    if b_edges[0] > b_lo_grid + 1e-12:
        b_edges = np.insert(b_edges, 0, b_lo_grid)
    if b_edges[-1] < b_top - 1e-12:
        b_edges = np.append(b_edges, b_top)

    b_mids = 0.5 * (b_edges[:-1] + b_edges[1:])
    db_arr = np.diff(b_edges)
    xq2, wq2 = leggauss(2)
    b_flat = ((0.5 * db_arr)[:, None] * xq2[None, :] + b_mids[:, None]).ravel()
    wb_flat = ((0.5 * db_arr)[:, None] * wq2[None, :]).ravel()
    K_flat = _eikonal_k_profile(b_flat, basis.p_ir, phase_mode)
    A_flat = kappa_phase * G_N * K_flat
    J0_bp = sp_j0(b_flat[:, None] * p[None, :])
    B1_b = (J0_bp * meas[None, :]) @ Phi.T

    # 1. IR domain (0 < s < 1)
    if eik_model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
        if eik_model == "ir_full_plus_uv":
            s_ir_hi = np.ones_like(b_flat)
        else:
            s_ir_hi = np.minimum(1.0, (b_flat / (2.0 * G_N)) ** 2)
        act_ir = (s_ir_hi > 1e-15) & (A_flat > 0.0)
        if np.any(act_ir):
            int_ir = (2.0 / math.pi) * kappa_phase * K_flat[act_ir] * _sici_antideriv(A_flat[act_ir] * s_ir_hi[act_ir])
            vec_ir = (b_flat[act_ir] * wb_flat[act_ir] * int_ir) @ B1_b[act_ir]
            v_ir_l1[: R + 1] = vec_ir
            v_ir_l2[: R + 1] = vec_ir

    # 2. UV domain (s >= s_eik_min, b > b_trans(s))
    if eik_model in ("ir_full_plus_uv", "ir_rs_plus_uv", "uv_only"):
        if r_min <= 0.0:
            s_hi_uv = np.full_like(b_flat, np.inf)
        else:
            s_hi_uv = (b_flat / (2.0 * r_min * G_N)) ** 2
        if j_eik_min >= 0:
            s_lo_uv = np.maximum(s_eik_min, (2.0 * (j_eik_min + 0.5) / np.maximum(b_flat, 1e-12)) ** 2)
        else:
            s_lo_uv = np.full_like(b_flat, s_eik_min)

        act = (b_flat >= b_min - 1e-12) & (s_hi_uv > s_lo_uv + 1e-12) & (A_flat > 0.0)
        if np.any(act):
            u_lo = A_flat[act] * s_lo_uv[act]
            u_hi = A_flat[act] * s_hi_uv[act]
            int_pole = (2.0 / math.pi) * kappa_phase * K_flat[act] * (_sici_antideriv(u_hi) - _sici_antideriv(u_lo))
            vec_lead = (b_flat[act] * wb_flat[act] * int_pole) @ B1_b[act]
            v_uv_l1[: R + 1] += vec_lead
            v_uv_l2[: R + 1] += vec_lead

            # Subleading finite-s O(p^2/s) corrections: (B2 - J0), F2, B3, fwd3 (with 0.5 weight per spin-parity group)
            # Restrict Wigner-d Bessel asymptotic P08 ~ J0/(1-p^2/s)^4 to s >= 16.0 where (1-p^2/s)^4 >= 0.83
            # (avoiding spurious threshold singularity at s ~ 1, p -> 0.85).
            s_a_sub = np.maximum(s_lo_uv[act], 16.0)
            s_b_fin = np.minimum(s_hi_uv[act], 1e10)
            A_sub = A_flat[act]
            b_sub_a = b_flat[act]
            wb_sub_a = wb_flat[act]
            s_osc = np.clip(25.0 / np.maximum(A_sub, 1e-30), s_a_sub, np.maximum(s_a_sub, s_b_fin))
            pref_sub = 0.5 * (2.0 / (math.pi * G_N))  # 0.5 for ch_0 (0+ + 0-) and 0.5 for ch_4 (4+ + 4-)

            for ch_idx in (0, 1):
                has_tail = (s_b_fin > s_a_sub + 1e-12) & (s_b_fin > s_osc + 1e-12)
                if np.any(has_tail):
                    s_tail_hi = min(1e10, max(1000.0, float(np.max(s_b_fin[has_tail]))))
                    s_tail_nodes, s_tail_w = _make_s_panels(1.0, s_tail_hi, 24 * quad_mult, n_gl=2)
                    for m2, dm2 in zip(s_tail_nodes, s_tail_w):
                        m2_act = has_tail & (m2 >= s_osc) & (m2 <= s_b_fin)
                        if not np.any(m2_act):
                            continue
                        m = math.sqrt(m2)
                        m2sq = m2 * m2
                        kf = 1.0 / m2sq
                        dmp = m2 - p2
                        dpp = m2 + p2
                        s2_0 = Phi @ ((p6 / (m2sq * dmp)) * meas)
                        s2_4 = Phi @ ((p6 / (m2sq * dpp)) * meas)
                        th = 2.0 * np.arcsin(p / m)
                        sq = np.sqrt(np.where(th > 1e-12, th / np.sin(th), 1.0))
                        bs_m = b_sub_a[m2_act]
                        ws_m = 0.5 * bs_m * wb_sub_a[m2_act] * dm2 * pref_sub / m2sq
                        J0_m = sp_j0((0.5 * bs_m * m)[:, None] * th[None, :]) * sq[None, :]
                        J0_bp_m = J0_bp[act][m2_act]
                        if ch_idx == 0:
                            dB2 = ((J0_m * (m2 / dmp * meas)[None, :] - J0_bp_m * meas[None, :]) @ Phi.T) - s2_0[None, :]
                            F2_m = (J0_m * ((-1.0 / m2) * meas)[None, :]) @ Phi.T
                            B3_m = (J0_m * (kf * meas)[None, :]) @ Phi.T
                        else:
                            P08_m = J0_m / ((1.0 - p2 / m2) ** 4)[None, :]
                            dB2 = ((P08_m * (((dmp * dmp) / m2sq) * meas)[None, :] - J0_bp_m * meas[None, :]) @ Phi.T) + s2_4[None, :]
                            F2_m = (P08_m * ((1.0 / m2) * meas)[None, :]) @ Phi.T
                            B3_m = (P08_m * ((1.0 / (m2 * dmp)) * meas)[None, :]) @ Phi.T
                        v_uv_l1[: R + 1] += ws_m @ dB2
                        v_uv_l1[R + 1 : 2 * (R + 1)] += ws_m @ F2_m
                        v_uv_l1[-2] += np.sum(ws_m) * kf
                        v_uv_l2[: R + 1] += ws_m @ dB2
                        v_uv_l2[R + 1 : 2 * (R + 1)] += ws_m @ F2_m
                        v_uv_l2[2 * (R + 1) : 3 * (R + 1)] += ws_m @ B3_m
                        v_uv_l2[-2] += np.sum(ws_m) * kf

                has_low = (s_b_fin > s_a_sub + 1e-12) & (s_osc > s_a_sub + 1e-12)
                if np.any(has_low):
                    n_low_pan = 20 * quad_mult
                    xq_l, wq_l = leggauss(2)
                    for j_act in np.where(has_low)[0]:
                        sa_j, so_j = float(s_a_sub[j_act]), float(s_osc[j_act])
                        Aj = float(A_sub[j_act])
                        w_bw = float(b_sub_a[j_act] * wb_sub_a[j_act]) * pref_sub
                        s_ed_j = np.geomspace(sa_j, so_j, n_low_pan + 1)
                        sn_j = (0.5 * (s_ed_j[1:] - s_ed_j[:-1])[:, None] * xq_l[None, :] + 0.5 * (s_ed_j[1:] + s_ed_j[:-1])[:, None]).ravel()
                        sw_j = (0.5 * (s_ed_j[1:] - s_ed_j[:-1])[:, None] * wq_l[None, :]).ravel()
                        sin2_j = np.sin(Aj * sn_j) ** 2
                        m_j = np.sqrt(sn_j)
                        m2sq_j = sn_j * sn_j
                        kf_j = 1.0 / m2sq_j
                        th_j = 2.0 * np.arcsin(p[None, :] / m_j[:, None])
                        sq_j = np.sqrt(np.where(th_j > 1e-12, th_j / np.sin(th_j), 1.0))
                        J0_j = sp_j0((0.5 * b_sub_a[j_act] * m_j)[:, None] * th_j) * sq_j
                        J0_bp_j = J0_bp[act][j_act][None, :]
                        dmp_j = sn_j[:, None] - p2[None, :]
                        dpp_j = sn_j[:, None] + p2[None, :]
                        wt_j = w_bw * sw_j * sin2_j / m2sq_j
                        if ch_idx == 0:
                            s2_0_j = ((p6[None, :] / (m2sq_j[:, None] * dmp_j)) * meas[None, :]) @ Phi.T
                            dB2_j = ((J0_j * (sn_j[:, None] / dmp_j) - J0_bp_j) * meas[None, :]) @ Phi.T - s2_0_j
                            F2_j = (J0_j * ((-1.0 / sn_j)[:, None] * meas[None, :])) @ Phi.T
                            B3_j = (J0_j * (kf_j[:, None] * meas[None, :])) @ Phi.T
                        else:
                            s2_4_j = ((p6[None, :] / (m2sq_j[:, None] * dpp_j)) * meas[None, :]) @ Phi.T
                            P08_j = J0_j / ((1.0 - p2[None, :] / sn_j[:, None]) ** 4)
                            dB2_j = ((P08_j * ((dmp_j ** 2) / m2sq_j[:, None]) - J0_bp_j) * meas[None, :]) @ Phi.T + s2_4_j
                            F2_j = (P08_j * ((1.0 / sn_j)[:, None] * meas[None, :])) @ Phi.T
                            B3_j = (P08_j * ((1.0 / (sn_j[:, None] * dmp_j)) * meas[None, :])) @ Phi.T
                        v_uv_l1[: R + 1] += wt_j @ dB2_j
                        v_uv_l1[R + 1 : 2 * (R + 1)] += wt_j @ F2_j
                        v_uv_l1[-2] += float(np.sum(wt_j * kf_j))
                        v_uv_l2[: R + 1] += wt_j @ dB2_j
                        v_uv_l2[R + 1 : 2 * (R + 1)] += wt_j @ F2_j
                        v_uv_l2[2 * (R + 1) : 3 * (R + 1)] += wt_j @ B3_j
                        v_uv_l2[-2] += float(np.sum(wt_j * kf_j))

    v_tot_l1 = v_ir_l1 + v_uv_l1
    v_tot_l2 = v_ir_l2 + v_uv_l2
    vp_norm = float(np.linalg.norm(basis.v_pole_l1[: R + 1]))
    uv_norm = float(np.linalg.norm(v_uv_l1[: R + 1]))
    tot_norm = float(np.linalg.norm(v_tot_l1[: R + 1]))
    f2_norm = float(np.linalg.norm(v_uv_l1[R + 1 : 2 * (R + 1)]))

    return {
        "v_ir_l1": v_ir_l1,
        "v_ir_l2": v_ir_l2,
        "v_uv_l1": v_uv_l1,
        "v_uv_l2": v_uv_l2,
        "v_tot_l1": v_tot_l1,
        "v_tot_l2": v_tot_l2,
        "uv_pole_frac": uv_norm / max(vp_norm, 1e-30),
        "tot_pole_frac": tot_norm / max(vp_norm, 1e-30),
        "uv_g0_val": float(v_uv_l1[-2]),
        "uv_f2_l2_norm": f2_norm,
    }


@dataclass
class ResidualUVSystem:
    """Tiled finite-G_N residual UV system for both Level 1 (LP) and Level 2 (2x2 PSD SDP)."""

    basis: SmearingBasis
    G_N: float
    r_min: float
    b_min: float
    min_j0_m2: float
    m_gap2: float
    s_grid_max: float
    j_disc_cap: int
    M_l1: np.ndarray              # shape (n_bins, nvar_l1)
    M_l2: np.ndarray              # shape (n_bins, nvar_l2)
    W_rho: np.ndarray             # weight multiplying rho in [0, 2] (so upper bound on x_i = W_i * rho_i is 2 * W_i)
    meta: List[Tuple[str, float, float]]  # (ch, s, J_or_b)
    s_arr: np.ndarray
    b_arr: np.ndarray
    b_over_rs: np.ndarray
    is_j0: np.ndarray
    is_coupled: np.ndarray        # True for 0+ and 4+ bins in coupled pairs
    coupled_pairs: List[Tuple[int, int, np.ndarray]]  # (idx_0p, idx_4p, m04_l2_vec)
    scalar_indices: np.ndarray    # indices of bins NOT in coupled_pairs (for L2 SDP: 0- everywhere, J=0,2 0+, 4- everywhere)
    ds_arr: np.ndarray            # energy panel width dm^2 of each bin
    db_or_dJ_weight: np.ndarray   # spin/b cell weight for L1/L2 core objectives


def _make_b_cont_edges(
    b_lo: float,
    b_hi: float,
    b_bins_per_s: int,
    is_tail: bool,
) -> np.ndarray:
    """Anti-aliased continuum impact-parameter edges (uniform <= 1.2..1.8 M^{-1} up to b=36, log above)."""
    if b_hi <= b_lo + 1e-10:
        return np.array([], dtype=np.float64)
    b_split = 36.0
    parts = [np.array([b_lo], dtype=np.float64)]
    if b_lo < b_split - 1e-10:
        hi_low = min(b_hi, b_split)
        step_target = 1.8 if is_tail else 1.2
        min_pts = (
            max(4, min(b_bins_per_s, 12))
            if (hi_low - b_lo > 4.0)
            else max(4, int(math.ceil((hi_low - b_lo) / 0.6)))
        )
        n_lo = max(min_pts, int(math.ceil((hi_low - b_lo) / step_target)))
        parts.append(np.linspace(b_lo, hi_low, n_lo + 1))
    if b_hi > max(b_lo, b_split) + 1e-10:
        lo_hi = max(b_lo, b_split)
        n_hi = min(35, max(8, int(math.ceil(math.log(b_hi / lo_hi) * 10.0))))
        parts.append(np.geomspace(lo_hi, b_hi, n_hi + 1))
    raw = np.unique(np.concatenate(parts))
    kept = [float(raw[0])]
    for x in raw[1:]:
        if float(x) - kept[-1] > 1e-9:
            kept.append(float(x))
    return np.array(kept, dtype=np.float64)


def build_residual_uv_system(
    basis: SmearingBasis,
    G_N: float,
    r_min: float = 3.0,
    b_min: float = 2.0,
    j_eik_min: int = 20,
    s_eik_min: float = 1.0,
    min_j0_m2: float = 0.0,
    m_gap2: float = 1.0,
    s_grid_max: float = 400.0,
    s_tail_max: float = 1e7,
    n_s_main: int = 80,
    n_s_tail: int = 20,
    j_disc_cap: int = 80,
    b_bins_per_s: int = 20,
    full_uv_free: bool = False,
    unrestricted_b: bool = False,
) -> ResidualUVSystem:
    """Tile the entire residual UV region (s >= m_gap2, b <= b_eik(s)) with zero overlap and zero gap.

    When full_uv_free=True or unrestricted_b=True (used for no_eikonal control), covers full b-axis up to 6/p_ir.
    """
    full_uv_free = bool(full_uv_free or unrestricted_b)
    R = basis.R
    p, meas, p2, p6, Phi, Phi4 = basis.p, basis.meas, basis.p2, basis.p6, basis.Phi, basis.Phi4

    # Composite s-panels: dense near threshold m_gap2..s_grid_max, geometric tail up to s_tail_max
    s_edges_main = np.unique(
        np.concatenate(
            [
                np.geomspace(m_gap2, min(s_grid_max, 12.0), max(12, n_s_main // 3) + 1),
                np.geomspace(min(s_grid_max, 12.0), s_grid_max, n_s_main - max(12, n_s_main // 3) + 1),
            ]
        )
    )
    s_edges_tail = np.geomspace(s_grid_max, s_tail_max, n_s_tail + 1)
    s_edges = np.concatenate([s_edges_main, s_edges_tail[1:]])
    s_mids = np.sqrt(s_edges[:-1] * s_edges[1:])
    ds_panel = np.diff(s_edges)

    cols_l1: List[np.ndarray] = []
    cols_l2: List[np.ndarray] = []
    weights_rho: List[float] = []
    meta_l: List[Tuple[str, float, float]] = []
    s_list: List[float] = []
    b_list: List[float] = []
    brs_list: List[float] = []
    j0_list: List[bool] = []
    ds_list: List[float] = []
    cell_w_list: List[float] = []
    coupled_pairs: List[Tuple[int, int, np.ndarray]] = []
    is_coupled_list: List[bool] = []

    pref = 1.0 / (math.pi * G_N)

    # Precompute pt44(J) up to j_disc_cap
    pt44_arr = {
        J: math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))
        for J in range(4, j_disc_cap + 4)
    }

    for is_idx, (m2, dm2) in enumerate(zip(s_mids, ds_panel)):
        m = math.sqrt(m2)
        m2sq = m2 * m2
        kf = 1.0 / m2sq
        rs_s = schwarzschild_radius_4d(m2, G_N)
        b_free_cap = max(120.0, 12.0 / basis.p_ir)
        b_eik_s = b_free_cap if full_uv_free else b_eik_transition(m2, G_N, r_min, b_min, j_eik_min, s_eik_min)

        z = 1.0 - 2.0 * p2 / m2
        dmp = m2 - p2
        dpp = m2 + p2
        s2_0 = Phi @ ((p6 / (m2sq * dmp)) * meas)
        s2_4 = Phi @ ((p6 / (m2sq * dpp)) * meas)

        # In tail region (m2 > s_grid_max) use continuum b-bins directly for speed & zero aliasing
        use_disc = (m2 <= s_grid_max + 1e-12)
        if use_disc:
            # Find j_res_e (largest even J <= j_disc_cap with _discrete_even_b_edge(J, m) <= b_eik_s)
            j_res_e = -2
            for Jc in range(0, j_disc_cap + 1, 2):
                if _discrete_even_b_edge(Jc, m) <= b_eik_s + 1e-12:
                    j_res_e = Jc
                else:
                    break
            b_disc_edge_e = _discrete_even_b_edge(j_res_e, m)
        else:
            j_res_e = -2
            b_disc_edge_e = 0.0

        # Discrete even spins J = 0, 2, ..., j_res_e: channels 0+, 0-, and (for J>=4) 4+
        idx_0p_by_J: Dict[int, int] = {}
        idx_4p_by_J: Dict[int, int] = {}

        if j_res_e >= 0:
            # Precompute Jacobi polynomials up to j_res_e
            P00_tab = [eval_jacobi(J, 0, 0, z) for J in range(0, j_res_e + 1, 2)]
            P08_tab = [eval_jacobi(J - 4, 0, 8, z) for J in range(4, j_res_e + 1, 2)]
            P44_tab = [eval_jacobi(J - 4, 4, 4, z) for J in range(4, j_res_e + 1, 2)]

            for i_e, J in enumerate(range(0, j_res_e + 1, 2)):
                if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2 < min_j0_m2 - 1e-9:
                    continue
                b_eff = 2.0 * (J + 0.5) / m
                w_disc = (2 * J + 1) * dm2 * pref / (m2sq * m2)  # multiplies rho in [0, 2]
                pj = P00_tab[i_e]
                b2_vec = Phi @ (pj * (m2 / dmp) * meas) - s2_0
                f2_vec = Phi @ (pj * (-1.0 / m2) * meas)
                b3_vec = Phi @ (pj * kf * meas)
                h2_vec = Phi @ (pj * (1.0 + (m2 * m2sq) / (dmp ** 3)) * meas)

                for s4, ch in ((+1.0, "h0+"), (-1.0, "h0-")):
                    r1 = np.zeros(basis.nvar_l1)
                    r1[: R + 1] = b2_vec
                    r1[R + 1 : 2 * (R + 1)] = f2_vec
                    r1[-2] = kf
                    r1[-1] = s4 * kf

                    r2 = np.zeros(basis.nvar_l2)
                    r2[: R + 1] = b2_vec
                    r2[R + 1 : 2 * (R + 1)] = f2_vec
                    r2[2 * (R + 1) : 3 * (R + 1)] = b3_vec
                    r2[4 * (R + 1) : 5 * (R + 1)] = s4 * h2_vec
                    r2[-2] = kf
                    r2[-1] = s4 * kf

                    idx_cur = len(cols_l1)
                    cols_l1.append(r1)
                    cols_l2.append(r2)
                    weights_rho.append(w_disc)
                    meta_l.append((ch, m2, float(J)))
                    s_list.append(m2)
                    b_list.append(b_eff)
                    brs_list.append(b_eff / max(rs_s, 1e-12))
                    j0_list.append(J == 0)
                    ds_list.append(dm2)
                    cell_w_list.append((2 * J + 1) * dm2 / (m2 * m2))
                    is_coupled_list.append(ch == "h0+" and J >= 4)
                    if ch == "h0+" and J >= 4:
                        idx_0p_by_J[J] = idx_cur

                if J >= 4:
                    p08 = P08_tab[i_e - 2]
                    p44 = P44_tab[i_e - 2]
                    r1_4 = np.zeros(basis.nvar_l1)
                    r1_4[: R + 1] = Phi @ (p08 * ((dmp * dmp) / m2sq) * meas) + s2_4
                    r1_4[R + 1 : 2 * (R + 1)] = Phi @ (p08 * (1.0 / m2) * meas)
                    r1_4[-2] = kf

                    r2_4 = np.zeros(basis.nvar_l2)
                    r2_4[: R + 1] = r1_4[: R + 1]
                    r2_4[R + 1 : 2 * (R + 1)] = r1_4[R + 1 : 2 * (R + 1)]
                    r2_4[2 * (R + 1) : 3 * (R + 1)] = Phi @ (p08 * (1.0 / (m2 * dmp)) * meas)
                    r2_4[-2] = kf

                    m04_vec = np.zeros(basis.nvar_l2)
                    m04_vec[3 * (R + 1) : 4 * (R + 1)] = pt44_arr[J] * (
                        Phi4 @ (p44 * (p2 * (2.0 * m2 - p2) / (m2 * m2sq)) * meas)
                    )

                    idx_4 = len(cols_l1)
                    cols_l1.append(r1_4)
                    cols_l2.append(r2_4)
                    weights_rho.append(w_disc)
                    meta_l.append(("h4+", m2, float(J)))
                    s_list.append(m2)
                    b_list.append(b_eff)
                    brs_list.append(b_eff / max(rs_s, 1e-12))
                    j0_list.append(False)
                    ds_list.append(dm2)
                    cell_w_list.append((2 * J + 1) * dm2 / (m2 * m2))
                    is_coupled_list.append(True)
                    idx_4p_by_J[J] = idx_4
                    coupled_pairs.append((idx_0p_by_J[J], idx_4, m04_vec))

        # Discrete odd spins J = 5, 7, ..., j_res_o for channel 4-
        def _b_edge_odd(j_o: int) -> float:
            if j_o < 5:
                return 8.0 / m
            return 2.0 * math.sqrt(2.0 * (8 + sum(2 * JJ + 1 for JJ in range(5, j_o + 1, 2)))) / m

        if use_disc:
            j_res_o = 3
            for Jc in range(5, j_disc_cap + 2, 2):
                if _b_edge_odd(Jc) <= b_eik_s + 1e-12:
                    j_res_o = Jc
                else:
                    break
            b_disc_edge_o = _b_edge_odd(j_res_o)
        else:
            j_res_o = 3
            b_disc_edge_o = 8.0 / m

        if j_res_o >= 5:
            for J in range(5, j_res_o + 1, 2):
                b_eff = 2.0 * (J + 0.5) / m
                w_disc = (2 * J + 1) * dm2 * pref / (m2sq * m2)
                p08 = eval_jacobi(J - 4, 0, 8, z)
                r1_4o = np.zeros(basis.nvar_l1)
                r1_4o[: R + 1] = Phi @ (p08 * ((dmp * dmp) / m2sq) * meas) + s2_4
                r1_4o[R + 1 : 2 * (R + 1)] = Phi @ (p08 * (1.0 / m2) * meas)
                r1_4o[-2] = kf

                r2_4o = np.zeros(basis.nvar_l2)
                r2_4o[: R + 1] = r1_4o[: R + 1]
                r2_4o[R + 1 : 2 * (R + 1)] = r1_4o[R + 1 : 2 * (R + 1)]
                r2_4o[2 * (R + 1) : 3 * (R + 1)] = Phi @ (p08 * (1.0 / (m2 * dmp)) * meas)
                r2_4o[-2] = kf

                cols_l1.append(r1_4o)
                cols_l2.append(r2_4o)
                weights_rho.append(w_disc)
                meta_l.append(("h4-", m2, float(J)))
                s_list.append(m2)
                b_list.append(b_eff)
                brs_list.append(b_eff / max(rs_s, 1e-12))
                j0_list.append(False)
                ds_list.append(dm2)
                cell_w_list.append((2 * J + 1) * dm2 / (m2 * m2))
                is_coupled_list.append(False)

        # Continuum b-bins inside b_eik(s) above discrete coverage
        b_cont_cap = min(b_eik_s, b_free_cap) if full_uv_free else b_eik_s
        th = 2.0 * np.arcsin(p / m)
        sq = np.sqrt(np.where(th > 1e-12, th / np.sin(th), 1.0))
        ch2 = 1.0 - p2 / m2

        # Coupled even continuum: [b_disc_edge_e, b_cont_cap]
        if b_cont_cap > b_disc_edge_e + 1e-10:
            b_ed = _make_b_cont_edges(b_disc_edge_e, b_cont_cap, b_bins_per_s, is_tail=(not use_disc))
            n_b = max(len(b_ed) - 1, 0)
            for ib in range(n_b):
                bl, br = float(b_ed[ib]), float(b_ed[ib + 1])
                bm = 0.5 * (bl + br)
                # 2-point Gauss-Legendre inside [bl, br] for Bessel J0 and J4 anti-aliasing
                xq2, wq2 = leggauss(2)
                b_q = 0.5 * (br - bl) * xq2 + bm
                w_q = 0.5 * (br - bl) * wq2
                bw_tot = float(np.sum(b_q * w_q))
                w_c = 0.25 * bw_tot * dm2 * pref / m2sq  # 0.25 each for 0+, 0-, 4+ (sums to 0.75 + 0.25 for 4- = 1.0!)

                # Average Bessel kernel over 2 GL points weighted by b_q * w_q / bw_tot
                wb_rel = (b_q * w_q) / bw_tot
                J0_m = np.sum(wb_rel[:, None] * (sp_j0((0.5 * b_q * m)[:, None] * th[None, :]) * sq[None, :]), axis=0)
                J4_m = np.sum(wb_rel[:, None] * (sp_jv(4, (0.5 * b_q * m)[:, None] * th[None, :]) * sq[None, :]), axis=0)
                P08_m = J0_m / (ch2 ** 4)

                b2_0 = Phi @ (J0_m * (m2 / dmp) * meas) - s2_0
                f2_0 = Phi @ (J0_m * (-1.0 / m2) * meas)
                b3_0 = Phi @ (J0_m * kf * meas)
                h2_0 = Phi @ (J0_m * (1.0 + (m2 * m2sq) / (dmp ** 3)) * meas)

                idx_pair_0p = -1
                for s4, ch in ((+1.0, "b_h0+"), (-1.0, "b_h0-")):
                    r1 = np.zeros(basis.nvar_l1)
                    r1[: R + 1] = b2_0
                    r1[R + 1 : 2 * (R + 1)] = f2_0
                    r1[-2] = kf
                    r1[-1] = s4 * kf

                    r2 = np.zeros(basis.nvar_l2)
                    r2[: R + 1] = b2_0
                    r2[R + 1 : 2 * (R + 1)] = f2_0
                    r2[2 * (R + 1) : 3 * (R + 1)] = b3_0
                    r2[4 * (R + 1) : 5 * (R + 1)] = s4 * h2_0
                    r2[-2] = kf
                    r2[-1] = s4 * kf

                    idx_cur = len(cols_l1)
                    cols_l1.append(r1)
                    cols_l2.append(r2)
                    weights_rho.append(w_c)
                    meta_l.append((ch, m2, bm))
                    s_list.append(m2)
                    b_list.append(bm)
                    brs_list.append(bm / max(rs_s, 1e-12))
                    j0_list.append(False)
                    ds_list.append(dm2)
                    cell_w_list.append(0.25 * bw_tot * dm2 / m2)
                    is_coupled_list.append(ch == "b_h0+")
                    if ch == "b_h0+":
                        idx_pair_0p = idx_cur

                # Add b_h4+ on the same cell (except if bm*m < 8 when discrete J=0,2 had no 4+)
                # Note: since b_disc_edge_e >= 2*sqrt(2)/m for J_res_e >= 0, we check bm >= 8/m for 4+!
                if bm >= 8.0 / m - 1e-12:
                    r1_4 = np.zeros(basis.nvar_l1)
                    r1_4[: R + 1] = Phi @ (P08_m * ((dmp * dmp) / m2sq) * meas) + s2_4
                    r1_4[R + 1 : 2 * (R + 1)] = Phi @ (P08_m * (1.0 / m2) * meas)
                    r1_4[-2] = kf

                    r2_4 = np.zeros(basis.nvar_l2)
                    r2_4[: R + 1] = r1_4[: R + 1]
                    r2_4[R + 1 : 2 * (R + 1)] = r1_4[R + 1 : 2 * (R + 1)]
                    r2_4[2 * (R + 1) : 3 * (R + 1)] = Phi @ (P08_m * (1.0 / (m2 * dmp)) * meas)
                    r2_4[-2] = kf

                    m04_b = np.zeros(basis.nvar_l2)
                    m04_b[3 * (R + 1) : 4 * (R + 1)] = Phi4 @ (
                        J4_m * ((2.0 - p2 / m2) / (p2 * (ch2 ** 2))) * meas
                    )

                    idx_4b = len(cols_l1)
                    cols_l1.append(r1_4)
                    cols_l2.append(r2_4)
                    weights_rho.append(w_c)
                    meta_l.append(("b_h4+", m2, bm))
                    s_list.append(m2)
                    b_list.append(bm)
                    brs_list.append(bm / max(rs_s, 1e-12))
                    j0_list.append(False)
                    ds_list.append(dm2)
                    cell_w_list.append(0.25 * bw_tot * dm2 / m2)
                    is_coupled_list.append(True)
                    coupled_pairs.append((idx_pair_0p, idx_4b, m04_b))
                else:
                    # Wait: uncouple idx_pair_0p if b < 8/m!
                    is_coupled_list[idx_pair_0p] = False

        # Odd continuum 4- on [max(b_disc_edge_o, 8/m), b_cont_cap]
        b_lo_o = max(b_disc_edge_o, 8.0 / m)
        if b_cont_cap > b_lo_o + 1e-10:
            b_ed_o = _make_b_cont_edges(b_lo_o, b_cont_cap, b_bins_per_s, is_tail=(not use_disc))
            n_bo = max(len(b_ed_o) - 1, 0)
            for ib in range(n_bo):
                bl, br = float(b_ed_o[ib]), float(b_ed_o[ib + 1])
                bm = 0.5 * (bl + br)
                xq2, wq2 = leggauss(2)
                b_q = 0.5 * (br - bl) * xq2 + bm
                w_q = 0.5 * (br - bl) * wq2
                bw_tot = float(np.sum(b_q * w_q))
                w_co = 0.25 * bw_tot * dm2 * pref / m2sq
                wb_rel = (b_q * w_q) / bw_tot
                J0_m = np.sum(wb_rel[:, None] * (sp_j0((0.5 * b_q * m)[:, None] * th[None, :]) * sq[None, :]), axis=0)
                P08_m = J0_m / (ch2 ** 4)
                r1_4o = np.zeros(basis.nvar_l1)
                r1_4o[: R + 1] = Phi @ (P08_m * ((dmp * dmp) / m2sq) * meas) + s2_4
                r1_4o[R + 1 : 2 * (R + 1)] = Phi @ (P08_m * (1.0 / m2) * meas)
                r1_4o[-2] = kf

                r2_4o = np.zeros(basis.nvar_l2)
                r2_4o[: R + 1] = r1_4o[: R + 1]
                r2_4o[R + 1 : 2 * (R + 1)] = r1_4o[R + 1 : 2 * (R + 1)]
                r2_4o[2 * (R + 1) : 3 * (R + 1)] = Phi @ (P08_m * (1.0 / (m2 * dmp)) * meas)
                r2_4o[-2] = kf

                cols_l1.append(r1_4o)
                cols_l2.append(r2_4o)
                weights_rho.append(w_co)
                meta_l.append(("b_h4-", m2, bm))
                s_list.append(m2)
                b_list.append(bm)
                brs_list.append(bm / max(rs_s, 1e-12))
                j0_list.append(False)
                ds_list.append(dm2)
                cell_w_list.append(0.25 * bw_tot * dm2 / m2)
                is_coupled_list.append(False)

    is_coupled_arr = np.array(is_coupled_list, dtype=bool)
    scalar_indices = np.where(~is_coupled_arr)[0]

    return ResidualUVSystem(
        basis=basis,
        G_N=G_N,
        r_min=r_min,
        b_min=b_min,
        min_j0_m2=min_j0_m2,
        m_gap2=m_gap2,
        s_grid_max=s_grid_max,
        j_disc_cap=j_disc_cap,
        M_l1=np.vstack(cols_l1),
        M_l2=np.vstack(cols_l2),
        W_rho=np.array(weights_rho, dtype=np.float64),
        meta=meta_l,
        s_arr=np.array(s_list, dtype=np.float64),
        b_arr=np.array(b_list, dtype=np.float64),
        b_over_rs=np.array(brs_list, dtype=np.float64),
        is_j0=np.array(j0_list, dtype=bool),
        is_coupled=is_coupled_arr,
        coupled_pairs=coupled_pairs,
        scalar_indices=scalar_indices,
        ds_arr=np.array(ds_list, dtype=np.float64),
        db_or_dJ_weight=np.array(cell_w_list, dtype=np.float64),
    )


def build_virasoro_shapiro_uv_mp(
    basis: SmearingBasis,
    n_terms: int = 150,
    dps: int = 60,
) -> Dict[str, Any]:
    """Build exact 60-digit Type II Virasoro-Shapiro UV dispersive vector for Level 1 & Level 2.

    Uses exact closed-form residues R_n^VS(t) = 1/(n!)^2 * prod_{k=1}^{n-1}(t+k)^2 for n=1..n_terms
    plus the exact Hurwitz-zeta Regge tail for n > n_terms.
    """
    with mp.workdps(dps):
        zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
        p_mp = [mp.mpf(repr(float(x))) for x in basis.p]
        meas_mp = [mp.mpf(repr(float(x))) for x in basis.meas]
        p2_mp = [x * x for x in p_mp]
        p6_mp = [x ** 3 for x in p2_mp]
        nq = len(p_mp)
        R = basis.R
        Phi_mp = [[mp.mpf(repr(float(basis.Phi[r, i]))) for i in range(nq)] for r in range(R + 1)]

        V_sum_l1 = [zero] * basis.nvar_l1
        V_sum_l2 = [zero] * basis.nvar_l2
        r_vec = [one] * nq
        r0 = one

        for n in range(1, n_terms + 1):
            m2 = mp.mpf(n)
            m2sq = m2 * m2
            kf = one / m2sq
            dmp = [m2 - p2_mp[i] for i in range(nq)]
            dpp = [m2 + p2_mp[i] for i in range(nq)]
            for r in range(R + 1):
                b2_r = sum(
                    Phi_mp[r][i]
                    * meas_mp[i]
                    * (
                        m2 * ((m2 / dmp[i]) + (dmp[i] ** 2) / m2sq) * r_vec[i]
                        + m2 * (-p6_mp[i] / (m2sq * dmp[i]) + p6_mp[i] / (m2sq * dpp[i])) * r0
                    )
                    for i in range(nq)
                )
                b3_r = sum(
                    Phi_mp[r][i] * meas_mp[i] * m2 * (kf + one / (m2 * dmp[i])) * r_vec[i]
                    for i in range(nq)
                )
                V_sum_l1[r] += b2_r
                V_sum_l2[r] += b2_r
                V_sum_l2[2 * (R + 1) + r] += b3_r
            V_sum_l1[-2] += two * m2 * r0 * kf
            V_sum_l2[-2] += two * m2 * r0 * kf
            if n < n_terms:
                nm, np1 = mp.mpf(n), mp.mpf(n + 1)
                r0 = r0 * ((nm / np1) ** 2)
                r_vec = [r_vec[i] * (((nm - p2_mp[i]) / np1) ** 2) for i in range(nq)]

        v_trunc_l1_f = np.array([float(x) for x in V_sum_l1], dtype=np.float64)
        v_trunc_l2_f = np.array([float(x) for x in V_sum_l2], dtype=np.float64)

        # Exact Hurwitz-zeta Regge tail for n > n_terms:
        tail_b2_pt = [two / (mp.gamma(one - p2_mp[i]) ** 2) * mp.zeta(one + two * p2_mp[i], n_terms + 1) for i in range(nq)]
        tail_b3_pt = [two / (mp.gamma(one - p2_mp[i]) ** 2) * mp.zeta(mp.mpf(4) + two * p2_mp[i], n_terms + 1) for i in range(nq)]
        tail_g0 = -mp.polygamma(2, n_terms + 1)
        for r in range(R + 1):
            db2 = sum(Phi_mp[r][i] * meas_mp[i] * tail_b2_pt[i] for i in range(nq))
            db3 = sum(Phi_mp[r][i] * meas_mp[i] * tail_b3_pt[i] for i in range(nq))
            V_sum_l1[r] += db2
            V_sum_l2[r] += db2
            V_sum_l2[2 * (R + 1) + r] += db3
        V_sum_l1[-2] += tail_g0
        V_sum_l2[-2] += tail_g0

        v_sum_l1_f = np.array([float(x) for x in V_sum_l1], dtype=np.float64)
        v_sum_l2_f = np.array([float(x) for x in V_sum_l2], dtype=np.float64)

        # Unregulated exact VS pole residual check (1/p^2 vs sum_VS - 2*zeta(3)*v_g0):
        v_vs_uv_l1 = v_sum_l1_f - G0_VS * basis.v_g0_l1
        v_vs_uv_l2 = v_sum_l2_f - G0_VS * basis.v_g0_l2
        v_pole_pure = basis.Phi @ (basis.meas / basis.p2)
        rel_pure_pole_err = float(
            np.linalg.norm(v_vs_uv_l1[: R + 1] - v_pole_pure) / np.linalg.norm(v_pole_pure)
        )

    return {
        "g0_vs": G0_VS,
        "v_vs_trunc_l1": v_trunc_l1_f,
        "v_vs_trunc_l2": v_trunc_l2_f,
        "v_vs_sum_l1": v_sum_l1_f,
        "v_vs_sum_l2": v_sum_l2_f,
        "v_vs_uv_l1": v_vs_uv_l1,
        "v_vs_uv_l2": v_vs_uv_l2,
        "rel_pure_pole_err": rel_pure_pole_err,
    }


def _run_self_test() -> None:
    """Run exact mathematical identity, eikonal pole reconstruction, tiling, and VS checks."""
    t0 = time.time()

    # 1. 50-digit algebraic identity verification for B2_imp and F2
    with mp.workdps(50):
        zero, one = mp.mpf(0), mp.mpf(1)
        p2_t = mp.mpf("0.7225")
        g0_ns = one / (2 * 3 * 4 * 4)
        r_s2 = one / ((4 + p2_t) * (6 - p2_t))
        r_s3 = -one / ((4 + p2_t) * (7 - p2_t))
        r_u4 = one / ((6 - p2_t) * (7 - p2_t) * (4 + p2_t))
        b2_poles = (mp.mpf(4) / (2 - p2_t)) * r_s2 + (mp.mpf(9) / (3 - p2_t)) * r_s3 + (((4 - p2_t) ** 2) / 4) * r_u4
        b2_sub = (p2_t ** 2) * (
            (p2_t / (2 * (2 - p2_t))) / 24
            + (p2_t / (3 * (3 - p2_t))) * (-one / 28)
            - (p2_t / (4 * (4 + p2_t))) / 168
        )
        err_b2_ns = float(abs((b2_poles - b2_sub) - (p2_t ** 2) * g0_ns))
        assert err_b2_ns < 1e-40, f"B2_imp identity failed: {err_b2_ns}"

    # 2. Exact 4D eikonal pole reconstruction check (kappa_phase=1.0 vs diagnostic kappa_phase=4.0)
    # Use weak coupling G_N=1e-4 where s ~ 1/(G_N*K0) >> 1 so finite-s O(p^2/s) corrections vanish!
    basis_chk = build_smearing_basis(R=8, p_ir=0.03, p_max=0.85)
    eik_full_1 = build_dynamical_eikonal_vector(
        basis_chk, G_N=1e-4, r_min=0.0, b_min=1e-4, j_eik_min=-1, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=1.0
    )
    eik_full_4 = build_dynamical_eikonal_vector(
        basis_chk, G_N=1e-4, r_min=0.0, b_min=1e-4, j_eik_min=-1, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=4.0
    )
    vp = basis_chk.v_pole_l1[: basis_chk.R + 1]
    err_k1 = float(np.linalg.norm(eik_full_1["v_tot_l1"][: basis_chk.R + 1] - vp) / np.linalg.norm(vp))
    ratio_k4 = float(np.linalg.norm(eik_full_4["v_tot_l1"][: basis_chk.R + 1]) / np.linalg.norm(vp))
    assert err_k1 < 5e-4, f"kappa=1 eikonal pole reconstruction error too high: {err_k1}"
    assert abs(ratio_k4 - 4.0) < 1e-2, f"kappa=4 diagnostic expected 4.0x overshoot, got {ratio_k4}"

    # 3. Zero-overlap / zero-gap tiling check at weak coupling G_N=0.001 (where finite-s m^2~1 weight is small):
    # Fill residual bins (s >= 1, b <= b_trans(s)) with exact panel-averaged rho^{eik}(s,b)
    # + add V_eik_UV + V_eik_IR -> MUST reconstruct v_pole!
    basis_t = build_smearing_basis(R=6, p_ir=0.05, p_max=0.85)
    gn_t = 0.001
    sys_t = build_residual_uv_system(basis_t, G_N=gn_t, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=400.0, j_disc_cap=80)
    K_res = _eikonal_k_profile(sys_t.b_arr, basis_t.p_ir, "k0")
    A_res = gn_t * K_res
    s_lo_t = sys_t.s_arr - 0.5 * sys_t.ds_arr
    s_hi_t = sys_t.s_arr + 0.5 * sys_t.ds_arr
    denom_t = 1.0 / s_lo_t - 1.0 / s_hi_t
    rho_res_eik = np.where(
        A_res * sys_t.ds_arr > 0.2,
        2.0 * A_res * (_sici_antideriv(A_res * s_hi_t) - _sici_antideriv(A_res * s_lo_t)) / denom_t,
        2.0 * (np.sin(A_res * sys_t.s_arr) ** 2),
    )
    v_res_part = (rho_res_eik * sys_t.W_rho) @ sys_t.M_l1
    eik_t = build_dynamical_eikonal_vector(basis_t, G_N=gn_t, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model="ir_full_plus_uv")
    v_sum_t = v_res_part + eik_t["v_tot_l1"]
    tiling_err = float(np.linalg.norm(v_sum_t[:7] - basis_t.v_pole_l1[:7]) / np.linalg.norm(basis_t.v_pole_l1[:7]))
    assert tiling_err < 0.015, f"Tiling error too large: {tiling_err}"

    # Also test Level 2 tiling consistency on B3_uns (Curve 3) and Curve 4/5 cancellation:
    v_res_l2 = (rho_res_eik * sys_t.W_rho) @ sys_t.M_l2
    v_sum_l2 = v_res_l2 + eik_t["v_tot_l2"]
    c4_norm = float(np.linalg.norm(v_sum_l2[3 * 7 : 4 * 7]))
    c5_norm = float(np.linalg.norm(v_sum_l2[4 * 7 : 5 * 7]))
    assert c4_norm < 1e-14 and c5_norm < 1e-12, f"Parity-even/eikonal cancellation broken: c4={c4_norm}, c5={c5_norm}"

    # 4. Virasoro-Shapiro exact check & log_reg phase check
    basis_vs = build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)
    vs_res = build_virasoro_shapiro_uv_mp(basis_vs, n_terms=150, dps=60)
    assert vs_res["rel_pure_pole_err"] < 1e-4, f"VS pole err too big: {vs_res['rel_pure_pole_err']}"

    eik_log = build_dynamical_eikonal_vector(
        basis_vs, G_N=0.05, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="log_reg", eik_model="ir_full_plus_uv"
    )
    assert 0.4 < eik_log["tot_pole_frac"] < 1.0, f"Unexpected log_reg pole frac: {eik_log['tot_pole_frac']}"

    append_decision(
        "Step2_Core",
        "Verify exact 4D finite-s eikonal phase normalization (1*G_N*s*K0 vs 4*G_N*s*K0), zero-gap tiling, and VS UV vector",
        f"err_k1={err_k1:.2e}, ratio_k4={ratio_k4:.4f}, tiling_err={tiling_err:.4f}, vs_err={vs_res['rel_pure_pole_err']:.2e}",
        "PASS_EXACT_1X_EIKONAL",
        "Proceed to certified HiGHS LP + CLARABEL 2x2 PSD SDP solver module",
    )
    print(
        f"[core_4d_eikonal_bootstrap PASS ({time.time() - t0:.2f}s)] "
        f"err_b2_ns={err_b2_ns:.2e}, eik_1x_err={err_k1:.2e}, eik_4x_ratio={ratio_k4:.4f}, "
        f"tiling_err={tiling_err:.4f}, c5_cancel={c5_norm:.2e}, vs_pole_err={vs_res['rel_pure_pole_err']:.2e}, "
        f"log_reg_frac={eik_log['tot_pole_frac']:.4f}"
    )


if __name__ == "__main__":
    _run_self_test()
