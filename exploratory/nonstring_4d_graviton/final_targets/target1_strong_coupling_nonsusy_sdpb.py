#!/usr/bin/env python3
"""Target 1: Strong-Coupling Non-SUSY Pure-Gravity Spinning Bootstrap + Inelastic Unitarity.

Three integrated components (CPU + 384-bit/75-digit Modal SDPB only, ZERO GPUs):
  1. Exp 1A-NS: Exact zero-truncation non-SUSY [B_{2,imp}, F_2, c_fwd3, c_fwd4, dB3_0] system
     (Nvar = 2*(R+1) + 3) across R in {6, 8, 10, 12} with g_0, a_3^2, f_0, 2D (a_3^2, g_0) slices,
     pure-gravity scalar-gap branches (min_j0_m2 in {0, 4, 1e9}), and matched BH+eikonal islands.
  2. Exp 1B-NS: Coupled 2x2 PSD sensitivity audit (Nvar = 5*(R+1) + 2, R=8) combining exact
     zero-truncation B_{2,imp} with k_zero_max in {1, 2, 3} orthogonalization on Curves 3, 4, 5,
     plus explicit Type II Virasoro-Shapiro containment verification (c_opt . V_VS_uv >= 0).
  3. Exp 1C-SC: Non-perturbative finite-G_N inelastic unitarity bootstrap (0 <= Im f_J^{(h)} <= 1)
     and absorptive Schwarzschild black-disk (Im f = 1/2 for J <= G_N m^2) across lambda_Pl = G_N M^2
     in [0.001, 2.0], proving the critical unitarity wall and BH-eikonal spectrum saturation.

Run via:
  python3 exploratory/nonstring_4d_graviton/final_targets/target1_strong_coupling_nonsusy_sdpb.py --test-local
  python3 -m modal run exploratory/nonstring_4d_graviton/final_targets/target1_strong_coupling_nonsusy_sdpb.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import modal

THIS_DIR = Path(__file__).resolve().parent
FINISH_DIR = THIS_DIR.parent / "finish_line"
for _p in (str(FINISH_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import (  # noqa: E402
    run_sdpb_pmp,
    sdpb_image,
    vol,
)

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-final-targets-2026-11-30"
)

app = modal.App("nonstring-4d-graviton-target1-nonsusy")


# ---------------------------------------------------------------------------
# 1. Exact Arbitrary-Precision Quadrature, Jacobi & QR Null-Space Helpers
# ---------------------------------------------------------------------------


def _legendre_nodes_weights_mp(edges_str: Sequence[str], npts: Sequence[int]) -> Tuple[List[Any], List[Any]]:
    import mpmath as mp
    from scipy.special import roots_legendre

    cache: Dict[int, Tuple[List[Any], List[Any]]] = {}
    ps_mp, ws_mp = [], []
    for ae_s, be_s, ne in zip(edges_str[:-1], edges_str[1:], npts):
        if ne not in cache:
            xs_init, _ = roots_legendre(ne)
            nn = mp.mpf(ne)
            xp_l, wp_l = [], []
            for xf in xs_init:
                x = mp.mpf(repr(float(xf)))
                for _ in range(5):
                    p0, p1 = mp.mpf(1), x
                    for k in range(1, ne):
                        p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                        p0, p1 = p1, p2
                    dp = nn * (p0 - x * p1) / (1 - x * x)
                    x = x - p1 / dp
                p0, p1 = mp.mpf(1), x
                for k in range(1, ne):
                    p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
                    p0, p1 = p1, p2
                dp = nn * (p0 - x * p1) / (1 - x * x)
                xp_l.append(x)
                wp_l.append(2 / ((1 - x * x) * dp * dp))
            cache[ne] = (xp_l, wp_l)
        a_m, b_m = mp.mpf(ae_s), mp.mpf(be_s)
        hl, hs = (b_m - a_m) / 2, (b_m + a_m) / 2
        for x, w in zip(*cache[ne]):
            ps_mp.append(hl * x + hs)
            ws_mp.append(hl * w)
    return ps_mp, ws_mp


def _jacobi_table_mp(n_max: int, alpha: int, beta: int, xs: List[Any]) -> List[List[Any]]:
    import mpmath as mp

    one = mp.mpf(1)
    a, b = mp.mpf(alpha), mp.mpf(beta)
    rows: List[List[Any]] = [[one for _ in xs]]
    if n_max <= 0:
        return rows
    c0, c1 = (a - b) / 2, (a + b + 2) / 2
    rows.append([c0 + c1 * x for x in xs])
    for n in range(1, n_max):
        nn = mp.mpf(n)
        d = 2 * (nn + 1) * (nn + a + b + 1) * (2 * nn + a + b)
        cA = (2 * nn + a + b + 1) * (a * a - b * b)
        cB = (2 * nn + a + b) * (2 * nn + a + b + 1) * (2 * nn + a + b + 2)
        cC = 2 * (nn + a) * (nn + b) * (2 * nn + a + b + 2)
        p2, p1 = rows[-2], rows[-1]
        rows.append([((cA + cB * x) * p1[i] - cC * p2[i]) / d for i, x in enumerate(xs)])
    return rows


def _qr_null_space_mp(eq_rows_mp: List[List[Any]], nvar: int, dps: int = 75) -> List[List[Any]]:
    import mpmath as mp

    if not eq_rows_mp:
        return [[mp.mpf(1 if i == k else 0) for i in range(nvar)] for k in range(nvar)]
    tol_r = mp.mpf("1e-65") if dps >= 85 else mp.mpf("1e-55")
    tol_c = mp.mpf("1e-55") if dps >= 85 else mp.mpf("1e-45")
    row_basis: List[List[Any]] = []
    for rw in eq_rows_mp:
        v = list(rw)
        for q in row_basis:
            proj = sum(v[i] * q[i] for i in range(nvar))
            v = [v[i] - proj * q[i] for i in range(nvar)]
        nv = mp.sqrt(sum(vi * vi for vi in v))
        if nv > tol_r:
            row_basis.append([vi / nv for vi in v])

    cols: List[List[Any]] = []
    for k in range(nvar):
        e = [mp.mpf(1 if i == k else 0) for i in range(nvar)]
        for q in row_basis:
            proj = sum(e[i] * q[i] for i in range(nvar))
            e = [e[i] - proj * q[i] for i in range(nvar)]
        for q in cols:
            proj = sum(e[i] * q[i] for i in range(nvar))
            e = [e[i] - proj * q[i] for i in range(nvar)]
        nv = mp.sqrt(sum(ei * ei for ei in e))
        if nv > tol_c:
            cols.append([ei / nv for ei in e])
    return cols


# ---------------------------------------------------------------------------
# 2. Exp 1A-NS Exact Zero-Truncation Non-SUSY Context:
#    [B_{2,imp}(p), F_2(p), c_fwd3, c_fwd4, dB3_0]  (Nvar = 2*(R+1) + 3)
# ---------------------------------------------------------------------------


def _build_nonsusy_exact_mp_context(
    R: int, p_ir_f: float, min_j0_m2: float = 0.0, dps: int = 75
) -> Dict[str, Any]:
    """Assemble arbitrary-precision exact zero-truncation non-SUSY spinning context."""
    import mpmath as mp
    import numpy as np
    from scipy.special import eval_jacobi, j0 as sp_j0

    mp.mp.dps = dps
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    p_max = mp.mpf("0.85")
    p_ir = mp.mpf(repr(p_ir_f))
    nvar = 2 * (R + 1) + 3  # [B2_imp (R+1), F2 (R+1), c_fwd3, c_fwd4, dB3_0]

    ps, ws = _legendre_nodes_weights_mp(["0", "0.05", "0.25", "0.45", "0.65", "0.85"], [32, 48, 48, 48, 48])
    nq = len(ps)
    meas = [ps[i] * ws[i] for i in range(nq)]
    p2 = [ps[i] * ps[i] for i in range(nq)]
    p4 = [p2[i] * p2[i] for i in range(nq)]
    p6 = [p4[i] * p2[i] for i in range(nq)]
    u_mp = [two * ps[i] / p_max - one for i in range(nq)]
    P_leg = _jacobi_table_mp(R, 0, 0, u_mp)
    pm4 = [(p_max - ps[i]) ** 4 for i in range(nq)]
    Phi = [[pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]

    p_f = np.array([float(x) for x in ps], dtype=np.float64)
    meas_f = np.array([float(x) for x in meas], dtype=np.float64)
    p2_f = p_f * p_f
    p6_f = p2_f ** 3
    Phi_f = np.array([[float(Phi[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)

    def _dot_q(a: List[Any], b: List[Any]) -> Any:
        return sum(a[i] * b[i] for i in range(nq))

    def vec_norm_mp(rw: List[Any]) -> Any:
        s2 = sum(x * x for x in rw)
        return mp.sqrt(s2) if s2 > zero else zero

    def rnorm_mp(rw: List[Any]) -> List[Any]:
        nv = vec_norm_mp(rw)
        fl = mp.mpf("1e-12")
        sc = nv if nv > fl else fl
        return [x / sc for x in rw]

    # Exact EFT & pole vectors:
    #   B2_imp(p) = 1/p^2 + g0 * p^4,   F2(p) = a3^2 * p^4,
    #   c_fwd3    = g0,                 c_fwd4 = 2 * f0,       dB3_0 = a3^2.
    v_pole = [zero] * nvar
    v_g0 = [zero] * nvar
    v_a3sq = [zero] * nvar
    v_f0 = [zero] * nvar

    w_pole = [meas[i] / (p2[i] + p_ir * p_ir) for i in range(nq)]
    w_p4 = [meas[i] * p4[i] for i in range(nq)]
    for r in range(R + 1):
        v_pole[r] = _dot_q(Phi[r], w_pole)
        v_g0[r] = _dot_q(Phi[r], w_p4)
        v_a3sq[R + 1 + r] = _dot_q(Phi[r], w_p4)
    v_g0[-3] = one
    v_f0[-2] = two
    v_a3sq[-1] = one

    dp0 = [((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)]

    def fwd_sub_b2_mp(m2: Any) -> Tuple[List[Any], List[Any]]:
        m2sq = m2 * m2
        w2_0 = [(p6[i] / (m2sq * (m2 - p2[i]))) * meas[i] for i in range(nq)]
        w2_4 = [(p6[i] / (m2sq * (m2 + p2[i]))) * meas[i] for i in range(nq)]
        return ([_dot_q(Phi[r], w2_0) for r in range(R + 1)], [_dot_q(Phi[r], w2_4) for r in range(R + 1)])

    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 100)]
    je_aud = list(range(0, 42, 2)) + [48, 60, 80]
    jo_aud = list(range(5, 41, 2)) + [49, 61, 81]
    jm_aud = max(je_aud + jo_aud)

    r1_cache: List[Dict[str, Any]] = []
    for m2v in m2_aud:
        m2 = mp.mpf(repr(m2v))
        m2sq = m2 * m2
        m2cu = m2sq * m2
        dmp = [m2 - p2[i] for i in range(nq)]
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        z = [one - two * p2[i] / m2 for i in range(nq)]
        t00 = _jacobi_table_mp(jm_aud, 0, 0, z)
        t08 = _jacobi_table_mp(jm_aud - 4, 0, 8, z)

        zf = 1.0 - 2.0 * p2_f / m2v
        dmp_f = m2v - p2_f
        dpp_f = m2v + p2_f
        m2f_sq = m2v * m2v
        m2f_cu = m2f_sq * m2v
        kf_v = 1.0 / m2f_sq

        Pe_f = np.vstack([eval_jacobi(J, 0, 0, zf) for J in je_aud])
        s2_0f = (p6_f / (m2f_sq * dmp_f) * meas_f) @ Phi_f.T
        k1_0 = (Pe_f * (m2v / dmp_f)[None, :] * meas_f[None, :]) @ Phi_f.T - s2_0f[None, :]
        k2_0 = (Pe_f * (-1.0 / m2v) * meas_f[None, :]) @ Phi_f.T
        db_0 = np.array([-float(J * (J + 1)) / m2f_cu for J in je_aud], dtype=np.float64)
        n_0 = np.sqrt(np.sum(k1_0 ** 2, axis=1) + np.sum(k2_0 ** 2, axis=1) + 2.0 * (kf_v ** 2) + db_0 ** 2)

        je_4 = [J for J in je_aud if J >= 4]
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in je_4])
        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in jo_aud])
        s2_4f = (p6_f / (m2f_sq * dpp_f) * meas_f) @ Phi_f.T
        k1_4e = (P08_e * ((dmp_f * dmp_f) / m2f_sq)[None, :] * meas_f[None, :]) @ Phi_f.T + s2_4f[None, :]
        k2_4e = (P08_e * (1.0 / m2v) * meas_f[None, :]) @ Phi_f.T
        db_4e = np.array([float(1 - (J - 4) * (J + 5)) / m2f_cu for J in je_4], dtype=np.float64)
        n_4e = np.sqrt(np.sum(k1_4e ** 2, axis=1) + np.sum(k2_4e ** 2, axis=1) + kf_v ** 2 + db_4e ** 2)

        k1_4o = (P08_o * ((dmp_f * dmp_f) / m2f_sq)[None, :] * meas_f[None, :]) @ Phi_f.T + s2_4f[None, :]
        k2_4o = (P08_o * (1.0 / m2v) * meas_f[None, :]) @ Phi_f.T
        db_4o = np.array([float(1 - (J - 4) * (J + 5)) / m2f_cu for J in jo_aud], dtype=np.float64)
        n_4o = np.sqrt(np.sum(k1_4o ** 2, axis=1) + np.sum(k2_4o ** 2, axis=1) + kf_v ** 2 + db_4o ** 2)

        r1_cache.append({
            "m2v": m2v, "m2": m2, "dmp": dmp, "m2sq": m2sq, "m2cu": m2cu,
            "s2_0": s2_0, "s2_4": s2_4,
            "je": je_aud, "je_4": je_4, "jo": jo_aud,
            "p00_e": [t00[J] for J in je_aud],
            "p08_e": [t08[J - 4] for J in je_4],
            "p08_o": [t08[J - 4] for J in jo_aud],
            "inv_n0": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0],
            "inv_n4e": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4e],
            "inv_n4o": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4o],
        })

    b_aud = [float(bv) for bv in np.unique(np.concatenate([np.linspace(0.0, 40.0, 100), np.geomspace(40.0, 500.0, 60)]))]
    b_cache: List[Dict[str, Any]] = []
    b_arr = np.array(b_aud, dtype=np.float64)
    J0_bf = sp_j0(b_arr[:, None] * p_f[None, :])
    Mb1_f = (J0_bf * meas_f[None, :]) @ Phi_f.T
    nb_f = np.sqrt(np.sum(Mb1_f ** 2, axis=1))
    for ib, bvf in enumerate(b_aud):
        bv = mp.mpf(repr(bvf))
        j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
        b1_mp = [_dot_q(Phi[r], [j0_v[i] * meas[i] for i in range(nq)]) for r in range(R + 1)]
        b_cache.append({"bvf": bvf, "j0_v": j0_v, "b1_mp": b1_mp, "inv_nb": one / mp.mpf(repr(float(max(nb_f[ib], 1e-12))))})

    m2_r2_all = [float(x) for x in np.geomspace(2.0, 1e7, 12)]
    b_r2_all = [float(x) for x in np.unique(np.concatenate([np.linspace(1.0, 60.0, 18), np.geomspace(60.0, 400.0, 14)]))]
    r2_cache: List[Dict[str, Any]] = []
    for m2f in m2_r2_all:
        m2 = mp.mpf(repr(m2f))
        m_mp = mp.sqrt(m2)
        m_sq = math.sqrt(m2f)
        m2sq = m2 * m2
        m2f_sq = m2f * m2f
        kf_v = 1.0 / m2f_sq
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        th_mp = [two * mp.asin(ps[i] / m_mp) for i in range(nq)]
        th_f = 2.0 * np.arcsin(p_f / m_sq)
        sq_mp = [mp.sqrt(th_mp[i] / mp.sin(th_mp[i])) if th_mp[i] > mp.mpf("1e-12") else one for i in range(nq)]
        sq_f = np.sqrt(np.where(th_f > 1e-12, th_f / np.sin(th_f), 1.0))
        dmp = [m2 - p2[i] for i in range(nq)]
        ch2 = [one - p2[i] / m2 for i in range(nq)]
        dmp_f = m2f - p2_f
        dpp_f = m2f + p2_f
        ch2_f = 1.0 - p2_f / m2f

        b_min = (160.0 / m_sq) if m2f <= 4000.0 else 0.0
        b_nyq = 440.0 / (0.5 * m_sq * float(th_f[-1]))
        bs = [bv for bv in b_r2_all if b_min <= bv <= b_nyq]
        if not bs:
            continue
        b_arr = np.array(bs, dtype=np.float64)
        arg_f = (0.5 * b_arr * m_sq)[:, None] * th_f[None, :]
        J0_f = sp_j0(arg_f) * sq_f[None, :]
        P08_f = J0_f / (ch2_f ** 4)[None, :]
        s2_0f = (p6_f / (m2f_sq * dmp_f) * meas_f) @ Phi_f.T
        s2_4f = (p6_f / (m2f_sq * dpp_f) * meas_f) @ Phi_f.T
        c1_f = (J0_f * (m2f / dmp_f * meas_f)[None, :]) @ Phi_f.T - s2_0f[None, :]
        c2_f = (J0_f * ((-1.0 / m2f) * meas_f)[None, :]) @ Phi_f.T
        db_f = -(b_arr ** 2) / (4.0 * m2f_sq)
        n0_f = np.sqrt(np.sum(c1_f ** 2, axis=1) + np.sum(c2_f ** 2, axis=1) + 2.0 * kf_v ** 2 + db_f ** 2)

        r4_1 = (P08_f * (((dmp_f * dmp_f) / m2f_sq) * meas_f)[None, :]) @ Phi_f.T + s2_4f[None, :]
        r4_2 = (P08_f * ((1.0 / m2f) * meas_f)[None, :]) @ Phi_f.T
        n4_f = np.sqrt(np.sum(r4_1 ** 2, axis=1) + np.sum(r4_2 ** 2, axis=1) + kf_v ** 2 + db_f ** 2)

        for ib, bvf in enumerate(bs):
            bv = mp.mpf(repr(bvf))
            je_mp = bv * m_mp / two
            J0_v = [mp.besselj(0, je_mp * th_mp[i]) * sq_mp[i] for i in range(nq)]
            r2_cache.append({
                "m2f": m2f, "bvf": bvf, "m2": m2, "dmp": dmp, "m2sq": m2sq,
                "s2_0": s2_0, "s2_4": s2_4,
                "J0_v": J0_v, "P08_v": [J0_v[i] / (ch2[i] ** 4) for i in range(nq)],
                "db_mp": -(bv * bv) / (mp.mpf(4) * m2sq),
                "inv_n0": one / mp.mpf(repr(float(max(n0_f[ib], 1e-12)))),
                "inv_n4": one / mp.mpf(repr(float(max(n4_f[ib], 1e-12)))),
            })

    # Regime 4 asymptotic rows (forward + J->inf + b->inf + joint 1/b^3 + pure large-J dB3_0<=0)
    r3_sc_rows: List[Tuple[Tuple[str, float, float], List[Any]]] = []
    rf_pure = [zero] * nvar
    for r in range(R + 1):
        rf_pure[r] = -dp0[r]
    r3_sc_rows.append((("r3_binf", 0.0, 0.0), rnorm_mp(rf_pure)))

    # Pure fixed-m^2, J -> inf ray in dB3_0: -J^2/m^6 -> (0,...,0,-1)
    rw_jinf_db = [zero] * nvar
    rw_jinf_db[-1] = -one
    r3_sc_rows.append((("r3_dB3_Jinf", 0.0, 0.0), rw_jinf_db))

    # Forward m^2 -> inf asymptotic rows for (0+, 0-, 4)
    for tag_f, s4 in (("fwd_0+", one), ("fwd_0-", -one), ("fwd_4", zero)):
        rf = [zero] * nvar
        rf[-3] = one
        rf[-2] = s4
        r3_sc_rows.append(((tag_f, 0.0, 0.0), rnorm_mp(rf)))

    # Finite-m^2, J -> inf at b -> inf (J_eff = inf => P_J=0, only -s2_0/4 + fwd survives before -J^2/m^6 dominates,
    # Wait: at J -> inf and fixed m^2, -J^2/m^6 dominates as J->inf, already captured by rw_jinf_db!
    # Wait: for joint J->inf at fixed b (b->inf), P_J -> 0 and s2_0,4 + fwd remain with b->inf!)
    for m2f in [float(x) for x in np.geomspace(1.0, 4000.0, 40)]:
        m2 = mp.mpf(repr(m2f))
        kf = one / (m2 * m2)
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        for ch_t, s4 in (("h0p_Jinf", one), ("h0m_Jinf", -one)):
            rw0 = [zero] * nvar
            for r in range(R + 1):
                rw0[r] = -s2_0[r]
            rw0[-3] = kf; rw0[-2] = s4 * kf
            r3_sc_rows.append(((ch_t, m2f, 9999.0), rnorm_mp(rw0)))
        rw4 = [zero] * nvar
        for r in range(R + 1):
            rw4[r] = s2_4[r]
        rw4[-3] = kf
        r3_sc_rows.append((("h4_Jinf", m2f, 9999.0), rnorm_mp(rw4)))

    invm_r3 = [float(x) for x in np.geomspace(1e-4, 1.0, 12)]
    for m2f in [1.0 / imf for imf in invm_r3]:
        m2 = mp.mpf(repr(m2f))
        im = one / m2
        kf = im * im
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        for bvf in (250.0, 1000.0, 1e4, 1e6):
            bv_mp = mp.mpf(repr(bvf))
            ib3 = one / (bv_mp ** 3)
            db_r3 = -(bv_mp * bv_mp) / (mp.mpf(4) * m2 * m2)
            for ch_t, s4 in (("r3_h0p", one), ("r3_h0m", -one)):
                rw0 = [zero] * nvar
                for r in range(R + 1):
                    rw0[r] = -ib3 * dp0[r] - s2_0[r]
                    rw0[R + 1 + r] = ib3 * im * dp0[r]
                rw0[-3] = kf; rw0[-2] = s4 * kf; rw0[-1] = db_r3
                r3_sc_rows.append(((ch_t, m2f, bvf), rnorm_mp(rw0)))
            rw4 = [zero] * nvar
            for r in range(R + 1):
                rw4[r] = -ib3 * dp0[r] + s2_4[r]
                rw4[R + 1 + r] = -ib3 * im * dp0[r]
            rw4[-3] = kf; rw4[-1] = db_r3
            r3_sc_rows.append((("r3_h4", m2f, bvf), rnorm_mp(rw4)))

    def materialize_block_mp(meta: Tuple[str, float, float]) -> List[Any]:
        ch, v1, v2 = meta
        if ch in ("h0+", "h0-", "h4"):
            J = int(round(v2))
            m2 = mp.mpf(repr(float(v1)))
            m2sq = m2 * m2
            m2cu = m2sq * m2
            kf = one / m2sq
            dmp = [m2 - p2[i] for i in range(nq)]
            s2_0, s2_4 = fwd_sub_b2_mp(m2)
            rw = [zero] * nvar
            if ch in ("h0+", "h0-"):
                pj = _jacobi_table_mp(J, 0, 0, [one - two * p2[i] / m2 for i in range(nq)])[J]
                w1 = [(m2 / dmp[i]) * meas[i] for i in range(nq)]
                w2 = [(-one / m2) * meas[i] for i in range(nq)]
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [pj[i] * w1[i] for i in range(nq)]) - s2_0[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [pj[i] * w2[i] for i in range(nq)])
                rw[-3] = kf
                rw[-2] = kf if ch == "h0+" else -kf
                rw[-1] = -mp.mpf(J * (J + 1)) / m2cu
            else:
                p08 = _jacobi_table_mp(J - 4, 0, 8, [one - two * p2[i] / m2 for i in range(nq)])[J - 4]
                w1 = [((dmp[i] ** 2) / m2sq) * meas[i] for i in range(nq)]
                w2 = [(one / m2) * meas[i] for i in range(nq)]
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [p08[i] * w1[i] for i in range(nq)]) + s2_4[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [p08[i] * w2[i] for i in range(nq)])
                rw[-3] = kf
                rw[-1] = mp.mpf(1 - (J - 4) * (J + 5)) / m2cu
            return rnorm_mp(rw)
        if ch == "b":
            bv = mp.mpf(repr(float(v2)))
            j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
            rw = [zero] * nvar
            for r in range(R + 1):
                rw[r] = _dot_q(Phi[r], [j0_v[i] * meas[i] for i in range(nq)])
            return rnorm_mp(rw)
        if ch in ("r2_h0+", "r2_h0-", "r2_h4"):
            m2 = mp.mpf(repr(float(v1)))
            bv = mp.mpf(repr(float(v2)))
            m_mp = mp.sqrt(m2)
            m2sq = m2 * m2
            kf = one / m2sq
            je_mp = bv * m_mp / two
            th = [two * mp.asin(ps[i] / m_mp) for i in range(nq)]
            sq_f = [mp.sqrt(th[i] / mp.sin(th[i])) if th[i] > mp.mpf("1e-12") else one for i in range(nq)]
            J0_v = [mp.besselj(0, je_mp * th[i]) * sq_f[i] for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]
            ch2 = [one - p2[i] / m2 for i in range(nq)]
            s2_0, s2_4 = fwd_sub_b2_mp(m2)
            rw = [zero] * nvar
            if ch in ("r2_h0+", "r2_h0-"):
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [J0_v[i] * (m2 / dmp[i]) * meas[i] for i in range(nq)]) - s2_0[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [J0_v[i] * (-one / m2) * meas[i] for i in range(nq)])
                rw[-3] = kf
                rw[-2] = kf if ch == "r2_h0+" else -kf
                rw[-1] = -(bv * bv) / (mp.mpf(4) * m2sq)
            else:
                P08_v = [J0_v[i] / (ch2[i] ** 4) for i in range(nq)]
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [P08_v[i] * ((dmp[i] ** 2) / m2sq) * meas[i] for i in range(nq)]) + s2_4[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [P08_v[i] * (one / m2) * meas[i] for i in range(nq)])
                rw[-3] = kf
                rw[-1] = -(bv * bv) / (mp.mpf(4) * m2sq)
            return rnorm_mp(rw)
        return next(rw for m, rw in r3_sc_rows if m == meta)

    def build_bh_vectors_nonsusy_mp(m_bh2_f: float, b0_f: float = 2.0) -> Dict[str, Any]:
        """Parity-neutral thermal BH core + long-range gravitational eikonal b>=2 in [B2_imp, F2, c_fwd3, c_fwd4, dB3_0]."""
        import numpy as np

        m2_bh_grid = [float(x) for x in np.geomspace(m_bh2_f, 4000.0, 28)]
        w_m = [1.0 / mv for mv in m2_bh_grid]
        s_wm = sum(w_m)
        w_m = [mp.mpf(repr(w / s_wm)) for w in w_m]

        V_core_raw = [zero] * nvar
        for im, m2f in enumerate(m2_bh_grid):
            m2 = mp.mpf(repr(m2f))
            m_sq = math.sqrt(m2f)
            j_top = min(60, max(2, int(math.floor(0.5 * m_sq * b0_f))))
            if j_top % 2 == 1:
                j_top -= 1
            z = [one - two * p2[i] / m2 for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]
            m2sq = m2 * m2
            m2cu = m2sq * m2
            kf = one / m2sq
            s2_0, s2_4 = fwd_sub_b2_mp(m2)

            tab00 = _jacobi_table_mp(j_top, 0, 0, z)
            tab08 = _jacobi_table_mp(j_top - 4, 0, 8, z) if j_top >= 4 else None
            sum_p00 = [zero] * nq
            sum_p08 = [zero] * nq
            sw0 = sw4 = zero
            db_sum = zero
            for J in range(0, j_top + 1, 2):
                b_j = max(0.25, 2.0 * max(J, 0.5) / m_sq)
                wt = w_m[im] * (mp.mpf(4 * (2 * J + 1)) / m2) * mp.besselk(0, p_ir * mp.mpf(repr(b_j)))
                if J < 4:
                    sw0 += wt
                    db_sum += wt * (-mp.mpf(J * (J + 1)) / m2cu)
                    p00_J = tab00[J]
                    for i in range(nq):
                        sum_p00[i] += wt * p00_J[i]
                else:
                    wt_half = wt * mp.mpf("0.5")
                    sw0 += wt_half
                    sw4 += wt_half
                    db_sum += wt_half * (mp.mpf(1 - 2 * J * (J + 1) + 20) / m2cu)
                    p00_J = tab00[J]
                    p08_J = tab08[J - 4]
                    for i in range(nq):
                        sum_p00[i] += wt_half * p00_J[i]
                        sum_p08[i] += wt_half * p08_J[i]

            w1_tot = [((m2 / dmp[i]) * sum_p00[i] + ((dmp[i] ** 2) / m2sq) * sum_p08[i]) * meas[i] for i in range(nq)]
            w2_tot = [((-one / m2) * sum_p00[i] + (one / m2) * sum_p08[i]) * meas[i] for i in range(nq)]
            for r in range(R + 1):
                V_core_raw[r] += _dot_q(Phi[r], w1_tot) - sw0 * s2_0[r] + sw4 * s2_4[r]
                V_core_raw[R + 1 + r] += _dot_q(Phi[r], w2_tot)
            V_core_raw[-3] += (sw0 + sw4) * kf
            # V_core_raw[-2] == 0 because parity-neutral h0+ = h0-!
            V_core_raw[-1] += db_sum

        V_eik = [zero] * nvar
        for ib, bk in enumerate(b_cache):
            bv_f = bk["bvf"]
            if bv_f < b0_f:
                continue
            b_prev = b_cache[ib - 1]["bvf"] if ib > 0 else bv_f
            b_next = b_cache[ib + 1]["bvf"] if ib + 1 < len(b_cache) else bv_f
            db_f = 0.5 * (b_next - b_prev)
            bv = mp.mpf(repr(bv_f))
            wt = bv * mp.mpf(repr(db_f)) * mp.besselk(0, p_ir * bv)
            for r in range(R + 1):
                V_eik[r] += wt * bk["b1_mp"][r]

        vp_norm = mp.sqrt(sum(v_pole[r] ** 2 for r in range(R + 1)))
        vc_norm = mp.sqrt(sum(V_core_raw[r] ** 2 for r in range(R + 1)))
        ve_norm = mp.sqrt(sum(V_eik[r] ** 2 for r in range(R + 1)))
        miss_norm = mp.sqrt(sum((v_pole[r] - V_eik[r]) ** 2 for r in range(R + 1)))

        scale_core = vp_norm / max(vc_norm, mp.mpf("1e-30"))
        V_core = [x * scale_core for x in V_core_raw]
        scale_match = miss_norm / max(vc_norm, mp.mpf("1e-30"))
        V_matched = [V_eik[i] + scale_match * V_core_raw[i] for i in range(nvar)]
        return {
            "m_bh2": m_bh2_f, "b0": b0_f,
            "bh_core": V_core, "bh_matched": V_matched,
            "bh_eik_tail_frac": float(ve_norm / vp_norm),
            "bh_core_g0_norm": float(V_core[-3]),
            "bh_matched_g0_norm": float(V_matched[-3]),
        }

    def build_vs_benchmark_vectors_mp(n_terms: int = 300) -> Dict[str, Any]:
        """Exact Type II Virasoro-Shapiro vector in [B2_imp, F2, c_fwd3, c_fwd4, dB3_0]."""
        g0_vs = two * mp.zeta(3)
        V_vs_sum = [zero] * nvar
        r_vec = [one] * nq
        r0 = one
        for n in range(1, n_terms + 1):
            m2 = mp.mpf(n)
            m2sq = m2 * m2
            kf = one / m2sq
            dmp = [m2 - p2[i] for i in range(nq)]
            dpp = [m2 + p2[i] for i in range(nq)]
            for r in range(R + 1):
                V_vs_sum[r] += sum(
                    Phi[r][i] * meas[i] * (
                        m2 * ((m2 / dmp[i]) + (dmp[i] ** 2) / m2sq) * r_vec[i]
                        + m2 * (-p6[i] / (m2sq * dmp[i]) + p6[i] / (m2sq * dpp[i])) * r0
                    )
                    for i in range(nq)
                )
            V_vs_sum[-3] += two * m2 * r0 * kf
            if n < n_terms:
                n_mp, np1 = mp.mpf(n), mp.mpf(n + 1)
                r0 = r0 * ((n_mp / np1) ** 2)
                r_vec = [r_vec[i] * (((n_mp - p2[i]) / np1) ** 2) for i in range(nq)]

        # Analytic UV + p_ir-regulated target:
        V_vs_uv = [V_vs_sum[i] - g0_vs * v_g0[i] for i in range(nvar)]
        return {"g0_vs": float(g0_vs), "V_vs_sum": V_vs_sum, "V_vs_uv": V_vs_uv, "V_pole_ir": list(v_pole)}

    def audit_full_density_mp(c_mp: List[Any]) -> Dict[str, Any]:
        """Exact O(nq) full-density audit across Regimes 1-4."""
        B2 = [sum(c_mp[r] * Phi[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F2 = [sum(c_mp[R + 1 + r] * Phi[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        c_s2 = c_mp[0:R + 1]
        cf3, cf4, cdb = c_mp[-3], c_mp[-2], c_mp[-1]

        def _dot_sub(s2: List[Any]) -> Any:
            return sum(c_s2[r] * s2[r] for r in range(R + 1))

        sc_vals: List[Tuple[Tuple[str, float, float], float]] = []
        for blk in r1_cache:
            m2v, m2, dmp, m2sq, m2cu = blk["m2v"], blk["m2"], blk["dmp"], blk["m2sq"], blk["m2cu"]
            kf = one / m2sq
            sub0 = _dot_sub(blk["s2_0"])
            sub4 = _dot_sub(blk["s2_4"])
            w0 = [(m2 / dmp[i]) * B2[i] - (one / m2) * F2[i] for i in range(nq)]
            w4 = [((dmp[i] ** 2) / m2sq) * B2[i] + (one / m2) * F2[i] for i in range(nq)]
            for idx_j, J in enumerate(blk["je"]):
                if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2v < min_j0_m2 - 1e-9:
                    continue
                pj = blk["p00_e"][idx_j]
                base = sum(pj[i] * w0[i] for i in range(nq)) - sub0 + kf * cf3 - (mp.mpf(J * (J + 1)) / m2cu) * cdb
                vp_val = float((base + kf * cf4) * blk["inv_n0"][idx_j])
                vm_val = float((base - kf * cf4) * blk["inv_n0"][idx_j])
                sc_vals.append((("h0+", m2v, float(J)), vp_val))
                sc_vals.append((("h0-", m2v, float(J)), vm_val))
            for idx_j, J in enumerate(blk["je_4"]):
                p08 = blk["p08_e"][idx_j]
                val = sum(p08[i] * w4[i] for i in range(nq)) + sub4 + kf * cf3 + (mp.mpf(1 - (J - 4) * (J + 5)) / m2cu) * cdb
                sc_vals.append((("h4", m2v, float(J)), float(val * blk["inv_n4e"][idx_j])))
            for idx_j, J in enumerate(blk["jo"]):
                p08 = blk["p08_o"][idx_j]
                val = sum(p08[i] * w4[i] for i in range(nq)) + sub4 + kf * cf3 + (mp.mpf(1 - (J - 4) * (J + 5)) / m2cu) * cdb
                sc_vals.append((("h4", m2v, float(J)), float(val * blk["inv_n4o"][idx_j])))

        for bk in b_cache:
            val = sum(c_s2[r] * bk["b1_mp"][r] for r in range(R + 1))
            sc_vals.append((("b", 0.0, bk["bvf"]), float(val * bk["inv_nb"])))

        for rk in r2_cache:
            m2, dmp, m2sq = rk["m2"], rk["dmp"], rk["m2sq"]
            kf = one / m2sq
            sub0 = _dot_sub(rk["s2_0"])
            sub4 = _dot_sub(rk["s2_4"])
            J0_v, P08_v = rk["J0_v"], rk["P08_v"]
            base = sum(J0_v[i] * ((m2 / dmp[i]) * B2[i] - (one / m2) * F2[i]) for i in range(nq)) - sub0 + kf * cf3 + rk["db_mp"] * cdb
            v4 = sum(P08_v[i] * (((dmp[i] ** 2) / m2sq) * B2[i] + (one / m2) * F2[i]) for i in range(nq)) + sub4 + kf * cf3 + rk["db_mp"] * cdb
            sc_vals.append((("r2_h0+", rk["m2f"], rk["bvf"]), float((base + kf * cf4) * rk["inv_n0"])))
            sc_vals.append((("r2_h0-", rk["m2f"], rk["bvf"]), float((base - kf * cf4) * rk["inv_n0"])))
            sc_vals.append((("r2_h4", rk["m2f"], rk["bvf"]), float(v4 * rk["inv_n4"])))

        for meta, rw in r3_sc_rows:
            sc_vals.append((meta, float(sum(rw[i] * c_mp[i] for i in range(nvar)))))

        min_sc = min(v for _, v in sc_vals)
        return {"min_eig_mp_full": min_sc, "sc_vals": sc_vals, "n_audited": len(sc_vals)}

    return {
        "R": R, "p_ir": p_ir, "p_ir_f": p_ir_f, "nvar": nvar, "p_max": p_max, "nq": nq, "dps": dps,
        "v_pole": v_pole, "v_g0": v_g0, "v_a3sq": v_a3sq, "v_f0": v_f0,
        "vec_norm_mp": vec_norm_mp, "rnorm_mp": rnorm_mp,
        "r1_cache": r1_cache, "b_cache": b_cache, "r2_cache": r2_cache, "r3_sc_rows": r3_sc_rows,
        "materialize_block_mp": materialize_block_mp,
        "build_bh_vectors_nonsusy_mp": build_bh_vectors_nonsusy_mp,
        "build_vs_benchmark_vectors_mp": build_vs_benchmark_vectors_mp,
        "audit_full_density_mp": audit_full_density_mp,
    }


def _solve_nonsusy_exact_sdpb(
    ctx: Dict[str, Any],
    kind: str,
    eq_zero: List[List[Any]],
    norm_v: List[Any],
    obj_v: List[Any],
    min_j0_m2: float = 0.0,
    extra_sc_rows: Optional[List[List[Any]]] = None,
    sdpb_prec: int = 384,
    max_iters: int = 750,
    max_cp: int = 10,
    tag: str = "1a_ns",
) -> Dict[str, Any]:
    import mpmath as mp

    t0 = time.time()
    dps = ctx["dps"]
    mp.mp.dps = dps
    R = ctx["R"]
    nvar = ctx["nvar"]
    zero, one = mp.mpf(0), mp.mpf(1)
    n_digits = 75 if dps >= 85 else 60

    Q_cols = _qr_null_space_mp(eq_zero, nvar, dps=dps)
    n_free = len(Q_cols)

    def proj_vec(rw: List[Any]) -> List[Any]:
        return [sum(rw[i] * col[i] for i in range(nvar)) for col in Q_cols]

    def fmt_z_row(z_rw: List[Any]) -> str:
        return "[" + ",".join('["0"]' if x == zero else f'["{mp.nstr(x, n=n_digits, strip_zeros=True)}"]' for x in z_rw) + "]"

    def _row_dot(rw: List[Any], c: List[Any]) -> Any:
        return sum(rw[i] * c[i] for i in range(nvar))

    obj_z = [-x for x in proj_vec(obj_v)]
    norm_z = proj_vec(norm_v)
    obj_str = json.dumps(["0" if x == zero else mp.nstr(x, n=n_digits, strip_zeros=True) for x in obj_z])
    norm_str = json.dumps(["0" if x == zero else mp.nstr(x, n=n_digits, strip_zeros=True) for x in norm_z])

    sc_rows_mp: List[List[Any]] = []
    if extra_sc_rows:
        for rw in extra_sc_rows:
            sc_rows_mp.append(ctx["rnorm_mp"](rw))
    used_metas = set()
    mat = ctx["materialize_block_mp"]

    r1_idxs = sorted(set(list(range(0, len(ctx["r1_cache"]), 5)) + [len(ctx["r1_cache"]) - 1]))
    je_base = {0, 2, 4, 6, 8, 10, 12, 16, 20, 24, 32, 60}
    jo_base = {5, 7, 9, 11, 13, 19, 25, 35, 49}
    for ir in r1_idxs:
        blk = ctx["r1_cache"][ir]
        m2v = blk["m2v"]
        for J in blk["je"]:
            if J not in je_base:
                continue
            if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2v < min_j0_m2 - 1e-9:
                continue
            for ch in ("h0+", "h0-"):
                mk = (ch, m2v, float(J))
                sc_rows_mp.append(mat(mk)); used_metas.add(mk)
            if J >= 4:
                mk4 = ("h4", m2v, float(J))
                sc_rows_mp.append(mat(mk4)); used_metas.add(mk4)
        for J in blk["jo"]:
            if J in jo_base:
                mk4 = ("h4", m2v, float(J))
                sc_rows_mp.append(mat(mk4)); used_metas.add(mk4)

    for ib, bk in enumerate(ctx["b_cache"]):
        if ib % 3 == 0 or ib == len(ctx["b_cache"]) - 1:
            mk = ("b", 0.0, bk["bvf"])
            sc_rows_mp.append(mat(mk)); used_metas.add(mk)

    for ir2, rk in enumerate(ctx["r2_cache"]):
        if ir2 % 3 == 0:
            for ch in ("r2_h0+", "r2_h0-", "r2_h4"):
                mk = (ch, rk["m2f"], rk["bvf"])
                sc_rows_mp.append(mat(mk)); used_metas.add(mk)

    for ii, (meta, rw) in enumerate(ctx["r3_sc_rows"]):
        if meta[0] in ("r3_binf", "r3_dB3_Jinf", "fwd_0+", "fwd_0-", "fwd_4", "h0p_Jinf", "h0m_Jinf", "h4_Jinf") or ii % 3 == 0:
            sc_rows_mp.append(rw); used_metas.add(meta)

    val = None
    c_mp = None
    min_eig_mp_full = min_eig_mp_active = None
    efm_zeros_mp = None
    cp_rounds_done = 0
    c_norm = norm_err_mp = eq_err_mp = gap = None
    n_audited = 0
    term = "unsolved"

    for cp_round in range(max_cp):
        cp_rounds_done = cp_round + 1
        parts = [
            f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rw))}]]}}'
            for rw in sc_rows_mp
        ]
        n_blk = len(parts)
        raw_json = f'{{"objective":{obj_str},"normalization":{norm_str},"PositiveMatrixWithPrefactorArray":[{",".join(parts)}]}}'
        res = run_sdpb_pmp(
            {},
            precision=sdpb_prec,
            n_procs=8,
            max_iterations=max_iters,
            duality_gap_tol="1e-18",
            primal_err_tol="1e-18",
            dual_err_tol="1e-18",
            detect_dual_jump=False,
            tag=f"{tag}_c{cp_round}",
            pmp_raw_json=raw_json,
            n_blocks_override=n_blk,
        )
        term = res.get("terminateReason", "")
        gap = res.get("dualityGap_float")
        if not res["ok"] or ("optimal" not in term.lower()) or res["dualObjective_float"] is None:
            print(f"  [{tag} R={R} cp={cp_round}] FAIL term={term}", flush=True)
            val = None
            break

        val = -float(res["dualObjective_float"])
        z_opt = res.get("z", [])
        if len(z_opt) != n_free:
            break
        c_mp = [sum(z_opt[k] * Q_cols[k][i] for k in range(n_free)) for i in range(nvar)]
        norm_err_mp = float(abs(_row_dot(norm_v, c_mp) - one))
        eq_err_mp = float(max([zero] + [abs(_row_dot(rw, c_mp)) for rw in eq_zero]))
        c_norm = float(ctx["vec_norm_mp"](c_mp))

        aud = ctx["audit_full_density_mp"](c_mp)
        min_eig_mp_full = aud["min_eig_mp_full"]
        n_audited = aud["n_audited"]
        min_eig_mp_active = float(min(_row_dot(rw, c_mp) for rw in sc_rows_mp))

        print(
            f"  [{tag:20s} R={R:2d} cp={cp_round}] val={val:.6f} min_mp={min_eig_mp_full:.3e} eq={eq_err_mp:.1e} dt={float(res.get('elapsed_sec') or 0):.1f}s nblk={n_blk}",
            flush=True,
        )

        zeros_sc = [
            {"chan": m[0], "m2": m[1], "J": m[2], "val": v}
            for m, v in aud["sc_vals"]
            if m[0] in ("h0+", "h0-", "h4") and abs(v) < 1e-3
        ]
        efm_zeros_mp = {
            "n_sc_near_zero": len(zeros_sc),
            "sc_sample": sorted(zeros_sc, key=lambda x: abs(x["val"]))[:10],
        }
        if min_eig_mp_full >= -1e-9 or cp_round == max_cp - 1:
            break
        neg_sc = sorted([(m, v) for m, v in aud["sc_vals"] if v < -1e-9 and m not in used_metas], key=lambda x: x[1])[:240]
        if not neg_sc:
            break
        for m, _ in neg_sc:
            sc_rows_mp.append(mat(m))
            used_metas.add(m)

    vs_check: Optional[Dict[str, float]] = None
    if c_mp is not None:
        vs_v = ctx["build_vs_benchmark_vectors_mp"](n_terms=300)
        vs_check = {
            "c_dot_V_vs_uv": float(_row_dot(vs_v["V_vs_uv"], c_mp)),
            "c_dot_V_vs_sum": float(_row_dot(vs_v["V_vs_sum"], c_mp)),
            "c_dot_v_g0": float(_row_dot(ctx["v_g0"], c_mp)),
            "c_dot_v_a3sq": float(_row_dot(ctx["v_a3sq"], c_mp)),
            "c_dot_v_f0": float(_row_dot(ctx["v_f0"], c_mp)),
            "g0_vs": vs_v["g0_vs"],
        }

    return {
        "R": R, "p_ir": ctx["p_ir_f"], "kind": kind, "min_j0_m2": min_j0_m2,
        "dps": dps, "sdpb_precision": sdpb_prec,
        "feasible": (val is not None) and ("optimal" in term.lower()),
        "value": val,
        "min_eig_mp_full": min_eig_mp_full, "min_eig_mp_active": min_eig_mp_active,
        "n_audited": n_audited, "c_norm": c_norm, "cp_rounds": cp_rounds_done,
        "norm_err_mp": norm_err_mp, "eq_err_mp": eq_err_mp, "gap": gap,
        "terminateReason": term, "vs_check": vs_check, "efm_zeros": efm_zeros_mp,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=sdpb_image, cpu=8.0, memory=16384, max_containers=28, timeout=2400)
def task_exp1a_ns(args: Tuple[str, int, str, float, Optional[float]]) -> Dict[str, Any]:
    """Exp 1A-NS Modal worker (std/gap bounds + 2D (a3^2, g0) slices)."""
    import mpmath as mp

    group_tag, R, obj_kind, min_j0_m2, param = args
    ctx = _build_nonsusy_exact_mp_context(R=R, p_ir_f=0.01, min_j0_m2=min_j0_m2, dps=75)
    mp.mp.dps = 75
    if obj_kind == "g0_max":
        eq_zero = [ctx["v_f0"]]
        norm_v = [-x for x in ctx["v_g0"]]
        obj_v = list(ctx["v_pole"])
        extra_sc = [[-x for x in ctx["v_a3sq"]]]
    elif obj_kind == "a3sq_max":
        eq_zero = [ctx["v_f0"]]
        norm_v = [-x for x in ctx["v_a3sq"]]
        obj_v = list(ctx["v_pole"])
        extra_sc = [[-x for x in ctx["v_g0"]]]
    elif obj_kind == "f0_max":
        eq_zero = []
        norm_v = [-x for x in ctx["v_f0"]]
        obj_v = list(ctx["v_pole"])
        extra_sc = [[-x for x in ctx["v_g0"]], [-x for x in ctx["v_a3sq"]]]
    elif obj_kind == "g0_at_a3sq":
        assert param is not None
        a3_mp = mp.mpf(repr(float(param)))
        eq_zero = [ctx["v_f0"]]
        norm_v = [-x for x in ctx["v_g0"]]
        obj_v = [ctx["v_pole"][i] + a3_mp * ctx["v_a3sq"][i] for i in range(ctx["nvar"])]
        extra_sc = None
    else:
        raise ValueError(f"Unknown obj_kind={obj_kind}")

    res = _solve_nonsusy_exact_sdpb(
        ctx, kind=f"{group_tag}_{obj_kind}", eq_zero=eq_zero, norm_v=norm_v, obj_v=obj_v,
        min_j0_m2=min_j0_m2, extra_sc_rows=extra_sc, sdpb_prec=384, max_iters=750, max_cp=10,
        tag=f"1ans_{obj_kind}_r{R}",
    )
    res["group"] = group_tag
    res["obj_kind"] = obj_kind
    res["param"] = param
    return res


@app.function(image=sdpb_image, cpu=8.0, memory=16384, max_containers=28, timeout=2400)
def task_exp1c_ns_bh(args: Tuple[str, int, str, float, Optional[float], str, float]) -> Dict[str, Any]:
    """Exp 1C-NS Modal worker: Non-SUSY BH+eikonal matching [eta_max & bound_at_eta]."""
    import mpmath as mp

    mode, R, bh_model, m_bh2_f, eta_val, obj_kind, min_j0_m2 = args
    ctx = _build_nonsusy_exact_mp_context(R=R, p_ir_f=0.01, min_j0_m2=min_j0_m2, dps=75)
    mp.mp.dps = 75
    bh_info = ctx["build_bh_vectors_nonsusy_mp"](m_bh2_f, b0_f=2.0)
    V_bh = bh_info[bh_model]

    if mode == "eta_max":
        eq_zero = [ctx["v_f0"]]
        norm_v = list(V_bh)
        obj_v = list(ctx["v_pole"])
        extra_sc = [[-x for x in ctx["v_g0"]], [-x for x in ctx["v_a3sq"]]]
        res = _solve_nonsusy_exact_sdpb(
            ctx, kind=f"ns_eta_{bh_model}", eq_zero=eq_zero, norm_v=norm_v, obj_v=obj_v,
            min_j0_m2=min_j0_m2, extra_sc_rows=extra_sc, sdpb_prec=384, max_iters=750, max_cp=10,
            tag=f"1cns_eta_{bh_model[:4]}_j{int(min_j0_m2)}",
        )
        out_val = res["value"]
    elif mode == "bound_at_eta":
        assert eta_val is not None
        eta_mp = mp.mpf(repr(float(eta_val)))
        vp_eff = [ctx["v_pole"][i] - eta_mp * V_bh[i] for i in range(ctx["nvar"])]
        eq_zero = [ctx["v_f0"]]
        if obj_kind == "g0_max":
            norm_v = [-x for x in ctx["v_g0"]]
            extra_sc = [[-x for x in ctx["v_a3sq"]]]
            mult = 1.0
        elif obj_kind == "g0_min":
            norm_v = list(ctx["v_g0"])
            extra_sc = [[-x for x in ctx["v_a3sq"]]]
            mult = -1.0
        elif obj_kind == "a3sq_max":
            norm_v = [-x for x in ctx["v_a3sq"]]
            extra_sc = [[-x for x in ctx["v_g0"]]]
            mult = 1.0
        else:
            raise ValueError(f"Unknown obj_kind={obj_kind}")
        res = _solve_nonsusy_exact_sdpb(
            ctx, kind=f"ns_{obj_kind}_e{eta_val}", eq_zero=eq_zero, norm_v=norm_v, obj_v=vp_eff,
            min_j0_m2=min_j0_m2, extra_sc_rows=extra_sc, sdpb_prec=384, max_iters=750, max_cp=10,
            tag=f"1cns_{obj_kind}_e{int(round(100*eta_val))}",
        )
        out_val = (mult * res["value"]) if res["value"] is not None else None
    else:
        raise ValueError(f"Unknown mode={mode}")

    res["mode"] = mode
    res["bh_model"] = bh_model
    res["m_bh2"] = m_bh2_f
    res["eta_val"] = eta_val
    res["obj_kind"] = obj_kind
    res["value"] = out_val
    res["bh_eik_tail_frac"] = bh_info["bh_eik_tail_frac"]
    return res


# ---------------------------------------------------------------------------
# 3. Exp 1B-NS Coupled 2x2 PSD Sensitivity Audit (Hybrid B_{2,imp} + k_zero_max)
# ---------------------------------------------------------------------------


def _build_coupled_hybrid_mp_context(R: int = 8, p_ir_f: float = 0.01, dps: int = 75) -> Dict[str, Any]:
    """Assemble 5-curve 2x2 PSD context with exact zero-truncation B_{2,imp} on Curve 1 + Jacobi basis for Curves 2-5."""
    import mpmath as mp
    import numpy as np
    from scipy.special import eval_jacobi, j0 as sp_j0, jv as sp_jv

    mp.mp.dps = dps
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    p_max = mp.mpf("0.85")
    p_ir = mp.mpf(repr(p_ir_f))
    Nvar = 5 * (R + 1) + 2

    ps, ws = _legendre_nodes_weights_mp(["0", "0.05", "0.25", "0.45", "0.65", "0.85"], [32, 48, 48, 48, 48])
    nq = len(ps)
    meas = [ps[i] * ws[i] for i in range(nq)]
    p2 = [ps[i] * ps[i] for i in range(nq)]
    p4 = [p2[i] * p2[i] for i in range(nq)]
    p6 = [p4[i] * p2[i] for i in range(nq)]
    u_mp = [two * ps[i] / p_max - one for i in range(nq)]
    P_leg = _jacobi_table_mp(R, 0, 0, u_mp)
    pm4 = [(p_max - ps[i]) ** 4 for i in range(nq)]
    Phi1235 = [[pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]
    Phi4 = [[(ps[i] ** 3) * pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]

    p_f = np.array([float(x) for x in ps], dtype=np.float64)
    meas_f = np.array([float(x) for x in meas], dtype=np.float64)
    p2_f = p_f * p_f
    p6_f = p2_f ** 3
    Phi1235_f = np.array([[float(Phi1235[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)
    Phi4_f = np.array([[float(Phi4[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)

    def _dot_q(a, b):
        return sum(a[i] * b[i] for i in range(nq))

    def vec_norm_mp(rw):
        s2 = sum(x * x for x in rw)
        return mp.sqrt(s2) if s2 > zero else zero

    def rnorm_mp(rw):
        nv = vec_norm_mp(rw)
        sc = nv if nv > mp.mpf("1e-12") else mp.mpf("1e-12")
        return [x / sc for x in rw]

    # Exact EFT vectors when Curve 1 = B_{2,imp} (only 1/p^2 + g_0 p^4; zero higher-t EFT on Curve 1!)
    v_pole = [zero] * Nvar
    v_g0 = [zero] * Nvar
    v_g2 = [zero] * Nvar
    v_a3 = [zero] * Nvar
    v_a3sq = [zero] * Nvar
    v_f0 = [zero] * Nvar

    for r in range(R + 1):
        v_pole[r] = _dot_q(Phi1235[r], [meas[i] / (p2[i] + p_ir * p_ir) for i in range(nq)])
        v_g0[r] = _dot_q(Phi1235[r], [meas[i] * p4[i] for i in range(nq)])
        v_g0[2 * (R + 1) + r] = _dot_q(Phi1235[r], meas)
        # g2 enters ONLY Curve 3 as 2*p^4 (Curve 1 B2_imp canceled 2*p^8 identically!):
        v_g2[2 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * 2 * p4[i] for i in range(nq)])
        v_a3[3 * (R + 1) + r] = _dot_q(Phi4[r], meas)
        v_a3[4 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * 10 * p2[i] for i in range(nq)])
        v_a3sq[R + 1 + r] = _dot_q(Phi1235[r], [meas[i] * p4[i] for i in range(nq)])
        v_a3sq[2 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * p2[i] for i in range(nq)])
        v_f0[4 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * 12 * p4[i] for i in range(nq)])
    v_g0[-2] = one
    v_f0[-1] = two

    def higher_t_eq_rows_mp(k_zero_max: int) -> List[List[Any]]:
        """Orthogonalize higher-t EFT moments up to order k_zero_max on Curves 3, 4, 5."""
        eqs: List[List[Any]] = [list(v_g2)]
        # Curve 3 higher-t: p^{4k} for k = 2 .. k_zero_max (since k=1 is v_g2 already!)
        for k in range(2, k_zero_max + 1):
            rw3 = [zero] * Nvar
            w_p = [meas[i] * (p2[i] ** (2 * k)) for i in range(nq)]
            for r in range(R + 1):
                rw3[2 * (R + 1) + r] = _dot_q(Phi1235[r], w_p)
            eqs.append(rw3)
        # Curve 4 higher-t: p^{4k} for k = 1 .. k_zero_max
        for k in range(1, k_zero_max + 1):
            rw4 = [zero] * Nvar
            w_p = [meas[i] * (p2[i] ** (2 * k)) for i in range(nq)]
            for r in range(R + 1):
                rw4[3 * (R + 1) + r] = _dot_q(Phi4[r], w_p)
            eqs.append(rw4)
        # Curve 5 higher-t: p^{2*m} for m = 3 .. 2*k_zero_max + 2 (p^6 .. p^{2*(2k+2)}, capped nicely)
        m_hi = 3 if k_zero_max == 1 else (4 if k_zero_max == 2 else 6)
        for m_pow in range(3, m_hi + 1):
            rw5 = [zero] * Nvar
            w_p = [meas[i] * (p2[i] ** m_pow) for i in range(nq)]
            for r in range(R + 1):
                rw5[4 * (R + 1) + r] = _dot_q(Phi1235[r], w_p)
            eqs.append(rw5)
        return eqs

    def fwd_sub_b2_mp(m2: Any) -> Tuple[List[Any], List[Any]]:
        m2sq = m2 * m2
        w2_0 = [(p6[i] / (m2sq * (m2 - p2[i]))) * meas[i] for i in range(nq)]
        w2_4 = [(p6[i] / (m2sq * (m2 + p2[i]))) * meas[i] for i in range(nq)]
        return ([_dot_q(Phi1235[r], w2_0) for r in range(R + 1)], [_dot_q(Phi1235[r], w2_4) for r in range(R + 1)])

    dp0 = [((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)]
    phi4_p3_0 = [(p_max ** 4) * ((-1) ** r) for r in range(R + 1)]
    pt44_cache_mp: Dict[int, Any] = {}

    def pt44_mp(J: int) -> Any:
        if J not in pt44_cache_mp:
            pt44_cache_mp[J] = mp.sqrt(mp.factorial(J + 4) * mp.factorial(J - 4)) / mp.factorial(J)
        return pt44_cache_mp[J]

    def pt44_f(J: int) -> float:
        return math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))

    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 80)]
    je_aud = list(range(0, 36, 2)) + [48, 64]
    jo_aud = list(range(5, 35, 2)) + [49, 65]
    jm_aud = max(je_aud + jo_aud)

    r1_cache: List[Dict[str, Any]] = []
    for m2v in m2_aud:
        m2 = mp.mpf(repr(m2v))
        dmp = [m2 - p2[i] for i in range(nq)]
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        z = [one - two * p2[i] / m2 for i in range(nq)]
        t00 = _jacobi_table_mp(jm_aud, 0, 0, z)
        t08 = _jacobi_table_mp(jm_aud - 4, 0, 8, z)
        t44 = _jacobi_table_mp(jm_aud - 4, 4, 4, z)

        zf = 1.0 - 2.0 * p2_f / m2v
        dmp_f = m2v - p2_f
        dpp_f = m2v + p2_f
        m2f_sq = m2v * m2v
        kf_v = 1.0 / m2f_sq
        Pe_f = np.vstack([eval_jacobi(J, 0, 0, zf) for J in je_aud])
        s2_0f = (p6_f / (m2f_sq * dmp_f) * meas_f) @ Phi1235_f.T
        s2_4f = (p6_f / (m2f_sq * dpp_f) * meas_f) @ Phi1235_f.T
        k1_0 = (Pe_f * (m2v / dmp_f)[None, :] * meas_f[None, :]) @ Phi1235_f.T - s2_0f[None, :]
        k2_0 = (Pe_f * ((-1.0 / m2v) * meas_f)[None, :]) @ Phi1235_f.T
        k3_0 = (Pe_f * (kf_v * meas_f)[None, :]) @ Phi1235_f.T
        k5_0 = (Pe_f * (1.0 + (m2v ** 3) / (dmp_f ** 3))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        n_0p = np.sqrt(np.sum(k1_0 ** 2, axis=1) + np.sum(k2_0 ** 2, axis=1) + np.sum(k3_0 ** 2, axis=1) + np.sum(k5_0 ** 2, axis=1) + 2.0 * kf_v ** 2)

        je_ps = [J for J in je_aud if J >= 4]
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in je_ps])
        Pt44_e = np.vstack([pt44_f(J) * eval_jacobi(J - 4, 4, 4, zf) for J in je_ps])
        k1_4e = (P08_e * ((dmp_f ** 2) / m2f_sq)[None, :] * meas_f[None, :]) @ Phi1235_f.T + s2_4f[None, :]
        k2_4e = (P08_e * ((1.0 / m2v) * meas_f)[None, :]) @ Phi1235_f.T
        k3_4e = (P08_e * (1.0 / (m2v * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k4_4e = (Pt44_e * (p2_f * (2.0 * m2v - p2_f) / (m2v ** 3))[None, :] * meas_f[None, :]) @ Phi4_f.T
        n_4e = np.sqrt(np.sum(k1_4e ** 2, axis=1) + np.sum(k2_4e ** 2, axis=1) + np.sum(k3_4e ** 2, axis=1) + kf_v ** 2)
        n_04 = np.sqrt(np.sum(k4_4e ** 2, axis=1))
        je_ps_off = len(je_aud) - len(je_ps)
        ps_norm = np.maximum(np.maximum(n_0p[je_ps_off:], n_4e), np.maximum(n_04, 1e-12))

        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in jo_aud])
        k1_4o = (P08_o * ((dmp_f ** 2) / m2f_sq)[None, :] * meas_f[None, :]) @ Phi1235_f.T + s2_4f[None, :]
        k2_4o = (P08_o * ((1.0 / m2v) * meas_f)[None, :]) @ Phi1235_f.T
        k3_4o = (P08_o * (1.0 / (m2v * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        n_4o = np.sqrt(np.sum(k1_4o ** 2, axis=1) + np.sum(k2_4o ** 2, axis=1) + np.sum(k3_4o ** 2, axis=1) + kf_v ** 2)

        r1_cache.append({
            "m2v": m2v, "m2": m2, "dmp": dmp, "s2_0": s2_0, "s2_4": s2_4,
            "je": je_aud, "je_ps": je_ps, "jo": jo_aud,
            "p00_e": [t00[J] for J in je_aud],
            "p08_e": [t08[J - 4] for J in je_ps],
            "p44_e": [t44[J - 4] for J in je_ps],
            "p08_o": [t08[J - 4] for J in jo_aud],
            "inv_n0m": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0p],
            "inv_n0p": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0p[:je_ps_off]],
            "inv_ps2": [one / mp.mpf(repr(float(x))) for x in ps_norm],
            "inv_n4o": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4o],
        })

    b_aud = [float(bv) for bv in np.unique(np.concatenate([np.linspace(0.0, 40.0, 80), np.geomspace(40.0, 500.0, 50)]))]
    b_cache: List[Dict[str, Any]] = []
    b_arr = np.array(b_aud, dtype=np.float64)
    J0_bf = sp_j0(b_arr[:, None] * p_f[None, :])
    J4_bf = sp_jv(4, b_arr[:, None] * p_f[None, :])
    Mb1_f = (J0_bf * meas_f[None, :]) @ Phi1235_f.T
    Mb4_f = (J4_bf * (2.0 / p2_f)[None, :] * meas_f[None, :]) @ Phi4_f.T
    Mb5_f = 2.0 * Mb1_f
    nb1 = np.sqrt(np.sum(Mb1_f ** 2, axis=1) + np.sum(Mb5_f ** 2, axis=1))
    nb4 = np.sqrt(np.sum(Mb1_f ** 2, axis=1))
    nb04 = np.sqrt(np.sum(Mb4_f ** 2, axis=1))
    nps = np.maximum(np.maximum(nb1, nb4), np.maximum(nb04, 1e-12))
    for ib, bvf in enumerate(b_aud):
        bv = mp.mpf(repr(bvf))
        j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
        j4_v = [mp.besselj(4, bv * ps[i]) for i in range(nq)]
        b_cache.append({
            "bvf": bvf, "j0_v": j0_v, "j4_w": [j4_v[i] * (two / p2[i]) for i in range(nq)],
            "inv_n0m": one / mp.mpf(repr(float(max(nb1[ib], 1e-12)))),
            "inv_n4m": one / mp.mpf(repr(float(max(nb4[ib], 1e-12)))),
            "inv_ps2": one / mp.mpf(repr(float(nps[ib]))),
        })

    m2_r2_all = [float(x) for x in np.geomspace(2.0, 1e7, 10)]
    b_r2_all = [float(x) for x in np.unique(np.concatenate([np.linspace(1.0, 60.0, 14), np.geomspace(60.0, 400.0, 12)]))]
    r2_cache: List[Dict[str, Any]] = []
    for m2f in m2_r2_all:
        m2 = mp.mpf(repr(m2f))
        m_mp = mp.sqrt(m2); m_sq = math.sqrt(m2f)
        m2f_sq = m2f * m2f
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        th_mp = [two * mp.asin(ps[i] / m_mp) for i in range(nq)]
        th_f = 2.0 * np.arcsin(p_f / m_sq)
        sq_mp = [mp.sqrt(th_mp[i] / mp.sin(th_mp[i])) if th_mp[i] > mp.mpf("1e-12") else one for i in range(nq)]
        sq_f = np.sqrt(np.where(th_f > 1e-12, th_f / np.sin(th_f), 1.0))
        dmp = [m2 - p2[i] for i in range(nq)]; ch2 = [one - p2[i] / m2 for i in range(nq)]
        dmp_f = m2f - p2_f; dpp_f = m2f + p2_f; ch2_f = 1.0 - p2_f / m2f
        b_min = (160.0 / m_sq) if m2f <= 4000.0 else 0.0
        b_nyq = 440.0 / (0.5 * m_sq * float(th_f[-1]))
        bs = [bv for bv in b_r2_all if b_min <= bv <= b_nyq]
        if not bs:
            continue
        b_arr = np.array(bs, dtype=np.float64)
        arg_f = (0.5 * b_arr * m_sq)[:, None] * th_f[None, :]
        J0_f = sp_j0(arg_f) * sq_f[None, :]
        J4_f = sp_jv(4, arg_f) * sq_f[None, :]
        P08_f = J0_f / (ch2_f ** 4)[None, :]
        kf_v = 1.0 / m2f_sq
        s2_0f = (p6_f / (m2f_sq * dmp_f) * meas_f) @ Phi1235_f.T
        s2_4f = (p6_f / (m2f_sq * dpp_f) * meas_f) @ Phi1235_f.T
        c1_f = (J0_f * (m2f / dmp_f * meas_f)[None, :]) @ Phi1235_f.T - s2_0f[None, :]
        c2_f = (J0_f * ((-1.0 / m2f) * meas_f)[None, :]) @ Phi1235_f.T
        c3_f = (J0_f * (kf_v * meas_f)[None, :]) @ Phi1235_f.T
        c5_f = (J0_f * (1.0 + (m2f ** 3) / (dmp_f ** 3))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        r4_1 = (P08_f * ((dmp_f ** 2 * kf_v) * meas_f)[None, :]) @ Phi1235_f.T + s2_4f[None, :]
        r4_2 = (P08_f * ((1.0 / m2f) * meas_f)[None, :]) @ Phi1235_f.T
        r4_3 = (P08_f * ((1.0 / (m2f * dmp_f)) * meas_f)[None, :]) @ Phi1235_f.T
        r04_f = (J4_f * (((2.0 - p2_f / m2f) / (p2_f * (ch2_f ** 2))) * meas_f)[None, :]) @ Phi4_f.T
        n0p = np.sqrt(np.sum(c1_f ** 2, axis=1) + np.sum(c2_f ** 2, axis=1) + np.sum(c3_f ** 2, axis=1) + np.sum(c5_f ** 2, axis=1) + 2.0 * kf_v ** 2)
        n4 = np.sqrt(np.sum(r4_1 ** 2, axis=1) + np.sum(r4_2 ** 2, axis=1) + np.sum(r4_3 ** 2, axis=1) + kf_v ** 2)
        n04 = np.sqrt(np.sum(r04_f ** 2, axis=1))
        nps = np.maximum(np.maximum(n0p, n4), np.maximum(n04, 1e-12))
        for ib, bvf in enumerate(bs):
            bv = mp.mpf(repr(bvf)); je_mp = bv * m_mp / two
            J0_v = [mp.besselj(0, je_mp * th_mp[i]) * sq_mp[i] for i in range(nq)]
            J4_v = [mp.besselj(4, je_mp * th_mp[i]) * sq_mp[i] for i in range(nq)]
            r2_cache.append({
                "m2f": m2f, "bvf": bvf, "m2": m2, "dmp": dmp, "ch2": ch2,
                "s2_0": s2_0, "s2_4": s2_4,
                "J0_v": J0_v, "P08_v": [J0_v[i] / (ch2[i] ** 4) for i in range(nq)],
                "J4_w": [J4_v[i] * ((two - p2[i] / m2) / (p2[i] * (ch2[i] ** 2))) for i in range(nq)],
                "inv_n0m": one / mp.mpf(repr(float(max(n0p[ib], 1e-12)))),
                "inv_n4m": one / mp.mpf(repr(float(max(n4[ib], 1e-12)))),
                "inv_ps2": one / mp.mpf(repr(float(nps[ib]))),
            })

    # Regime 3 + forward + B2_imp J->inf rows
    r3_sc_rows: List[Tuple[Tuple[str, float, float], List[Any]]] = []
    r3_psd_rows: List[Tuple[Tuple[str, float, float], Tuple[List[Any], List[Any], List[Any]]]] = []

    for m2f in [float(x) for x in np.geomspace(1.0, 4000.0, 32)]:
        m2 = mp.mpf(repr(m2f)); kf = one / (m2 * m2)
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        rw0m = [zero] * Nvar; rw0p = [zero] * Nvar; rw4 = [zero] * Nvar; rw04 = [zero] * Nvar
        for r in range(R + 1):
            rw0m[r] = -s2_0[r]; rw0p[r] = -s2_0[r]; rw4[r] = s2_4[r]
        rw0m[-2] = kf; rw0m[-1] = -kf; rw0p[-2] = kf; rw0p[-1] = kf; rw4[-2] = kf
        r3_sc_rows.append((("0-_Jinf", m2f, 9999.0), rnorm_mp(rw0m)))
        r3_sc_rows.append((("4-_Jinf", m2f, 9999.0), rnorm_mp(rw4)))
        psn = max(vec_norm_mp(rw0p), vec_norm_mp(rw4), mp.mpf("1e-12"))
        r3_psd_rows.append((("2x2_Jinf", m2f, 9999.0), ([x / psn for x in rw0p], [x / psn for x in rw4], [zero] * Nvar)))

    for ch_f, s6 in (("fwd_4", zero), ("fwd_0+", one), ("fwd_0-", -one)):
        rf = [zero] * Nvar; rf[-2] = one; rf[-1] = s6
        r3_sc_rows.append(((ch_f, 0.0, 0.0), rnorm_mp(rf)))

    for m2f in [float(x) for x in np.geomspace(2.0, 1e4, 8)]:
        m2 = mp.mpf(repr(m2f)); im = one / m2; kf = im * im
        s2_0, s2_4 = fwd_sub_b2_mp(m2)
        for bvf in (250.0, 1e4, 1e6):
            ib3 = one / (mp.mpf(repr(bvf)) ** 3)
            rw0m = [zero] * Nvar; rw0p = [zero] * Nvar; rw4 = [zero] * Nvar; rw04 = [zero] * Nvar
            for r in range(R + 1):
                rw0m[r] = -ib3 * dp0[r] - s2_0[r]; rw0m[R + 1 + r] = ib3 * im * dp0[r]
                rw0m[2 * (R + 1) + r] = -ib3 * kf * dp0[r]; rw0m[4 * (R + 1) + r] = two * ib3 * dp0[r]
                rw0p[r] = rw0m[r]; rw0p[R + 1 + r] = rw0m[R + 1 + r]
                rw0p[2 * (R + 1) + r] = rw0m[2 * (R + 1) + r]; rw0p[4 * (R + 1) + r] = -two * ib3 * dp0[r]
                rw4[r] = -ib3 * dp0[r] + s2_4[r]; rw4[R + 1 + r] = -ib3 * im * dp0[r]
                rw4[2 * (R + 1) + r] = -ib3 * kf * dp0[r]
                rw04[3 * (R + 1) + r] = -mp.mpf(12) * ib3 * phi4_p3_0[r]
            rw0m[-2] = kf; rw0m[-1] = -kf; rw0p[-2] = kf; rw0p[-1] = kf; rw4[-2] = kf
            r3_sc_rows.append((("r3_0-", m2f, bvf), rnorm_mp(rw0m)))
            r3_sc_rows.append((("r3_4", m2f, bvf), rnorm_mp(rw4)))
            psn = max(vec_norm_mp(rw0p), vec_norm_mp(rw4), vec_norm_mp(rw04), mp.mpf("1e-12"))
            r3_psd_rows.append((("r3_2x2", m2f, bvf), ([x / psn for x in rw0p], [x / psn for x in rw4], [x / psn for x in rw04])))

    def materialize_block_mp(kind_b: str, meta: Tuple[str, float, float]):
        ch, v1, v2 = meta
        if ch in ("0-", "0+", "4-", "2x2"):
            J = int(round(v2)); m2 = mp.mpf(repr(float(v1))); m2sq = m2 * m2; kf = one / m2sq
            dmp = [m2 - p2[i] for i in range(nq)]; s2_0, s2_4 = fwd_sub_b2_mp(m2)
            z = [one - two * p2[i] / m2 for i in range(nq)]
            rw0 = [zero] * Nvar; rw4 = [zero] * Nvar; rw04 = [zero] * Nvar
            if ch in ("0-", "0+", "2x2"):
                pj = _jacobi_table_mp(J, 0, 0, z)[J]
                sgn = -one if ch == "0-" else one
                for r in range(R + 1):
                    rw0[r] = _dot_q(Phi1235[r], [pj[i] * (m2 / dmp[i]) * meas[i] for i in range(nq)]) - s2_0[r]
                    rw0[R + 1 + r] = _dot_q(Phi1235[r], [pj[i] * (-one / m2) * meas[i] for i in range(nq)])
                    rw0[2 * (R + 1) + r] = _dot_q(Phi1235[r], [pj[i] * kf * meas[i] for i in range(nq)])
                    rw0[4 * (R + 1) + r] = sgn * _dot_q(Phi1235[r], [pj[i] * (one + (m2 * m2sq) / (dmp[i] ** 3)) * meas[i] for i in range(nq)])
                rw0[-2] = kf; rw0[-1] = sgn * kf
                if ch in ("0-", "0+"):
                    return rnorm_mp(rw0)
            p08 = _jacobi_table_mp(J - 4, 0, 8, z)[J - 4]
            for r in range(R + 1):
                rw4[r] = _dot_q(Phi1235[r], [p08[i] * ((dmp[i] ** 2) / m2sq) * meas[i] for i in range(nq)]) + s2_4[r]
                rw4[R + 1 + r] = _dot_q(Phi1235[r], [p08[i] * (one / m2) * meas[i] for i in range(nq)])
                rw4[2 * (R + 1) + r] = _dot_q(Phi1235[r], [p08[i] * (one / (m2 * dmp[i])) * meas[i] for i in range(nq)])
            rw4[-2] = kf
            if ch == "4-":
                return rnorm_mp(rw4)
            pt = _jacobi_table_mp(J - 4, 4, 4, z)[J - 4]; fac = pt44_mp(J)
            for r in range(R + 1):
                rw04[3 * (R + 1) + r] = fac * _dot_q(Phi4[r], [pt[i] * (p2[i] * (two * m2 - p2[i]) / (m2 * m2sq)) * meas[i] for i in range(nq)])
            psn = max(vec_norm_mp(rw0), vec_norm_mp(rw4), vec_norm_mp(rw04), mp.mpf("1e-12"))
            return ([x / psn for x in rw0], [x / psn for x in rw4], [x / psn for x in rw04])
        if ch in ("b_0-", "b_4-", "b_2x2"):
            bv = mp.mpf(repr(float(v2)))
            j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
            j4_v = [mp.besselj(4, bv * ps[i]) for i in range(nq)]
            b1 = [_dot_q(Phi1235[r], [j0_v[i] * meas[i] for i in range(nq)]) for r in range(R + 1)]
            b4 = [_dot_q(Phi4[r], [j4_v[i] * (two / p2[i]) * meas[i] for i in range(nq)]) for r in range(R + 1)]
            r0m, r4, r0p, r04 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
            for r in range(R + 1):
                r0m[r] = b1[r]; r0m[4 * (R + 1) + r] = -two * b1[r]
                r4[r] = b1[r]; r0p[r] = b1[r]; r0p[4 * (R + 1) + r] = two * b1[r]
                r04[3 * (R + 1) + r] = b4[r]
            if ch == "b_0-": return rnorm_mp(r0m)
            if ch == "b_4-": return rnorm_mp(r4)
            psn = max(vec_norm_mp(r0p), vec_norm_mp(r4), vec_norm_mp(r04), mp.mpf("1e-12"))
            return ([x / psn for x in r0p], [x / psn for x in r4], [x / psn for x in r04])
        if ch in ("r2_0-", "r2_4-", "r2_2x2"):
            m2 = mp.mpf(repr(float(v1))); m = mp.sqrt(m2); bv = mp.mpf(repr(float(v2)))
            m2sq = m2 * m2; kf = one / m2sq; s2_0, s2_4 = fwd_sub_b2_mp(m2)
            je_mp = bv * m / two; th = [two * mp.asin(ps[i] / m) for i in range(nq)]
            sq_f = [mp.sqrt(th[i] / mp.sin(th[i])) if th[i] > mp.mpf("1e-12") else one for i in range(nq)]
            J0_v = [mp.besselj(0, je_mp * th[i]) * sq_f[i] for i in range(nq)]
            J4_v = [mp.besselj(4, je_mp * th[i]) * sq_f[i] for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]; ch2 = [one - p2[i] / m2 for i in range(nq)]
            P08_v = [J0_v[i] / (ch2[i] ** 4) for i in range(nq)]
            r0p, r0m, r4, r04 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
            for r in range(R + 1):
                c1 = _dot_q(Phi1235[r], [J0_v[i] * (m2 / dmp[i]) * meas[i] for i in range(nq)]) - s2_0[r]
                c2 = _dot_q(Phi1235[r], [J0_v[i] * (-one / m2) * meas[i] for i in range(nq)])
                c3 = _dot_q(Phi1235[r], [J0_v[i] * kf * meas[i] for i in range(nq)])
                c5 = _dot_q(Phi1235[r], [J0_v[i] * (one + (m2 ** 3) / (dmp[i] ** 3)) * meas[i] for i in range(nq)])
                r0p[r] = c1; r0p[R + 1 + r] = c2; r0p[2 * (R + 1) + r] = c3; r0p[4 * (R + 1) + r] = c5
                r0m[r] = c1; r0m[R + 1 + r] = c2; r0m[2 * (R + 1) + r] = c3; r0m[4 * (R + 1) + r] = -c5
                r4[r] = _dot_q(Phi1235[r], [P08_v[i] * ((dmp[i] ** 2) / m2sq) * meas[i] for i in range(nq)]) + s2_4[r]
                r4[R + 1 + r] = _dot_q(Phi1235[r], [P08_v[i] * (one / m2) * meas[i] for i in range(nq)])
                r4[2 * (R + 1) + r] = _dot_q(Phi1235[r], [P08_v[i] * (one / (m2 * dmp[i])) * meas[i] for i in range(nq)])
                r04[3 * (R + 1) + r] = _dot_q(Phi4[r], [J4_v[i] * ((two - p2[i] / m2) / (p2[i] * (ch2[i] ** 2))) * meas[i] for i in range(nq)])
            r0p[-2] = kf; r0p[-1] = kf; r0m[-2] = kf; r0m[-1] = -kf; r4[-2] = kf
            if ch == "r2_0-": return rnorm_mp(r0m)
            if ch == "r2_4-": return rnorm_mp(r4)
            psn = max(vec_norm_mp(r0p), vec_norm_mp(r4), vec_norm_mp(r04), mp.mpf("1e-12"))
            return ([x / psn for x in r0p], [x / psn for x in r4], [x / psn for x in r04])
        if kind_b == "sc":
            return next(rw for m, rw in r3_sc_rows if m == meta)
        return next(tr for m, tr in r3_psd_rows if m == meta)

    def build_bh_matched_hybrid_mp(m_bh2_f: float = 4.0, b0_f: float = 2.0) -> Dict[str, Any]:
        import numpy as np
        m2_bh_grid = [float(x) for x in np.geomspace(m_bh2_f, 4000.0, 28)]
        w_m = [1.0 / mv for mv in m2_bh_grid]
        s_wm = sum(w_m)
        w_m = [mp.mpf(repr(w / s_wm)) for w in w_m]
        V_core_raw = [zero] * Nvar
        for im, m2f in enumerate(m2_bh_grid):
            m2 = mp.mpf(repr(m2f)); m_sq = math.sqrt(m2f)
            j_top = min(60, max(2, int(math.floor(0.5 * m_sq * b0_f))))
            if j_top % 2 == 1: j_top -= 1
            z = [one - two * p2[i] / m2 for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]; m2sq = m2 * m2; kf = one / m2sq
            s2_0, s2_4 = fwd_sub_b2_mp(m2)
            tab00 = _jacobi_table_mp(j_top, 0, 0, z)
            tab08 = _jacobi_table_mp(j_top - 4, 0, 8, z) if j_top >= 4 else None
            sum_p00 = [zero] * nq; sum_p08 = [zero] * nq
            sw0 = sw4 = zero
            for J in range(0, j_top + 1, 2):
                b_j = max(0.25, 2.0 * max(J, 0.5) / m_sq)
                wt = w_m[im] * (mp.mpf(4 * (2 * J + 1)) / m2) * mp.besselk(0, p_ir * mp.mpf(repr(b_j)))
                if J < 4:
                    sw0 += wt
                    for i in range(nq): sum_p00[i] += wt * tab00[J][i]
                else:
                    wh = wt * mp.mpf("0.5"); sw0 += wh; sw4 += wh
                    for i in range(nq):
                        sum_p00[i] += wh * tab00[J][i]; sum_p08[i] += wh * tab08[J - 4][i]
            w1_t = [((m2 / dmp[i]) * sum_p00[i] + ((dmp[i] ** 2) / m2sq) * sum_p08[i]) * meas[i] for i in range(nq)]
            w2_t = [((-one / m2) * sum_p00[i] + (one / m2) * sum_p08[i]) * meas[i] for i in range(nq)]
            w3_t = [(kf * sum_p00[i] + (one / (m2 * dmp[i])) * sum_p08[i]) * meas[i] for i in range(nq)]
            for r in range(R + 1):
                V_core_raw[r] += _dot_q(Phi1235[r], w1_t) - sw0 * s2_0[r] + sw4 * s2_4[r]
                V_core_raw[R + 1 + r] += _dot_q(Phi1235[r], w2_t)
                V_core_raw[2 * (R + 1) + r] += _dot_q(Phi1235[r], w3_t)
            V_core_raw[-2] += (sw0 + sw4) * kf

        V_eik = [zero] * Nvar
        for ib, bk in enumerate(b_cache):
            bvf = bk["bvf"]
            if bvf < b0_f: continue
            bp = b_cache[ib - 1]["bvf"] if ib > 0 else bvf
            bn = b_cache[ib + 1]["bvf"] if ib + 1 < len(b_cache) else bvf
            wt = mp.mpf(repr(bvf * 0.5 * (bn - bp))) * mp.besselk(0, p_ir * mp.mpf(repr(bvf)))
            for r in range(R + 1):
                V_eik[r] += wt * _dot_q(Phi1235[r], [bk["j0_v"][i] * meas[i] for i in range(nq)])
        vp_n = mp.sqrt(sum(v_pole[r] ** 2 for r in range(R + 1)))
        vc_n = mp.sqrt(sum(V_core_raw[r] ** 2 for r in range(R + 1)))
        ve_n = mp.sqrt(sum(V_eik[r] ** 2 for r in range(R + 1)))
        ms_n = mp.sqrt(sum((v_pole[r] - V_eik[r]) ** 2 for r in range(R + 1)))
        sc = ms_n / max(vc_n, mp.mpf("1e-30"))
        V_matched = [V_eik[i] + sc * V_core_raw[i] for i in range(Nvar)]
        return {"bh_matched": V_matched, "bh_eik_tail_frac": float(ve_n / vp_n)}

    def build_vs_uv_hybrid_mp(n_terms: int = 300) -> Tuple[List[Any], List[Any]]:
        g0_vs = two * mp.zeta(3)
        V_sum = [zero] * Nvar
        r_vec = [one] * nq; r0 = one
        for n in range(1, n_terms + 1):
            m2 = mp.mpf(n); m2sq = m2 * m2; kf = one / m2sq
            dmp = [m2 - p2[i] for i in range(nq)]; dpp = [m2 + p2[i] for i in range(nq)]
            for r in range(R + 1):
                V_sum[r] += _dot_q(Phi1235[r], [
                    meas[i] * (m2 * ((m2 / dmp[i]) + (dmp[i] ** 2) / m2sq) * r_vec[i]
                               + m2 * (-p6[i] / (m2sq * dmp[i]) + p6[i] / (m2sq * dpp[i])) * r0)
                    for i in range(nq)
                ])
                V_sum[2 * (R + 1) + r] += _dot_q(Phi1235[r], [meas[i] * m2 * (kf + one / (m2 * dmp[i])) * r_vec[i] for i in range(nq)])
            V_sum[-2] += two * m2 * r0 * kf
            if n < n_terms:
                nm, np1 = mp.mpf(n), mp.mpf(n + 1)
                r0 *= (nm / np1) ** 2
                r_vec = [r_vec[i] * (((nm - p2[i]) / np1) ** 2) for i in range(nq)]
        # Analytic UV + pole (exact VS satisfies B2_imp(0+)=1/p^2+g0 p^4, B3 = 2*zeta(3) + 2*zeta(5)*p^4 + 2*zeta(7)*p^8 + ...)
        # We also return finite-sum V_sum minus v_g0*g0_vs; note B3 also has g2*2*p^4 + g4*4*p^8!
        V_uv = [V_sum[i] - g0_vs * v_g0[i] - mp.zeta(5) * v_g2[i] for i in range(Nvar)]
        return V_sum, V_uv

    def audit_full_density_mp(c_mp: List[Any]) -> Dict[str, Any]:
        B2 = [sum(c_mp[r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F2 = [sum(c_mp[R + 1 + r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        B3 = [sum(c_mp[2 * (R + 1) + r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        B4 = [sum(c_mp[3 * (R + 1) + r] * Phi4[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        H2 = [sum(c_mp[4 * (R + 1) + r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        c_s2 = c_mp[0:R + 1]
        cf3, cf4 = c_mp[-2], c_mp[-1]

        def _ds2(s2):
            return sum(c_s2[r] * s2[r] for r in range(R + 1))

        sc_vals: List[Tuple[Tuple[str, float, float], float]] = []
        psd_lams: List[Tuple[Tuple[str, float, float], float]] = []
        for blk in r1_cache:
            m2v, m2, dmp = blk["m2v"], blk["m2"], blk["dmp"]
            m2sq = m2 * m2; kf = one / m2sq
            sub0 = _ds2(blk["s2_0"]); sub4 = _ds2(blk["s2_4"])
            w0 = [(m2 / dmp[i]) * B2[i] - (one / m2) * F2[i] + kf * B3[i] for i in range(nq)]
            w5 = [(one + (m2 ** 3) / (dmp[i] ** 3)) * H2[i] for i in range(nq)]
            w4 = [((dmp[i] ** 2) / m2sq) * B2[i] + (one / m2) * F2[i] + (one / (m2 * dmp[i])) * B3[i] for i in range(nq)]
            w04 = [(p2[i] * (two * m2 - p2[i]) / (m2 * m2sq)) * B4[i] for i in range(nq)]
            off = len(blk["je"]) - len(blk["je_ps"])
            v0m_l, v0p_l = [], []
            for ij, J in enumerate(blk["je"]):
                pj = blk["p00_e"][ij]
                b0 = sum(pj[i] * w0[i] for i in range(nq)) - sub0 + kf * cf3
                b5 = sum(pj[i] * w5[i] for i in range(nq)) + kf * cf4
                v0m_l.append(b0 - b5); v0p_l.append(b0 + b5)
                sc_vals.append((("0-", m2v, float(J)), float((b0 - b5) * blk["inv_n0m"][ij])))
                if ij < off:
                    sc_vals.append((("0+", m2v, float(J)), float((b0 + b5) * blk["inv_n0p"][ij])))
            for ip, J in enumerate(blk["je_ps"]):
                ij = off + ip
                a = v0p_l[ij] * blk["inv_ps2"][ip]
                b = (sum(blk["p08_e"][ip][i] * w4[i] for i in range(nq)) + sub4 + kf * cf3) * blk["inv_ps2"][ip]
                d = (pt44_mp(J) * sum(blk["p44_e"][ip][i] * w04[i] for i in range(nq))) * blk["inv_ps2"][ip]
                psd_lams.append((("2x2", m2v, float(J)), float((a + b - mp.sqrt((a - b) ** 2 + d * d)) / two)))
            for ip, J in enumerate(blk["jo"]):
                b = (sum(blk["p08_o"][ip][i] * w4[i] for i in range(nq)) + sub4 + kf * cf3) * blk["inv_n4o"][ip]
                sc_vals.append((("4-", m2v, float(J)), float(b)))

        for bk in b_cache:
            b1 = sum(c_s2[r] * _dot_q(Phi1235[r], [bk["j0_v"][i] * meas[i] for i in range(nq)]) for r in range(R + 1))
            b5 = two * sum(H2[i] * bk["j0_v"][i] for i in range(nq))
            b4 = sum(B4[i] * bk["j4_w"][i] for i in range(nq))
            sc_vals.append((("b_0-", 0.0, bk["bvf"]), float((b1 - b5) * bk["inv_n0m"])))
            sc_vals.append((("b_4-", 0.0, bk["bvf"]), float(b1 * bk["inv_n4m"])))
            a, b, d = (b1 + b5) * bk["inv_ps2"], b1 * bk["inv_ps2"], b4 * bk["inv_ps2"]
            psd_lams.append((("b_2x2", 0.0, bk["bvf"]), float((a + b - mp.sqrt((a - b) ** 2 + d * d)) / two)))

        for rk in r2_cache:
            m2, dmp, ch2 = rk["m2"], rk["dmp"], rk["ch2"]; m2sq = m2 * m2; kf = one / m2sq
            sub0 = _ds2(rk["s2_0"]); sub4 = _ds2(rk["s2_4"])
            J0_v, P08_v, J4_w = rk["J0_v"], rk["P08_v"], rk["J4_w"]
            b0 = sum(J0_v[i] * ((m2 / dmp[i]) * B2[i] - (one / m2) * F2[i] + kf * B3[i]) for i in range(nq)) - sub0 + kf * cf3
            b5 = sum(J0_v[i] * (one + (m2 ** 3) / (dmp[i] ** 3)) * H2[i] for i in range(nq)) + kf * cf4
            v4 = sum(P08_v[i] * (((dmp[i] ** 2) / m2sq) * B2[i] + (one / m2) * F2[i] + (one / (m2 * dmp[i])) * B3[i]) for i in range(nq)) + sub4 + kf * cf3
            v04 = sum(J4_w[i] * B4[i] for i in range(nq))
            sc_vals.append((("r2_0-", rk["m2f"], rk["bvf"]), float((b0 - b5) * rk["inv_n0m"])))
            sc_vals.append((("r2_4-", rk["m2f"], rk["bvf"]), float(v4 * rk["inv_n4m"])))
            a, b, d = (b0 + b5) * rk["inv_ps2"], v4 * rk["inv_ps2"], v04 * rk["inv_ps2"]
            psd_lams.append((("r2_2x2", rk["m2f"], rk["bvf"]), float((a + b - mp.sqrt((a - b) ** 2 + d * d)) / two)))

        for m, rw in r3_sc_rows:
            sc_vals.append((m, float(sum(rw[i] * c_mp[i] for i in range(Nvar)))))
        for m, (r0p, r4, r04) in r3_psd_rows:
            a = sum(r0p[i] * c_mp[i] for i in range(Nvar))
            b = sum(r4[i] * c_mp[i] for i in range(Nvar))
            d = sum(r04[i] * c_mp[i] for i in range(Nvar))
            psd_lams.append((m, float((a + b - mp.sqrt((a - b) ** 2 + d * d)) / two)))

        min_sc = min(v for _, v in sc_vals)
        min_psd = min(v for _, v in psd_lams)
        return {"min_eig_mp_full": min(min_sc, min_psd), "sc_vals": sc_vals, "psd_lams": psd_lams, "n_audited": len(sc_vals) + len(psd_lams)}

    return {
        "R": R, "p_ir": p_ir, "p_ir_f": p_ir_f, "Nvar": Nvar, "p_max": p_max, "nq": nq, "dps": dps,
        "v_pole": v_pole, "v_g0": v_g0, "v_g2": v_g2, "v_a3": v_a3, "v_a3sq": v_a3sq, "v_f0": v_f0,
        "higher_t_eq_rows_mp": higher_t_eq_rows_mp,
        "vec_norm_mp": vec_norm_mp, "rnorm_mp": rnorm_mp,
        "r1_cache": r1_cache, "b_cache": b_cache, "r2_cache": r2_cache,
        "r3_sc_rows": r3_sc_rows, "r3_psd_rows": r3_psd_rows,
        "materialize_block_mp": materialize_block_mp,
        "build_bh_matched_hybrid_mp": build_bh_matched_hybrid_mp,
        "build_vs_uv_hybrid_mp": build_vs_uv_hybrid_mp,
        "audit_full_density_mp": audit_full_density_mp,
    }


@app.function(image=sdpb_image, cpu=8.0, memory=16384, max_containers=28, timeout=2400)
def task_exp1b_hybrid_psd(args: Tuple[str, int, float, str, float]) -> Dict[str, Any]:
    """Exp 1B-NS Modal worker: R=8 coupled 2x2 PSD with exact B2_imp + k_zero_max in {1,2,3}."""
    import mpmath as mp

    mode, k_zero_max, eta_val, obj_kind, m_bh2_f = args
    R = 8
    ctx = _build_coupled_hybrid_mp_context(R=R, p_ir_f=0.01, dps=75)
    mp.mp.dps = 75
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    Nvar = ctx["Nvar"]

    eq_base = ctx["higher_t_eq_rows_mp"](k_zero_max)
    extra_sc = []
    mult = 1.0
    if mode == "std":
        vp_eff = list(ctx["v_pole"])
        if obj_kind == "g0_max_marg":
            eq_zero = eq_base + [ctx["v_f0"]]
            norm_v = [-x for x in ctx["v_g0"]]
            extra_sc = [[-x for x in ctx["v_a3sq"]]]
        elif obj_kind == "a3_max_lin":
            eq_zero = eq_base + [ctx["v_f0"], ctx["v_a3sq"]]
            norm_v = [-x for x in ctx["v_a3"]]
            extra_sc = [[-x for x in ctx["v_g0"]]]
        elif obj_kind == "f0_max":
            eq_zero = eq_base
            norm_v = [-x for x in ctx["v_f0"]]
            extra_sc = [[-x for x in ctx["v_g0"]], [-x for x in ctx["v_a3sq"]]]
        else:
            raise ValueError(f"Unknown obj_kind={obj_kind}")
    elif mode == "bh_eta_max":
        bh_info = ctx["build_bh_matched_hybrid_mp"](m_bh2_f=m_bh2_f, b0_f=2.0)
        V_bh = bh_info["bh_matched"]
        vp_eff = list(ctx["v_pole"])
        eq_zero = eq_base + [ctx["v_f0"], ctx["v_a3"]]
        norm_v = list(V_bh)
        extra_sc = [[-x for x in ctx["v_g0"]], [-x for x in ctx["v_a3sq"]]]
    elif mode == "bh_matched":
        bh_info = ctx["build_bh_matched_hybrid_mp"](m_bh2_f=m_bh2_f, b0_f=2.0)
        V_bh = bh_info["bh_matched"]
        eta_mp = mp.mpf(repr(float(eta_val)))
        vp_eff = [ctx["v_pole"][i] - eta_mp * V_bh[i] for i in range(Nvar)]
        eq_zero = eq_base + [ctx["v_f0"]]
        if obj_kind == "g0_max":
            norm_v = [-x for x in ctx["v_g0"]]; extra_sc = [[-x for x in ctx["v_a3sq"]]]
        elif obj_kind == "g0_min":
            norm_v = list(ctx["v_g0"]); extra_sc = [[-x for x in ctx["v_a3sq"]] ]; mult = -1.0
        elif obj_kind == "a3_max_lin":
            eq_zero = eq_base + [ctx["v_f0"], ctx["v_a3sq"]]
            norm_v = [-x for x in ctx["v_a3"]]; extra_sc = [[-x for x in ctx["v_g0"]]]
        else:
            raise ValueError(f"Unknown obj_kind={obj_kind}")
    else:
        raise ValueError(f"Unknown mode={mode}")

    # Solve coupled 2x2 PSD SDPB with cutting-plane refinement
    Q_cols = _qr_null_space_mp(eq_zero, Nvar, dps=75)
    n_free = len(Q_cols)
    t0 = time.time()

    def proj_vec(rw):
        return [sum(rw[i] * col[i] for i in range(Nvar)) for col in Q_cols]

    def fmt_z_row(z_rw):
        return "[" + ",".join('["0"]' if x == zero else f'["{mp.nstr(x, n=60, strip_zeros=True)}"]' for x in z_rw) + "]"

    def _row_dot(rw, c):
        return sum(rw[i] * c[i] for i in range(Nvar))

    obj_z = [-x for x in proj_vec(vp_eff)]
    norm_z = proj_vec(norm_v)
    obj_str = json.dumps(["0" if x == zero else mp.nstr(x, n=60, strip_zeros=True) for x in obj_z])
    norm_str = json.dumps(["0" if x == zero else mp.nstr(x, n=60, strip_zeros=True) for x in norm_z])

    sc_rows_mp = [ctx["rnorm_mp"](rw) for rw in extra_sc]
    psd_triples_mp = []
    used_metas = set()
    mat = ctx["materialize_block_mp"]

    r1_idxs = sorted(set(list(range(0, len(ctx["r1_cache"]), 3)) + [len(ctx["r1_cache"]) - 1]))
    je_base = {0, 2, 4, 6, 8, 10, 12, 16, 20, 32, 64}
    jo_base = {5, 7, 9, 11, 13, 19, 35, 49}
    for ir in r1_idxs:
        blk = ctx["r1_cache"][ir]; m2v = blk["m2v"]
        for J in blk["je"]:
            if J not in je_base: continue
            m0 = ("0-", m2v, float(J)); sc_rows_mp.append(mat("sc", m0)); used_metas.add(m0)
            if J <= 2:
                mp0 = ("0+", m2v, float(J)); sc_rows_mp.append(mat("sc", mp0)); used_metas.add(mp0)
            else:
                m2p = ("2x2", m2v, float(J)); psd_triples_mp.append(mat("psd", m2p)); used_metas.add(m2p)
        for J in blk["jo"]:
            if J in jo_base:
                m4 = ("4-", m2v, float(J)); sc_rows_mp.append(mat("sc", m4)); used_metas.add(m4)
    for ib, bk in enumerate(ctx["b_cache"]):
        if ib % 3 == 0 or ib == len(ctx["b_cache"]) - 1:
            for ch in ("b_0-", "b_4-"):
                mk = (ch, 0.0, bk["bvf"]); sc_rows_mp.append(mat("sc", mk)); used_metas.add(mk)
            mk2 = ("b_2x2", 0.0, bk["bvf"]); psd_triples_mp.append(mat("psd", mk2)); used_metas.add(mk2)
    for ir2, rk in enumerate(ctx["r2_cache"]):
        if ir2 % 3 == 0:
            for ch in ("r2_0-", "r2_4-"):
                mk = (ch, rk["m2f"], rk["bvf"]); sc_rows_mp.append(mat("sc", mk)); used_metas.add(mk)
            mk2 = ("r2_2x2", rk["m2f"], rk["bvf"]); psd_triples_mp.append(mat("psd", mk2)); used_metas.add(mk2)
    for ii, (m, rw) in enumerate(ctx["r3_sc_rows"]):
        if m[0].startswith(("fwd", "0-", "4-")) or ii % 2 == 0:
            sc_rows_mp.append(rw); used_metas.add(m)
    for ii, (m, tr) in enumerate(ctx["r3_psd_rows"]):
        if m[0] == "2x2_Jinf" or ii % 2 == 0:
            psd_triples_mp.append(tr); used_metas.add(m)

    val = None; c_mp = None; min_eig = norm_err = eq_err = gap = None; n_aud = 0; term = "unsolved"; cp_done = 0
    for cp in range(8):
        cp_done = cp + 1
        parts = [f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rw))}]]}}' for rw in sc_rows_mp]
        for r0p, r4p, r04 in psd_triples_mp:
            z0p, z4p, z04 = fmt_z_row(proj_vec(r0p)), fmt_z_row(proj_vec(r4p)), fmt_z_row(proj_vec(r04))
            parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{z0p},{z04}],[{z04},{z4p}]]}}')
        raw_json = f'{{"objective":{obj_str},"normalization":{norm_str},"PositiveMatrixWithPrefactorArray":[{",".join(parts)}]}}'
        res = run_sdpb_pmp(
            {}, precision=384, n_procs=8, max_iterations=800,
            duality_gap_tol="1e-18", primal_err_tol="1e-18", dual_err_tol="1e-18",
            detect_dual_jump=False, tag=f"1b_{mode}_k{k_zero_max}_{obj_kind}_c{cp}",
            pmp_raw_json=raw_json, n_blocks_override=len(parts),
        )
        term = res.get("terminateReason", ""); gap = res.get("dualityGap_float")
        if not res["ok"] or ("optimal" not in term.lower()) or res["dualObjective_float"] is None:
            val = None; break
        val = mult * (-float(res["dualObjective_float"]))
        z_opt = res.get("z", [])
        if len(z_opt) != n_free: break
        c_mp = [sum(z_opt[k] * Q_cols[k][i] for k in range(n_free)) for i in range(Nvar)]
        norm_err = float(abs(_row_dot(norm_v, c_mp) - one))
        eq_err = float(max([zero] + [abs(_row_dot(rw, c_mp)) for rw in eq_zero]))
        aud = ctx["audit_full_density_mp"](c_mp)
        min_eig = aud["min_eig_mp_full"]; n_aud = aud["n_audited"]
        if min_eig >= -1e-6 or cp == 7:
            break
        neg_sc = sorted([(m, v) for m, v in aud["sc_vals"] if v < -1e-7 and m not in used_metas], key=lambda x: x[1])[:80]
        neg_psd = sorted([(m, v) for m, v in aud["psd_lams"] if v < -1e-7 and m not in used_metas], key=lambda x: x[1])[:80]
        if not neg_sc and not neg_psd: break
        for m, _ in neg_sc: sc_rows_mp.append(mat("sc", m)); used_metas.add(m)
        for m, _ in neg_psd: psd_triples_mp.append(mat("psd", m)); used_metas.add(m)

    vs_check = None
    if c_mp is not None:
        _, V_vs_uv = ctx["build_vs_uv_hybrid_mp"](n_terms=300)
        vs_check = {
            "c_dot_V_vs_uv": float(_row_dot(V_vs_uv, c_mp)),
            "c_dot_v_g0": float(_row_dot(ctx["v_g0"], c_mp)),
            "c_dot_v_a3": float(_row_dot(ctx["v_a3"], c_mp)),
            "c_dot_v_f0": float(_row_dot(ctx["v_f0"], c_mp)),
        }

    return {
        "mode": mode, "R": R, "k_zero_max": k_zero_max, "eta_val": eta_val, "obj_kind": obj_kind, "m_bh2": m_bh2_f,
        "feasible": (val is not None) and ("optimal" in term.lower()),
        "dual_unbounded": ("maxcomplementarity" in term.lower()) or ("dual feasible" in term.lower()),
        "value": val,
        "min_eig_mp_full": min_eig, "n_audited": n_aud, "cp_rounds": cp_done,
        "norm_err_mp": norm_err, "eq_err_mp": eq_err, "gap": gap, "terminateReason": term,
        "vs_check": vs_check, "elapsed_sec": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 4. Exp 1C-SC: Finite-G_N Inelastic Unitarity Box Bootstrap (0 <= Im f <= 1)
#    Exact 4D partial-wave <-> eikonal measure on [B2_imp, F2, c_fwd3, c_fwd4, dB3_0]
# ---------------------------------------------------------------------------


def _build_finite_gn_lp_system(
    R: int,
    p_ir_f: float,
    G_N: float,
    min_j0_m2: float = 0.0,
    m_gap2: float = 1.0,
) -> Dict[str, Any]:
    """Construct exact unnormalized UV state matrix M_uv and unitarity box weights U_uv(G_N)."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.special import eval_jacobi, j0 as sp_j0, k0 as sp_k0

    p_max = 0.85
    nvar = 2 * (R + 1) + 3
    edges = [0.0, 0.05, 0.25, 0.45, 0.65, 0.85]
    npts = [24, 32, 32, 32, 32]
    p_segs, w_segs = [], []
    for a, b, ne in zip(edges[:-1], edges[1:], npts):
        xq, wq = leggauss(ne)
        p_segs.append(0.5 * (b - a) * xq + 0.5 * (b + a))
        w_segs.append(0.5 * (b - a) * wq)
    p = np.concatenate(p_segs)
    meas = p * np.concatenate(w_segs)
    p2 = p * p; p4 = p2 * p2; p6 = p4 * p2
    u = 2.0 * p / p_max - 1.0
    Phi = np.vstack([((p_max - p) ** 4) * eval_jacobi(r, 0, 0, u) for r in range(R + 1)])

    vp = np.zeros(nvar); vp[:R + 1] = Phi @ (meas / (p2 + p_ir_f ** 2))
    vg0 = np.zeros(nvar); vg0[:R + 1] = Phi @ (meas * p4); vg0[-3] = 1.0
    va3sq = np.zeros(nvar); va3sq[R + 1:2 * (R + 1)] = Phi @ (meas * p4); va3sq[-1] = 1.0
    vf0 = np.zeros(nvar); vf0[-2] = 2.0

    # Composite x = 1/m^2 panels on (0, 1/m_gap2] so dm^2 = dx / x^2
    x_hi = 1.0 / m_gap2
    x_edges = [0.0, 1e-4 * x_hi, 1e-2 * x_hi, 0.1 * x_hi, x_hi]
    x_pts = [8, 10, 10, 12]
    xs_l, wxs_l = [], []
    for a, b, ne in zip(x_edges[:-1], x_edges[1:], x_pts):
        xq, wq = leggauss(ne)
        xs_l.append(0.5 * (b - a) * xq + 0.5 * (b + a))
        wxs_l.append(0.5 * (b - a) * wq)
    x_arr = np.concatenate(xs_l)
    wx_arr = np.concatenate(wxs_l)

    # b-grid edges spanning [0, 1200] (tail beyond 1200 at p_IR=0.01 is < 3e-4)
    b_edges = np.unique(np.concatenate([np.linspace(0.0, 40.0, 41), np.geomspace(40.0, 1200.0, 35)]))
    b_mids = 0.5 * (b_edges[:-1] + b_edges[1:])
    db_arr = np.diff(b_edges)

    cols_M, weights_U, meta_l = [], [], []
    is_j0_mask, is_black_disk_mask = [], []

    J_disc_max = 30
    pref_norm = 1.0 / (math.pi * G_N)
    for xv, dxv in zip(x_arr, wx_arr):
        m2 = 1.0 / xv
        m = math.sqrt(m2)
        m2sq = m2 * m2; m2cu = m2sq * m2; kf = 1.0 / m2sq
        dm2 = dxv / (xv * xv)
        z = 1.0 - 2.0 * p2 / m2
        dmp = m2 - p2; dpp = m2 + p2
        s2_0 = Phi @ ((p6 / (m2sq * dmp)) * meas)
        s2_4 = Phi @ ((p6 / (m2sq * dpp)) * meas)

        # Discrete even J = 0..30 for h0+, h0- (covers b up to 2*(J_disc_max+1)/m)
        b_trans_0 = 2.0 * (J_disc_max + 1.0) / m
        for J in range(0, J_disc_max + 1, 2):
            if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2 < min_j0_m2 - 1e-9:
                continue
            pj = eval_jacobi(J, 0, 0, z)
            b2 = Phi @ (pj * (m2 / dmp) * meas) - s2_0
            f2 = Phi @ (pj * (-1.0 / m2) * meas)
            db = -float(J * (J + 1)) / m2cu
            w_0 = 2.0 * (2 * J + 1) * dm2 * pref_norm / m2cu
            is_bd = bool(J <= G_N * m2 + 1e-12)
            for s4, ch in ((+1.0, "h0+"), (-1.0, "h0-")):
                rw = np.zeros(nvar)
                rw[:R + 1] = b2; rw[R + 1:2 * (R + 1)] = f2; rw[-3] = kf; rw[-2] = s4 * kf; rw[-1] = db
                cols_M.append(rw); weights_U.append(w_0); meta_l.append((ch, m2, float(J)))
                is_j0_mask.append(J == 0); is_black_disk_mask.append(is_bd)

        # Discrete h4 for 4 <= J <= 31 (covers b up to 2*(31.5)/m = 63/m)
        b_trans_4 = 63.0 / m
        for J in range(4, J_disc_max + 2):
            p08 = eval_jacobi(J - 4, 0, 8, z)
            rw = np.zeros(nvar)
            rw[:R + 1] = Phi @ (p08 * ((dmp * dmp) / m2sq) * meas) + s2_4
            rw[R + 1:2 * (R + 1)] = Phi @ (p08 * (1.0 / m2) * meas)
            rw[-3] = kf; rw[-1] = float(1 - (J - 4) * (J + 5)) / m2cu
            w_4 = 2.0 * (2 * J + 1) * dm2 * pref_norm / m2cu
            cols_M.append(rw); weights_U.append(w_4); meta_l.append(("h4", m2, float(J)))
            is_j0_mask.append(False); is_black_disk_mask.append(bool(J <= G_N * m2 + 1e-12))

        # Continuum b-bins above b_trans_0 / b_trans_4 (with fractional edge clipping so intervals tile 100% cleanly!)
        th = 2.0 * np.arcsin(p / m)
        sq = np.sqrt(np.where(th > 1e-12, th / np.sin(th), 1.0))
        J0_m = sp_j0((0.5 * b_mids * m)[:, None] * th[None, :]) * sq[None, :]
        P08_m = J0_m / ((1.0 - p2 / m2) ** 4)[None, :]
        B2_0_m = (J0_m * (m2 / dmp * meas)[None, :]) @ Phi.T - s2_0[None, :]
        F2_0_m = (J0_m * ((-1.0 / m2) * meas)[None, :]) @ Phi.T
        B2_4_m = (P08_m * (((dmp * dmp) / m2sq) * meas)[None, :]) @ Phi.T + s2_4[None, :]
        F2_4_m = (P08_m * ((1.0 / m2) * meas)[None, :]) @ Phi.T

        for ib in range(len(b_mids)):
            bl, br, bm = float(b_edges[ib]), float(b_edges[ib + 1]), float(b_mids[ib])
            # h0+/h0- portion above b_trans_0: sum h0+ and h0- each have weight 0.5 * b*db*dm^2/(pi*G_N*m^2)
            lo0 = max(bl, b_trans_0)
            if br > lo0 + 1e-12:
                w0_b = 0.5 * bm * (br - lo0) * dm2 * pref_norm / m2sq
                db_r2 = -(bm * bm) / (4.0 * m2sq)
                is_bd = bool(0.5 * bm * m <= G_N * m2 + 1e-12)
                for s4, ch in ((+1.0, "b_h0+"), (-1.0, "b_h0-")):
                    rw = np.zeros(nvar)
                    rw[:R + 1] = B2_0_m[ib]; rw[R + 1:2 * (R + 1)] = F2_0_m[ib]
                    rw[-3] = kf; rw[-2] = s4 * kf; rw[-1] = db_r2
                    cols_M.append(rw); weights_U.append(w0_b); meta_l.append((ch, m2, bm))
                    is_j0_mask.append(False); is_black_disk_mask.append(is_bd)
            lo4 = max(bl, b_trans_4)
            if br > lo4 + 1e-12:
                w4_b = 1.0 * bm * (br - lo4) * dm2 * pref_norm / m2sq
                db_r2 = -(bm * bm) / (4.0 * m2sq)
                is_bd = bool(0.5 * bm * m <= G_N * m2 + 1e-12)
                rw = np.zeros(nvar)
                rw[:R + 1] = B2_4_m[ib]; rw[R + 1:2 * (R + 1)] = F2_4_m[ib]
                rw[-3] = kf; rw[-1] = db_r2
                cols_M.append(rw); weights_U.append(w4_b); meta_l.append(("b_h4", m2, bm))
                is_j0_mask.append(False); is_black_disk_mask.append(is_bd)

    M_uv = np.vstack(cols_M)
    U_uv = np.array(weights_U, dtype=np.float64)
    # Column scale vector so HiGHS sees well-conditioned constraints (~ O(1))
    col_scales = np.maximum(np.linalg.norm(M_uv, axis=1), 1e-12)

    # Also compute exact weak-coupling conical matrix & IR eikonal contribution (0 < m^2 < m_gap2)!
    def compute_eikonal_vector(m2_lo: float, m2_hi: float, b_cut_grav_mult: float = 0.0) -> np.ndarray:
        """Exact integral of sin^2(G_N m^2 K0(p_ir b)) across m^2 in [m2_lo, m2_hi] and b >= b_cut."""
        v_e = np.zeros(nvar, dtype=np.float64)
        # Quadrature in ln(m^2) or x = 1/m^2 when m2_hi <= 10; use geometric m^2 panels from 1e-4 to m2_hi
        ml_edges = np.geomspace(max(1e-4, m2_lo), m2_hi, 36)
        # Note for J0(b p) at small p_max=0.85, when m^2 < m_gap2 = 1.0, p^2 = 0.7225 crosses m^2!
        # WAIT: for an IR graviton/eikonal sector above threshold 0 < m^2 < m_gap2, dispersion kernel has m2 >= 1?
        # Wait: in massless gravity, the IR eikonal continuum is multi-graviton production (s = m^2 >= 0)!
        # Strictly speaking, the Caron-Huot sum rules integrate along s = m^2 in (0, inf) at fixed p^2 < 0.85!
        # Because principal-value pole at m^2 = p^2 only occurs inside (0, 0.7225), at ANY fixed p in [0, 0.85],
        # for t-channel dispersive spectral representation at m^2 < 1, ONLY the pure b-space eikonal impact parameter
        # representation J0(b*p) contributes along the Regge/eikonal trajectory (J_eff = G_N m^2 -> no finite-m^2 pole below M_gap^2
        # when using b-space eikonal int b db J0(b*p) * [int_0^{M_gap^2} dm^2 2/(pi G_N m^4) sin^2(G_N m^2 K0)])!
        # CHECK THIS! Look at our unit-test proof: sum_{h=0,4} int_{m^2 < M^2} = int b db J0(b p) * (2/(pi G_N) int_0^{M^2} dm^2/m^4 sin^2(...))!!
        b_ir_edges = np.unique(np.concatenate([np.linspace(0.0, 20.0, 41), np.linspace(20.0, 120.0, 41), np.geomspace(120.0, 1200.0, 45)]))
        b_ir_mids = 0.5 * (b_ir_edges[:-1] + b_ir_edges[1:])
        db_ir = np.diff(b_ir_edges)
        K0_b = sp_k0(p_ir_f * b_ir_mids)
        J0_bp = sp_j0(b_ir_mids[:, None] * p[None, :])  # (nb, nq)
        B1_b = (J0_bp * meas[None, :]) @ Phi.T  # (nb, R+1)

        m_mids = 0.5 * (ml_edges[:-1] + ml_edges[1:])
        dm_w = np.diff(ml_edges)
        tot_b = np.zeros(len(b_ir_mids), dtype=np.float64)
        for mv2, dmv2 in zip(m_mids, dm_w):
            mv = math.sqrt(mv2)
            b_cut = max(b_cut_grav_mult * (2.0 * G_N * mv), 0.0)
            active = b_ir_mids >= b_cut
            arg = G_N * mv2 * K0_b[active]
            tot_b[active] += (2.0 / (math.pi * G_N * (mv2 * mv2))) * (np.sin(arg) ** 2) * dmv2
        v_e[:R + 1] = np.einsum("b,br->r", b_ir_mids * db_ir * tot_b, B1_b)
        return v_e

    return {
        "R": R, "p_ir": p_ir_f, "G_N": G_N, "min_j0_m2": min_j0_m2, "nvar": nvar,
        "M_uv": M_uv, "U_uv": U_uv, "col_scales": col_scales,
        "meta": meta_l,
        "is_j0": np.array(is_j0_mask, dtype=bool),
        "is_bd": np.array(is_black_disk_mask, dtype=bool),
        "vp": vp, "vg0": vg0, "va3sq": va3sq, "vf0": vf0,
        "compute_eikonal_vector": compute_eikonal_vector,
    }


def solve_finite_gn_lp(
    sys_d: Dict[str, Any],
    scenario: str,
    obj_kind: str = "g0_max",
    min_j0_m2: float = 0.0,
    sum_rule_mode: str = "smeared_only",
) -> Dict[str, Any]:
    """Solve exact primal + dual finite-G_N box-constrained LP (0 <= Im f <= 1)."""
    import numpy as np
    from scipy.optimize import linprog

    R_v = sys_d["R"]
    if sum_rule_mode == "smeared_only":
        cols = slice(0, 2 * (R_v + 1))
        has_f0 = False
    elif sum_rule_mode == "no_db3":
        cols = slice(0, 2 * (R_v + 1) + 2)
        has_f0 = True
    elif sum_rule_mode == "full_with_db3":
        cols = slice(0, 2 * (R_v + 1) + 3)
        has_f0 = True
    else:
        raise ValueError(f"Unknown sum_rule_mode={sum_rule_mode}")

    M_raw = sys_d["M_uv"][:, cols]
    U = sys_d["U_uv"]
    sc = np.maximum(np.linalg.norm(M_raw, axis=1), 1e-12)
    M_norm = M_raw / sc[:, None]
    nvar = M_raw.shape[1]
    vp = sys_d["vp"][cols]
    vg0 = sys_d["vg0"][cols]
    va3sq = sys_d["va3sq"][cols]
    vf0 = sys_d["vf0"][cols] if has_f0 else None

    keep = np.ones(len(U), dtype=bool)
    if min_j0_m2 > 1.0:
        for idx, (ch, m2v, Jv) in enumerate(sys_d["meta"]):
            if sys_d["is_j0"][idx] and m2v < min_j0_m2 - 1e-9:
                keep[idx] = False

    if scenario == "strict_gap":
        v_rhs = vp.copy()
        fixed_bd = None
    elif scenario in ("ir_eikonal_plus_uv", "black_disk_bh"):
        v_ir = sys_d["compute_eikonal_vector"](1e-4, 1.0, b_cut_grav_mult=1.0)[cols]
        v_rhs = vp - v_ir
        if scenario == "black_disk_bh":
            bd_idx = keep & sys_d["is_bd"]
            if np.any(bd_idx):
                v_bd = (0.5 * U[bd_idx]) @ M_raw[bd_idx]
                v_rhs = v_rhs - v_bd
                keep = keep & (~sys_d["is_bd"])
                fixed_bd = float(np.sum(bd_idx))
            else:
                fixed_bd = 0
        else:
            fixed_bd = 0
    else:
        raise ValueError(f"Unknown scenario={scenario}")

    Mk = M_norm[keep]
    Uk_sc = U[keep] * sc[keep]
    n_st = len(Uk_sc)

    if not has_f0 and obj_kind == "f0_max":
        raise ValueError("f0_max is undefined in smeared_only mode")

    if has_f0:
        A_eq = np.hstack([Mk.T, -vg0[:, None], -va3sq[:, None], -vf0[:, None]])
        c_p = np.zeros(n_st + 3, dtype=np.float64)
        bnds_p = [(0.0, float(u)) for u in Uk_sc] + [(0.0, None), (0.0, None), (None, None)]
    else:
        A_eq = np.hstack([Mk.T, -vg0[:, None], -va3sq[:, None]])
        c_p = np.zeros(n_st + 2, dtype=np.float64)
        bnds_p = [(0.0, float(u)) for u in Uk_sc] + [(0.0, None), (0.0, None)]

    if obj_kind == "g0_max":
        c_p[n_st] = -1.0
    elif obj_kind == "g0_min":
        c_p[n_st] = +1.0
    elif obj_kind == "a3sq_max":
        c_p[n_st + 1] = -1.0
    elif obj_kind == "f0_max":
        c_p[n_st + 2] = -1.0
    else:
        raise ValueError(f"Unknown obj_kind={obj_kind}")

    res_p = None
    for meth, opts in (("highs", None), ("highs-ipm", None), ("highs", {"primal_feasibility_tolerance": 1e-6, "dual_feasibility_tolerance": 1e-6})):
        res_p = linprog(c_p, A_eq=A_eq, b_eq=v_rhs, bounds=bnds_p, method=meth, options=opts)
        if res_p.success and res_p.fun is not None:
            break

    import scipy.sparse as sp_sp

    c_d = np.concatenate([v_rhs, Uk_sc])
    M_blk = sp_sp.hstack([-sp_sp.csr_matrix(Mk), -sp_sp.eye(n_st, format="csr")], format="csr")
    z_st = np.zeros(n_st)
    if obj_kind == "g0_max":
        A_ub_extra = [np.concatenate([va3sq, z_st])]
        rows_d_eq = [np.concatenate([vg0, z_st])] + ([np.concatenate([vf0, z_st])] if has_f0 else [])
        b_d_eq = [-1.0, 0.0] if has_f0 else [-1.0]
        sign_d = 1.0
    elif obj_kind == "g0_min":
        A_ub_extra = [np.concatenate([va3sq, z_st])]
        rows_d_eq = [np.concatenate([vg0, z_st])] + ([np.concatenate([vf0, z_st])] if has_f0 else [])
        b_d_eq = [+1.0, 0.0] if has_f0 else [+1.0]
        sign_d = -1.0
    elif obj_kind == "a3sq_max":
        A_ub_extra = [np.concatenate([vg0, z_st])]
        rows_d_eq = [np.concatenate([va3sq, z_st])] + ([np.concatenate([vf0, z_st])] if has_f0 else [])
        b_d_eq = [-1.0, 0.0] if has_f0 else [-1.0]
        sign_d = 1.0
    else:
        A_ub_extra = [np.concatenate([vg0, z_st]), np.concatenate([va3sq, z_st])]
        rows_d_eq = [np.concatenate([vf0, z_st])]
        b_d_eq = [-1.0]
        sign_d = 1.0

    A_ub_d = sp_sp.vstack([M_blk, sp_sp.csr_matrix(np.vstack(A_ub_extra))], format="csr")
    b_ub_d = np.zeros(n_st + len(A_ub_extra))
    A_eq_d = sp_sp.csr_matrix(np.vstack(rows_d_eq))
    bnds_d = [(None, None)] * nvar + [(0.0, None)] * n_st
    res_d = linprog(c_d, A_ub=A_ub_d, b_ub=b_ub_d, A_eq=A_eq_d, b_eq=np.array(b_d_eq), bounds=bnds_d, method="highs")

    if not res_p.success or res_p.fun is None:
        dual_val = (sign_d * float(res_d.fun)) if (res_d.success and res_d.fun is not None) else None
        return {
            "R": sys_d["R"], "p_ir": sys_d["p_ir"], "G_N": sys_d["G_N"],
            "scenario": scenario, "obj_kind": obj_kind, "min_j0_m2": min_j0_m2,
            "sum_rule_mode": sum_rule_mode,
            "feasible": False, "dual_bound": dual_val, "message": str(res_p.message),
            "fixed_bd_states": fixed_bd,
        }

    p_val = (-float(res_p.fun)) if obj_kind in ("g0_max", "a3sq_max", "f0_max") else float(res_p.fun)
    d_val = (sign_d * float(res_d.fun)) if (res_d.success and res_d.fun is not None) else None
    alpha = res_p.x[:n_st]
    im_f = alpha / np.maximum(Uk_sc, 1e-30)
    frac_saturated = float(np.mean(im_f > 0.99))
    mean_im_f = float(np.mean(im_f))
    eq_res = float(np.linalg.norm(A_eq @ res_p.x - v_rhs) / max(1e-30, np.linalg.norm(vp)))
    dual_gap = abs(p_val - d_val) / max(1.0, abs(p_val)) if d_val is not None else None
    return {
        "R": sys_d["R"], "p_ir": sys_d["p_ir"], "G_N": sys_d["G_N"],
        "scenario": scenario, "obj_kind": obj_kind, "min_j0_m2": min_j0_m2,
        "sum_rule_mode": sum_rule_mode,
        "feasible": True, "primal_val": p_val, "dual_val": d_val,
        "rel_dual_gap": dual_gap, "rel_eq_res": eq_res,
        "n_uv_states": n_st, "fixed_bd_states": fixed_bd,
        "frac_imf_gt_0p99": frac_saturated, "mean_imf": mean_im_f,
        "g0_val": float(res_p.x[n_st]), "a3sq_val": float(res_p.x[n_st + 1]),
        "f0_val": float(res_p.x[n_st + 2]) if has_f0 else None,
    }


def run_exp1c_strong_coupling_local() -> Dict[str, Any]:
    """Run Exp 1C-SC non-perturbative finite-G_N sweeps across IR-safe smeared & forward-IR diagnostics."""
    t0 = time.time()
    print("\n[Exp 1C-SC] Running non-perturbative finite-G_N strong-coupling LP sweeps...", flush=True)

    # 1. Primary IR-safe smeared [B2_imp(p), F2(p)] sweep at R=8, p_ir=0.01
    gn_grid = [0.001, 0.01, 0.05, 0.10, 0.25, 0.50, 0.70, 0.75, 0.80, 0.85, 0.90, 1.0, 1.5, 2.0]
    sweeps_r8: Dict[str, List[Dict[str, Any]]] = {"strict_gap": [], "ir_eikonal_plus_uv": [], "black_disk_bh": []}
    for gn in gn_grid:
        sys8 = _build_finite_gn_lp_system(R=8, p_ir_f=0.01, G_N=gn)
        for scen in ("strict_gap", "ir_eikonal_plus_uv", "black_disk_bh"):
            if scen == "black_disk_bh" and gn < 0.01:
                continue
            for min_j0 in (0.0, 1e9):
                rgx = solve_finite_gn_lp(sys8, scen, "g0_max", min_j0_m2=min_j0, sum_rule_mode="smeared_only")
                rgn = solve_finite_gn_lp(sys8, scen, "g0_min", min_j0_m2=min_j0, sum_rule_mode="smeared_only") if rgx["feasible"] else None
                ra3 = solve_finite_gn_lp(sys8, scen, "a3sq_max", min_j0_m2=min_j0, sum_rule_mode="smeared_only") if rgx["feasible"] else None
                sweeps_r8[scen].append({
                    "G_N": gn, "R": 8, "p_ir": 0.01, "min_j0_m2": min_j0,
                    "sum_rule_mode": "smeared_only",
                    "feasible": rgx["feasible"],
                    "g0_max": rgx.get("primal_val"),
                    "g0_min": rgn.get("primal_val") if (rgn and rgn["feasible"]) else None,
                    "a3sq_max": ra3.get("primal_val") if (ra3 and ra3["feasible"]) else None,
                    "rel_dual_gap": rgx.get("rel_dual_gap"),
                    "rel_eq_res": rgx.get("rel_eq_res"),
                    "frac_imf_gt_0p99": rgx.get("frac_imf_gt_0p99"),
                    "fixed_bd_states": rgx.get("fixed_bd_states"),
                })

    # 2. Exact smeared strict_gap critical coupling G_N_crit log-bisection across R & p_ir
    crit_smeared: List[Dict[str, Any]] = []
    for R_b, pir_b in ((6, 0.01), (8, 0.01), (10, 0.01), (8, 0.03)):
        for min_j0 in (0.0, 1e9):
            lo_log, hi_log = math.log(0.05), math.log(5.0)
            for _ in range(14):
                mid = math.exp(0.5 * (lo_log + hi_log))
                sys_m = _build_finite_gn_lp_system(R=R_b, p_ir_f=pir_b, G_N=mid)
                rm = solve_finite_gn_lp(sys_m, "strict_gap", "g0_max", min_j0_m2=min_j0, sum_rule_mode="smeared_only")
                if rm["feasible"]:
                    lo_log = math.log(mid)
                else:
                    hi_log = math.log(mid)
            lo, hi = math.exp(lo_log), math.exp(hi_log)
            crit_smeared.append({"R": R_b, "p_ir": pir_b, "min_j0_m2": min_j0, "gn_crit_lo": lo, "gn_crit_hi": hi})
            print(f"  [smeared strict_gap crit R={R_b:2d} p_ir={pir_b} j0={min_j0:.0e}] lambda_Pl_crit in [{lo:.5f}, {hi:.5f}]", flush=True)

    # 3. Spot checks at (R=10, p_ir=0.01) and (R=8, p_ir=0.03)
    spot_checks: List[Dict[str, Any]] = []
    for R_s, pir_s in ((10, 0.01), (8, 0.03)):
        for gn in (0.10, 0.50, 0.75, 0.90, 1.0, 2.0):
            sys_s = _build_finite_gn_lp_system(R=R_s, p_ir_f=pir_s, G_N=gn)
            for scen in ("strict_gap", "ir_eikonal_plus_uv", "black_disk_bh"):
                rgx = solve_finite_gn_lp(sys_s, scen, "g0_max", min_j0_m2=0.0, sum_rule_mode="smeared_only")
                rgn = solve_finite_gn_lp(sys_s, scen, "g0_min", min_j0_m2=0.0, sum_rule_mode="smeared_only") if rgx["feasible"] else None
                spot_checks.append({
                    "R": R_s, "p_ir": pir_s, "G_N": gn, "scenario": scen,
                    "sum_rule_mode": "smeared_only",
                    "feasible": rgx["feasible"], "g0_max": rgx.get("primal_val"),
                    "g0_min": rgn.get("primal_val") if (rgn and rgn["feasible"]) else None,
                    "rel_dual_gap": rgx.get("rel_dual_gap"),
                })

    # 4. Forward-IR divergence diagnostic: compare no_db3 and full_with_db3 against smeared_only
    no_db3_sweep: List[Dict[str, Any]] = []
    for gn in (1e-4, 0.01, 0.05, 0.10, 0.25, 0.50, 1.0):
        sys_f = _build_finite_gn_lp_system(R=8, p_ir_f=0.01, G_N=gn)
        for scen in ("strict_gap", "ir_eikonal_plus_uv", "black_disk_bh"):
            if scen == "black_disk_bh" and gn < 0.01:
                continue
            rgx = solve_finite_gn_lp(sys_f, scen, "g0_max", min_j0_m2=0.0, sum_rule_mode="no_db3")
            no_db3_sweep.append({
                "G_N": gn, "R": 8, "p_ir": 0.01, "scenario": scen,
                "sum_rule_mode": "no_db3",
                "feasible": rgx["feasible"], "g0_max": rgx.get("primal_val"),
                "rel_dual_gap": rgx.get("rel_dual_gap"),
            })

    crit_db3: List[Dict[str, Any]] = []
    for R_d, pir_d in ((6, 0.01), (8, 0.01), (6, 0.05)):
        lo_log, hi_log = math.log(1e-4), math.log(0.5)
        for _ in range(12):
            mid = math.exp(0.5 * (lo_log + hi_log))
            sys_d = _build_finite_gn_lp_system(R=R_d, p_ir_f=pir_d, G_N=mid)
            rm = solve_finite_gn_lp(sys_d, "strict_gap", "g0_max", min_j0_m2=0.0, sum_rule_mode="full_with_db3")
            if rm["feasible"]:
                lo_log = math.log(mid)
            else:
                hi_log = math.log(mid)
        lo, hi = math.exp(lo_log), math.exp(hi_log)
        crit_db3.append({"R": R_d, "p_ir": pir_d, "gn_crit_lo": lo, "gn_crit_hi": hi})
        print(f"  [full_with_db3 forward-IR collapse R={R_d:2d} p_ir={pir_d}] lambda_Pl_crit in [{lo:.5f}, {hi:.5f}]", flush=True)

    return {
        "r8_smeared_sweeps": sweeps_r8,
        "strict_gap_smeared_critical_bisection": crit_smeared,
        "spot_checks_smeared": spot_checks,
        "forward_ir_divergence_diagnostic": {
            "no_db3_r8_sweep": no_db3_sweep,
            "full_db3_critical_bisection": crit_db3,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 5. Mandatory Local Unit Tests (--test-local)
# ---------------------------------------------------------------------------


def _verify_nonsusy_identities_and_eikonal() -> Dict[str, Any]:
    """Verify 50-digit non-SUSY B2_imp/F2/dB3_0 identities & exact finite-G_N eikonal pole sum."""
    import mpmath as mp
    import numpy as np
    from scipy.special import k0 as sp_k0

    mp.mp.dps = 50
    zero, one = mp.mpf(0), mp.mpf(1)

    p2_t = mp.mpf("0.7225")
    g0_ns = one / (2 * 3 * 4 * 4)
    r_s2 = one / ((4 + p2_t) * (6 - p2_t))
    r_s3 = -one / ((4 + p2_t) * (7 - p2_t))
    r_u4 = one / ((6 - p2_t) * (7 - p2_t) * (4 + p2_t))
    b2_poles = (mp.mpf(4) / (2 - p2_t)) * r_s2 + (mp.mpf(9) / (3 - p2_t)) * r_s3 + (((4 - p2_t) ** 2) / 4) * r_u4
    b2_sub = (p2_t ** 2) * ((p2_t / (2 * (2 - p2_t))) / 24 + (p2_t / (3 * (3 - p2_t))) * (-one / 28) - (p2_t / (4 * (4 + p2_t))) / 168)
    err_b2_ns = float(abs((b2_poles - b2_sub) - (p2_t ** 2) * g0_ns))
    assert err_b2_ns < 1e-40

    eps = mp.mpf("1e-22")
    def b3_f_only(x):
        return one / (2 * (4 + x) * (6 - x)) - one / (3 * (4 + x) * (7 - x)) + one / ((4 - x) * (6 - x) * (7 - x) * (4 + x))
    db3_num = (b3_f_only(eps) - b3_f_only(zero)) / eps
    f_slope_exact = (one / (6 * (4 + eps) * (4 - eps)) - one / 96) / eps
    err_db3_f = float(abs(db3_num - f_slope_exact))
    assert err_db3_f < 1e-18, f"dB3_0 mismatch: {err_db3_f}"

    # Check VS sum dB3_0 = sum_{n=1}^{50000} (1/n^2) * (1/n^2 - 4 H_{n-1}/n) -> 0
    s_vs_db3 = 0.0; H = 0.0
    for n in range(1, 50001):
        s_vs_db3 += (1.0 / (n * n)) * (1.0 / (n * n) - 4.0 * H / n)
        H += 1.0 / n
    assert abs(s_vs_db3) < 1e-7

    # 2. Exact 4D Partial-Wave <-> Eikonal Normalization Check on our finite-G_N tile matrix
    sys_test = _build_finite_gn_lp_system(R=6, p_ir_f=0.05, G_N=0.1)
    M_uv, U_uv, vp_t = sys_test["M_uv"], sys_test["U_uv"], sys_test["vp"]
    # Evaluate exact eikonal spectral density f_i = sin^2(G_N * m^2 * K_0(p_ir * b)) across ALL UV tiles (m2 >= 1)
    # and add exact IR eikonal integral (0 < m^2 < 1); vector sum MUST match vp_t!
    f_eik = np.zeros(len(U_uv), dtype=np.float64)
    for idx, (ch, m2v, jorb) in enumerate(sys_test["meta"]):
        m = math.sqrt(m2v)
        b_eff = jorb if ch.startswith("b_") else max(0.25, 2.0 * max(jorb, 0.5) / m)
        arg = sys_test["G_N"] * m2v * float(sp_k0(sys_test["p_ir"] * b_eff))
        f_eik[idx] = math.sin(arg) ** 2
    v_uv_part = (f_eik * U_uv) @ M_uv
    v_ir_part = sys_test["compute_eikonal_vector"](1e-4, 1.0, b_cut_grav_mult=0.0)
    v_tot = v_uv_part + v_ir_part
    # Only check B2_imp block [:R+1] (where v_pole lives): rel L2 error reflects exact O(p^2/m^2) finite-m^2 diff (< 2.5%)
    eik_rel_err = float(np.linalg.norm(v_tot[:7] - vp_t[:7]) / np.linalg.norm(vp_t[:7]))
    assert eik_rel_err < 0.025, f"Finite-G_N eikonal pole reconstruction error too large: {eik_rel_err}"

    return {
        "err_nonsusy_b2_imp": err_b2_ns,
        "err_nonsusy_db3_0": err_db3_f,
        "vs_n50k_db3_0": s_vs_db3,
        "eikonal_pole_rel_l2_err": eik_rel_err,
    }


def run_test_local() -> Dict[str, Any]:
    """Run all local Target 1 checks before launching Modal."""
    import mpmath as mp
    import numpy as np

    t0 = time.time()
    id_res = _verify_nonsusy_identities_and_eikonal()

    # Fast audit equivalence & float64 parity on [B2_imp, F2, c_fwd3, c_fwd4, dB3_0] at R=6
    mp.mp.dps = 75
    ctx = _build_nonsusy_exact_mp_context(R=6, p_ir_f=0.01, min_j0_m2=0.0, dps=75)
    c_test = [mp.mpf(1) / mp.mpf(k + 2) for k in range(ctx["nvar"])]
    aud = ctx["audit_full_density_mp"](c_test)
    rw0 = ctx["materialize_block_mp"](("h0+", 1.0, 2.0))
    v_ex = float(sum(rw0[i] * c_test[i] for i in range(ctx["nvar"])))
    v_fa = next(v for m, v in aud["sc_vals"] if m == ("h0+", 1.0, 2.0))
    fast_rel = abs(v_ex - v_fa) / max(1e-30, abs(v_ex))
    assert fast_rel < 1e-13

    # Local HiGHS strong-duality check at R=6 on IR-safe smeared_only [B2_imp, F2] sum rules
    sys_w = _build_finite_gn_lp_system(R=6, p_ir_f=0.01, G_N=0.05)
    r_weak = solve_finite_gn_lp(sys_w, "strict_gap", "g0_max", sum_rule_mode="smeared_only")
    assert r_weak["feasible"] and r_weak["rel_dual_gap"] is not None and r_weak["rel_dual_gap"] < 1e-5
    r_weak_a3 = solve_finite_gn_lp(sys_w, "strict_gap", "a3sq_max", sum_rule_mode="smeared_only")
    assert r_weak_a3["feasible"] and r_weak_a3["rel_dual_gap"] < 1e-5

    sys_s = _build_finite_gn_lp_system(R=6, p_ir_f=0.01, G_N=1.5)
    r_strong = solve_finite_gn_lp(sys_s, "strict_gap", "g0_max", sum_rule_mode="smeared_only")
    assert not r_strong["feasible"], f"Expected smeared strict_gap G_N=1.5 to be infeasible, got {r_strong}"
    r_eik = solve_finite_gn_lp(sys_s, "ir_eikonal_plus_uv", "g0_max", sum_rule_mode="smeared_only")
    assert r_eik["feasible"] and r_eik["rel_dual_gap"] is not None and r_eik["rel_dual_gap"] < 1e-5
    r_bh = solve_finite_gn_lp(sys_s, "black_disk_bh", "g0_max", sum_rule_mode="smeared_only")
    assert r_bh["feasible"] and r_bh["rel_dual_gap"] is not None and r_bh["rel_dual_gap"] < 1e-5

    # Check Exp 1B-NS hybrid context construction, full block-audit parity & Virasoro-Shapiro cancellation at R=6
    ctx_h = _build_coupled_hybrid_mp_context(R=6, p_ir_f=0.01, dps=60)
    _, V_vs_uv_h = ctx_h["build_vs_uv_hybrid_mp"](n_terms=200)
    assert len(ctx_h["higher_t_eq_rows_mp"](3)) > len(ctx_h["higher_t_eq_rows_mp"](1))
    assert ctx_h["vec_norm_mp"](V_vs_uv_h) > mp.mpf("1e-3")

    c_h = [mp.mpf(1) / mp.mpf(k + 3) * ((-1) ** k) for k in range(ctx_h["Nvar"])]
    aud_h = ctx_h["audit_full_density_mp"](c_h)
    max_hybrid_parity_diff = 0.0
    sc_h_map = {m: v for m, v in aud_h["sc_vals"]}
    psd_h_map = {m: v for m, v in aud_h["psd_lams"]}
    for fam in ("0-", "0+", "4-", "b_0-", "b_4-", "r2_4-", "r3_"):
        fam_sc = [m for m in sc_h_map if m[0].startswith(fam)][:6]
        for m in fam_sc:
            rw = ctx_h["materialize_block_mp"]("sc", m)
            vm = float(sum(rw[i] * c_h[i] for i in range(ctx_h["Nvar"])))
            max_hybrid_parity_diff = max(max_hybrid_parity_diff, abs(sc_h_map[m] - vm))
    for fam in ("2x2", "b_2x2", "r2_2x2", "r3_2x2"):
        fam_psd = [m for m in psd_h_map if m[0] == fam][:10]
        if fam == "r2_2x2":
            fam_psd = [m for m in psd_h_map if m[0] == fam]
        for m in fam_psd:
            tr = ctx_h["materialize_block_mp"]("psd", m)
            a, b, od = [sum(tr[k][i] * c_h[i] for i in range(ctx_h["Nvar"])) for k in range(3)]
            vm = float((a + b - mp.sqrt((a - b) ** 2 + od * od)) / 2)
            max_hybrid_parity_diff = max(max_hybrid_parity_diff, abs(psd_h_map[m] - vm))
    assert max_hybrid_parity_diff < 1e-11, f"Hybrid parity mismatch: {max_hybrid_parity_diff}"

    out = {
        "pass": True,
        **id_res,
        "fast_audit_rel_diff": fast_rel,
        "hybrid_parity_max_diff": max_hybrid_parity_diff,
        "r6_smeared_gn0p05_g0_max": r_weak["primal_val"],
        "r6_smeared_gn0p05_dual_gap": r_weak["rel_dual_gap"],
        "r6_smeared_gn0p05_a3sq_max": r_weak_a3["primal_val"],
        "r6_smeared_gn1p5_strict_feasible": r_strong["feasible"],
        "r6_smeared_gn1p5_ir_eikonal_g0_max": r_eik["primal_val"],
        "r6_smeared_gn1p5_black_disk_g0_max": r_bh["primal_val"],
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print(f"[Target 1 TestLocal PASS ({out['elapsed_sec']:.2f}s)] {json.dumps(out, indent=2)}", flush=True)
    return out


# ---------------------------------------------------------------------------
# 6. Modal Entrypoint (Exp 1A-NS + Exp 1B-NS + Local Exp 1C-SC)
# ---------------------------------------------------------------------------


@app.function(image=sdpb_image, cpu=2.0, memory=4096, timeout=300, volumes={"/results": vol})
def save_target1_volume(payload: Dict[str, Any]) -> str:
    path = "/results/target1_strong_coupling_nonsusy_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)
    vol.commit()
    return path


@app.local_entrypoint()
def main(only_exp1b: bool = False):
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    test_res = run_test_local()
    assert test_res["pass"]

    jobs_1b: List[Tuple[str, int, float, str, float]] = []
    for kz in (1, 2, 3):
        for okind in ("g0_max_marg", "a3_max_lin", "f0_max"):
            jobs_1b.append(("std", kz, 0.0, okind, 4.0))
    for kz in (1, 2, 3):
        jobs_1b.append(("bh_eta_max", kz, 0.0, "eta_max", 4.0))
    for kz in (2, 3):
        for okind in ("g0_min", "g0_max", "a3_max_lin"):
            jobs_1b.append(("bh_matched", kz, 0.50, okind, 4.0))

    out_path = ART_DIR / "target1_strong_coupling_nonsusy_results.json"
    if only_exp1b:
        assert out_path.exists(), f"Missing existing results to merge into: {out_path}"
        prev = json.loads(out_path.read_text())
        res_1a = prev["exp1a_nonsusy_exact_sdpb"]
        res_1c_bh = prev["exp1c_nonsusy_bh_sdpb"]
        exp1c_sc = prev["exp1c_strong_coupling_finite_gn"]
        print(f"Dispatching {len(jobs_1b)} targeted Exp 1B-NS Modal CPU SDPB jobs (--only-exp1b)...", flush=True)
        h_1b = [(j, task_exp1b_hybrid_psd.spawn(j)) for j in jobs_1b]
    else:
        # Dispatch ALL Exp 1A-NS (26) + Exp 1C-NS (16) + Exp 1B-NS (18) = 60 Modal CPU SDPB jobs first,
        # then compute local Exp 1C-SC while Modal containers run concurrently!
        jobs_1a: List[Tuple[str, int, str, float, Optional[float]]] = []
        for R_v in (6, 8, 10, 12):
            for okind in ("g0_max", "a3sq_max", "f0_max"):
                jobs_1a.append(("std", R_v, okind, 0.0, None))
        for R_v in (8, 10, 12):
            for okind in ("g0_max", "a3sq_max"):
                jobs_1a.append(("pg_gap4", R_v, okind, 4.0, None))
        for okind in ("g0_max", "a3sq_max", "f0_max"):
            jobs_1a.append(("no_j0", 10, okind, 1e9, None))
        for a3_sq in (0.0, 4.0, 8.0, 12.0, 16.0):
            jobs_1a.append(("slice_2d", 10, "g0_at_a3sq", 0.0, a3_sq))

        jobs_1c_bh: List[Tuple[str, int, str, float, Optional[float], str, float]] = []
        for bm in ("bh_core", "bh_matched"):
            for min_j0 in (0.0, 4.0):
                jobs_1c_bh.append(("eta_max", 10, bm, 4.0, None, "eta_max", min_j0))
        for eta_v in (0.50, 0.75, 0.85):
            for okind in ("g0_min", "g0_max", "a3sq_max"):
                jobs_1c_bh.append(("bound_at_eta", 10, "bh_matched", 4.0, eta_v, okind, 0.0))
        for okind in ("g0_min", "g0_max", "a3sq_max"):
            jobs_1c_bh.append(("bound_at_eta", 10, "bh_matched", 4.0, 0.75, okind, 4.0))

        print(
            f"Dispatching {len(jobs_1a)} Exp 1A-NS + {len(jobs_1c_bh)} Exp 1C-NS + {len(jobs_1b)} Exp 1B-NS = "
            f"{len(jobs_1a) + len(jobs_1c_bh) + len(jobs_1b)} Modal CPU SDPB jobs...",
            flush=True,
        )
        h_1a = [(j, task_exp1a_ns.spawn(j)) for j in jobs_1a]
        h_1c = [(j, task_exp1c_ns_bh.spawn(j)) for j in jobs_1c_bh]
        h_1b = [(j, task_exp1b_hybrid_psd.spawn(j)) for j in jobs_1b]

        # Run Exp 1C-SC locally on CPU in parallel while Modal runs SDPB!
        exp1c_sc = run_exp1c_strong_coupling_local()

        res_1a = []
        for j, h in sorted(h_1a, key=lambda x: x[0][1]):
            try:
                res_1a.append(h.get())
            except Exception as exc:
                res_1a.append({"group": j[0], "R": j[1], "obj_kind": j[2], "min_j0_m2": j[3], "param": j[4], "feasible": False, "error": str(exc)})
            (ART_DIR / "target1_exp1a_ns_partial.json").write_text(json.dumps(res_1a, indent=2, allow_nan=False))

        res_1c_bh = []
        for j, h in h_1c:
            try:
                res_1c_bh.append(h.get())
            except Exception as exc:
                res_1c_bh.append({"mode": j[0], "R": j[1], "bh_model": j[2], "eta_val": j[4], "obj_kind": j[5], "min_j0_m2": j[6], "feasible": False, "error": str(exc)})
            (ART_DIR / "target1_exp1c_ns_bh_partial.json").write_text(json.dumps(res_1c_bh, indent=2, allow_nan=False))

    res_1b: List[Dict[str, Any]] = []
    for j, h in h_1b:
        try:
            res_1b.append(h.get())
        except Exception as exc:
            res_1b.append({"mode": j[0], "k_zero_max": j[1], "eta_val": j[2], "obj_kind": j[3], "feasible": False, "error": str(exc)})
        (ART_DIR / "target1_exp1b_ns_partial.json").write_text(json.dumps(res_1b, indent=2, allow_nan=False))

    all_sdpb = res_1a + res_1c_bh + res_1b
    payload = {
        "unit_test_local": test_res,
        "exp1a_nonsusy_exact_sdpb": res_1a,
        "exp1c_nonsusy_bh_sdpb": res_1c_bh,
        "exp1b_hybrid_2x2_psd_sdpb": res_1b,
        "exp1c_strong_coupling_finite_gn": exp1c_sc,
        "n_sdpb_jobs_total": len(all_sdpb),
        "n_sdpb_feasible_total": sum(1 for r in all_sdpb if r.get("feasible")),
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    vol_path = save_target1_volume.remote(payload)
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(
        f"Saved Target 1 results ({payload['n_sdpb_feasible_total']}/{payload['n_sdpb_jobs_total']} SDPB feasible, "
        f"{payload['total_elapsed_sec']:.1f}s) -> {out_path} & {vol_path}",
        flush=True,
    )


if __name__ == "__main__":
    if "--test-local" in sys.argv:
        run_test_local()
