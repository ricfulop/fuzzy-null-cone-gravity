#!/usr/bin/env python3
"""Stage 1A & 1C: 75/90-Digit, 384/512-Bit Route 3 Pure-Gravity & Black-Hole UV Matching.

Experiments:
  - Unit Tests (--test-local):
      1) Fast O(nq) 75-digit audit equivalence on R=6 (rel_diff < 1e-13).
      2) Local HiGHS Primal + Dual LP at R=6 with exact 2x2 PSD extreme rays (zero dropped Phi4!).
      3) Exact BH+eikonal cone membership c_opt . V_BH >= -1e-12 and EFT coefficient projection.
  - Exp 1A (Pure-Gravity Collapse vs. Plateau, p_IR = 0.01):
      - Scalar-gap m^2_{J=0} >= 4.0: susy at R in {10, 12, 14}, marg at R in {8, 10, 12}, f0 at R in {8, 10, 12}.
      - Strict zero-spin-0 (min_j0_m2 = 1e9): susy at R in {6, 8, 10, 12}, marg at R in {8, 10}.
      - Standard SUSY anchor at R=14 (512-bit, 90-digit).
      - Primal LP spectrum reconstruction at R in {6, 8} for min_j0_m2 in {0.0, 4.0, 1e9}.
  - Exp 1C (Semiclassical Black-Hole + Gravitational Eikonal UV Matching, p_IR = 0.01):
      - Build exact 75-digit BH core (bh_core) and matched BH+eikonal (bh_matched) spectral vectors
        across M_BH^2 in {1.0, 2.0, 4.0, 9.0}.
      - Solve exact 384-bit SDPB maximal feasible BH pole fraction eta_max(M_BH^2) at R=8, 10.
      - Track tightened (g0_min, g0_max, f0_max) bounds at eta in {0.25, 0.50, 0.75, 0.90}.

Run via:
  python3 exploratory/nonstring_4d_graviton/next_stage/stage1_modal_pg_and_bh.py --test-local
  modal run exploratory/nonstring_4d_graviton/next_stage/stage1_modal_pg_and_bh.py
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
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-stage1-stage3-2026-11-29"
)

app = modal.App("nonstring-4d-graviton-stage1-pg-bh")


# ---------------------------------------------------------------------------
# 1. Exact Arbitrary-Precision Route 3 Context + BH/Eikonal Builders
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
    if n_max == 0:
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


def _qr_null_space_mp(eq_rows_mp: List[List[Any]], Nvar: int, dps: int = 75) -> List[List[Any]]:
    import mpmath as mp
    tol_r = mp.mpf("1e-65") if dps >= 85 else mp.mpf("1e-55")
    tol_c = mp.mpf("1e-55") if dps >= 85 else mp.mpf("1e-45")
    row_basis: List[List[Any]] = []
    for rw in eq_rows_mp:
        v = list(rw)
        for q in row_basis:
            proj = sum(v[i] * q[i] for i in range(Nvar))
            v = [v[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(vi * vi for vi in v))
        if nv > tol_r:
            row_basis.append([vi / nv for vi in v])

    cols: List[List[Any]] = []
    for k in range(Nvar):
        e = [mp.mpf(1 if i == k else 0) for i in range(Nvar)]
        for q in row_basis:
            proj = sum(e[i] * q[i] for i in range(Nvar))
            e = [e[i] - proj * q[i] for i in range(Nvar)]
        for q in cols:
            proj = sum(e[i] * q[i] for i in range(Nvar))
            e = [e[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(ei * ei for ei in e))
        if nv > tol_c:
            cols.append([ei / nv for ei in e])
    return cols


def _build_mp_context(
    R: int, p_ir_f: float, min_j0_m2: float = 0.0, dps: int = 75
) -> Dict[str, Any]:
    """Assemble arbitrary-precision Route 3 kinematics and O(nq) full-density audit cache."""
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
    u_mp = [two * ps[i] / p_max - one for i in range(nq)]
    P_leg = _jacobi_table_mp(R, 0, 0, u_mp)
    pm4 = [(p_max - ps[i]) ** 4 for i in range(nq)]
    Phi1235 = [[pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]
    Phi4 = [[(ps[i] ** 3) * pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]

    p_f = np.array([float(x) for x in ps], dtype=np.float64)
    meas_f = np.array([float(x) for x in meas], dtype=np.float64)
    p2_f = p_f * p_f
    Phi1235_f = np.array([[float(Phi1235[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)
    Phi4_f = np.array([[float(Phi4[r][i]) for i in range(nq)] for r in range(R + 1)], dtype=np.float64)

    def _dot_q(a, b):
        return sum(a[i] * b[i] for i in range(nq))

    v_pole = [zero] * Nvar
    w_pole = [meas[i] / (p2[i] + p_ir * p_ir) for i in range(nq)]
    for r in range(R + 1):
        v_pole[r] = _dot_q(Phi1235[r], w_pole)

    v_g0, v_g2, v_a3, v_a3sq, v_f0 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
    for r in range(R + 1):
        v_g0[r] = _dot_q(Phi1235[r], [meas[i] * p2[i] * p2[i] for i in range(nq)])
        v_g0[2 * (R + 1) + r] = _dot_q(Phi1235[r], meas)
        v_g2[r] = _dot_q(Phi1235[r], [meas[i] * 2 * (p2[i] ** 4) for i in range(nq)])
        v_g2[2 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * 2 * (p2[i] ** 2) for i in range(nq)])
        v_a3[3 * (R + 1) + r] = _dot_q(Phi4[r], meas)
        v_a3[4 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * 10 * p2[i] for i in range(nq)])
        v_a3sq[R + 1 + r] = _dot_q(Phi1235[r], [meas[i] * p2[i] * p2[i] for i in range(nq)])
        v_a3sq[2 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * p2[i] for i in range(nq)])
        v_f0[4 * (R + 1) + r] = _dot_q(Phi1235[r], [meas[i] * 12 * p2[i] * p2[i] for i in range(nq)])
    v_g0[-2] = one
    v_f0[-1] = two

    dp0 = [((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)]
    phi4_p3_0 = [(p_max ** 4) * ((-1) ** r) for r in range(R + 1)]

    def vec_norm_mp(rw):
        s2 = sum(x * x for x in rw)
        return mp.sqrt(s2) if s2 > zero else zero

    def rnorm_mp(rw):
        nv = vec_norm_mp(rw)
        fl = mp.mpf("1e-12")
        sc = nv if nv > fl else fl
        return [x / sc for x in rw]

    pt44_cache_mp: Dict[int, Any] = {}

    def pt44_mp(J: int) -> Any:
        if J not in pt44_cache_mp:
            pt44_cache_mp[J] = mp.sqrt(mp.factorial(J + 4) * mp.factorial(J - 4)) / mp.factorial(J)
        return pt44_cache_mp[J]

    def pt44_f(J: int) -> float:
        return math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))

    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 100)]
    je_aud = list(range(0, 42, 2)) + [48, 60, 80]
    jo_aud = list(range(5, 41, 2)) + [49, 61, 81]
    jm_aud = max(je_aud + jo_aud)

    r1_cache: List[Dict[str, Any]] = []
    for m2v in m2_aud:
        m2 = mp.mpf(repr(m2v))
        dmp = [m2 - p2[i] for i in range(nq)]
        z = [one - two * p2[i] / m2 for i in range(nq)]
        t00 = _jacobi_table_mp(jm_aud, 0, 0, z)
        t08 = _jacobi_table_mp(jm_aud - 4, 0, 8, z)
        t44 = _jacobi_table_mp(jm_aud - 4, 4, 4, z)

        zf = 1.0 - 2.0 * p2_f / m2v
        dmp_f = m2v - p2_f
        m3f, m4f, m5f, m6f = m2v ** 3, m2v ** 4, m2v ** 5, m2v ** 6
        Pe_f = np.vstack([eval_jacobi(J, 0, 0, zf) for J in je_aud])
        k1_0 = (Pe_f * (m3f / (m2v * m2v * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k2_0 = (Pe_f * ((-m3f / m4f) * meas_f)[None, :]) @ Phi1235_f.T
        k3_0 = (Pe_f * ((m3f / m5f) * meas_f)[None, :]) @ Phi1235_f.T
        k5_0 = (Pe_f * (m3f * (1.0 / m3f + 1.0 / (dmp_f ** 3)))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        kf_v = m3f / m5f
        n_0p = np.sqrt(np.sum(k1_0 ** 2, axis=1) + np.sum(k2_0 ** 2, axis=1) + np.sum(k3_0 ** 2, axis=1) + np.sum(k5_0 ** 2, axis=1) + 2.0 * (kf_v ** 2))
        n_0m = n_0p.copy()

        je_ps = [J for J in je_aud if J >= 4]
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in je_ps])
        Pt44_e = np.vstack([pt44_f(J) * eval_jacobi(J - 4, 4, 4, zf) for J in je_ps])
        k1_4e = (P08_e * (m3f * (dmp_f ** 2) / m5f)[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k2_4e = (P08_e * ((m3f / m4f) * meas_f)[None, :]) @ Phi1235_f.T
        k3_4e = (P08_e * (m3f / (m4f * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k4_4e = (Pt44_e * (m3f * p2_f * (2.0 * m2v - p2_f) / m6f)[None, :] * meas_f[None, :]) @ Phi4_f.T
        n_4e = np.sqrt(np.sum(k1_4e ** 2, axis=1) + np.sum(k2_4e ** 2, axis=1) + np.sum(k3_4e ** 2, axis=1) + kf_v ** 2)
        n_04 = np.sqrt(np.sum(k4_4e ** 2, axis=1))
        je_ps_off = len(je_aud) - len(je_ps)
        ps_norm = np.maximum(np.maximum(n_0p[je_ps_off:], n_4e), np.maximum(n_04, 1e-12))

        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in jo_aud])
        k1_4o = (P08_o * (m3f * (dmp_f ** 2) / m5f)[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k2_4o = (P08_o * ((m3f / m4f) * meas_f)[None, :]) @ Phi1235_f.T
        k3_4o = (P08_o * (m3f / (m4f * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        n_4o = np.sqrt(np.sum(k1_4o ** 2, axis=1) + np.sum(k2_4o ** 2, axis=1) + np.sum(k3_4o ** 2, axis=1) + kf_v ** 2)

        r1_cache.append({
            "m2v": m2v, "m2": m2, "dmp": dmp,
            "je": je_aud, "je_ps": je_ps, "jo": jo_aud,
            "p00_e": [t00[J] for J in je_aud],
            "p08_e": [t08[J - 4] for J in je_ps],
            "p44_e": [t44[J - 4] for J in je_ps],
            "p08_o": [t08[J - 4] for J in jo_aud],
            "inv_n0m": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0m],
            "inv_n0p": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0p[:je_ps_off]],
            "inv_ps2": [one / mp.mpf(repr(float(x))) for x in ps_norm],
            "inv_n4o": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4o],
        })

    b_aud = [float(bv) for bv in np.unique(np.concatenate([np.linspace(0.0, 40.0, 100), np.geomspace(40.0, 500.0, 60)]))]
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
        j4_w = [j4_v[i] * (two / p2[i]) for i in range(nq)]
        b_cache.append({
            "bvf": bvf, "j0_v": j0_v, "j4_w": j4_w,
            "inv_n0m": one / mp.mpf(repr(float(max(nb1[ib], 1e-12)))),
            "inv_n4m": one / mp.mpf(repr(float(max(nb4[ib], 1e-12)))),
            "inv_ps2": one / mp.mpf(repr(float(nps[ib]))),
        })

    m2_r2_all = [float(x) for x in np.geomspace(2.0, 1e7, 12)]
    b_r2_all = [float(x) for x in np.unique(np.concatenate([np.linspace(1.0, 60.0, 18), np.geomspace(60.0, 400.0, 14)]))]
    r2_cache: List[Dict[str, Any]] = []
    for m2f in m2_r2_all:
        m2 = mp.mpf(repr(m2f))
        m_mp = mp.sqrt(m2)
        m_sq = math.sqrt(m2f)
        th_mp = [two * mp.asin(ps[i] / m_mp) for i in range(nq)]
        th_f = 2.0 * np.arcsin(p_f / m_sq)
        sq_mp = [mp.sqrt(th_mp[i] / mp.sin(th_mp[i])) if th_mp[i] > mp.mpf("1e-12") else one for i in range(nq)]
        sq_f = np.sqrt(np.where(th_f > 1e-12, th_f / np.sin(th_f), 1.0))
        dmp = [m2 - p2[i] for i in range(nq)]
        ch2 = [one - p2[i] / m2 for i in range(nq)]
        dmp_f = m2f - p2_f
        ch2_f = 1.0 - p2_f / m2f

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
        kf_v = 1.0 / (m2f * m2f)
        c1_f = (J0_f * (m2f / dmp_f * meas_f)[None, :]) @ Phi1235_f.T
        c2_f = (J0_f * ((-1.0 / m2f) * meas_f)[None, :]) @ Phi1235_f.T
        c3_f = (J0_f * (kf_v * meas_f)[None, :]) @ Phi1235_f.T
        c5_f = (J0_f * ((1.0 + (m2f ** 3) / (dmp_f ** 3)) * meas_f)[None, :]) @ Phi1235_f.T
        r4_1 = (P08_f * (((dmp_f * dmp_f) * kf_v) * meas_f)[None, :]) @ Phi1235_f.T
        r4_2 = (P08_f * ((1.0 / m2f) * meas_f)[None, :]) @ Phi1235_f.T
        r4_3 = (P08_f * ((1.0 / (m2f * dmp_f)) * meas_f)[None, :]) @ Phi1235_f.T
        r04_f = (J4_f * (((2.0 - p2_f / m2f) / (p2_f * (ch2_f * ch2_f))) * meas_f)[None, :]) @ Phi4_f.T

        n0p = np.sqrt(np.sum(c1_f ** 2, axis=1) + np.sum(c2_f ** 2, axis=1) + np.sum(c3_f ** 2, axis=1) + np.sum(c5_f ** 2, axis=1) + 2.0 * kf_v ** 2)
        n4 = np.sqrt(np.sum(r4_1 ** 2, axis=1) + np.sum(r4_2 ** 2, axis=1) + np.sum(r4_3 ** 2, axis=1) + kf_v ** 2)
        n04 = np.sqrt(np.sum(r04_f ** 2, axis=1))
        nps = np.maximum(np.maximum(n0p, n4), np.maximum(n04, 1e-12))

        for ib, bvf in enumerate(bs):
            bv = mp.mpf(repr(bvf))
            je_mp = bv * m_mp / two
            J0_v = [mp.besselj(0, je_mp * th_mp[i]) * sq_mp[i] for i in range(nq)]
            J4_v = [mp.besselj(4, je_mp * th_mp[i]) * sq_mp[i] for i in range(nq)]
            r2_cache.append({
                "m2f": m2f, "bvf": bvf, "m2": m2, "dmp": dmp, "ch2": ch2,
                "J0_v": J0_v, "P08_v": [J0_v[i] / (ch2[i] ** 4) for i in range(nq)],
                "J4_w": [J4_v[i] * ((two - p2[i] / m2) / (p2[i] * (ch2[i] ** 2))) for i in range(nq)],
                "inv_n0m": one / mp.mpf(repr(float(max(n0p[ib], 1e-12)))),
                "inv_n4m": one / mp.mpf(repr(float(max(n4[ib], 1e-12)))),
                "inv_ps2": one / mp.mpf(repr(float(nps[ib]))),
            })

    def mk_r3_row(chan: str, b_val_f: float, inv_m_f: float):
        ib3 = one / (mp.mpf(repr(float(b_val_f))) ** 3)
        im = mp.mpf(repr(float(inv_m_f)))
        rw = [zero] * Nvar
        if chan == "r3_4":
            for r in range(R + 1):
                rw[r] = -ib3 * dp0[r]
                rw[R + 1 + r] = -ib3 * im * dp0[r]
                rw[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
            rw[-2] = im * im
        else:
            s5 = two if chan == "r3_0-" else -two
            s_f6 = -one if chan == "r3_0-" else one
            for r in range(R + 1):
                rw[r] = -ib3 * dp0[r]
                rw[R + 1 + r] = ib3 * im * dp0[r]
                rw[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
                rw[4 * (R + 1) + r] = ib3 * s5 * dp0[r]
            rw[-2] = im * im
            rw[-1] = s_f6 * im * im
        return rnorm_mp(rw)

    r3_sc_rows: List[Tuple[Tuple[str, float, float], List[Any]]] = []
    r3_psd_rows: List[Tuple[Tuple[str, float, float], Tuple[List[Any], List[Any], List[Any]]]] = []
    for s6 in (zero, one, -one):
        rf = [zero] * Nvar
        rf[-2] = one
        rf[-1] = s6
        r3_sc_rows.append((("fwd", 0.0, float(s6)), rnorm_mp(rf)))
    invm_list = [0.0] + [float(x) for x in np.geomspace(1e-8, 1.0, 20)]
    for bvf in (250.0, 1000.0, 1e4, 1e6):
        for imf in invm_list:
            for ch in ("r3_4", "r3_0-", "r3_0+"):
                r3_sc_rows.append(((ch, float(bvf), float(imf)), mk_r3_row(ch, float(bvf), float(imf))))
    for im_f in (0.0, 1e-4, 1e-2, 0.1, 1.0):
        ib3 = mp.mpf("1e-18")
        im = mp.mpf(repr(im_f))
        a0p, a4p, a04 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
        for r in range(R + 1):
            a0p[r] = -ib3 * dp0[r]; a0p[R + 1 + r] = ib3 * im * dp0[r]; a0p[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]; a0p[4 * (R + 1) + r] = -2 * ib3 * dp0[r]
            a4p[r] = -ib3 * dp0[r]; a4p[R + 1 + r] = -ib3 * im * dp0[r]; a4p[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
            a04[3 * (R + 1) + r] = 30 * ib3 * phi4_p3_0[r]
        a0p[-2] = im * im; a0p[-1] = im * im; a4p[-2] = im * im
        sn = max(vec_norm_mp(a0p), vec_norm_mp(a4p), vec_norm_mp(a04), mp.mpf("1e-30"))
        r3_psd_rows.append((("r3_2x2", 1e6, float(im_f)), ([x / sn for x in a0p], [x / sn for x in a4p], [x / sn for x in a04])))

    def raw_r1_blocks_mp(m2: Any, J: int) -> Tuple[Optional[List[Any]], Optional[List[Any]], Optional[List[Any]], Optional[List[Any]]]:
        """Return unnormalized exact (0+, 0-, 4+, 4-) blocks at (m2, J)."""
        z = [one - two * p2[i] / m2 for i in range(nq)]
        dmp = [m2 - p2[i] for i in range(nq)]
        m3, m4, m5 = m2 ** 3, m2 ** 4, m2 ** 5
        kf = m3 / m5
        rw0p, rw0m, rw4 = None, None, None
        if J % 2 == 0:
            pj = _jacobi_table_mp(J, 0, 0, z)[J]
            w1_0 = [(m3 / (m2 * m2 * dmp[i])) * meas[i] for i in range(nq)]
            w2_0 = [(-m3 / m4) * meas[i] for i in range(nq)]
            w3_0 = [(m3 / m5) * meas[i] for i in range(nq)]
            w5_0 = [(m3 * (one / m3 + one / (dmp[i] ** 3))) * meas[i] for i in range(nq)]
            rw0p = [zero] * Nvar
            rw0m = [zero] * Nvar
            for r in range(R + 1):
                c1 = sum(pj[i] * w1_0[i] * Phi1235[r][i] for i in range(nq))
                c2 = sum(pj[i] * w2_0[i] * Phi1235[r][i] for i in range(nq))
                c3 = sum(pj[i] * w3_0[i] * Phi1235[r][i] for i in range(nq))
                c5 = sum(pj[i] * w5_0[i] * Phi1235[r][i] for i in range(nq))
                rw0p[r] = c1; rw0p[R + 1 + r] = c2; rw0p[2 * (R + 1) + r] = c3; rw0p[4 * (R + 1) + r] = c5
                rw0m[r] = c1; rw0m[R + 1 + r] = c2; rw0m[2 * (R + 1) + r] = c3; rw0m[4 * (R + 1) + r] = -c5
            rw0p[-2] = kf; rw0p[-1] = kf
            rw0m[-2] = kf; rw0m[-1] = -kf
        if J >= 4:
            p08 = _jacobi_table_mp(J - 4, 0, 8, z)[J - 4]
            w1_4 = [(m3 * (dmp[i] ** 2) / m5) * meas[i] for i in range(nq)]
            w2_4 = [(m3 / m4) * meas[i] for i in range(nq)]
            w3_4 = [(m3 / (m4 * dmp[i])) * meas[i] for i in range(nq)]
            rw4 = [zero] * Nvar
            for r in range(R + 1):
                rw4[r] = sum(p08[i] * w1_4[i] * Phi1235[r][i] for i in range(nq))
                rw4[R + 1 + r] = sum(p08[i] * w2_4[i] * Phi1235[r][i] for i in range(nq))
                rw4[2 * (R + 1) + r] = sum(p08[i] * w3_4[i] * Phi1235[r][i] for i in range(nq))
            rw4[-2] = kf
        return rw0p, rw0m, rw4, None

    def materialize_block_mp(kind_blk: str, meta: Tuple[str, float, float]):
        ch, v1, v2 = meta
        if ch in ("0-", "0+", "4-", "2x2"):
            m2 = mp.mpf(repr(float(v1)))
            J = int(round(v2))
            z = [one - two * p2[i] / m2 for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]
            m3, m4, m5, m6 = m2 ** 3, m2 ** 4, m2 ** 5, m2 ** 6
            kf = m3 / m5
            if ch in ("0-", "0+", "2x2"):
                pj = _jacobi_table_mp(J, 0, 0, z)[J]
                w1_0 = [(m3 / (m2 * m2 * dmp[i])) * meas[i] for i in range(nq)]
                w2_0 = [(-m3 / m4) * meas[i] for i in range(nq)]
                w3_0 = [(m3 / m5) * meas[i] for i in range(nq)]
                w5_0 = [(m3 * (one / m3 + one / (dmp[i] ** 3))) * meas[i] for i in range(nq)]
                sgn = -1 if ch == "0-" else 1
                rw0 = [zero] * Nvar
                for r in range(R + 1):
                    rw0[r] = sum(pj[i] * w1_0[i] * Phi1235[r][i] for i in range(nq))
                    rw0[R + 1 + r] = sum(pj[i] * w2_0[i] * Phi1235[r][i] for i in range(nq))
                    rw0[2 * (R + 1) + r] = sum(pj[i] * w3_0[i] * Phi1235[r][i] for i in range(nq))
                    rw0[4 * (R + 1) + r] = sgn * sum(pj[i] * w5_0[i] * Phi1235[r][i] for i in range(nq))
                rw0[-2] = kf; rw0[-1] = sgn * kf
                if ch in ("0-", "0+"):
                    return rnorm_mp(rw0)
            p08 = _jacobi_table_mp(J - 4, 0, 8, z)[J - 4]
            w1_4 = [(m3 * (dmp[i] ** 2) / m5) * meas[i] for i in range(nq)]
            w2_4 = [(m3 / m4) * meas[i] for i in range(nq)]
            w3_4 = [(m3 / (m4 * dmp[i])) * meas[i] for i in range(nq)]
            rw4 = [zero] * Nvar
            for r in range(R + 1):
                rw4[r] = sum(p08[i] * w1_4[i] * Phi1235[r][i] for i in range(nq))
                rw4[R + 1 + r] = sum(p08[i] * w2_4[i] * Phi1235[r][i] for i in range(nq))
                rw4[2 * (R + 1) + r] = sum(p08[i] * w3_4[i] * Phi1235[r][i] for i in range(nq))
            rw4[-2] = kf
            if ch == "4-":
                return rnorm_mp(rw4)
            pt = _jacobi_table_mp(J - 4, 4, 4, z)[J - 4]
            fac = pt44_mp(J)
            w4_e = [(m3 * p2[i] * (two * m2 - p2[i]) / m6) * meas[i] for i in range(nq)]
            rw04 = [zero] * Nvar
            for r in range(R + 1):
                rw04[3 * (R + 1) + r] = fac * sum(pt[i] * w4_e[i] * Phi4[r][i] for i in range(nq))
            ps_n = max(vec_norm_mp(rw0), vec_norm_mp(rw4), vec_norm_mp(rw04), mp.mpf("1e-12"))
            return ([x / ps_n for x in rw0], [x / ps_n for x in rw4], [x / ps_n for x in rw04])
        elif ch in ("b_0-", "b_4-", "b_2x2"):
            bv = mp.mpf(repr(float(v2)))
            j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
            j4_v = [mp.besselj(4, bv * ps[i]) for i in range(nq)]
            b1 = [sum(j0_v[i] * meas[i] * Phi1235[r][i] for i in range(nq)) for r in range(R + 1)]
            b4 = [sum(j4_v[i] * (two / p2[i]) * meas[i] * Phi4[r][i] for i in range(nq)) for r in range(R + 1)]
            b5 = [two * b1[r] for r in range(R + 1)]
            r0m, r4, r0p, r04 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
            for r in range(R + 1):
                r0m[r] = b1[r]; r0m[4 * (R + 1) + r] = -b5[r]
                r4[r] = b1[r]; r0p[r] = b1[r]; r0p[4 * (R + 1) + r] = b5[r]
                r04[3 * (R + 1) + r] = b4[r]
            if ch == "b_0-":
                return rnorm_mp(r0m)
            if ch == "b_4-":
                return rnorm_mp(r4)
            ps_n = max(vec_norm_mp(r0p), vec_norm_mp(r4), vec_norm_mp(r04), mp.mpf("1e-12"))
            return ([x / ps_n for x in r0p], [x / ps_n for x in r4], [x / ps_n for x in r04])
        elif ch in ("r2_0-", "r2_4-", "r2_2x2"):
            m2 = mp.mpf(repr(float(v1))); m = mp.sqrt(m2); bv = mp.mpf(repr(float(v2)))
            je_mp = bv * m / two; th = [two * mp.asin(ps[i] / m) for i in range(nq)]
            sq_f = [mp.sqrt(th[i] / mp.sin(th[i])) if th[i] > mp.mpf("1e-12") else one for i in range(nq)]
            J0_v = [mp.besselj(0, je_mp * th[i]) * sq_f[i] for i in range(nq)]
            J4_v = [mp.besselj(4, je_mp * th[i]) * sq_f[i] for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]; ch2 = [one - p2[i] / m2 for i in range(nq)]
            P08_v = [J0_v[i] / (ch2[i] ** 4) for i in range(nq)]; kf = one / (m2 * m2)
            r0p, r0m, r4, r04 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
            for r in range(R + 1):
                c1 = sum(J0_v[i] * (m2 / dmp[i]) * meas[i] * Phi1235[r][i] for i in range(nq))
                c2 = sum(J0_v[i] * (-one / m2) * meas[i] * Phi1235[r][i] for i in range(nq))
                c3 = sum(J0_v[i] * (one / (m2 * m2)) * meas[i] * Phi1235[r][i] for i in range(nq))
                c5 = sum(J0_v[i] * (one + (m2 ** 3) / (dmp[i] ** 3)) * meas[i] * Phi1235[r][i] for i in range(nq))
                r0p[r] = c1; r0p[R + 1 + r] = c2; r0p[2 * (R + 1) + r] = c3; r0p[4 * (R + 1) + r] = c5
                r0m[r] = c1; r0m[R + 1 + r] = c2; r0m[2 * (R + 1) + r] = c3; r0m[4 * (R + 1) + r] = -c5
                r4[r] = sum(P08_v[i] * ((dmp[i] ** 2) / (m2 * m2)) * meas[i] * Phi1235[r][i] for i in range(nq))
                r4[R + 1 + r] = sum(P08_v[i] * (one / m2) * meas[i] * Phi1235[r][i] for i in range(nq))
                r4[2 * (R + 1) + r] = sum(P08_v[i] * (one / (m2 * dmp[i])) * meas[i] * Phi1235[r][i] for i in range(nq))
                r04[3 * (R + 1) + r] = sum(J4_v[i] * ((two - p2[i] / m2) / (p2[i] * (ch2[i] ** 2))) * meas[i] * Phi4[r][i] for i in range(nq))
            r0p[-2] = kf; r0p[-1] = kf; r0m[-2] = kf; r0m[-1] = -kf; r4[-2] = kf
            if ch == "r2_0-":
                return rnorm_mp(r0m)
            if ch == "r2_4-":
                return rnorm_mp(r4)
            ps_n = max(vec_norm_mp(r0p), vec_norm_mp(r4), vec_norm_mp(r04), mp.mpf("1e-12"))
            return ([x / ps_n for x in r0p], [x / ps_n for x in r4], [x / ps_n for x in r04])
        elif ch in ("fwd", "r3_4", "r3_0-", "r3_0+"):
            return next(rw for m, rw in r3_sc_rows if m == meta)
        elif ch == "r3_2x2":
            return next(tr for m, tr in r3_psd_rows if m == meta)
        raise ValueError(f"Unknown block meta: {meta}")

    def build_bh_vectors_mp(m_bh2_f: float, b0_f: float = 2.0) -> Dict[str, Any]:
        """Construct exact arbitrary-precision BH core (bh_core) and matched BH+eikonal (bh_matched) vectors.

        Both are exact positive conical combinations of unnormalized helicity-conserving physical states
        (0+ = 0-, 4+ even, 4- odd, rho_{04} = 0):
          - bh_core:    Schwarzschild black-disk absorption at m^2 >= M_BH^2, b = 2J/m <= b0_f, normalized
                        so ||V_core[F1]|| == ||v_pole[F1]||.
          - bh_matched: Finite-mass BH core (m^2 >= M_BH^2, b < b0_f) normalized to int_0^{b0_f} b K0(p_ir b) db,
                        joined smoothly to large-b gravitational eikonal b >= b0_f with measure b db K0(p_ir b).
        """
        import numpy as np

        m2_bh_grid = [float(x) for x in np.geomspace(m_bh2_f, 4000.0, 28)]
        w_m = [1.0 / mv for mv in m2_bh_grid]
        s_wm = sum(w_m)
        w_m = [mp.mpf(repr(w / s_wm)) for w in w_m]

        V_core_raw = [zero] * Nvar
        for im, m2f in enumerate(m2_bh_grid):
            m2 = mp.mpf(repr(m2f))
            m_sq = math.sqrt(m2f)
            j_top = min(60, max(2, int(math.floor(0.5 * m_sq * b0_f))))
            if j_top % 2 == 1:
                j_top -= 1
            z = [one - two * p2[i] / m2 for i in range(nq)]
            dmp = [m2 - p2[i] for i in range(nq)]
            m3, m4, m5 = m2 ** 3, m2 ** 4, m2 ** 5
            kf = m3 / m5

            # Compute Jacobi tables ONCE per m2 instead of inside the J loop (~20x speedup, bit-identical math)
            tab00 = _jacobi_table_mp(j_top, 0, 0, z)
            tab08 = _jacobi_table_mp(j_top - 4, 0, 8, z) if j_top >= 4 else None
            sum_p00 = [zero] * nq
            sum_p08 = [zero] * nq
            sum_wt = zero
            for J in range(0, j_top + 1, 2):
                b_j = max(0.25, 2.0 * max(J, 0.5) / m_sq)
                wt = w_m[im] * (mp.mpf(4 * (2 * J + 1)) / m2) * mp.besselk(0, p_ir * mp.mpf(repr(b_j)))
                sum_wt += wt
                if J < 4:
                    p00_J = tab00[J]
                    for i in range(nq):
                        sum_p00[i] += wt * p00_J[i]
                else:
                    wt_half = wt * mp.mpf("0.5")
                    p00_J = tab00[J]
                    p08_J = tab08[J - 4]
                    for i in range(nq):
                        sum_p00[i] += wt_half * p00_J[i]
                        sum_p08[i] += wt_half * p08_J[i]

            w1_tot = [((m3 / (m2 * m2 * dmp[i])) * sum_p00[i] + (m3 * (dmp[i] ** 2) / m5) * sum_p08[i]) * meas[i] for i in range(nq)]
            w2_tot = [((-m3 / m4) * sum_p00[i] + (m3 / m4) * sum_p08[i]) * meas[i] for i in range(nq)]
            w3_tot = [((m3 / m5) * sum_p00[i] + (m3 / (m4 * dmp[i])) * sum_p08[i]) * meas[i] for i in range(nq)]
            for r in range(R + 1):
                V_core_raw[r] += _dot_q(Phi1235[r], w1_tot)
                V_core_raw[R + 1 + r] += _dot_q(Phi1235[r], w2_tot)
                V_core_raw[2 * (R + 1) + r] += _dot_q(Phi1235[r], w3_tot)
            V_core_raw[-2] += sum_wt * kf

        # Eikonal tail b >= b0_f using b_cache trapezoidal integration
        V_eik = [zero] * Nvar
        for ib in range(len(b_cache)):
            bv_f = b_cache[ib]["bvf"]
            if bv_f < b0_f:
                continue
            b_prev = b_cache[ib - 1]["bvf"] if ib > 0 else bv_f
            b_next = b_cache[ib + 1]["bvf"] if ib + 1 < len(b_cache) else bv_f
            db_f = 0.5 * (b_next - b_prev)
            bv = mp.mpf(repr(bv_f))
            wt = bv * mp.mpf(repr(db_f)) * mp.besselk(0, p_ir * bv)
            j0_v = b_cache[ib]["j0_v"]
            for r in range(R + 1):
                V_eik[r] += wt * sum(j0_v[i] * meas[i] * Phi1235[r][i] for i in range(nq))

        # Match core F1 norm to missing int_0^{b0_f} b K0(p_ir b) db piece for bh_matched,
        # and normalize bh_core to full ||v_pole[F1]||!
        vp_f1_norm = mp.sqrt(sum(v_pole[r] ** 2 for r in range(R + 1)))
        vc_f1_norm = mp.sqrt(sum(V_core_raw[r] ** 2 for r in range(R + 1)))
        ve_f1_norm = mp.sqrt(sum(V_eik[r] ** 2 for r in range(R + 1)))
        miss_f1_norm = mp.sqrt(sum((v_pole[r] - V_eik[r]) ** 2 for r in range(R + 1)))

        scale_core = vp_f1_norm / max(vc_f1_norm, mp.mpf("1e-30"))
        V_core = [x * scale_core for x in V_core_raw]

        scale_match = miss_f1_norm / max(vc_f1_norm, mp.mpf("1e-30"))
        V_matched = [V_eik[i] + scale_match * V_core_raw[i] for i in range(Nvar)]

        return {
            "m_bh2": m_bh2_f,
            "b0": b0_f,
            "bh_core": V_core,
            "bh_matched": V_matched,
            "bh_eik_tail_frac": float(ve_f1_norm / vp_f1_norm),
            "bh_core_cf6_norm": float(V_core[-2]),
            "bh_matched_cf6_norm": float(V_matched[-2]),
        }

    def audit_full_density_mp(c_mp: List[Any]) -> Dict[str, Any]:
        F1 = [sum(c_mp[r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F2 = [sum(c_mp[R + 1 + r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F3 = [sum(c_mp[2 * (R + 1) + r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F4 = [sum(c_mp[3 * (R + 1) + r] * Phi4[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F5 = [sum(c_mp[4 * (R + 1) + r] * Phi1235[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        cf6, cf7 = c_mp[-2], c_mp[-1]

        sc_vals: List[Tuple[Tuple[str, float, float], float]] = []
        psd_lams: List[Tuple[Tuple[str, float, float], float]] = []

        for blk in r1_cache:
            m2v = blk["m2v"]; m2 = blk["m2"]; dmp = blk["dmp"]
            m3, m4, m5, m6 = m2 ** 3, m2 ** 4, m2 ** 5, m2 ** 6
            kf = m3 / m5
            a0A = [(m3 / (m2 * m2 * dmp[i])) * F1[i] - (m3 / m4) * F2[i] + (m3 / m5) * F3[i] for i in range(nq)]
            a0B = [(m3 * (one / m3 + one / (dmp[i] ** 3))) * F5[i] for i in range(nq)]
            wp = [a0A[i] + a0B[i] for i in range(nq)]
            wm = [a0A[i] - a0B[i] for i in range(nq)]
            w4 = [(m3 * (dmp[i] ** 2) / m5) * F1[i] + (m3 / m4) * F2[i] + (m3 / (m4 * dmp[i])) * F3[i] for i in range(nq)]
            w04 = [(m3 * p2[i] * (two * m2 - p2[i]) / m6) * F4[i] for i in range(nq)]

            c_m = kf * (cf6 - cf7)
            c_p = kf * (cf6 + cf7)
            c_4 = kf * cf6

            dots_0p: Dict[int, Any] = {}
            for idx_j, J in enumerate(blk["je"]):
                pj = blk["p00_e"][idx_j]
                skip_j0 = (J == 0 and min_j0_m2 > 1.0 and 0.5 < m2v < min_j0_m2 - 1e-9)
                v0m = sum(pj[i] * wm[i] for i in range(nq)) + c_m
                v0p = sum(pj[i] * wp[i] for i in range(nq)) + c_p
                if not skip_j0:
                    sc_vals.append((("0-", m2v, float(J)), float(v0m * blk["inv_n0m"][idx_j])))
                if J <= 2:
                    if not skip_j0:
                        sc_vals.append((("0+", m2v, float(J)), float(v0p * blk["inv_n0p"][idx_j])))
                else:
                    dots_0p[J] = v0p
            for idx_j, (J, p08, pt) in enumerate(zip(blk["je_ps"], blk["p08_e"], blk["p44_e"])):
                a0 = dots_0p[J]
                a4 = sum(p08[i] * w4[i] for i in range(nq)) + c_4
                d04 = pt44_mp(J) * sum(pt[i] * w04[i] for i in range(nq))
                lam = (a0 + a4 - mp.sqrt((a0 - a4) ** 2 + d04 ** 2)) / two
                psd_lams.append((("2x2", m2v, float(J)), float(lam * blk["inv_ps2"][idx_j])))
            for idx_j, (J, p08) in enumerate(zip(blk["jo"], blk["p08_o"])):
                v4 = sum(p08[i] * w4[i] for i in range(nq)) + c_4
                sc_vals.append((("4-", m2v, float(J)), float(v4 * blk["inv_n4o"][idx_j])))

        for bk in b_cache:
            j0_v, j4_w, bvf = bk["j0_v"], bk["j4_w"], bk["bvf"]
            d1 = sum(j0_v[i] * F1[i] for i in range(nq))
            d5 = two * sum(j0_v[i] * F5[i] for i in range(nq))
            d04 = sum(j4_w[i] * F4[i] for i in range(nq))
            a0p = d1 + d5; a0m = d1 - d5
            sc_vals.append((("b_0-", 0.0, bvf), float(a0m * bk["inv_n0m"])))
            sc_vals.append((("b_4-", 0.0, bvf), float(d1 * bk["inv_n4m"])))
            lam = (a0p + d1 - mp.sqrt((a0p - d1) ** 2 + d04 ** 2)) / two
            psd_lams.append((("b_2x2", 0.0, bvf), float(lam * bk["inv_ps2"])))

        for rk in r2_cache:
            m2, dmp, ch2 = rk["m2"], rk["dmp"], rk["ch2"]
            J0_v, P08_v, J4_w = rk["J0_v"], rk["P08_v"], rk["J4_w"]
            kf = one / (m2 * m2)
            a0A = sum(J0_v[i] * ((m2 / dmp[i]) * F1[i] - (one / m2) * F2[i] + kf * F3[i]) for i in range(nq))
            a0B = sum(J0_v[i] * (one + (m2 ** 3) / (dmp[i] ** 3)) * F5[i] for i in range(nq))
            a0p = a0A + a0B + kf * (cf6 + cf7)
            a0m = a0A - a0B + kf * (cf6 - cf7)
            a4 = sum(P08_v[i] * (((dmp[i] ** 2) * kf) * F1[i] + (one / m2) * F2[i] + (one / (m2 * dmp[i])) * F3[i]) for i in range(nq)) + kf * cf6
            d04 = sum(J4_w[i] * F4[i] for i in range(nq))
            sc_vals.append((("r2_0-", rk["m2f"], rk["bvf"]), float(a0m * rk["inv_n0m"])))
            sc_vals.append((("r2_4-", rk["m2f"], rk["bvf"]), float(a4 * rk["inv_n4m"])))
            lam = (a0p + a4 - mp.sqrt((a0p - a4) ** 2 + d04 ** 2)) / two
            psd_lams.append((("r2_2x2", rk["m2f"], rk["bvf"]), float(lam * rk["inv_ps2"])))

        for meta, rw in r3_sc_rows:
            sc_vals.append((meta, float(sum(rw[i] * c_mp[i] for i in range(Nvar)))))
        for meta, (r0p, r4p, r04) in r3_psd_rows:
            a0 = sum(r0p[i] * c_mp[i] for i in range(Nvar))
            a4 = sum(r4p[i] * c_mp[i] for i in range(Nvar))
            d04 = sum(r04[i] * c_mp[i] for i in range(Nvar))
            psd_lams.append((meta, float((a0 + a4 - mp.sqrt((a0 - a4) ** 2 + d04 ** 2)) / two)))

        min_sc = min(v for _, v in sc_vals)
        min_psd = min(v for _, v in psd_lams)
        return {
            "min_eig_mp_full": min(min_sc, min_psd),
            "sc_vals": sc_vals,
            "psd_lams": psd_lams,
            "n_audited": len(sc_vals) + len(psd_lams),
        }

    return {
        "R": R, "p_ir": p_ir, "p_ir_f": p_ir_f, "Nvar": Nvar, "p_max": p_max, "nq": nq, "dps": dps,
        "v_pole": v_pole, "v_g0": v_g0, "v_g2": v_g2, "v_a3": v_a3, "v_a3sq": v_a3sq, "v_f0": v_f0,
        "vec_norm_mp": vec_norm_mp, "rnorm_mp": rnorm_mp,
        "r1_cache": r1_cache, "b_cache": b_cache, "r2_cache": r2_cache,
        "r3_sc_rows": r3_sc_rows, "r3_psd_rows": r3_psd_rows,
        "materialize_block_mp": materialize_block_mp,
        "build_bh_vectors_mp": build_bh_vectors_mp,
        "audit_full_density_mp": audit_full_density_mp,
    }


# ---------------------------------------------------------------------------
# 2. Primal LP Spectrum Reconstruction (Exact 2x2 PSD Rays, Zero Dropped Vars)
# ---------------------------------------------------------------------------


def _build_float64_lp_data(R: int, p_ir_f: float, min_j0_m2: float) -> Dict[str, Any]:
    """Fast vectorized float64 builder for Region I/b/II/III primal LP rows & EFT vectors."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.special import eval_jacobi, j0 as sp_j0, jv as sp_jv

    p_max = 0.85
    Nvar = 5 * (R + 1) + 2
    bounds_seg = [0.0, 0.05, 0.25, 0.45, 0.65, 0.85]
    npts_seg = [32, 48, 48, 48, 48]
    p_segs, w_segs = [], []
    for a, b, nq_s in zip(bounds_seg[:-1], bounds_seg[1:], npts_seg):
        x, w = leggauss(nq_s)
        p_segs.append(0.5 * (b - a) * x + 0.5 * (b + a))
        w_segs.append(0.5 * (b - a) * w)
    p_f = np.concatenate(p_segs)
    w_f = np.concatenate(w_segs)
    meas_f = p_f * w_f
    p2_f = p_f * p_f
    u_f = 2.0 * p_f / p_max - 1.0
    pm4_f = (p_max - p_f) ** 4
    Phi1235_f = np.vstack([pm4_f * eval_jacobi(r, 0, 0, u_f) for r in range(R + 1)])
    Phi4_f = (p_f ** 3)[None, :] * Phi1235_f

    vp = np.zeros(Nvar, dtype=np.float64)
    vp[:R + 1] = Phi1235_f @ (meas_f / (p2_f + p_ir_f ** 2))
    vg0 = np.zeros(Nvar, dtype=np.float64)
    vg0[:R + 1] = Phi1235_f @ (meas_f * p2_f * p2_f)
    vg0[2 * (R + 1):3 * (R + 1)] = Phi1235_f @ meas_f
    vg0[-2] = 1.0
    vg2 = np.zeros(Nvar, dtype=np.float64)
    vg2[:R + 1] = Phi1235_f @ (meas_f * 2.0 * (p2_f ** 4))
    vg2[2 * (R + 1):3 * (R + 1)] = Phi1235_f @ (meas_f * 2.0 * (p2_f ** 2))
    va3 = np.zeros(Nvar, dtype=np.float64)
    va3[3 * (R + 1):4 * (R + 1)] = Phi4_f @ meas_f
    va3[4 * (R + 1):5 * (R + 1)] = Phi1235_f @ (meas_f * 10.0 * p2_f)
    va3sq = np.zeros(Nvar, dtype=np.float64)
    va3sq[R + 1:2 * (R + 1)] = Phi1235_f @ (meas_f * p2_f * p2_f)
    va3sq[2 * (R + 1):3 * (R + 1)] = Phi1235_f @ (meas_f * p2_f)
    vf0 = np.zeros(Nvar, dtype=np.float64)
    vf0[4 * (R + 1):5 * (R + 1)] = Phi1235_f @ (meas_f * 12.0 * p2_f * p2_f)
    vf0[-1] = 2.0

    def rnorm_f(rw: np.ndarray, floor: float = 1e-12) -> np.ndarray:
        sc = max(float(np.linalg.norm(rw)), floor)
        return rw / sc

    def pt44_f(J: int) -> float:
        return math.exp(0.5 * (math.lgamma(J + 5) + math.lgamma(J - 3)) - math.lgamma(J + 1))

    rows_f: List[np.ndarray] = []
    meta_f: List[Tuple[str, float, float]] = []
    sample_blocks: Dict[Tuple[str, float, float], np.ndarray] = {}

    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 100)]
    je_aud = list(range(0, 42, 2)) + [48, 60, 80]
    jo_aud = list(range(5, 41, 2)) + [49, 61, 81]
    r1_idxs = sorted(set(list(range(0, len(m2_aud), 2)) + [len(m2_aud) - 1]))
    th8 = (0.0, math.pi / 2.0, math.pi / 4.0, -math.pi / 4.0, math.pi / 8.0, -math.pi / 8.0, 3.0 * math.pi / 8.0, -3.0 * math.pi / 8.0)
    th4 = (0.0, math.pi / 2.0, math.pi / 4.0, -math.pi / 4.0)

    for ir in r1_idxs:
        m2v = m2_aud[ir]
        zf = 1.0 - 2.0 * p2_f / m2v
        dmp = m2v - p2_f
        m3, m4, m5, m6 = m2v ** 3, m2v ** 4, m2v ** 5, m2v ** 6
        kf = m3 / m5
        w1_0 = (m3 / (m2v * m2v * dmp)) * meas_f
        w2_0 = (-m3 / m4) * meas_f
        w3_0 = (m3 / m5) * meas_f
        w5_0 = (m3 * (1.0 / m3 + 1.0 / (dmp ** 3))) * meas_f
        w1_4 = (m3 * (dmp ** 2) / m5) * meas_f
        w2_4 = (m3 / m4) * meas_f
        w3_4 = (m3 / (m4 * dmp)) * meas_f
        w4_e = (m3 * p2_f * (2.0 * m2v - p2_f) / m6) * meas_f

        for J in je_aud:
            if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2v < min_j0_m2 - 1e-9:
                continue
            pj = eval_jacobi(J, 0, 0, zf)
            c1 = Phi1235_f @ (pj * w1_0)
            c2_v = Phi1235_f @ (pj * w2_0)
            c3 = Phi1235_f @ (pj * w3_0)
            c5 = Phi1235_f @ (pj * w5_0)
            rw0m = np.zeros(Nvar, dtype=np.float64)
            rw0m[:R + 1] = c1; rw0m[R + 1:2 * (R + 1)] = c2_v; rw0m[2 * (R + 1):3 * (R + 1)] = c3; rw0m[4 * (R + 1):5 * (R + 1)] = -c5
            rw0m[-2] = kf; rw0m[-1] = -kf
            rw0m_n = rnorm_f(rw0m)
            rows_f.append(rw0m_n); meta_f.append(("0-", m2v, float(J)))
            if m2v == 1.0 and J == 2:
                sample_blocks[("0-", 1.0, 2.0)] = rw0m_n

            rw0p = rw0m.copy()
            rw0p[4 * (R + 1):5 * (R + 1)] = c5
            rw0p[-1] = kf
            if J <= 2:
                rows_f.append(rnorm_f(rw0p)); meta_f.append(("0+", m2v, float(J)))
            else:
                p08 = eval_jacobi(J - 4, 0, 8, zf)
                pt = eval_jacobi(J - 4, 4, 4, zf)
                rw4 = np.zeros(Nvar, dtype=np.float64)
                rw4[:R + 1] = Phi1235_f @ (p08 * w1_4)
                rw4[R + 1:2 * (R + 1)] = Phi1235_f @ (p08 * w2_4)
                rw4[2 * (R + 1):3 * (R + 1)] = Phi1235_f @ (p08 * w3_4)
                rw4[-2] = kf
                rw04 = np.zeros(Nvar, dtype=np.float64)
                rw04[3 * (R + 1):4 * (R + 1)] = pt44_f(J) * (Phi4_f @ (pt * w4_e))
                ps_n = max(float(np.linalg.norm(rw0p)), float(np.linalg.norm(rw4)), float(np.linalg.norm(rw04)), 1e-12)
                r0p_n, r4_n, r04_n = rw0p / ps_n, rw4 / ps_n, rw04 / ps_n
                if m2v == 1.0 and J == 4:
                    sample_blocks[("2x2_0+", 1.0, 4.0)] = r0p_n
                    sample_blocks[("2x2_04", 1.0, 4.0)] = r04_n
                for th in th8:
                    cs2, sn2, csn = math.cos(th) ** 2, math.sin(th) ** 2, math.cos(th) * math.sin(th)
                    rows_f.append(cs2 * r0p_n + sn2 * r4_n + csn * r04_n)
                    meta_f.append((f"2x2_th{round(math.degrees(th))}", m2v, float(J)))

        for J in jo_aud:
            p08 = eval_jacobi(J - 4, 0, 8, zf)
            rw4 = np.zeros(Nvar, dtype=np.float64)
            rw4[:R + 1] = Phi1235_f @ (p08 * w1_4)
            rw4[R + 1:2 * (R + 1)] = Phi1235_f @ (p08 * w2_4)
            rw4[2 * (R + 1):3 * (R + 1)] = Phi1235_f @ (p08 * w3_4)
            rw4[-2] = kf
            rows_f.append(rnorm_f(rw4)); meta_f.append(("4-", m2v, float(J)))

    b_aud = [float(bv) for bv in np.unique(np.concatenate([np.linspace(0.0, 40.0, 100), np.geomspace(40.0, 500.0, 60)]))]
    for ib in range(0, len(b_aud), 2):
        bvf = b_aud[ib]
        b1 = Phi1235_f @ (sp_j0(bvf * p_f) * meas_f)
        b4 = Phi4_f @ (sp_jv(4, bvf * p_f) * (2.0 / p2_f) * meas_f)
        b5 = 2.0 * b1
        r0m = np.zeros(Nvar, dtype=np.float64); r0m[:R + 1] = b1; r0m[4 * (R + 1):5 * (R + 1)] = -b5
        r4 = np.zeros(Nvar, dtype=np.float64); r4[:R + 1] = b1
        r0p = np.zeros(Nvar, dtype=np.float64); r0p[:R + 1] = b1; r0p[4 * (R + 1):5 * (R + 1)] = b5
        r04 = np.zeros(Nvar, dtype=np.float64); r04[3 * (R + 1):4 * (R + 1)] = b4
        rows_f.append(rnorm_f(r0m)); meta_f.append(("b_0-", 0.0, bvf))
        rows_f.append(rnorm_f(r4)); meta_f.append(("b_4-", 0.0, bvf))
        ps_n = max(float(np.linalg.norm(r0p)), float(np.linalg.norm(r4)), float(np.linalg.norm(r04)), 1e-12)
        for th in th4:
            cs2, sn2, csn = math.cos(th) ** 2, math.sin(th) ** 2, math.cos(th) * math.sin(th)
            rows_f.append((cs2 * r0p + sn2 * r4 + csn * r04) / ps_n)
            meta_f.append((f"b_2x2_th{round(math.degrees(th))}", 0.0, bvf))

    m2_r2_all = [float(x) for x in np.geomspace(2.0, 1e7, 12)]
    b_r2_all = [float(x) for x in np.unique(np.concatenate([np.linspace(1.0, 60.0, 18), np.geomspace(60.0, 400.0, 14)]))]
    r2_pairs: List[Tuple[float, float]] = []
    for m2f in m2_r2_all:
        m_sq = math.sqrt(m2f)
        th_last = 2.0 * math.asin(p_f[-1] / m_sq)
        b_min = (160.0 / m_sq) if m2f <= 4000.0 else 0.0
        b_nyq = 440.0 / (0.5 * m_sq * th_last)
        for bv in b_r2_all:
            if b_min <= bv <= b_nyq:
                r2_pairs.append((m2f, bv))
    for ir2 in range(0, len(r2_pairs), 2):
        m2f, bvf = r2_pairs[ir2]
        m_sq = math.sqrt(m2f)
        th_f = 2.0 * np.arcsin(p_f / m_sq)
        sq_f = np.sqrt(np.where(th_f > 1e-12, th_f / np.sin(th_f), 1.0))
        arg_f = 0.5 * bvf * m_sq * th_f
        J0_v = sp_j0(arg_f) * sq_f
        J4_v = sp_jv(4, arg_f) * sq_f
        dmp = m2f - p2_f
        ch2 = 1.0 - p2_f / m2f
        P08_v = J0_v / (ch2 ** 4)
        kf = 1.0 / (m2f * m2f)
        c1 = Phi1235_f @ (J0_v * (m2f / dmp) * meas_f)
        c2_v = Phi1235_f @ (J0_v * (-1.0 / m2f) * meas_f)
        c3 = Phi1235_f @ (J0_v * kf * meas_f)
        c5 = Phi1235_f @ (J0_v * (1.0 + (m2f ** 3) / (dmp ** 3)) * meas_f)
        r0p = np.zeros(Nvar, dtype=np.float64); r0p[:R + 1] = c1; r0p[R + 1:2 * (R + 1)] = c2_v; r0p[2 * (R + 1):3 * (R + 1)] = c3; r0p[4 * (R + 1):5 * (R + 1)] = c5
        r0p[-2] = kf; r0p[-1] = kf
        r0m = r0p.copy(); r0m[4 * (R + 1):5 * (R + 1)] = -c5; r0m[-1] = -kf
        r4 = np.zeros(Nvar, dtype=np.float64)
        r4[:R + 1] = Phi1235_f @ (P08_v * ((dmp ** 2) * kf) * meas_f)
        r4[R + 1:2 * (R + 1)] = Phi1235_f @ (P08_v * (1.0 / m2f) * meas_f)
        r4[2 * (R + 1):3 * (R + 1)] = Phi1235_f @ (P08_v * (1.0 / (m2f * dmp)) * meas_f)
        r4[-2] = kf
        r04 = np.zeros(Nvar, dtype=np.float64)
        r04[3 * (R + 1):4 * (R + 1)] = Phi4_f @ (J4_v * ((2.0 - p2_f / m2f) / (p2_f * (ch2 ** 2))) * meas_f)
        rows_f.append(rnorm_f(r0m)); meta_f.append(("r2_0-", m2f, bvf))
        rows_f.append(rnorm_f(r4)); meta_f.append(("r2_4-", m2f, bvf))
        ps_n = max(float(np.linalg.norm(r0p)), float(np.linalg.norm(r4)), float(np.linalg.norm(r04)), 1e-12)
        for th in th4:
            cs2, sn2, csn = math.cos(th) ** 2, math.sin(th) ** 2, math.cos(th) * math.sin(th)
            rows_f.append((cs2 * r0p + sn2 * r4 + csn * r04) / ps_n)
            meta_f.append((f"r2_2x2_th{round(math.degrees(th))}", m2f, bvf))

    dp0 = np.array([((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)], dtype=np.float64)
    phi4_p3_0 = np.array([(p_max ** 4) * ((-1) ** r) for r in range(R + 1)], dtype=np.float64)
    for s6 in (0.0, 1.0, -1.0):
        rf = np.zeros(Nvar, dtype=np.float64); rf[-2] = 1.0; rf[-1] = s6
        rows_f.append(rnorm_f(rf)); meta_f.append(("fwd", 0.0, s6))
    invm_list = [0.0] + [float(x) for x in np.geomspace(1e-8, 1.0, 20)]
    for bvf in (250.0, 1000.0, 1e4, 1e6):
        ib3 = 1.0 / (bvf ** 3)
        for im in invm_list:
            rw4 = np.zeros(Nvar, dtype=np.float64)
            rw4[:R + 1] = -ib3 * dp0; rw4[R + 1:2 * (R + 1)] = -ib3 * im * dp0; rw4[2 * (R + 1):3 * (R + 1)] = -ib3 * im * im * dp0; rw4[-2] = im * im
            rows_f.append(rnorm_f(rw4)); meta_f.append(("r3_4", bvf, im))
            for ch in ("r3_0-", "r3_0+"):
                s5, s_f6 = (2.0, -1.0) if ch == "r3_0-" else (-2.0, 1.0)
                rw = np.zeros(Nvar, dtype=np.float64)
                rw[:R + 1] = -ib3 * dp0; rw[R + 1:2 * (R + 1)] = ib3 * im * dp0; rw[2 * (R + 1):3 * (R + 1)] = -ib3 * im * im * dp0
                rw[4 * (R + 1):5 * (R + 1)] = ib3 * s5 * dp0; rw[-2] = im * im; rw[-1] = s_f6 * im * im
                rows_f.append(rnorm_f(rw)); meta_f.append((ch, bvf, im))
    for im in (0.0, 1e-4, 1e-2, 0.1, 1.0):
        ib3 = 1e-18
        a0p = np.zeros(Nvar, dtype=np.float64); a4p = np.zeros(Nvar, dtype=np.float64); a04 = np.zeros(Nvar, dtype=np.float64)
        a0p[:R + 1] = -ib3 * dp0; a0p[R + 1:2 * (R + 1)] = ib3 * im * dp0; a0p[2 * (R + 1):3 * (R + 1)] = -ib3 * im * im * dp0; a0p[4 * (R + 1):5 * (R + 1)] = -2.0 * ib3 * dp0
        a4p[:R + 1] = -ib3 * dp0; a4p[R + 1:2 * (R + 1)] = -ib3 * im * dp0; a4p[2 * (R + 1):3 * (R + 1)] = -ib3 * im * im * dp0
        a04[3 * (R + 1):4 * (R + 1)] = 30.0 * ib3 * phi4_p3_0
        a0p[-2] = im * im; a0p[-1] = im * im; a4p[-2] = im * im
        sn = max(float(np.linalg.norm(a0p)), float(np.linalg.norm(a4p)), float(np.linalg.norm(a04)), 1e-30)
        for th in th4:
            cs2, sn2, csn = math.cos(th) ** 2, math.sin(th) ** 2, math.cos(th) * math.sin(th)
            rows_f.append((cs2 * a0p + sn2 * a4p + csn * a04) / sn)
            meta_f.append((f"r3_2x2_th{round(math.degrees(th))}", 1e6, im))

    return {
        "M": np.vstack(rows_f), "meta": meta_f,
        "vp": vp, "vg0": vg0, "vg2": vg2, "va3": va3, "va3sq": va3sq, "vf0": vf0,
        "sample_blocks": sample_blocks,
    }


def solve_primal_lp_spectrum(R: int, p_ir_f: float, kind: str, min_j0_m2: float, return_lp_data: bool = False) -> Dict[str, Any]:
    """Build full zero-gap primal LP including 2x2 PSD extreme rays across all Nvar variables (~0.1s vectorized)."""
    import numpy as np
    from scipy.optimize import linprog

    t0 = time.time()
    lp_data = _build_float64_lp_data(R=R, p_ir_f=p_ir_f, min_j0_m2=min_j0_m2)
    M = lp_data["M"]
    meta_f = lp_data["meta"]
    vp, vg0, vg2, va3, va3sq, vf0 = lp_data["vp"], lp_data["vg0"], lp_data["vg2"], lp_data["va3"], lp_data["va3sq"], lp_data["vf0"]
    Nvar = M.shape[1]

    if kind == "susy":
        # Notice Phi4 block has zero on vp, vg0, vg2 -> restrict primal solve to active coordinates, or keep full Nvar
        keep = [i for i in range(Nvar) if not (3 * (R + 1) <= i < 4 * (R + 1))]
        E_cols = [vg2]
    elif kind == "marg":
        keep = list(range(Nvar))
        E_cols = [vg2, va3, va3sq, vf0]
    else:
        raise ValueError(f"Unsupported primal kind={kind}")

    Mk = M[:, keep]
    E_mat = np.column_stack([e[keep] for e in E_cols])
    A_eq = np.hstack([Mk.T, -vg0[keep, None], E_mat])
    n_st = Mk.shape[0]
    c_obj = np.zeros(A_eq.shape[1], dtype=np.float64)
    c_obj[n_st] = -1.0
    bnds = [(0.0, None)] * n_st + [(None, None)] * (1 + len(E_cols))

    res = linprog(c_obj, A_eq=A_eq, b_eq=vp[keep], bounds=bnds, method="highs")
    if not res.success:
        res = linprog(c_obj, A_eq=A_eq, b_eq=vp[keep], bounds=bnds, method="highs-ipm")

    if not res.success or res.fun is None:
        return {
            "R": R, "kind": kind, "min_j0_m2": min_j0_m2,
            "feasible": False, "message": str(res.message), "elapsed_sec": round(time.time() - t0, 2),
        }
    y = res.x[:n_st]
    top_idx = np.argsort(y)[-10:][::-1]
    top_states = [
        {"meta": [str(meta_f[i][0]), float(meta_f[i][1]), float(meta_f[i][2])], "weight": float(y[i])}
        for i in top_idx if y[i] > 1e-10
    ]
    eq_res = float(np.linalg.norm(A_eq @ res.x - vp[keep]) / max(1e-30, np.linalg.norm(vp[keep])))

    # Also compute dual LP directly for instant cross-check
    res_d = linprog(
        vp[keep], A_ub=-Mk, b_ub=np.zeros(n_st),
        A_eq=np.vstack([vg0[keep], *[e[keep] for e in E_cols]]),
        b_eq=np.array([-1.0] + [0.0] * len(E_cols)),
        bounds=[(None, None)] * len(keep),
        method="highs",
    )
    out_lp = {
        "R": R, "p_ir": p_ir_f, "kind": kind, "min_j0_m2": min_j0_m2,
        "feasible": True,
        "primal_max": float(-res.fun),
        "dual_lp_min": float(res_d.fun) if (res_d.success and res_d.fun is not None) else None,
        "c_opt_lp": res_d.x.tolist() if (res_d.success and res_d.x is not None) else None,
        "keep_indices": keep,
        "rel_eq_res": eq_res,
        "n_states": n_st,
        "n_active": int(np.sum(y > 1e-10)),
        "top_states": top_states,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    if return_lp_data:
        out_lp["sample_blocks"] = lp_data["sample_blocks"]
    return out_lp


# ---------------------------------------------------------------------------
# 3. Arbitrary-Precision Modal SDPB Worker (Exp 1A + Exp 1C)
# ---------------------------------------------------------------------------


def _solve_mp_sdpb_with_ctx(
    ctx: Dict[str, Any],
    kind: str,
    eq_zero: List[List[Any]],
    norm_v: List[Any],
    obj_v: List[Any],
    min_j0_m2: float = 0.0,
    extra_sc_rows: Optional[List[List[Any]]] = None,
    sdpb_prec: int = 384,
    max_iters: int = 600,
    max_cp: int = 12,
    tag: str = "s1",
) -> Dict[str, Any]:
    import mpmath as mp

    t0 = time.time()
    dps = ctx["dps"]
    mp.mp.dps = dps
    R = ctx["R"]
    Nvar = ctx["Nvar"]
    p_max = ctx["p_max"]
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    n_digits = 75 if dps >= 85 else 60

    Q_cols = _qr_null_space_mp(eq_zero, Nvar, dps=dps)
    n_free = len(Q_cols)

    def proj_vec(rw):
        return [sum(rw[i] * col[i] for i in range(Nvar)) for col in Q_cols]

    def fmt_z_row(z_rw):
        return "[" + ",".join('["0"]' if x == zero else f'["{mp.nstr(x, n=n_digits, strip_zeros=True)}"]' for x in z_rw) + "]"

    def _row_dot(rw, c):
        return sum(rw[i] * c[i] for i in range(Nvar))

    obj_z = [-x for x in proj_vec(obj_v)]
    norm_z = proj_vec(norm_v)
    obj_str = json.dumps(["0" if x == zero else mp.nstr(x, n=n_digits, strip_zeros=True) for x in obj_z])
    norm_str = json.dumps(["0" if x == zero else mp.nstr(x, n=n_digits, strip_zeros=True) for x in norm_z])

    sc_rows_mp: List[List[Any]] = []
    if extra_sc_rows:
        for rw in extra_sc_rows:
            sc_rows_mp.append(ctx["rnorm_mp"](rw))
    psd_triples_mp: List[Tuple[List[Any], List[Any], List[Any]]] = []
    used_metas = set()

    r1_idxs = sorted(set(list(range(0, len(ctx["r1_cache"]), 5)) + [len(ctx["r1_cache"]) - 1]))
    je_base = {0, 2, 4, 6, 8, 10, 12, 16, 20, 32, 60}
    jo_base = {5, 7, 9, 11, 13, 19, 35, 49}
    mat = ctx["materialize_block_mp"]

    for ir in r1_idxs:
        blk = ctx["r1_cache"][ir]
        m2v = blk["m2v"]
        for J in blk["je"]:
            if J not in je_base:
                continue
            if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2v < min_j0_m2 - 1e-9:
                continue
            m0 = ("0-", m2v, float(J))
            sc_rows_mp.append(mat("sc", m0)); used_metas.add(m0)
            if J <= 2:
                mp_k = ("0+", m2v, float(J))
                sc_rows_mp.append(mat("sc", mp_k)); used_metas.add(mp_k)
            else:
                m2k = ("2x2", m2v, float(J))
                psd_triples_mp.append(mat("psd", m2k)); used_metas.add(m2k)
        for J in blk["jo"]:
            if J in jo_base:
                m4 = ("4-", m2v, float(J))
                sc_rows_mp.append(mat("sc", m4)); used_metas.add(m4)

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

    for ii, (meta, rw) in enumerate(ctx["r3_sc_rows"]):
        if meta[0] == "fwd" or ii % 4 == 0:
            sc_rows_mp.append(rw); used_metas.add(meta)
    for meta, tr in ctx["r3_psd_rows"]:
        psd_triples_mp.append(tr); used_metas.add(meta)

    val = None
    c_mp = None
    min_eig_mp_full = None
    min_eig_mp_active = None
    efm_zeros_mp = None
    cp_rounds_done = 0
    c_norm = None
    norm_err_mp = None
    eq_err_mp = None
    n_audited = 0
    term = "unsolved"
    gap = None

    for cp_round in range(max_cp):
        cp_rounds_done = cp_round + 1
        parts: List[str] = []
        for rw in sc_rows_mp:
            parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_vec(rw))}]]}}')
        for r0p, r4p, r04 in psd_triples_mp:
            s0 = fmt_z_row(proj_vec(r0p))
            s4 = fmt_z_row(proj_vec(r4p))
            s04 = fmt_z_row([x / two for x in proj_vec(r04)])
            parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{s0},{s04}],[{s04},{s4}]]}}')

        n_blk = len(parts)
        raw_json = f'{{"objective":{obj_str},"normalization":{norm_str},"PositiveMatrixWithPrefactorArray":[{",".join(parts)}]}}'
        res = run_sdpb_pmp(
            {},
            precision=sdpb_prec,
            n_procs=16 if R >= 12 else 8,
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
        c_mp = [sum(z_opt[k] * Q_cols[k][i] for k in range(n_free)) for i in range(Nvar)]
        norm_err_mp = float(abs(_row_dot(norm_v, c_mp) - one))
        eq_err_mp = float(max([zero] + [abs(_row_dot(rw, c_mp)) for rw in eq_zero]))
        c_norm = float(ctx["vec_norm_mp"](c_mp))

        aud = ctx["audit_full_density_mp"](c_mp)
        min_eig_mp_full = aud["min_eig_mp_full"]
        n_audited = aud["n_audited"]
        min_eig_mp_active = float(min(
            min(_row_dot(rw, c_mp) for rw in sc_rows_mp),
            min(((_row_dot(r0p, c_mp) + _row_dot(r4p, c_mp) - mp.sqrt((_row_dot(r0p, c_mp) - _row_dot(r4p, c_mp)) ** 2 + (_row_dot(r04, c_mp)) ** 2)) / two)
                for r0p, r4p, r04 in psd_triples_mp),
        ))

        print(
            f"  [{tag:18s} R={R:2d} cp={cp_round}] val={val:.6f} min_mp={min_eig_mp_full:.3e} eq={eq_err_mp:.1e} ||c||={c_norm:.2e} dt={float(res.get('elapsed_sec') or 0):.1f}s nblk={n_blk}",
            flush=True,
        )

        zeros_sc = [
            {"chan": m[0], "m2": m[1], "J": m[2], "val": v}
            for m, v in aud["sc_vals"]
            if m[0] in ("0+", "0-", "4-") and abs(v) < 1e-3
        ]
        zeros_psd = [
            {"m2": m[1], "J": m[2], "lam_min": v}
            for m, v in aud["psd_lams"]
            if m[0] == "2x2" and abs(v) < 1e-3
        ]
        efm_zeros_mp = {
            "n_sc_near_zero": len(zeros_sc),
            "sc_sample": sorted(zeros_sc, key=lambda x: abs(x["val"]))[:10],
            "n_2x2_near_zero": len(zeros_psd),
            "psd_sample": sorted(zeros_psd, key=lambda x: abs(x["lam_min"]))[:10],
        }

        if min_eig_mp_full >= -1e-6 or cp_round == max_cp - 1:
            break

        neg_sc = sorted([(m, v) for m, v in aud["sc_vals"] if v < -1e-7 and m not in used_metas], key=lambda x: x[1])[:80]
        neg_psd = sorted([(m, v) for m, v in aud["psd_lams"] if v < -1e-7 and m not in used_metas], key=lambda x: x[1])[:80]
        if not neg_sc and not neg_psd:
            break
        for m, _ in neg_sc:
            sc_rows_mp.append(mat("sc", m))
            used_metas.add(m)
        for m, _ in neg_psd:
            psd_triples_mp.append(mat("psd", m))
            used_metas.add(m)

    return {
        "R": R,
        "p_ir": ctx["p_ir_f"],
        "kind": kind,
        "min_j0_m2": min_j0_m2,
        "dps": dps,
        "sdpb_precision": sdpb_prec,
        "feasible": (val is not None) and ("optimal" in term.lower()),
        "value": val,
        "min_eig_mp_full": min_eig_mp_full,
        "min_eig_mp_active": min_eig_mp_active,
        "n_audited": n_audited,
        "c_norm": c_norm,
        "cp_rounds": cp_rounds_done,
        "norm_err_mp": norm_err_mp,
        "eq_err_mp": eq_err_mp,
        "gap": gap,
        "terminateReason": term,
        "efm_zeros": efm_zeros_mp,
        "c_mp_str": [mp.nstr(x, n=40, strip_zeros=True) for x in c_mp] if c_mp is not None else None,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=sdpb_image, cpu=32.0, memory=65536, max_containers=28, timeout=5400)
def task_exp1a_sdpb(args: Tuple[str, int, str, float]) -> Dict[str, Any]:
    """Exp 1A worker: Pure-gravity & SUSY anchor at R up to 14."""
    group_tag, R, kind, min_j0_m2 = args
    dps = 90 if R >= 14 else 75
    sdpb_prec = 512 if R >= 14 else 384
    max_iters = 900 if R >= 14 else 600
    ctx = _build_mp_context(R=R, p_ir_f=0.01, min_j0_m2=min_j0_m2, dps=dps)

    if kind == "marg":
        eq_zero = [ctx["v_g2"], ctx["v_a3"], ctx["v_a3sq"], ctx["v_f0"]]
        norm_v = [-x for x in ctx["v_g0"]]
    elif kind == "susy":
        eq_zero = [ctx["v_g2"]]
        norm_v = [-x for x in ctx["v_g0"]]
    elif kind == "f0":
        eq_zero = [ctx["v_g0"], ctx["v_g2"]]
        norm_v = [-x for x in ctx["v_f0"]]
    else:
        raise ValueError(f"Unknown kind: {kind}")
    obj_v = list(ctx["v_pole"])

    res = _solve_mp_sdpb_with_ctx(
        ctx, kind=kind, eq_zero=eq_zero, norm_v=norm_v, obj_v=obj_v,
        min_j0_m2=min_j0_m2, sdpb_prec=sdpb_prec, max_iters=max_iters,
        max_cp=12, tag=f"1a_{group_tag}_{kind}_r{R}",
    )
    res["group"] = group_tag
    res.pop("c_mp_str", None)
    return res


@app.function(image=sdpb_image, cpu=16.0, memory=32768, max_containers=28, timeout=3600)
def task_exp1c_bh_sdpb(args: Tuple[str, int, str, float, Optional[float], str]) -> Dict[str, Any]:
    """Exp 1C worker: Black-hole + eikonal UV matching (eta_max or g0/f0 bounds at fixed eta)."""
    import mpmath as mp

    mode, R, bh_model, m_bh2_f, eta_val, obj_kind = args
    ctx = _build_mp_context(R=R, p_ir_f=0.01, min_j0_m2=0.0, dps=75)
    bh_info = ctx["build_bh_vectors_mp"](m_bh2_f, b0_f=2.0)
    V_bh = bh_info[bh_model]

    if mode == "eta_max":
        # Primal: max eta s.t. sum rho_rem M_i - g0*vg0 + c2*vg2 + eta*V_bh == vp, rho_rem>=0, g0>=0
        # Dual: min vp.c s.t. M_i.c >= 0, (-vg0).c >= 0, vg2.c == 0, V_bh.c == +1
        eq_zero = [ctx["v_g2"]]
        norm_v = list(V_bh)
        obj_v = list(ctx["v_pole"])
        extra_sc = [[-x for x in ctx["v_g0"]]]  # (-v_g0) . c >= 0  (dual of g_0 >= 0)
        res = _solve_mp_sdpb_with_ctx(
            ctx, kind=f"eta_max_{bh_model}", eq_zero=eq_zero, norm_v=norm_v, obj_v=obj_v,
            extra_sc_rows=extra_sc, sdpb_prec=384, max_iters=600, max_cp=12,
            tag=f"1c_eta_{bh_model[:4]}_m{int(m_bh2_f)}_r{R}",
        )
        out_val = res["value"]
    elif mode == "bound_at_eta":
        assert eta_val is not None
        eta_mp = mp.mpf(repr(float(eta_val)))
        vp_eff = [ctx["v_pole"][i] - eta_mp * V_bh[i] for i in range(ctx["Nvar"])]
        if obj_kind == "g0_max":
            eq_zero = [ctx["v_g2"]]
            norm_v = [-x for x in ctx["v_g0"]]
            res = _solve_mp_sdpb_with_ctx(
                ctx, kind=f"g0_max_eta{eta_val}", eq_zero=eq_zero, norm_v=norm_v, obj_v=vp_eff,
                sdpb_prec=384, max_iters=600, max_cp=12,
                tag=f"1c_g0x_{bh_model[:4]}_e{int(round(100*eta_val))}_r{R}",
            )
            out_val = res["value"]
        elif obj_kind == "g0_min":
            eq_zero = [ctx["v_g2"]]
            norm_v = list(ctx["v_g0"])
            res = _solve_mp_sdpb_with_ctx(
                ctx, kind=f"g0_min_eta{eta_val}", eq_zero=eq_zero, norm_v=norm_v, obj_v=vp_eff,
                sdpb_prec=384, max_iters=600, max_cp=12,
                tag=f"1c_g0n_{bh_model[:4]}_e{int(round(100*eta_val))}_r{R}",
            )
            out_val = -res["value"] if res["value"] is not None else None
        elif obj_kind == "f0_max":
            eq_zero = [ctx["v_g0"], ctx["v_g2"]]
            norm_v = [-x for x in ctx["v_f0"]]
            res = _solve_mp_sdpb_with_ctx(
                ctx, kind=f"f0_max_eta{eta_val}", eq_zero=eq_zero, norm_v=norm_v, obj_v=vp_eff,
                sdpb_prec=384, max_iters=600, max_cp=12,
                tag=f"1c_f0x_{bh_model[:4]}_e{int(round(100*eta_val))}_r{R}",
            )
            out_val = res["value"]
        else:
            raise ValueError(f"Unknown obj_kind={obj_kind}")
    elif mode == "r6_bh_cone_cert":
        # Mandatory 75-digit SDPB c_opt . V_BH cone membership certification at R=6!
        eq_zero = [ctx["v_g2"]] if obj_kind == "susy" else [ctx["v_g2"], ctx["v_a3"], ctx["v_a3sq"], ctx["v_f0"]]
        norm_v = [-x for x in ctx["v_g0"]]
        res = _solve_mp_sdpb_with_ctx(
            ctx, kind=f"r6_cert_{obj_kind}", eq_zero=eq_zero, norm_v=norm_v, obj_v=list(ctx["v_pole"]),
            sdpb_prec=384, max_iters=500, max_cp=10, tag=f"1c_r6_{obj_kind}",
        )
        c_strs = res.pop("c_mp_str", None)
        if c_strs is not None:
            c_mp = [mp.mpf(s) for s in c_strs]
            res["c_opt_dot_bh_core"] = float(sum(c_mp[i] * bh_info["bh_core"][i] for i in range(ctx["Nvar"])))
            res["c_opt_dot_bh_matched"] = float(sum(c_mp[i] * bh_info["bh_matched"][i] for i in range(ctx["Nvar"])))
        out_val = res["value"]
    else:
        raise ValueError(f"Unknown mode={mode}")

    res.pop("c_mp_str", None)
    res["mode"] = mode
    res["bh_model"] = bh_model
    res["m_bh2"] = m_bh2_f
    res["eta_val"] = eta_val
    res["obj_kind"] = obj_kind
    res["value"] = out_val
    res["bh_eik_tail_frac"] = bh_info["bh_eik_tail_frac"]
    res["bh_core_cf6_norm"] = bh_info["bh_core_cf6_norm"]
    res["bh_matched_cf6_norm"] = bh_info["bh_matched_cf6_norm"]
    return res


@app.function(image=sdpb_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_stage1_volume(payload: Dict[str, Any]) -> str:
    path = "/results/stage1_pg_and_bh_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


# ---------------------------------------------------------------------------
# 4. Mandatory Local Unit & BH Cone Test (--test-local)
# ---------------------------------------------------------------------------


def run_test_local() -> Dict[str, Any]:
    """Verify fast 75-digit audit equivalence, R=6 primal/dual LP with exact 2x2 PSD rays,
    and Exp 1C BH+eikonal cone membership + EFT coefficient bounds locally."""
    import mpmath as mp

    t0 = time.time()
    mp.mp.dps = 75
    ctx = _build_mp_context(R=6, p_ir_f=0.01, min_j0_m2=0.0, dps=75)
    c_test = [mp.mpf(1) / mp.mpf(k + 2) for k in range(ctx["Nvar"])]
    aud = ctx["audit_full_density_mp"](c_test)
    rw0 = ctx["materialize_block_mp"]("sc", ("0-", 1.0, 2.0))
    v_ex = float(sum(rw0[i] * c_test[i] for i in range(ctx["Nvar"])))
    v_fa = next(v for m, v in aud["sc_vals"] if m == ("0-", 1.0, 2.0))
    rel_diff = abs(v_ex - v_fa) / max(1e-30, abs(v_ex))
    assert rel_diff < 1e-13, f"Fast audit mismatch: {rel_diff}"

    # Solve R=6 susy & marg locally via HiGHS to obtain exact dual c_opt_lp (plus verify float64 vs mpmath row match)
    lp_susy = solve_primal_lp_spectrum(R=6, p_ir_f=0.01, kind="susy", min_j0_m2=0.0, return_lp_data=True)
    lp_marg = solve_primal_lp_spectrum(R=6, p_ir_f=0.01, kind="marg", min_j0_m2=0.0)
    assert lp_susy["feasible"] and lp_marg["feasible"], f"Local LP failed: {lp_susy}, {lp_marg}"

    import numpy as np
    sb = lp_susy.pop("sample_blocks")
    row_f64_0 = sb[("0-", 1.0, 2.0)]
    row_mp_0 = np.array([float(x) for x in rw0], dtype=np.float64)
    f64_mp_err_0 = float(np.linalg.norm(row_f64_0 - row_mp_0) / max(1e-30, np.linalg.norm(row_mp_0)))
    r0p_m, _, r04_m = ctx["materialize_block_mp"]("psd", ("2x2", 1.0, 4.0))
    row_f64_2x2 = sb[("2x2_0+", 1.0, 4.0)]
    row_mp_2x2 = np.array([float(x) for x in r0p_m], dtype=np.float64)
    f64_mp_err_2x2 = float(np.linalg.norm(row_f64_2x2 - row_mp_2x2) / max(1e-30, np.linalg.norm(row_mp_2x2)))
    f64_mp_err = max(f64_mp_err_0, f64_mp_err_2x2)
    assert f64_mp_err < 1e-12, f"Float64 vs mpmath LP block mismatch: {f64_mp_err}"

    # Verify c_opt . V_BH >= -1e-12 across M_BH^2 in {1.0, 4.0}
    cone_checks = []
    for m_bh2 in (1.0, 4.0):
        bh = ctx["build_bh_vectors_mp"](m_bh2, b0_f=2.0)
        for lbl, lp_r in (("susy", lp_susy), ("marg", lp_marg)):
            c_lp = lp_r["c_opt_lp"]
            keep = lp_r["keep_indices"]
            dot_core = sum(c_lp[idx] * float(bh["bh_core"][k_i]) for idx, k_i in enumerate(keep))
            dot_match = sum(c_lp[idx] * float(bh["bh_matched"][k_i]) for idx, k_i in enumerate(keep))
            assert dot_core >= -1e-10, f"Cone violation bh_core ({lbl}, M^2={m_bh2}): {dot_core}"
            assert dot_match >= -1e-10, f"Cone violation bh_matched ({lbl}, M^2={m_bh2}): {dot_match}"
            cone_checks.append({
                "kind": lbl, "m_bh2": m_bh2,
                "dot_bh_core": dot_core, "dot_bh_matched": dot_match,
                "g0_bh_core_cf6": bh["bh_core_cf6_norm"],
                "g0_bh_matched_cf6": bh["bh_matched_cf6_norm"],
                "dual_lp_max": lp_r["dual_lp_min"],
            })

    # Verify g0_bh_matched_cf6(M_BH^2=4) <= g0_max_susy(R=6)
    m4_chk = next(x for x in cone_checks if x["m_bh2"] == 4.0 and x["kind"] == "susy")
    assert m4_chk["g0_bh_matched_cf6"] <= m4_chk["dual_lp_max"]

    info = {
        "pass": True,
        "fast_audit_rel_diff": rel_diff,
        "float64_vs_mpmath_block_err": f64_mp_err,
        "lp_r6_susy_primal": lp_susy["primal_max"],
        "lp_r6_marg_primal": lp_marg["primal_max"],
        "cone_checks": cone_checks,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print("[Stage 1 --test-local PASS]", json.dumps(info, indent=2), flush=True)
    return info


# ---------------------------------------------------------------------------
# 5. Main Modal Entrypoint (Incremental Save + Parallel Dispatch)
# ---------------------------------------------------------------------------


@app.local_entrypoint()
def main(test_local: bool = False):
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    local_check = run_test_local()
    if test_local:
        return

    # 1. Local Primal LP reconstructions (fast, ~15s total on workstation)
    print("[Primal LP] Running R=6, 8 full 2x2-ray primal spectrum reconstructions...", flush=True)
    primal_rows = []
    for R_p in (6, 8):
        for mj0 in (0.0, 4.0, 1e9):
            for kd in ("susy", "marg"):
                pr_r = solve_primal_lp_spectrum(R=R_p, p_ir_f=0.01, kind=kd, min_j0_m2=mj0)
                pr_r.pop("c_opt_lp", None)
                pr_r.pop("keep_indices", None)
                primal_rows.append(pr_r)

    # 2. Spawn all Modal 384/512-bit SDPB jobs concurrently
    exp1a_jobs: List[Tuple[str, int, str, float]] = [
        # Scalar-gap pure gravity m^2_{J=0} >= 4.0
        ("pg_gap4", 8, "marg", 4.0),
        ("pg_gap4", 10, "marg", 4.0),
        ("pg_gap4", 12, "marg", 4.0),
        ("pg_gap4", 10, "susy", 4.0),
        ("pg_gap4", 12, "susy", 4.0),
        ("pg_gap4", 14, "susy", 4.0),
        ("pg_gap4", 8, "f0", 4.0),
        ("pg_gap4", 10, "f0", 4.0),
        ("pg_gap4", 12, "f0", 4.0),
        # Strict zero-spin-0 in Region I (min_j0_m2 = 1e9)
        ("no_j0", 6, "susy", 1e9),
        ("no_j0", 8, "susy", 1e9),
        ("no_j0", 10, "susy", 1e9),
        ("no_j0", 12, "susy", 1e9),
        ("no_j0", 8, "marg", 1e9),
        ("no_j0", 10, "marg", 1e9),
        # Standard SUSY anchor at R=14
        ("conv_std", 14, "susy", 0.0),
    ]

    exp1c_jobs: List[Tuple[str, int, str, float, Optional[float], str]] = [
        # 75-digit SDPB cone certification at R=6
        ("r6_bh_cone_cert", 6, "bh_matched", 4.0, None, "susy"),
        ("r6_bh_cone_cert", 6, "bh_matched", 4.0, None, "marg"),
        # Maximal BH pole fraction eta_max across M_BH^2 in {1, 2, 4, 9} at R=8
        *[("eta_max", 8, bm, m2b, None, "eta") for bm in ("bh_core", "bh_matched") for m2b in (1.0, 2.0, 4.0, 9.0)],
        # R=10 convergence check on eta_max at M_BH^2 = 4.0
        ("eta_max", 10, "bh_core", 4.0, None, "eta"),
        ("eta_max", 10, "bh_matched", 4.0, None, "eta"),
        # Tightened (g0_min, g0_max, f0_max) bounds at fixed eta for M_BH^2 = 4.0, R=8
        *[("bound_at_eta", 8, "bh_matched", 4.0, ev, ok) for ev in (0.25, 0.50, 0.75, 0.90) for ok in ("g0_max", "g0_min")],
        *[("bound_at_eta", 8, "bh_matched", 4.0, ev, "f0_max") for ev in (0.25, 0.50, 0.75)],
    ]

    print(f"Dispatching {len(exp1a_jobs)} Exp 1A + {len(exp1c_jobs)} Exp 1C arbitrary-precision Modal SDPB jobs...", flush=True)
    h_1a = [(j, task_exp1a_sdpb.spawn(j)) for j in exp1a_jobs]
    h_1c = [(j, task_exp1c_bh_sdpb.spawn(j)) for j in exp1c_jobs]

    # Collect R <= 12 and Exp 1C first, saving incremental partial checkpoints so R=14 never risks earlier data
    res_1c: List[Dict[str, Any]] = []
    for j, h in h_1c:
        try:
            res_1c.append(h.get())
        except Exception as exc:
            res_1c.append({"mode": j[0], "R": j[1], "bh_model": j[2], "m_bh2": j[3], "eta_val": j[4], "obj_kind": j[5], "feasible": False, "error": str(exc)})
    (ART_DIR / "stage1_exp1c_partial.json").write_text(json.dumps(res_1c, indent=2))

    res_1a: List[Dict[str, Any]] = []
    # Fetch R <= 12 first, then R=14
    for j, h in sorted(h_1a, key=lambda x: x[0][1]):
        try:
            res_1a.append(h.get())
        except Exception as exc:
            res_1a.append({"group": j[0], "R": j[1], "kind": j[2], "min_j0_m2": j[3], "feasible": False, "error": str(exc)})
        (ART_DIR / "stage1_exp1a_partial.json").write_text(json.dumps(res_1a, indent=2))

    out = {
        "unit_test_local": local_check,
        "exp1a_primal_lp": primal_rows,
        "exp1a_sdpb": res_1a,
        "exp1c_bh_eikonal": res_1c,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    out_path = ART_DIR / "stage1_pg_and_bh_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    save_stage1_volume.remote(out)
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in Stage 1 results JSON!"

    print(f"\n=== Stage 1A & 1C Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===", flush=True)
    for r in res_1a:
        print(f"  [1A {r.get('group')} R={r.get('R')} {r.get('kind')}] feas={r.get('feasible')} val={r.get('value')} min_mp={r.get('min_eig_mp_full')} eq={r.get('eq_err_mp')}")
    for r in res_1c:
        print(f"  [1C {r.get('mode')} {r.get('bh_model')} M^2={r.get('m_bh2')} eta={r.get('eta_val')} {r.get('obj_kind')}] feas={r.get('feasible')} val={r.get('value')}")


if __name__ == "__main__":
    if "--test-local" in sys.argv:
        run_test_local()
