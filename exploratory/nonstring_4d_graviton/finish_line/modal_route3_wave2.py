"""Route 3 (Wave 2): Pure 75-Digit mpmath Fast Full-Density Audit + 384-bit SDPB for 4D Gravitons.

Eliminates float64 rounding corruption at high ||c|| (up to ~1e38) AND eliminates Wave 2
v1's coarse 32-mass discretization leakage by combining:
  - Functional-projection O(nq) evaluation F1..F5(c_mp) in 75-digit mpmath across a
    FULL-DENSITY Zero-Gap grid: 100 masses x 24 even + 21 odd spins (J<=81), 160 b-pts,
    12x32 Region II Hilb-Bessel, and 4x20 Region III asymptotics (~5s per full pass).
  - Exact 75-digit row normalization (zero-cancellation float64 norm at startup + exact
    vec_norm_mp on candidate negatives) and up to 80+80 cutting planes per round.
  - Caron-Huot impact-parameter-cutoff comparison (b <= 1/p_IR) vs massive-pole 1/(p^2+p_IR^2).

Science Jobs (25 parallel 32-CPU 384-bit SDPB containers):
  - Group A (conv):  R=10 (susy, f0) and R=12 (marg, susy, f0) at p_IR=0.01
  - Group B (pg):    Pure gravity (m^2_{J=0} >= 4.0) R=8 (susy, marg) and R=10 (susy)
  - Group C (irlog): R=8 IR-log running at p_IR in {0.03, 0.003, 0.001} (susy, f0)
  - Group D (isl):   R=8 exact 75-digit (f0, g0) 2D island + (-1.80) symmetry check
  - Group E (bcut):  Impact-parameter cutoff b <= 1/p_IR (100) for R in {6, 8, 10} (susy)

Run via:
  python3 exploratory/nonstring_4d_graviton/finish_line/modal_route3_wave2.py --test-local
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route3_wave2.py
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
for _p in (str(THIS_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import (  # noqa: E402
    ART_DIR,
    run_sdpb_pmp,
    sdpb_image,
    vol,
)

app = modal.App("nonstring-4d-graviton-route3-wave2")


# ---------------------------------------------------------------------------
# 1. Exact 75-Digit Quadrature, Polynomial & Null-Space Primitives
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
                for _ in range(4):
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


def _qr_null_space_mp(eq_rows_mp: List[List[Any]], Nvar: int) -> List[List[Any]]:
    import mpmath as mp
    row_basis: List[List[Any]] = []
    for rw in eq_rows_mp:
        v = list(rw)
        for q in row_basis:
            proj = sum(v[i] * q[i] for i in range(Nvar))
            v = [v[i] - proj * q[i] for i in range(Nvar)]
        nv = mp.sqrt(sum(vi * vi for vi in v))
        if nv > mp.mpf("1e-55"):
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
        if nv > mp.mpf("1e-45"):
            cols.append([ei / nv for ei in e])
    return cols


def _build_mp_context(R: int, p_ir_f: float, min_j0_m2: float = 0.0, b_cutoff_mode: bool = False) -> Dict[str, Any]:
    """Assemble 75-digit mpmath kinematics and precompute fast O(nq) full-density audit cache."""
    import mpmath as mp
    import numpy as np
    from scipy.special import eval_jacobi, j0 as sp_j0, jv as sp_jv

    mp.mp.dps = 75
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    p_max = mp.mpf("0.85")
    p_ir = mp.mpf(repr(p_ir_f))
    Nvar = 5 * (R + 1) + 2
    b_max_cut = (1.0 / p_ir_f) if b_cutoff_mode else float("inf")

    ps, ws = _legendre_nodes_weights_mp(["0", "0.05", "0.25", "0.45", "0.65", "0.85"], [32, 48, 48, 48, 48])
    nq = len(ps)
    meas = [ps[i] * ws[i] for i in range(nq)]
    p2 = [ps[i] * ps[i] for i in range(nq)]
    u_mp = [two * ps[i] / p_max - one for i in range(nq)]
    P_leg = _jacobi_table_mp(R, 0, 0, u_mp)
    pm4 = [(p_max - ps[i]) ** 4 for i in range(nq)]
    Phi1235 = [[pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]
    Phi4 = [[(ps[i] ** 3) * pm4[i] * P_leg[r][i] for i in range(nq)] for r in range(R + 1)]

    # Float64 quadrature arrays used ONLY for positive-sum-of-squares Euclidean row norms (zero cancellation)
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

    # Full-density Region I grid: 100 masses x 24 even spins + 21 odd spins (J <= 81), 160 b-pts
    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 100)]
    je_aud = list(range(0, 42, 2)) + [48, 60, 80]
    jo_aud = list(range(5, 41, 2)) + [49, 61, 81]
    jm_aud = max(je_aud + jo_aud)

    r1_cache: List[Dict[str, Any]] = []
    for m2v in m2_aud:
        m2 = mp.mpf(repr(m2v))
        m_sqrt = math.sqrt(m2v)
        dmp = [m2 - p2[i] for i in range(nq)]
        z = [one - two * p2[i] / m2 for i in range(nq)]
        t00 = _jacobi_table_mp(jm_aud, 0, 0, z)
        t08 = _jacobi_table_mp(jm_aud - 4, 0, 8, z)
        t44 = _jacobi_table_mp(jm_aud - 4, 4, 4, z)

        je_active = [J for J in je_aud if not (b_cutoff_mode and (2.0 * J / m_sqrt > b_max_cut + 1e-9))]
        jo_active = [J for J in jo_aud if not (b_cutoff_mode and (2.0 * J / m_sqrt > b_max_cut + 1e-9))]

        zf = 1.0 - 2.0 * p2_f / m2v
        dmp_f = m2v - p2_f
        m3f, m4f, m5f, m6f = m2v ** 3, m2v ** 4, m2v ** 5, m2v ** 6
        Pe_f = np.vstack([eval_jacobi(J, 0, 0, zf) for J in je_active]) if je_active else np.zeros((0, nq))
        k1_0 = (Pe_f * (m3f / (m2v * m2v * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k2_0 = (Pe_f * ((-m3f / m4f) * meas_f)[None, :]) @ Phi1235_f.T
        k3_0 = (Pe_f * ((m3f / m5f) * meas_f)[None, :]) @ Phi1235_f.T
        k5_0 = (Pe_f * (m3f * (1.0 / m3f + 1.0 / (dmp_f ** 3)))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        kf_v = m3f / m5f
        n_0p = np.sqrt(np.sum(k1_0 ** 2, axis=1) + np.sum(k2_0 ** 2, axis=1) + np.sum(k3_0 ** 2, axis=1) + np.sum(k5_0 ** 2, axis=1) + 2.0 * (kf_v ** 2))
        n_0m = n_0p.copy()

        je_ps = [J for J in je_active if J >= 4]
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in je_ps]) if je_ps else np.zeros((0, nq))
        Pt44_e = np.vstack([pt44_f(J) * eval_jacobi(J - 4, 4, 4, zf) for J in je_ps]) if je_ps else np.zeros((0, nq))
        k1_4e = (P08_e * (m3f * (dmp_f ** 2) / m5f)[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k2_4e = (P08_e * ((m3f / m4f) * meas_f)[None, :]) @ Phi1235_f.T
        k3_4e = (P08_e * (m3f / (m4f * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k4_4e = (Pt44_e * (m3f * p2_f * (2.0 * m2v - p2_f) / m6f)[None, :] * meas_f[None, :]) @ Phi4_f.T
        n_4e = np.sqrt(np.sum(k1_4e ** 2, axis=1) + np.sum(k2_4e ** 2, axis=1) + np.sum(k3_4e ** 2, axis=1) + kf_v ** 2)
        n_04 = np.sqrt(np.sum(k4_4e ** 2, axis=1))
        je_ps_off = len(je_active) - len(je_ps)
        ps_norm = np.maximum(np.maximum(n_0p[je_ps_off:], n_4e), np.maximum(n_04, 1e-12)) if je_ps else np.zeros(0)

        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in jo_active]) if jo_active else np.zeros((0, nq))
        k1_4o = (P08_o * (m3f * (dmp_f ** 2) / m5f)[None, :] * meas_f[None, :]) @ Phi1235_f.T
        k2_4o = (P08_o * ((m3f / m4f) * meas_f)[None, :]) @ Phi1235_f.T
        k3_4o = (P08_o * (m3f / (m4f * dmp_f))[None, :] * meas_f[None, :]) @ Phi1235_f.T
        n_4o = np.sqrt(np.sum(k1_4o ** 2, axis=1) + np.sum(k2_4o ** 2, axis=1) + np.sum(k3_4o ** 2, axis=1) + kf_v ** 2)

        r1_cache.append({
            "m2v": m2v, "m2": m2, "dmp": dmp,
            "je": je_active, "je_ps": je_ps, "jo": jo_active,
            "p00_e": [t00[J] for J in je_active],
            "p08_e": [t08[J - 4] for J in je_ps],
            "p44_e": [t44[J - 4] for J in je_ps],
            "p08_o": [t08[J - 4] for J in jo_active],
            "inv_n0m": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0m],
            "inv_n0p": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0p[:je_ps_off]],
            "inv_ps2": [one / mp.mpf(repr(float(x))) for x in ps_norm],
            "inv_n4o": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4o],
        })

    # Cache impact-parameter b-grid (160 pts)
    b_raw = list(np.unique(np.concatenate([np.linspace(0.0, 40.0, 100), np.geomspace(40.0, 500.0, 60)])))
    b_aud = [float(bv) for bv in b_raw if float(bv) <= b_max_cut + 1e-9]
    b_cache: List[Dict[str, Any]] = []
    if b_aud:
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

    # Cache Region II Hilb-Bessel (12 masses x 32 b pts, filtered)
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
        bs = [bv for bv in b_r2_all if b_min <= bv <= min(b_nyq, b_max_cut + 1e-9)]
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

        n0p = np.sqrt(np.sum(c1_f**2, axis=1) + np.sum(c2_f**2, axis=1) + np.sum(c3_f**2, axis=1) + np.sum(c5_f**2, axis=1) + 2.0 * kf_v**2)
        n4 = np.sqrt(np.sum(r4_1**2, axis=1) + np.sum(r4_2**2, axis=1) + np.sum(r4_3**2, axis=1) + kf_v**2)
        n04 = np.sqrt(np.sum(r04_f**2, axis=1))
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

    # Region III vectors (built cleanly as Nvar-length 75-digit vectors unless b_cutoff_mode=True)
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
        rf = [zero] * Nvar; rf[-2] = one; rf[-1] = s6
        r3_sc_rows.append((("fwd", 0.0, float(s6)), rnorm_mp(rf)))
    if not b_cutoff_mode:
        invm_list = [0.0] + [float(x) for x in np.geomspace(1e-8, 1.0, 20)]
        for bvf in (250.0, 1000.0, 1e4, 1e6):
            for imf in invm_list:
                for ch in ("r3_4", "r3_0-", "r3_0+"):
                    r3_sc_rows.append(((ch, float(bvf), float(imf)), mk_r3_row(ch, float(bvf), float(imf))))
        for im_f in (0.0, 1e-4, 1e-2, 0.1, 1.0):
            ib3 = mp.mpf("1e-18"); im = mp.mpf(repr(im_f))
            a0p, a4p, a04 = [zero] * Nvar, [zero] * Nvar, [zero] * Nvar
            for r in range(R + 1):
                a0p[r] = -ib3 * dp0[r]; a0p[R + 1 + r] = ib3 * im * dp0[r]; a0p[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]; a0p[4 * (R + 1) + r] = -2 * ib3 * dp0[r]
                a4p[r] = -ib3 * dp0[r]; a4p[R + 1 + r] = -ib3 * im * dp0[r]; a4p[2 * (R + 1) + r] = -ib3 * im * im * dp0[r]
                a04[3 * (R + 1) + r] = 30 * ib3 * phi4_p3_0[r]
            a0p[-2] = im * im; a0p[-1] = im * im; a4p[-2] = im * im
            sn = max(vec_norm_mp(a0p), vec_norm_mp(a4p), vec_norm_mp(a04), mp.mpf("1e-30"))
            r3_psd_rows.append((("r3_2x2", 1e6, float(im_f)), ([x / sn for x in a0p], [x / sn for x in a4p], [x / sn for x in a04])))

    def materialize_block_mp(kind_blk: str, meta: Tuple[str, float, float]):
        """Construct EXACT 75-digit Nvar-length normalized row or 2x2 PSD triple for SDPB cutting planes."""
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

    def audit_full_density_mp(c_mp: List[Any]) -> Dict[str, Any]:
        """Fast 75-digit full-density O(nq) audit over all ~11,000+ Zero-Gap channels."""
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
        "R": R, "p_ir": p_ir, "p_ir_f": p_ir_f, "Nvar": Nvar, "p_max": p_max, "nq": nq,
        "v_pole": v_pole, "v_g0": v_g0, "v_g2": v_g2, "v_a3": v_a3, "v_a3sq": v_a3sq, "v_f0": v_f0,
        "vec_norm_mp": vec_norm_mp,
        "r1_cache": r1_cache, "b_cache": b_cache, "r2_cache": r2_cache,
        "r3_sc_rows": r3_sc_rows, "r3_psd_rows": r3_psd_rows,
        "materialize_block_mp": materialize_block_mp,
        "audit_full_density_mp": audit_full_density_mp,
    }


# ---------------------------------------------------------------------------
# 2. Pure 75-Digit mpmath Worker (Full-Density Audit + 384-bit SDPB)
# ---------------------------------------------------------------------------


@app.function(image=sdpb_image, cpu=32.0, memory=65536, max_containers=28, timeout=3600)
def task_route3_75digit_sdpb(args: Tuple[str, int, float, str, float, Optional[float], bool]) -> Dict[str, Any]:
    """Solve Route 3 problem in 75-digit mpmath + 384-bit SDPB across full Zero-Gap density."""
    import mpmath as mp

    group_tag, R, p_ir_f, kind, min_j0_m2, fixed_f0, b_cutoff_mode = args
    t0 = time.time()
    mp.mp.dps = 75
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)

    ctx = _build_mp_context(R=R, p_ir_f=p_ir_f, min_j0_m2=min_j0_m2, b_cutoff_mode=b_cutoff_mode)
    Nvar = ctx["Nvar"]
    p_max = ctx["p_max"]

    def _row_dot(rw, c):
        return sum(rw[i] * c[i] for i in range(Nvar))

    if kind == "marg":
        eq_zero = [ctx["v_g2"], ctx["v_a3"], ctx["v_a3sq"], ctx["v_f0"]]
        norm_v = [-x for x in ctx["v_g0"]]
        obj_v = list(ctx["v_pole"])
    elif kind == "susy":
        eq_zero = [ctx["v_g2"]]
        norm_v = [-x for x in ctx["v_g0"]]
        obj_v = list(ctx["v_pole"])
    elif kind == "f0":
        eq_zero = [ctx["v_g0"], ctx["v_g2"]]
        norm_v = [-x for x in ctx["v_f0"]]
        obj_v = list(ctx["v_pole"])
    elif kind == "isl_max":
        assert fixed_f0 is not None
        eq_zero = [ctx["v_g2"]]
        norm_v = [-x for x in ctx["v_g0"]]
        f0m = mp.mpf(repr(float(fixed_f0)))
        obj_v = [ctx["v_pole"][i] + f0m * ctx["v_f0"][i] for i in range(Nvar)]
    elif kind == "isl_min":
        assert fixed_f0 is not None
        eq_zero = [ctx["v_g2"]]
        norm_v = list(ctx["v_g0"])
        f0m = mp.mpf(repr(float(fixed_f0)))
        obj_v = [ctx["v_pole"][i] + f0m * ctx["v_f0"][i] for i in range(Nvar)]
    else:
        raise ValueError(f"Unknown kind: {kind}")

    Q_cols = _qr_null_space_mp(eq_zero, Nvar)
    n_free = len(Q_cols)

    def proj_vec(rw):
        return [sum(rw[i] * col[i] for i in range(Nvar)) for col in Q_cols]

    def fmt_z_row(z_rw):
        return "[" + ",".join('["0"]' if x == zero else f'["{mp.nstr(x, n=60, strip_zeros=True)}"]' for x in z_rw) + "]"

    obj_z = [-x for x in proj_vec(obj_v)]
    norm_z = proj_vec(norm_v)
    obj_str = json.dumps(["0" if x == zero else mp.nstr(x, n=60, strip_zeros=True) for x in obj_z])
    norm_str = json.dumps(["0" if x == zero else mp.nstr(x, n=60, strip_zeros=True) for x in norm_z])

    sc_rows_mp: List[List[Any]] = []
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
    phi1_0 = None
    cp_rounds_done = 0
    c_norm = None
    norm_err_mp = None
    eq_err_mp = None
    obj_err_mp = None
    n_audited = 0
    term = "unsolved"
    gap = None

    if kind in ("isl_min", "isl_max") and fixed_f0 is not None and abs(float(fixed_f0)) > 0.0:
        # Pre-seed active constraints using converged f0_max boundary so |fixed_f0| is feasible at cp=0.
        eq_zero_w = [ctx["v_g0"], ctx["v_g2"]]
        Q_w = _qr_null_space_mp(eq_zero_w, Nvar)
        n_fw = len(Q_w)
        norm_w = [-x for x in ctx["v_f0"]]
        obj_w = list(ctx["v_pole"])

        def proj_w(rw):
            return [sum(rw[i] * col[i] for i in range(Nvar)) for col in Q_w]

        obj_w_str = json.dumps(["0" if x == zero else mp.nstr(x, n=60, strip_zeros=True) for x in [-x for x in proj_w(obj_w)]])
        norm_w_str = json.dumps(["0" if x == zero else mp.nstr(x, n=60, strip_zeros=True) for x in proj_w(norm_w)])

        for w_round in range(4):
            w_parts: List[str] = []
            for rw in sc_rows_mp:
                w_parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{fmt_z_row(proj_w(rw))}]]}}')
            for r0p, r4p, r04 in psd_triples_mp:
                s0w = fmt_z_row(proj_w(r0p))
                s4w = fmt_z_row(proj_w(r4p))
                s04w = fmt_z_row([x / two for x in proj_w(r04)])
                w_parts.append(f'{{"prefactor":{{"base":"0.5","constant":"1","poles":[]}},"polynomials":[[{s0w},{s04w}],[{s04w},{s4w}]]}}')
            n_blkw = len(w_parts)
            w_raw_json = f'{{"objective":{obj_w_str},"normalization":{norm_w_str},"PositiveMatrixWithPrefactorArray":[{",".join(w_parts)}]}}'
            w_res = run_sdpb_pmp(
                {},
                precision=384,
                n_procs=16,
                max_iterations=400,
                duality_gap_tol="1e-14",
                primal_err_tol="1e-14",
                dual_err_tol="1e-14",
                detect_dual_jump=False,
                tag=f"r3w2_warm_{R}_{kind}_{w_round}",
                pmp_raw_json=w_raw_json,
                n_blocks_override=n_blkw,
            )
            w_term = w_res.get("terminateReason", "")
            if not w_res["ok"] or ("optimal" not in w_term.lower()) or w_res["dualObjective_float"] is None:
                print(f"  [R3W2 warm R={R:2d} f0={fixed_f0:+.2f} w={w_round}] STOP term={w_term}", flush=True)
                break
            z_w = w_res.get("z", [])
            if len(z_w) != n_fw:
                break
            c_w = [sum(z_w[k] * Q_w[k][i] for k in range(n_fw)) for i in range(Nvar)]
            aud_w = ctx["audit_full_density_mp"](c_w)
            min_w = aud_w["min_eig_mp_full"]
            f0_cur = -float(w_res["dualObjective_float"])
            print(f"  [R3W2 warm R={R:2d} f0={fixed_f0:+.2f} w={w_round}] f0_max={f0_cur:.4f} min_mp={min_w:.2e} nblk={n_blkw}", flush=True)
            if min_w >= -1e-5:
                break
            neg_sc_w = sorted([(m, v) for m, v in aud_w["sc_vals"] if v < -1e-6 and m not in used_metas], key=lambda x: x[1])[:80]
            neg_psd_w = sorted([(m, v) for m, v in aud_w["psd_lams"] if v < -1e-6 and m not in used_metas], key=lambda x: x[1])[:80]
            if not neg_sc_w and not neg_psd_w:
                break
            for m, _ in neg_sc_w:
                sc_rows_mp.append(mat("sc", m))
                used_metas.add(m)
            for m, _ in neg_psd_w:
                psd_triples_mp.append(mat("psd", m))
                used_metas.add(m)

    for cp_round in range(10):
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
            precision=384,
            n_procs=16,
            max_iterations=600,
            duality_gap_tol="1e-18",
            primal_err_tol="1e-18",
            dual_err_tol="1e-18",
            detect_dual_jump=False,
            tag=f"r3w2_{group_tag}_r{R}_{kind}_c{cp_round}",
            pmp_raw_json=raw_json,
            n_blocks_override=n_blk,
        )
        term = res.get("terminateReason", "")
        gap = res.get("dualityGap_float")
        if not res["ok"] or ("optimal" not in term.lower()) or res["dualObjective_float"] is None:
            print(f"  [R3W2 {group_tag} R={R} p={p_ir_f:.3f} {kind} cp={cp_round}] FAIL term={term}", flush=True)
            val = None
            break

        val = -float(res["dualObjective_float"])
        val_mp = -mp.mpf(res["dualObjective"]) if res.get("dualObjective") else mp.mpf(repr(val))
        z_opt = res.get("z", [])
        if len(z_opt) != n_free:
            break
        c_mp = [sum(z_opt[k] * Q_cols[k][i] for k in range(n_free)) for i in range(Nvar)]
        norm_err_mp = float(abs(_row_dot(norm_v, c_mp) - one))
        eq_err_mp = float(max([zero] + [abs(_row_dot(rw, c_mp)) for rw in eq_zero]))
        obj_err_mp = float(abs(_row_dot(obj_v, c_mp) - val_mp))
        c_norm = float(ctx["vec_norm_mp"](c_mp))
        phi1_0 = float(sum(c_mp[r] * (p_max ** 4) * ((-1) ** r) for r in range(R + 1)))

        aud = ctx["audit_full_density_mp"](c_mp)
        min_eig_mp_full = aud["min_eig_mp_full"]
        n_audited = aud["n_audited"]
        min_eig_mp_active = float(min(
            min(_row_dot(rw, c_mp) for rw in sc_rows_mp),
            min(((_row_dot(r0p, c_mp) + _row_dot(r4p, c_mp) - mp.sqrt((_row_dot(r0p, c_mp) - _row_dot(r4p, c_mp)) ** 2 + (_row_dot(r04, c_mp)) ** 2)) / two)
                for r0p, r4p, r04 in psd_triples_mp),
        ))

        disp_v = (-val) if kind == "isl_min" else val
        print(
            f"  [R3W2 {group_tag:5s} R={R:2d} p={p_ir_f:.3f} {kind:7s} cp={cp_round}] val={disp_v:.6f} min_mp={min_eig_mp_full:.3e} act={min_eig_mp_active:.1e} eq={eq_err_mp:.1e} ||c||={c_norm:.2e} n={n_audited} dt={float(res.get('elapsed_sec') or 0):.1f}s nblk={n_blk}",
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
            "sc_sample": sorted(zeros_sc, key=lambda x: abs(x["val"]))[:12],
            "n_2x2_near_zero": len(zeros_psd),
            "psd_sample": sorted(zeros_psd, key=lambda x: abs(x["lam_min"]))[:12],
        }

        if min_eig_mp_full >= -1e-6 or cp_round == 9:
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

    out_val = ((-val) if kind == "isl_min" else val) if val is not None else None
    if out_val is not None and eq_err_mp is not None:
        assert eq_err_mp < 1e-30, f"eq_err_mp={eq_err_mp} exceeded 1e-30!"
        if kind in ("marg", "susy", "f0", "isl_max"):
            assert out_val > 0.0, f"Expected positive upper bound, got {out_val}"

    return {
        "group": group_tag,
        "R": R,
        "p_ir": p_ir_f,
        "kind": kind,
        "min_j0_m2": min_j0_m2,
        "fixed_f0": fixed_f0,
        "b_cutoff_mode": b_cutoff_mode,
        "feasible": (out_val is not None) and ("optimal" in term.lower()),
        "value": out_val,
        "min_eig_mp_full": min_eig_mp_full,
        "min_eig_mp_active": min_eig_mp_active,
        "n_audited": n_audited,
        "phi1_at_0": phi1_0,
        "c_norm": c_norm,
        "cp_rounds": cp_rounds_done,
        "norm_err_mp": norm_err_mp,
        "eq_err_mp": eq_err_mp,
        "obj_err_mp": obj_err_mp,
        "gap": gap,
        "terminateReason": term,
        "efm_zeros": efm_zeros_mp,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=sdpb_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_route3_w2_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route3_wave2_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


def verify_fast_audit_timing() -> Dict[str, Any]:
    """Local 75-digit benchmark verifying fast O(nq) full-density audit speed & exact equivalence."""
    import mpmath as mp
    t0 = time.time()
    ctx = _build_mp_context(R=6, p_ir_f=0.01, min_j0_m2=0.0, b_cutoff_mode=False)
    t_pre = time.time() - t0

    mp.mp.dps = 75
    c_test = [mp.mpf(1) / mp.mpf(k + 2) for k in range(ctx["Nvar"])]
    t1 = time.time()
    aud = ctx["audit_full_density_mp"](c_test)
    t_aud = time.time() - t1

    mat = ctx["materialize_block_mp"]
    rw0 = mat("sc", ("0-", 1.0, 2.0))
    v_explicit = float(sum(rw0[i] * c_test[i] for i in range(ctx["Nvar"])))
    v_fast = next(v for m, v in aud["sc_vals"] if m == ("0-", 1.0, 2.0))
    rel_diff_0m = abs(v_explicit - v_fast) / max(1e-30, abs(v_explicit))

    tr2 = mat("psd", ("2x2", 1.0, 4.0))
    a0 = sum(tr2[0][i] * c_test[i] for i in range(ctx["Nvar"]))
    a4 = sum(tr2[1][i] * c_test[i] for i in range(ctx["Nvar"]))
    d04 = sum(tr2[2][i] * c_test[i] for i in range(ctx["Nvar"]))
    lam_ex = float((a0 + a4 - mp.sqrt((a0 - a4) ** 2 + d04 ** 2)) / mp.mpf(2))
    lam_fa = next(v for m, v in aud["psd_lams"] if m == ("2x2", 1.0, 4.0))
    rel_diff_2x2 = abs(lam_ex - lam_fa) / max(1e-30, abs(lam_ex))

    b_tr = mat("psd", ("b_2x2", 0.0, ctx["b_cache"][5]["bvf"]))
    b0 = sum(b_tr[0][i] * c_test[i] for i in range(ctx["Nvar"]))
    b4 = sum(b_tr[1][i] * c_test[i] for i in range(ctx["Nvar"]))
    b04 = sum(b_tr[2][i] * c_test[i] for i in range(ctx["Nvar"]))
    blam_ex = float((b0 + b4 - mp.sqrt((b0 - b4) ** 2 + b04 ** 2)) / mp.mpf(2))
    blam_fa = next(v for m, v in aud["psd_lams"] if m == ("b_2x2", 0.0, ctx["b_cache"][5]["bvf"]))
    rel_diff_b = abs(blam_ex - blam_fa) / max(1e-30, abs(blam_ex))

    info = {
        "precompute_sec": round(t_pre, 2),
        "audit_pass_sec": round(t_aud, 2),
        "n_audited": aud["n_audited"],
        "rel_diff_0m": rel_diff_0m,
        "rel_diff_2x2": rel_diff_2x2,
        "rel_diff_b_2x2": rel_diff_b,
    }
    assert rel_diff_0m < 1e-13 and rel_diff_2x2 < 1e-13 and rel_diff_b < 1e-13, f"Mismatch: {info}"
    assert t_aud < 30.0, f"Audit pass too slow: {t_aud:.2f}s"
    return info


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)

    jobs: List[Tuple[str, int, float, str, float, Optional[float], bool]] = [
        # Group A: R=8, 10, 12 high-R convergence at p_IR=0.01 (all 75-digit full density)
        ("conv", 8, 0.01, "susy", 0.0, None, False),
        ("conv", 8, 0.01, "f0", 0.0, None, False),
        ("conv", 10, 0.01, "susy", 0.0, None, False),
        ("conv", 10, 0.01, "f0", 0.0, None, False),
        ("conv", 12, 0.01, "marg", 0.0, None, False),
        ("conv", 12, 0.01, "susy", 0.0, None, False),
        ("conv", 12, 0.01, "f0", 0.0, None, False),
        # Group B: Pure gravity (m^2_{J=0} >= 4.0) R=8, 10
        ("pg", 8, 0.01, "susy", 4.0, None, False),
        ("pg", 8, 0.01, "marg", 4.0, None, False),
        ("pg", 10, 0.01, "susy", 4.0, None, False),
        # Group C: R=8 exact 75-digit IR-log running
        *[("irlog", 8, pir, kv, 0.0, None, False) for pir in (0.03, 0.003, 0.001) for kv in ("susy", "f0")],
        # Group D: R=8 exact 75-digit (f0, g0) 2D island + (-1.80) symmetry check
        ("isl", 8, 0.01, "isl_min", 0.0, 0.0, False),
        ("isl", 8, 0.01, "isl_min", 0.0, 0.90, False),
        ("isl", 8, 0.01, "isl_max", 0.0, 0.90, False),
        ("isl", 8, 0.01, "isl_min", 0.0, 1.80, False),
        ("isl", 8, 0.01, "isl_max", 0.0, 1.80, False),
        ("isl", 8, 0.01, "isl_min", 0.0, 2.30, False),
        ("isl", 8, 0.01, "isl_max", 0.0, 2.30, False),
        ("isl", 8, 0.01, "isl_max", 0.0, -1.80, False),
        # Group E: Caron-Huot impact-parameter cutoff comparison b <= 1/p_IR = 100
        ("bcut", 6, 0.01, "susy", 0.0, None, True),
        ("bcut", 8, 0.01, "susy", 0.0, None, True),
        ("bcut", 10, 0.01, "susy", 0.0, None, True),
    ]

    print(f"Dispatching Route 3 Wave 2 ({len(jobs)} parallel full-density 75-digit 384-bit SDPB jobs)...", flush=True)
    handles = [task_route3_75digit_sdpb.spawn(j) for j in jobs]
    results = [h.get() for h in handles]

    conv_rows = [r for r in results if r["group"] == "conv"]
    pg_rows = [r for r in results if r["group"] == "pg"]
    ir_rows = [r for r in results if r["group"] == "irlog"]
    isl_raw = [r for r in results if r["group"] == "isl"]
    bcut_rows = [r for r in results if r["group"] == "bcut"]

    isl_map = {(round(float(r["fixed_f0"]), 4), r["kind"]): r for r in isl_raw}
    v_neg18 = isl_map.get((-1.8, "isl_max"), {}).get("value")
    v_pos18 = isl_map.get((1.8, "isl_max"), {}).get("value")
    sym_diff = abs(v_neg18 - v_pos18) if (v_neg18 is not None and v_pos18 is not None) else None

    r8_w2_susy = next((r["value"] for r in conv_rows if r["R"] == 8 and r["kind"] == "susy" and r["feasible"]), None)
    if r8_w2_susy is None:
        w1_path = ART_DIR / "route3_wave1_results.json"
        if w1_path.exists():
            try:
                w1_d = json.loads(w1_path.read_text())
                r8_mp = [x for x in w1_d.get("exact_mpmath_sdpb_cert", []) if x["R"] == 8 and x["kind"] == "susy"]
                if r8_mp:
                    r8_w2_susy = r8_mp[0]["value"]
            except Exception:
                pass

    island_pts = []
    for f0v in (-2.30, -1.80, -0.90, 0.0, 0.90, 1.80, 2.30):
        af = round(abs(f0v), 4)
        gmin = isl_map.get((af, "isl_min"), {}).get("value")
        gmax = r8_w2_susy if af == 0.0 else (isl_map.get((-1.8, "isl_max"), {}).get("value") if f0v == -1.80 else isl_map.get((af, "isl_max"), {}).get("value"))
        island_pts.append({
            "f0": f0v,
            "g0_min": gmin,
            "g0_max": gmax,
            "two_abs_f0": 2.0 * abs(f0v),
            "feasible": (gmin is not None and gmax is not None),
        })

    out = {
        "precision": "75_digit_mpmath_full_density_plus_384_bit_sdpb",
        "high_R_convergence_p0p01": conv_rows,
        "pure_gravity_m2_ge_4": pg_rows,
        "ir_log_running_R8": ir_rows,
        "island_f0_g0_R8_p0p01": {"points": island_pts, "raw": isl_raw, "sym_diff_f0_1p8": sym_diff},
        "b_cutoff_comparison": bcut_rows,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    # Always save results BEFORE asserting summary consistency checks!
    save_route3_w2_volume.remote(out)
    out_path = ART_DIR / "route3_wave2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route3 wave2 JSON!"

    for r in isl_raw:
        if r["kind"] == "isl_min" and r["feasible"] and r["fixed_f0"] is not None:
            assert r["value"] >= 2.0 * abs(r["fixed_f0"]) - 1e-3, f"Causality g0_min < 2|f0| violated: {r}"
    assert sym_diff is not None and sym_diff < 1e-4, f"Island f0 <-> -f0 symmetry check failed: diff={sym_diff}"

    print(f"\n=== Route 3 Wave 2 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===", flush=True)
    for r in conv_rows + pg_rows + bcut_rows:
        vs = f"{r['value']:.6f}" if r["value"] is not None else "None"
        ms = f"{r['min_eig_mp_full']:.2e}" if r["min_eig_mp_full"] is not None else "None"
        es = f"{r['eq_err_mp']:.1e}" if r["eq_err_mp"] is not None else "None"
        print(f"  [{r['group']:4s} R={r['R']:2d} {r['kind']:4s}] val={vs} min_mp={ms} eq={es}")


if __name__ == "__main__":
    if "--test-local" in sys.argv:
        print("LOCAL_AUDIT_BENCH:", json.dumps(verify_fast_audit_timing(), indent=2))
