#!/usr/bin/env python3
"""Stage 1 Exact Zero-Truncation Modal SDPB Verification ([B_{2,imp}, F_2, B_{3,imp}, c_fwd3]).

Fixes the higher-t EFT truncation leakage discovered at R=14 in the k_zero_max=1 system by
using the exact all-order improved graviton dispersion sum rules:
  - B_{2,imp}(p) = 1/p^2 + g_0 * p^4  (exact to ALL orders in p^2 for general gravity)
  - F_2(p)       = 0                  (SUSY; a_3^2 * p^4 in non-SUSY)
  - B_{3,imp}(p) = g_0                (exact to ALL orders in p^2 for (s,t,u)-symmetric / SUSY)
  - c_fwd3       = g_0                (exact forward sum rule)

Run via:
  python3 exploratory/nonstring_4d_graviton/next_stage/stage1_improved_modal_sdpb.py --test-local
  python3 -m modal run exploratory/nonstring_4d_graviton/next_stage/stage1_improved_modal_sdpb.py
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

app = modal.App("nonstring-4d-graviton-stage1-improved-sdpb")


# ---------------------------------------------------------------------------
# 1. Exact Arbitrary-Precision Quadrature, Basis & Null-Space Helpers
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
# 2. Exact Zero-Truncation Context [B_{2,imp}, F_2, B_{3,imp}, c_fwd3]
# ---------------------------------------------------------------------------


def _build_improved_mp_context(
    R: int, p_ir_f: float, min_j0_m2: float = 0.0, dps: int = 75
) -> Dict[str, Any]:
    """Assemble arbitrary-precision [B_{2,imp}, F_2, B_{3,imp}, c_fwd3] kinematics & O(nq) audit cache."""
    import mpmath as mp
    import numpy as np
    from scipy.special import eval_jacobi, j0 as sp_j0

    mp.mp.dps = dps
    zero, one, two = mp.mpf(0), mp.mpf(1), mp.mpf(2)
    p_max = mp.mpf("0.85")
    p_ir = mp.mpf(repr(p_ir_f))
    nvar = 3 * (R + 1) + 1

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

    # Exact objective & EFT vectors in [B_{2,imp}, F_2, B_{3,imp}, c_fwd3]
    v_pole = [zero] * nvar
    v_g0 = [zero] * nvar
    w_pole = [meas[i] / (p2[i] + p_ir * p_ir) for i in range(nq)]
    w_p4 = [meas[i] * p4[i] for i in range(nq)]
    for r in range(R + 1):
        v_pole[r] = _dot_q(Phi[r], w_pole)
        v_g0[r] = _dot_q(Phi[r], w_p4)
        v_g0[2 * (R + 1) + r] = _dot_q(Phi[r], meas)
    v_g0[-1] = one

    dp0 = [((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)]

    # Exact forward-subtraction integrals with denominator m2^2 * (m2 +- p^2) (where m2 = M^2)
    def fwd_sub_exact_mp(m2: Any) -> Tuple[List[Any], List[Any], List[Any], List[Any]]:
        m2sq = m2 * m2
        dmp = [m2 - p2[i] for i in range(nq)]
        dpp = [m2 + p2[i] for i in range(nq)]
        w2_0 = [(p6[i] / (m2sq * dmp[i])) * meas[i] for i in range(nq)]
        w3_0 = [(p2[i] / (m2sq * dmp[i])) * meas[i] for i in range(nq)]
        w2_4 = [(p6[i] / (m2sq * dpp[i])) * meas[i] for i in range(nq)]
        w3_4 = [(p2[i] / (m2sq * dpp[i])) * meas[i] for i in range(nq)]
        return (
            [_dot_q(Phi[r], w2_0) for r in range(R + 1)],
            [_dot_q(Phi[r], w3_0) for r in range(R + 1)],
            [_dot_q(Phi[r], w2_4) for r in range(R + 1)],
            [_dot_q(Phi[r], w3_4) for r in range(R + 1)],
        )

    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 100)]
    je_aud = list(range(0, 42, 2)) + [48, 60, 80]
    jo_aud = list(range(5, 41, 2)) + [49, 61, 81]
    jm_aud = max(je_aud + jo_aud)

    r1_cache: List[Dict[str, Any]] = []
    for m2v in m2_aud:
        m2 = mp.mpf(repr(m2v))
        m2sq = m2 * m2
        dmp = [m2 - p2[i] for i in range(nq)]
        s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)
        z = [one - two * p2[i] / m2 for i in range(nq)]
        t00 = _jacobi_table_mp(jm_aud, 0, 0, z)
        t08 = _jacobi_table_mp(jm_aud - 4, 0, 8, z)

        zf = 1.0 - 2.0 * p2_f / m2v
        dmp_f = m2v - p2_f
        dpp_f = m2v + p2_f
        m2f_sq = m2v * m2v
        kf_v = 1.0 / m2f_sq

        Pe_f = np.vstack([eval_jacobi(J, 0, 0, zf) for J in je_aud])
        s2_0f = (p6_f / (m2f_sq * dmp_f) * meas_f) @ Phi_f.T
        s3_0f = (p2_f / (m2f_sq * dmp_f) * meas_f) @ Phi_f.T
        k1_0 = (Pe_f * (m2v / dmp_f)[None, :] * meas_f[None, :]) @ Phi_f.T - s2_0f[None, :]
        k2_0 = (Pe_f * (-1.0 / m2v) * meas_f[None, :]) @ Phi_f.T
        k3_0 = (Pe_f * kf_v * meas_f[None, :]) @ Phi_f.T - s3_0f[None, :]
        n_0 = np.sqrt(np.sum(k1_0 ** 2, axis=1) + np.sum(k2_0 ** 2, axis=1) + np.sum(k3_0 ** 2, axis=1) + kf_v ** 2)

        je_4 = [J for J in je_aud if J >= 4]
        P08_e = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in je_4])
        P08_o = np.vstack([eval_jacobi(J - 4, 0, 8, zf) for J in jo_aud])
        s2_4f = (p6_f / (m2f_sq * dpp_f) * meas_f) @ Phi_f.T
        s3_4f = (p2_f / (m2f_sq * dpp_f) * meas_f) @ Phi_f.T
        k1_4e = (P08_e * ((dmp_f * dmp_f) / m2f_sq)[None, :] * meas_f[None, :]) @ Phi_f.T + s2_4f[None, :]
        k2_4e = (P08_e * (1.0 / m2v) * meas_f[None, :]) @ Phi_f.T
        k3_4e = (P08_e * (1.0 / (m2v * dmp_f))[None, :] * meas_f[None, :]) @ Phi_f.T + s3_4f[None, :]
        n_4e = np.sqrt(np.sum(k1_4e ** 2, axis=1) + np.sum(k2_4e ** 2, axis=1) + np.sum(k3_4e ** 2, axis=1) + kf_v ** 2)

        k1_4o = (P08_o * ((dmp_f * dmp_f) / m2f_sq)[None, :] * meas_f[None, :]) @ Phi_f.T + s2_4f[None, :]
        k2_4o = (P08_o * (1.0 / m2v) * meas_f[None, :]) @ Phi_f.T
        k3_4o = (P08_o * (1.0 / (m2v * dmp_f))[None, :] * meas_f[None, :]) @ Phi_f.T + s3_4f[None, :]
        n_4o = np.sqrt(np.sum(k1_4o ** 2, axis=1) + np.sum(k2_4o ** 2, axis=1) + np.sum(k3_4o ** 2, axis=1) + kf_v ** 2)

        r1_cache.append({
            "m2v": m2v, "m2": m2, "dmp": dmp, "m2sq": m2sq,
            "s2_0": s2_0, "s3_0": s3_0, "s2_4": s2_4, "s3_4": s3_4,
            "je": je_aud, "je_4": je_4, "jo": jo_aud,
            "p00_e": [t00[J] for J in je_aud],
            "p08_e": [t08[J - 4] for J in je_4],
            "p08_o": [t08[J - 4] for J in jo_aud],
            "inv_n0": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_0],
            "inv_n4e": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4e],
            "inv_n4o": [one / mp.mpf(repr(float(max(x, 1e-12)))) for x in n_4o],
        })

    # Regime 3: m^2 -> inf at fixed impact parameter b (subtractions O(1/m^6) -> 0)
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
        b_cache.append({
            "bvf": bvf, "j0_v": j0_v, "b1_mp": b1_mp,
            "inv_nb": one / mp.mpf(repr(float(max(nb_f[ib], 1e-12)))),
        })

    # Regime 2: large (m^2, J) Bessel semiclassical scaling with exact forward subtractions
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
        s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)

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
        s3_0f = (p2_f / (m2f_sq * dmp_f) * meas_f) @ Phi_f.T
        s2_4f = (p6_f / (m2f_sq * dpp_f) * meas_f) @ Phi_f.T
        s3_4f = (p2_f / (m2f_sq * dpp_f) * meas_f) @ Phi_f.T

        c1_f = (J0_f * (m2f / dmp_f * meas_f)[None, :]) @ Phi_f.T - s2_0f[None, :]
        c2_f = (J0_f * ((-1.0 / m2f) * meas_f)[None, :]) @ Phi_f.T
        c3_f = (J0_f * (kf_v * meas_f)[None, :]) @ Phi_f.T - s3_0f[None, :]
        n0_f = np.sqrt(np.sum(c1_f ** 2, axis=1) + np.sum(c2_f ** 2, axis=1) + np.sum(c3_f ** 2, axis=1) + kf_v ** 2)

        r4_1 = (P08_f * (((dmp_f * dmp_f) / m2f_sq) * meas_f)[None, :]) @ Phi_f.T + s2_4f[None, :]
        r4_2 = (P08_f * ((1.0 / m2f) * meas_f)[None, :]) @ Phi_f.T
        r4_3 = (P08_f * ((1.0 / (m2f * dmp_f)) * meas_f)[None, :]) @ Phi_f.T + s3_4f[None, :]
        n4_f = np.sqrt(np.sum(r4_1 ** 2, axis=1) + np.sum(r4_2 ** 2, axis=1) + np.sum(r4_3 ** 2, axis=1) + kf_v ** 2)

        for ib, bvf in enumerate(bs):
            bv = mp.mpf(repr(bvf))
            je_mp = bv * m_mp / two
            J0_v = [mp.besselj(0, je_mp * th_mp[i]) * sq_mp[i] for i in range(nq)]
            r2_cache.append({
                "m2f": m2f, "bvf": bvf, "m2": m2, "dmp": dmp, "m2sq": m2sq,
                "s2_0": s2_0, "s3_0": s3_0, "s2_4": s2_4, "s3_4": s3_4,
                "J0_v": J0_v, "P08_v": [J0_v[i] / (ch2[i] ** 4) for i in range(nq)],
                "inv_n0": one / mp.mpf(repr(float(max(n0_f[ib], 1e-12)))),
                "inv_n4": one / mp.mpf(repr(float(max(n4_f[ib], 1e-12)))),
            })

    # Regime 4: exact finite-m^2 J->inf (b=inf => 1/b^3=0) AND joint large-b Hankel 1/b^3 rows
    r3_sc_rows: List[Tuple[Tuple[str, float, float], List[Any]]] = []
    # Pure b -> inf, m^2 -> inf: -psi1'(0) >= 0
    rf_pure = [zero] * nvar
    for r in range(R + 1):
        rf_pure[r] = -dp0[r]
    r3_sc_rows.append((("r3_binf", 0.0, 0.0), rnorm_mp(rf_pure)))

    # Exact finite-m^2, J -> inf (b = inf => J0=P_J -> 0, leaving ONLY forward subtraction + c_fwd3/m^4)
    m2_jinf = [float(x) for x in np.geomspace(1.0, 4000.0, 40)]
    for m2f in m2_jinf:
        m2 = mp.mpf(repr(m2f))
        kf = one / (m2 * m2)
        s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)
        rw0 = [zero] * nvar
        rw4 = [zero] * nvar
        for r in range(R + 1):
            rw0[r] = -s2_0[r]
            rw0[2 * (R + 1) + r] = -s3_0[r]
            rw4[r] = s2_4[r]
            rw4[2 * (R + 1) + r] = s3_4[r]
        rw0[-1] = kf
        rw4[-1] = kf
        r3_sc_rows.append((("h0_Jinf", m2f, 9999.0), rnorm_mp(rw0)))
        r3_sc_rows.append((("h4_Jinf", m2f, 9999.0), rnorm_mp(rw4)))

    # Joint finite-b (250..1e6) and finite-m^2 Hankel 1/b^3 + exact forward subtraction
    invm_r3 = [float(x) for x in np.geomspace(1e-4, 1.0, 12)]
    for m2f in [1.0 / imf for imf in invm_r3]:
        m2 = mp.mpf(repr(m2f))
        im = one / m2
        kf = im * im
        s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)
        for bvf in (250.0, 1000.0, 1e4, 1e6):
            ib3 = one / (mp.mpf(repr(bvf)) ** 3)
            rw0 = [zero] * nvar
            rw4 = [zero] * nvar
            for r in range(R + 1):
                rw0[r] = -ib3 * dp0[r] - s2_0[r]
                rw0[R + 1 + r] = ib3 * im * dp0[r]
                rw0[2 * (R + 1) + r] = -ib3 * kf * dp0[r] - s3_0[r]
                rw4[r] = -ib3 * dp0[r] + s2_4[r]
                rw4[R + 1 + r] = -ib3 * im * dp0[r]
                rw4[2 * (R + 1) + r] = -ib3 * kf * dp0[r] + s3_4[r]
            rw0[-1] = kf
            rw4[-1] = kf
            r3_sc_rows.append((("r3_h0", m2f, bvf), rnorm_mp(rw0)))
            r3_sc_rows.append((("r3_h4", m2f, bvf), rnorm_mp(rw4)))

    def materialize_block_mp(meta: Tuple[str, float, float]) -> List[Any]:
        ch, v1, v2 = meta
        if ch in ("h0", "h4"):
            J = int(round(v2))
            m2 = mp.mpf(repr(float(v1)))
            m2sq = m2 * m2
            kf = one / m2sq
            dmp = [m2 - p2[i] for i in range(nq)]
            s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)
            rw = [zero] * nvar
            if ch == "h0":
                pj = _jacobi_table_mp(J, 0, 0, [one - two * p2[i] / m2 for i in range(nq)])[J]
                w1 = [(m2 / dmp[i]) * meas[i] for i in range(nq)]
                w2 = [(-one / m2) * meas[i] for i in range(nq)]
                w3 = [kf * meas[i] for i in range(nq)]
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [pj[i] * w1[i] for i in range(nq)]) - s2_0[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [pj[i] * w2[i] for i in range(nq)])
                    rw[2 * (R + 1) + r] = _dot_q(Phi[r], [pj[i] * w3[i] for i in range(nq)]) - s3_0[r]
            else:
                p08 = _jacobi_table_mp(J - 4, 0, 8, [one - two * p2[i] / m2 for i in range(nq)])[J - 4]
                w1 = [((dmp[i] ** 2) / m2sq) * meas[i] for i in range(nq)]
                w2 = [(one / m2) * meas[i] for i in range(nq)]
                w3 = [(one / (m2 * dmp[i])) * meas[i] for i in range(nq)]
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [p08[i] * w1[i] for i in range(nq)]) + s2_4[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [p08[i] * w2[i] for i in range(nq)])
                    rw[2 * (R + 1) + r] = _dot_q(Phi[r], [p08[i] * w3[i] for i in range(nq)]) + s3_4[r]
            rw[-1] = kf
            return rnorm_mp(rw)
        if ch == "b":
            bv = mp.mpf(repr(float(v2)))
            j0_v = [mp.besselj(0, bv * ps[i]) for i in range(nq)]
            rw = [zero] * nvar
            for r in range(R + 1):
                rw[r] = _dot_q(Phi[r], [j0_v[i] * meas[i] for i in range(nq)])
            return rnorm_mp(rw)
        if ch in ("r2_h0", "r2_h4"):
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
            s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)
            rw = [zero] * nvar
            if ch == "r2_h0":
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [J0_v[i] * (m2 / dmp[i]) * meas[i] for i in range(nq)]) - s2_0[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [J0_v[i] * (-one / m2) * meas[i] for i in range(nq)])
                    rw[2 * (R + 1) + r] = _dot_q(Phi[r], [J0_v[i] * kf * meas[i] for i in range(nq)]) - s3_0[r]
            else:
                P08_v = [J0_v[i] / (ch2[i] ** 4) for i in range(nq)]
                for r in range(R + 1):
                    rw[r] = _dot_q(Phi[r], [P08_v[i] * ((dmp[i] ** 2) / m2sq) * meas[i] for i in range(nq)]) + s2_4[r]
                    rw[R + 1 + r] = _dot_q(Phi[r], [P08_v[i] * (one / m2) * meas[i] for i in range(nq)])
                    rw[2 * (R + 1) + r] = _dot_q(Phi[r], [P08_v[i] * (one / (m2 * dmp[i])) * meas[i] for i in range(nq)]) + s3_4[r]
            rw[-1] = kf
            return rnorm_mp(rw)
        return next(rw for m, rw in r3_sc_rows if m == meta)

    def build_bh_vectors_improved_mp(m_bh2_f: float, b0_f: float = 2.0) -> Dict[str, Any]:
        """Construct exact conical BH core & BH+eikonal vectors in [B_{2,imp}, F_2, B_{3,imp}, c_fwd3]."""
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
            kf = one / m2sq
            s2_0, s3_0, s2_4, s3_4 = fwd_sub_exact_mp(m2)

            tab00 = _jacobi_table_mp(j_top, 0, 0, z)
            tab08 = _jacobi_table_mp(j_top - 4, 0, 8, z) if j_top >= 4 else None
            sum_p00 = [zero] * nq
            sum_p08 = [zero] * nq
            sw0, sw4 = zero, zero
            for J in range(0, j_top + 1, 2):
                b_j = max(0.25, 2.0 * max(J, 0.5) / m_sq)
                wt = w_m[im] * (mp.mpf(4 * (2 * J + 1)) / m2) * mp.besselk(0, p_ir * mp.mpf(repr(b_j)))
                if J < 4:
                    sw0 += wt
                    p00_J = tab00[J]
                    for i in range(nq):
                        sum_p00[i] += wt * p00_J[i]
                else:
                    wt_half = wt * mp.mpf("0.5")
                    sw0 += wt_half
                    sw4 += wt_half
                    p00_J = tab00[J]
                    p08_J = tab08[J - 4]
                    for i in range(nq):
                        sum_p00[i] += wt_half * p00_J[i]
                        sum_p08[i] += wt_half * p08_J[i]

            w1_tot = [((m2 / dmp[i]) * sum_p00[i] + ((dmp[i] ** 2) / m2sq) * sum_p08[i]) * meas[i] for i in range(nq)]
            w2_tot = [((-one / m2) * sum_p00[i] + (one / m2) * sum_p08[i]) * meas[i] for i in range(nq)]
            w3_tot = [(kf * sum_p00[i] + (one / (m2 * dmp[i])) * sum_p08[i]) * meas[i] for i in range(nq)]
            for r in range(R + 1):
                V_core_raw[r] += _dot_q(Phi[r], w1_tot) - sw0 * s2_0[r] + sw4 * s2_4[r]
                V_core_raw[R + 1 + r] += _dot_q(Phi[r], w2_tot)
                V_core_raw[2 * (R + 1) + r] += _dot_q(Phi[r], w3_tot) - sw0 * s3_0[r] + sw4 * s3_4[r]
            V_core_raw[-1] += (sw0 + sw4) * kf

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
            "m_bh2": m_bh2_f,
            "b0": b0_f,
            "bh_core": V_core,
            "bh_matched": V_matched,
            "bh_eik_tail_frac": float(ve_norm / vp_norm),
            "bh_core_g0_norm": float(V_core[-1]),
            "bh_matched_g0_norm": float(V_matched[-1]),
        }

    def build_vs_benchmark_vectors_mp(n_terms: int = 300) -> Dict[str, Any]:
        """Build exact Type II Virasoro-Shapiro EFT target & finite-sum spectral check."""
        g0_vs = two * mp.zeta(3)
        # Analytic UV target of VS in [B_{2,imp}, F_2, B_{3,imp}, c_fwd3]:
        # Pointwise for p > 0, B2_VS(p) = 1/p^2 + g0_vs*p^4, F2_VS = 0, B3_VS = g0_vs, fwd3_VS = g0_vs!
        # Finite-sum UV realization up to n <= n_terms matches the exact unitary partial-wave sum:
        p4_inv = [None] * nq  # only needed via discrete residues below
        _ = p4_inv
        # Build discrete VS residue vector from exact closed-form r_n(p^2) = prod_{k=1}^{n-1}(k-p^2)^2/(n!)^2:
        # Weight = m2 = n so sum_{n=1}^\infty 2*n*r_n(0)/n^2 = 2*zeta(3).
        V_vs_sum = [zero] * nvar
        # Compute r_n(0) and r_n(p_i^2) incrementally: r_1 = 1, r_{n+1}(x) = r_n(x) * ((n-x)/(n+1))^2!
        r_vec = [one] * nq
        r0 = one
        for n in range(1, n_terms + 1):
            m2 = mp.mpf(n)
            m2sq = m2 * m2
            kf = one / m2sq
            dmp = [m2 - p2[i] for i in range(nq)]
            dpp = [m2 + p2[i] for i in range(nq)]
            for r in range(R + 1):
                w1 = sum(
                    Phi[r][i] * meas[i] * (
                        m2 * ((m2 / dmp[i]) + (dmp[i] ** 2) / m2sq) * r_vec[i]
                        + m2 * (-p6[i] / (m2sq * dmp[i]) + p6[i] / (m2sq * dpp[i])) * r0
                    )
                    for i in range(nq)
                )
                w2 = sum(Phi[r][i] * meas[i] * zero for i in range(nq))  # (-1/m2 + 1/m2)*r_vec = 0 identically!
                w3 = sum(
                    Phi[r][i] * meas[i] * (
                        m2 * (kf + one / (m2 * dmp[i])) * r_vec[i]
                        + m2 * (-p2[i] / (m2sq * dmp[i]) + p2[i] / (m2sq * dpp[i])) * r0
                    )
                    for i in range(nq)
                )
                V_vs_sum[r] += w1
                V_vs_sum[R + 1 + r] += w2
                V_vs_sum[2 * (R + 1) + r] += w3
            V_vs_sum[-1] += two * m2 * r0 * kf
            if n < n_terms:
                n_mp = mp.mpf(n)
                np1 = mp.mpf(n + 1)
                r0 = r0 * ((n_mp / np1) ** 2)
                r_vec = [r_vec[i] * (((n_mp - p2[i]) / np1) ** 2) for i in range(nq)]

        # Analytic UV + p_ir-regulated target: V_pole + 2*zeta(3)*v_g0
        # NOTE: For finite-sum unitary UV amplitude, sum c_{n,J} M_{n,J} == V_UV_VS - g0_vs * v_g0
        V_vs_uv = [V_vs_sum[i] - g0_vs * v_g0[i] for i in range(nvar)]
        return {
            "g0_vs": float(g0_vs),
            "V_vs_sum": V_vs_sum,
            "V_vs_uv": V_vs_uv,
            "V_pole_ir": list(v_pole),
        }

    def audit_full_density_mp(c_mp: List[Any]) -> Dict[str, Any]:
        """Exact O(nq) full-density audit across all ~3,700 Regimes 1-4 scalar blocks."""
        B2 = [sum(c_mp[r] * Phi[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        F2 = [sum(c_mp[R + 1 + r] * Phi[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        B3 = [sum(c_mp[2 * (R + 1) + r] * Phi[r][i] for r in range(R + 1)) * meas[i] for i in range(nq)]
        c_s2 = c_mp[0:R + 1]
        c_s3 = c_mp[2 * (R + 1):3 * (R + 1)]
        cf3 = c_mp[-1]

        def _dot_sub(s2: List[Any], s3: List[Any]) -> Any:
            return sum(c_s2[r] * s2[r] for r in range(R + 1)) + sum(c_s3[r] * s3[r] for r in range(R + 1))

        sc_vals: List[Tuple[Tuple[str, float, float], float]] = []

        for blk in r1_cache:
            m2v, m2, dmp, m2sq = blk["m2v"], blk["m2"], blk["dmp"], blk["m2sq"]
            kf = one / m2sq
            cf_tot = kf * cf3
            sub0 = _dot_sub(blk["s2_0"], blk["s3_0"])
            sub4 = _dot_sub(blk["s2_4"], blk["s3_4"])
            w0 = [(m2 / dmp[i]) * B2[i] - (one / m2) * F2[i] + kf * B3[i] for i in range(nq)]
            w4 = [((dmp[i] ** 2) / m2sq) * B2[i] + (one / m2) * F2[i] + (one / (m2 * dmp[i])) * B3[i] for i in range(nq)]

            for idx_j, J in enumerate(blk["je"]):
                if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2v < min_j0_m2 - 1e-9:
                    continue
                pj = blk["p00_e"][idx_j]
                val = sum(pj[i] * w0[i] for i in range(nq)) - sub0 + cf_tot
                sc_vals.append((("h0", m2v, float(J)), float(val * blk["inv_n0"][idx_j])))

            for idx_j, J in enumerate(blk["je_4"]):
                p08 = blk["p08_e"][idx_j]
                val = sum(p08[i] * w4[i] for i in range(nq)) + sub4 + cf_tot
                sc_vals.append((("h4", m2v, float(J)), float(val * blk["inv_n4e"][idx_j])))

            for idx_j, J in enumerate(blk["jo"]):
                p08 = blk["p08_o"][idx_j]
                val = sum(p08[i] * w4[i] for i in range(nq)) + sub4 + cf_tot
                sc_vals.append((("h4", m2v, float(J)), float(val * blk["inv_n4o"][idx_j])))

        for bk in b_cache:
            val = sum(c_s2[r] * bk["b1_mp"][r] for r in range(R + 1))
            sc_vals.append((("b", 0.0, bk["bvf"]), float(val * bk["inv_nb"])))

        for rk in r2_cache:
            m2, dmp, m2sq = rk["m2"], rk["dmp"], rk["m2sq"]
            kf = one / m2sq
            cf_tot = kf * cf3
            sub0 = _dot_sub(rk["s2_0"], rk["s3_0"])
            sub4 = _dot_sub(rk["s2_4"], rk["s3_4"])
            J0_v, P08_v = rk["J0_v"], rk["P08_v"]
            v0 = sum(J0_v[i] * ((m2 / dmp[i]) * B2[i] - (one / m2) * F2[i] + kf * B3[i]) for i in range(nq)) - sub0 + cf_tot
            v4 = sum(P08_v[i] * (((dmp[i] ** 2) / m2sq) * B2[i] + (one / m2) * F2[i] + (one / (m2 * dmp[i])) * B3[i]) for i in range(nq)) + sub4 + cf_tot
            sc_vals.append((("r2_h0", rk["m2f"], rk["bvf"]), float(v0 * rk["inv_n0"])))
            sc_vals.append((("r2_h4", rk["m2f"], rk["bvf"]), float(v4 * rk["inv_n4"])))

        for meta, rw in r3_sc_rows:
            sc_vals.append((meta, float(sum(rw[i] * c_mp[i] for i in range(nvar)))))

        min_sc = min(v for _, v in sc_vals)
        return {
            "min_eig_mp_full": min_sc,
            "sc_vals": sc_vals,
            "n_audited": len(sc_vals),
        }

    return {
        "R": R, "p_ir": p_ir, "p_ir_f": p_ir_f, "nvar": nvar, "p_max": p_max, "nq": nq, "dps": dps,
        "v_pole": v_pole, "v_g0": v_g0,
        "vec_norm_mp": vec_norm_mp, "rnorm_mp": rnorm_mp,
        "r1_cache": r1_cache, "b_cache": b_cache, "r2_cache": r2_cache, "r3_sc_rows": r3_sc_rows,
        "materialize_block_mp": materialize_block_mp,
        "build_bh_vectors_improved_mp": build_bh_vectors_improved_mp,
        "build_vs_benchmark_vectors_mp": build_vs_benchmark_vectors_mp,
        "audit_full_density_mp": audit_full_density_mp,
    }


# ---------------------------------------------------------------------------
# 3. Vectorized Float64 Primal & Dual LP for Local Checks + EFM Spectra
# ---------------------------------------------------------------------------


def _build_improved_lp_data(R: int, p_ir_f: float, min_j0_m2: float = 0.0) -> Dict[str, Any]:
    """Build exact vectorized float64 rows matching _build_improved_mp_context."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.special import eval_jacobi, j0 as sp_j0

    p_max = 0.85
    nvar = 3 * (R + 1) + 1
    edges = [0.0, 0.05, 0.25, 0.45, 0.65, 0.85]
    npts = [32, 48, 48, 48, 48]
    p_segs, w_segs = [], []
    for a, b, ne in zip(edges[:-1], edges[1:], npts):
        x, w = leggauss(ne)
        p_segs.append(0.5 * (b - a) * x + 0.5 * (b + a))
        w_segs.append(0.5 * (b - a) * w)
    p_f = np.concatenate(p_segs)
    meas_f = p_f * np.concatenate(w_segs)
    p2_f = p_f * p_f
    p4_f = p2_f * p2_f
    p6_f = p4_f * p2_f
    u_f = 2.0 * p_f / p_max - 1.0
    Phi_f = np.vstack([((p_max - p_f) ** 4) * eval_jacobi(r, 0, 0, u_f) for r in range(R + 1)])

    vp = np.zeros(nvar, dtype=np.float64)
    vp[:R + 1] = Phi_f @ (meas_f / (p2_f + p_ir_f ** 2))
    vg0 = np.zeros(nvar, dtype=np.float64)
    vg0[:R + 1] = Phi_f @ (meas_f * p4_f)
    vg0[2 * (R + 1):3 * (R + 1)] = Phi_f @ meas_f
    vg0[-1] = 1.0

    def rnorm_f(rw: np.ndarray, fl: float = 1e-12) -> np.ndarray:
        return rw / max(float(np.linalg.norm(rw)), fl)

    rows_l: List[np.ndarray] = []
    meta_l: List[Tuple[str, float, float]] = []
    sample_blocks: Dict[Tuple[str, float, float], np.ndarray] = {}

    m2_aud = [float(x) for x in np.geomspace(1.0, 4000.0, 100)]
    je_aud = list(range(0, 42, 2)) + [48, 60, 80]
    jo_aud = list(range(5, 41, 2)) + [49, 61, 81]
    for ir in sorted(set(list(range(0, len(m2_aud), 2)) + [len(m2_aud) - 1])):
        m2 = m2_aud[ir]
        m2sq = m2 * m2
        kf = 1.0 / m2sq
        zf = 1.0 - 2.0 * p2_f / m2
        dmp = m2 - p2_f
        dpp = m2 + p2_f
        s2_0 = Phi_f @ ((p6_f / (m2sq * dmp)) * meas_f)
        s3_0 = Phi_f @ ((p2_f / (m2sq * dmp)) * meas_f)
        s2_4 = Phi_f @ ((p6_f / (m2sq * dpp)) * meas_f)
        s3_4 = Phi_f @ ((p2_f / (m2sq * dpp)) * meas_f)

        for J in je_aud:
            if J == 0 and min_j0_m2 > 1.0 and 0.5 < m2 < min_j0_m2 - 1e-9:
                continue
            pj = eval_jacobi(J, 0, 0, zf)
            rw = np.zeros(nvar, dtype=np.float64)
            rw[:R + 1] = Phi_f @ (pj * (m2 / dmp) * meas_f) - s2_0
            rw[R + 1:2 * (R + 1)] = Phi_f @ (pj * (-1.0 / m2) * meas_f)
            rw[2 * (R + 1):3 * (R + 1)] = Phi_f @ (pj * kf * meas_f) - s3_0
            rw[-1] = kf
            rwn = rnorm_f(rw)
            rows_l.append(rwn)
            meta_l.append(("h0", m2, float(J)))
            if m2 == 1.0 and J == 2:
                sample_blocks[("h0", 1.0, 2.0)] = rwn

        for J in [J for J in je_aud if J >= 4] + jo_aud:
            p08 = eval_jacobi(J - 4, 0, 8, zf)
            rw = np.zeros(nvar, dtype=np.float64)
            rw[:R + 1] = Phi_f @ (p08 * ((dmp * dmp) / m2sq) * meas_f) + s2_4
            rw[R + 1:2 * (R + 1)] = Phi_f @ (p08 * (1.0 / m2) * meas_f)
            rw[2 * (R + 1):3 * (R + 1)] = Phi_f @ (p08 * (1.0 / (m2 * dmp)) * meas_f) + s3_4
            rw[-1] = kf
            rwn = rnorm_f(rw)
            rows_l.append(rwn)
            meta_l.append(("h4", m2, float(J)))
            if m2 == 1.0 and J == 4:
                sample_blocks[("h4", 1.0, 4.0)] = rwn

    b_aud = [float(bv) for bv in np.unique(np.concatenate([np.linspace(0.0, 40.0, 100), np.geomspace(40.0, 500.0, 60)]))]
    for ib in range(0, len(b_aud), 2):
        bvf = b_aud[ib]
        rw = np.zeros(nvar, dtype=np.float64)
        rw[:R + 1] = Phi_f @ (sp_j0(bvf * p_f) * meas_f)
        rows_l.append(rnorm_f(rw))
        meta_l.append(("b", 0.0, bvf))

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
        m2sq = m2f * m2f
        kf = 1.0 / m2sq
        th_f = 2.0 * np.arcsin(p_f / m_sq)
        sq_f = np.sqrt(np.where(th_f > 1e-12, th_f / np.sin(th_f), 1.0))
        J0_v = sp_j0(0.5 * bvf * m_sq * th_f) * sq_f
        dmp = m2f - p2_f
        dpp = m2f + p2_f
        P08_v = J0_v / ((1.0 - p2_f / m2f) ** 4)
        s2_0 = Phi_f @ ((p6_f / (m2sq * dmp)) * meas_f)
        s3_0 = Phi_f @ ((p2_f / (m2sq * dmp)) * meas_f)
        s2_4 = Phi_f @ ((p6_f / (m2sq * dpp)) * meas_f)
        s3_4 = Phi_f @ ((p2_f / (m2sq * dpp)) * meas_f)

        rw0 = np.zeros(nvar, dtype=np.float64)
        rw0[:R + 1] = Phi_f @ (J0_v * (m2f / dmp) * meas_f) - s2_0
        rw0[R + 1:2 * (R + 1)] = Phi_f @ (J0_v * (-1.0 / m2f) * meas_f)
        rw0[2 * (R + 1):3 * (R + 1)] = Phi_f @ (J0_v * kf * meas_f) - s3_0
        rw0[-1] = kf
        rows_l.append(rnorm_f(rw0)); meta_l.append(("r2_h0", m2f, bvf))

        rw4 = np.zeros(nvar, dtype=np.float64)
        rw4[:R + 1] = Phi_f @ (P08_v * ((dmp * dmp) / m2sq) * meas_f) + s2_4
        rw4[R + 1:2 * (R + 1)] = Phi_f @ (P08_v * (1.0 / m2f) * meas_f)
        rw4[2 * (R + 1):3 * (R + 1)] = Phi_f @ (P08_v * (1.0 / (m2f * dmp)) * meas_f) + s3_4
        rw4[-1] = kf
        rows_l.append(rnorm_f(rw4)); meta_l.append(("r2_h4", m2f, bvf))

    dp0 = np.array([((-1) ** (r - 1)) * (p_max ** 3) * (4 + r * (r + 1)) for r in range(R + 1)], dtype=np.float64)
    rw_binf = np.zeros(nvar, dtype=np.float64); rw_binf[:R + 1] = -dp0
    rows_l.append(rnorm_f(rw_binf)); meta_l.append(("r3_binf", 0.0, 0.0))

    for m2f in np.geomspace(1.0, 4000.0, 40):
        m2sq = m2f * m2f
        kf = 1.0 / m2sq
        dmp, dpp = m2f - p2_f, m2f + p2_f
        s2_0 = Phi_f @ ((p6_f / (m2sq * dmp)) * meas_f)
        s3_0 = Phi_f @ ((p2_f / (m2sq * dmp)) * meas_f)
        s2_4 = Phi_f @ ((p6_f / (m2sq * dpp)) * meas_f)
        s3_4 = Phi_f @ ((p2_f / (m2sq * dpp)) * meas_f)
        rw0 = np.zeros(nvar, dtype=np.float64)
        rw0[:R + 1] = -s2_0; rw0[2 * (R + 1):3 * (R + 1)] = -s3_0; rw0[-1] = kf
        rows_l.append(rnorm_f(rw0)); meta_l.append(("h0_Jinf", float(m2f), 9999.0))
        rw4 = np.zeros(nvar, dtype=np.float64)
        rw4[:R + 1] = s2_4; rw4[2 * (R + 1):3 * (R + 1)] = s3_4; rw4[-1] = kf
        rows_l.append(rnorm_f(rw4)); meta_l.append(("h4_Jinf", float(m2f), 9999.0))

    for imf in np.geomspace(1e-4, 1.0, 12):
        m2f = 1.0 / imf
        m2sq = m2f * m2f
        kf = imf * imf
        dmp, dpp = m2f - p2_f, m2f + p2_f
        s2_0 = Phi_f @ ((p6_f / (m2sq * dmp)) * meas_f)
        s3_0 = Phi_f @ ((p2_f / (m2sq * dmp)) * meas_f)
        s2_4 = Phi_f @ ((p6_f / (m2sq * dpp)) * meas_f)
        s3_4 = Phi_f @ ((p2_f / (m2sq * dpp)) * meas_f)
        for bvf in (250.0, 1000.0, 1e4, 1e6):
            ib3 = 1.0 / (bvf ** 3)
            rw0 = np.zeros(nvar, dtype=np.float64)
            rw0[:R + 1] = -ib3 * dp0 - s2_0; rw0[R + 1:2 * (R + 1)] = ib3 * imf * dp0; rw0[2 * (R + 1):3 * (R + 1)] = -ib3 * kf * dp0 - s3_0; rw0[-1] = kf
            rows_l.append(rnorm_f(rw0)); meta_l.append(("r3_h0", m2f, bvf))
            rw4 = np.zeros(nvar, dtype=np.float64)
            rw4[:R + 1] = -ib3 * dp0 + s2_4; rw4[R + 1:2 * (R + 1)] = -ib3 * imf * dp0; rw4[2 * (R + 1):3 * (R + 1)] = -ib3 * kf * dp0 + s3_4; rw4[-1] = kf
            rows_l.append(rnorm_f(rw4)); meta_l.append(("r3_h4", m2f, bvf))

    return {"M": np.vstack(rows_l), "meta": meta_l, "vp": vp, "vg0": vg0, "sample_blocks": sample_blocks}


def solve_improved_primal_lp(R: int, p_ir_f: float, min_j0_m2: float) -> Dict[str, Any]:
    """Solve exact zero-truncation primal & dual LP locally in float64."""
    import numpy as np
    from scipy.optimize import linprog

    t0 = time.time()
    d = _build_improved_lp_data(R=R, p_ir_f=p_ir_f, min_j0_m2=min_j0_m2)
    M, meta, vp, vg0 = d["M"], d["meta"], d["vp"], d["vg0"]
    n_st = M.shape[0]
    A_eq = np.hstack([M.T, -vg0[:, None]])
    c_obj = np.zeros(n_st + 1, dtype=np.float64)
    c_obj[-1] = -1.0
    bnds = [(0.0, None)] * n_st + [(None, None)]
    tol_opt = {"dual_feasibility_tolerance": 1e-6, "primal_feasibility_tolerance": 1e-6}
    res = None
    for meth, opts in (("highs", None), ("highs-ipm", None), ("highs", tol_opt), ("highs-ds", tol_opt)):
        res = linprog(c_obj, A_eq=A_eq, b_eq=vp, bounds=bnds, method=meth, options=opts)
        if res.success and res.fun is not None:
            break
    res_d = None
    for meth, opts in (("highs", None), ("highs", tol_opt), ("highs-ds", tol_opt)):
        res_d = linprog(vp, A_ub=-M, b_ub=np.zeros(n_st), A_eq=vg0[None, :], b_eq=np.array([-1.0]), bounds=(None, None), method=meth, options=opts)
        if res_d.success and res_d.fun is not None:
            break
    if not res.success or res.fun is None:
        return {"R": R, "p_ir": p_ir_f, "min_j0_m2": min_j0_m2, "feasible": False, "message": str(res.message)}
    y = res.x[:n_st]
    top_idx = np.argsort(y)[-12:][::-1]
    top_states = [{"meta": [meta[i][0], float(meta[i][1]), float(meta[i][2])], "weight": float(y[i])} for i in top_idx if y[i] > 1e-9]
    eq_res = float(np.linalg.norm(A_eq @ res.x - vp) / max(1e-30, np.linalg.norm(vp)))
    return {
        "R": R, "p_ir": p_ir_f, "min_j0_m2": min_j0_m2, "feasible": True,
        "primal_max": float(-res.fun),
        "dual_lp_min": float(res_d.fun) if (res_d.success and res_d.fun is not None) else None,
        "c_opt_lp": res_d.x.tolist() if (res_d.success and res_d.x is not None) else None,
        "rel_eq_res": eq_res,
        "n_states": n_st,
        "n_active": int(np.sum(y > 1e-9)),
        "top_states": top_states,
        "elapsed_sec": round(time.time() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 4. Arbitrary-Precision 1x1 Scalar SDPB Solver + Virasoro-Shapiro Audit
# ---------------------------------------------------------------------------


def _solve_improved_sdpb_with_ctx(
    ctx: Dict[str, Any],
    kind: str,
    eq_zero: List[List[Any]],
    norm_v: List[Any],
    obj_v: List[Any],
    min_j0_m2: float = 0.0,
    extra_sc_rows: Optional[List[List[Any]]] = None,
    sdpb_prec: int = 384,
    max_iters: int = 700,
    max_cp: int = 10,
    tag: str = "imp",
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

    # Dense initial cp=0 seed (~1,250-1,600 scalar rows) so bound_at_eta & eta_max converge cleanly at cp=0!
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
            mk = ("h0", m2v, float(J))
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
            for ch in ("r2_h0", "r2_h4"):
                mk = (ch, rk["m2f"], rk["bvf"])
                sc_rows_mp.append(mat(mk)); used_metas.add(mk)

    for ii, (meta, rw) in enumerate(ctx["r3_sc_rows"]):
        # Always include pure b->inf AND all 80 exact J->inf finite-m2 rows!
        if meta[0] in ("r3_binf", "h0_Jinf", "h4_Jinf") or ii % 3 == 0:
            sc_rows_mp.append(rw); used_metas.add(meta)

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
            f"  [{tag:20s} R={R:2d} cp={cp_round}] val={val:.6f} min_mp={min_eig_mp_full:.3e} eq={eq_err_mp:.1e} ||c||={c_norm:.2e} dt={float(res.get('elapsed_sec') or 0):.1f}s nblk={n_blk}",
            flush=True,
        )

        zeros_sc = [
            {"chan": m[0], "m2": m[1], "J": m[2], "val": v}
            for m, v in aud["sc_vals"]
            if m[0] in ("h0", "h4") and abs(v) < 1e-3
        ]
        efm_zeros_mp = {
            "n_sc_near_zero": len(zeros_sc),
            "sc_sample": sorted(zeros_sc, key=lambda x: abs(x["val"]))[:12],
        }

        if min_eig_mp_full >= -1e-9 or cp_round == max_cp - 1:
            break

        neg_sc = sorted([(m, v) for m, v in aud["sc_vals"] if v < -1e-9 and m not in used_metas], key=lambda x: x[1])[:240]
        if not neg_sc:
            break
        for m, _ in neg_sc:
            sc_rows_mp.append(mat(m))
            used_metas.add(m)

    # Evaluate exact Type II Virasoro-Shapiro feasibility on c_mp (must hold >= 0 on std_susy!)
    vs_check: Optional[Dict[str, float]] = None
    if c_mp is not None:
        vs_v = ctx["build_vs_benchmark_vectors_mp"](n_terms=300)
        dot_vs_sum = float(_row_dot(vs_v["V_vs_sum"], c_mp))
        dot_vs_uv = float(_row_dot(vs_v["V_vs_uv"], c_mp))
        dot_pole_ir = float(_row_dot(vs_v["V_pole_ir"], c_mp))
        dot_vg0 = float(_row_dot(ctx["v_g0"], c_mp))
        vs_check = {
            "c_dot_V_vs_uv": dot_vs_uv,
            "c_dot_V_vs_sum": dot_vs_sum,
            "c_dot_V_pole_ir": dot_pole_ir,
            "c_dot_v_g0": dot_vg0,
            "g0_vs": vs_v["g0_vs"],
        }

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
        "vs_check": vs_check,
        "efm_zeros": efm_zeros_mp,
        "c_mp_str": [mp.nstr(x, n=40, strip_zeros=True) for x in c_mp] if c_mp is not None else None,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=sdpb_image, cpu=8.0, memory=16384, max_containers=28, timeout=2400)
def task_improved_exp1a(args: Tuple[str, int, float, float]) -> Dict[str, Any]:
    """Exp 1A exact zero-truncation worker: [B_{2,imp}, F_2, B_{3,imp}, c_fwd3]."""
    group_tag, R, p_ir_f, min_j0_m2 = args
    dps = 90 if R >= 14 else 75
    sdpb_prec = 512 if R >= 14 else 384
    max_iters = 900 if R >= 14 else 700
    ctx = _build_improved_mp_context(R=R, p_ir_f=p_ir_f, min_j0_m2=min_j0_m2, dps=dps)
    norm_v = [-x for x in ctx["v_g0"]]
    obj_v = list(ctx["v_pole"])
    res = _solve_improved_sdpb_with_ctx(
        ctx, kind="susy_improved", eq_zero=[], norm_v=norm_v, obj_v=obj_v,
        min_j0_m2=min_j0_m2, sdpb_prec=sdpb_prec, max_iters=max_iters,
        max_cp=10, tag=f"1a_imp_{group_tag}_r{R}",
    )
    res["group"] = group_tag
    res.pop("c_mp_str", None)
    return res


@app.function(image=sdpb_image, cpu=8.0, memory=16384, max_containers=28, timeout=2400)
def task_improved_exp1c(args: Tuple[str, int, str, float, Optional[float], str]) -> Dict[str, Any]:
    """Exp 1C exact zero-truncation BH+eikonal matching worker (eta_max or g0_min/g0_max at fixed eta)."""
    import mpmath as mp

    mode, R, bh_model, m_bh2_f, eta_val, obj_kind = args
    ctx = _build_improved_mp_context(R=R, p_ir_f=0.01, min_j0_m2=0.0, dps=75)
    bh_info = ctx["build_bh_vectors_improved_mp"](m_bh2_f, b0_f=2.0)
    V_bh = bh_info[bh_model]

    if mode == "eta_max":
        norm_v = list(V_bh)
        obj_v = list(ctx["v_pole"])
        extra_sc = [[-x for x in ctx["v_g0"]]]  # (-v_g0) . c >= 0 (g0 >= 0)
        res = _solve_improved_sdpb_with_ctx(
            ctx, kind=f"eta_max_{bh_model}", eq_zero=[], norm_v=norm_v, obj_v=obj_v,
            extra_sc_rows=extra_sc, sdpb_prec=384, max_iters=700, max_cp=10,
            tag=f"1c_imp_eta_{bh_model[:4]}_m{int(m_bh2_f)}_r{R}",
        )
        out_val = res["value"]
    elif mode == "bound_at_eta":
        assert eta_val is not None
        eta_mp = mp.mpf(repr(float(eta_val)))
        vp_eff = [ctx["v_pole"][i] - eta_mp * V_bh[i] for i in range(ctx["nvar"])]
        if obj_kind == "g0_max":
            norm_v = [-x for x in ctx["v_g0"]]
            res = _solve_improved_sdpb_with_ctx(
                ctx, kind=f"g0_max_eta{eta_val}", eq_zero=[], norm_v=norm_v, obj_v=vp_eff,
                sdpb_prec=384, max_iters=700, max_cp=10,
                tag=f"1c_imp_g0x_e{int(round(100*eta_val))}_r{R}",
            )
            out_val = res["value"]
        elif obj_kind == "g0_min":
            norm_v = list(ctx["v_g0"])
            res = _solve_improved_sdpb_with_ctx(
                ctx, kind=f"g0_min_eta{eta_val}", eq_zero=[], norm_v=norm_v, obj_v=vp_eff,
                sdpb_prec=384, max_iters=700, max_cp=10,
                tag=f"1c_imp_g0n_e{int(round(100*eta_val))}_r{R}",
            )
            out_val = -res["value"] if res["value"] is not None else None
        else:
            raise ValueError(f"Unknown obj_kind={obj_kind}")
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
    res["bh_core_g0_norm"] = bh_info["bh_core_g0_norm"]
    res["bh_matched_g0_norm"] = bh_info["bh_matched_g0_norm"]
    return res


@app.function(image=sdpb_image, cpu=2.0, memory=4096, timeout=300, volumes={"/results": vol})
def save_improved_volume(payload: Dict[str, Any]) -> str:
    path = "/results/stage1_improved_sdpb_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)
    vol.commit()
    return path


# ---------------------------------------------------------------------------
# 5. Mandatory Local Unit & Verification Suite (--test-local)
# ---------------------------------------------------------------------------


def _verify_analytic_identities() -> Dict[str, float]:
    """Verify exact all-order B_{2,imp}, F_2, B_{3,imp} identities on Virasoro-Shapiro and non-SUSY f_ns."""
    import mpmath as mp

    mp.mp.dps = 50
    one = mp.mpf(1)

    # (a) Non-SUSY rational crossing-symmetric scalar+spin test f_ns(s,t,u) = 1/((2-s)(3-s)(4-t)(4-u))
    def f_ns(s, t):
        u = -s - t
        return one / ((2 - s) * (3 - s) * (4 - t) * (4 - u))

    p2_t = mp.mpf("0.7225")
    g0_ns = f_ns(mp.mpf(0), mp.mpf(0))
    r_s2 = one / ((4 + p2_t) * (6 - p2_t))
    r_s3 = -one / ((4 + p2_t) * (7 - p2_t))
    r_u4 = one / ((6 - p2_t) * (7 - p2_t) * (4 + p2_t))
    rule1_ns = (mp.mpf(4) / (2 - p2_t)) * r_s2 + (mp.mpf(9) / (3 - p2_t)) * r_s3 + (((4 - p2_t) ** 2) / 4) * r_u4
    sub_ns = (p2_t ** 2) * (
        (p2_t / (2 * (2 - p2_t))) / 24 + (p2_t / (3 * (3 - p2_t))) * (-one / 28) - (p2_t / (4 * (4 + p2_t))) / 168
    )
    err_nonsusy_b2 = float(abs((rule1_ns - sub_ns) - (p2_t ** 2) * g0_ns))
    assert err_nonsusy_b2 < 1e-40, f"Non-SUSY B2_imp identity failed: {err_nonsusy_b2}"

    # (b) Virasoro-Shapiro closed-form B_{2,imp}, F_2, B_{3,imp}, c_fwd3 at p=0.60 & p=0.85
    # Verify exact sum-rule value using N=400 closed-form residues + Euler-Maclaurin zeta tail!
    def check_vs_p(p_val_s: str, n_vs: int = 400) -> Dict[str, float]:
        p = mp.mpf(p_val_s)
        p2 = p * p
        b2_s = f2_s = b3_s = fwd_s = mp.mpf(0)
        rn_p = one
        rn_0 = one
        # Wait: r_n(p^2) ~ n^{-2 p^2 - 2} for large n! Weight = n => O(n^{-1 - 2 p^2}).
        # Exact partial sum for B3_imp converges as O(n^{-2}), B2_imp converges as O(n^{-2 p^2})!
        for n in range(1, n_vs + 1):
            m2 = mp.mpf(n)
            m2sq = m2 * m2
            dmp, dpp = m2 - p2, m2 + p2
            b2_0 = (m2 / dmp) * rn_p - ((p2 ** 3) / (m2sq * dmp)) * rn_0
            b2_4 = ((dmp * dmp) / m2sq) * rn_p + ((p2 ** 3) / (m2sq * dpp)) * rn_0
            f2_0 = (-one / m2) * rn_p
            f2_4 = (one / m2) * rn_p
            b3_0 = (one / m2sq) * rn_p - (p2 / (m2sq * dmp)) * rn_0
            b3_4 = (one / (m2 * dmp)) * rn_p + (p2 / (m2sq * dpp)) * rn_0
            b2_s += m2 * (b2_0 + b2_4)
            f2_s += m2 * (f2_0 + f2_4)
            b3_s += m2 * (b3_0 + b3_4)
            fwd_s += 2 * m2 * rn_0 / m2sq
            if n < n_vs:
                nn, np1 = mp.mpf(n), mp.mpf(n + 1)
                rn_0 *= (nn / np1) ** 2
                rn_p *= ((nn - p2) / np1) ** 2
        g0_vs = 2 * mp.zeta(3)
        b2_target = one / p2 + g0_vs * (p2 * p2)
        return {
            "b2_rel_err_n400": float(abs(b2_s - b2_target) / abs(b2_target)),
            "f2_abs": float(abs(f2_s)),
            "b3_rel_err_n400": float(abs(b3_s - g0_vs) / g0_vs),
            "fwd3_rel_err_n400": float(abs(fwd_s - g0_vs) / g0_vs),
        }

    c_060 = check_vs_p("0.60")
    c_085 = check_vs_p("0.85")
    assert c_060["f2_abs"] == 0.0 and c_085["f2_abs"] == 0.0
    assert c_085["b2_rel_err_n400"] < 2e-5 and c_085["b3_rel_err_n400"] < 2e-5
    return {
        "nonsusy_b2_imp_err": err_nonsusy_b2,
        "vs_p060_b2_rel_err": c_060["b2_rel_err_n400"],
        "vs_p060_b3_rel_err": c_060["b3_rel_err_n400"],
        "vs_p085_b2_rel_err": c_085["b2_rel_err_n400"],
        "vs_p085_b3_rel_err": c_085["b3_rel_err_n400"],
    }


def run_test_local() -> Dict[str, Any]:
    """Run all local exactness, 75-digit equivalence, float64 parity, and R=6 BH/VS LP checks."""
    import mpmath as mp
    import numpy as np
    from scipy.optimize import linprog

    t0 = time.time()
    id_res = _verify_analytic_identities()

    mp.mp.dps = 75
    ctx = _build_improved_mp_context(R=6, p_ir_f=0.01, min_j0_m2=0.0, dps=75)
    c_test = [mp.mpf(1) / mp.mpf(k + 2) for k in range(ctx["nvar"])]
    aud = ctx["audit_full_density_mp"](c_test)
    rw0 = ctx["materialize_block_mp"](("h0", 1.0, 2.0))
    v_ex = float(sum(rw0[i] * c_test[i] for i in range(ctx["nvar"])))
    v_fa = next(v for m, v in aud["sc_vals"] if m == ("h0", 1.0, 2.0))
    fast_aud_rel = abs(v_ex - v_fa) / max(1e-30, abs(v_ex))
    assert fast_aud_rel < 1e-13, f"Fast audit mismatch: {fast_aud_rel}"

    # Verify float64 LP builder matches 75-digit mpmath to < 1e-14
    lp_data = _build_improved_lp_data(R=6, p_ir_f=0.01, min_j0_m2=0.0)
    rw_mp_4 = ctx["materialize_block_mp"](("h4", 1.0, 4.0))
    err0 = float(np.linalg.norm(lp_data["sample_blocks"][("h0", 1.0, 2.0)] - np.array([float(x) for x in rw0])))
    err4 = float(np.linalg.norm(lp_data["sample_blocks"][("h4", 1.0, 4.0)] - np.array([float(x) for x in rw_mp_4])))
    f64_vs_mp_err = max(err0, err4)
    assert f64_vs_mp_err < 1e-13, f"Float64 vs mpmath error: {f64_vs_mp_err}"

    # Solve R=6 primal & dual LP locally across all 3 scalar-gap regimes
    lp_runs = {}
    for lbl, gap_m2 in (("std_susy", 0.0), ("pg_gap4", 4.0), ("no_j0", 1e9)):
        lp_r = solve_improved_primal_lp(R=6, p_ir_f=0.01, min_j0_m2=gap_m2)
        assert lp_r["feasible"] and lp_r["rel_eq_res"] < 1e-8, f"LP failed for {lbl}: {lp_r}"
        assert abs(lp_r["primal_max"] - lp_r["dual_lp_min"]) < 1e-6
        lp_runs[lbl] = lp_r
    assert lp_runs["std_susy"]["primal_max"] > 2.0 * float(mp.zeta(3))

    # Verify Virasoro-Shapiro feasibility and BH+eikonal cone membership + bound_at_eta at R=6
    vs_v = ctx["build_vs_benchmark_vectors_mp"](n_terms=300)
    c_std = lp_runs["std_susy"]["c_opt_lp"]
    vs_dot = sum(c_std[i] * float(vs_v["V_vs_uv"][i]) for i in range(ctx["nvar"]))
    assert vs_dot >= -1e-4, f"Virasoro-Shapiro violated at R=6: {vs_dot}"

    M_lp, vp_lp, vg0_lp = lp_data["M"], lp_data["vp"], lp_data["vg0"]
    bh_m4 = ctx["build_bh_vectors_improved_mp"](4.0, b0_f=2.0)
    V_core = np.array([float(x) for x in bh_m4["bh_core"]], dtype=np.float64)
    V_match = np.array([float(x) for x in bh_m4["bh_matched"]], dtype=np.float64)
    dot_core = float(np.dot(c_std, V_core))
    dot_match = float(np.dot(c_std, V_match))
    assert dot_core > 0.0 and dot_match > 0.0

    r_eta_c = linprog(vp_lp, A_ub=-M_lp, b_ub=np.zeros(len(M_lp)), A_eq=np.vstack([vg0_lp, V_core]), b_eq=np.array([0.0, 1.0]), bounds=(None, None), method="highs")
    r_eta_m = linprog(vp_lp, A_ub=-M_lp, b_ub=np.zeros(len(M_lp)), A_eq=np.vstack([vg0_lp, V_match]), b_eq=np.array([0.0, 1.0]), bounds=(None, None), method="highs")
    assert r_eta_c.success and r_eta_m.success and float(r_eta_m.fun) > 0.90

    bounds_eta = {}
    for eta in (0.25, 0.50, 0.75, 0.85):
        vp_eff = vp_lp - eta * V_match
        rmax = linprog(vp_eff, A_ub=-M_lp, b_ub=np.zeros(len(M_lp)), A_eq=vg0_lp[None, :], b_eq=np.array([-1.0]), bounds=(None, None), method="highs")
        rmin = linprog(vp_eff, A_ub=-M_lp, b_ub=np.zeros(len(M_lp)), A_eq=vg0_lp[None, :], b_eq=np.array([1.0]), bounds=(None, None), method="highs")
        assert rmax.success and rmin.success, f"bound_at_eta failed at eta={eta}"
        bounds_eta[str(eta)] = {"g0_min": float(-rmin.fun), "g0_max": float(rmax.fun)}

    out = {
        "pass": True,
        "identities": id_res,
        "fast_audit_rel_diff": fast_aud_rel,
        "float64_vs_mpmath_err": f64_vs_mp_err,
        "r6_lp_std_susy": lp_runs["std_susy"]["primal_max"],
        "r6_lp_pg_gap4": lp_runs["pg_gap4"]["primal_max"],
        "r6_lp_no_j0": lp_runs["no_j0"]["primal_max"],
        "r6_c_dot_V_vs_uv": vs_dot,
        "r6_dot_bh_core_m4": dot_core,
        "r6_dot_bh_matched_m4": dot_match,
        "r6_eta_max_core_m4": float(r_eta_c.fun),
        "r6_eta_max_matched_m4": float(r_eta_m.fun),
        "r6_bounds_at_eta_m4": bounds_eta,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print(f"[Improved Stage 1 TestLocal PASS ({out['elapsed_sec']:.2f}s)] {json.dumps(out, indent=2)}")
    return out


# ---------------------------------------------------------------------------
# 6. Modal Parallel Execution Roster (47 scalar SDPB jobs, zero GPUs)
# ---------------------------------------------------------------------------


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    test_res = run_test_local()
    assert test_res["pass"]

    # Local high-res Primal LP spectra across R=6, 8, 10, 12
    print("Computing exact improved Primal LP spectra locally across R=6..12...", flush=True)
    lp_spectra: List[Dict[str, Any]] = []
    for R_val in (6, 8, 10, 12):
        for gap_val in (0.0, 4.0, 1e9):
            lp_r = solve_improved_primal_lp(R=R_val, p_ir_f=0.01, min_j0_m2=gap_val)
            lp_r.pop("c_opt_lp", None)
            lp_spectra.append(lp_r)
            pm = lp_r.get("primal_max")
            pm_s = f"{pm:.5f}" if isinstance(pm, (int, float)) else str(pm)
            print(f"  [Primal LP R={R_val:2d} gap={gap_val:5.0g}] max={pm_s} active={lp_r.get('n_active')}", flush=True)

    # 21 Exp 1A jobs + 26 Exp 1C jobs = 47 Modal CPU jobs in parallel
    jobs_1a: List[Tuple[str, int, float, float]] = []
    for R_val in (6, 8, 10, 12, 14):
        for gap_val in (0.0, 4.0, 1e9):
            jobs_1a.append(("r_sweep", R_val, 0.01, gap_val))
    for p_ir_val in (0.03, 0.003):
        for gap_val in (0.0, 4.0, 1e9):
            jobs_1a.append(("pir_sweep", 10, p_ir_val, gap_val))

    jobs_1c: List[Tuple[str, int, str, float, Optional[float], str]] = []
    for R_val in (8, 10):
        for mbh2 in (1.0, 2.0, 4.0, 9.0):
            for mod_name in ("bh_core", "bh_matched"):
                jobs_1c.append(("eta_max", R_val, mod_name, mbh2, None, "eta_max"))
    for mod_name in ("bh_core", "bh_matched"):
        jobs_1c.append(("eta_max", 12, mod_name, 4.0, None, "eta_max"))
    for eta_v in (0.25, 0.50, 0.75, 0.85):
        jobs_1c.append(("bound_at_eta", 10, "bh_matched", 4.0, eta_v, "g0_max"))
        jobs_1c.append(("bound_at_eta", 10, "bh_matched", 4.0, eta_v, "g0_min"))

    print(f"Dispatching {len(jobs_1a)} Exp 1A + {len(jobs_1c)} Exp 1C = {len(jobs_1a) + len(jobs_1c)} CPU jobs concurrently...", flush=True)
    h_1a = [(j, task_improved_exp1a.spawn(j)) for j in jobs_1a]
    h_1c = [(j, task_improved_exp1c.spawn(j)) for j in jobs_1c]

    res_1a: List[Dict[str, Any]] = []
    partial_1a_path = ART_DIR / "stage1_improved_exp1a_partial.json"
    for j, h in sorted(h_1a, key=lambda x: x[0][1]):
        try:
            res_1a.append(h.get())
        except Exception as exc:
            res_1a.append({"group": j[0], "R": j[1], "p_ir": j[2], "min_j0_m2": j[3], "feasible": False, "error": str(exc)})
        partial_1a_path.write_text(json.dumps({"unit_test_local": test_res, "exp1a_exact_primal_lp": lp_spectra, "exp1a_exact_sdpb": res_1a}, indent=2, allow_nan=False))

    res_1c: List[Dict[str, Any]] = []
    partial_1c_path = ART_DIR / "stage1_improved_exp1c_partial.json"
    for j, h in sorted(h_1c, key=lambda x: x[0][1]):
        try:
            res_1c.append(h.get())
        except Exception as exc:
            res_1c.append({"mode": j[0], "R": j[1], "bh_model": j[2], "m_bh2": j[3], "eta_val": j[4], "obj_kind": j[5], "feasible": False, "error": str(exc)})
        partial_1c_path.write_text(json.dumps({"exp1c_exact_sdpb": res_1c}, indent=2, allow_nan=False))

    payload = {
        "unit_test_local": test_res,
        "exp1a_exact_primal_lp": lp_spectra,
        "exp1a_exact_sdpb": res_1a,
        "exp1c_exact_sdpb": res_1c,
        "n_jobs_total": len(jobs_1a) + len(jobs_1c),
        "n_feasible_total": sum(1 for r in (res_1a + res_1c) if r.get("feasible")),
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    vol_path = save_improved_volume.remote(payload)
    out_path = ART_DIR / "stage1_improved_sdpb_results.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(f"Saved improved Stage 1 results ({payload['n_feasible_total']}/{payload['n_jobs_total']} feasible) -> {out_path} & {vol_path}")


if __name__ == "__main__":
    if "--test-local" in sys.argv:
        run_test_local()
