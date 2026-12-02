"""Shared 115-digit multi-spin 6-point Type II Virasoro-Shapiro Gram & SDP engine for Wave 11 Pillar 3.

Reuses Wave 10's cached n=3,4,5 even-lambda tables (read-only) and computes/caches ONLY
the new odd-lambda (n=3..5) and n=6 multi-spin grids into `cache_vs_6pt_w11_n6_115dps.json`.
Uses exact 6-point NMHV spinor-helicity BCFW (`ym6_nmhv_bcfw_safe`, with `bg_ym_mp` fallback
near spurious poles) verified < 1e-110 against Berends-Giele.
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import multiprocessing
import os
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp_sparse
from scipy.optimize import linprog

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_WAVE10_DIR = os.path.join(_REPO_ROOT, "exploratory", "wave10_pillar1_6pt_multispin_uniqueness")
_WAVE9_DIR = os.path.join(_REPO_ROOT, "exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap")

for _rel in (
    os.path.join("exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt"),
    os.path.join("exploratory", "nonstring_4d_graviton", "moonshot2_regime2_finitewidth"),
    os.path.join("exploratory", "wave8_wall1_nonmhv_5pt_bootstrap"),
    os.path.join("exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap"),
):
    _p = os.path.join(_REPO_ROOT, _rel)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import core_6pt_mp as c6  # noqa: E402

WORK_DPS = 115
EVAL_DPS = 110
_PRE_CACHE: Dict[Tuple[int, int, int], Any] = {}

# Even-lambda channels (matching Wave 10 exactly)
EVEN_CHANNELS: List[Tuple[str, int, int, int, int]] = [
    ("h_sigma1_0_0", 1, 0, 0, 2),
    ("h_sigma2_0_0", 2, 0, 0, 2),
    ("h_sigma3_0_0", 3, 0, 0, 2),
    ("h_sigma4_0_0", 4, 0, 0, 2),
    ("h_sigma2_2_0", 2, 2, 0, 2),
    ("h_sigma3_2_0", 3, 2, 0, 2),
    ("h_sigma3_4_0", 3, 4, 0, 2),
    ("h_sigma4_2_0", 4, 2, 0, 2),
    ("h_sigma4_4_0", 4, 4, 0, 2),
    ("h_sigma4_6_0", 4, 6, 0, 2),
    ("h_sigma2_2_m2", 2, 2, -2, 0),
    ("h_sigma3_2_m2", 3, 2, -2, 0),
    ("h_sigma3_4_m2", 3, 4, -2, 0),
    ("h_sigma4_2_m2", 4, 2, -2, 0),
    ("h_sigma4_4_m2", 4, 4, -2, 0),
    ("h_sigma4_6_m2", 4, 6, -2, 0),
    ("h_sigma2_2_p2", 2, 2, 2, 4),
    ("h_sigma3_2_p2", 3, 2, 2, 4),
    ("h_sigma3_4_p2", 3, 4, 2, 4),
    ("h_sigma4_2_p2", 4, 2, 2, 4),
    ("h_sigma4_4_p2", 4, 4, 2, 4),
    ("h_sigma3_4_m4", 3, 4, -4, -2),
    ("h_sigma4_4_m4", 4, 4, -4, -2),
    ("h_sigma4_6_m4", 4, 6, -4, -2),
]

# Odd-lambda channels |lam| in {1, 3} for m <= 4
ODD_CHANNELS: List[Tuple[str, int, int, int, int]] = [
    ("h_sigma2_2_m1", 2, 2, -1, 1),
    ("h_sigma2_2_p1", 2, 2, 1, 3),
    ("h_sigma3_2_m1", 3, 2, -1, 1),
    ("h_sigma3_2_p1", 3, 2, 1, 3),
    ("h_sigma3_4_m1", 3, 4, -1, 1),
    ("h_sigma3_4_p1", 3, 4, 1, 3),
    ("h_sigma3_4_m3", 3, 4, -3, -1),
    ("h_sigma3_4_p3", 3, 4, 3, 5),
    ("h_sigma4_2_m1", 4, 2, -1, 1),
    ("h_sigma4_2_p1", 4, 2, 1, 3),
    ("h_sigma4_4_m1", 4, 4, -1, 1),
    ("h_sigma4_4_p1", 4, 4, 1, 3),
    ("h_sigma4_4_m3", 4, 4, -3, -1),
    ("h_sigma4_4_p3", 4, 4, 3, 5),
    ("h_sigma4_6_m1", 4, 6, -1, 1),
    ("h_sigma4_6_p1", 4, 6, 1, 3),
    ("h_sigma4_6_m3", 4, 6, -3, -1),
    ("h_sigma4_6_p3", 4, 6, 3, 5),
]

# Optional m=5 channels (S <= 4, |lam| <= 4) for n=6 if needed
M5_CHANNELS: List[Tuple[str, int, int, int, int]] = [
    ("h_sigma5_0_0", 5, 0, 0, 2),
    ("h_sigma5_2_0", 5, 2, 0, 2),
    ("h_sigma5_4_0", 5, 4, 0, 2),
    ("h_sigma5_2_m2", 5, 2, -2, 0),
    ("h_sigma5_4_m2", 5, 4, -2, 0),
    ("h_sigma5_2_p2", 5, 2, 2, 4),
    ("h_sigma5_4_p2", 5, 4, 2, 4),
    ("h_sigma5_4_m4", 5, 4, -4, -2),
    ("h_sigma5_2_m1", 5, 2, -1, 1),
    ("h_sigma5_2_p1", 5, 2, 1, 3),
    ("h_sigma5_4_m1", 5, 4, -1, 1),
    ("h_sigma5_4_p1", 5, 4, 1, 3),
    ("h_sigma5_4_m3", 5, 4, -3, -1),
    ("h_sigma5_4_p3", 5, 4, 3, 5),
]

ALL_M4_CHANNELS: List[Tuple[str, int, int, int, int]] = EVEN_CHANNELS + ODD_CHANNELS
ALL_M5_CHANNELS: List[Tuple[str, int, int, int, int]] = ALL_M4_CHANNELS + M5_CHANNELS
CH_SPEC_MAP: Dict[str, Tuple[str, int, int, int, int]] = {c[0]: c for c in ALL_M5_CHANNELS}
CH_INDEX_M4: Dict[str, int] = {c[0]: idx for idx, c in enumerate(ALL_M4_CHANNELS)}
CH_INDEX_M5: Dict[str, int] = {c[0]: idx for idx, c in enumerate(ALL_M5_CHANNELS)}

# Minimal certified 115-digit quadrature specs verified < 1e-105 across ALL |lam|<=4 at Gate 0
QUAD_SPEC: Dict[int, Tuple[int, int]] = {
    1: (1, 1),
    2: (4, 6),
    3: (6, 10),
    4: (8, 12),
    5: (8, 14),  # exact for S <= 4 at m=5
}


def _get_pre(m1: int, n: int, m2: int) -> Any:
    key = (m1, n, m2)
    if key not in _PRE_CACHE:
        _PRE_CACHE[key] = c6.precompute_pt_basis_6pt(m1, n, m2)
    return _PRE_CACHE[key]


def ym6_nmhv_bcfw_safe(
    order: Sequence[int],
    hels: Sequence[int],
    lams: Sequence[Sequence[mp.mpc]],
    tlams: Sequence[Sequence[mp.mpc]],
) -> mp.mpc:
    """Exact 3-channel <+, -] BCFW 6-pt NMHV Yang-Mills amplitude with Berends-Giele fallback."""
    rot = next(r for r in range(6) if hels[order[(r - 1) % 6]] == 1 and hels[order[r]] == -1)
    o = [order[(rot + k) % 6] for k in range(6)]
    h = [hels[x] for x in o]
    ang, sq = c6.ang_mp, c6.sq_br
    l0, l1, l2, l3, l4, l5 = [lams[x] for x in o]
    t0, t1, t2, t3, t4, t5 = [tlams[x] for x in o]
    tol = mp.mpf("1e-12")

    class _SpuriousPole(Exception):
        pass

    def pt_mhv(ls_list: Sequence[Sequence[mp.mpc]], m_idx: Tuple[int, int]) -> mp.mpc:
        a, b = m_idx
        num = ang(ls_list[a], ls_list[b]) ** 4
        den = mp.mpc(1)
        m = len(ls_list)
        for k in range(m):
            d = ang(ls_list[k], ls_list[(k + 1) % m])
            if abs(d) < tol:
                raise _SpuriousPole()
            den *= d
        return num / den

    def pt_anti(tls_list: Sequence[Sequence[mp.mpc]], p_idx: Tuple[int, int]) -> mp.mpc:
        a, b = p_idx
        num = sq(tls_list[a], tls_list[b]) ** 4
        den = mp.mpc(1)
        m = len(tls_list)
        for k in range(m):
            d = sq(tls_list[k], tls_list[(k + 1) % m])
            if abs(d) < tol:
                raise _SpuriousPole()
            den *= d
        return num / den

    try:
        d1, d1b, d3 = sq(t5, t1), sq(t1, t5), ang(l4, l0)
        if abs(d1) < tol or abs(d1b) < tol or abs(d3) < tol:
            raise _SpuriousPole()

        z1 = -sq(t0, t1) / d1
        l5h1 = [l5[i] - z1 * l0[i] for i in (0, 1)]
        c1 = sq(t0, t5) / d1b
        lP1 = [l1[i] + c1 * l0[i] for i in (0, 1)]
        s01 = ang(l0, l1) * sq(t0, t1)
        if abs(s01) < tol:
            raise _SpuriousPole()
        if h[1] == -1:
            mL1 = pt_mhv([l0, l1, lP1], (0, 1))
            mR1 = pt_mhv([lP1, l2, l3, l4, l5h1], (0, next(k for k in (2, 3, 4) if h[k] == -1) - 1))
        else:
            mL1 = pt_mhv([l0, l1, lP1], (0, 2))
            mR1 = pt_mhv([lP1, l2, l3, l4, l5h1], tuple(k - 1 for k in (2, 3, 4) if h[k] == -1))
        t_ch1 = -mL1 * (1 / s01) * mR1

        z3 = ang(l4, l5) / d3
        t0h3 = [t0[i] + z3 * t5[i] for i in (0, 1)]
        l5h3 = [l5[i] - z3 * l0[i] for i in (0, 1)]
        c3 = ang(l5, l0) / d3
        tP3 = [t4[i] + c3 * t5[i] for i in (0, 1)]
        s45 = ang(l4, l5) * sq(t4, t5)
        if abs(s45) < tol:
            raise _SpuriousPole()
        if h[4] == 1:
            mL3 = pt_anti([t0h3, t1, t2, t3, tP3], (next(k for k in (1, 2, 3) if h[k] == 1), 4))
            mR3 = pt_anti([tP3, t4, t5], (1, 2))
        else:
            mL3 = pt_anti([t0h3, t1, t2, t3, tP3], tuple(k for k in (1, 2, 3) if h[k] == 1))
            mR3 = pt_anti([tP3, t4, t5], (0, 2))
        t_ch3 = -mL3 * (1 / s45) * mR3

        t_ch2 = mp.mpc(0)
        nmL = sum(1 for k in (0, 1, 2) if h[k] == -1)
        if nmL in (1, 2):
            P012_mat = [[sum(lams[o[k]][a] * tlams[o[k]][b] for k in (0, 1, 2)) for b in (0, 1)] for a in (0, 1)]
            det0 = P012_mat[0][0] * P012_mat[1][1] - P012_mat[0][1] * P012_mat[1][0]
            lin = (
                P012_mat[0][0] * l0[1] * t5[1]
                + P012_mat[1][1] * l0[0] * t5[0]
                - P012_mat[0][1] * l0[1] * t5[0]
                - P012_mat[1][0] * l0[0] * t5[1]
            )
            if abs(lin) < tol or abs(det0) < tol:
                raise _SpuriousPole()
            z2 = -det0 / lin
            Ph = [[P012_mat[a][b] + z2 * l0[a] * t5[b] for b in (0, 1)] for a in (0, 1)]
            if abs(Ph[0][0]) >= abs(Ph[1][1]):
                sp_p = mp.sqrt(Ph[0][0])
                lP = [sp_p, Ph[1][0] / sp_p]
                tP = [sp_p, Ph[0][1] / sp_p]
            else:
                sp_p = mp.sqrt(Ph[1][1])
                lP = [Ph[0][1] / sp_p, sp_p]
                tP = [Ph[1][0] / sp_p, sp_p]
            l5h = [l5[i] - z2 * l0[i] for i in (0, 1)]
            t0h = [t0[i] + z2 * t5[i] for i in (0, 1)]
            if nmL == 2:
                mL = pt_mhv([l0, l1, l2, lP], tuple(k for k in (0, 1, 2) if h[k] == -1))
                mR = pt_mhv([lP, l3, l4, l5h], (0, next(k for k in (3, 4) if h[k] == -1) - 2))
            else:
                mL = pt_anti([t0h, t1, t2, tP], (1, 2))
                mR = pt_anti([tP, t3, t4, t5], (0, 3))
            t_ch2 = -mL * (1 / det0) * mR
        return t_ch1 + t_ch2 + t_ch3
    except _SpuriousPole:
        return c6.bg_ym_mp(order, hels, lams, tlams)


def eval_6pt_vs_triple_fast(
    n_val: int,
    m1_val: int,
    m2_val: int,
    z_val: mp.mpf,
    c12: mp.mpf,
    ph12: mp.mpf,
    c45: mp.mpf,
    ph45: mp.mpf,
    pre: Tuple[Any, Any, Any],
) -> mp.mpc:
    """Fast exact 6-pt Type II VS triple-pole integrand using BCFW YM."""
    perms, comb, pt_sparse = pre
    d1, d2, d3 = m1_val, n_val, m2_val
    kmax = min(d1, d2)
    ps = c6.build_6pt_triple_kin(n_val, m1_val, m2_val, z_val, c12, ph12, c45, ph45)
    sp = [c6.spinor_mp(p) for p in ps]
    lams = [x[0] for x in sp]
    tlams = [x[1] for x in sp]
    smat = [[c6.s_ij(lams, tlams, i, j) if i < j else mp.mpc(0) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(i):
            smat[i][j] = smat[j][i]

    def s_fn(i: int, j: int) -> mp.mpc:
        return smat[i][j]

    hels = [-1, -1, -1, +1, +1, +1]
    su1_02 = c6._binom_1m_series(-smat[0][2], d1)
    su3_14 = c6._binom_1m_series(-smat[1][4], d3)
    c04 = c6._binom_1m_series(-smat[0][4], d3)
    u3_part = [[mp.mpc(0)] * (d2 + 1) for _ in range(d3 + 1)]
    for l0 in range(d3 + 1):
        u2_ser = c6._binom_1m_series(-smat[0][5] - smat[0][4] - l0, d2)
        c_l0 = c04[l0]
        for l1 in range(d3 + 1 - l0):
            w = c_l0 * su3_14[l1]
            row = u3_part[l0 + l1]
            for j in range(d2 + 1):
                row[j] += w * u2_ser[j]
    su12 = c6._binom_1m_series(-smat[2][5], kmax)
    c24_base = c6._binom_1m_series(-smat[2][4], kmax + d3)
    t_kl = [[mp.mpc(0)] * (d3 + 1) for _ in range(kmax + 1)]
    for k0 in range(kmax + 1):
        for k1 in range(kmax + 1 - k0):
            for l in range(d3 + 1):
                t_kl[k0 + k1][l] += su12[k0] * comb[k1 + l][k1] * c24_base[k1 + l]
    KN = [[[mp.mpc(0)] * (d2 + 1) for _ in range(d3 + 1)] for _ in range(d1 + 1)]
    for i0 in range(d1 + 1):
        s_i0 = su1_02[i0]
        for k in range(kmax + 1 - i0):
            i_tot = i0 + k
            for l0 in range(d3 + 1):
                w = s_i0 * t_kl[k][l0]
                if not w:
                    continue
                for l1 in range(d3 + 1 - l0):
                    row_u3 = u3_part[l1]
                    tgt = KN[i_tot][l0 + l1]
                    for j in range(d2 + 1 - k):
                        tgt[j + k] += w * row_u3[j]

    AL = {a: ym6_nmhv_bcfw_safe([1] + list(a) + [3, 5], hels, lams, tlams) for a in perms}
    coeff = mp.mpc(0)
    for b in perms:
        nb = sum(AL[a] * c6.s_klt_kernel(a, b, s_fn, base_leg=1, cmp="<") for a in perms)
        dot_b = sum(val * KN[ri][rl][rj] for ri, rl, rj, val in pt_sparse[b])
        coeff += nb * dot_b

    ang0_P_3 = mp.sqrt(n_val) * (lams[0][0] * tlams[3][0] + lams[0][1] * tlams[3][1])
    w22 = ((1 + z_val) / 2) ** 2
    u_ph = (
        (c6.ang_mp(lams[1], lams[2]) ** 4 / (mp.mpf(m1_val) ** 2))
        * (c6.sq_br(tlams[4], tlams[5]) ** 4 / (mp.mpf(m2_val) ** 2))
        * (ang0_P_3 ** 4 / ((mp.mpf(n_val - m1_val) ** 2) * (mp.mpf(n_val - m2_val) ** 2)))
    )
    return (coeff * coeff) / u_ph * w22


def _worker_6pt(args: Tuple[int, int, int, str, str, str, str, str, Any, int]) -> Tuple[Any, str, str]:
    n, m1, m2, z_s, c1_s, ph1_s, c2_s, ph2_s, key, dps = args
    with mp.workdps(dps):
        pre = _get_pre(m1, n, m2)
        val = eval_6pt_vs_triple_fast(
            n, m1, m2, mp.mpf(z_s), mp.mpf(c1_s), mp.mpf(ph1_s), mp.mpf(c2_s), mp.mpf(ph2_s), pre
        )
        return key, mp.nstr(mp.re(val), dps - 2), mp.nstr(mp.im(val), dps - 2)


def _worker_5pt(args: Tuple[int, int, str, str, str, Any, int]) -> Tuple[Any, str, str]:
    n, m, z_s, c_s, ph_s, key, dps = args
    with mp.workdps(dps):
        z = mp.mpf(z_s)
        ps = c6._make_5pt_ps_nm(n, m, z, mp.mpf(c_s), mp.mpf(ph_s))
        sp_ = [c6.spinor_mp(p) for p in ps]
        ls = [x[0] for x in sp_]
        tl = [x[1] for x in sp_]
        raw = c5.res_M5_VS_dp_s12_n_s45_m(ps, n, m)
        fac = (
            (c6.ang_mp(ls[0], ls[1]) ** 4)
            * (c6.sq_br(tl[3], tl[4]) ** 4)
            * ((c6.sq_br(tl[2], tl[0]) * c6.sq_br(tl[2], tl[1]) / c6.sq_br(tl[0], tl[1])) ** 2)
        )
        scale5 = (mp.mpf(n) / 4) * (mp.mpf(m) ** 2) * (mp.mpf(n - m) ** 2)
        val = (raw / fac) * scale5 * (1 - z * z)
        return key, mp.nstr(mp.re(val), dps - 2), mp.nstr(mp.im(val), dps - 2)


def pleg_assoc(S: int, al: int, c: mp.mpf) -> mp.mpf:
    """Associated Legendre P_S^{al}(c) without Condon-Shortley phase."""
    if S == 0 and al == 0:
        return mp.mpf(1)
    if S == 2 and al == 0:
        return (3 * c * c - 1) / 2
    if S == 2 and al == 1:
        return 3 * c * mp.sqrt(1 - c * c)
    if S == 2 and al == 2:
        return 3 * (1 - c * c)
    if S == 4 and al == 0:
        return (35 * c ** 4 - 30 * c * c + 3) / 8
    if S == 4 and al == 1:
        return (mp.mpf(5) / 2) * (7 * c ** 3 - 3 * c) * mp.sqrt(1 - c * c)
    if S == 4 and al == 2:
        return (mp.mpf(15) / 2) * (7 * c * c - 1) * (1 - c * c)
    if S == 4 and al == 3:
        return 105 * c * ((1 - c * c) ** mp.mpf("1.5"))
    if S == 4 and al == 4:
        return 105 * ((1 - c * c) ** 2)
    if S == 6 and al == 0:
        return (231 * c ** 6 - 315 * c ** 4 + 105 * c * c - 5) / 16
    if S == 6 and al == 1:
        return (mp.mpf(21) / 8) * (33 * c ** 5 - 30 * c ** 3 + 5 * c) * mp.sqrt(1 - c * c)
    if S == 6 and al == 2:
        return (mp.mpf(105) / 8) * (33 * c ** 4 - 18 * c * c + 1) * (1 - c * c)
    if S == 6 and al == 3:
        return (mp.mpf(945) / 2) * (11 * c ** 3 - 3 * c) * ((1 - c * c) ** mp.mpf("1.5"))
    if S == 6 and al == 4:
        return (mp.mpf(945) / 2) * (11 * c * c - 1) * ((1 - c * c) ** 2)
    if S == 6 and al == 5:
        return 10395 * c * ((1 - c * c) ** mp.mpf("2.5"))
    if S == 6 and al == 6:
        return 10395 * ((1 - c * c) ** 3)
    raise ValueError(f"Unsupported (S={S}, al={al})")


def y_norm(S: int, lam: int, c: mp.mpf) -> mp.mpf:
    al = abs(lam)
    return pleg_assoc(S, al, c) * mp.sqrt(mp.mpf(2 * S + 1) * mp.factorial(S - al) / mp.factorial(S + al))


def eval_6pt_pair_grid_mp(
    ex: concurrent.futures.ProcessPoolExecutor,
    n: int,
    pairs: Sequence[Tuple[int, int]],
    z_list: Sequence[mp.mpf],
    quad_override: Optional[Dict[int, Tuple[int, int]]] = None,
    dps: int = WORK_DPS,
) -> Dict[Tuple[int, int], List[Dict[Tuple[int, int, int, int], mp.mpc]]]:
    """Evaluate raw 6-pt triple-pole grids across (m1, m2) pairs using Bose + conjugation symmetry."""
    qsp = quad_override or QUAD_SPEC
    gl_data = {m: c5.get_gj_mp(nc, 0, 0, dps=dps) for m, (nc, _) in qsp.items() if m >= 2}
    pos_idx = {m: [i for i, x in enumerate(gl_data[m][0]) if x >= 0] for m in gl_data}
    phis_map = {m: [2 * mp.pi * k / np_ for k in range(np_)] for m, (_, np_) in qsp.items() if m >= 2}

    tasks = []
    seen = {p: set() for p in pairs}
    for iz, z in enumerate(z_list):
        z_s = mp.nstr(z, dps - 2)
        for m1, m2 in pairs:
            nc1, np1 = qsp[m1]
            nc2, np2 = qsp[m2]
            i1s = [0] if m1 == 1 else pos_idx[m1]
            i2s = [0] if m2 == 1 else pos_idx[m2]
            k1s = [0] if m1 == 1 else range(np1)
            k2s = [0] if m2 == 1 else range(np2)
            for i1 in i1s:
                c1s = "0.2371" if m1 == 1 else mp.nstr(gl_data[m1][0][i1], dps - 2)
                for k1 in k1s:
                    ph1s = "0.513" if m1 == 1 else mp.nstr(phis_map[m1][k1], dps - 2)
                    for i2 in i2s:
                        c2s = "0.2371" if m2 == 1 else mp.nstr(gl_data[m2][0][i2], dps - 2)
                        for k2 in k2s:
                            if (iz, i1, k1, i2, k2) in seen[(m1, m2)]:
                                continue
                            ph2s = "0.513" if m2 == 1 else mp.nstr(phis_map[m2][k2], dps - 2)
                            tasks.append((n, m1, m2, z_s, c1s, ph1s, c2s, ph2s, (m1, m2, iz, i1, k1, i2, k2), dps))
                            k1c = 0 if m1 == 1 else (-k1) % np1
                            k2c = 0 if m2 == 1 else (-k2) % np2
                            seen[(m1, m2)].add((iz, i1, k1, i2, k2))
                            seen[(m1, m2)].add((iz, i1, k1c, i2, k2c))

    out = {p: [{} for _ in range(len(z_list))] for p in pairs}
    for (m1, m2, iz, i1, k1, i2, k2), r_s, i_s in ex.map(_worker_6pt, tasks, chunksize=28):
        val = mp.mpc(r_s, i_s)
        nc1, np1 = qsp[m1]
        nc2, np2 = qsp[m2]
        mp1, mp2 = np1 // 2, np2 // 2
        b1s = [(0, 0)] if m1 == 1 else [(i1, k1), (nc1 - 1 - i1, (k1 + mp1) % np1)]
        b2s = [(0, 0)] if m2 == 1 else [(i2, k2), (nc2 - 1 - i2, (k2 + mp2) % np2)]
        for bi1, dk1 in b1s:
            for bi2, dk2 in b2s:
                out[(m1, m2)][iz][(bi1, dk1, bi2, dk2)] = val
                d1c = 0 if m1 == 1 else (-dk1) % np1
                d2c = 0 if m2 == 1 else (-dk2) % np2
                out[(m1, m2)][iz][(bi1, d1c, bi2, d2c)] = mp.conj(val)
    return out


def eval_5pt_grid_mp(
    ex: concurrent.futures.ProcessPoolExecutor,
    n: int,
    ms: Sequence[int],
    z_list: Sequence[mp.mpf],
    quad_override: Optional[Dict[int, Tuple[int, int]]] = None,
    dps: int = WORK_DPS,
) -> Dict[int, List[Dict[Tuple[int, int], mp.mpc]]]:
    """Evaluate raw 5-pt double-pole grids across m in ms and z_list."""
    qsp = quad_override or QUAD_SPEC
    gl_data = {m: c5.get_gj_mp(nc, 0, 0, dps=dps) for m, (nc, _) in qsp.items() if m >= 2}
    pos_idx = {m: [i for i, x in enumerate(gl_data[m][0]) if x >= 0] for m in gl_data}
    phis_map = {m: [2 * mp.pi * k / np_ for k in range(np_)] for m, (_, np_) in qsp.items() if m >= 2}

    tasks = []
    seen = {m: set() for m in ms}
    for iz, z in enumerate(z_list):
        z_s = mp.nstr(z, dps - 2)
        for m in ms:
            nc, np_ = qsp[m]
            is_ = [0] if m == 1 else pos_idx[m]
            ks_ = [0] if m == 1 else range(np_)
            for i in is_:
                cs = "0.2371" if m == 1 else mp.nstr(gl_data[m][0][i], dps - 2)
                for k in ks_:
                    if (iz, i, k) in seen[m]:
                        continue
                    phs = "0.513" if m == 1 else mp.nstr(phis_map[m][k], dps - 2)
                    tasks.append((n, m, z_s, cs, phs, (m, iz, i, k), dps))
                    seen[m].add((iz, i, k))
                    if m >= 2:
                        seen[m].add((iz, i, (-k) % np_))

    out = {m: [{} for _ in range(len(z_list))] for m in ms}
    for (m, iz, i, k), r_s, i_s in ex.map(_worker_5pt, tasks, chunksize=8):
        val = mp.mpc(r_s, i_s)
        nc, np_ = qsp[m]
        mp_ = np_ // 2
        bs = [(0, 0)] if m == 1 else [(i, k), (nc - 1 - i, (k + mp_) % np_)]
        for bi, dk in bs:
            out[m][iz][(bi, dk)] = val
            if m >= 2:
                out[m][iz][(bi, (-dk) % np_)] = mp.conj(val)
    return out


def project_6pt_grid(
    tbls: Sequence[Dict[Tuple[int, int, int, int], mp.mpc]],
    m1: int, S1: int, lam1: int,
    m2: int, S2: int, lam2: int,
    gl_data: Dict[int, Tuple[List[mp.mpf], List[mp.mpf]]],
    phis_map: Dict[int, List[mp.mpf]],
    qsp: Dict[int, Tuple[int, int]],
) -> List[mp.mpc]:
    nc1, np1 = qsp[m1]
    nc2, np2 = qsp[m2]
    i1s = [(0, mp.mpf(1))] if m1 == 1 else [(i, gl_data[m1][1][i] / 2) for i in range(nc1)]
    i2s = [(0, mp.mpf(1))] if m2 == 1 else [(i, gl_data[m2][1][i] / 2) for i in range(nc2)]
    k1s = [(0, mp.mpf(1))] if m1 == 1 else [(k, mp.exp(1j * lam1 * phis_map[m1][k]) / np1) for k in range(np1)]
    k2s = [(0, mp.mpf(1))] if m2 == 1 else [(k, mp.exp(-1j * lam2 * phis_map[m2][k]) / np2) for k in range(np2)]
    y1s = [mp.mpf(1) if m1 == 1 else y_norm(S1, lam1, gl_data[m1][0][i]) for i, _ in i1s]
    y2s = [mp.mpf(1) if m2 == 1 else y_norm(S2, lam2, gl_data[m2][0][i]) for i, _ in i2s]

    res: List[mp.mpc] = []
    for tbl in tbls:
        tot = mp.mpc(0)
        for idx1, (i1, wi1) in enumerate(i1s):
            for k1, ek1 in k1s:
                w1 = wi1 * y1s[idx1] * ek1
                for idx2, (i2, wi2) in enumerate(i2s):
                    w12 = w1 * wi2 * y2s[idx2]
                    for k2, ek2 in k2s:
                        tot += w12 * ek2 * tbl[(i1, k1, i2, k2)]
        res.append(tot)
    return res


def project_6pt_batch(
    tbls: Sequence[Dict[Tuple[int, int, int, int], mp.mpc]],
    m1: int,
    chs1: Sequence[Tuple[str, int, int, int, int]],
    m2: int,
    chs2: Sequence[Tuple[str, int, int, int, int]],
    gl_data: Dict[int, Tuple[List[mp.mpf], List[mp.mpf]]],
    phis_map: Dict[int, List[mp.mpf]],
    qsp: Dict[int, Tuple[int, int]],
) -> Dict[Tuple[str, str], List[mp.mpc]]:
    """Separable 4-stage contraction across all channels (cn1, cn2) on (m1, m2) grid."""
    nc1, np1 = qsp[m1]
    nc2, np2 = qsp[m2]
    wi1 = [mp.mpf(1)] if m1 == 1 else [gl_data[m1][1][i] / 2 for i in range(nc1)]
    wi2 = [mp.mpf(1)] if m2 == 1 else [gl_data[m2][1][i] / 2 for i in range(nc2)]
    lams1 = sorted({c[3] for c in chs1})
    lams2 = sorted({c[3] for c in chs2})
    ek1 = {
        lam: ([mp.mpf(1)] if m1 == 1 else [mp.exp(1j * lam * phis_map[m1][k]) / np1 for k in range(np1)])
        for lam in lams1
    }
    ek2 = {
        lam: ([mp.mpf(1)] if m2 == 1 else [mp.exp(-1j * lam * phis_map[m2][k]) / np2 for k in range(np2)])
        for lam in lams2
    }
    wy1 = {
        c[0]: ([mp.mpf(1)] if m1 == 1 else [wi1[i] * y_norm(c[2], c[3], gl_data[m1][0][i]) for i in range(nc1)])
        for c in chs1
    }
    wy2 = {
        c[0]: ([mp.mpf(1)] if m2 == 1 else [wi2[i] * y_norm(c[2], c[3], gl_data[m2][0][i]) for i in range(nc2)])
        for c in chs2
    }

    out: Dict[Tuple[str, str], List[mp.mpc]] = {(c1[0], c2[0]): [] for c1 in chs1 for c2 in chs2}
    for tbl in tbls:
        # Stage 1: contract k2 per (lam2, i1, k1, i2)
        A = {
            lam2: [
                [
                    [
                        sum(ek2[lam2][k2] * tbl[(i1, k1, i2, k2)] for k2 in range(np2))
                        for i2 in range(nc2)
                    ]
                    for k1 in range(np1)
                ]
                for i1 in range(nc1)
            ]
            for lam2 in lams2
        }
        # Stage 2: contract i2 per (cn2, i1, k1)
        B = {}
        for cn2, _m2, _S2, lam2, _h2 in chs2:
            w2 = wy2[cn2]
            Alam = A[lam2]
            B[cn2] = [
                [
                    sum(w2[i2] * Alam[i1][k1][i2] for i2 in range(nc2))
                    for k1 in range(np1)
                ]
                for i1 in range(nc1)
            ]
        # Stage 3: contract k1 per (cn2, lam1, i1)
        C = {}
        for cn2, _m2, _S2, _lam2, _h2 in chs2:
            Bcn = B[cn2]
            C[cn2] = {
                lam1: [
                    sum(ek1[lam1][k1] * Bcn[i1][k1] for k1 in range(np1))
                    for i1 in range(nc1)
                ]
                for lam1 in lams1
            }
        # Stage 4: contract i1 per (cn1, cn2)
        for cn2, _m2, _S2, _lam2, _h2 in chs2:
            C2 = C[cn2]
            for cn1, _m1, _S1, lam1, _h1 in chs1:
                w1 = wy1[cn1]
                C2l = C2[lam1]
                out[(cn1, cn2)].append(sum(w1[i1] * C2l[i1] for i1 in range(nc1)))
    return out


def project_5pt_grid(
    tbls: Sequence[Dict[Tuple[int, int], mp.mpc]],
    m: int, S: int, lam: int,
    gl_data: Dict[int, Tuple[List[mp.mpf], List[mp.mpf]]],
    phis_map: Dict[int, List[mp.mpf]],
    qsp: Dict[int, Tuple[int, int]],
) -> List[mp.mpc]:
    nc, np_ = qsp[m]
    is_ = [(0, mp.mpf(1))] if m == 1 else [(i, gl_data[m][1][i] / 2) for i in range(nc)]
    ks_ = [(0, mp.mpf(1))] if m == 1 else [(k, mp.exp(-1j * lam * phis_map[m][k]) / np_) for k in range(np_)]
    ys_ = [mp.mpf(1) if m == 1 else y_norm(S, lam, gl_data[m][0][i]) for i, _ in is_]

    res: List[mp.mpc] = []
    for tbl in tbls:
        tot = mp.mpc(0)
        for idx, (i, wi) in enumerate(is_):
            for k, ek in ks_:
                tot += wi * ys_[idx] * ek * tbl[(i, k)]
        res.append(tot)
    return res


def proj_wigner_from_nodes(
    zs_c: Sequence[mp.mpf],
    ws_c: Sequence[mp.mpf],
    nodes_F: Sequence[mp.mpf],
    h1: int,
    h2: int,
    J: int,
    dps: int,
    sqrt_stripped: Optional[bool] = None,
) -> mp.mpf:
    """Exact 110-digit projection of polynomial residue F(z) onto Wigner d^J_{h1, h2}(z).

    When `(h1 - h2)` is odd, `nodes_F` stores `F(z) / sqrt(1 - z^2)` (pure polynomial),
    so only `((1-x)^((mu-1)/2) (1+x)^((nu-1)/2))` is divided out.
    """
    mu = abs(h1 - h2)
    nu = abs(h1 + h2)
    s = max(abs(h1), abs(h2))
    if J < s:
        return mp.mpf(0)
    if sqrt_stripped is None:
        sqrt_stripped = (mu % 2 != 0)
    k = J - s
    xi = mp.mpf(1) if (h2 >= h1 or (h2 - h1) % 2 == 0) else mp.mpf(-1)
    nq_z = 24
    xs, ws = c5.get_gj_mp(nq_z, mu, nu, dps)
    jac = c5.jacobi_table_mp(k, mu, nu, xs, dps)
    nrm = sum(ws[i] * (jac[k][i] ** 2) for i in range(nq_z))
    m_pow = (mu - 1) // 2 if sqrt_stripped else (mu // 2)
    n_pow = (nu - 1) // 2 if sqrt_stripped else (nu // 2)
    vals = [
        c6.barycentric_eval_mp(zs_c, nodes_F, ws_c, x)
        / (((1 - x) ** m_pow) * ((1 + x) ** n_pow))
        for x in xs
    ]
    raw = sum(ws[i] * jac[k][i] * vals[i] for i in range(nq_z))
    return xi * mp.sqrt(mp.mpf(2 * J + 1) / (2 * nrm)) * raw


def analyze_gram_block_mp(
    M: mp.matrix,
    has_hh: bool = True,
    eig_tol: mp.mpf = mp.mpf("1e-50"),
) -> Dict[str, Any]:
    """Compute 110-digit spectrum, rank, null-vector |v0|, exact Schur g11_eff, and reduced PSD submatrix."""
    dim = M.rows
    E, Q = mp.eigsy(M)
    eigs_sorted = sorted(mp.re(x) for x in E)
    rank = sum(1 for x in eigs_sorted if x > eig_tol)
    null_modes = [
        {"eig": mp.nstr(E[k], 6), "v0_abs": float(abs(Q[0, k])) if has_hh else 0.0}
        for k in range(dim)
        if abs(E[k]) < eig_tol
    ]

    if not has_hh:
        return {
            "dim": dim,
            "rank": rank,
            "has_hh": False,
            "eigs_mp": eigs_sorted,
            "null_modes": null_modes,
            "max_v0_null": 0.0,
            "g11_eff_mp": mp.mpf(0),
            "null_locked": False,
            "sub_pos_eigs": [float(x) for x in eigs_sorted if x > eig_tol],
            "M_reduced_np": np.zeros((0, 0), dtype=float),
        }

    if dim == 1:
        g11_eff = M[0, 0]
        null_locked = bool(abs(g11_eff) < eig_tol)
        if null_locked:
            g11_eff = mp.mpf(0)
        return {
            "dim": 1,
            "rank": rank,
            "has_hh": True,
            "eigs_mp": eigs_sorted,
            "null_modes": null_modes,
            "max_v0_null": 1.0 if null_locked else 0.0,
            "g11_eff_mp": g11_eff,
            "null_locked": null_locked,
            "sub_pos_eigs": [],
            "M_reduced_np": np.array([[float(M[0, 0])]], dtype=float),
        }

    null_hit = any(abs(E[k]) < eig_tol and abs(Q[0, k]) > mp.mpf("1e-10") for k in range(dim))
    max_v0_null = max((abs(Q[0, k]) for k in range(dim) if abs(E[k]) < eig_tol), default=mp.mpf(0))

    sub = mp.matrix([[M[a, b] for b in range(1, dim)] for a in range(1, dim)])
    bvec = mp.matrix([[M[a, 0]] for a in range(1, dim)])
    Es, Qs = mp.eigsy(sub)
    pos_idx = [k for k in range(dim - 1) if Es[k] > eig_tol]
    valid = True
    proj_sum = mp.mpf(0)
    b_proj_pos: List[mp.mpf] = []
    for k in range(dim - 1):
        dot_k = sum(Qs[a, k] * bvec[a, 0] for a in range(dim - 1))
        if abs(Es[k]) < eig_tol:
            if abs(dot_k) > mp.mpf("1e-35"):
                valid = False
        elif Es[k] > eig_tol:
            proj_sum += (dot_k ** 2) / Es[k]
            b_proj_pos.append(dot_k)

    if null_hit or not valid:
        g11_eff = mp.mpf(0)
        null_locked = True
    else:
        g11_eff = M[0, 0] - proj_sum
        if g11_eff < 0 and abs(g11_eff) < eig_tol:
            g11_eff = mp.mpf(0)
        null_locked = bool(g11_eff == 0)

    r_sub = len(pos_idx)
    M_red = np.zeros((1 + r_sub, 1 + r_sub), dtype=float)
    M_red[0, 0] = float(M[0, 0])
    for idx_k, k in enumerate(pos_idx):
        M_red[0, 1 + idx_k] = M_red[1 + idx_k, 0] = float(b_proj_pos[idx_k])
        M_red[1 + idx_k, 1 + idx_k] = float(Es[k])

    return {
        "dim": dim,
        "rank": rank,
        "has_hh": True,
        "eigs_mp": eigs_sorted,
        "null_modes": null_modes,
        "max_v0_null": float(max_v0_null),
        "g11_eff_mp": g11_eff,
        "null_locked": null_locked,
        "sub_pos_eigs": [float(Es[k]) for k in pos_idx],
        "M_reduced_np": M_red,
    }


def solve_highs_lp(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
    box_bound: float = 100.0,
) -> Tuple[Optional[List[float]], str]:
    m = len(basis_vecs)
    c_obj = np.array([-float(x) for x in direction], dtype=float)
    A_rows, b_vals = [], []
    for b in blocks:
        if not b.get("has_hh", True):
            continue
        n, J = b["n"], b["J"]
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(v) > 1e-20 for v in d_vals):
            continue
        A_rows.append([-v for v in d_vals])
        b_vals.append(float(b["g11_eff_mp"]))
    res = linprog(
        c=c_obj,
        A_ub=np.array(A_rows, dtype=float),
        b_ub=np.array(b_vals, dtype=float),
        bounds=[(-box_bound, box_bound)] * m,
        method="highs",
    )
    if res.status == 0 and res.x is not None:
        return [float(x) for x in res.x], "Optimal"
    return None, f"HiGHS_{res.status}_{res.message}"


def solve_clarabel_sdp(
    blocks: Sequence[Dict[str, Any]],
    basis_vecs: Sequence[Tuple[str, Dict[Tuple[int, int], float]]],
    direction: Sequence[float],
    box_bound: float = 100.0,
) -> Tuple[Optional[List[float]], str]:
    """Solve preconditioned Clarabel SDP over reduced strictly-PSD sub-blocks + null-lock inequalities."""
    m = len(basis_vecs)
    q = np.array([-float(x) for x in direction], dtype=float)
    P = sp_sparse.csc_matrix((m, m))
    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)

    for b in blocks:
        if not b.get("has_hh", True):
            continue
        n, J = b["n"], b["J"]
        d_vals = [vec[1].get((n, J), 0.0) for vec in basis_vecs]
        if not any(abs(v) > 1e-20 for v in d_vals):
            continue
        if b["null_locked"] or b["M_reduced_np"].shape[0] == 1:
            g_eff = float(b["g11_eff_mp"])
            row_sc = 1.0 / max(1e-12, max(abs(g_eff), max(abs(v) for v in d_vals)))
            for k in range(m):
                if d_vals[k] != 0.0:
                    rows.append(r_idx)
                    cols.append(k)
                    vals.append(-d_vals[k] * row_sc)
            b_list.append(g_eff * row_sc)
            cones.append(clarabel.NonnegativeConeT(1))
            r_idx += 1
        else:
            Mr = b["M_reduced_np"]
            d_red = Mr.shape[0]
            sc = [1.0 / math.sqrt(max(1e-30, abs(Mr[i, i]))) for i in range(d_red)]
            M_sc = np.array([[Mr[i, j] * sc[i] * sc[j] for j in range(d_red)] for i in range(d_red)], dtype=float)
            s00 = sc[0] * sc[0]
            for k in range(m):
                if d_vals[k] != 0.0:
                    rows.append(r_idx)
                    cols.append(k)
                    vals.append(-d_vals[k] * s00)
            for c_i in range(d_red):
                for r_i in range(c_i + 1):
                    v = M_sc[r_i, c_i] if r_i == c_i else S2 * M_sc[r_i, c_i]
                    b_list.append(v)
            cones.append(clarabel.PSDTriangleConeT(d_red))
            r_idx += (d_red * (d_red + 1)) // 2

    for k in range(m):
        rows.append(r_idx); cols.append(k); vals.append(-1.0); b_list.append(box_bound); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1
        rows.append(r_idx); cols.append(k); vals.append(+1.0); b_list.append(box_bound); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1

    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, m))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    settings.reduced_tol_gap_abs = 1e-9
    settings.reduced_tol_gap_rel = 1e-9
    settings.reduced_tol_feas = 1e-9
    sol = clarabel.DefaultSolver(P, q, A, np.array(b_list, dtype=float), cones, settings).solve()
    if sol.x is None:
        return None, str(sol.status)
    return [float(x) for x in sol.x], str(sol.status)


def compute_d4s_basis_vectors(n_max: int = 16, dps: int = 60) -> Dict[str, Dict[Tuple[int, int], float]]:
    """Compute D4_s partial-wave basis vectors for S24, H1_m2, H2_m2, H3_m2 across n=1..n_max."""
    d_s24: Dict[Tuple[int, int], float] = {}
    d_h1: Dict[Tuple[int, int], float] = {}
    d_h2: Dict[Tuple[int, int], float] = {}
    d_h3: Dict[Tuple[int, int], float] = {}
    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        for n in range(1, n_max + 1):
            deg = max(0, 2 * n - 2)
            p_s24 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_Skm_fast(nn, t, 2, 2), n, deg, "D4_s", dps=dps))
            p_h1 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, "1.0", m=2), n, deg, "D4_s", dps=dps))
            p_h2 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, "2.0", m=2), n, deg, "D4_s", dps=dps))
            p_h3 = dict(c5.project_channel_mp(lambda t, nn=n: (mp.mpf(nn) ** 4) * c5.res_H_gam_fast(nn, t, "3.0", m=2), n, deg, "D4_s", dps=dps))
            for J in range(0, deg + 1, 2):
                v0 = float(p_s24.get(J, 0.0)); d_s24[(n, J)] = 0.0 if abs(v0) < 1e-25 else v0
                v1 = float(p_h1.get(J, 0.0)); d_h1[(n, J)] = 0.0 if abs(v1) < 1e-25 else v1
                v2 = float(p_h2.get(J, 0.0)); d_h2[(n, J)] = 0.0 if abs(v2) < 1e-25 else v2
                v3 = float(p_h3.get(J, 0.0)); d_h3[(n, J)] = 0.0 if abs(v3) < 1e-25 else v3
    return {"S24": d_s24, "H1_m2": d_h1, "H2_m2": d_h2, "H3_m2": d_h3}


def _save_json_atomic(path: str, data: Dict[str, Any]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(json.dumps(data, indent=2, allow_nan=False))
    os.replace(tmp, path)


def load_or_build_w11_cache(
    cache_path: Optional[str] = None,
    include_n5_m4_odd: bool = True,
    include_n6_m5: bool = False,
    dps: int = WORK_DPS,
) -> Dict[str, Any]:
    """Load Wave 10 n<=5 cache (read-only) and compute/cache ONLY new n=3..5 odd-lam and n=6 grids."""
    if cache_path is None:
        cache_path = os.path.join(_THIS_DIR, "cache_vs_6pt_w11_n6_115dps.json")

    data: Dict[str, Any] = {
        "dps": dps,
        "quad_spec": {str(k): list(v) for k, v in QUAD_SPEC.items()},
        "odd_lam_levels": {},
        "n6_level": None,
        "n6_m5_extension": None,
        "gate0_checks": {},
        "build_elapsed_sec": 0.0,
    }
    qsp_cur = {str(k): list(v) for k, v in QUAD_SPEC.items()}
    if os.path.exists(cache_path):
        with open(cache_path, "r") as f:
            loaded = json.load(f)
        if loaded.get("dps", 0) >= dps and loaded.get("quad_spec") == qsp_cur:
            data = loaded

    need_odd_lvls = [
        n for n in (3, 4, 5)
        if str(n) not in data.get("odd_lam_levels", {})
        or (n == 5 and include_n5_m4_odd and data["odd_lam_levels"]["5"].get("m_max", 0) < 4)
    ]
    need_n6 = data.get("n6_level") is None
    need_n6_m5 = include_n6_m5 and (data.get("n6_m5_extension") is None)
    need_gate0 = "bcfw_vs_bg_max_rel_err" not in data.get("gate0_checks", {})

    if not (need_odd_lvls or need_n6 or need_n6_m5 or need_gate0):
        return data

    t0 = time.time()
    n_workers = min(16, max(1, (os.cpu_count() or 4) - 2))
    ctx = multiprocessing.get_context("fork")

    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        gl_data = {m: c5.get_gj_mp(nc, 0, 0, dps=dps) for m, (nc, _) in QUAD_SPEC.items() if m >= 2}
        phis_map = {m: [2 * mp.pi * k / np_ for k in range(np_)] for m, (_, np_) in QUAD_SPEC.items() if m >= 2}

        # Gate 0: Verify BCFW YM vs Berends-Giele on sample n=6 points at 115 digits
        if need_gate0:
            bcfw_err = 0.0
            for m1_t, m2_t in [(2, 3), (4, 4)]:
                pre_t = _get_pre(m1_t, 6, m2_t)
                v_ref = c6.eval_6pt_vs_triple_point(
                    6, m1_t, m2_t, mp.mpf("0.37"), mp.mpf("0.41"), mp.mpf("0.73"), mp.mpf("-0.29"), mp.mpf("1.17"), pre_t
                )
                v_fast = eval_6pt_vs_triple_fast(
                    6, m1_t, m2_t, mp.mpf("0.37"), mp.mpf("0.41"), mp.mpf("0.73"), mp.mpf("-0.29"), mp.mpf("1.17"), pre_t
                )
                bcfw_err = max(bcfw_err, float(abs(v_ref - v_fast) / max(mp.mpf(1), abs(v_ref))))
            assert bcfw_err < 1e-105, f"BCFW vs BG mismatch: {bcfw_err}"
            data["gate0_checks"]["bcfw_vs_bg_max_rel_err"] = bcfw_err

        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
            # 1. Compute odd-lambda channels at n = 3, 4, 5
            for n in need_odd_lvls:
                t_lvl = time.time()
                m_max = 2 if n == 3 else (3 if n == 4 else (4 if include_n5_m4_odd else 3))
                k_z = 2 * n - 1
                zs_c = c6._cheb_nodes_mp(k_z)
                ws_c = c6._barycentric_weights(zs_c)
                z_oos = mp.mpf("0.37")
                z_all = list(zs_c) + [z_oos]

                even_n = [c for c in EVEN_CHANNELS if c[1] <= m_max]
                odd_n = [c for c in ODD_CHANNELS if c[1] <= m_max]
                all_n = even_n + odd_n
                ms_n = list(range(1, m_max + 1))
                # For odd-lambda pairs, we need (1..m_max, 2..m_max)
                pairs_n = [(m1, m2) for m1 in ms_n for m2 in range(max(2, m1), m_max + 1)]
                ms_5pt = [m for m in ms_n if m >= 2]

                print(f"[Cache odd-lam n={n}] Computing m<={m_max} (k_z={k_z}, {len(odd_n)} odd channels)...", flush=True)
                gr6 = eval_6pt_pair_grid_mp(ex, n, pairs_n, z_all, dps=dps)
                swap_pairs_n = [(m2, m1) for m1, m2 in pairs_n if m2 > m1]
                gr6_swap_oos = eval_6pt_pair_grid_mp(ex, n, swap_pairs_n, [z_oos], dps=dps) if swap_pairs_n else {}
                gr5 = eval_5pt_grid_mp(ex, n, ms_5pt, z_all, dps=dps)

                ch_by_m = {m: [c for c in all_n if c[1] == m] for m in ms_n}
                batch_proj = {
                    (m1, m2): project_6pt_batch(gr6[(m1, m2)], m1, ch_by_m[m1], m2, ch_by_m[m2], gl_data, phis_map, QUAD_SPEC)
                    for (m1, m2) in pairs_n
                }
                batch_sw = {
                    (m1, m2): project_6pt_batch(gr6_swap_oos[(m1, m2)], m1, ch_by_m[m1], m2, ch_by_m[m2], gl_data, phis_map, QUAD_SPEC)
                    for (m1, m2) in swap_pairs_n
                }

                r5_cheb: Dict[str, List[str]] = {}
                r5_oos: Dict[str, float] = {}
                for cn, m, S, lam, hc in odd_n:
                    vals = project_5pt_grid(gr5[m], m, S, lam, gl_data, phis_map, QUAD_SPEC)
                    im_err = max(float(abs(mp.im(v))) for v in vals)
                    assert im_err < 1e-100, f"5pt odd imag leak {cn} n={n}: {im_err}"
                    nodes_re = [mp.re(v) / mp.sqrt(1 - z * z) for v, z in zip(vals[:-1], zs_c)]
                    oos_ex = mp.re(vals[-1])
                    oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos) * mp.sqrt(1 - z_oos * z_oos)
                    err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                    assert err < 1e-95, f"5pt odd OOS err={err} on {cn} n={n}"
                    r5_cheb[cn] = [mp.nstr(v, dps - 2) for v in nodes_re]
                    r5_oos[cn] = err

                r6_cheb: Dict[str, List[str]] = {}
                r6_oos: Dict[str, float] = {}
                r6_swap_diff: Dict[str, float] = {}

                # Project all pairs involving at least one odd-lam channel (even-even comes from Wave 10 cache!)
                for i, (cn1, m1, S1, l1, h1) in enumerate(all_n):
                    for j in range(i, len(all_n)):
                        cn2, m2, S2, l2, h2 = all_n[j]
                        if (l1 % 2 == 0) and (l2 % 2 == 0):
                            continue
                        key = f"{cn1}|{cn2}" if CH_INDEX_M4[cn1] <= CH_INDEX_M4[cn2] else f"{cn2}|{cn1}"
                        if key in r6_cheb:
                            continue
                        if CH_INDEX_M4[cn1] > CH_INDEX_M4[cn2]:
                            cn1, m1, S1, l1, h1, cn2, m2, S2, l2, h2 = cn2, m2, S2, l2, h2, cn1, m1, S1, l1, h1
                        sgn_w = -1 if ((h1 - h2) % 2 != 0) else 1
                        if (m1, m2) in batch_proj:
                            vals = batch_proj[(m1, m2)][(cn1, cn2)]
                        else:
                            vals = [sgn_w * mp.conj(v) for v in batch_proj[(m2, m1)][(cn2, cn1)]]
                        im_err = max(float(abs(mp.im(v))) for v in vals)
                        assert im_err < 1e-98, f"6pt odd imag leak {key} n={n}: {im_err}"
                        odd_st = ((h1 - h2) % 2 != 0)
                        nodes_re = [
                            mp.re(v) / (mp.sqrt(1 - z * z) if odd_st else 1)
                            for v, z in zip(vals[:-1], zs_c)
                        ]
                        oos_ex = mp.re(vals[-1])
                        oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos) * (mp.sqrt(1 - z_oos * z_oos) if odd_st else 1)
                        err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                        assert err < 1e-95, f"6pt odd OOS err={err} on {key} n={n}"
                        r6_cheb[key] = [mp.nstr(v, dps - 2) for v in nodes_re]
                        r6_oos[key] = err

                        # Exact swap check at z_oos: F_{(cn1|cn2)} == (-1)^{h1-h2} F_{(cn2|cn1)}
                        if m2 == m1:
                            v_sw = sgn_w * batch_proj[(m2, m1)][(cn2, cn1)][-1]
                        elif (m2, m1) in batch_sw:
                            v_sw = sgn_w * batch_sw[(m2, m1)][(cn2, cn1)][0]
                        elif (m1, m2) in batch_sw:
                            v_sw = batch_sw[(m1, m2)][(cn1, cn2)][0]
                        else:
                            v_sw = vals[-1]
                        sw_d = float(abs(oos_ex - mp.re(v_sw)) / max(mp.mpf(1), abs(oos_ex)))
                        assert sw_d < 1e-98, f"6pt odd swap diff {key} n={n}: {sw_d}"
                        r6_swap_diff[key] = sw_d

                data["odd_lam_levels"][str(n)] = {
                    "n": n,
                    "m_max": m_max,
                    "k_z": k_z,
                    "zs_c": [mp.nstr(z, dps - 2) for z in zs_c],
                    "odd_channels": [c[0] for c in odd_n],
                    "r5": r5_cheb,
                    "r6": r6_cheb,
                    "max_5pt_oos_err": max(r5_oos.values()),
                    "max_6pt_oos_err": max(r6_oos.values()),
                    "max_6pt_swap_rel_diff": max(r6_swap_diff.values()),
                    "elapsed_sec": round(time.time() - t_lvl, 2),
                }
                _save_json_atomic(cache_path, data)
                print(
                    f"[Cache odd-lam n={n}] Done in {time.time() - t_lvl:.2f}s | "
                    f"OOS5={max(r5_oos.values()):.2e}, OOS6={max(r6_oos.values()):.2e}, swap={max(r6_swap_diff.values()):.2e}",
                    flush=True,
                )

            # 2. Compute full n = 6, m <= 4 (even + odd lam)
            if need_n6:
                t_n6 = time.time()
                n = 6
                m_max = 4
                k_z = 2 * n - 1  # 11
                zs_c = c6._cheb_nodes_mp(k_z)
                ws_c = c6._barycentric_weights(zs_c)
                z_oos = mp.mpf("0.37")
                z_all = list(zs_c) + [z_oos]
                ms_n = [1, 2, 3, 4]
                pairs_n = [(m1, m2) for m1 in ms_n for m2 in range(m1, 5)]

                print(f"[Cache n=6] Computing m<=4 full grids (k_z={k_z}, {len(ALL_M4_CHANNELS)} channels)...", flush=True)
                gr6 = eval_6pt_pair_grid_mp(ex, 6, pairs_n, z_all, dps=dps)
                gr5 = eval_5pt_grid_mp(ex, 6, ms_n, z_all, dps=dps)
                swap_pairs_6 = [(m1, m2) for m1 in ms_n for m2 in range(1, m1)]
                gr6_swap_oos = eval_6pt_pair_grid_mp(ex, 6, swap_pairs_6, [z_oos], dps=dps)

                ch_by_m6 = {m: [c for c in ALL_M4_CHANNELS if c[1] == m] for m in ms_n}
                batch_proj6 = {
                    (m1, m2): project_6pt_batch(gr6[(m1, m2)], m1, ch_by_m6[m1], m2, ch_by_m6[m2], gl_data, phis_map, QUAD_SPEC)
                    for (m1, m2) in pairs_n
                }
                batch_sw6 = {
                    (m1, m2): project_6pt_batch(gr6_swap_oos[(m1, m2)], m1, ch_by_m6[m1], m2, ch_by_m6[m2], gl_data, phis_map, QUAD_SPEC)
                    for (m1, m2) in swap_pairs_6
                }

                r5_cheb = {}
                r5_oos = {}
                for cn, m, S, lam, hc in ALL_M4_CHANNELS:
                    vals = project_5pt_grid(gr5[m], m, S, lam, gl_data, phis_map, QUAD_SPEC)
                    im_err = max(float(abs(mp.im(v))) for v in vals)
                    assert im_err < 1e-100, f"n=6 5pt imag leak {cn}: {im_err}"
                    odd_st = (hc % 2 != 0)
                    nodes_re = [mp.re(v) / (mp.sqrt(1 - z * z) if odd_st else 1) for v, z in zip(vals[:-1], zs_c)]
                    oos_ex = mp.re(vals[-1])
                    oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos) * (mp.sqrt(1 - z_oos * z_oos) if odd_st else 1)
                    err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                    assert err < 1e-95, f"n=6 5pt OOS err={err} on {cn}"
                    r5_cheb[cn] = [mp.nstr(v, dps - 2) for v in nodes_re]
                    r5_oos[cn] = err

                r6_cheb = {}
                r6_oos = {}
                r6_swap_diff = {}
                for i, (cn1, m1, S1, l1, h1) in enumerate(ALL_M4_CHANNELS):
                    for j in range(i, len(ALL_M4_CHANNELS)):
                        cn2, m2, S2, l2, h2 = ALL_M4_CHANNELS[j]
                        key = f"{cn1}|{cn2}"
                        sgn_w = -1 if ((h1 - h2) % 2 != 0) else 1
                        if (m1, m2) in batch_proj6:
                            vals = batch_proj6[(m1, m2)][(cn1, cn2)]
                        else:
                            vals = [sgn_w * mp.conj(v) for v in batch_proj6[(m2, m1)][(cn2, cn1)]]
                        im_err = max(float(abs(mp.im(v))) for v in vals)
                        assert im_err < 1e-98, f"n=6 6pt imag leak {key}: {im_err}"
                        odd_st = ((h1 - h2) % 2 != 0)
                        nodes_re = [mp.re(v) / (mp.sqrt(1 - z * z) if odd_st else 1) for v, z in zip(vals[:-1], zs_c)]
                        oos_ex = mp.re(vals[-1])
                        oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos) * (mp.sqrt(1 - z_oos * z_oos) if odd_st else 1)
                        err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                        assert err < 1e-95, f"n=6 6pt OOS err={err} on {key}"
                        r6_cheb[key] = [mp.nstr(v, dps - 2) for v in nodes_re]
                        r6_oos[key] = err

                        if m2 == m1:
                            v_sw = sgn_w * batch_proj6[(m2, m1)][(cn2, cn1)][-1]
                        elif (m2, m1) in batch_sw6:
                            v_sw = sgn_w * batch_sw6[(m2, m1)][(cn2, cn1)][0]
                        else:
                            v_sw = batch_sw6[(m1, m2)][(cn1, cn2)][0]
                        sw_d = float(abs(oos_ex - mp.re(v_sw)) / max(mp.mpf(1), abs(oos_ex)))
                        assert sw_d < 1e-98, f"n=6 swap asymmetry {key}: {sw_d}"
                        r6_swap_diff[key] = sw_d

                data["n6_level"] = {
                    "n": 6,
                    "m_max": 4,
                    "k_z": k_z,
                    "zs_c": [mp.nstr(z, dps - 2) for z in zs_c],
                    "channels": [c[0] for c in ALL_M4_CHANNELS],
                    "r5": r5_cheb,
                    "r6": r6_cheb,
                    "max_5pt_oos_err": max(r5_oos.values()),
                    "max_6pt_oos_err": max(r6_oos.values()),
                    "max_6pt_swap_rel_diff": max(r6_swap_diff.values()),
                    "elapsed_sec": round(time.time() - t_n6, 2),
                }
                _save_json_atomic(cache_path, data)
                print(
                    f"[Cache n=6] Done in {time.time() - t_n6:.2f}s | "
                    f"OOS5={max(r5_oos.values()):.2e}, OOS6={max(r6_oos.values()):.2e}, swap={max(r6_swap_diff.values()):.2e}",
                    flush=True,
                )

            # 3. Gate 0 quadrature convergence on n=6 (m=3 (6,10) vs (8,14), m=4 (8,12) vs (8,14))
            if "quad_convergence_rel_err" not in data["gate0_checks"]:
                z_q = mp.mpf("0.37")
                q_conv: Dict[str, float] = {}
                for tag, q_n, mq, q_fine, s_list in [
                    ("n6_m33_6pt", 6, 3, {3: (8, 14)}, [(0, 0), (2, 0), (2, -1), (2, -2), (4, 0), (4, -3), (4, -4)]),
                    ("n6_m44_6pt", 6, 4, {4: (8, 14)}, [(0, 0), (2, 0), (2, -1), (4, 0), (6, 0), (6, -3), (6, -4)]),
                ]:
                    gr_f = eval_6pt_pair_grid_mp(ex, q_n, [(mq, mq)], [z_q], quad_override=q_fine, dps=dps)
                    gl_f = {mq: c5.get_gj_mp(q_fine[mq][0], 0, 0, dps=dps)}
                    ph_f = {mq: [2 * mp.pi * k / q_fine[mq][1] for k in range(q_fine[mq][1])]}
                    lvl6 = data["n6_level"]
                    zs6 = [mp.mpf(s) for s in lvl6["zs_c"]]
                    ws6 = c6._barycentric_weights(zs6)
                    max_q = 0.0
                    for S1, l1 in s_list:
                        c1n = f"h_sigma{mq}_{S1}_{'m' + str(abs(l1)) if l1 < 0 else ('p' + str(l1) if l1 > 0 else 0)}"
                        for S2, l2 in s_list:
                            c2n = f"h_sigma{mq}_{S2}_{'m' + str(abs(l2)) if l2 < 0 else ('p' + str(l2) if l2 > 0 else 0)}"
                            if CH_INDEX_M4[c1n] > CH_INDEX_M4[c2n]:
                                continue
                            key = f"{c1n}|{c2n}"
                            if key not in lvl6["r6"]:
                                continue
                            fv = mp.re(project_6pt_grid(gr_f[(mq, mq)], mq, S1, l1, mq, S2, l2, gl_f, ph_f, q_fine)[0])
                            bv = c6.barycentric_eval_mp(zs6, [mp.mpf(s) for s in lvl6["r6"][key]], ws6, z_q)
                            if (l1 - l2) % 2 != 0:
                                bv *= mp.sqrt(1 - z_q * z_q)
                            max_q = max(max_q, float(abs(fv - bv) / max(mp.mpf(1), abs(fv))))
                    assert max_q < 1e-100, f"Gate 0 quad failed {tag}: {max_q}"
                    q_conv[tag] = max_q

                # 5pt quadrature convergence n=6 m=4 ((8,12) vs (10,16))
                q5_f = {4: (10, 16)}
                gr5_f = eval_5pt_grid_mp(ex, 6, [4], [z_q], quad_override=q5_f, dps=dps)
                gl5_f = {4: c5.get_gj_mp(10, 0, 0, dps=dps)}
                ph5_f = {4: [2 * mp.pi * k / 16 for k in range(16)]}
                lvl6 = data["n6_level"]
                zs6 = [mp.mpf(s) for s in lvl6["zs_c"]]
                ws6 = c6._barycentric_weights(zs6)
                max_q5 = 0.0
                for S in (0, 2, 4, 6):
                    for l in (0, -1, -2, -3):
                        if abs(l) > S:
                            continue
                        cn = f"h_sigma4_{S}_{'m' + str(abs(l)) if l < 0 else 0}"
                        if cn not in lvl6["r5"]:
                            continue
                        fv = mp.re(project_5pt_grid(gr5_f[4], 4, S, l, gl5_f, ph5_f, q5_f)[0])
                        bv = c6.barycentric_eval_mp(zs6, [mp.mpf(s) for s in lvl6["r5"][cn]], ws6, z_q)
                        if l % 2 != 0:
                            bv *= mp.sqrt(1 - z_q * z_q)
                        max_q5 = max(max_q5, float(abs(fv - bv) / max(mp.mpf(1), abs(fv))))
                assert max_q5 < 1e-100, f"Gate 0 5pt quad failed: {max_q5}"
                q_conv["n6_m4_5pt"] = max_q5
                data["gate0_checks"]["quad_convergence_rel_err"] = q_conv
                _save_json_atomic(cache_path, data)

            # 4. Compute n = 6, m = 5 extension (M5_CHANNELS: S <= 4, |lam| <= 4) for (6,0) & (6,2) null locks
            if need_n6_m5:
                t_m5 = time.time()
                n = 6
                k_z = 11
                zs_c = c6._cheb_nodes_mp(k_z)
                ws_c = c6._barycentric_weights(zs_c)
                z_oos = mp.mpf("0.37")
                z_all = list(zs_c) + [z_oos]
                pairs_m5 = [(1, 5), (2, 5), (3, 5), (4, 5), (5, 5)]
                swap_m5 = [(5, 1), (5, 2), (5, 3), (5, 4)]
                print(f"[Cache n=6 m=5] Computing pairs {pairs_m5} (14 M5 channels)...", flush=True)
                gr6_m5 = eval_6pt_pair_grid_mp(ex, 6, pairs_m5, z_all, dps=dps)
                gr5_m5 = eval_5pt_grid_mp(ex, 6, [5], z_all, dps=dps)
                gr6_m5_sw = eval_6pt_pair_grid_mp(ex, 6, swap_m5, [z_oos], dps=dps)

                ch_by_m5 = {m: [c for c in ALL_M5_CHANNELS if c[1] == m] for m in (1, 2, 3, 4, 5)}
                bp_m5 = {
                    p: project_6pt_batch(gr6_m5[p], p[0], ch_by_m5[p[0]], 5, ch_by_m5[5], gl_data, phis_map, QUAD_SPEC)
                    for p in pairs_m5
                }
                bsw_m5 = {
                    p: project_6pt_batch(gr6_m5_sw[p], 5, ch_by_m5[5], p[1], ch_by_m5[p[1]], gl_data, phis_map, QUAD_SPEC)
                    for p in swap_m5
                }

                r5_m5: Dict[str, List[str]] = {}
                r5_m5_oos: Dict[str, float] = {}
                for cn, m, S, lam, hc in M5_CHANNELS:
                    vals = project_5pt_grid(gr5_m5[5], 5, S, lam, gl_data, phis_map, QUAD_SPEC)
                    im_err = max(float(abs(mp.im(v))) for v in vals)
                    assert im_err < 1e-98, f"n=6 m=5 5pt imag leak {cn}: {im_err}"
                    odd_st = (hc % 2 != 0)
                    nodes_re = [mp.re(v) / (mp.sqrt(1 - z * z) if odd_st else 1) for v, z in zip(vals[:-1], zs_c)]
                    oos_ex = mp.re(vals[-1])
                    oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos) * (mp.sqrt(1 - z_oos * z_oos) if odd_st else 1)
                    err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                    assert err < 1e-95, f"n=6 m=5 5pt OOS err={err} on {cn}"
                    r5_m5[cn] = [mp.nstr(v, dps - 2) for v in nodes_re]
                    r5_m5_oos[cn] = err

                r6_m5: Dict[str, List[str]] = {}
                r6_m5_oos: Dict[str, float] = {}
                r6_m5_sw: Dict[str, float] = {}
                for i, (cn1, m1, S1, l1, h1) in enumerate(ALL_M5_CHANNELS):
                    for j in range(i, len(ALL_M5_CHANNELS)):
                        cn2, m2, S2, l2, h2 = ALL_M5_CHANNELS[j]
                        if m1 < 5 and m2 < 5:
                            continue
                        key = f"{cn1}|{cn2}"
                        sgn_w = -1 if ((h1 - h2) % 2 != 0) else 1
                        if (m1, m2) in bp_m5:
                            vals = bp_m5[(m1, m2)][(cn1, cn2)]
                        else:
                            vals = [sgn_w * mp.conj(v) for v in bp_m5[(m2, m1)][(cn2, cn1)]]
                        im_err = max(float(abs(mp.im(v))) for v in vals)
                        assert im_err < 1e-95, f"n=6 m=5 6pt imag leak {key}: {im_err}"
                        odd_st = ((h1 - h2) % 2 != 0)
                        nodes_re = [mp.re(v) / (mp.sqrt(1 - z * z) if odd_st else 1) for v, z in zip(vals[:-1], zs_c)]
                        oos_ex = mp.re(vals[-1])
                        oos_it = c6.barycentric_eval_mp(zs_c, nodes_re, ws_c, z_oos) * (mp.sqrt(1 - z_oos * z_oos) if odd_st else 1)
                        err = float(abs(oos_ex - oos_it) / max(mp.mpf(1), abs(oos_ex)))
                        assert err < 1e-93, f"n=6 m=5 6pt OOS err={err} on {key}"
                        r6_m5[key] = [mp.nstr(v, dps - 2) for v in nodes_re]
                        r6_m5_oos[key] = err

                        if m2 == m1:
                            v_sw = sgn_w * bp_m5[(5, 5)][(cn2, cn1)][-1]
                        else:
                            # cn1 has m1 < 5 (since ALL_M4_CHANNELS precede M5_CHANNELS), cn2 has m2 == 5
                            v_sw = sgn_w * bsw_m5[(5, m1)][(cn2, cn1)][0]
                        sw_d = float(abs(oos_ex - mp.re(v_sw)) / max(mp.mpf(1), abs(oos_ex)))
                        assert sw_d < 1e-95, f"n=6 m=5 swap diff {key}: {sw_d}"
                        r6_m5_sw[key] = sw_d

                # Gate 0 quad check on (5,5) at z=0.37: (8,14) vs (10,16)
                q55_f = {5: (10, 16)}
                gr55_f = eval_6pt_pair_grid_mp(ex, 6, [(5, 5)], [z_oos], quad_override=q55_f, dps=dps)
                gl55_f = {5: c5.get_gj_mp(10, 0, 0, dps=dps)}
                ph55_f = {5: [2 * mp.pi * k / 16 for k in range(16)]}
                max_q55 = 0.0
                s_chk = [(0, 0), (2, 0), (2, -1), (4, 0), (4, -3), (4, -4)]
                for S1, l1 in s_chk:
                    c1n = f"h_sigma5_{S1}_{'m' + str(abs(l1)) if l1 < 0 else ('p' + str(l1) if l1 > 0 else 0)}"
                    for S2, l2 in s_chk:
                        c2n = f"h_sigma5_{S2}_{'m' + str(abs(l2)) if l2 < 0 else ('p' + str(l2) if l2 > 0 else 0)}"
                        if CH_INDEX_M5[c1n] > CH_INDEX_M5[c2n]:
                            continue
                        key = f"{c1n}|{c2n}"
                        if key not in r6_m5:
                            continue
                        fv = mp.re(project_6pt_grid(gr55_f[(5, 5)], 5, S1, l1, 5, S2, l2, gl55_f, ph55_f, q55_f)[0])
                        bv = c6.barycentric_eval_mp(zs_c, [mp.mpf(s) for s in r6_m5[key]], ws_c, z_oos)
                        if (l1 - l2) % 2 != 0:
                            bv *= mp.sqrt(1 - z_oos * z_oos)
                        max_q55 = max(max_q55, float(abs(fv - bv) / max(mp.mpf(1), abs(fv))))
                assert max_q55 < 1e-98, f"Gate 0 n6_m55_6pt failed: {max_q55}"
                data["gate0_checks"].setdefault("quad_convergence_rel_err", {})["n6_m55_6pt"] = max_q55

                data["n6_m5_extension"] = {
                    "n": 6,
                    "m": 5,
                    "k_z": k_z,
                    "zs_c": [mp.nstr(z, dps - 2) for z in zs_c],
                    "channels": [c[0] for c in M5_CHANNELS],
                    "r5": r5_m5,
                    "r6": r6_m5,
                    "max_5pt_oos_err": max(r5_m5_oos.values()),
                    "max_6pt_oos_err": max(r6_m5_oos.values()),
                    "max_6pt_swap_rel_diff": max(r6_m5_sw.values()),
                    "elapsed_sec": round(time.time() - t_m5, 2),
                }
                _save_json_atomic(cache_path, data)
                print(
                    f"[Cache n=6 m=5] Done in {time.time() - t_m5:.2f}s | "
                    f"OOS5={max(r5_m5_oos.values()):.2e}, OOS6={max(r6_m5_oos.values()):.2e}, "
                    f"swap={max(r6_m5_sw.values()):.2e}, q55={max_q55:.2e}",
                    flush=True,
                )

        data["build_elapsed_sec"] = round(data.get("build_elapsed_sec", 0.0) + (time.time() - t0), 2)
        _save_json_atomic(cache_path, data)
    return data
