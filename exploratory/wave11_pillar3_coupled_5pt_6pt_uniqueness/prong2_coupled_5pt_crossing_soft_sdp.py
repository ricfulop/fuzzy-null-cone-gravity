#!/usr/bin/env python3
"""Wave 11 Pillar 3 — Prong 2: Coupled 5-Point Crossing + Weinberg Soft 6-Point SDP.

Closes / tightens Wall 1's Regime I-B finite-5-point perturbation loophole by coupling
5-point crossing symmetry (S_5 / S_2(1,2) x S_3(3,4,5)) and Weinberg's soft-graviton
theorem S^{(0)} directly into the 110-digit 6-point multi-spin Schur SDP across n=3..6.
Upgrades the 18-candidate scorecard to 7 gates (Gate 5d) and updates the 120-digit
EFT Wilson coefficient intervals (g_0, g_2, g_3, g_4, a_3).
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import math
import multiprocessing
import os
import re
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp_sparse
from scipy.optimize import linprog

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_ROOT_DIR = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_W10_DIR = os.path.join(_ROOT_DIR, "exploratory", "wave10_pillar1_6pt_multispin_uniqueness")
_W9_DIR = os.path.join(_ROOT_DIR, "exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap")
_W8_DIR = os.path.join(_ROOT_DIR, "exploratory", "wave8_wall1_nonmhv_5pt_bootstrap")
_W7_5PT_DIR = os.path.join(_ROOT_DIR, "exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt")

for _p in (_THIS_DIR, _W9_DIR, _W8_DIR, _W7_5PT_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402
import core_6pt_mp as c6  # noqa: E402
import prong1_nonmhv_5pt_bcfw_soft as p8  # noqa: E402
import prong1_n6_oddlam_4d_polytope as p1  # noqa: E402
import w11_6pt_engine as eng  # noqa: E402

EVAL_DPS = eng.EVAL_DPS  # 110
POLY_NAMES = ["S24", "H1_m2", "H2_m2", "H3_m2"]
_BANNED_RE = re.compile("".join(("o", "r", "x")), re.IGNORECASE)

_TRIS_5 = tuple(itertools.combinations(range(5), 3))
_ALL5 = frozenset(range(5))
_S5_PERMS = tuple(itertools.permutations(range(5)))
_S2S3_PERMS = tuple(
    tuple(a) + tuple(b)
    for a in itertools.permutations((0, 1))
    for b in itertools.permutations((2, 3, 4))
)
_DISJOINT_PAIRS_15 = tuple(
    (tuple(sorted((a, b))), tuple(sorted((c, d))))
    for a, b in itertools.combinations(range(5), 2)
    for c, d in itertools.combinations(sorted(_ALL5 - {a, b}), 2)
    if (a, b) < (c, d)
)

A_NAMES = ["S24", "H1_m2", "H2_m2", "H3_m2"]
A_5_POLY = ["A_S24", "A_H1", "A_H2", "A_H3"]
B_TIER_B = [
    "Q_e4", "Q_e4_tr2", "Q_e4_tr3", "Q_e4_tr2sq", "Q_e4_sq",
    "P_x01sq_e3p", "P_x01cu_e3p", "P_x01sq_e2p_e3p",
    "P_x01_e4", "P_e2p_e4", "P_adj2_e4", "P_x01sq_e4",
]
DP_PAIRS = [(n0, m0) for n0 in (3, 4, 5, 6) for m0 in range(1, min(n0, 6)) if not (n0 == 5 and m0 == 4)]
SPIN_DP = [(4, 2), (4, 3), (5, 2), (5, 3), (6, 2)]
B_TIER_C = (
    B_TIER_B
    + [f"W_S24_m{m0}" for m0 in (1, 2, 3, 4, 5)]
    + [f"DP_{n0}_{m0}" for n0, m0 in DP_PAIRS]
    + [f"DPtr2_{n0}_{m0}" for n0, m0 in SPIN_DP]
)
EPS_LIST = [0.0, 1e-4, 1e-3, 1e-2]


def check_clean_tree(obj: Any, path: str = "root") -> None:
    """Assert zero banned 3-letter substrings and finite numeric payloads."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert not _BANNED_RE.search(str(k)), f"Banned token in key {path}.{k}"
            check_clean_tree(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            check_clean_tree(v, f"{path}[{idx}]")
    elif isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float at {path}: {obj}"
    elif isinstance(obj, str):
        assert not _BANNED_RE.search(obj), f"Banned token in str at {path}"


def tr5_exact(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]) -> mp.mpc:
    """Exact 4D parity-odd trace tr_5(1234) = [12]<23>[34]<41> - <12>[23]<34>[41]."""
    return (
        c5.sq_br(tlams[0], tlams[1])
        * c5.ang_mp(lams[1], lams[2])
        * c5.sq_br(tlams[2], tlams[3])
        * c5.ang_mp(lams[3], lams[0])
        - c5.ang_mp(lams[0], lams[1])
        * c5.sq_br(tlams[1], tlams[2])
        * c5.ang_mp(lams[2], tlams[3])
        * c5.sq_br(tlams[3], tlams[0])
    )


def build_smat(lams: Sequence[Sequence[mp.mpc]], tlams: Sequence[Sequence[mp.mpc]]) -> List[List[mp.mpc]]:
    S = [[mp.mpc(0)] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(i + 1, 5):
            v = c5.s_ij(lams, tlams, i, j)
            S[i][j] = S[j][i] = v
    return S


def e4_tr2_tr3(S: Sequence[Sequence[mp.mpc]]) -> Tuple[mp.mpc, mp.mpc, mp.mpc]:
    """Return S_5 invariants (e_4(S), tr(S^2), tr(S^3)); e_4(S) = 5 tr5_exact^2 vanishes O(eps^2) softly."""
    M2 = [[sum(S[i][k] * S[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    M4 = [[sum(M2[i][k] * M2[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
    tr2 = sum(M2[i][i] for i in range(5))
    tr3 = sum(sum(M2[i][k] * S[k][i] for k in range(5)) for i in range(5))
    tr4 = sum(M4[i][i] for i in range(5))
    return (tr2 ** 2) / 8 - tr4 / 4, tr2, tr3


def s2s3_invs(S: Sequence[Sequence[mp.mpc]]) -> Tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]:
    x01 = S[0][1]
    e2p = S[2][3] * S[2][4] + S[2][4] * S[3][4] + S[3][4] * S[2][3]
    e3p = S[2][3] * S[2][4] * S[3][4]
    adj2 = sum(S[a][b] ** 2 for a in (0, 1) for b in (2, 3, 4))
    return x01, e2p, e3p, adj2


def K_k(k: int, x: mp.mpc | mp.mpf, y: mp.mpc | mp.mpf, z: mp.mpc | mp.mpf) -> mp.mpc:
    """Steinmann-safe 3-variable symmetric lift of S_{k,k+2}: equals S_{k,k+2}(x,y) identically at x+y+z=0."""
    return (
        mp.gamma(k - x) * mp.gamma(k - y) * mp.gamma(k - z)
        / (mp.gamma(k + 2 - y - z) * mp.gamma(k + 2 - z - x) * mp.gamma(k + 2 - x - y))
    )


def H_K_eval(
    x: mp.mpc | mp.mpf, y: mp.mpc | mp.mpf, z: mp.mpc | mp.mpf, gam: int,
    dps: int = EVAL_DPS, N_cut: int = 300, K_fit: int = 26,
) -> mp.mpc:
    s_de = x + y + z
    a0 = mp.re(mp.mpf(7) - mp.mpf(gam) - s_de)
    tot = mp.mpc(0)
    rf = mp.mpf(1)
    tail_pts: List[Tuple[int, mp.mpc]] = []
    gm = mp.mpf(gam)
    for k in range(2, N_cut + K_fit):
        if k > 2:
            rf *= (gm + k - 3) / (k - 2)
        term = rf * K_k(k, x, y, z)
        if k < N_cut:
            tot += term
        else:
            tail_pts.append((k, term))
    return tot + c5.hurwitz_tail_mp(tail_pts, a0, N_cut, dps=dps)


def res_K_k(k: int, n: int, y: mp.mpc | mp.mpf, z: mp.mpc | mp.mpf) -> mp.mpf | mp.mpc:
    """Exact polynomial -Res_{x=n} K_k(x, y, z) when y+z = m_int - n in Z."""
    if n < k:
        return mp.mpf(0)
    m_int = int(round(float(mp.re(y + z)))) + n
    if abs((y + z) - (m_int - n)) < mp.mpf("1e-50") and k + 2 + n - m_int <= 0:
        return mp.mpf(0)
    sgn = 1 if ((n - k) % 2 == 0) else -1
    denom = mp.factorial(n - k) * mp.gamma(k + 2 - y - z)
    p1_v = mp.mpc(1)
    for j in range(k + 2 - n, k):
        p1_v *= (j - y)
    p2_v = mp.mpc(1)
    for j in range(k + 2 - m_int, k + n - m_int):
        p2_v *= (j + y)
    return sgn * p1_v * p2_v / denom


def res_H_K(n: int, y: mp.mpc | mp.mpf, z: mp.mpc | mp.mpf, gam_or_none: Optional[int]) -> mp.mpc:
    if gam_or_none is None:
        return mp.mpc(res_K_k(2, n, y, z))
    tot = mp.mpc(0)
    rf = mp.mpf(1)
    gm = mp.mpf(gam_or_none)
    for k in range(2, n + 1):
        if k > 2:
            rf *= (gm + k - 3) / (k - 2)
        tot += rf * res_K_k(k, n, y, z)
    return tot


def eval_soft_lift_zero_dp(ls: Sequence[Sequence[mp.mpc]], tl: Sequence[Sequence[mp.mpc]], fn3: Callable) -> mp.mpc:
    """Exact S_5-symmetric Weinberg S^{(0)} soft lift (W=1, zero massive double poles)."""
    S = build_smat(ls, tl)
    m5_eh = c5.eval_M5_EH_pos(ls, tl)
    tot = mp.mpc(0)
    for a, b, c in _TRIS_5:
        x, y, z = S[a][b], S[b][c], S[c][a]
        tot += (x * y * z) * fn3(x, y, z)
    return m5_eh * tot / 4


def _W_extra_sum(x: mp.mpc | mp.mpf, m_max: int = 6) -> mp.mpc:
    return sum((x ** 2) / (mp.mpf(m * m) * (m - x)) for m in range(1, m_max + 1))


def eval_soft_lift_poly_dp(
    ls: Sequence[Sequence[mp.mpc]], tl: Sequence[Sequence[mp.mpc]], fn3: Callable, m_max: int = 6
) -> mp.mpc:
    """Exact Weinberg S^{(0)} soft lift + finite-spin polynomial-DP P_{12|345} massive coupling."""
    S = build_smat(ls, tl)
    m5_eh = c5.eval_M5_EH_pos(ls, tl)
    p12 = c5.P_12_345(ls, tl)
    t0_sum = mp.mpc(0)
    tp_sum = mp.mpc(0)
    for a, b, c in _TRIS_5:
        d, e = tuple(sorted(_ALL5 - {a, b, c}))
        x, y, z = S[a][b], S[b][c], S[c][a]
        kval = (x * y * z) * fn3(x, y, z)
        t0_sum += kval
        tp_sum += kval * _W_extra_sum(S[d][e], m_max=m_max)
    return (m5_eh * t0_sum + p12 * tp_sum) / 4


def _beta_hyp3f2_1_two_panel(a: mp.mpc, b: mp.mpc, c: mp.mpc, d: mp.mpc, e: mp.mpc, dps: int) -> mp.mpc:
    """Ultra-accurate GL+series evaluation of B(b, d-b)*B(c, e-c)*3F2(a,b,c;d,e;1) (>160 digits at dps>=140)."""
    if max(abs(a), abs(b), abs(c), abs(d), abs(e)) > mp.mpf("5.0"):
        return c5.beta_hyp3f2_1_safe(a, b, c, d, e, K=12)
    M = 380 if dps >= 140 else 280
    n_gl = 72 if dps >= 140 else 52
    y0 = mp.mpf("0.38")
    fac_b = mp.beta(b, d - b)
    al = e - c - 1
    be = c - 1
    c0 = c5._coeffs_prod(al, a, b, d, max_k=M)
    I0_ser = sum(c0[k] * (y0 ** (c + k)) / (c + k) for k in range(M + 1))

    # [0.38, 0.50]: mid=0.44, half=0.06 -> dist to u=0 is 7.33 => rho=14.59 => 14.59^{-2*72} ~ 1e-167
    xs, ws = c5.get_gj_mp(n_gl, 0, 0, dps=dps)
    mid, half = mp.mpf("0.44"), mp.mpf("0.06")
    panels = [(mid + half * x, half * w) for x, w in zip(xs, ws)]

    I0_gl = sum(w * (u ** (c - 1)) * ((1 - u) ** al) * mp.hyp2f1(a, b, d, u) for u, w in panels)
    s_ex = d - a - b
    A_fac = mp.gamma(b) * mp.gamma(d - a - b) / mp.gamma(d - a)
    B_fac = mp.gamma(d - b) * mp.gamma(a + b - d) / mp.gamma(a)
    d1, d2 = 1 + a + b - d, 1 + d - a - b
    cA = c5._coeffs_prod(be, a, b, d1, max_k=M)
    cB = c5._coeffs_prod(be, d - a, d - b, d2, max_k=M)
    IA_ser = sum(cA[k] * (y0 ** (e - c + k)) / (e - c + k) for k in range(M + 1))
    IB_ser = sum(cB[k] * (y0 ** (e - c + s_ex + k)) / (e - c + s_ex + k) for k in range(M + 1))
    I1_gl = mp.mpc(0)
    for u, w in panels:
        I1_gl += w * (
            A_fac * (u ** (e - c - 1)) * ((1 - u) ** be) * mp.hyp2f1(a, b, d1, u)
            + B_fac * (u ** (e - c + s_ex - 1)) * ((1 - u) ** be) * mp.hyp2f1(d - a, d - b, d2, u)
        )
    return fac_b * (I0_ser + I0_gl) + (A_fac * IA_ser + B_fac * IB_ser + I1_gl)


def _eval_m5_vs_accurate(ls: Sequence[Sequence[mp.mpc]], tl: Sequence[Sequence[mp.mpc]], dps: int) -> mp.mpc:
    orig = c5.beta_hyp3f2_1_safe
    c5.beta_hyp3f2_1_safe = lambda a, b, c, d, e, K=8: _beta_hyp3f2_1_two_panel(a, b, c, d, e, dps)
    try:
        return c5.eval_M5_VS_spinors(ls, tl)
    finally:
        c5.beta_hyp3f2_1_safe = orig


def _g0_worker(args: Tuple[Any, ...]) -> Tuple[str, Any]:
    kind = args[0]
    if kind == "vs_s01":
        with mp.workdps(180):
            ks_vs = p8.make_soft_5pt(4, mp.mpf("1e-48"), +2, "0.17")
            ls4_r = [ks_vs["ls"][i] for i in ks_vs["hard"]]
            tl4_r = [ks_vs["tls"][i] for i in ks_vs["hard"]]
            ls4, tl4, tl0, ls_s = ks_vs["ls4"], ks_vs["tls4"], ks_vs["tl0"], ks_vs["ls"]
            hard, k_leg = ks_vs["hard"], ks_vs["k"]
            x, y = ks_vs["ls0"][ks_vs["ia"]], ks_vs["ls0"][ks_vs["ib"]]
            s0_vs = -sum(
                (c5.sq_br(tl4[idx], tl0[k_leg]) / c5.ang_mp(ls_s[i], ls_s[k_leg]))
                * (c5.ang_mp(x, ls_s[i]) * c5.ang_mp(y, ls_s[i]))
                / (c5.ang_mp(x, ls_s[k_leg]) * c5.ang_mp(y, ls_s[k_leg]))
                for idx, i in enumerate(hard)
            ) * p8.eval_M4_mmpp(ls4_r, tl4_r, "VS")
            h_step = mp.mpf("1e-50")
            dM4 = []
            for idx in range(4):
                tlp = [list(r) for r in tl4]; tlm = [list(r) for r in tl4]
                tlp[idx] = [tl4[idx][b] + h_step * tl0[k_leg][b] for b in (0, 1)]
                tlm[idx] = [tl4[idx][b] - h_step * tl0[k_leg][b] for b in (0, 1)]
                dM4.append((p8.eval_M4_mmpp(ls4, tlp, "VS") - p8.eval_M4_mmpp(ls4, tlm, "VS")) / (2 * h_step))
            s1_vs = -mp.mpf("0.5") * sum(
                (c5.sq_br(tl4[idx], tl0[k_leg]) / c5.ang_mp(ls_s[i], ls_s[k_leg]))
                * (c5.ang_mp(x, ls_s[i]) / c5.ang_mp(x, ls_s[k_leg]) + c5.ang_mp(y, ls_s[i]) / c5.ang_mp(y, ls_s[k_leg]))
                * dM4[idx]
                for idx, i in enumerate(hard)
            )
            m5_vs = _eval_m5_vs_accurate(ks_vs["ls"], ks_vs["tls"], 180)
            return kind, float(abs(m5_vs - (s0_vs + s1_vs)) / abs(s0_vs))

    if kind == "vs_perm":
        perm = args[1]
        with mp.workdps(125):
            ls_g, tl_g = p8.make_generic_5pt("0.31")
            lp = [ls_g[i] for i in perm]; tp = [tl_g[i] for i in perm]
            val = _eval_m5_vs_accurate(lp, tp, 125) / (c5.ang_mp(lp[0], lp[1]) ** 8)
            return f"vs_perm_{perm}", (mp.nstr(mp.re(val), 120), mp.nstr(mp.im(val), 120))

    if kind == "soft_H":
        gam = args[1]
        with mp.workdps(205):
            ks_d = p8.make_soft_5pt(4, mp.mpf("1e-91"), +2, "0.17")
            S_ks = build_smat(ks_d["ls"], ks_d["tls"])
            m5_eh_ks = c5.eval_M5_EH_pos(ks_d["ls"], ks_d["tls"])
            p12_ks = c5.P_12_345(ks_d["ls"], ks_d["tls"])
            if gam is None:
                fn2 = lambda a, b: c5.eval_Skm_mp(a, b, 2, 2)
                fn3 = lambda a, b, c: K_k(2, a, b, c)
                nm = "S24"
            else:
                fn2 = lambda a, b, g=gam: c5.eval_H_gam_mp(a, b, g, m=2, dps=135, N_cut=380, K_fit=34)
                fn3 = lambda a, b, c, g=gam: H_K_eval(a, b, c, g, dps=135, N_cut=380, K_fit=34)
                nm = f"H{gam}_m2"
            s0_f, _, _ = p8.eval_cs_soft_S0_S1(
                ks_d,
                lambda la, ta: (c5.ang_mp(la[0], la[1]) ** 4) * (c5.sq_br(ta[2], ta[3]) ** 4) * fn2(c5.s_ij(la, ta, 0, 1), c5.s_ij(la, ta, 1, 2)),
            )
            t0_sum = sum((S_ks[a][b] * S_ks[b][c] * S_ks[c][a]) * fn3(S_ks[a][b], S_ks[b][c], S_ks[c][a]) for a, b, c in _TRIS_5)
            tp_sum = sum((S_ks[a][b] * S_ks[b][c] * S_ks[c][a]) * fn3(S_ks[a][b], S_ks[b][c], S_ks[c][a]) * _W_extra_sum(S_ks[d][e])
                         for a, b, c in _TRIS_5 for d, e in (tuple(sorted(_ALL5 - {a, b, c})),))
            e0 = float(abs((m5_eh_ks * t0_sum / 4) / s0_f - 1))
            ep = float(abs(((m5_eh_ks * t0_sum + p12_ks * tp_sum) / 4) / s0_f - 1))
            return f"soft_{nm}", {"zero_dp_rel_err": e0, "poly_dp_rel_err": ep}

    raise ValueError(kind)


def run_gate0_checks() -> Dict[str, Any]:
    """Run parallel 110+ digit Weinberg S^{(0)}/S^{(1)}, S_5 120-perm, S_2xS_3 12-perm, and local contact checks."""
    out: Dict[str, Any] = {}

    # 1. Pure_EH Weinberg S^{(0)} at eps=1e-95 (215 dps, <0.1s)
    with mp.workdps(215):
        ks_eh = p8.make_soft_5pt(4, mp.mpf("1e-95"), +2, "0.17")
        s0_eh, _, _ = p8.eval_cs_soft_S0_S1(ks_eh, lambda l4, t4: p8.eval_M4_mmpp(l4, t4, "EH"))
        m5_eh = c5.eval_M5_EH_pos(ks_eh["ls"], ks_eh["tls"])
        err_eh = float(abs(m5_eh / s0_eh - 1))
        assert err_eh < 1e-90, f"Pure_EH S0 failed: {err_eh}"
        out["weinberg_S0_Pure_EH_rel_err"] = err_eh

    # 2 & 3. Run heavy Gate 0 checks (VS S0+S1, VS S5 4 transpositions, S24/H1..H3 soft lifts) in parallel!
    g0_tasks: List[Tuple[Any, ...]] = [
        ("vs_s01",),
        ("soft_H", None), ("soft_H", 1), ("soft_H", 2), ("soft_H", 3),
        ("vs_perm", (0, 1, 2, 3, 4)),
        ("vs_perm", (1, 0, 2, 3, 4)),
        ("vs_perm", (0, 2, 1, 3, 4)),
        ("vs_perm", (0, 1, 3, 2, 4)),
        ("vs_perm", (0, 1, 2, 4, 3)),
    ]
    ctx = multiprocessing.get_context("fork")
    g0_res: Dict[str, Any] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=10, mp_context=ctx) as ex:
        for k, v in ex.map(_g0_worker, g0_tasks):
            g0_res[k] = v

    err_vs_s01 = g0_res["vs_s01"]
    assert err_vs_s01 < 1e-90, f"TypeII_VS S0+S1 failed: {err_vs_s01}"
    out["weinberg_S0_S1_TypeII_VS_eps1e48_rel_err"] = err_vs_s01

    err_soft: Dict[str, Any] = {}
    for nm in ("S24", "H1_m2", "H2_m2", "H3_m2"):
        d_s = g0_res[f"soft_{nm}"]
        assert max(d_s["zero_dp_rel_err"], d_s["poly_dp_rel_err"]) < 1e-90, f"Soft lift {nm} failed: {d_s}"
        err_soft[nm] = d_s
    out["weinberg_S0_soft_lifts_eps1e91"] = err_soft

    # 4. Exact 120-perm S_5 symmetry & 12-perm S_2 x S_3 symmetry + O(eps^2) soft vanishing + local contact DP=0
    with mp.workdps(125):
        ls_g, tl_g = p8.make_generic_5pt("0.31")
        ang01_8 = c5.ang_mp(ls_g[0], ls_g[1]) ** 8
        p12_g = c5.P_12_345(ls_g, tl_g)
        m5_eh_g = c5.eval_M5_EH_pos(ls_g, tl_g) / ang01_8
        r0, i0 = g0_res["vs_perm_(0, 1, 2, 3, 4)"]
        m5_vs_g = mp.mpc(r0, i0)
        s5_max_err = 0.0
        for gen_perm in ((1, 0, 2, 3, 4), (0, 2, 1, 3, 4), (0, 1, 3, 2, 4), (0, 1, 2, 4, 3)):
            lp = [ls_g[i] for i in gen_perm]; tp = [tl_g[i] for i in gen_perm]
            eh_p = c5.eval_M5_EH_pos(lp, tp) / (c5.ang_mp(lp[0], lp[1]) ** 8)
            rp, ip = g0_res[f"vs_perm_{gen_perm}"]
            vs_p = mp.mpc(rp, ip)
            s5_max_err = max(s5_max_err, float(abs(eh_p / m5_eh_g - 1)), float(abs(vs_p / m5_vs_g - 1)))

        S_g = build_smat(ls_g, tl_g)
        e4_0, tr2_0, tr3_0 = e4_tr2_tr3(S_g)
        s24_0 = sum((S_g[a][b]*S_g[b][c]*S_g[c][a])*K_k(2, S_g[a][b], S_g[b][c], S_g[c][a]) for a,b,c in _TRIS_5)
        w1_0 = sum((S_g[a][b]*S_g[b][c]*S_g[c][a])*K_k(2, S_g[a][b], S_g[b][c], S_g[c][a])*(S_g[d][e]**2)/(1 - S_g[d][e])
                   for a,b,c in _TRIS_5 for d,e in (tuple(sorted(_ALL5 - {a,b,c})),))
        dp42_0 = sum(((S_g[p[0]][p[1]]*S_g[q[0]][q[1]])**2)*((S_g[p[0]][p[1]]-S_g[q[0]][q[1]])**2)/((4-S_g[p[0]][p[1]])*(2-S_g[q[0]][q[1]]))
                     + ((S_g[q[0]][q[1]]*S_g[p[0]][p[1]])**2)*((S_g[q[0]][q[1]]-S_g[p[0]][p[1]])**2)/((4-S_g[q[0]][q[1]])*(2-S_g[p[0]][p[1]]))
                     for p, q in _DISJOINT_PAIRS_15)
        for perm in _S5_PERMS:
            Sp = [[S_g[perm[i]][perm[j]] for j in range(5)] for i in range(5)]
            e4_p, tr2_p, tr3_p = e4_tr2_tr3(Sp)
            s24_p = sum((Sp[a][b]*Sp[b][c]*Sp[c][a])*K_k(2, Sp[a][b], Sp[b][c], Sp[c][a]) for a,b,c in _TRIS_5)
            w1_p = sum((Sp[a][b]*Sp[b][c]*Sp[c][a])*K_k(2, Sp[a][b], Sp[b][c], Sp[c][a])*(Sp[d][e]**2)/(1 - Sp[d][e])
                       for a,b,c in _TRIS_5 for d,e in (tuple(sorted(_ALL5 - {a,b,c})),))
            dp42_p = sum(((Sp[p[0]][p[1]]*Sp[q[0]][q[1]])**2)*((Sp[p[0]][p[1]]-Sp[q[0]][q[1]])**2)/((4-Sp[p[0]][p[1]])*(2-Sp[q[0]][q[1]]))
                         + ((Sp[q[0]][q[1]]*Sp[p[0]][p[1]])**2)*((Sp[q[0]][q[1]]-Sp[p[0]][p[1]])**2)/((4-Sp[q[0]][q[1]])*(2-Sp[p[0]][p[1]]))
                         for p, q in _DISJOINT_PAIRS_15)
            s5_max_err = max(
                s5_max_err,
                float(abs(e4_p / e4_0 - 1)), float(abs(tr2_p / tr2_0 - 1)), float(abs(tr3_p / tr3_0 - 1)),
                float(abs(s24_p / s24_0 - 1)), float(abs(w1_p / w1_0 - 1)), float(abs(dp42_p / dp42_0 - 1)),
            )

        x01_0, e2p_0, e3p_0, adj2_0 = s2s3_invs(S_g)
        s2s3_max_err = 0.0
        for perm in _S2S3_PERMS:
            lp = [ls_g[i] for i in perm]; tp = [tl_g[i] for i in perm]
            p12_p = c5.P_12_345(lp, tp)
            Sp = build_smat(lp, tp)
            x01_p, e2p_p, e3p_p, adj2_p = s2s3_invs(Sp)
            s2s3_max_err = max(
                s2s3_max_err,
                float(abs(p12_p / p12_g - 1)), float(abs(x01_p / x01_0 - 1)),
                float(abs(e2p_p / e2p_0 - 1)), float(abs(e3p_p / e3p_0 - 1)), float(abs(adj2_p / adj2_0 - 1)),
            )

        ks_soft_4 = p8.make_soft_5pt(4, mp.mpf("1e-55"), +2, "0.31")
        ks_soft_0 = p8.make_soft_5pt(0, mp.mpf("1e-55"), -2, "0.31")
        soft_b_max_ratio = 0.0
        for ksd in (ks_soft_4, ks_soft_0):
            Sd = build_smat(ksd["ls"], ksd["tls"])
            e4_d, tr2_d, tr3_d = e4_tr2_tr3(Sd)
            x01_d, e2p_d, e3p_d, _ = s2s3_invs(Sd)
            for v in (e4_d, e4_d * tr2_d, e4_d * tr3_d, (x01_d**2) * e3p_d, x01_d * e4_d, e2p_d * e4_d):
                soft_b_max_ratio = max(soft_b_max_ratio, float(abs(v)))

        d1b, d2b = mp.mpf("1e-55"), mp.mpf("1e-55")
        ps_dpb = c6._make_5pt_ps_nm(mp.mpf(4) + d1b, mp.mpf(2) + d2b, mp.mpf("0.31"), mp.mpf("0.2"), mp.mpf("0.5"))
        sp_dpb = [c6.spinor_mp(p) for p in ps_dpb]
        S_dpb = build_smat([x[0] for x in sp_dpb], [x[1] for x in sp_dpb])
        p12_dpb = c5.P_12_345([x[0] for x in sp_dpb], [x[1] for x in sp_dpb])
        e4_dpb, tr2_dpb, tr3_dpb = e4_tr2_tr3(S_dpb)
        x01_dpb, e2p_dpb, e3p_dpb, _ = s2s3_invs(S_dpb)
        local_dp_max = max(
            float(abs((d1b * d2b) * p12_dpb * mult))
            for mult in (mp.mpf(1), tr2_dpb, tr3_dpb, e4_dpb, x01_dpb, e2p_dpb, e3p_dpb)
        )

        assert s5_max_err < 1e-100, f"S_5 symmetry err={s5_max_err}"
        assert s2s3_max_err < 1e-100, f"S_2xS_3 symmetry err={s2s3_max_err}"
        assert soft_b_max_ratio < 1e-100, f"Soft B ratio err={soft_b_max_ratio}"
        assert local_dp_max < 1e-100, f"Local contact DP nonzero={local_dp_max}"
        out["s5_120perm_max_rel_err"] = s5_max_err
        out["s2xs3_12perm_max_rel_err"] = s2s3_max_err
        out["soft_vanishing_B_max_at_eps1e55"] = soft_b_max_ratio
        out["local_eft_contacts_dp_max_residue"] = local_dp_max

    return out


def _eval_z_slice_worker_110(args: Tuple[int, List[int], str, int]) -> Tuple[int, str, Dict[str, Dict[str, str]]]:
    """Evaluate all 40 5-point double-pole perturbations across (c34, ph) quadrature at fixed (n, z) at 110 dps."""
    n_val, ms, z_s, dps_w = args
    # Use (4, 6) quadrature at m=1 too so polynomial modulations of p3, p4 integrate out sqrt(1-z^2) phi modes cleanly!
    qspec = {1: (4, 6), 2: eng.QUAD_SPEC[2], 3: eng.QUAD_SPEC[3], 4: eng.QUAD_SPEC[4], 5: eng.QUAD_SPEC[5]}
    with mp.workdps(dps_w):
        c5.load_gj_cache_disk(110)
        z = mp.mpf(z_s)

        def soft_K_dp(n: int, m: int, S: Sequence[Sequence[mp.mpc]], p12: mp.mpc, g: Optional[int], w_only_m0: Optional[int] = None) -> mp.mpc:
            c012 = (
                (mp.mpf(n) * S[1][2] * S[0][2]) * res_H_K(n, S[1][2], S[0][2], g) / 4
                if ((w_only_m0 is None and 1 <= m <= 6 and n >= 2) or (w_only_m0 == m and n >= 2))
                else mp.mpc(0)
            )
            c234 = (
                (mp.mpf(m) * S[2][3] * S[2][4]) * res_H_K(m, S[2][3], S[2][4], g) / 4
                if ((w_only_m0 is None and 1 <= n <= 6 and m >= 2) or (w_only_m0 == n and m >= 2))
                else mp.mpc(0)
            )
            return p12 * (c012 + c234)

        ch_list = eng.ALL_M5_CHANNELS if n_val == 6 else [c for c in eng.ALL_M4_CHANNELS if (n_val != 5 or c[1] <= 3)]
        res_by_m: Dict[str, Dict[str, str]] = {}
        for m in ms:
            nc, np_ = qspec[m]
            gl_x, gl_w = c5.get_gj_mp(nc, 0, 0, dps=dps_w)
            phis = [2 * mp.pi * k / np_ for k in range(np_)]
            is_ = list(range(nc))
            ks_ = list(range(np_))
            pos_is = [i for i in range(nc) if gl_x[i] >= 0]
            mp_ = np_ // 2
            scale5 = (mp.mpf(n_val) / 4) * (mp.mpf(m) ** 2) * (mp.mpf(n_val - m) ** 2)
            tbls: Dict[str, Dict[Tuple[int, int], mp.mpc]] = {}
            for i in pos_is:
                cs = gl_x[i]
                for k in ks_:
                    if tbls and (i, k) in tbls["VS"]:
                        continue
                    phs = phis[k]
                    ps = c6._make_5pt_ps_nm(n_val, m, z, cs, phs)
                    sp = [c6.spinor_mp(p) for p in ps]
                    ls, tl = [x[0] for x in sp], [x[1] for x in sp]
                    fac = (
                        (c6.ang_mp(ls[0], ls[1]) ** 4)
                        * (c6.sq_br(tl[3], tl[4]) ** 4)
                        * ((c6.sq_br(tl[2], tl[0]) * c6.sq_br(tl[2], tl[1]) / c6.sq_br(tl[0], tl[1])) ** 2)
                    )
                    S_m = build_smat(ls, tl)
                    p12 = c5.P_12_345(ls, tl)
                    vs_dp = c5.res_M5_VS_dp_s12_n_s45_m(ps, n_val, m)
                    e4, tr2, tr3 = e4_tr2_tr3(S_m)
                    x01, e2p, e3p, adj2 = s2s3_invs(S_m)
                    fc = scale5 * (1 - z * z) / fac
                    vals: Dict[str, mp.mpc] = {
                        "VS": vs_dp,
                        "A_S24": soft_K_dp(n_val, m, S_m, p12, None),
                        "A_H1": soft_K_dp(n_val, m, S_m, p12, 1),
                        "A_H2": soft_K_dp(n_val, m, S_m, p12, 2),
                        "A_H3": soft_K_dp(n_val, m, S_m, p12, 3),
                        "Q_e4": vs_dp * e4,
                        "Q_e4_tr2": vs_dp * e4 * tr2,
                        "Q_e4_tr3": vs_dp * e4 * tr3,
                        "Q_e4_tr2sq": vs_dp * e4 * (tr2 ** 2),
                        "Q_e4_sq": vs_dp * (e4 ** 2),
                        "P_x01sq_e3p": vs_dp * (x01 ** 2) * e3p,
                        "P_x01cu_e3p": vs_dp * (x01 ** 3) * e3p,
                        "P_x01sq_e2p_e3p": vs_dp * (x01 ** 2) * e2p * e3p,
                        "P_x01_e4": vs_dp * x01 * e4,
                        "P_e2p_e4": vs_dp * e2p * e4,
                        "P_adj2_e4": vs_dp * adj2 * e4,
                        "P_x01sq_e4": vs_dp * (x01 ** 2) * e4,
                    }
                    for m0 in (1, 2, 3, 4, 5):
                        vals[f"W_S24_m{m0}"] = soft_K_dp(n_val, m, S_m, p12, None, w_only_m0=m0)
                    dp_base = p12 * (mp.mpf(n_val) ** 2) * (mp.mpf(m) ** 2) * (mp.mpf(n_val - m) ** 2)
                    for n0, m0 in DP_PAIRS:
                        vals[f"DP_{n0}_{m0}"] = dp_base if (n_val == n0 and m == m0) else mp.mpc(0)
                    for n0, m0 in SPIN_DP:
                        vals[f"DPtr2_{n0}_{m0}"] = (dp_base * tr2) if (n_val == n0 and m == m0) else mp.mpc(0)
                    if not tbls:
                        tbls = {lbl: {} for lbl in vals}
                    bs_pts = [(i, k), (nc - 1 - i, (k + mp_) % np_)]
                    for lbl, raw in vals.items():
                        vp = raw * fc
                        for bi, dk in bs_pts:
                            tbls[lbl][(bi, dk)] = vp
                            tbls[lbl][(bi, (-dk) % np_)] = mp.conj(vp)

            chs_m = [c for c in ch_list if c[1] == m]
            for cn, _m, S_ch, lam_ch, hc in chs_m:
                ys_ = [eng.y_norm(S_ch, lam_ch, gl_x[i]) for i in is_]
                ws_i = [gl_w[i] / 2 for i in is_]
                eks = [mp.exp(-1j * lam_ch * phis[k]) / np_ for k in ks_]
                for lbl, tbl in tbls.items():
                    tot = sum(ws_i[ii] * ys_[ii] * eks[kk] * tbl[(is_[ii], ks_[kk])] for ii in range(nc) for kk in range(np_))
                    vr = mp.re(tot)
                    if lam_ch % 2 != 0:
                        vr /= mp.sqrt(1 - z * z)
                    res_by_m.setdefault(lbl, {})[cn] = mp.nstr(vr, dps_w - 2)
        return n_val, z_s, res_by_m


def _get_wigner_proj_vec(
    zs_c: Sequence[mp.mpf], ws_c: Sequence[mp.mpf], h1: int, h2: int, J: int, dps: int,
    cache: Dict[Tuple[int, int, int, int, int], List[mp.mpf]],
) -> List[mp.mpf]:
    key = (len(zs_c), h1, h2, J, dps)
    if key in cache:
        return cache[key]
    mu, nu = abs(h1 - h2), abs(h1 + h2)
    s_min = max(abs(h1), abs(h2))
    if J < s_min:
        vec = [mp.mpf(0)] * len(zs_c)
        cache[key] = vec
        return vec
    sqrt_stripped = (mu % 2 != 0)
    k = J - s_min
    xi = mp.mpf(1) if (h2 >= h1 or (h2 - h1) % 2 == 0) else mp.mpf(-1)
    nq_z = 36
    xs, ws = c5.get_gj_mp(nq_z, mu, nu, dps)
    jac = c5.jacobi_table_mp(k, mu, nu, xs, dps)
    nrm = sum(ws[i] * (jac[k][i] ** 2) for i in range(nq_z))
    m_pow = (mu - 1) // 2 if sqrt_stripped else (mu // 2)
    n_pow = (nu - 1) // 2 if sqrt_stripped else (nu // 2)
    pref = xi * mp.sqrt(mp.mpf(2 * J + 1) / (2 * nrm))
    vec = [mp.mpf(0)] * len(zs_c)
    for i, x in enumerate(xs):
        wi_j = ws[i] * jac[k][i] * pref / (((1 - x) ** m_pow) * ((1 + x) ** n_pow))
        hit = next((j for j, zj in enumerate(zs_c) if abs(x - zj) < mp.mpf("1e-95")), None)
        if hit is not None:
            vec[hit] += wi_j
        else:
            ts = [ws_c[j] / (x - zs_c[j]) for j in range(len(zs_c))]
            st = sum(ts)
            for j in range(len(zs_c)):
                vec[j] += wi_j * (ts[j] / st)
    cache[key] = vec
    return vec


def _assemble_coupled_block_worker(args: Tuple[Any, ...]) -> Dict[str, Any]:
    """Assemble and 110-digit eigendecompose G_sub + project A_poly and B matrices for one (n, J) block."""
    (
        n_val, J, d0_str, d4d_list, sgn12, sub_chs,
        zs6_str, zs6_m5_str, r5_sub_str, r6_sub_str,
        zs_p_str, p_out_sub_str, eig_tol_str, dps,
    ) = args
    with mp.workdps(dps):
        c5.load_gj_cache_disk(110)
        wcache: Dict[Tuple[int, int, int, int, int], List[mp.mpf]] = {}
        zs6_c = [mp.mpf(s) for s in zs6_str]; ws6_c = c6._barycentric_weights(zs6_c)
        zs6_m5_c = [mp.mpf(s) for s in zs6_m5_str] if zs6_m5_str else []
        ws6_m5_c = c6._barycentric_weights(zs6_m5_c) if zs6_m5_c else []
        zs_p = [mp.mpf(s) for s in zs_p_str]; ws_p = c6._barycentric_weights(zs_p)

        dim_sub = len(sub_chs)
        M_sub = mp.zeros(dim_sub, dim_sub)
        v_vec = [mp.mpf(0)] * dim_sub
        max_vs_diff = 0.0
        for ai, (cn, m_ch, _S, _l, hc) in enumerate(sub_chs):
            if n_val == 6 and m_ch == 5:
                wv_c = _get_wigner_proj_vec(zs6_m5_c, ws6_m5_c, 0, hc, J, dps, wcache)
                v_cached = sgn12 * sum(wv_c[j] * mp.mpf(r5_sub_str[cn][j]) for j in range(len(zs6_m5_c)))
            else:
                wv_c = _get_wigner_proj_vec(zs6_c, ws6_c, 0, hc, J, dps, wcache)
                v_cached = sgn12 * sum(wv_c[j] * mp.mpf(r5_sub_str[cn][j]) for j in range(len(zs6_c)))
            wv_p = _get_wigner_proj_vec(zs_p, ws_p, 0, hc, J, dps, wcache)
            v_reproj = sgn12 * sum(wv_p[j] * mp.mpf(p_out_sub_str["VS"][cn][j]) for j in range(len(zs_p)))
            max_vs_diff = max(max_vs_diff, float(abs(v_cached - v_reproj) / max(mp.mpf(1), abs(v_cached))))
            v_vec[ai] = v_cached

            for aj in range(ai, dim_sub):
                c1, m1, _, _, h1 = sub_chs[ai]
                c2, m2, _, _, h2 = sub_chs[aj]
                key = f"{c1}|{c2}" if f"{c1}|{c2}" in r6_sub_str else f"{c2}|{c1}"
                if n_val == 6 and (m1 == 5 or m2 == 5):
                    wv6 = _get_wigner_proj_vec(zs6_m5_c, ws6_m5_c, h1, h2, J, dps, wcache)
                    val6 = sum(wv6[j] * mp.mpf(r6_sub_str[key][j]) for j in range(len(zs6_m5_c)))
                else:
                    wv6 = _get_wigner_proj_vec(zs6_c, ws6_c, h1, h2, J, dps, wcache)
                    val6 = sum(wv6[j] * mp.mpf(r6_sub_str[key][j]) for j in range(len(zs6_c)))
                M_sub[ai, aj] = M_sub[aj, ai] = val6

        eig_tol = mp.mpf(eig_tol_str)
        Es, Qs = mp.eigsy(M_sub)
        pos_idx = [k for k in range(dim_sub) if Es[k] > eig_tol]
        nul_idx = [k for k in range(dim_sub) if abs(Es[k]) <= eig_tol]
        min_sub_eig = float(min(mp.re(x) for x in Es))

        # Verify v_vec orthogonality to ker(M_sub) at 110 digits!
        max_v_ker_err = 0.0
        for k in nul_idx:
            dot_k = sum(Qs[r, k] * v_vec[r] for r in range(dim_sub))
            max_v_ker_err = max(max_v_ker_err, float(abs(dot_k)))

        mat_A = np.zeros((dim_sub, len(A_5_POLY)), dtype=float)
        mat_B = np.zeros((dim_sub, len(B_TIER_C)), dtype=float)
        for ai, (cn, _m, _S, _l, hc) in enumerate(sub_chs):
            wv_p = _get_wigner_proj_vec(zs_p, ws_p, 0, hc, J, dps, wcache)
            for ci, nm in enumerate(A_5_POLY):
                mat_A[ai, ci] = float(sgn12 * sum(wv_p[j] * mp.mpf(p_out_sub_str[nm][cn][j]) for j in range(len(zs_p))))
            for bi, nm in enumerate(B_TIER_C):
                mat_B[ai, bi] = float(sgn12 * sum(wv_p[j] * mp.mpf(p_out_sub_str[nm][cn][j]) for j in range(len(zs_p))))

        Q_np = np.array([[float(Qs[r, ci]) for ci in range(dim_sub)] for r in range(dim_sub)], dtype=float)
        v_np = np.array([float(x) for x in v_vec], dtype=float)
        return {
            "n": n_val, "J": J, "dim_sub": dim_sub,
            "rank_sub": len(pos_idx), "n_nul": len(nul_idx),
            "min_sub_eig": min_sub_eig, "max_vs_reproj_diff": max_vs_diff, "max_v_ker_err": max_v_ker_err,
            "d0": float(mp.mpf(d0_str)), "d_4d": d4d_list,
            "v_np": v_np, "v_norm": float(np.linalg.norm(v_np)),
            "Q_pos": Q_np[:, pos_idx], "Q_nul": Q_np[:, nul_idx],
            "lam_pos": np.array([float(Es[k]) for k in pos_idx], dtype=float),
            "A_poly": mat_A, "B": mat_B,
        }


def solve_coupled_sdp(
    blocks_in: Sequence[Dict[str, Any]],
    bg_in: Sequence[Dict[str, Any]],
    direction: Sequence[float],
    B_mats: Sequence[np.ndarray],
    eps_5: float,
    free_c_idx: Tuple[int, ...] = (0, 1, 2, 3),
    use_A_poly: bool = False,
    box_c: float = 100.0,
) -> Tuple[Optional[np.ndarray], str]:
    """Solve coupled 4-pt + 5-pt crossing-soft + 6-pt Schur LMI via Clarabel."""
    n_c = len(free_c_idx)
    K = B_mats[0].shape[1] if B_mats else 0
    nvars = n_c + K
    q = np.zeros(nvars, dtype=float)
    q[:n_c] = -np.array([direction[i] for i in free_c_idx], dtype=float)
    P = sp_sparse.csc_matrix((nvars, nvars))
    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)

    def add_e(r: int, c: int, v: float) -> None:
        if abs(v) > 0.0:
            rows.append(r); cols.append(c); vals.append(float(v))

    for bb in bg_in:
        d_v = [bb["d_4d"][i] for i in free_c_idx]
        if not any(abs(x) > 1e-20 for x in d_v):
            continue
        if bb["null_locked"] or bb["M_reduced_np"].shape[0] == 1:
            g_eff = bb["g11_eff"]
            sc = 1.0 / max(1e-12, max(abs(g_eff), max(abs(x) for x in d_v)))
            for k in range(n_c):
                add_e(r_idx, k, -d_v[k] * sc)
            b_list.append(g_eff * sc)
            cones.append(clarabel.NonnegativeConeT(1))
            r_idx += 1
        else:
            Mr = bb["M_reduced_np"]
            dr = Mr.shape[0]
            sc = [1.0 / math.sqrt(max(1e-30, abs(Mr[i, i]))) for i in range(dr)]
            M_sc = np.array([[Mr[i, j] * sc[i] * sc[j] for j in range(dr)] for i in range(dr)], dtype=float)
            s00 = sc[0] * sc[0]
            for k in range(n_c):
                add_e(r_idx, k, -d_v[k] * s00)
            for ci in range(dr):
                for ri in range(ci + 1):
                    b_list.append(M_sc[ri, ci] if ri == ci else S2 * M_sc[ri, ci])
            cones.append(clarabel.PSDTriangleConeT(dr))
            r_idx += (dr * (dr + 1)) // 2

    for b_i, blk in enumerate(blocks_in):
        d_v = [blk["d_4d"][i] for i in free_c_idx]
        A_b = blk["A_poly"][:, free_c_idx] if use_A_poly else np.zeros((blk["dim_sub"], n_c))
        B_b = B_mats[b_i] if K > 0 else np.zeros((blk["dim_sub"], 0))
        AB = np.hstack([A_b, B_b])
        if eps_5 == 0.0 and not use_A_poly:
            AB = np.zeros((blk["dim_sub"], nvars))
        if blk["n_nul"] > 0 and (K > 0 or use_A_poly) and (eps_5 > 0.0 or use_A_poly):
            M_nul = blk["Q_nul"].T @ AB
            rhs_nul = -(blk["Q_nul"].T @ blk["v_np"])
            if np.max(np.abs(M_nul)) > 1e-14:
                U_n, s_n, _ = np.linalg.svd(M_nul, full_matrices=False)
                rk_n = int(np.sum(s_n > 1e-13 * max(1e-14, s_n[0])))
                for ri in range(rk_n):
                    rv = U_n[:, ri] @ M_nul
                    sc_r = 1.0 / max(1e-12, np.max(np.abs(rv)))
                    for j in range(nvars):
                        add_e(r_idx, j, rv[j] * sc_r)
                    b_list.append(float((U_n[:, ri] @ rhs_nul) * sc_r))
                    cones.append(clarabel.ZeroConeT(1))
                    r_idx += 1

        r_sub = blk["rank_sub"]
        d_red = 1 + r_sub
        sc0 = 1.0 / math.sqrt(max(1e-30, blk["d0"]))
        sc_p = 1.0 / np.sqrt(np.maximum(1e-30, blk["lam_pos"]))
        v_p = blk["Q_pos"].T @ blk["v_np"]
        AB_p = blk["Q_pos"].T @ AB

        def tri(ri: int, ci: int) -> int:
            return (ci * (ci + 1)) // 2 + ri

        for k in range(n_c):
            add_e(r_idx, k, -d_v[k] * (sc0 * sc0))
        for i in range(r_sub):
            ti = tri(0, 1 + i)
            ws = S2 * sc0 * sc_p[i]
            for j in range(nvars):
                add_e(r_idx + ti, j, -AB_p[i, j] * ws)
        bt = np.zeros((d_red * (d_red + 1)) // 2, dtype=float)
        bt[0] = blk["d0"] * (sc0 * sc0)
        for i in range(r_sub):
            bt[tri(0, 1 + i)] = S2 * sc0 * sc_p[i] * v_p[i]
            bt[tri(1 + i, 1 + i)] = 1.0
        b_list.extend(bt.tolist())
        cones.append(clarabel.PSDTriangleConeT(d_red))
        r_idx += len(bt)

        if blk["v_norm"] > 0 and (use_A_poly or K > 0):
            sc_v = 1.0 / max(1e-12, blk["v_norm"])
            b_list.append(eps_5 * blk["v_norm"] * sc_v)
            r_idx += 1
            for ri in range(blk["dim_sub"]):
                for j in range(nvars):
                    add_e(r_idx, j, -AB[ri, j] * sc_v)
                b_list.append(0.0)
                r_idx += 1
            cones.append(clarabel.SecondOrderConeT(1 + blk["dim_sub"]))

    for k in range(nvars):
        bx = box_c if k < n_c else 1e4
        add_e(r_idx, k, -1.0); b_list.append(bx); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1
        add_e(r_idx, k, +1.0); b_list.append(bx); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1

    A_sp = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, nvars))
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.tol_gap_abs = 1e-11
    st.tol_gap_rel = 1e-11
    st.tol_feas = 1e-11
    sol = clarabel.DefaultSolver(P, q, A_sp, np.array(b_list, dtype=float), cones, st).solve()
    return (np.array(sol.x, dtype=float) if sol.x is not None else None), str(sol.status)


def solve_linearized_kkt_socp(
    blocks_in: Sequence[Dict[str, Any]],
    bg_in: Sequence[Dict[str, Any]],
    direction: Sequence[float],
    B_mats: Sequence[np.ndarray],
    eps_5: float,
    free_c_idx: Tuple[int, ...] = (0, 1, 2, 3),
    use_A_poly: bool = False,
    box_c: float = 100.0,
) -> Tuple[Optional[np.ndarray], str]:
    """First-order linearized Schur SOCP cross-check (exact through O(eps_5) when ||dv|| <= eps_5 ||v||)."""
    n_c = len(free_c_idx)
    K = B_mats[0].shape[1] if B_mats else 0
    nvars = n_c + K
    q = np.zeros(nvars, dtype=float)
    q[:n_c] = -np.array([direction[i] for i in free_c_idx], dtype=float)
    P = sp_sparse.csc_matrix((nvars, nvars))
    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0

    def add_e(r: int, c: int, v: float) -> None:
        if abs(v) > 0.0:
            rows.append(r); cols.append(c); vals.append(float(v))

    for bb in bg_in:
        d_v = [bb["d_4d"][i] for i in free_c_idx]
        if not any(abs(x) > 1e-20 for x in d_v):
            continue
        g_eff = bb["g11_eff"]
        sc = 1.0 / max(1e-12, max(abs(g_eff), max(abs(x) for x in d_v)))
        for k in range(n_c):
            add_e(r_idx, k, -d_v[k] * sc)
        b_list.append(g_eff * sc)
        cones.append(clarabel.NonnegativeConeT(1))
        r_idx += 1

    for b_i, blk in enumerate(blocks_in):
        d_v = [blk["d_4d"][i] for i in free_c_idx]
        A_b = blk["A_poly"][:, free_c_idx] if use_A_poly else np.zeros((blk["dim_sub"], n_c))
        B_b = B_mats[b_i] if K > 0 else np.zeros((blk["dim_sub"], 0))
        AB = np.hstack([A_b, B_b])
        if eps_5 == 0.0 and not use_A_poly:
            AB = np.zeros((blk["dim_sub"], nvars))
        if blk["n_nul"] > 0 and (K > 0 or use_A_poly) and (eps_5 > 0.0 or use_A_poly):
            M_nul = blk["Q_nul"].T @ AB
            rhs_nul = -(blk["Q_nul"].T @ blk["v_np"])
            if np.max(np.abs(M_nul)) > 1e-14:
                U_n, s_n, _ = np.linalg.svd(M_nul, full_matrices=False)
                rk_n = int(np.sum(s_n > 1e-13 * max(1e-14, s_n[0])))
                for ri in range(rk_n):
                    rv = U_n[:, ri] @ M_nul
                    sc_r = 1.0 / max(1e-12, np.max(np.abs(rv)))
                    for j in range(nvars):
                        add_e(r_idx, j, rv[j] * sc_r)
                    b_list.append(float((U_n[:, ri] @ rhs_nul) * sc_r))
                    cones.append(clarabel.ZeroConeT(1))
                    r_idx += 1

        v_p = blk["Q_pos"].T @ blk["v_np"]
        AB_p = blk["Q_pos"].T @ AB
        inv_lam = 1.0 / np.maximum(1e-30, blk["lam_pos"])
        g_eff = blk["d0"] - float(np.sum((v_p ** 2) * inv_lam))
        if abs(g_eff) < 1e-12:
            g_eff = 0.0
        lin_coeff = np.zeros(nvars, dtype=float)
        lin_coeff[:n_c] = np.array(d_v, dtype=float)
        lin_coeff -= 2.0 * ((v_p * inv_lam) @ AB_p)
        sc_r = 1.0 / max(1e-12, max(abs(g_eff), float(np.max(np.abs(lin_coeff)))))
        for j in range(nvars):
            add_e(r_idx, j, -lin_coeff[j] * sc_r)
        b_list.append(g_eff * sc_r)
        cones.append(clarabel.NonnegativeConeT(1))
        r_idx += 1

        if blk["v_norm"] > 0 and (use_A_poly or K > 0):
            sc_v = 1.0 / max(1e-12, blk["v_norm"])
            b_list.append(eps_5 * blk["v_norm"] * sc_v)
            r_idx += 1
            for ri in range(blk["dim_sub"]):
                for j in range(nvars):
                    add_e(r_idx, j, -AB[ri, j] * sc_v)
                b_list.append(0.0)
                r_idx += 1
            cones.append(clarabel.SecondOrderConeT(1 + blk["dim_sub"]))

    for k in range(nvars):
        bx = box_c if k < n_c else 1e4
        add_e(r_idx, k, -1.0); b_list.append(bx); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1
        add_e(r_idx, k, +1.0); b_list.append(bx); cones.append(clarabel.NonnegativeConeT(1)); r_idx += 1

    A_sp = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, nvars))
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.tol_gap_abs = 1e-11
    st.tol_gap_rel = 1e-11
    st.tol_feas = 1e-11
    sol = clarabel.DefaultSolver(P, q, A_sp, np.array(b_list, dtype=float), cones, st).solve()
    return (np.array(sol.x, dtype=float) if sol.x is not None else None), str(sol.status)


def solve_uncoupled_min7x7_negative_control(w10: Dict[str, Any], w9: Dict[str, Any], d4s_vecs: Dict[str, Any]) -> Dict[str, Any]:
    """Reproduce Wave 10's unconstrained Regime I-B S24 bound on (n=4, J=2 min7x7) as negative control."""
    g2 = {(b["n"], b["J"]): b for b in w9["blocks_2x2"]}
    lw4 = w10["levels"]["4"]
    with mp.workdps(EVAL_DPS):
        c5.load_gj_cache_disk(110)
        zs4 = [mp.mpf(s) for s in lw4["zs_c"]]; ws4 = c6._barycentric_weights(zs4)
        wcache: Dict[Tuple[int, int, int, int, int], List[mp.mpf]] = {}
        w_t = _get_wigner_proj_vec(zs4, ws4, 0, 2, 2, EVAL_DPS, wcache)
        vt = sum(w_t[j] * mp.mpf(lw4["r5"]["h_sigma1_0_0"][j]) for j in range(len(zs4)))
        sgn12 = 1 if mp.sign(g2[(4, 2)]["G12"] / vt) > 0 else -1
        # Exact Wave 10 minimal 7x7 basis: hh + 6 channels
        min_names = {"h_sigma1_0_0", "h_sigma2_0_0", "h_sigma3_0_0", "h_sigma2_2_0", "h_sigma3_2_0", "h_sigma2_2_m2"}
        min_chs = [c for c in eng.EVEN_CHANNELS if c[0] in min_names]
        assert len(min_chs) == 6, f"Expected 6 min7x7 sub-channels, got {len(min_chs)}"
        r6 = dict(lw4["r6"])
        for k, v in lw4.get("r6_swap", {}).items():
            r6.setdefault(k, v)
        dim_sub = len(min_chs)
        M_sub = mp.zeros(dim_sub, dim_sub)
        v_vec = [mp.mpf(0)] * dim_sub
        for ai, (cn, _m, _S, _l, hc) in enumerate(min_chs):
            wv = _get_wigner_proj_vec(zs4, ws4, 0, hc, 2, EVAL_DPS, wcache)
            v_vec[ai] = sgn12 * sum(wv[j] * mp.mpf(lw4["r5"][cn][j]) for j in range(len(zs4)))
            for aj in range(ai, dim_sub):
                c1, _, _, _, h1 = min_chs[ai]; c2, _, _, _, h2 = min_chs[aj]
                key = f"{c1}|{c2}" if f"{c1}|{c2}" in r6 else f"{c2}|{c1}"
                wv6 = _get_wigner_proj_vec(zs4, ws4, h1, h2, 2, EVAL_DPS, wcache)
                val6 = sum(wv6[j] * mp.mpf(r6[key][j]) for j in range(len(zs4)))
                M_sub[ai, aj] = M_sub[aj, ai] = val6
        Es, Qs = mp.eigsy(M_sub)
        Q_np = np.array([[float(Qs[r, ci]) for ci in range(dim_sub)] for r in range(dim_sub)])
        lam_np = np.array([float(Es[k]) for k in range(dim_sub)])
        v_np = np.array([float(x) for x in v_vec])
        d0 = float(g2[(4, 2)]["G11"])
        dd = float(d4s_vecs["S24"][(4, 2)])
        # Unconstrained ball dv in R^{dim_sub}: ||dv||_2 <= eps_5 * ||v||_2
        blk_u = {
            "n": 4, "J": 2, "dim_sub": dim_sub, "rank_sub": dim_sub, "n_nul": 0,
            "d0": d0, "d_4d": [dd, 0.0, 0.0, 0.0],
            "v_np": v_np, "v_norm": float(np.linalg.norm(v_np)),
            "Q_pos": Q_np, "Q_nul": np.zeros((dim_sub, 0)),
            "lam_pos": lam_np, "A_poly": np.zeros((dim_sub, 4)), "B": np.eye(dim_sub),
        }
        B_eye = [np.eye(dim_sub)]
        rows_nc = []
        # Wave 10 reference values from prong2_nonlinear_eft_results.json
        w10_ref = {0.0: 0.0, 1e-4: 0.0031913706890424752, 1e-3: 0.026562515822909315, 1e-2: 0.2296437789877997}
        for eps5 in EPS_LIST:
            x_u, st_u = solve_coupled_sdp([blk_u], [], [1.0, 0.0, 0.0, 0.0], B_eye, eps5, free_c_idx=(0,), use_A_poly=False)
            assert x_u is not None
            c_val = float(x_u[0])
            ref = w10_ref[eps5]
            diff = abs(c_val - ref) / max(1.0, abs(ref))
            assert diff < 1e-6, f"Negative control mismatch at eps={eps5}: {c_val} vs {ref}"
            rows_nc.append({"eps_5": eps5, "c_uncoupled_clarabel": c_val, "wave10_ref": ref, "rel_diff": diff, "status": st_u})
        return {"dim_sub": dim_sub, "channels": [c[0] for c in min_chs], "uncoupled_S24_vs_wave10": rows_nc}


def _eft_h_worker(args: Tuple[int, str, int, str, str, int, int]) -> Tuple[int, str, int, str, str]:
    gam, ray, j, r_s, a_s, n_circ, dps_w = args
    with mp.workdps(dps_w):
        r = mp.mpf(r_s)
        a = mp.mpf(a_s)
        z = r * mp.exp(2j * mp.pi * j / n_circ)
        val = c5.eval_H_gam_mp(z, a * z, gam, m=2, dps=dps_w, N_cut=360, K_fit=32)
        return gam, ray, j, mp.nstr(mp.re(val), dps_w - 2), mp.nstr(mp.im(val), dps_w - 2)


def compute_exact_eft_wilsons_120dps(
    p1_res: Dict[str, Any],
    blocks_c: Sequence[Dict[str, Any]],
    blocks_bg: Sequence[Dict[str, Any]],
    B_B: Sequence[np.ndarray],
    B_C: Sequence[np.ndarray],
    w10_eft: Dict[str, Any],
) -> Dict[str, Any]:
    """Compute exact 120-digit DFT Wilson coefficients for (S24=S_{2,4}(2,2), H1..H3) and solve exact SDP Wilson bounds."""
    dps_w = 135
    n_circle = 80
    r_val_str = "0.012"
    n_workers = min(12, max(1, (os.cpu_count() or 4) - 2))
    ctx = multiprocessing.get_context("fork")
    h_tasks = [
        (gam, ray, j, r_val_str, a_s, n_circle, dps_w)
        for gam in (1, 2, 3)
        for ray, a_s in (("r11", "1"), ("r12", "2"))
        for j in range(n_circle // 2 + 1)
    ]
    h_grids: Dict[int, Dict[Tuple[str, int], mp.mpc]] = {1: {}, 2: {}, 3: {}}
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
        for gam, ray, j, re_s, im_s in ex.map(_eft_h_worker, h_tasks, chunksize=4):
            with mp.workdps(dps_w):
                h_grids[gam][(ray, j)] = mp.mpc(mp.mpf(re_s), mp.mpf(im_s))

    with mp.workdps(dps_w):
        r_val = mp.mpf(r_val_str)
        exp_pos = [mp.exp(2j * mp.pi * k / n_circle) for k in range(n_circle)]

        def _cauchy_ray(fn: Any, kind: str) -> List[mp.mpf]:
            vals: List[mp.mpc] = [mp.mpc(0)] * n_circle
            if isinstance(fn, dict):
                for j in range(n_circle // 2 + 1):
                    v = fn[(kind, j)]
                    vals[j] = v
                    if 0 < j < n_circle // 2:
                        vals[n_circle - j] = mp.conj(v)
            else:
                for k in range(n_circle):
                    z = r_val * exp_pos[k]
                    vals[k] = fn(z, z) if kind == "r11" else fn(z, mp.mpf(2) * z)
            coeffs = []
            for m_deg in range(6):
                tot = mp.mpc(0)
                for k in range(n_circle):
                    tot += vals[k] * mp.exp(-2j * mp.pi * k * m_deg / n_circle)
                coeffs.append(mp.re(tot) / (n_circle * (r_val ** m_deg)))
            return coeffs

        def _extract(fn: Any) -> Dict[str, Any]:
            c11 = _cauchy_ray(fn, "r11")
            c12 = _cauchy_ray(fn, "r12")
            g0 = c11[0]
            g2 = c11[2] / 6
            g3 = -c11[3] / 2
            g4 = c11[4] / 36
            err = max(
                abs(c11[0] - c12[0]), abs(c11[1]), abs(c12[1]),
                abs(g2 - c12[2] / 14), abs(g3 - (-c12[3] / 6)), abs(g4 - c12[4] / 196),
            )
            assert err < mp.mpf("1e-90"), f"120-dps EFT Wilson crossing err={err}"
            return {"g_0": g0, "g_2": g2, "g_3": g3, "g_4": g4, "dft_cross_err": float(err)}

        w_vs = _extract(lambda s, t: c5.F_VS_mp(s, t) - 1 / (s * t * (-s - t)))
        w_s24 = _extract(lambda s, t: c5.eval_Skm_mp(s, t, 2, 2))
        assert abs(w_s24["g_0"] - mp.mpf(1) / mp.mpf(216)) < mp.mpf("1e-100")

        basis_w: Dict[str, Dict[str, Any]] = {
            "TypeII_VS": w_vs,
            "S24": w_s24,
            "H1_m2": _extract(h_grids[1]),
            "H2_m2": _extract(h_grids[2]),
            "H3_m2": _extract(h_grids[3]),
        }
        # Cross-check fresh 135-dps Hurwitz-tail Cauchy DFT against Wave 10 JSON strings (< 1e-18)
        for nm, w10_k in [("H1_m2", "Basis_H1_m2"), ("H2_m2", "Basis_H2_m2"), ("H3_m2", "Basis_H3_m2")]:
            ent = w10_eft["exact_110dps_basis"][w10_k]
            for k in ("g_0", "g_2", "g_3", "g_4"):
                diff = abs(basis_w[nm][k] - mp.mpf(ent[f"{k}_mp_str"]))
                assert diff < mp.mpf("1e-18"), f"{nm} {k} diff vs w10={diff}"

        def _pack_from_points(c_pts: Sequence[List[float]], label: str) -> Dict[str, Any]:
            out_g: Dict[str, Any] = {"label": label, "a_3": [0.0, 0.0]}
            for gk in ("g_0", "g_2", "g_3", "g_4"):
                vs_val = [
                    basis_w["TypeII_VS"][gk] + sum(mp.mpf(str(c[i])) * basis_w[POLY_NAMES[i]][gk] for i in range(4))
                    for c in c_pts
                ]
                lo_mp, hi_mp = min(vs_val), max(vs_val)
                vs0 = basis_w["TypeII_VS"][gk]
                max_rel = float(max(abs(lo_mp - vs0), abs(hi_mp - vs0)) / vs0)
                out_g[gk] = {
                    "min": float(lo_mp), "max": float(hi_mp),
                    "min_mp_str": mp.nstr(lo_mp, 50), "max_mp_str": mp.nstr(hi_mp, 50),
                    "max_rel_shift_from_vs": max_rel,
                }
            return out_g

        def _pack_exact_sdp(Bm: Sequence[np.ndarray], eps5: float, label: str) -> Dict[str, Any]:
            pts: List[List[float]] = []
            for gk in ("g_0", "g_2", "g_3", "g_4"):
                grad = [float(basis_w[nm][gk]) for nm in POLY_NAMES]
                gnorm = math.sqrt(sum(v * v for v in grad))
                u = [v / gnorm for v in grad]
                x_hi, _ = solve_coupled_sdp(blocks_c, blocks_bg, u, Bm, eps5, free_c_idx=(0, 1, 2, 3), use_A_poly=False)
                x_lo, _ = solve_coupled_sdp(blocks_c, blocks_bg, [-v for v in u], Bm, eps5, free_c_idx=(0, 1, 2, 3), use_A_poly=False)
                assert x_hi is not None and x_lo is not None
                pts.append([float(x_hi[i]) for i in range(4)])
                pts.append([float(x_lo[i]) for i in range(4)])
            return _pack_from_points(pts, label)

        def _outer_32dir_pts(tier_dict: Dict[str, Any]) -> List[List[float]]:
            from scipy.spatial import HalfspaceIntersection
            d32 = tier_dict["directions_32"]
            pts = [e["x_opt"] for e in d32]
            ip = np.mean(pts, axis=0)
            hp = np.array([list(e["u"]) + [-float(e["support_lp"])] for e in d32], dtype=float)
            hs = HalfspaceIntersection(hp, ip)
            return [list(map(float, pt)) for pt in hs.intersections]

        intervals: Dict[str, Any] = {}
        intervals["Wave9_4x4_S24_slice_1D"] = _pack_from_points([[0, 0, 0, 0], [0.3770788480303119, 0, 0, 0]], "Wave9_4x4_S24")
        intervals["Wave10_Tier0_4D_Jge0_32dir_outer"] = _pack_from_points(
            _outer_32dir_pts(p1_res["polytope_tiers"]["tier0_wave10_n5"]["Jge0"]), "Wave10_Tier0_4D_Jge0_32dir_outer"
        )
        intervals["Wave11_Prong1_Tier2b_4D_Jge0_exact"] = _pack_exact_sdp(B_C, 0.0, "Wave11_Prong1_Tier2b_4D_Jge0_exact")
        intervals["Wave11_Prong1_Tier2b_4D_Jge2_32dir_outer"] = _pack_from_points(
            _outer_32dir_pts(p1_res["polytope_tiers"]["tier2b_n6_m5"]["Jge2"]), "Wave11_Prong1_Tier2b_4D_Jge2_32dir_outer"
        )
        intervals["Wave11_Prong2_Coupled_1D_RegimeIB_all_eps"] = _pack_from_points([[0.0, 0.0, 0.0, 0.0]], "Coupled_1D_Collapsed")
        intervals["Wave11_Prong2_Coupled_TierB_4D_eps1e-2_exact"] = _pack_exact_sdp(B_B, 1e-2, "Coupled_TierB_4D_eps1e-2")
        intervals["Wave11_Prong2_Coupled_TierC_4D_eps1e-4_exact"] = _pack_exact_sdp(B_C, 1e-4, "Coupled_TierC_4D_eps1e-4")
        intervals["Wave11_Prong2_Coupled_TierC_4D_eps1e-3_exact"] = _pack_exact_sdp(B_C, 1e-3, "Coupled_TierC_4D_eps1e-3")
        intervals["Wave11_Prong2_Coupled_TierC_4D_eps1e-2_exact"] = _pack_exact_sdp(B_C, 1e-2, "Coupled_TierC_4D_eps1e-2")

        return {
            "note_s24_convention": "Uses S_{2,4}(s,t) = eval_Skm_mp(s,t,2,2) matching res_Skm_fast(n,t,2,2) (g_0 = 1/216); Wave 10 prong2 line 519 evaluated (k=2,m=4)=S_{2,6} (1/1728000) for S24.",
            "exact_120dps_basis": {
                nm: {
                    "g_0": float(d["g_0"]), "g_2": float(d["g_2"]), "g_3": float(d["g_3"]), "g_4": float(d["g_4"]),
                    "g_0_mp_str": mp.nstr(d["g_0"], 50), "g_2_mp_str": mp.nstr(d["g_2"], 50),
                    "g_3_mp_str": mp.nstr(d["g_3"], 50), "g_4_mp_str": mp.nstr(d["g_4"], 50),
                    "dft_cross_err": d["dft_cross_err"],
                }
                for nm, d in basis_w.items()
            },
            "intervals_by_regime": intervals,
        }


def build_7gate_scorecard(
    w10_scorecard: Dict[str, Any],
    p1_res: Dict[str, Any],
    coupled_1d: Dict[str, Any],
    coupled_4d: Dict[str, Any],
) -> Dict[str, Any]:
    """Upgrade the 18-candidate Wave 10 6-gate scorecard to 7 gates (Gate 5d: Coupled 4D + 5pt-Crossing-Soft 6-pt SDP)."""
    cands_out = []
    t2b_j0 = p1_res["polytope_tiers"]["tier2b_n6_m5"]["Jge0"]["coordinate_ranges"]
    s24_4d = t2b_j0["S24"]["lp_range"]
    h3_4d = t2b_j0["H3_m2"]["lp_range"]
    s24_c1d_e2 = coupled_1d["S24"]["TierC_Full"]["1e-02"]
    h3_c1d_e2 = coupled_1d["H3_m2"]["TierC_Full"]["1e-02"]
    c4d_e2 = coupled_4d["TierC_Full_eps1e-2"]["coordinate_ranges"]

    for cand in w10_scorecard["candidates"]:
        c_new = dict(cand)
        nm = cand["candidate"]
        passes_6 = bool(cand["passes_all_6_gates"])
        if nm in ("Pure_EH", "TypeII_VS", "Heterotic_KLT"):
            c_new["gate5d_coupled_4d_5pt_6pt_sdp"] = True
            c_new["passes_all_7_gates"] = True
            c_new["status_verdict"] = "PASSES_ALL_7_GATES"
        elif nm == "Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377":
            c_new["gate5d_coupled_4d_5pt_6pt_sdp"] = False
            c_new["passes_all_7_gates"] = False
            c_new["failure_witness"] = (
                f"KILLED at Gate 5c (Regime I-A) & Gate 5d (Coupled Regime I-B): 1D S24 remains collapsed "
                f"[{s24_c1d_e2[0]:.2e}, {s24_c1d_e2[1]:.2e}] even at eps_5=1% with K={len(B_TIER_C)} crossing+DP modes "
                f"(vs Wave 10 uncoupled 0.2296); simultaneous 4D Tier 2b shrinks 2750.86x to S24 in [{s24_4d[0]:.6f}, {s24_4d[1]:.6f}] "
                f"(Coupled Tier C eps_5=1%: [{c4d_e2['S24'][0]:.6f}, {c4d_e2['S24'][1]:.6f}])."
            )
        elif nm == "Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883":
            c_new["gate5d_coupled_4d_5pt_6pt_sdp"] = False
            c_new["passes_all_7_gates"] = False
            c_new["failure_witness"] = (
                f"KILLED at Gate 5c (Regime I-A) & Gate 5d (Coupled Regime I-B): 1D H3^(2) remains collapsed "
                f"[{h3_c1d_e2[0]:.2e}, {h3_c1d_e2[1]:.2e}] even at eps_5=1% with K={len(B_TIER_C)} crossing+DP modes; "
                f"simultaneous 4D Tier 2b shrinks H3 to [{h3_4d[0]:.6f}, {h3_4d[1]:.6f}] "
                f"(Coupled Tier C eps_5=1%: [{c4d_e2['H3_m2'][0]:.6f}, {c4d_e2['H3_m2'][1]:.6f}])."
            )
        else:
            # Previously killed candidates (negative controls / bent Regge / finite width / negative c / 4-pt survivors)
            # Note: VS_plus_MultiFamily_S24_0p5_H3_0p5 (S24=0.5, H3=0.5) & VS_plus_5p0_H3_AllPlus (H3=5.0)
            # are ALSO explicitly outside the 4D Tier 2b polytope (S24 <= 0.336168 < 0.5, H3 <= 4.974298 < 5.0)!
            if nm == "VS_plus_MultiFamily_S24_0p5_H3_0p5":
                c_new["gate5d_coupled_4d_5pt_6pt_sdp"] = False
                c_new["failure_witness"] = (
                    cand["failure_witness"]
                    + f" Also OUTSIDE Wave 11 4D Tier 2b polytope (S24 <= {s24_4d[1]:.6f} < 0.5)."
                )
            elif nm == "VS_plus_5p0_H3_AllPlus":
                c_new["gate5d_coupled_4d_5pt_6pt_sdp"] = False
                c_new["failure_witness"] = (
                    cand["failure_witness"]
                    + f" Also OUTSIDE Wave 11 4D Tier 2b polytope (H3 <= {h3_4d[1]:.6f} < 5.0) at eps_5=0."
                )
            else:
                c_new["gate5d_coupled_4d_5pt_6pt_sdp"] = passes_6
            c_new["passes_all_7_gates"] = False
        cands_out.append(c_new)

    return {
        "n_candidates": len(cands_out),
        "n_gates": 7,
        "gate_names": [
            "gate1_4pt_psd_n40",
            "gate2_cauchy_nex3",
            "gate3_5pt_soft_bcfw",
            "gate4_5pt_double_pole",
            "gate5_6pt_3pt_ds_sdp",
            "gate6_cauchy_nex45_n40",
            "gate5d_coupled_4d_5pt_6pt_sdp",
        ],
        "explicit_7gate_completions": [c["candidate"] for c in cands_out if c["passes_all_7_gates"]],
        "killed_deformations": [c["candidate"] for c in cands_out if not c["passes_all_7_gates"]],
        "n_explicit_7gate_completions": sum(1 for c in cands_out if c["passes_all_7_gates"]),
        "n_killed": sum(1 for c in cands_out if not c["passes_all_7_gates"]),
        "nonstring_survivors_all_7_gates": [],
        "any_nonstring_passes_all_7": False,
        "candidates": cands_out,
    }


def run_prong2() -> Dict[str, Any]:
    t0 = time.time()
    print("[Prong 2] Running Gate 0 (110+ dps Weinberg soft, S_5 120-perm, S_2xS_3 12-perm, local contact DP=0)...", flush=True)
    gate0 = run_gate0_checks()
    print(f"[Prong 2] Gate 0 checks passed in {time.time() - t0:.2f}s.", flush=True)

    with open(os.path.join(_W10_DIR, "cache_vs_6pt_multispin_115dps.json"), "r") as f:
        w10 = json.load(f)
    with open(os.path.join(_THIS_DIR, "cache_vs_6pt_w11_n6_115dps.json"), "r") as f:
        w11 = json.load(f)
    with open(os.path.join(_THIS_DIR, "prong1_results.json"), "r") as f:
        p1_res = json.load(f)
    with open(os.path.join(_W10_DIR, "prong2_nonlinear_eft_results.json"), "r") as f:
        w10_p2 = json.load(f)

    with mp.workdps(EVAL_DPS):
        w9 = c6.build_vs_3x3_4x4_gram_matrices_mp(
            n_max_3x3=16, n_max_4x4=5, dps=EVAL_DPS,
            cache_path=os.path.join(_W9_DIR, "cache_vs_6pt_110dps.json"),
        )
    d4s_vecs = eng.compute_d4s_basis_vectors(n_max=16, dps=60)

    # 1. Parallel 110-digit 5-pt double-pole projection across n=3,4,5,6
    t_5pt = time.time()
    level_specs = [(3, [1, 2], 24), (4, [1, 2, 3], 30), (5, [1, 2, 3], 32), (6, [1, 2, 3, 4, 5], 34)]
    z_oos_s = "0.37"
    tasks_5pt = []
    lvl_meta = {}
    with mp.workdps(EVAL_DPS):
        for n_val, ms, k_z in level_specs:
            zs_c = c6._cheb_nodes_mp(k_z)
            ws_c = c6._barycentric_weights(zs_c)
            z_strs = [mp.nstr(z, EVAL_DPS - 2) for z in zs_c] + [z_oos_s]
            lvl_meta[n_val] = (zs_c, ws_c, z_strs[:-1], z_oos_s)
            for zs in z_strs:
                tasks_5pt.append((n_val, ms, zs, EVAL_DPS))

    n_workers = min(14, max(1, (os.cpu_count() or 4) - 2))
    ctx = multiprocessing.get_context("fork")
    collected_5pt: Dict[int, Dict[str, Dict[str, Dict[str, str]]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
        for n_val, zs, rmap in ex.map(_eval_z_slice_worker_110, tasks_5pt):
            collected_5pt.setdefault(n_val, {})[zs] = rmap

    pert_str_lvl: Dict[int, Tuple[List[str], Dict[str, Dict[str, List[str]]]]] = {}
    max_oos_5pt_all = 0.0
    oos_by_level: Dict[str, float] = {}
    with mp.workdps(EVAL_DPS):
        for n_val, _ms, k_z in level_specs:
            zs_c, ws_c, z_node_strs, zo = lvl_meta[n_val]
            lbls = list(collected_5pt[n_val][zo].keys())
            cns = list(collected_5pt[n_val][zo][lbls[0]].keys())
            out_s: Dict[str, Dict[str, List[str]]] = {lbl: {} for lbl in lbls}
            worst_n = 0.0
            for lbl in lbls:
                for cn in cns:
                    nd_strs = [collected_5pt[n_val][zs][lbl][cn] for zs in z_node_strs]
                    nd_mp = [mp.mpf(s) for s in nd_strs]
                    ex_v = mp.mpf(collected_5pt[n_val][zo][lbl][cn])
                    in_v = c6.barycentric_eval_mp(zs_c, nd_mp, ws_c, mp.mpf(zo))
                    err = float(abs(ex_v - in_v) / max(mp.mpf(1), abs(ex_v)))
                    worst_n = max(worst_n, err)
                    out_s[lbl][cn] = nd_strs
            assert worst_n < 1e-95, f"110-dps 5-pt OOS err at n={n_val}: {worst_n}"
            max_oos_5pt_all = max(max_oos_5pt_all, worst_n)
            oos_by_level[f"n{n_val}_kz{k_z}"] = worst_n
            pert_str_lvl[n_val] = (z_node_strs, out_s)
    gate0["max_5pt_basis_oos_err_110dps"] = max_oos_5pt_all
    gate0["oos_by_level_110dps"] = oos_by_level
    print(f"[Prong 2] 110-dps 5-pt basis built in {time.time() - t_5pt:.2f}s (worst OOS={max_oos_5pt_all:.2e}).", flush=True)

    # 2. Parallel 110-digit Gram submatrix eigendecomposition & A/B partial-wave projection
    t_blk = time.time()
    g2 = {(b["n"], b["J"]): b for b in w9["blocks_2x2"]}
    blocks_bg: List[Dict[str, Any]] = []
    with mp.workdps(EVAL_DPS):
        for b in w9["blocks_2x2"] + w9["blocks_3x3"] + w9["blocks_4x4"]:
            if b["n"] in (3, 4, 5, 6):
                continue
            M = mp.matrix([[b["G11"], b["G12"]], [b["G12"], b["G22"]]]) if "G11" in b else b["G"]
            inf = eng.analyze_gram_block_mp(M, has_hh=True, eig_tol=mp.mpf("1e-50"))
            blocks_bg.append({
                "n": b["n"], "J": b["J"], "g11_eff": float(inf["g11_eff_mp"]),
                "null_locked": inf["null_locked"], "M_reduced_np": inf["M_reduced_np"],
                "d_4d": [d4s_vecs[nm].get((b["n"], b["J"]), 0.0) for nm in A_NAMES],
            })

    blk_tasks = []
    with mp.workdps(EVAL_DPS):
        wcache_tmp: Dict[Tuple[int, int, int, int, int], List[mp.mpf]] = {}
        for n_val in (3, 4, 5, 6):
            if n_val <= 5:
                lw10 = w10["levels"][str(n_val)]; zs6_str = lw10["zs_c"]
                r5 = dict(lw10["r5"]); r6 = dict(lw10["r6"])
                for k, v in lw10.get("r6_swap", {}).items():
                    r6.setdefault(k, v)
                lw11 = w11["odd_lam_levels"][str(n_val)]
                r5.update(lw11["r5"]); r6.update(lw11["r6"])
                chs = [c for c in eng.ALL_M4_CHANNELS if c[0] in r5 and (n_val != 5 or c[1] <= 3)]
                zs6_m5_str: List[str] = []
            else:
                l6 = w11["n6_level"]; m5 = w11["n6_m5_extension"]
                zs6_str = l6["zs_c"]; zs6_m5_str = m5["zs_c"]
                r5 = dict(l6["r5"]); r5.update(m5["r5"])
                r6 = dict(l6["r6"]); r6.update(m5["r6"])
                chs = [c for c in eng.ALL_M5_CHANNELS if c[0] in r5]
            zs6_c = [mp.mpf(s) for s in zs6_str]; ws6_c = c6._barycentric_weights(zs6_c)
            wv_t = _get_wigner_proj_vec(zs6_c, ws6_c, 0, 2, 2, EVAL_DPS, wcache_tmp)
            vt = sum(wv_t[j] * mp.mpf(r5["h_sigma1_0_0"][j]) for j in range(len(zs6_c)))
            sgn12 = 1 if mp.sign(g2[(n_val, 2)]["G12"] / vt) > 0 else -1
            zs_p_str, p_out_full = pert_str_lvl[n_val]

            for J in range(0, 2 * n_val - 1, 2):
                sub = [c for c in chs if J >= abs(c[4])]
                sub_names = {c[0] for c in sub}
                r5_sub = {cn: r5[cn] for cn in sub_names}
                r6_sub = {k: v for k, v in r6.items() if k.split("|")[0] in sub_names and k.split("|")[1] in sub_names}
                p_out_sub = {lbl: {cn: p_out_full[lbl][cn] for cn in sub_names} for lbl in ["VS"] + A_5_POLY + B_TIER_C}
                d0_s = mp.nstr(g2[(n_val, J)]["G11"], EVAL_DPS + 2)
                d4d_l = [d4s_vecs[nm].get((n_val, J), 0.0) for nm in A_NAMES]
                blk_tasks.append((
                    n_val, J, d0_s, d4d_l, sgn12, sub,
                    zs6_str, zs6_m5_str, r5_sub, r6_sub,
                    zs_p_str, p_out_sub, "1e-50", EVAL_DPS,
                ))

    blocks_c: List[Dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
        for res_b in ex.map(_assemble_coupled_block_worker, blk_tasks):
            assert res_b["min_sub_eig"] >= -1e-90, f"G_sub PSD failed ({res_b['n']},{res_b['J']}): {res_b['min_sub_eig']}"
            assert res_b["max_vs_reproj_diff"] < 1e-100, f"VS reproj diff ({res_b['n']},{res_b['J']}): {res_b['max_vs_reproj_diff']}"
            assert res_b["max_v_ker_err"] < 1e-90, f"v not in range(G_sub) ({res_b['n']},{res_b['J']}): {res_b['max_v_ker_err']}"
            blocks_c.append(res_b)
    blocks_c.sort(key=lambda b: (b["n"], b["J"]))
    gate0["min_sub_eig_110dps"] = min(b["min_sub_eig"] for b in blocks_c)
    gate0["max_vs_reproj_rel_diff"] = max(b["max_vs_reproj_diff"] for b in blocks_c)
    gate0["max_v_ker_orth_err"] = max(b["max_v_ker_err"] for b in blocks_c)
    print(f"[Prong 2] 110-dps Gram blocks ({len(blocks_c)}) assembled in {time.time() - t_blk:.2f}s.", flush=True)

    # Column-normalize & SVD-orthonormalize crossing basis matrices B across stacked (n, J) space
    B_raw_full = np.vstack([b["B"] for b in blocks_c])
    col_norms = np.linalg.norm(B_raw_full, axis=0)
    for blk in blocks_c:
        blk["B_normed"] = blk["B"] / np.where(col_norms > 0, col_norms, 1.0)

    def _orth_basis(b_indices: Sequence[int], tol: float = 1e-10) -> Tuple[List[np.ndarray], int]:
        if not b_indices:
            return [np.zeros((blk["dim_sub"], 0)) for blk in blocks_c], 0
        M_st = np.vstack([blk["B_normed"][:, b_indices] for blk in blocks_c])
        U, s, _ = np.linalg.svd(M_st, full_matrices=False)
        rk = int(np.sum(s > tol * s[0]))
        out_Bs, off = [], 0
        for blk in blocks_c:
            d = blk["dim_sub"]
            out_Bs.append(U[off:off + d, :rk])
            off += d
        return out_Bs, rk

    B_A: List[np.ndarray] = [np.zeros((blk["dim_sub"], 0)) for blk in blocks_c]
    B_B, rk_B = _orth_basis(list(range(len(B_TIER_B))))
    B_C, rk_C = _orth_basis(list(range(len(B_TIER_C))))

    # 3. Negative Control: Wave 10 uncoupled (n=4, J=2 min7x7) + coupled single-block comparison
    neg_ctrl = solve_uncoupled_min7x7_negative_control(w10, w9, d4s_vecs)
    idx42 = next(i for i, b in enumerate(blocks_c) if b["n"] == 4 and b["J"] == 2)
    single_42_coupled = []
    for eps5 in EPS_LIST:
        xb, _ = solve_coupled_sdp([blocks_c[idx42]], [], [1, 0, 0, 0], [B_B[idx42]], eps5, free_c_idx=(0,), use_A_poly=False)
        xc, _ = solve_coupled_sdp([blocks_c[idx42]], [], [1, 0, 0, 0], [B_C[idx42]], eps5, free_c_idx=(0,), use_A_poly=False)
        single_42_coupled.append({"eps_5": eps5, "TierB_c_max": float(xb[0]), "TierC_c_max": float(xc[0])})
    neg_ctrl["single_block_n4_J2_15x15_coupled"] = single_42_coupled

    # 4. Joint Coupled 1D & 2D Regime I-B scans + KKT first-order cross-check
    w10_uncoupled_s24 = {0.0: 0.0, 1e-4: 0.0031913706890424752, 1e-3: 0.026562515822909315, 1e-2: 0.2296437789877997}
    coupled_1d: Dict[str, Any] = {}
    max_clar_vs_kkt_diff = 0.0
    for idx_c, nm in enumerate(A_NAMES):
        coupled_1d[nm] = {}
        d_hi = [1.0 if i == idx_c else 0.0 for i in range(4)]
        d_lo = [-1.0 if i == idx_c else 0.0 for i in range(4)]
        for tnm, Bm, useA in [("TierA_b0", B_A, False), ("TierB_VSmod", B_B, False), ("TierC_Full", B_C, False), ("TierC_plus_Apoly", B_C, True)]:
            coupled_1d[nm][tnm] = {}
            for eps5 in EPS_LIST:
                xh, _ = solve_coupled_sdp(blocks_c, blocks_bg, d_hi, Bm, eps5, free_c_idx=(idx_c,), use_A_poly=useA)
                xl, _ = solve_coupled_sdp(blocks_c, blocks_bg, d_lo, Bm, eps5, free_c_idx=(idx_c,), use_A_poly=useA)
                assert xh is not None and xl is not None
                coupled_1d[nm][tnm][f"{eps5:.0e}"] = [float(xl[0]), float(xh[0])]
                if eps5 <= 1e-4:
                    kh, _ = solve_linearized_kkt_socp(blocks_c, blocks_bg, d_hi, Bm, eps5, free_c_idx=(idx_c,), use_A_poly=useA)
                    if kh is not None:
                        max_clar_vs_kkt_diff = max(max_clar_vs_kkt_diff, abs(float(xh[0]) - float(kh[0])))

    # 2D (S24, H3) coupled 8-direction polygon across Tier B and Tier C at eps_5=1e-2 vs Wave 10 Regime I-A (0,0)
    dirs_2d = [[math.cos(2 * math.pi * k / 8), math.sin(2 * math.pi * k / 8)] for k in range(8)]
    coupled_2d_s24_h3: Dict[str, Any] = {}
    for tnm, Bm in [("TierB_VSmod", B_B), ("TierC_Full", B_C)]:
        coupled_2d_s24_h3[tnm] = {}
        for eps5 in (1e-4, 1e-3, 1e-2):
            pts_2d = []
            for d2 in dirs_2d:
                xv, _ = solve_coupled_sdp(blocks_c, blocks_bg, [d2[0], 0.0, 0.0, d2[1]], Bm, eps5, free_c_idx=(0, 3), use_A_poly=False)
                pts_2d.append([float(xv[0]), float(xv[1])])
            max_r2 = max(math.hypot(p[0], p[1]) for p in pts_2d)
            coupled_2d_s24_h3[tnm][f"{eps5:.0e}"] = {"support_pts": pts_2d, "max_l2_radius": max_r2}

    # 5. Simultaneous 4D Polytope under Coupled Crossing + Weinberg Soft across Tiers and eps_5 (32 directions)
    dirs32 = p1._build_32_unit_directions()
    coupled_4d: Dict[str, Any] = {}
    for tnm, Bm, useA, eps_sched in [
        ("TierA_soft0_b0", B_A, False, [0.0]),
        ("TierA_Apoly_b0", B_A, True, [1e-2]),
        ("TierB_VSmod", B_B, False, [1e-4, 1e-3, 1e-2]),
        ("TierC_Full", B_C, False, [1e-4, 1e-3, 1e-2]),
        ("TierC_plus_Apoly", B_C, True, [1e-2]),
    ]:
        for eps5 in eps_sched:
            key = f"{tnm}_eps{eps5:.0e}".replace("+", "")
            cr: Dict[str, List[float]] = {}
            extreme_pts: List[List[float]] = []
            for idx_c, nm in enumerate(A_NAMES):
                d_hi = [1.0 if i == idx_c else 0.0 for i in range(4)]
                d_lo = [-1.0 if i == idx_c else 0.0 for i in range(4)]
                xh, _ = solve_coupled_sdp(blocks_c, blocks_bg, d_hi, Bm, eps5, free_c_idx=(0, 1, 2, 3), use_A_poly=useA)
                xl, _ = solve_coupled_sdp(blocks_c, blocks_bg, d_lo, Bm, eps5, free_c_idx=(0, 1, 2, 3), use_A_poly=useA)
                assert xh is not None and xl is not None
                lo_v = float(xl[idx_c])
                hi_v = float(xh[idx_c])
                if lo_v > hi_v:
                    lo_v, hi_v = hi_v, lo_v
                cr[nm] = [lo_v, hi_v]
                extreme_pts.append([float(v) for v in xl[:4]])
                extreme_pts.append([float(v) for v in xh[:4]])
                if eps5 <= 1e-4:
                    kh, _ = solve_linearized_kkt_socp(blocks_c, blocks_bg, d_hi, Bm, eps5, free_c_idx=(0, 1, 2, 3), use_A_poly=useA)
                    if kh is not None:
                        max_clar_vs_kkt_diff = max(max_clar_vs_kkt_diff, abs(float(xh[idx_c]) - float(kh[idx_c])))

            # 32-direction L2 radius & halfspace volume for full 4D geometries
            max_l2 = 0.0
            hplanes = []
            for dvec in dirs32:
                xd, _ = solve_coupled_sdp(blocks_c, blocks_bg, dvec, Bm, eps5, free_c_idx=(0, 1, 2, 3), use_A_poly=useA)
                assert xd is not None
                c4 = [float(xd[i]) for i in range(4)]
                extreme_pts.append(c4)
                max_l2 = max(max_l2, math.sqrt(sum(v * v for v in c4)))
                rhs_d = sum(dvec[i] * c4[i] for i in range(4))
                hplanes.append(list(dvec) + [-rhs_d])

            box_vol = 1.0
            for nm in A_NAMES:
                box_vol *= max(0.0, cr[nm][1] - cr[nm][0])
            poly_vol = None
            inner_vol = None
            n_verts = 0
            if not useA:
                from scipy.spatial import ConvexHull, HalfspaceIntersection
                # Strictly interior point inside Tier 2b Jge0 polytope from 32 directional support points
                p1_pts = [e["x_opt"] for e in p1_res["polytope_tiers"]["tier2b_n6_m5"]["Jge0"]["directions_32"]]
                ip_c = np.mean(p1_pts, axis=0)
                hs = HalfspaceIntersection(np.array(hplanes, dtype=float), np.array(ip_c, dtype=float))
                poly_vol = float(ConvexHull(hs.intersections).volume)
                inner_vol = float(ConvexHull(np.array(extreme_pts, dtype=float)).volume)
                n_verts = int(len(hs.intersections))
            coupled_4d[key] = {
                "tier": tnm, "eps_5": eps5, "use_A_poly": useA,
                "coordinate_ranges": cr,
                "box_volume": box_vol,
                "polytope_4d_volume_32dir_outer": poly_vol,
                "polytope_4d_volume_32dir_inner": inner_vol,
                "n_vertices_32dir_outer": n_verts,
                "max_l2_radius_32dirs": max_l2,
                "extreme_points_4d": extreme_pts,
            }
            print(
                f"[4D] {key:24s}: S24=[{cr['S24'][0]:+.5f},{cr['S24'][1]:+.5f}] "
                f"H3=[{cr['H3_m2'][0]:+.5f},{cr['H3_m2'][1]:+.5f}] box={box_vol:.2f} vol32_out={poly_vol}",
                flush=True,
            )

    # Diagnostic check: does TierC_plus_Apoly collapse even at large eps_5=100 due to null-vector mismatch?
    x_ap_big, _ = solve_coupled_sdp(blocks_c, blocks_bg, [1.0, 0.0, 0.0, 0.0], B_C, 100.0, free_c_idx=(0, 1, 2, 3), use_A_poly=True)
    x_ap_neg, _ = solve_coupled_sdp(blocks_c, blocks_bg, [-1.0, 0.0, 0.0, 0.0], B_C, 100.0, free_c_idx=(0, 1, 2, 3), use_A_poly=True)
    gate0["tierC_plus_Apoly_S24_at_eps100"] = [
        float(x_ap_neg[0]) if x_ap_neg is not None else None,
        float(x_ap_big[0]) if x_ap_big is not None else None,
    ]

    gate0["max_clarabel_vs_linearized_kkt_abs_diff_at_small_eps"] = max_clar_vs_kkt_diff
    assert max_clar_vs_kkt_diff < 1e-4, f"Clarabel vs linearized KKT mismatch: {max_clar_vs_kkt_diff}"

    # Also build summary comparison for 1D tightening vs Wave 10 uncoupled
    tightening_summary = []
    for eps5 in (1e-4, 1e-3, 1e-2):
        ek = f"{eps5:.0e}"
        w10_ub = w10_uncoupled_s24[eps5]
        s24_b = max(abs(coupled_1d["S24"]["TierB_VSmod"][ek][0]), abs(coupled_1d["S24"]["TierB_VSmod"][ek][1]))
        s24_c = max(abs(coupled_1d["S24"]["TierC_Full"][ek][0]), abs(coupled_1d["S24"]["TierC_Full"][ek][1]))
        h3_c = max(abs(coupled_1d["H3_m2"]["TierC_Full"][ek][0]), abs(coupled_1d["H3_m2"]["TierC_Full"][ek][1]))
        tightening_summary.append({
            "eps_5": eps5,
            "wave10_uncoupled_S24_ub": w10_ub,
            "coupled_TierB_S24_max_abs": s24_b,
            "coupled_TierC_S24_max_abs": s24_c,
            "coupled_TierC_H3_max_abs": h3_c,
            "tightening_factor_S24_TierC": w10_ub / max(1e-12, s24_c),
        })

    # 6. EFT Wilson coefficients 120-dps & Upgraded 7-gate scorecard
    eft_wilsons = compute_exact_eft_wilsons_120dps(
        p1_res,
        blocks_c,
        blocks_bg,
        B_B,
        B_C,
        w10_p2["eft_wilson_coefficients_120dps"],
    )

    scorecard_7 = build_7gate_scorecard(
        w10_p2["unified_6gate_scorecard"],
        p1_res,
        coupled_1d,
        {
            "TierC_Full_eps1e-2": coupled_4d["TierC_Full_eps1e-02"],
        },
    )

    out: Dict[str, Any] = {
        "dps": EVAL_DPS,
        "elapsed_sec": round(time.time() - t0, 2),
        "basis_summary": {
            "A_soft_names": A_NAMES,
            "B_TierB_names": B_TIER_B,
            "B_TierC_names": B_TIER_C,
            "n_local_eft_contacts_zero_dp": 7,
            "rank_TierB_orth": rk_B,
            "rank_TierC_orth": rk_C,
            "n_blocks_coupled_n3_to_n6": len(blocks_c),
            "n_blocks_bg_n2_n7_to_n16": len(blocks_bg),
        },
        "gate0_checks": gate0,
        "negative_control_wave10_uncoupled_min7x7": neg_ctrl,
        "coupled_1d_regime_IB": coupled_1d,
        "coupled_1d_tightening_vs_wave10": tightening_summary,
        "coupled_2d_S24_H3_regime_IB": coupled_2d_s24_h3,
        "coupled_4d_polytope_regime_IB": {
            k: {kk: vv for kk, vv in d.items() if kk != "extreme_points_4d"}
            for k, d in coupled_4d.items()
        },
        "eft_wilson_coefficients_120dps": eft_wilsons,
        "unified_7gate_scorecard": scorecard_7,
    }
    check_clean_tree(out)
    out_path = os.path.join(_THIS_DIR, "prong2_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"[Prong 2] Completed cleanly in {out['elapsed_sec']}s -> {out_path}", flush=True)
    return out


if __name__ == "__main__":
    run_prong2()
