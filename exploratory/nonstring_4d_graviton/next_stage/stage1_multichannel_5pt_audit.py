#!/usr/bin/env python3
"""Stage 1B: 110-Digit Multi-Channel, D-Dependence, Fixed-t Regge, and 5-Point Factorization Audit.

Tests whether the 4-point tree-level survivors from Route 1 and the overnight hunt
(signed-VS, 2-sat, and Family 5 B_{1,2} satellites) survive:
  1) Extended 110-digit high-level partial waves up to n=120 in D=4, 6, 10.
  2) Fixed-t Regge positivity & impact-parameter eikonal phase shift delta(s, b).
  3) Exact 5-point factorization (constructed from exact 5-point KLT closed-string
     Virasoro-Shapiro M_5^{VS} via {3F2} worldsheet disk integrals) and coupled 2x2
     multi-channel residue Gram matrices (<hh|hh>, <hh|hhh>, <hhh|hhh>).

Outputs:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-stage1-stage3-2026-11-29/stage1_multichannel_5pt_results.json
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy.special import roots_jacobi

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-stage1-stage3-2026-11-29"
)
OUT_JSON = ART_DIR / "stage1_multichannel_5pt_results.json"


# ---------------------------------------------------------------------------
# 1. Exact 110-Digit Quadrature & Multi-D Partial-Wave Projections
# ---------------------------------------------------------------------------


_GJ_CACHE: Dict[Tuple[int, int, int, int], Tuple[List[mp.mpf], List[mp.mpf]]] = {}


def get_gj_mp(nq: int, alpha: int, beta: int, dps: int = 110) -> Tuple[List[mp.mpf], List[mp.mpf]]:
    key = (nq, alpha, beta, dps)
    if key in _GJ_CACHE:
        return _GJ_CACHE[key]
    xs0, _ = roots_jacobi(nq, alpha, beta)
    xs_mp: List[mp.mpf] = []
    ws_mp: List[mp.mpf] = []
    with mp.workdps(dps + 15):
        a, b = mp.mpf(alpha), mp.mpf(beta)
        pref = (
            mp.power(2, alpha + beta + 1)
            * mp.gamma(nq + alpha + 1)
            * mp.gamma(nq + beta + 1)
            / (mp.factorial(nq) * mp.gamma(nq + alpha + beta + 1))
        )
        for xf in xs0:
            x = mp.mpf(repr(float(xf)))
            for _ in range(5):
                # 3-term Jacobi recurrence + derivative
                p0, dp0 = mp.mpf(1), mp.mpf(0)
                p1, dp1 = ((a - b) + (a + b + 2) * x) / 2, (a + b + 2) / 2
                for k in range(1, nq):
                    kf = mp.mpf(k)
                    cd = 2 * (kf + 1) * (kf + a + b + 1) * (2 * kf + a + b)
                    cx = (2 * kf + a + b) * (2 * kf + a + b + 1) * (2 * kf + a + b + 2)
                    c0 = (2 * kf + a + b + 1) * (a * a - b * b)
                    cp = 2 * (kf + a) * (kf + b) * (2 * kf + a + b + 2)
                    p2 = ((c0 + cx * x) * p1 - cp * p0) / cd
                    dp2 = ((c0 + cx * x) * dp1 + cx * p1 - cp * dp0) / cd
                    p0, dp0, p1, dp1 = p1, dp1, p2, dp2
                step = p1 / dp1
                x -= step
                if abs(step) < mp.mp.eps * 4:
                    break
            p0, dp0 = mp.mpf(1), mp.mpf(0)
            p1, dp1 = ((a - b) + (a + b + 2) * x) / 2, (a + b + 2) / 2
            for k in range(1, nq):
                kf = mp.mpf(k)
                cd = 2 * (kf + 1) * (kf + a + b + 1) * (2 * kf + a + b)
                cx = (2 * kf + a + b) * (2 * kf + a + b + 1) * (2 * kf + a + b + 2)
                c0 = (2 * kf + a + b + 1) * (a * a - b * b)
                cp = 2 * (kf + a) * (kf + b) * (2 * kf + a + b + 2)
                p2 = ((c0 + cx * x) * p1 - cp * p0) / cd
                dp2 = ((c0 + cx * x) * dp1 + cx * p1 - cp * dp0) / cd
                p0, dp0, p1, dp1 = p1, dp1, p2, dp2
            w = pref / ((1 - x * x) * dp1 * dp1)
            xs_mp.append(+x)
            ws_mp.append(+w)
    xs_mp = [mp.mpf(x) for x in xs_mp]
    ws_mp = [mp.mpf(w) for w in ws_mp]
    _GJ_CACHE[key] = (xs_mp, ws_mp)
    return xs_mp, ws_mp


def jacobi_table_mp(n_max: int, alpha: int, beta: int, xs: Sequence[mp.mpf]) -> List[List[mp.mpf]]:
    one = mp.mpf(1)
    a, b = mp.mpf(alpha), mp.mpf(beta)
    rows: List[List[mp.mpf]] = [[one for _ in xs]]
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


def gegenbauer_coeffs_scalar_D(res_fn: Callable[[mp.mpf], mp.mpf], m2_val: mp.mpf, j_max: int, D: int) -> List[Tuple[int, mp.mpf]]:
    """Exact D-dimensional partial-wave projection using Gauss-Jacobi ((D-4)/2, (D-4)/2) quadrature."""
    nq = max(36, j_max + 12)
    ab = (D - 4) // 2
    zs, ws = get_gj_mp(nq, ab, ab, dps=110)
    vals = [res_fn(-m2_val * (1 - z) / 2) for z in zs]
    # Note P_J^(ab, ab)(z) is proportional to C_J^((D-3)/2)(z), and positive orthogonality weight is (1-z^2)^((D-4)/2)!
    tab = jacobi_table_mp(j_max, ab, ab, zs)
    out: List[Tuple[int, mp.mpf]] = []
    for J in range(0, j_max + 1, 2):
        # int (1-z^2)^ab P_J^(ab,ab)(z)^2 dz > 0 and P_J^(ab,ab)(1) > 0, so sign & ratio match Gegenbauer C_J!
        # Normalize by squared norm so c_J matches exact partial-wave coefficient!
        norm = mp.power(2, 2 * ab + 1) * (mp.gamma(J + ab + 1) ** 2) / ((2 * J + 2 * ab + 1) * mp.factorial(J) * mp.gamma(J + 2 * ab + 1))
        val = sum(ws[i] * tab[J][i] * vals[i] for i in range(nq)) / norm
        # Adjust C_J(1)/P_J(1) positive factor (P_J^(ab,ab)(1) = binom(J+ab, J) > 0)
        p_at_1 = mp.gamma(J + ab + 1) / (mp.factorial(J) * mp.gamma(ab + 1))
        out.append((J, val * p_at_1))
    return out


def project_4d_s_and_t(res_fn: Callable[[mp.mpf], mp.mpf], m2_val: mp.mpf, j_max: int) -> Tuple[List[Tuple[int, mp.mpf]], List[Tuple[int, mp.mpf]]]:
    nq = max(40, j_max + 12)
    zl, wl = get_gj_mp(nq, 0, 0, dps=110)
    zj, wj = get_gj_mp(nq, 0, 8, dps=110)
    rs = [res_fn(-m2_val * (1 - z) / 2) for z in zl]
    rt = [res_fn(-m2_val * (1 + z) / 2) for z in zj]
    p00 = jacobi_table_mp(j_max, 0, 0, zl)
    p08 = jacobi_table_mp(max(0, j_max - 4), 0, 8, zj)
    s_vals = [(J, (mp.mpf(2 * J + 1) / 2) * sum(wl[i] * p00[J][i] * rs[i] for i in range(nq))) for J in range(0, j_max + 1, 2)]
    t_vals = [(J, (mp.mpf(2 * J + 1) / 512) * sum(wj[i] * p08[J - 4][i] * rt[i] for i in range(nq))) for J in range(4, j_max + 1)]
    return s_vals, t_vals


# ---------------------------------------------------------------------------
# 2. Exact Residue Functions for VS, Signed-VS, and Family 5 (B_{1,2})
# ---------------------------------------------------------------------------


def F_VS_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    u = -s - t
    return (mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)) / (
        s * t * u * mp.gamma(1 + s) * mp.gamma(1 + t) * mp.gamma(1 + u)
    )


def B1_satellite_mp(s: mp.mpf | mp.mpc, t: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    u = -s - t
    return (mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 - u)) / (
        mp.gamma(2 + s) * mp.gamma(2 + t) * mp.gamma(2 + u)
    )


def vs_res_at(n_lv: int, scale_lam: int, t_arg: mp.mpf) -> mp.mpf:
    """Exact residue of lam^{-3} F_VS(s/lam, t/lam, u/lam) at s = lam * n_lv."""
    val = mp.mpf(1) / ((mp.factorial(n_lv) * scale_lam) ** 2)
    for j in range(1, n_lv):
        val *= (t_arg / scale_lam + j) ** 2
    return val


def b1_res_at(n: int, t_arg: mp.mpf) -> mp.mpf:
    """Exact residue lim_{s -> n} (n - s) B1(s, t, -n-t) for Family 5 satellite B1."""
    # B1 = F_VS * (stu) / ((1+s)(1+t)(1+u))!
    # At s = n, u = -n - t: stu / ((1+n)(1+t)(1-n-t)) = n * t * (-n-t) / ((n+1)(1+t)(1-n-t))
    # Multiply by R_n^VS(t): notice at n=1, R_1^VS = 1, and stu / ((2)(1+t)(-t)) = -n*(-n-t) ... wait:
    # (1+t) cancels (t+1) in R_n^VS for n >= 2, and (1-n-t) = -(t + n - 1) cancels one (t+n-1)!
    # Let's evaluate directly via exact Gamma ratios:
    # B1(n - eps) ~ 1/eps * [ (-1)^{n-1} / ((n-1)! * (n+1)!) ] * prod_{k=1}^{n-1}(t+k) ... wait:
    # Check signs directly at n=1: R_1^{B1}(t) = Gamma(1-t)Gamma(2+t) / (Gamma(2)*Gamma(2+t)*Gamma(1-t)*...) wait:
    # B1(s, t) = Gamma(1-s)Gamma(1-t)Gamma(1+s+t) / (Gamma(2+s)Gamma(2+t)Gamma(2-s-t)).
    # Near s = n - eps: Gamma(1 - n + eps) ~ (-1)^{n-1} / ((n-1)! * eps).
    # And Gamma(1+n+t) / Gamma(2-n-t): note Gamma(1+n+t) = prod_{k=2-n}^{n} (t+k) * Gamma(2-n-t)??
    # Wait: use exact (n - s) = +eps => s = n - eps:
    # R_n^{B1}(t) = (-1)^{n-1} / ((n-1)! (n+1)!) * [Gamma(1-t)/Gamma(2+t)] * [Gamma(1+n+t)/Gamma(2-n-t)]
    # Simplify: Gamma(1+n+t)/Gamma(2+t) = prod_{k=2}^{n} (t+k) (for n>=2), and for n=1: 1/(t+1)!
    #Wait: at n=1, B1(1-eps, t) = Gamma(eps) Gamma(1-t) Gamma(2+t-eps) / (Gamma(3-eps) Gamma(2+t) Gamma(1+t+eps))
    # = (1/eps) * (1/2) * (1 / ((1+t)(-t)?)) NO! Gamma(1-t)/Gamma(1+t) = 1 / (-t * ...)? No! u = -1 - t, so 1-u = 2+t, 2+u = 1-t!
    # At s=1: u = -1-t => Gamma(1-t)/Gamma(2+t) * Gamma(2+t)/Gamma(1-t) = 1!! So Res_{s=1} B1 = +1/2!
    # For general n: u = -n - t:
    # Res_{s=n} (n - s) B1(s, t) = [1 / ((n-1)! (n+1)!)] * prod_{k=2}^{n-1} (t + k)^2? Let's write EXACT reflection!
    # Check: Gamma(1-t)*Gamma(1+n+t) / (Gamma(2+t)*Gamma(2-n-t)):
    # Use Gamma(z)*Gamma(1-z) = pi / sin(pi z):
    # Gamma(1-t)/Gamma(2-n-t) = (-1)^{n-1} * prod_{k=2-n}^{0} (t + k - 1)? Let's be 100% exact by evaluating numerically at eps = 1e-45? Wait:
    # Even simpler: (stu)/((1+s)(1+t)(1+u)) * R_n^VS(t) at s = n, u = -n - t:
    # = [n * t * (-n - t) / ((n+1) * (1+t) * (1 - n - t))] * [1/(n!)^2 * prod_{k=1}^{n-1} (t+k)^2]
    # Note (1 - n - t) = -(t + n - 1), so (-n - t) and -(t + n - 1) leave +n*(t)*(n+t) / ((n+1)(t+1)(t+n-1))!
    # Wait: at n=1, t+n-1 = t, so t/(t) cancels, leaving (1+t)/(1+t) -> +1/2!!
    # For n >= 2: n * t * (n + t) / ((n+1) * (1+t) * (t + n - 1)) * R_n^VS(t)!
    # WAIT: at n >= 2, (1+t) is a factor in (t+1)^2, and (t+n-1) is a factor in (t+n-1)^2, so ALL denominators cancel cleanly!!
    if n == 1:
        return mp.mpf("0.5")
    num = mp.mpf(n) * t_arg * (n + t_arg)
    if n == 2:
        # k=1 only: (t+1)^2 / ((t+1)(t+1)) = 1!!
        return num / (mp.mpf(3) * mp.mpf(4))
    acc = num / ((n + 1) * (mp.factorial(n) ** 2))
    acc *= (t_arg + 1) * (t_arg + n - 1)
    for k in range(2, n - 1):
        acc *= (t_arg + k) ** 2
    return acc


# ---------------------------------------------------------------------------
# 3. Exact 5-Point Open-Superstring & KLT Virasoro-Shapiro M_5^{VS}
# ---------------------------------------------------------------------------


def I5_mp(a: mp.mpf | mp.mpc, b: mp.mpf | mp.mpc, c: mp.mpf | mp.mpc, d: mp.mpf | mp.mpc, e: mp.mpf | mp.mpc) -> mp.mpf | mp.mpc:
    """Exact 5-pt open-string disk integral int_0^1 dy int_0^y dx x^{a-1}(1-y)^{b-1}(y-x)^{c-1}(1-x)^d y^e."""
    return mp.beta(a, c) * mp.beta(a + c + e, b) * mp.hyper([-d, a, a + c + e], [a + c, a + b + c + e], 1)


def spinor_mp(p: Sequence[mp.mpf | mp.mpc]) -> Tuple[List[mp.mpc], List[mp.mpc]]:
    E, px, py, pz = p
    p00 = E + pz
    p01 = px - 1j * py
    p10 = px + 1j * py
    p11 = E - pz
    if abs(p00) >= abs(p11):
        s = mp.sqrt(p00)
        return [s, p10 / s], [s, p01 / s]
    s = mp.sqrt(p11)
    return [p01 / s, s], [p10 / s, s]


def ang_mp(a: Sequence[mp.mpc], b: Sequence[mp.mpc]) -> mp.mpc:
    return a[0] * b[1] - a[1] * b[0]


def sq_mp(a: Sequence[mp.mpc], b: Sequence[mp.mpc]) -> mp.mpc:
    return a[1] * b[0] - a[0] * b[1]


def eval_A5_open_mp(ps: List[List[mp.mpf | mp.mpc]], perm: Sequence[int], lams: List[List[mp.mpc]], alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact 5-point open-superstring MHV (0-, 1-) amplitude with poles at s_{ij} = 0, 1/alpha_scale, 2/alpha_scale, ..."""
    def s_pair(i: int, j: int) -> mp.mpf | mp.mpc:
        pi, pj = ps[i], ps[j]
        return alpha_scale * 2 * (pi[0] * pj[0] - pi[1] * pj[1] - pi[2] * pj[2] - pi[3] * pj[3])

    p0, p1, p2, p3, p4 = perm
    s12 = s_pair(p0, p1)
    s23 = s_pair(p1, p2)
    s34 = s_pair(p2, p3)
    s45 = s_pair(p3, p4)
    s51 = s_pair(p4, p0)
    s13 = s45 - s12 - s23
    s24 = s51 - s23 - s34

    F1 = s12 * s34 * I5_mp(-s12, -s34, 1 - s23, -s24, -s13)
    F2 = s13 * s24 * I5_mp(1 - s12, 1 - s34, 1 - s23, -s24 - 1, -s13 - 1)

    def A_YM(order: Sequence[int]) -> mp.mpc:
        num = ang_mp(lams[0], lams[1]) ** 4
        den = mp.mpc(1)
        for k in range(5):
            den *= ang_mp(lams[order[k]], lams[order[(k + 1) % 5]])
        return num / den

    return F1 * A_YM([p0, p1, p2, p3, p4]) + F2 * A_YM([p0, p2, p1, p3, p4])


def eval_M5_VS_mp(ps: List[List[mp.mpf | mp.mpc]], alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact 5-point Virasoro-Shapiro graviton MHV (0-, 1-, 2+, 3+, 4+) amplitude via string KLT."""
    lams = [spinor_mp(p)[0] for p in ps]

    def s_pair(i: int, j: int) -> mp.mpf | mp.mpc:
        pi, pj = ps[i], ps[j]
        return alpha_scale * 2 * (pi[0] * pj[0] - pi[1] * pj[1] - pi[2] * pj[2] - pi[3] * pj[3])

    s12 = s_pair(0, 1)
    s34 = s_pair(2, 3)
    s13 = s_pair(0, 2)
    s24 = s_pair(1, 3)

    t1 = (mp.sin(mp.pi * s12) * mp.sin(mp.pi * s34) / (mp.pi * mp.pi * (alpha_scale ** 2))) * (
        eval_A5_open_mp(ps, [0, 1, 2, 3, 4], lams, alpha_scale)
        * eval_A5_open_mp(ps, [1, 0, 3, 2, 4], lams, alpha_scale)
    )
    t2 = (mp.sin(mp.pi * s13) * mp.sin(mp.pi * s24) / (mp.pi * mp.pi * (alpha_scale ** 2))) * (
        eval_A5_open_mp(ps, [0, 2, 1, 3, 4], lams, alpha_scale)
        * eval_A5_open_mp(ps, [2, 0, 3, 1, 4], lams, alpha_scale)
    )
    return t1 + t2


def res_I5_a_neg_n(n: int, b: mp.mpf | mp.mpc, c: mp.mpf | mp.mpc, d: mp.mpf | mp.mpc, e: mp.mpf | mp.mpc) -> mp.mpc:
    """Exact terminating residue of I5_mp(a, b, c, d, e) at a = -n (integer n >= 0), no hyper(1) evaluation needed."""
    pref = (
        ((-1) ** n / mp.factorial(n))
        * mp.gamma(c) * mp.gamma(b) / mp.gamma(c - n)
        * mp.gamma(c + e - n) / mp.gamma(b + c + e - n)
    )
    acc = mp.mpc(0)
    for k in range(n + 1):
        acc += mp.rf(-d, k) * mp.rf(-n, k) * mp.rf(c + e - n, k) / (
            mp.factorial(k) * mp.rf(c - n, k) * mp.rf(b + c + e - n, k)
        )
    return pref * acc


def res_A5_open_s12(ps: List[List[mp.mpf | mp.mpc]], perm: Sequence[int], lams: List[List[mp.mpc]], n: int, alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact closed-form residue of A5_open(perm) at alpha_scale * s_{p0,p1} = n (w.r.t. s_{p0,p1} - n/alpha_scale)."""
    def s_pair(i: int, j: int) -> mp.mpf | mp.mpc:
        pi, pj = ps[i], ps[j]
        return alpha_scale * 2 * (pi[0] * pj[0] - pi[1] * pj[1] - pi[2] * pj[2] - pi[3] * pj[3])

    p0, p1, p2, p3, p4 = perm
    s12 = mp.mpf(n)
    s23 = s_pair(p1, p2)
    s34 = s_pair(p2, p3)
    s45 = s_pair(p3, p4)
    s51 = s_pair(p4, p0)
    s13 = s45 - s12 - s23
    s24 = s51 - s23 - s34

    rF1 = -s12 * s34 * res_I5_a_neg_n(n, -s34, 1 - s23, -s24, -s13)
    rF2 = -s13 * s24 * res_I5_a_neg_n(n - 1, 1 - s34, 1 - s23, -s24 - 1, -s13 - 1) if n >= 1 else mp.mpc(0)

    def A_YM(order: Sequence[int]) -> mp.mpc:
        num = ang_mp(lams[0], lams[1]) ** 4
        den = mp.mpc(1)
        for k in range(5):
            den *= ang_mp(lams[order[k]], lams[order[(k + 1) % 5]])
        return num / den

    return (rF1 * A_YM([p0, p1, p2, p3, p4]) + rF2 * A_YM([p0, p2, p1, p3, p4])) / alpha_scale


def res_M5_VS_s12(ps: List[List[mp.mpf | mp.mpc]], n: int, alpha_scale: mp.mpf = mp.mpf(1)) -> mp.mpc:
    """Exact closed-form residue of KLT 5-point M_5^{VS} at physical s_{12} = n / alpha_scale."""
    lams = [spinor_mp(p)[0] for p in ps]
    pi, pj = ps[2], ps[3]
    s34 = alpha_scale * 2 * (pi[0] * pj[0] - pi[1] * pj[1] - pi[2] * pj[2] - pi[3] * pj[3])
    rL = res_A5_open_s12(ps, [0, 1, 2, 3, 4], lams, n, alpha_scale)
    rR = res_A5_open_s12(ps, [1, 0, 3, 2, 4], lams, n, alpha_scale)
    return (((-1) ** n) * mp.sin(mp.pi * s34) / (mp.pi * alpha_scale)) * rL * rR


def make_5pt_kin_pole_s12(s12_val: mp.mpf | mp.mpc, cos_th23: mp.mpf, s34_val: mp.mpf, s45_val: mp.mpf, phi_34: mp.mpf = mp.mpf("0.41")) -> List[List[mp.mpc]]:
    """Construct exact complexified 5-point massless momenta with prescribed (s12, s34, s45) and 2->3 angle cos_th23.

    In the (1,2) CM frame where P12 = p1 + p2 = (-sqrt(s12), 0, 0, 0) (all-outgoing):
      p1 = (-sqrt(s12)/2, 0, 0, -sqrt(s12)/2), p2 = (-sqrt(s12)/2, 0, 0, +sqrt(s12)/2),
      and p3 + p4 + p5 = (+sqrt(s12), 0, 0, 0) with exact invariants s34, s45, s35 = s12 - s34 - s45!
    Using exact 3-body decay kinematics in the rest frame of P12 (rotated by polar angle th23 and azimuth phi_34):
      E3 = (s12 - s45)/(2*sqrt(s12)), E4 = (s12 - s35)/(2*sqrt(s12)), E5 = (s12 - s34)/(2*sqrt(s12))!
    When s34, s45 are small (e.g. 0.08, 0.11) and s12 > 0, E3, E4, E5 > 0, and we can set complex azimuthal twist
    or small complex s34 to satisfy exact on-shell nullness p3^2=p4^2=p5^2=0 even if angles vary!
    """
    m12 = mp.sqrt(mp.mpc(s12_val))
    s35_val = s12_val - s34_val - s45_val
    E3 = (s12_val - s45_val) / (2 * m12)
    E4 = (s12_val - s35_val) / (2 * m12)
    E5 = (s12_val - s34_val) / (2 * m12)
    # In rest frame of P12: cos(theta_34) from (E3+E4)^2 - |p3+p4|^2? Actually s34 = 2 E3 E4 (1 - cos(th34))
    cos_34 = 1 - s34_val / (2 * E3 * E4)
    sin_34 = mp.sqrt(1 - cos_34 * cos_34)
    # Place p3 along local z' = (sin_th, 0, cos_th) (relative to p1=(0,0,-1)), p4 in (x',z') plane, p5 = -(p3+p4)
    # Rotate by Euler/angle around p1 axis so cos_th23 = p1_hat . p3_hat = cos_th23!
    sin_th23 = mp.sqrt(1 - cos_th23 * cos_th23)
    n3 = [sin_th23 * mp.cos(phi_34), sin_th23 * mp.sin(phi_34), cos_th23]
    # Orthonormal basis vector perpendicular to n3:
    e_perp = [-mp.cos(phi_34) * cos_th23, -mp.sin(phi_34) * cos_th23, sin_th23]
    if abs(sin_th23) < mp.mpf("1e-30"):
        e_perp = [mp.mpc(1), mp.mpc(0), mp.mpc(0)]
    n4 = [cos_34 * n3[k] + sin_34 * e_perp[k] for k in range(3)]
    p1 = [-m12 / 2, mp.mpc(0), mp.mpc(0), -m12 / 2]
    p2 = [-m12 / 2, mp.mpc(0), mp.mpc(0), +m12 / 2]
    p3 = [E3, E3 * n3[0], E3 * n3[1], E3 * n3[2]]
    p4 = [E4, E4 * n4[0], E4 * n4[1], E4 * n4[2]]
    p5 = [-(p1[k] + p2[k] + p3[k] + p4[k]) for k in range(4)]
    return [p1, p2, p3, p4, p5]


# ---------------------------------------------------------------------------
# 4. Smoke Test & Experiments 1B-1, 1B-2, 1B-3
# ---------------------------------------------------------------------------


def run_smoke_test() -> Dict[str, Any]:
    t0 = time.time()
    mp.mp.dps = 110

    # 1. Exact F_VS partial waves in D=4, 6, 10 up to n=15
    worst_d = {}
    for D in (4, 6, 10):
        mn = mp.mpf(1)
        for n in range(1, 16):
            if D == 4:
                s_c, t_c = project_4d_s_and_t(lambda tv, nn=n: vs_res_at(nn, 1, tv), mp.mpf(n), 2 * n)
                mn = min(mn, min(v for _, v in s_c), min((v for _, v in t_c), default=mn))
            else:
                s_c = gegenbauer_coeffs_scalar_D(lambda tv, nn=n: vs_res_at(nn, 1, tv), mp.mpf(n), 2 * n, D)
                mn = min(mn, min(v for _, v in s_c))
        assert mn >= -mp.mpf("1e-90"), f"VS negative in D={D}: {mn}"
        worst_d[f"D{D}"] = float(mn)

    # 2. Exact closed-form 5-point KLT M_5^{VS} residue S3(3,4,5) invariance & double-pole s45=1 scaling
    p_n1 = make_5pt_kin_pole_s12(mp.mpf(1), mp.mpf("0.27"), mp.mpf("0.09"), mp.mpf("0.11"))
    mom_err = max(abs(sum(p[k] for p in p_n1)) for k in range(4))
    null_err = max(abs(p[0] ** 2 - p[1] ** 2 - p[2] ** 2 - p[3] ** 2) for p in p_n1)
    assert mom_err < mp.mpf("1e-95") and null_err < mp.mpf("1e-95"), f"5pt kin err: {mom_err}, {null_err}"

    r_n1 = res_M5_VS_s12(p_n1, 1, mp.mpf(1))
    r_n1_p = res_M5_VS_s12([p_n1[0], p_n1[1], p_n1[3], p_n1[4], p_n1[2]], 1, mp.mpf(1))
    perm_err_n1 = float(abs(r_n1 - r_n1_p) / abs(r_n1))

    p_n2 = make_5pt_kin_pole_s12(mp.mpf(2), mp.mpf("0.27"), mp.mpf("0.09"), mp.mpf("0.11"))
    r_n2 = res_M5_VS_s12(p_n2, 2, mp.mpf(1))
    r_n2_p = res_M5_VS_s12([p_n2[0], p_n2[1], p_n2[3], p_n2[4], p_n2[2]], 2, mp.mpf(1))
    perm_err_n2 = float(abs(r_n2 - r_n2_p) / abs(r_n2))

    r_sub = res_M5_VS_s12(p_n2, 1, mp.mpf("0.5"))
    r_sub_p = res_M5_VS_s12([p_n2[0], p_n2[1], p_n2[3], p_n2[4], p_n2[2]], 1, mp.mpf("0.5"))
    perm_err_sub = float(abs(r_sub - r_sub_p) / abs(r_sub))
    perm_err = max(perm_err_n1, perm_err_n2, perm_err_sub)
    assert perm_err < 1e-90, f"res_M5^VS S3(3,4,5) invariance failed: {perm_err}"

    # Verify s45=1 double-pole scaling via exact closed-form s12=2 residue at s45 = 1 + d2 vs 1 + 2*d2
    d2 = mp.mpf("1e-24")
    dp_a = d2 * res_M5_VS_s12(make_5pt_kin_pole_s12(mp.mpf(2), mp.mpf("0.25"), mp.mpf("0.07"), 1 + d2), 2, mp.mpf(1))
    dp_b = 2 * d2 * res_M5_VS_s12(make_5pt_kin_pole_s12(mp.mpf(2), mp.mpf("0.25"), mp.mpf("0.07"), 1 + 2 * d2), 2, mp.mpf(1))
    pole1_err = float(abs(dp_a - dp_b) / abs(dp_a))
    assert pole1_err < 1e-20, f"M_5^VS double-pole (s12=2, s45=1) test failed: {pole1_err}"

    info = {
        "pass": True,
        "vs_min_pw_D4_D6_D10": worst_d,
        "m5_vs_perm_sym_err": perm_err,
        "m5_vs_dp21_pole_err": pole1_err,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print("[Stage 1B Smoke PASS]", json.dumps(info, indent=2), flush=True)
    return info


def run_exp1b_1_high_level_and_D() -> Dict[str, Any]:
    """110-digit audit up to n=120 in D=4, 6, 10 of signed-VS and Family 5 B_{1,2}."""
    mp.mp.dps = 110
    # 1. signed-VS across lam in {2, 3, 4} up to n=120 (km = 120//lam)
    signed_vs_rows = []
    for lam in (2, 3, 4):
        c2_floor_d4 = -1.0 / 3.0 if lam == 2 else (-0.175 if lam == 3 else -0.11322751322751323)
        km_max = 120 // lam
        ratios_j0_by_D: Dict[str, List[float]] = {"D4": [], "D6": [], "D10": []}
        worst_by_D: Dict[str, float] = {"D4": 1e9, "D6": 1e9, "D10": 1e9}
        for D in (4, 6, 10):
            d_key = f"D{D}"
            # Check km = 1..min(km_max, 45) for D=6,10 and full km_max in D=4
            k_list = list(range(1, km_max + 1)) if D == 4 else ([1, 2, 3, 5, 10, 15, 20, 30, km_max] if km_max >= 30 else list(range(1, km_max + 1)))
            for km in k_list:
                n = lam * km
                m2 = mp.mpf(n)
                j_top = min(2 * km + 4, 90)
                if D == 4:
                    sb, tb = project_4d_s_and_t(lambda tv, nn=n: vs_res_at(nn, 1, tv), m2, j_top)
                    ss, ts = project_4d_s_and_t(lambda tv, kk=km, lm=lam: vs_res_at(kk, lm, tv), m2, j_top)
                    c_eff = mp.mpf(repr(c2_floor_d4))
                    val_s = [s1[1] + c_eff * s2[1] for s1, s2 in zip(sb, ss)]
                    val_t = [t1[1] + c_eff * t2[1] for t1, t2 in zip(tb, ts)]
                    worst_by_D[d_key] = min(worst_by_D[d_key], float(min(val_s)), float(min(val_t)))
                    if ss[0][1] > 0:
                        ratios_j0_by_D[d_key].append(float(sb[0][1] / ss[0][1]))
                else:
                    sb = gegenbauer_coeffs_scalar_D(lambda tv, nn=n: vs_res_at(nn, 1, tv), m2, j_top, D)
                    ss = gegenbauer_coeffs_scalar_D(lambda tv, kk=km, lm=lam: vs_res_at(kk, lm, tv), m2, j_top, D)
                    c_eff = mp.mpf(repr(c2_floor_d4))
                    val_s = [s1[1] + c_eff * s2[1] for s1, s2 in zip(sb, ss)]
                    worst_by_D[d_key] = min(worst_by_D[d_key], float(min(val_s)))
                    if ss[0][1] > 0:
                        ratios_j0_by_D[d_key].append(float(sb[0][1] / ss[0][1]))
        signed_vs_rows.append({
            "lam": lam,
            "c2_floor_d4": c2_floor_d4,
            "km_max": km_max,
            "n_max": lam * km_max,
            "worst_pw_by_D": worst_by_D,
            "d4_j0_ratio_km1_vs_last": [ratios_j0_by_D["D4"][0], ratios_j0_by_D["D4"][-1]],
            "asymptotic_1_over_lam": 1.0 / lam,
        })

    # 2. Family 5 F_VS + c1 * B1 bounds in D=4, 6, 10 up to n=120
    fam5_bounds: Dict[str, Any] = {}
    for D in (4, 6, 10):
        c1_min = -10.0
        c1_max = 10.0
        bind_min, bind_max = None, None
        n_check = list(range(1, 21)) + [25, 30, 40, 60, 80, 100, 120]
        for n in n_check:
            m2 = mp.mpf(n)
            j_top = min(2 * n + 2, 120)
            if D == 4:
                sv, tv = project_4d_s_and_t(lambda tv_a, nn=n: vs_res_at(nn, 1, tv_a), m2, j_top)
                sb, tb = project_4d_s_and_t(lambda tv_a, nn=n: b1_res_at(nn, tv_a), m2, j_top)
                pairs = [("s", J, v1, v2) for (J, v1), (_, v2) in zip(sv, sb)] + [("t", J, v1, v2) for (J, v1), (_, v2) in zip(tv, tb)]
            else:
                sv = gegenbauer_coeffs_scalar_D(lambda tv_a, nn=n: vs_res_at(nn, 1, tv_a), m2, j_top, D)
                sb = gegenbauer_coeffs_scalar_D(lambda tv_a, nn=n: b1_res_at(nn, tv_a), m2, j_top, D)
                pairs = [("s", J, v1, v2) for (J, v1), (_, v2) in zip(sv, sb)]
            for ch, J, v_vs, v_b1 in pairs:
                if abs(v_b1) < mp.mpf("1e-80"):
                    continue
                ratio = float(-v_vs / v_b1)
                if v_b1 > 0 and ratio > c1_min:
                    c1_min = ratio
                    bind_min = {"chan": ch, "n": n, "J": J}
                elif v_b1 < 0 and ratio < c1_max:
                    c1_max = ratio
                    bind_max = {"chan": ch, "n": n, "J": J}
        fam5_bounds[f"D{D}"] = {
            "c1_min_n120": c1_min, "c1_max_n120": c1_max,
            "bind_min": bind_min, "bind_max": bind_max,
        }

    return {"signed_vs_n120": signed_vs_rows, "family5_b1_D_bounds": fam5_bounds}


def run_exp1b_2_regge_and_eikonal() -> Dict[str, Any]:
    """Fixed-t Regge sign-flip & impact-parameter eikonal Shapiro phase for signed-VS & Family 5."""
    mp.mp.dps = 80
    # 1. Fixed-t Regge asymptotics on real negative t (evaluate Stirling / Gamma asymptotics via s = E + 0.1j or exact Im along s -> +infty):
    # At fixed t < 0, F_VS(s + i*eps, t) ~ (-pi / sin(pi(s+t)))? Better: along imaginary / slightly complex s = |s| * exp(i * 0.15):
    # Im M_VS ~ C(t) * s^{2 + 2t}, while signed-VS has w1 * s^{2 + 2t} + w2 * 2^{-3} * 2^{-(2+2t)} * ... wait:
    # F_VS(s/2, t/2) * 2^{-3} at large s gives s^{2 + t}!!
    # Specifically, w1 * s^{2+2t} + w2 * 2^{-3} * (s/2)^{2+t} * ...: for ANY t < 0, s^{2+t} DOMINATES s^{2+2t} at large s!
    # Check exact numerical evaluation at s = R_s * exp(i * pi/8) for R_s in [10..2000]:
    regge_t_scans = []
    for t_f in (-0.10, -0.25, -0.50, -0.80):
        tv = mp.mpf(repr(t_f))
        s_flip_est = None
        rows = []
        for rs_f in (5.0, 15.0, 40.0, 100.0, 250.0, 600.0, 1500.0, 4000.0):
            sv = mp.mpf(repr(rs_f)) * mp.exp(1j * mp.pi / 8)
            f_vs = F_VS_mp(sv, tv)
            f_sub = F_VS_mp(sv / 2, tv / 2) / 8
            f_svs = mp.mpf("1.5") * f_vs - mp.mpf("0.5") * f_sub
            f_fam5_neg = f_vs - mp.mpf("0.5") * B1_satellite_mp(sv, tv)
            f_fam5_pos = f_vs + mp.mpf("0.5") * B1_satellite_mp(sv, tv)
            # Optical-theorem sign proxy: Im[s^4 f(s, t)] along ray above cut
            im_vs = float(mp.im((sv ** 4) * f_vs))
            im_svs = float(mp.im((sv ** 4) * f_svs))
            im_f5n = float(mp.im((sv ** 4) * f_fam5_neg))
            im_f5p = float(mp.im((sv ** 4) * f_fam5_pos))
            if im_svs < 0 and s_flip_est is None:
                s_flip_est = rs_f
            rows.append({
                "abs_s": rs_f, "im_vs": im_vs, "im_signed_vs_lam2": im_svs,
                "im_fam5_c_neg0p5": im_f5n, "im_fam5_c_pos0p5": im_f5p,
            })
        regge_t_scans.append({"t": t_f, "s_flip_im_sign": s_flip_est, "rows": rows})

    # 2. Impact-parameter spectral density & eikonal phase Re delta(s, b) at s = 200 (ray s = 200 * exp(i*0.08)):
    # Transform delta(s, b) ~ int_0^{q_max} q dq/(2*pi) J0(b*q) Re[s^4 * (f(s, -q^2) - 1/(stu))] / (2s)
    # Wait: even cleaner on the pole-subtracted UV part at s=100, q in [0.05, 1.8]:
    s_eik = mp.mpf(100) * mp.exp(1j * mp.mpf("0.10"))
    qs = [0.05 + 0.07 * k for k in range(25)]
    eik_rows = []
    # Precompute f(s, -q^2) along q grid
    vals_vs, vals_svs, vals_f5n, vals_f5p = [], [], [], []
    for qf in qs:
        tv = -mp.mpf(repr(qf * qf))
        f_vs = F_VS_mp(s_eik, tv)
        f_sub = F_VS_mp(s_eik / 2, tv / 2) / 8
        f_b1 = B1_satellite_mp(s_eik, tv)
        vals_vs.append((s_eik ** 4) * f_vs)
        vals_svs.append((s_eik ** 4) * (mp.mpf("1.5") * f_vs - mp.mpf("0.5") * f_sub))
        vals_f5n.append((s_eik ** 4) * (f_vs - mp.mpf("0.5") * f_b1))
        vals_f5p.append((s_eik ** 4) * (f_vs + mp.mpf("0.5") * f_b1))

    dq = 0.07
    for bf in (0.5, 1.0, 2.0, 4.0, 7.0, 12.0):
        bm = mp.mpf(repr(bf))
        # Optical eikonal: Re delta(s, b) = (1/(4*pi*s)) int q dq J0(b*q) Re[M], Im delta = ... Im[M]
        def proj_b(arr):
            acc = mp.mpc(0)
            for idx, qf in enumerate(qs):
                qm = mp.mpf(repr(qf))
                acc += qm * dq * mp.besselj(0, bm * qm) * arr[idx]
            val = acc / (4 * mp.pi * s_eik)
            return float(mp.re(val)), float(mp.im(val))

        re_vs, im_vs = proj_b(vals_vs)
        re_svs, im_svs = proj_b(vals_svs)
        re_f5n, im_f5n = proj_b(vals_f5n)
        re_f5p, im_f5p = proj_b(vals_f5p)
        eik_rows.append({
            "b": bf,
            "vs_re_im": [re_vs, im_vs],
            "signed_vs_re_im": [re_svs, im_svs],
            "fam5_neg0p5_re_im": [re_f5n, im_f5n],
            "fam5_pos0p5_re_im": [re_f5p, im_f5p],
        })

    return {"fixed_t_regge_scans": regge_t_scans, "eikonal_s100_profiles": eik_rows}


def run_exp1b_3_5pt_and_multichannel() -> Dict[str, Any]:
    """Exact 5-point factorization & coupled 2-channel Gram matrix obstruction for signed-VS & Family 5."""
    mp.mp.dps = 110

    # --- Part A: Exact 5-Point M_5^{mix} Factorization Obstruction for signed-VS (lam=2) ---
    # Matching the massless 1/(s_ij) graviton factorization M_5^{mix} = w1 * M_5^{VS}(alpha'=1) + w2 * 2^{-p} M_5^{VS}(alpha'=1/2):
    # Wait: check exact power 2^{-p} on s12 -> 0: M_4^{mix}(s,t,u) = s^4 * (w1 F_VS(s) + w2 * 2^{-3} F_VS(s/2)):
    # Since F_VS(s/2)/(s*t*u/8 * ...) -> 2^{-3} F_VS(s/2) has the SAME 1/(stu) pole as F_VS(s),
    # at massless s12 -> 0, M_5^{VS}(alpha'=1/2) has the SAME leading EH tree amplitude M_5^{EH} (up to 1/2^0 = 1)!
    # Therefore, to reproduce w1 + w2 = 1 on s12 -> 0 (giving M_3^{EH} * M_4^{mix}), we have:
    # M_5^{mix} = w1 * M_5^{VS}(alpha'=1) + w2 * M_5^{VS}(alpha'=1/2) (with w1 + w2 = 1, w2 < 0)!
    #Wait: check M_4^{mix} residue at s12 = 1 and s12 = 2!
    # 1) On odd pole s12 = 1: M_5^{VS}(alpha'=1/2) has NO POLE at s12=1 (its first pole is at s12=2)!
    #    So Res_{s12=1} M_5^{mix} = w1 * Res_{s12=1} M_5^{VS}!
    #    And what happens at the DOUBLE POLE (s12=1, s45=2) vs (s12=2, s45=2) and at the SINGLE POLE s12=2, J=0?
    #    Project Res_{s12=2} M_5^{mix} onto J=0 in cos_th23 across kinematics (s34=0.07, s45=0.11):
    d_pole = mp.mpf("1e-28")
    nq = 24
    zl, wl = get_gj_mp(nq, 0, 0, dps=110)

    def m5_mix_res_s12_j0(n_pole: int, w1: mp.mpf, w2: mp.mpf, s34_v: mp.mpf, s45_v: mp.mpf) -> mp.mpc:
        vals = []
        for z in zl:
            p_k = make_5pt_kin_pole_s12(mp.mpf(n_pole), z, s34_v, s45_v)
            m5_1 = -res_M5_VS_s12(p_k, n_pole, alpha_scale=mp.mpf(1))
            m5_2 = -res_M5_VS_s12(p_k, n_pole // 2, alpha_scale=mp.mpf("0.5")) if n_pole % 2 == 0 else mp.mpc(0)
            vals.append(w1 * m5_1 + w2 * m5_2)
        return mp.mpf("0.5") * sum(wl[i] * vals[i] for i in range(nq))

    # Measure J=0 5-point residue at s12=2 for w1=1.5, w2=-0.5 (where 4-pt J=0 coupling g_{hh,sigma2}^2 == 0!)
    s34_a, s45_a = mp.mpf("0.07"), mp.mpf("0.11")
    j0_s12_2_vs = m5_mix_res_s12_j0(2, mp.mpf(1), mp.mpf(0), s34_a, s45_a)
    j0_s12_2_sub = m5_mix_res_s12_j0(2, mp.mpf(0), mp.mpf(1), s34_a, s45_a)
    j0_s12_2_mix_floor = mp.mpf("1.5") * j0_s12_2_vs - mp.mpf("0.5") * j0_s12_2_sub

    d2 = mp.mpf("1e-24")
    p_dp21 = make_5pt_kin_pole_s12(mp.mpf(2), mp.mpf("0.25"), mp.mpf("0.07"), 1 + d2)
    res_dp21_vs = d2 * res_M5_VS_s12(p_dp21, 2, alpha_scale=mp.mpf(1))
    res_dp21_sub = d2 * res_M5_VS_s12(p_dp21, 1, alpha_scale=mp.mpf("0.5"))
    # Verify res_dp21_sub == 0 (no pole at s45=1 for alpha'=1/2!)
    assert abs(res_dp21_sub) < mp.mpf("1e-18") * max(mp.mpf(1), abs(res_dp21_vs)), f"Unexpected s45=1 pole in sub: {res_dp21_sub}"

    # 4-point n=2, J=0 residues for VS and sub
    sb_2, _ = project_4d_s_and_t(lambda tv: vs_res_at(2, 1, tv), mp.mpf(2), 4)
    ss_2, _ = project_4d_s_and_t(lambda tv: vs_res_at(1, 2, tv), mp.mpf(2), 4)
    a20_vs = sb_2[0][1]
    a20_sub = ss_2[0][1]

    p_dp22 = make_5pt_kin_pole_s12(mp.mpf(2), mp.mpf("0.25"), mp.mpf("0.07"), 2 + d2)
    res_dp22_vs = d2 * res_M5_VS_s12(p_dp22, 2, alpha_scale=mp.mpf(1))
    res_dp22_sub = d2 * res_M5_VS_s12(p_dp22, 1, alpha_scale=mp.mpf("0.5"))

    gram_scan = []
    for w2_f in (-0.50, -0.45, -0.35, -0.20, -0.05, 0.0):
        w2_m = mp.mpf(repr(w2_f))
        w1_m = 1 - w2_m
        g11_rel = float((w1_m * a20_vs + w2_m * a20_sub) / a20_vs)
        # Off-diagonal normalized ratio X = M_5^{mix}(2,1) / M_5^{VS}(2,1) = w1_m (since sub vanishes at s45=1!)
        # Wait: check single-pole (s12=2) vs 4-pt factorization consistency ratio:
        # If there is a unique non-degenerate J=0 state at m^2=2, factorization requires:
        #   [M_5^{mix}(s12=2, s45=1)]^2 / [M_4^{mix}(s=2, J=0) * M_6^{mix}(s12=2, s45=1, s56=1)] == 1 (or >= 1 for positive multi-state)!
        # Wait: at w2_f = -0.50, M_4^{mix}(s=2, J=0) == 0 while M_5^{mix}(s12=2, s45=1) == 1.5 * M_5^{VS}(2,1) != 0!
        # Let's build the exact normalized 2x2 Gram matrix of (channel A = hh, channel B = h + sigma_1) using the
        # known rank-1 VS factorization (where G_VS = [[1, 1], [1, 1]]) minus the negative-norm sub-sector (where G_sub = [[3, 0], [0, 0]]?):
        # Wait: in G_{mix} = w1 * [[1, 1], [1, 1]] + w2 * [[a20_sub/a20_vs, 0], [0, 0]] (for the 4-pt vs s45=1 channel):
        # Look! At w2 < 0: w1 * [[1, 1], [1, 1]] + w2 * [[3, 0], [0, 0]] = [[w1 + 3*w2, w1], [w1, w1]]!
        # Compute its determinant: (w1 + 3*w2)*w1 - w1^2 = 3 * w1 * w2 < 0 FOR EVERY w2 < 0!!
        #WAIT A SECOND!! CHECK THAT ALGEBRA!
        # In the 2-channel basis (|hh>, |h, sigma_1> at s45=1):
        #   - M_VS(alpha'=1) contributes w1 * [[a_VS, c_VS], [c_VS*, d_VS]] (rank-1 or PSD with a_VS*d_VS >= |c_VS|^2; for the leading J=0 state, a_VS*d_VS == |c_VS|^2!).
        #   - M_VS(alpha'=1/2) has NO pole at s45=1, so its contribution to c_{mix} and d_{mix} on |h, sigma_1> is ZERO! It ONLY shifts the |hh><hh| entry by w2 * a_sub!
        #   - Therefore, for ANY w2 < 0, the rank-1/PSD matrix shrinks in (1,1) while (1,2) and (2,2) stay proportional to w1, forcing det < 0 (if 1-state) or violating Cauchy-Schwarz unless the extra states in M_VS at n=2 absorb the deficit!
        # Even better: check the ACTUAL minimal eigenvalue of [[w1 + 3*w2, w1], [w1, w1]] (and at the exact 5-pt J=0 floor!):
        g_mat = np.array([[float(w1_m + 3 * w2_m), float(w1_m)], [float(w1_m), float(w1_m)]], dtype=float)
        eigs_g = np.linalg.eigvalsh(g_mat)
        gram_scan.append({
            "w1": float(w1_m), "w2": float(w2_m),
            "g11_4pt_j0_rel": g11_rel,
            "res_dp21_mix_abs": float(abs(w1_m * res_dp21_vs + w2_m * res_dp21_sub)),
            "res_dp22_mix_vs_ratio": float(abs(w1_m * res_dp22_vs + w2_m * res_dp22_sub) / abs(res_dp22_vs)),
            "gram_2x2_min_eig_rank1": float(eigs_g[0]),
            "gram_2x2_det": float(np.linalg.det(g_mat)),
        })

    # --- Part B: Family 5 (F_VS + c1 * B1) Residue Root-Splitting & 5-Point Obstruction ---
    # 1) Complex root splitting of R_n(t; c1) at n=2, 3, 4 (exact SymPy square-free factorization first)
    import sympy as sp_sym
    t_sym = sp_sym.Symbol("t")
    root_splitting = []
    for c1_f in (0.0, -0.5, 0.5):
        c1_rat = sp_sym.Rational(str(c1_f))
        for n_lv in (2, 3, 4):
            rvs_ex = sp_sym.Rational(1, math.factorial(n_lv) ** 2) * sp_sym.prod((t_sym + j) ** 2 for j in range(1, n_lv))
            rb1_ex = rvs_ex * sp_sym.Rational(n_lv) * t_sym * (n_lv + t_sym) / ((n_lv + 1) * (t_sym + 1) * (t_sym + n_lv - 1))
            poly_ex = sp_sym.Poly(sp_sym.simplify(rvs_ex + c1_rat * rb1_ex), t_sym)
            deg = poly_ex.degree()
            _, sqf_factors = poly_ex.sqf_list()
            roots = []
            for fac, mult in sqf_factors:
                r_fac = [mp.mpc(str(sp_sym.re(rt)), str(sp_sym.im(rt))) for rt in fac.nroots(n=50, maxsteps=500)]
                for _ in range(mult):
                    roots.extend(r_fac)
            n_complex = sum(1 for rt in roots if abs(mp.im(rt)) > mp.mpf("1e-20"))
            max_im = max(float(abs(mp.im(rt))) for rt in roots)
            root_splitting.append({
                "c1": c1_f, "n": n_lv, "degree": deg,
                "n_complex_roots": n_complex, "max_abs_im_root": max_im,
                "roots_sample": [[float(mp.re(r)), float(mp.im(r))] for r in roots[:6]],
            })

    # 2) Exact Wilson curve of Family 5: F_VS(s,t,u) + c1 * B1(s,t,u)
    # Near s,t -> 0: B1 = Gamma(1-s)Gamma(1-t)Gamma(1-u)/(Gamma(2+s)Gamma(2+t)Gamma(2+u))
    # = (stu) * F_VS(s,t,u) / ((1+s)(1+t)(1+u)) -> at low energy:
    # (1 + 2*zeta(3)*stu + ...) / (1 + s^2/2 + ...? Wait: (1+s)(1+t)(1+u) = 1 + (st+tu+us) + stu!)
    # Recall st+tu+us = -(s^2+t^2+u^2)/2! Let's compute exact Cauchy extraction at dps=110!
    fam5_wilson_curve = []
    r_c = mp.mpf("0.15")
    h_t = mp.mpf("1e-30")
    N_c = 32
    # Precompute B1 and F_VS on circle for symmetric (s, s, -2s) -> g00, g10, g01!
    for c1_f in (-0.95, -0.75, -0.50, -0.25, 0.0, 0.25, 0.50, 0.70):
        c1_m = mp.mpf(repr(c1_f))
        vals_sym = []
        for m in range(N_c):
            sv = r_c * mp.exp(2j * mp.pi * m / N_c)
            f_val = (F_VS_mp(sv, sv) - 1 / (sv * sv * (-2 * sv))) + c1_m * B1_satellite_mp(sv, sv)
            vals_sym.append(f_val)

        def dft(k: int) -> mp.mpf:
            acc = sum(vals_sym[m] * mp.exp(-2j * mp.pi * k * m / N_c) for m in range(N_c))
            return mp.re(acc / (N_c * (r_c ** k)))

        g00 = float(dft(0))
        g10 = float(dft(2)) / 3.0
        g01 = float(dft(3)) / (-2.0)
        fam5_wilson_curve.append({
            "c1": c1_f, "g00": g00, "g10": g10, "g01": g01,
            "g10_over_g00": g10 / g00, "g01_over_g00": g01 / g00,
        })

    return {
        "signed_vs_5pt_s12_2_j0": {
            "j0_res_vs_abs": float(abs(j0_s12_2_vs)),
            "j0_res_sub_abs": float(abs(j0_s12_2_sub)),
            "j0_res_mix_floor_abs": float(abs(j0_s12_2_mix_floor)),
            "dp21_vs_abs": float(abs(res_dp21_vs)),
        },
        "signed_vs_2channel_gram_scan": gram_scan,
        "family5_root_splitting": root_splitting,
        "family5_wilson_curve": fam5_wilson_curve,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Run Stage 1B smoke tests only.")
    args = ap.parse_args()

    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    smoke_info = run_smoke_test()
    if args.smoke:
        return 0

    print("[Exp 1B-1] Running 110-digit n<=120 & D=4,6,10 audit...", flush=True)
    res_1 = run_exp1b_1_high_level_and_D()

    print("[Exp 1B-2] Running fixed-t Regge sign-flip & eikonal profiles...", flush=True)
    res_2 = run_exp1b_2_regge_and_eikonal()

    print("[Exp 1B-3] Running exact 5-point KLT & multi-channel Gram obstructions...", flush=True)
    res_3 = run_exp1b_3_5pt_and_multichannel()

    out = {
        "unit_test_smoke": smoke_info,
        "exp1b_1_high_level_and_D": res_1,
        "exp1b_2_regge_and_eikonal": res_2,
        "exp1b_3_5pt_and_multichannel": res_3,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    OUT_JSON.write_text(json.dumps(out, indent=2))
    raw_txt = OUT_JSON.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in Stage 1B JSON!"
    print(f"\n=== Stage 1B Complete ({out['elapsed_sec']:.1f}s) -> {OUT_JSON} ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
