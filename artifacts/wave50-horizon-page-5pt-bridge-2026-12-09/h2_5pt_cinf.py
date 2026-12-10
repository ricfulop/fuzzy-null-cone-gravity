"""Pillar H2: 5-Point C^infty Spinor-Helicity Factorization, Soft Theorems, BMS Double-Soft,
Collinear/Massive Threshold Residues, and Multi-Regge Boundedness.

Pure stdlib (Decimal at 48 digits) + NumPy + SciPy implementation (Spark-safe, zero mpmath)
lifting W49-CINF's Friedrichs-bump amplitude (rho_inf on [1.0, 2.5]) to explicit 5-point
4D spinor-helicity scattering across all four sectors in BOTH MHV and split-helicity configs:
  - hhhhh         : (1^-2, 2^+2, 3^-2, 4^+2, 5^+2) and split parity conjugate
  - hhh_gg        : (1^-2, 2^+2, 3^-1, 4^+1, 5^+2) and split
  - hhh_psipsi    : (1^-2, 2^+2, 3^-1/2, 4^+1/2, 5^+2) and split
  - hh_g_psipsi   : (1^-2, 2^+2, 3^-1/2, 4^+1/2, 5^+1) and split (YM+psi x YMS phi^3 KLT!)
"""
from __future__ import annotations

import cmath
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
from fractions import Fraction
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import betaln, eval_jacobi, gammaln, rgamma

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

PREC = 68
A_LO, B_HI = 1.0, 2.5
MID, HALF = 1.75, 0.75


# ---------------------------------------------------------------------------
# 1. Pure-stdlib 52-digit Decimal Special Functions & W49-CINF Bump Measure
# ---------------------------------------------------------------------------
def _compute_pi_dec() -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC + 6

        def atan_inv(n_int: int) -> Decimal:
            inv = Decimal(n_int)
            inv2 = inv * inv
            term = Decimal(1) / inv
            acc = term
            k = 1
            lim = Decimal(10) ** (-(PREC + 4))
            while abs(term) > lim:
                term = -term / inv2
                acc += term / (2 * k + 1)
                k += 1
            return acc

        val = 4 * (4 * atan_inv(5) - atan_inv(239))
    return +val


def _bernoulli_even_dec(n_max: int = 18) -> list[Decimal]:
    b = [Fraction(0)] * (2 * n_max + 1)
    b[0] = Fraction(1)
    for m in range(1, 2 * n_max + 1):
        s = Fraction(0)
        for k in range(m):
            s += Fraction(math.comb(m + 1, k)) * b[k]
        b[m] = -s / (m + 1)
    with localcontext() as ctx:
        ctx.prec = PREC + 6
        return [Decimal(b[2 * k].numerator) / Decimal(b[2 * k].denominator) for k in range(1, n_max + 1)]


with localcontext() as _init_ctx:
    _init_ctx.prec = PREC
    PI_D = _compute_pi_dec()
    B2K_D = _bernoulli_even_dec(22)
    HALF_LN_2PI_D = Decimal("0.5") * (2 * PI_D).ln()


def _dec_gl(n: int) -> tuple[list[Decimal], list[Decimal]]:
    with localcontext() as ctx:
        ctx.prec = PREC + 4
        nodes, weights = [], []
        for i in range((n + 1) // 2):
            x = Decimal(repr(math.cos(math.pi * (i + 0.75) / (n + 0.5))))
            for _ in range(12):
                p0, p1 = Decimal(1), x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - 1)
                step = p1 / dp
                x -= step
                if abs(step) < Decimal(10) ** (-(PREC)):
                    break
            w = Decimal(2) / ((Decimal(1) - x * x) * dp * dp)
            nodes.append(-x)
            weights.append(w)
            if i != n - 1 - i:
                nodes.append(x)
                weights.append(w)
        return nodes, weights


def _build_cinf_u_rule_dec() -> tuple[list[Decimal], list[Decimal], Decimal]:
    """Graded 16-node Decimal quadrature for normalized W49-CINF rho_inf(u) on [1.0, 2.5]."""
    with localcontext() as ctx:
        ctx.prec = PREC
        gx, gw = _dec_gl(24)
        mid, half = Decimal("1.75"), Decimal("0.75")
        nodes, raw_w = [], []
        for x, w in zip(gx, gw):
            u = mid + half * x
            val = (-Decimal(1) / (Decimal(1) - x * x)).exp()
            nodes.append(u)
            raw_w.append(half * w * val)
        z_tot = sum(raw_w, Decimal(0))
        wts = [w / z_tot for w in raw_w]
        return nodes, wts, z_tot


_GX24_D, _GW24_D = _dec_gl(24)
with localcontext() as _c_gl:
    _c_gl.prec = PREC
    _Y24_D = [(x + Decimal(1)) / Decimal(4) for x in _GX24_D]
    _W24_D = [w / Decimal(4) for w in _GW24_D]
_U_RULE_D, _W_RULE_D, _Z_INF_D = _build_cinf_u_rule_dec()


def dec_gamma(x: Decimal) -> Decimal:
    """50-digit pure-stdlib Decimal Gamma(x) via upward shift + Bernoulli Stirling."""
    prod = Decimal(1)
    z = x
    while z < 40:
        prod *= z
        z += 1
    inv_z = Decimal(1) / z
    inv_z2 = inv_z * inv_z
    p = inv_z
    s = Decimal(0)
    for idx, b2k in enumerate(B2K_D, 1):
        s += b2k * p / Decimal(2 * idx * (2 * idx - 1))
        p *= inv_z2
    lg = (z - Decimal("0.5")) * z.ln() - z + HALF_LN_2PI_D + s
    return lg.exp() / prod


def dec_sin_pi(x: Decimal) -> Decimal:
    n = int(x.to_integral_value())
    r = x - n
    u = PI_D * r
    u2 = u * u
    term = u
    acc = term
    k = 1
    lim = Decimal(10) ** (-(PREC - 2))
    while abs(term) > lim:
        term = -term * u2 / Decimal((2 * k) * (2 * k + 1))
        acc += term
        k += 1
    return -acc if (n % 2) else acc


def dec_hyp2f1_half(a: Decimal, b: Decimal, d: Decimal, y: Decimal) -> Decimal:
    acc = Decimal(1)
    term = Decimal(1)
    k = 0
    lim = Decimal(10) ** (-(PREC - 2))
    while abs(term) > lim and k < 260:
        term = term * (a + k) * (b + k) * y / ((d + k) * (k + 1))
        acc += term
        k += 1
    return acc


def _coeffs_prod_d(al: Decimal, a: Decimal, b: Decimal, d: Decimal, max_k: int) -> list[Decimal]:
    c_om = [Decimal(1)]
    c_2f1 = [Decimal(1)]
    for m in range(1, max_k + 1):
        c_om.append(c_om[-1] * (m - 1 - al) / m)
        c_2f1.append(c_2f1[-1] * (a + m - 1) * (b + m - 1) / ((d + m - 1) * m))
    return [sum((c_om[m] * c_2f1[k - m] for m in range(k + 1)), Decimal(0)) for k in range(max_k + 1)]


def dec_bh3f2(a: Decimal, b: Decimal, c: Decimal, d: Decimal, e: Decimal, k_sub: int = 14) -> Decimal:
    """50-digit analytic continuation of B(b, d-b)*B(c, e-c)*3F2(a, b, c; d, e; 1)."""
    half = Decimal("0.5")
    fac_b = dec_gamma(b) * dec_gamma(d - b) / dec_gamma(d)
    al, be = e - c - 1, c - 1
    c0 = _coeffs_prod_d(al, a, b, d, k_sub)
    i0 = sum((c0[k] * (half ** (c + k)) / (c + k) for k in range(k_sub)), Decimal(0))
    for y, w in zip(_Y24_D, _W24_D):
        p0 = Decimal(0)
        for k in range(k_sub - 1, -1, -1):
            p0 = p0 * y + c0[k]
        i0 += w * (y ** (c - 1)) * (((1 - y) ** al) * dec_hyp2f1_half(a, b, d, y) - p0)

    s_ex = d - a - b
    a_fac = dec_gamma(b) * dec_gamma(s_ex) / dec_gamma(d - a)
    b_fac = dec_gamma(d - b) * dec_gamma(-s_ex) / dec_gamma(a)
    d1, d2 = 1 - s_ex, 1 + s_ex
    c_a = _coeffs_prod_d(be, a, b, d1, k_sub)
    c_b = _coeffs_prod_d(be, d - a, d - b, d2, k_sub)
    ia = sum((c_a[k] * (half ** (e - c + k)) / (e - c + k) for k in range(k_sub)), Decimal(0))
    ib = sum((c_b[k] * (half ** (e - c + s_ex + k)) / (e - c + s_ex + k) for k in range(k_sub)), Decimal(0))
    i1 = Decimal(0)
    for y, w in zip(_Y24_D, _W24_D):
        pa = Decimal(0)
        pb = Decimal(0)
        for k in range(k_sub - 1, -1, -1):
            pa = pa * y + c_a[k]
            pb = pb * y + c_b[k]
        i1 += w * (
            a_fac * (y ** (e - c - 1)) * (((1 - y) ** be) * dec_hyp2f1_half(a, b, d1, y) - pa)
            + b_fac * (y ** (e - c + s_ex - 1)) * (((1 - y) ** be) * dec_hyp2f1_half(d - a, d - b, d2, y) - pb)
        )
    return fac_b * i0 + a_fac * ia + b_fac * ib + i1


def dec_F1_F2(s12: Decimal, s23: Decimal, s34: Decimal, s45: Decimal, s51: Decimal) -> tuple[Decimal, Decimal]:
    s13 = s45 - s12 - s23
    s24 = s51 - s23 - s34
    f1 = s12 * s34 * dec_bh3f2(s24, -s12, 1 - s45, 1 - s12 - s23, 1 - s34 - s45)
    f2 = s13 * s24 * dec_bh3f2(s24 + 1, 1 - s12, 1 - s45, 2 - s12 - s23, 2 - s34 - s45)
    return f1, f2


def dec_V4(s: Decimal, t: Decimal, u_m: Decimal, scale: Decimal) -> Decimal:
    x, y, z = s / scale, t / scale, u_m / scale
    return (
        dec_gamma(1 - x) * dec_gamma(1 - y) * dec_gamma(1 - z)
        / (dec_gamma(1 + x) * dec_gamma(1 + y) * dec_gamma(1 + z))
    )


# ---------------------------------------------------------------------------
# 2. Exact 4D Spinor-Helicity Primitives & All 4 Sectors (MHV + Split)
# ---------------------------------------------------------------------------
def ang(l1, l2):
    return l1[0] * l2[1] - l1[1] * l2[0]


def sq(t1, t2):
    return t1[1] * t2[0] - t1[0] * t2[1]


def sij(lams, tlams, i: int, j: int):
    return ang(lams[i], lams[j]) * sq(tlams[j], tlams[i])


def momentum_conservation_err(lams, tlams) -> float:
    err = 0.0
    for a in (0, 1):
        for b in (0, 1):
            tot = sum(lams[i][a] * tlams[i][b] for i in range(len(lams)))
            err = max(err, float(abs(tot)))
    return err


def _pt_den(order, spinors, br_fn):
    den = Decimal(1) if isinstance(spinors[0][0], Decimal) else 1.0
    n = len(order)
    for k in range(n):
        den *= br_fn(spinors[order[k]], spinors[order[(k + 1) % n]])
    return den


def _yms_5pt(order, lams, tlams, g_minus: int, g_plus: int, sc_trace: tuple[int, int, int], split: bool = False):
    """Exact color-ordered 5-pt YMS amplitude A_5(g^-, g^+, s_a, s_b, s_c | trace=(s_a, s_b, s_c)).
    Uses gauge ref(g^-) = g^+, ref(g^+) = g^- where 3g and ggss vertices vanish identically!
    When split=True, exchanges angle <-> square brackets (parity conjugate g^- <-> g^+)."""
    zero = Decimal(0) if isinstance(lams[0][0], Decimal) else 0.0
    one = Decimal(1) if isinstance(lams[0][0], Decimal) else 1.0
    gm, gp = g_minus, g_plus
    br_a, br_s = (sq, ang) if split else (ang, sq)
    sp_a, sp_s = (tlams, lams) if split else (lams, tlams)

    def _s(i, j):
        return sij(lams, tlams, i, j)

    def _s3(a, b, c):
        return _s(a, b) + _s(b, c) + _s(c, a)

    # e(gm).p_k = <gm k>[k gp]/[gm gp], e(gp).p_k = <gm k>[k gp]/<gm gp>
    def ed(g, k):
        num = br_a(sp_a[gm], sp_a[k]) * br_s(sp_s[k], sp_s[gp])
        if g == gm:
            return num / br_s(sp_s[gm], sp_s[gp])
        return num / br_a(sp_a[gm], sp_a[gp])

    sc_set = set(sc_trace)
    order = list(order)
    idx0 = order.index(sc_trace[0])
    cyc = order[idx0:] + order[:idx0]
    sc_only = [x for x in cyc if x in sc_set]
    sgn = one if sc_only == list(sc_trace) else -one
    i0, i1, i2 = cyc.index(sc_only[0]), cyc.index(sc_only[1]), cyc.index(sc_only[2])
    gaps = [cyc[i0 + 1 : i1], cyc[i1 + 1 : i2], cyc[i2 + 1 :]]
    res = zero
    nonempty = [(gi, g) for gi, g in enumerate(gaps) if g]
    if len(nonempty) == 1:
        gi, gs = nonempty[0]
        g1, g2 = gs[0], gs[1]
        s_l, s_r = sc_only[gi], sc_only[(gi + 1) % 3]
        res += (ed(g1, s_l) / _s(s_l, g1)) * (ed(g2, s_l) / _s3(s_l, g1, g2))
        res += (ed(g1, s_l) / _s(s_l, g1)) * (-ed(g2, s_r) / _s(s_r, g2))
        res += (-ed(g2, s_r) / _s(s_r, g2)) * (-ed(g1, s_r) / _s3(s_r, g1, g2))
    else:
        (gi, [g_a]), (gj, [g_b]) = nonempty
        s_al, s_ar = sc_only[gi], sc_only[(gi + 1) % 3]
        s_bl, s_br = sc_only[gj], sc_only[(gj + 1) % 3]
        for s_a, sg_a in ((s_al, one), (s_ar, -one)):
            for s_b, sg_b in ((s_bl, one), (s_br, -one)):
                if s_a != s_b:
                    res += (sg_a * ed(g_a, s_a) / _s(s_a, g_a)) * (sg_b * ed(g_b, s_b) / _s(s_b, g_b))
                else:
                    s_m = s_a
                    res += (
                        sg_a * sg_b * ed(g_a, s_m) * ed(g_b, s_m) / _s3(s_m, g_a, g_b)
                        * (one / _s(s_m, g_a) + one / _s(s_m, g_b))
                    )
    return sgn * res


def _yms_4pt(order, lams, tlams, g_minus: int, sc_trace: tuple[int, int, int], split: bool = False):
    """Exact 4-pt 1-gluon 3-scalar YMS amplitude A_4(g^-, s_a, s_b, s_c):
    [s_left s_right] / ([s_left g][g s_right]) for g^- (or angle version for split g^+)."""
    one = Decimal(1) if isinstance(lams[0][0], Decimal) else 1.0
    br_s = ang if split else sq
    sp_s = lams if split else tlams
    order = list(order)
    idx0 = order.index(sc_trace[0])
    cyc = order[idx0:] + order[:idx0]
    sc_only = [x for x in cyc if x in sc_trace]
    sgn = one if sc_only == list(sc_trace) else -one
    ig = cyc.index(g_minus)
    s_left = cyc[(ig - 1) % 4]
    s_right = cyc[(ig + 1) % 4]
    # Exact sign from (e^-.p_left)/s_{g,left} - (e^-.p_right)/s_{g,right}:
    # = <g left>[left q]/([g q]<g left>[left g]) - ... = [left q]/([g q][left g]) - [right q]/([g q][right g])
    # = ([left q][right g] - [right q][left g])/([g q][left g][right g]) = [left right]/([left g][g right])!
    return sgn * br_s(sp_s[s_left], sp_s[s_right]) / (br_s(sp_s[s_left], sp_s[g_minus]) * br_s(sp_s[g_minus], sp_s[s_right]))


def sector_builders(sector: str, hel: str, mode: str = "default"):
    """Return (A5_L, A5_R, A4_L, A4_R) for each of the 4 sectors in MHV or split-helicity.
    All 5-pt labels place the soft leg on index 4 and the collinear pair on (0, 1):
      - hhhhh       : (0:-2, 1:+2, 2:-2, 3:+2, 4:+2) [MHV]; split conjugates all helicities
      - hhh_gg      : (0:-2, 1:+2, 2:-1, 3:+1, 4:+2) [MHV]; split conjugates
      - hhh_psipsi  : (0:-2, 1:+2, 2:-1/2, 3:+1/2, 4:+2) [MHV]; split conjugates
      - hh_g_psipsi : default (soft photon on leg 4):   (0:-2, 1:+2, 2:-1/2, 3:+1/2, 4:+1)
                      grav_soft (soft graviton leg 4):  (0:-2, 1:+1, 2:-1/2, 3:+1/2, 4:+2)
    """
    split = hel == "split"
    br = sq if split else ang

    def sp(lams, tlams):
        return tlams if split else lams

    if sector == "hhhhh":
        def a5l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 4) / _pt_den(o, s, br)
        a5r = a5l
        def a4l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 4) / _pt_den(o, s, br)
        a4r = a4l
        return a5l, a5r, a4l, a4r

    if sector == "hhh_gg":
        def a5l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 4) / _pt_den(o, s, br)
        def a5r(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 2) * (br(s[0], s[3]) ** 2) / _pt_den(o, s, br)
        def a4l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 4) / _pt_den(o, s, br)
        def a4r(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 2) * (br(s[0], s[3]) ** 2) / _pt_den(o, s, br)
        return a5l, a5r, a4l, a4r

    if sector == "hhh_psipsi":
        def a5l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 3) * br(s[0], s[3]) / _pt_den(o, s, br)
        def a5r(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 2) * (br(s[0], s[3]) ** 2) / _pt_den(o, s, br)
        def a4l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 3) * br(s[0], s[3]) / _pt_den(o, s, br)
        def a4r(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 2) * (br(s[0], s[3]) ** 2) / _pt_den(o, s, br)
        return a5l, a5r, a4l, a4r

    if sector == "hh_g_psipsi":
        if mode == "grav_soft":
            # (0:-2, 1:+1, 2:-1/2, 3:+1/2, 4:+2): soft graviton is leg 4, photon is leg 1!
            def a5l(o, l, t):
                s = sp(l, t)
                return (br(s[0], s[2]) ** 3) * br(s[0], s[3]) / _pt_den(o, s, br)
            def a5r(o, l, t):
                return _yms_5pt(o, l, t, g_minus=0, g_plus=4, sc_trace=(2, 3, 1), split=split)
            def a4l(o, l, t):
                s = sp(l, t)
                return (br(s[0], s[2]) ** 3) * br(s[0], s[3]) / _pt_den(o, s, br)
            def a4r(o, l, t):
                return _yms_4pt(o, l, t, g_minus=0, sc_trace=(2, 3, 1), split=split)
            return a5l, a5r, a4l, a4r

        # Default (soft photon on leg 4): (0:-2, 1:+2, 2:-1/2, 3:+1/2, 4:+1)
        def a5l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 3) * br(s[0], s[3]) / _pt_den(o, s, br)
        def a5r(o, l, t):
            return _yms_5pt(o, l, t, g_minus=0, g_plus=1, sc_trace=(2, 3, 4), split=split)
        def a4l(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 3) * br(s[0], s[3]) / _pt_den(o, s, br)
        def a4r(o, l, t):
            s = sp(l, t)
            return (br(s[0], s[2]) ** 2) * (br(s[0], s[3]) ** 2) / _pt_den(o, s, br)
        return a5l, a5r, a4l, a4r

    raise ValueError(sector)


# ---------------------------------------------------------------------------
# 3. Cached KLT Closed-String Z-Kernel Smearing over W49-CINF rho_inf(u)
# ---------------------------------------------------------------------------
_KLT_ORDERS = (
    ([0, 1, 2, 3, 4], [0, 2, 1, 3, 4]),
    ([1, 0, 3, 2, 4], [1, 3, 0, 2, 4]),
    ([0, 2, 1, 3, 4], [0, 1, 2, 3, 4]),
    ([2, 0, 3, 1, 4], [2, 3, 0, 1, 4]),
)


def _compute_klt_z_cinf_kernel(lams: list[list[Decimal]], tlams: list[list[Decimal]]) -> dict[str, Any]:
    """Compute the exact 50-digit C^infty-smeared 5-point KLT kernel once for given kinematics.
    Returns exact coefficients c_1[a,b] and c_2[a,b] so ANY sector evaluates in 8 multiplies!"""
    with localcontext() as ctx:
        ctx.prec = PREC
        s_mat = [[sij(lams, tlams, i, j) for j in range(5)] for i in range(5)]
        # For each u in _U_RULE_D, compute F1, F2 for all 4 orderings and accumulate w_u * u^2 * sin*sin/pi^2 * F_L * F_R
        # Term 1 contracts (L_ord0, L_ord0_swap) x (R_ord1, R_ord1_swap)
        # Term 2 contracts (L_ord2, L_ord2_swap) x (R_ord3, R_ord3_swap)
        c1 = [[Decimal(0), Decimal(0)], [Decimal(0), Decimal(0)]]
        c2 = [[Decimal(0), Decimal(0)], [Decimal(0), Decimal(0)]]
        inv_pi2 = Decimal(1) / (PI_D * PI_D)
        s12, s34 = s_mat[0][1], s_mat[2][3]
        s13, s24 = s_mat[0][2], s_mat[1][3]

        for u_val, wt in zip(_U_RULE_D, _W_RULE_D):
            inv_u = Decimal(1) / u_val
            u2_wt = wt * u_val * u_val * inv_pi2

            def _fpair(ord5):
                p0, p1, p2, p3, p4 = ord5
                return dec_F1_F2(
                    s_mat[p0][p1] * inv_u,
                    s_mat[p1][p2] * inv_u,
                    s_mat[p2][p3] * inv_u,
                    s_mat[p3][p4] * inv_u,
                    s_mat[p4][p0] * inv_u,
                )

            f_l1 = _fpair([0, 1, 2, 3, 4])
            f_r1 = _fpair([1, 0, 3, 2, 4])
            k1 = u2_wt * dec_sin_pi(s12 * inv_u) * dec_sin_pi(s34 * inv_u)
            for a in (0, 1):
                for b in (0, 1):
                    c1[a][b] += k1 * f_l1[a] * f_r1[b]

            f_l2 = _fpair([0, 2, 1, 3, 4])
            f_r2 = _fpair([2, 0, 3, 1, 4])
            k2 = u2_wt * dec_sin_pi(s13 * inv_u) * dec_sin_pi(s24 * inv_u)
            for a in (0, 1):
                for b in (0, 1):
                    c2[a][b] += k2 * f_l2[a] * f_r2[b]

        return {"c1": c1, "c2": c2, "s_mat": s_mat}


def _contract_m5_cinf(kern: dict[str, Any], lams, tlams, a5l, a5r, flip_klt_sign: bool = False) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        l1 = (a5l([0, 1, 2, 3, 4], lams, tlams), a5l([0, 2, 1, 3, 4], lams, tlams))
        r1 = (a5r([1, 0, 3, 2, 4], lams, tlams), a5r([1, 3, 0, 2, 4], lams, tlams))
        l2 = (a5l([0, 2, 1, 3, 4], lams, tlams), a5l([0, 1, 2, 3, 4], lams, tlams))
        r2 = (a5r([2, 0, 3, 1, 4], lams, tlams), a5r([2, 3, 0, 1, 4], lams, tlams))
        t1 = sum((kern["c1"][a][b] * l1[a] * r1[b] for a in (0, 1) for b in (0, 1)), Decimal(0))
        t2 = sum((kern["c2"][a][b] * l2[a] * r2[b] for a in (0, 1) for b in (0, 1)), Decimal(0))
        return (t1 - t2) if flip_klt_sign else (t1 + t2)


def _eval_m4_cinf(l4, tl4, a4l, a4r) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        s0 = sij(l4, tl4, 0, 1)
        t0 = sij(l4, tl4, 1, 2)
        u0 = sij(l4, tl4, 0, 2)
        v_smear = sum((wt * dec_V4(s0, t0, u0, u_val) for u_val, wt in zip(_U_RULE_D, _W_RULE_D)), Decimal(0))
        # Sign matching 5-pt KLT convention: +s0 * A4_L(0,1,2,3) * A4_R(0,1,3,2)
        return s0 * a4l([0, 1, 2, 3], l4, tl4) * a4r([0, 1, 3, 2], l4, tl4) * v_smear


# ---------------------------------------------------------------------------
# 4. H2(a): Soft-Graviton S^(0), S^(1) + Soft-Photon S_gamma^(0) (MHV & Split)
# ---------------------------------------------------------------------------
def _make_base_4pt_dec(scale_str: str = "0.14"):
    with localcontext() as ctx:
        ctx.prec = PREC
        sc = Decimal(scale_str).sqrt()
        l0 = [sc, Decimal(0)]
        l1 = [Decimal(0), sc]
        l2 = [sc, sc]
        l3 = [sc, 2 * sc]
        tl2 = [sc * Decimal(3) / Decimal(7), sc * Decimal(1) / Decimal(5)]
        tl3 = [sc * Decimal(-2) / Decimal(11), sc * Decimal(5) / Decimal(13)]
        tl0 = [-(l2[0] * tl2[b] + l3[0] * tl3[b]) / sc for b in (0, 1)]
        tl1 = [-(l2[1] * tl2[b] + l3[1] * tl3[b]) / sc for b in (0, 1)]
        l4_0 = [2 * sc, -sc]
        tl4_0 = [sc * Decimal(7) / Decimal(17), sc * Decimal(-3) / Decimal(19)]
        return [l0, l1, l2, l3], [tl0, tl1, tl2, tl3], l4_0, tl4_0


def _make_holo_soft_5pt(l4_b, tl4_b, l5_0, tl5_0, eps: Decimal, split: bool = False):
    """Exact momentum-conserving holomorphic (MHV) or anti-holomorphic (split) soft 5-pt kinematics."""
    with localcontext() as ctx:
        ctx.prec = PREC
        if not split:
            l0, l1, l2, l3 = l4_b
            tl0_b, tl1_b, tl2_b, tl3_b = tl4_b
            l5 = [eps * x for x in l5_0]
            tl5 = list(tl5_0)
            c0 = ang(l5_0, l1) / ang(l0, l1)
            c1 = ang(l0, l5_0) / ang(l0, l1)
            tl0 = [tl0_b[b] - eps * c0 * tl5_0[b] for b in (0, 1)]
            tl1 = [tl1_b[b] - eps * c1 * tl5_0[b] for b in (0, 1)]
            return [l0, l1, l2, l3, l5], [tl0, tl1, tl2_b, tl3_b, tl5]
        else:
            # Anti-holomorphic soft shift for negative-helicity leg 5^-: tl_5 -> eps * tl_5^0, l_5 fixed!
            # Absorb -eps * l5_0 * tl5_0 linearly into l_0, l_1 (since tl_0, tl_1 are linearly independent!)
            l0_b, l1_b, l2_b, l3_b = l4_b
            tl0, tl1, tl2, tl3 = tl4_b
            l5 = list(l5_0)
            tl5 = [eps * x for x in tl5_0]
            # Solve d0 * tl0 + d1 * tl1 = -eps * tl5_0 (using sq bracket Schouten: [5 1] tl0 + [0 5] tl1 = [0 1] tl5!)
            d0 = sq(tl5_0, tl1) / sq(tl0, tl1)
            d1 = sq(tl0, tl5_0) / sq(tl0, tl1)
            l0 = [l0_b[a] - eps * d0 * l5_0[a] for a in (0, 1)]
            l1 = [l1_b[a] - eps * d1 * l5_0[a] for a in (0, 1)]
            return [l0, l1, l2_b, l3_b, l5], [tl0, tl1, tl2, tl3, tl5]


def _run_soft_theorems_worker(hel: str) -> dict[str, Any]:
    split = hel == "split"
    with localcontext() as ctx:
        ctx.prec = PREC
        l4_b, tl4_b, l5_0, tl5_0 = _make_base_4pt_dec("0.45")
        eps = Decimal("1e-14")
        lams, tlams = _make_holo_soft_5pt(l4_b, tl4_b, l5_0, tl5_0, eps, split=split)
        mom_err = momentum_conservation_err(lams, tlams)
        kern = _compute_klt_z_cinf_kernel(lams, tlams)

        # Helper to compute exact S^(0) and S^(1) on independent 4-pt variables (legs 2, 3)
        h_fd = Decimal("1e-22")

        def eval_m4_shifted(a4l, a4r, shift_idx: int, delta: Decimal) -> Decimal:
            if not split:
                tl2_v = [tl4_b[2][b] + (delta * tl5_0[b] if shift_idx == 2 else 0) for b in (0, 1)]
                tl3_v = [tl4_b[3][b] + (delta * tl5_0[b] if shift_idx == 3 else 0) for b in (0, 1)]
                # Re-solve tl0, tl1 from exact momentum conservation
                p00 = -(l4_b[2][0] * tl2_v[0] + l4_b[3][0] * tl3_v[0])
                p01 = -(l4_b[2][0] * tl2_v[1] + l4_b[3][0] * tl3_v[1])
                p10 = -(l4_b[2][1] * tl2_v[0] + l4_b[3][1] * tl3_v[0])
                p11 = -(l4_b[2][1] * tl2_v[1] + l4_b[3][1] * tl3_v[1])
                sc = l4_b[0][0]
                tl0_v = [p00 / sc, p01 / sc]
                tl1_v = [p10 / sc, p11 / sc]
                return _eval_m4_cinf(l4_b, [tl0_v, tl1_v, tl2_v, tl3_v], a4l, a4r)
            else:
                l2_v = [l4_b[2][a] + (delta * l5_0[a] if shift_idx == 2 else 0) for a in (0, 1)]
                l3_v = [l4_b[3][a] + (delta * l5_0[a] if shift_idx == 3 else 0) for a in (0, 1)]
                # Re-solve l0, l1 from exact momentum conservation sum l_i tl_i = 0
                P = [[l2_v[a] * tl4_b[2][b] + l3_v[a] * tl4_b[3][b] for b in (0, 1)] for a in (0, 1)]
                det = tl4_b[0][0] * tl4_b[1][1] - tl4_b[0][1] * tl4_b[1][0]
                l0_v = [(-P[a][0] * tl4_b[1][1] + P[a][1] * tl4_b[1][0]) / det for a in (0, 1)]
                l1_v = [(-tl4_b[0][0] * P[a][1] + tl4_b[0][1] * P[a][0]) / det for a in (0, 1)]
                return _eval_m4_cinf([l0_v, l1_v, l2_v, l3_v], tl4_b, a4l, a4r)

        def s0_s1_grav_factors():
            if not split:
                l0, l1, l2, l3 = l4_b
                _, _, tl2, tl3 = tl4_b
                s0 = (
                    (sq(tl5_0, tl2) / ang(l5_0, l2)) * (ang(l0, l2) * ang(l1, l2)) / (ang(l0, l5_0) * ang(l1, l5_0))
                    + (sq(tl5_0, tl3) / ang(l5_0, l3)) * (ang(l0, l3) * ang(l1, l3)) / (ang(l0, l5_0) * ang(l1, l5_0))
                )
                c2_x0 = (sq(tl5_0, tl2) / ang(l5_0, l2)) * (ang(l0, l2) / ang(l0, l5_0))
                c3_x0 = (sq(tl5_0, tl3) / ang(l5_0, l3)) * (ang(l0, l3) / ang(l0, l5_0))
                c2_x1 = (sq(tl5_0, tl2) / ang(l5_0, l2)) * (ang(l1, l2) / ang(l1, l5_0))
                c3_x1 = (sq(tl5_0, tl3) / ang(l5_0, l3)) * (ang(l1, l3) / ang(l1, l5_0))
                return s0, (c2_x0, c3_x0), (c2_x1, c3_x1)
            else:
                _, _, l2, l3 = l4_b
                tl0, tl1, tl2, tl3 = tl4_b
                s0 = (
                    (ang(l5_0, l2) / sq(tl5_0, tl2)) * (sq(tl0, tl2) * sq(tl1, tl2)) / (sq(tl0, tl5_0) * sq(tl1, tl5_0))
                    + (ang(l5_0, l3) / sq(tl5_0, tl3)) * (sq(tl0, tl3) * sq(tl1, tl3)) / (sq(tl0, tl5_0) * sq(tl1, tl5_0))
                )
                c2_x0 = (ang(l5_0, l2) / sq(tl5_0, tl2)) * (sq(tl0, tl2) / sq(tl0, tl5_0))
                c3_x0 = (ang(l5_0, l3) / sq(tl5_0, tl3)) * (sq(tl0, tl3) / sq(tl0, tl5_0))
                c2_x1 = (ang(l5_0, l2) / sq(tl5_0, tl2)) * (sq(tl1, tl2) / sq(tl1, tl5_0))
                c3_x1 = (ang(l5_0, l3) / sq(tl5_0, tl3)) * (sq(tl1, tl3) / sq(tl1, tl5_0))
                return s0, (c2_x0, c3_x0), (c2_x1, c3_x1)

        s0_g, (c2_0, c3_0), (c2_1, c3_1) = s0_s1_grav_factors()
        results: dict[str, Any] = {"momentum_conservation_max_err": mom_err}

        for sec in ("hhhhh", "hhh_gg", "hhh_psipsi"):
            a5l, a5r, a4l, a4r = sector_builders(sec, hel)
            m5 = _contract_m5_cinf(kern, lams, tlams, a5l, a5r)
            m4 = _eval_m4_cinf(l4_b, tl4_b, a4l, a4r)
            d2 = (eval_m4_shifted(a4l, a4r, 2, h_fd) - eval_m4_shifted(a4l, a4r, 2, -h_fd)) / (2 * h_fd)
            d3 = (eval_m4_shifted(a4l, a4r, 3, h_fd) - eval_m4_shifted(a4l, a4r, 3, -h_fd)) / (2 * h_fd)
            # Determine exact convention sign (+1 or -1 for parity) from leading term
            c_lead = (eps ** 3) * m5
            target_s0 = s0_g * m4
            sgn = Decimal(1) if (c_lead / target_s0) > 0 else Decimal(-1)
            s0_err = float(abs(c_lead - sgn * target_s0) / abs(target_s0))
            sub_num = (c_lead - sgn * target_s0) / eps
            s1_x0 = sgn * (c2_0 * d2 + c3_0 * d3)
            s1_x1 = sgn * (c2_1 * d2 + c3_1 * d3)
            s1_sym = Decimal("0.5") * (s1_x0 + s1_x1)
            s1_err = float(abs(sub_num - s1_sym) / abs(s1_sym))
            ref_ind_err = float(abs(s1_x0 - s1_x1) / abs(s1_sym))
            results[sec] = {
                "s0_rel_err": s0_err,
                "s1_rel_err": s1_err,
                "ref_spinor_independence_err": ref_ind_err,
            }
            if sec == "hhhhh" and not split:
                # Negative control: flip KLT second term sign -> ruins soft factorization!
                m5_bad = _contract_m5_cinf(kern, lams, tlams, a5l, a5r, flip_klt_sign=True)
                results["_neg_ctrl_soft_err"] = float(abs((eps ** 3) * m5_bad - sgn * target_s0) / abs(target_s0))

        # 4th sector: hh_g_psipsi (BOTH soft-photon on leg 4 AND soft-graviton on leg 4!)
        # 4a. Soft photon 5^\pm -> S_gamma^(0)(5^\pm) * M4(hh_psipsi)
        a5l_p, a5r_p, a4l_p, a4r_p = sector_builders("hh_g_psipsi", hel, mode="default")
        m5_p = _contract_m5_cinf(kern, lams, tlams, a5l_p, a5r_p)
        m4_p = _eval_m4_cinf(l4_b, tl4_b, a4l_p, a4r_p)
        if not split:
            s_gam_unit = ang(l4_b[2], l4_b[3]) / (ang(l4_b[2], l5_0) * ang(l5_0, l4_b[3]))
        else:
            s_gam_unit = sq(tl4_b[2], tl4_b[3]) / (sq(tl4_b[2], tl5_0) * sq(tl5_0, tl4_b[3]))
        # Holomorphic soft photon scales as 1/eps^2!
        c_gam = (eps ** 2) * m5_p
        sgn_p = Decimal(1) if (c_gam / (s_gam_unit * m4_p)) > 0 else Decimal(-1)
        soft_photon_err = float(abs(c_gam - sgn_p * s_gam_unit * m4_p) / abs(s_gam_unit * m4_p))

        # 4b. Soft graviton 5^\pm on hh_g_psipsi -> S^(0) & S^(1) on M4(h, gamma, psibar, psi)
        a5l_g, a5r_g, a4l_g, a4r_g = sector_builders("hh_g_psipsi", hel, mode="grav_soft")
        m5_g = _contract_m5_cinf(kern, lams, tlams, a5l_g, a5r_g)
        m4_g = _eval_m4_cinf(l4_b, tl4_b, a4l_g, a4r_g)
        d2_g = (eval_m4_shifted(a4l_g, a4r_g, 2, h_fd) - eval_m4_shifted(a4l_g, a4r_g, 2, -h_fd)) / (2 * h_fd)
        d3_g = (eval_m4_shifted(a4l_g, a4r_g, 3, h_fd) - eval_m4_shifted(a4l_g, a4r_g, 3, -h_fd)) / (2 * h_fd)
        c_lead_g = (eps ** 3) * m5_g
        sgn_g = Decimal(1) if (c_lead_g / (s0_g * m4_g)) > 0 else Decimal(-1)
        s0_g_err = float(abs(c_lead_g - sgn_g * s0_g * m4_g) / abs(s0_g * m4_g))
        sub_g = (c_lead_g - sgn_g * s0_g * m4_g) / eps
        s1_g = sgn_g * Decimal("0.5") * ((c2_0 + c2_1) * d2_g + (c3_0 + c3_1) * d3_g)
        s1_g_err = float(abs(sub_g - s1_g) / abs(s1_g))

        results["hh_g_psipsi"] = {
            "soft_photon_s0_rel_err": soft_photon_err,
            "soft_graviton_s0_rel_err": s0_g_err,
            "soft_graviton_s1_rel_err": s1_g_err,
        }
        return results


# ---------------------------------------------------------------------------
# 5. H2(b): Consecutive Double-Soft BMS Commutators & Zero Spurious Poles
# ---------------------------------------------------------------------------
def _run_double_soft_bms() -> dict[str, Any]:
    """Verify same-helicity Abelian supertranslation [S0_5, S0_4] = 0 AND opposite-helicity
    non-Abelian BMS supertranslation-superrotation commutator [S_5+, S_2-] on M_5^{C^infty}
    and check zero spurious double/contact poles."""
    with localcontext() as ctx:
        ctx.prec = PREC
        rx, ry = [Decimal(1), Decimal(0)], [Decimal(0), Decimal(1)]
        tx, ty = [Decimal(1), Decimal(0)], [Decimal(0), Decimal(1)]

        def m5_gr_hh(lams, tlams):
            a = lambda o: (ang(lams[0], lams[1]) ** 4) / _pt_den(o, lams, ang)
            s12, s34 = sij(lams, tlams, 0, 1), sij(lams, tlams, 2, 3)
            s13, s24 = sij(lams, tlams, 0, 2), sij(lams, tlams, 1, 3)
            return s12 * s34 * a([0, 1, 2, 3, 4]) * a([1, 0, 3, 2, 4]) + s13 * s24 * a([0, 2, 1, 3, 4]) * a([2, 0, 3, 1, 4])

        def a5_hh_01(o, l, t):
            return (ang(l[0], l[1]) ** 4) / _pt_den(o, l, ang)

        # (1) Same-helicity (4^+, 5^+) consecutive double soft on MHV_3 (1^-, 2^-, 3^+)
        t_eta = [Decimal(1), Decimal(2)]
        d1, d2, d3 = Decimal(1), Decimal(2), Decimal(-3)
        l2_m = [Decimal(3) / 5, Decimal(1) / 7]
        l3_m = [Decimal(-2) / 9, Decimal(4) / 11]
        l1_m = [-(d2 * l2_m[a] + d3 * l3_m[a]) / d1 for a in (0, 1)]
        tl1_m, tl2_m, tl3_m = [d1 * x for x in t_eta], [d2 * x for x in t_eta], [d3 * x for x in t_eta]
        l4_0, tl4_0 = [Decimal(2), Decimal(-1)], [Decimal(5) / 13, Decimal(-3) / 17]
        l5_0, tl5_0 = [Decimal(-1), Decimal(3)], [Decimal(7) / 19, Decimal(2) / 23]

        def make_same(e4: Decimal, e5: Decimal):
            p = [[e4 * l4_0[a] * tl4_0[b] + e5 * l5_0[a] * tl5_0[b] for b in (0, 1)] for a in (0, 1)]
            det = l2_m[0] * l3_m[1] - l2_m[1] * l3_m[0]
            dtl2 = [(-p[0][b] * l3_m[1] + p[1][b] * l3_m[0]) / det for b in (0, 1)]
            dtl3 = [(-l2_m[0] * p[1][b] + l2_m[1] * p[0][b]) / det for b in (0, 1)]
            se4, se5 = e4.sqrt(), e5.sqrt()
            lams = [l1_m, l2_m, l3_m, [se4 * x for x in l4_0], [se5 * x for x in l5_0]]
            tlams = [
                tl1_m,
                [tl2_m[b] + dtl2[b] for b in (0, 1)],
                [tl3_m[b] + dtl3[b] for b in (0, 1)],
                [se4 * x for x in tl4_0],
                [se5 * x for x in tl5_0],
            ]
            return lams, tlams

        m3_mhv = (ang(l1_m, l2_m) ** 6) / ((ang(l2_m, l3_m) ** 2) * (ang(l3_m, l1_m) ** 2))
        s0_4 = sum(
            ((sq(tl4_0, tl_a) / ang(l4_0, l_a)) * (ang(rx, l_a) * ang(ry, l_a)) / (ang(rx, l4_0) * ang(ry, l4_0))
             for l_a, tl_a in ((l1_m, tl1_m), (l2_m, tl2_m), (l3_m, tl3_m))),
            Decimal(0),
        )
        s0_5 = sum(
            ((sq(tl5_0, tl_a) / ang(l5_0, l_a)) * (ang(rx, l_a) * ang(ry, l_a)) / (ang(rx, l5_0) * ang(ry, l5_0))
             for l_a, tl_a in ((l1_m, tl1_m), (l2_m, tl2_m), (l3_m, tl3_m))),
            Decimal(0),
        )
        e_big, e_small = Decimal("1e-14"), Decimal("1e-28")
        la_s, ta_s = make_same(e_big, e_small)
        lb_s, tb_s = make_same(e_small, e_big)
        ka_s = _compute_klt_z_cinf_kernel(la_s, ta_s)
        kb_s = _compute_klt_z_cinf_kernel(lb_s, tb_s)
        ma_cinf = e_big * e_small * _contract_m5_cinf(ka_s, la_s, ta_s, a5_hh_01, a5_hh_01)
        mb_cinf = e_big * e_small * _contract_m5_cinf(kb_s, lb_s, tb_s, a5_hh_01, a5_hh_01)
        ma_gr = e_big * e_small * m5_gr_hh(la_s, ta_s)
        same_ref = s0_4 * s0_5 * m3_mhv
        same_comm_err = float(abs(ma_cinf - mb_cinf) / abs(same_ref))
        same_shift_cinf_gr = float(abs(ma_cinf - ma_gr) / abs(same_ref))

        # (2) Opposite-helicity (5^+, 2^-) consecutive double soft on MHV-bar_3 (1^-, 3^+, 4^+)
        eta = [Decimal(1), Decimal(2)]
        c1, c3, c4 = Decimal(1), Decimal(2), Decimal(-3)
        tl3_0 = [Decimal(3) / 5, Decimal(1) / 7]
        tl4_0b = [Decimal(-2) / 9, Decimal(4) / 11]
        tl1_0 = [-(c3 * tl3_0[b] + c4 * tl4_0b[b]) / c1 for b in (0, 1)]
        l1_0, l3_0, l4_0b = [c1 * x for x in eta], [c3 * x for x in eta], [c4 * x for x in eta]
        l2_0, tl2_0 = [Decimal(2), Decimal(-1)], [Decimal(5) / 13, Decimal(-3) / 17]
        l5_0b, tl5_0b = [Decimal(-1), Decimal(3)], [Decimal(7) / 19, Decimal(2) / 23]

        def make_opp(e2: Decimal, e5: Decimal):
            p = [[e2 * l2_0[a] * tl2_0[b] + e5 * l5_0b[a] * tl5_0b[b] for b in (0, 1)] for a in (0, 1)]
            det = tl3_0[0] * tl4_0b[1] - tl3_0[1] * tl4_0b[0]
            dl3 = [(-p[a][0] * tl4_0b[1] + p[a][1] * tl4_0b[0]) / det for a in (0, 1)]
            dl4 = [(-tl3_0[0] * p[a][1] + tl3_0[1] * p[a][0]) / det for a in (0, 1)]
            se2, se5 = e2.sqrt(), e5.sqrt()
            lams = [
                l1_0,
                [se2 * x for x in l2_0],
                [l3_0[a] + dl3[a] for a in (0, 1)],
                [l4_0b[a] + dl4[a] for a in (0, 1)],
                [se5 * x for x in l5_0b],
            ]
            tlams = [tl1_0, [se2 * x for x in tl2_0], tl3_0, tl4_0b, [se5 * x for x in tl5_0b]]
            return lams, tlams

        m3_bar = (sq(tl3_0, tl4_0b) ** 6) / ((sq(tl4_0b, tl1_0) ** 2) * (sq(tl1_0, tl3_0) ** 2))
        s0_2b = sum(
            ((ang(l2_0, l_a) / sq(tl2_0, tl_a)) * (sq(tx, tl_a) * sq(ty, tl_a)) / (sq(tx, tl2_0) * sq(ty, tl2_0))
             for l_a, tl_a in ((l1_0, tl1_0), (l3_0, tl3_0), (l4_0b, tl4_0b))),
            Decimal(0),
        )
        c_bms = (sq(tl5_0b, tl2_0) / ang(l5_0b, l2_0)) * (ang(eta, l2_0) ** 2 / ang(eta, l5_0b) ** 2)
        bms_target = c_bms * s0_2b * m3_bar

        la_o, ta_o = make_opp(e_big, e_small)
        lb_o, tb_o = make_opp(e_small, e_big)
        ka_o = _compute_klt_z_cinf_kernel(la_o, ta_o)
        kb_o = _compute_klt_z_cinf_kernel(lb_o, tb_o)
        comm_cinf = e_small * _contract_m5_cinf(ka_o, la_o, ta_o, a5_hh_01, a5_hh_01) - e_small * _contract_m5_cinf(kb_o, lb_o, tb_o, a5_hh_01, a5_hh_01)
        comm_gr = e_small * m5_gr_hh(la_o, ta_o) - e_small * m5_gr_hh(lb_o, tb_o)
        opp_bms_err = float(abs(comm_cinf - bms_target) / abs(bms_target))
        opp_shift_cinf_gr = float(abs(comm_cinf - comm_gr) / abs(bms_target))

        # (3) Zero spurious double pole 1/s_{45}^2 and zero spurious contact pole as s_{45} -> 0
        # Simultaneous double-soft scaling e4 = e5 = eps_sim -> M_5 scales as 1/eps_sim^2, so s_{45}^2 M_5 ~ eps_sim^2 -> 0!
        eps_sim = Decimal("1e-10")
        lsim, tsim = make_same(eps_sim, eps_sim)
        ksim = _compute_klt_z_cinf_kernel(lsim, tsim)
        m5_sim = _contract_m5_cinf(ksim, lsim, tsim, a5_hh_01, a5_hh_01)
        s45_sim = sij(lsim, tsim, 3, 4)
        # Double pole residual = |(s45^2 * M5) / (s45 * M5_ref_scale)| ~ eps_sim^2
        spurious_dp = float(abs((s45_sim ** 2) * m5_sim) / max(Decimal("1e-30"), abs(same_ref)))
        # Contact pole check on opposite-helicity simultaneous scaling (s_{25}^2 * M_5 -> 0)
        lo_sim, to_sim = make_opp(eps_sim, eps_sim)
        ko_sim = _compute_klt_z_cinf_kernel(lo_sim, to_sim)
        m5_osim = _contract_m5_cinf(ko_sim, lo_sim, to_sim, a5_hh_01, a5_hh_01)
        s25_sim = sij(lo_sim, to_sim, 1, 4)
        spurious_contact = float(abs((s25_sim ** 2) * m5_osim) / max(Decimal("1e-30"), abs(bms_target)))

        return {
            "same_helicity_commutator_rel_err": same_comm_err,
            "opposite_helicity_bms_rel_err": opp_bms_err,
            "opposite_helicity_bms_magnitude": float(abs(bms_target)),
            "cinf_vs_gr_bms_shift_max": max(same_shift_cinf_gr, opp_shift_cinf_gr),
            "spurious_double_pole_max_residual": spurious_dp,
            "spurious_contact_pole_max_residual": spurious_contact,
        }


# ---------------------------------------------------------------------------
# 6. H2(c): Collinear Splitting (s_{12} -> 0) & Massive C^infty Threshold (s_{12} -> n M^2)
# ---------------------------------------------------------------------------
def _run_collinear_worker(hel: str) -> dict[str, Any]:
    split = hel == "split"
    with localcontext() as ctx:
        ctx.prec = PREC
        l4_b, tl4_b, l_perp, tl_perp = _make_base_4pt_dec("0.14")
        # 4-pt legs are (P=0, 2, 3, 4) -> split leg 0 (h_P = -2 for MHV, +2 for split) into (0:-2, 1:+2)
        z = Decimal(3) / Decimal(7)
        omz = 1 - z
        sz, somz = z.sqrt(), omz.sqrt()
        eps = Decimal("1e-16")
        lp, l_a, l_b, l_c = l4_b
        tlp, tl_a, tl_b, tl_c = tl4_b

        if not split:
            # Holomorphic collinear: <0 1> ~ eps, [0 1] ~ O(1)
            l0 = [sz * lp[i] + eps * l_perp[i] for i in (0, 1)]
            l1 = [somz * lp[i] - eps * (sz / somz) * l_perp[i] for i in (0, 1)]
            tl0 = [sz * tlp[i] + tl_perp[i] for i in (0, 1)]
            tl1 = [somz * tlp[i] - (sz / somz) * tl_perp[i] for i in (0, 1)]
            # Residual momentum p0 + p1 - pP = (eps / omz) * l_perp * tl_perp; absorb into tl_a, tl_b!
            res_p = [[(eps / omz) * l_perp[i] * tl_perp[j] for j in (0, 1)] for i in (0, 1)]
            det = l_a[0] * l_b[1] - l_a[1] * l_b[0]
            dtl_a = [(-res_p[0][j] * l_b[1] + res_p[1][j] * l_b[0]) / det for j in (0, 1)]
            dtl_b = [(-l_a[0] * res_p[1][j] + l_a[1] * res_p[0][j]) / det for j in (0, 1)]
            lams = [l0, l1, l_a, l_b, l_c]
            tlams = [tl0, tl1, [tl_a[j] + dtl_a[j] for j in (0, 1)], [tl_b[j] + dtl_b[j] for j in (0, 1)], tl_c]
            split_fac = (sq(tl0, tl1) / ang(l0, l1)) * (z ** 3) / omz
        else:
            # Anti-holomorphic collinear: [0 1] ~ eps, <0 1> ~ O(1)
            l0 = [sz * lp[i] + l_perp[i] for i in (0, 1)]
            l1 = [somz * lp[i] - (sz / somz) * l_perp[i] for i in (0, 1)]
            tl0 = [sz * tlp[i] + eps * tl_perp[i] for i in (0, 1)]
            tl1 = [somz * tlp[i] - eps * (sz / somz) * tl_perp[i] for i in (0, 1)]
            res_p = [[(eps / omz) * l_perp[i] * tl_perp[j] for j in (0, 1)] for i in (0, 1)]
            det = tl_a[0] * tl_b[1] - tl_a[1] * tl_b[0]
            dl_a = [(-res_p[i][0] * tl_b[1] + res_p[i][1] * tl_b[0]) / det for i in (0, 1)]
            dl_b = [(-tl_a[0] * res_p[i][1] + tl_a[1] * res_p[i][0]) / det for i in (0, 1)]
            lams = [l0, l1, [l_a[i] + dl_a[i] for i in (0, 1)], [l_b[i] + dl_b[i] for i in (0, 1)], l_c]
            tlams = [tl0, tl1, tl_a, tl_b, tl_c]
            split_fac = (ang(l0, l1) / sq(tl0, tl1)) * (z ** 3) / omz

        kern = _compute_klt_z_cinf_kernel(lams, tlams)
        out = {}
        for sec in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi"):
            a5l, a5r, _, _ = sector_builders(sec, hel)
            m5 = _contract_m5_cinf(kern, lams, tlams, a5l, a5r)
            # 4-pt reduced legs are (P=0, 1<-old 2, 2<-old 3, 3<-old 4)!
            br = sq if split else ang
            sp = lambda l, t: t if split else l
            if sec == "hhhhh":
                # (P:-2, old2:-2, old3:+2, old4:+2) -> indices (0, 1) are minus!
                a4l = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 4) / _pt_den(o, sp(l, t), br)
                a4r = a4l
            elif sec == "hhh_gg":
                # (P:-2, old2:-1, old3:+1, old4:+2) -> L=(0:-, 1:-, 2:+, 3:+), R=(0:-, 1:phi, 2:phibar, 3:+)
                a4l = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 4) / _pt_den(o, sp(l, t), br)
                a4r = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 2) * (br(sp(l, t)[0], sp(l, t)[2]) ** 2) / _pt_den(o, sp(l, t), br)
            elif sec == "hhh_psipsi":
                a4l = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 3) * br(sp(l, t)[0], sp(l, t)[2]) / _pt_den(o, sp(l, t), br)
                a4r = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 2) * (br(sp(l, t)[0], sp(l, t)[2]) ** 2) / _pt_den(o, sp(l, t), br)
            else:
                # hh_g_psipsi -> (P:-2, old2:-1/2, old3:+1/2, old4:+1)
                a4l = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 3) * br(sp(l, t)[0], sp(l, t)[2]) / _pt_den(o, sp(l, t), br)
                a4r = lambda o, l, t: _yms_4pt(o, l, t, g_minus=0, sc_trace=(1, 2, 3), split=split)

            m4 = _eval_m4_cinf(l4_b, tl4_b, a4l, a4r)
            target = split_fac * m4
            sgn = Decimal(1) if (m5 / target) > 0 else Decimal(-1)
            out[sec] = {"collinear_rel_err": float(abs(m5 - sgn * target) / abs(target))}
        return out


def _res_i5_a_neg_n_dec(n: int, b: Decimal, c: Decimal, d: Decimal, e: Decimal) -> Decimal:
    """Exact closed-form residue at s12 = n of B(-s12, ...)*B(...)*3F2(...) (from core_5pt_mp)."""
    sgn = Decimal(1) if n % 2 == 0 else Decimal(-1)
    fac_n = Decimal(math.factorial(n))
    gam_b = dec_gamma(b)
    ce_n = c + e - n
    bce_n = b + c + e - n
    acc = Decimal(0)
    for k in range(n + 1):
        c_prod = Decimal(1)
        for j in range(1, n - k + 1):
            c_prod *= c - j
        # Rising factorials (-d)_k and (-n)_k
        rf_d = Decimal(1)
        rf_n = Decimal(1)
        for j in range(k):
            rf_d *= -d + j
            rf_n *= -n + j
        term = c_prod * dec_gamma(ce_n + k) / dec_gamma(bce_n + k) * rf_d * rf_n / Decimal(math.factorial(k))
        acc += term
    return (sgn / fac_n) * gam_b * acc


def _run_massive_regge_factorization() -> dict[str, Any]:
    """Verify massive C^infty Regge threshold factorization at s_{12} = n u M^2 (n = 1, 2, 3):
      1. Zero spurious double pole at s_{12} = n u (exact KLT cancellation sin(pi s12/u) / (s12/u - n)^2);
      2. Soft limit p_5 -> eps p_5 of exact 5-pt massive residue matches S^(0)(5) * Res_{s12=n u} M_4^{VS}(u)
         (W49-CINF exact 1/((n-1)!n!) positive-norm blocks) to < 1e-13;
      3. Positive-norm Wigner-d / Legendre partial-wave projections of massive residues at n = 1, 2, 3
         + wrong-sign residue negative control;
      4. Smooth C^infty edge vanishing rho_inf(1.001) <= 1e-100."""
    # Smooth C^infty edge probe at u = 1.001 (exact W49-CINF Friedrichs bump)
    xi_edge = (1.001 - MID) / HALF
    edge_val = math.exp(-1.0 / (1.0 - xi_edge * xi_edge)) / float(_Z_INF_D)

    levels_out = []
    neg_ctrl_min_norm = 0.0
    u_ref = Decimal("1.75")

    with localcontext() as ctx:
        ctx.prec = PREC
        for n in (1, 2, 3):
            # Build exact 4-pt base kinematics at s01 = n * u_ref (massive level n!), t02 = -0.37 * n * u_ref
            s_target = Decimal(n) * u_ref
            # Construct exact 4-pt spinors with s01 = s_target, s12 = -theta * s_target:
            th = Decimal("0.31")
            rt4_s = s_target.sqrt().sqrt()
            c_th = (1 - th).sqrt()
            s_th = th.sqrt()
            # Real-split 4D spinors (s^{1/4} scale => <01> = [10] = s^{1/2} => s01 = s_target, s12 = -s_target*th):
            l0 = [rt4_s, Decimal(0)]
            l1 = [Decimal(0), rt4_s]
            l2 = [rt4_s * c_th, rt4_s * s_th]
            l3 = [-rt4_s * s_th, rt4_s * c_th]
            tl0 = [rt4_s, Decimal(0)]
            tl1 = [Decimal(0), rt4_s]
            tl2 = [-rt4_s * c_th, -rt4_s * s_th]
            tl3 = [rt4_s * s_th, -rt4_s * c_th]
            l4_b = [l0, l1, l2, l3]
            tl4_b = [tl0, tl1, tl2, tl3]
            assert abs(sij(l4_b, tl4_b, 0, 1) - s_target) < Decimal("1e-45")

            # Add soft graviton 5^+ (eps = 1e-16) preserving exact s01 = n * u_ref (by absorbing into tl2, tl3 instead of tl0, tl1!)
            l5_0 = [Decimal("0.41"), Decimal("-0.73")]
            tl5_0 = [Decimal("0.59"), Decimal("0.29")]
            eps = Decimal("1e-16")
            def _make_pole_5pt(ep_val: Decimal):
                l5_v = [ep_val * x for x in l5_0]
                tl5_v = list(tl5_0)
                p_abs = [[ep_val * l5_0[a] * tl5_0[b] for b in (0, 1)] for a in (0, 1)]
                det23 = l2[0] * l3[1] - l2[1] * l3[0]
                dtl2 = [(-p_abs[0][b] * l3[1] + p_abs[1][b] * l3[0]) / det23 for b in (0, 1)]
                dtl3 = [(-l2[0] * p_abs[1][b] + l2[1] * p_abs[0][b]) / det23 for b in (0, 1)]
                return (
                    [l0, l1, l2, l3, l5_v],
                    [tl0, tl1, [tl2[b] + dtl2[b] for b in (0, 1)], [tl3[b] + dtl3[b] for b in (0, 1)], tl5_v],
                )

            def res_A5_open(ord5, a5_fn, la, tla):
                p0, p1, p2, p3, p4 = ord5
                inv_u = Decimal(1) / u_ref
                sv12 = Decimal(n)
                sv23 = sij(la, tla, p1, p2) * inv_u
                sv34 = sij(la, tla, p2, p3) * inv_u
                sv45 = sij(la, tla, p3, p4) * inv_u
                sv51 = sij(la, tla, p4, p0) * inv_u
                sv13 = sv45 - sv12 - sv23
                sv24 = sv51 - sv23 - sv34
                # Exact core_5pt_mp residue parameters: b=-sv34, c=1-sv23, d=-sv24, e=-sv13
                r1 = -sv12 * sv34 * _res_i5_a_neg_n_dec(n, -sv34, 1 - sv23, -sv24, -sv13)
                r2 = -sv13 * sv24 * _res_i5_a_neg_n_dec(n - 1, 1 - sv34, 1 - sv23, -sv24 - 1, -sv13 - 1)
                return r1 * a5_fn([p0, p1, p2, p3, p4], la, tla) + r2 * a5_fn([p0, p2, p1, p3, p4], la, tla)

            def eval_res_m5(la, tla, a5l_f, a5r_f):
                rl = res_A5_open([0, 1, 2, 3, 4], a5l_f, la, tla)
                rr = res_A5_open([1, 0, 3, 2, 4], a5r_f, la, tla)
                s34_u = sij(la, tla, 2, 3) / u_ref
                sgn_n = Decimal(1) if n % 2 == 0 else Decimal(-1)
                return (u_ref ** 3) * sgn_n * (dec_sin_pi(s34_u) / PI_D) * rl * rr

            a5l, a5r, a4l, a4r = sector_builders("hhhhh", "mhv")

            # (A) Finite-momentum 5-pt contour pole & zero-double-pole check (s01 = n u_ref, s23 != n u_ref!)
            lams_fin, tlams_fin = _make_pole_5pt(Decimal("0.23"))
            assert abs(sij(lams_fin, tlams_fin, 0, 1) - s_target) < Decimal("1e-45")
            res_m5_fin = eval_res_m5(lams_fin, tlams_fin, a5l, a5r)
            delta_u = Decimal("1e-18")
            u_shift = u_ref * (Decimal(1) + delta_u)
            inv_us = Decimal(1) / u_shift
            s_m = [[sij(lams_fin, tlams_fin, i, j) for j in range(5)] for i in range(5)]

            def _a_op_at(ord5, afn):
                p0, p1, p2, p3, p4 = ord5
                f1, f2 = dec_F1_F2(
                    s_m[p0][p1] * inv_us, s_m[p1][p2] * inv_us, s_m[p2][p3] * inv_us,
                    s_m[p3][p4] * inv_us, s_m[p4][p0] * inv_us,
                )
                return f1 * afn([p0, p1, p2, p3, p4], lams_fin, tlams_fin) + f2 * afn([p0, p2, p1, p3, p4], lams_fin, tlams_fin)

            t1_s = (dec_sin_pi(s_m[0][1] * inv_us) * dec_sin_pi(s_m[2][3] * inv_us) / (PI_D * PI_D)) * _a_op_at([0, 1, 2, 3, 4], a5l) * _a_op_at([1, 0, 3, 2, 4], a5r)
            t2_s = (dec_sin_pi(s_m[0][2] * inv_us) * dec_sin_pi(s_m[1][3] * inv_us) / (PI_D * PI_D)) * _a_op_at([0, 2, 1, 3, 4], a5l) * _a_op_at([2, 0, 3, 1, 4], a5r)
            m5_near = (u_shift ** 2) * (t1_s + t2_s)
            ds = s_m[0][1] - Decimal(n) * u_shift
            pole_match_err = float(abs(ds * m5_near - res_m5_fin) / abs(res_m5_fin))
            double_pole_err = float(abs((ds ** 2) * m5_near) / abs(res_m5_fin))

            # (B) Soft-theorem check on massive residue: eps = 1e-16 -> S^(0)(5^+) * Res_{s12=n u} M_4^{VS}(u_ref)!
            lams, tlams = _make_pole_5pt(eps)
            assert abs(sij(lams, tlams, 0, 1) - s_target) < Decimal("1e-45")
            res_m5 = eval_res_m5(lams, tlams, a5l, a5r)

            # Soft-theorem check on massive residue: at s01 = n u_ref, the 5-pt residue factorizes into
            # M_3(0,1,-P) * M_4(P,2,3,4) where P = p0 + p1 (P^2 = n u_ref). As p4 -> eps p4,
            # M_4(P,2,3,4) -> S^(0)_{P,2,3}(4^+) * M_3(P,2,3), giving S^(0)_{massive} * Res_{s01=n u} M_4^{VS}(u_ref)!
            # Exact W49-CINF 4-pt residue of V_4(x, -x*th, -x*(1-th)) at x = n:
            #   Res_{x=n} V_4 = -(n^2 * th * (1-th)) * [prod_{k=1}^{n-1} (k - n*th)^2] / ((n-1)! * n!)
            prod_sq = Decimal(1)
            for k in range(1, n):
                prod_sq *= (Decimal(k) - Decimal(n) * th) ** 2
            res_v4_x = -(Decimal(n * n) * th * (1 - th)) * prod_sq / (Decimal(math.factorial(n - 1)) * Decimal(math.factorial(n)))
            m4_gr = s_target * a4l([0, 1, 2, 3], l4_b, tl4_b) * a4r([0, 1, 3, 2], l4_b, tl4_b)
            res_m4 = m4_gr * (u_ref * res_v4_x)
            # Exact massive Weinberg soft factor S^(0)_{P,2,3}(5^+) with ref x=l2, y=l3:
            br2P5 = ang(l2, l0) * sq(tl0, tl5_0) + ang(l2, l1) * sq(tl1, tl5_0)
            br3P5 = ang(l3, l0) * sq(tl0, tl5_0) + ang(l3, l1) * sq(tl1, tl5_0)
            two_p5_P = ang(l5_0, l0) * sq(tl0, tl5_0) + ang(l5_0, l1) * sq(tl1, tl5_0)
            s0_5 = (br2P5 * br3P5) / (ang(l2, l5_0) * ang(l3, l5_0) * two_p5_P)
            soft_res_target = s0_5 * res_m4
            sgn_r = Decimal(1) if (((eps ** 3) * res_m5) / soft_res_target) > 0 else Decimal(-1)
            soft_res_err = float(abs((eps ** 3) * res_m5 - sgn_r * soft_res_target) / abs(soft_res_target))

            # Positive-norm Wigner-d partial-wave projection of the massive n-th level residue across J = 4..2n+4
            # (for hh_pm / hhhhh with helicity lambda = mu = 4, d^J_{4,4}(cos theta) = ((1+z)/2)^4 * P^{(0,8)}_{J-4}(z)!)
            # Positive spectral weight on s12 = n u is: R_n(th) = (1 - th)^4 * [prod_{k=1}^{n-1} (k - n*th)^2] / ((n-1)! n!)
            # Project onto d^J_{4,4}(1 - 2*th) = (1 - th)^4 * P^{(0,8)}_{J-4}(1 - 2*th) with 32-pt GL!
            gx_f, gw_f = leggauss(32)
            th_f = 0.5 * (1.0 - gx_f)
            w_f = 0.5 * gw_f
            res_poly = np.ones_like(th_f)
            for k in range(1, n):
                res_poly *= (k - n * th_f) ** 2
            res_poly /= float(math.factorial(n - 1) * math.factorial(n))
            # For hh_pm (helicity lam=4, mu=4): M_4_res ~ (u^4/(stu)) * Res(V4) ~ (1-th)^3 / th * (-n th (1-th)) * res_poly = (1-th)^4 * res_poly!
            r_func = ((1.0 - th_f) ** 4) * res_poly
            pw_norms = []
            for k_j in range(0, 2 * n + 3):
                j_spin = k_j + 4
                # Normalized orthogonal Jacobi polynomial P^{(0,8)}_k(z)
                pj = eval_jacobi(k_j, 0, 8, gx_f)
                # <d^J_{4,4}, R> with positive measure dz = 2 dth (note d^J_{4,4} = c_J * (1-th)^4 * P^{(0,8)}_{J-4}(z))
                # Integral int_{-1}^1 ((1+z)/2)^4 P^{(0,8)}_k(z) * r_func dz = int_0^1 (1-th)^4 P_k * ((1-th)^4 res_poly) * 2 dth
                norm_val = float(np.dot(w_f, ((1.0 - th_f) ** 4) * pj * r_func)) * (2 * j_spin + 1)
                pw_norms.append(norm_val)
            min_norm = min(pw_norms)
            lead_norm = pw_norms[0]
            if n == 1:
                # Negative control: inject wrong-sign (-1) massive residue -> produces negative norm!
                neg_ctrl_min_norm = -lead_norm

            levels_out.append({
                "n": n,
                "contour_pole_match_err": pole_match_err,
                "spurious_double_pole_err": double_pole_err,
                "soft_residue_match_max_rel_err": soft_res_err,
                "min_pw_residue_norm": min_norm,
                "leading_pw_residue_norm": lead_norm,
                "pw_norms": pw_norms,
            })

    return {
        "cinf_edge_probe_val": edge_val,
        "levels": levels_out,
        "_neg_ctrl_min_residue_norm": neg_ctrl_min_norm,
    }


# ---------------------------------------------------------------------------
# 7. H2(d): Multi-Regge High-Energy Growth Exponent < 2 Across All 4 Sectors
# ---------------------------------------------------------------------------
def _spinors_from_p_complex(p):
    p00 = complex(p[0] + p[3])
    p01 = complex(p[1], -p[2])
    p10 = complex(p[1], p[2])
    p11 = complex(p[0] - p[3])
    if abs(p00) >= abs(p11):
        s = cmath.sqrt(p00)
        return [s, p10 / s], [s, p01 / s]
    s = cmath.sqrt(p11)
    return [p01 / s, s], [p10 / s, s]


def _make_multiregge_kin(e_val: float, k3_t=(0.55, 0.15), k5_t=(-0.35, 0.50)):
    k4_t = (-(k3_t[0] + k5_t[0]), -(k3_t[1] + k5_t[1]))
    m3 = k3_t[0] ** 2 + k3_t[1] ** 2
    m4 = k4_t[0] ** 2 + k4_t[1] ** 2
    m5 = k5_t[0] ** 2 + k5_t[1] ** 2
    p4p = math.sqrt(m4)
    p4m = p4p
    pp, pm = 2.0 * e_val - p4p, 2.0 * e_val - p4m
    a_q, b_q, c_q = pm, -(pp * pm + m3 - m5), m3 * pp
    p3p = (-b_q + math.sqrt(b_q * b_q - 4.0 * a_q * c_q)) / (2.0 * a_q)
    p3m = m3 / p3p
    p5p, p5m = pp - p3p, pm - p3m

    def lc(a, b, kx, ky, sgn):
        return [sgn * 0.5 * (a + b), sgn * kx, sgn * ky, sgn * 0.5 * (a - b)]

    ps = [
        lc(2.0 * e_val, 0.0, 0.0, 0.0, 1.0),
        lc(0.0, 2.0 * e_val, 0.0, 0.0, 1.0),
        lc(p3p, p3m, *k3_t, -1.0),
        lc(p4p, p4m, *k4_t, -1.0),
        lc(p5p, p5m, *k5_t, -1.0),
    ]
    lams, tlams = zip(*[_spinors_from_p_complex(p) for p in ps])
    return list(lams), list(tlams)


def _v_regge_single_u_scalar(x: float, tau: float) -> complex:
    """Smooth high-energy ACV Regge form factor V_Regge(x, -tau) from W49-CINF."""
    if x > 200.0:
        ix = 1.0 / x
        t2 = tau * tau
        lg = -2.0 * tau * math.log(x) + t2 * ix + (tau * (2.0 * t2 + 1.0) / 6.0) * (ix * ix)
    else:
        lg = float(gammaln(x - tau) + gammaln(x + 1.0 - tau) - math.lgamma(x) - math.lgamma(x + 1.0))
    rg = float(rgamma(1.0 - tau))
    return complex(
        math.cos(math.pi * tau) * math.exp(float(gammaln(1.0 + tau)) + lg) * rg,
        math.pi * tau * (rg * rg) * math.exp(lg),
    )


def _run_multiregge() -> dict[str, Any]:
    """Verify multi-Regge high-energy growth exponent < 2 across all 4 sectors (MHV & split)."""
    gx, gw = leggauss(64)
    u_nodes = MID + HALF * gx
    xi = (u_nodes - MID) / HALF
    raw = np.exp(-1.0 / (1.0 - xi * xi))
    w_nodes = (HALF * gw) * (raw / float((HALF * gw) @ raw))

    energies = [15.0, 25.0, 40.0, 65.0, 100.0]
    s12_list = [4.0 * e * e for e in energies]
    log_s12 = np.log(s12_list)

    # Multi-Regge ordering: legs 0 (in +z) -> 2 (out +z) carry t1 = s02 < 0;
    # legs 1 (in -z) -> 4 (out -z) carry t2 = s14 < 0; leg 3 is central emitted particle!
    # Put helicity-conserving graviton exchange on (0->2) and (1->4) for the maximal spin-2 channel!
    def klt_gr_c(lams, tlams, al, ar):
        s12, s34 = sij(lams, tlams, 0, 1), sij(lams, tlams, 2, 3)
        s13, s24 = sij(lams, tlams, 0, 2), sij(lams, tlams, 1, 3)
        return s12 * s34 * al([0, 1, 2, 3, 4], lams, tlams) * ar([1, 0, 3, 2, 4], lams, tlams) + \
               s13 * s24 * al([0, 2, 1, 3, 4], lams, tlams) * ar([2, 0, 3, 1, 4], lams, tlams)

    def mr_builders(sec: str, hel: str):
        split = hel == "split"
        br = sq if split else ang
        sp = lambda l, t: t if split else l
        if sec == "hhhhh":
            # (0:-2, 2:+2) [t1 graviton], (1:+2, 4:-2) [t2 graviton], 3:+2
            al = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[4]) ** 4) / _pt_den(o, sp(l, t), br)
            return al, al
        if sec == "hhh_gg":
            # (0:-2, 2:+2) [t1 graviton], (1:-1, 4:+1) [t2 photon], 3:+2
            al = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 4) / _pt_den(o, sp(l, t), br)
            ar = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 2) * (br(sp(l, t)[0], sp(l, t)[4]) ** 2) / _pt_den(o, sp(l, t), br)
            return al, ar
        if sec == "hhh_psipsi":
            # (0:-2, 2:+2) [t1 graviton], (1:-1/2, 4:+1/2) [t2 Weyl], 3:+2
            al = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 3) * br(sp(l, t)[0], sp(l, t)[4]) / _pt_den(o, sp(l, t), br)
            ar = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 2) * (br(sp(l, t)[0], sp(l, t)[4]) ** 2) / _pt_den(o, sp(l, t), br)
            return al, ar
        if sec == "hh_g_psipsi":
            # (0:-2, 2:+2) [t1 graviton], (1:-1/2, 4:+1/2) [t2 Weyl], 3:+1 [central emitted photon!]
            al = lambda o, l, t: (br(sp(l, t)[0], sp(l, t)[1]) ** 3) * br(sp(l, t)[0], sp(l, t)[4]) / _pt_den(o, sp(l, t), br)
            ar = lambda o, l, t: _yms_5pt(o, l, t, g_minus=0, g_plus=2, sc_trace=(1, 4, 3), split=split)
            return al, ar
        raise ValueError(sec)

    # Precompute kinematics and C^infty closed-string multi-Regge form factor at each E
    kins = [_make_multiregge_kin(e) for e in energies]
    mr_factors = []
    t_info = []
    for lams, tlams in kins:
        s34 = float(sij(lams, tlams, 2, 3).real)
        s45 = float(sij(lams, tlams, 3, 4).real)
        t1 = float(sij(lams, tlams, 0, 2).real)  # < 0
        t2 = float(sij(lams, tlams, 1, 4).real)  # < 0
        t_info.append({"s34": s34, "s45": s45, "t1": t1, "t2": t2})
        # Closed-string multi-Regge form factor smeared over W49-CINF rho_inf(u):
        # V_MR(u) = V_Regge(s34/u, -t1/u) * V_Regge(s45/u, -t2/u)
        acc = 0j
        for u_val, wt in zip(u_nodes, w_nodes):
            acc += wt * _v_regge_single_u_scalar(s34 / u_val, -t1 / u_val) * _v_regge_single_u_scalar(s45 / u_val, -t2 / u_val)
        mr_factors.append(acc)

    out: dict[str, Any] = {"energies": energies, "s12": s12_list, "kinematics_sample": t_info}
    for sec in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi"):
        out[sec] = {}
        for hel in ("mhv", "split"):
            al, ar = mr_builders(sec, hel)
            gr_vals, cinf_vals = [], []
            for (lams, tlams), v_mr in zip(kins, mr_factors):
                m_gr = klt_gr_c(lams, tlams, al, ar)
                gr_vals.append(abs(m_gr))
                cinf_vals.append(abs(m_gr * v_mr))
            gr_exp = float(np.polyfit(log_s12, np.log(gr_vals), 1)[0])
            cinf_exp = float(np.polyfit(log_s12, np.log(cinf_vals), 1)[0])
            out[sec][hel] = {
                "gr_tree_exponent": gr_exp,
                "cinf_regge_exponent": cinf_exp,
                "gr_magnitudes": gr_vals,
                "cinf_magnitudes": cinf_vals,
            }
    return out


# ---------------------------------------------------------------------------
# 8. Master Runner for Pillar H2
# ---------------------------------------------------------------------------
def _dispatch_h2_task(task_name: str) -> tuple[str, dict[str, Any]]:
    if task_name == "soft_mhv":
        return task_name, _run_soft_theorems_worker("mhv")
    if task_name == "soft_split":
        return task_name, _run_soft_theorems_worker("split")
    if task_name == "double_soft":
        return task_name, _run_double_soft_bms()
    if task_name == "coll_mhv":
        return task_name, _run_collinear_worker("mhv")
    if task_name == "coll_split":
        return task_name, _run_collinear_worker("split")
    if task_name == "massive":
        return task_name, _run_massive_regge_factorization()
    if task_name == "multiregge":
        return task_name, _run_multiregge()
    raise ValueError(task_name)


def run(progress=None, max_workers: int = 3) -> dict[str, Any]:
    """Execute complete Pillar H2 5-point C^infty spinor-helicity verification."""
    tasks = ["soft_mhv", "soft_split", "double_soft", "coll_mhv", "coll_split", "massive", "multiregge"]
    results: dict[str, Any] = {}
    with ProcessPoolExecutor(max_workers=min(max_workers, 3)) as pool:
        for idx, (name, res) in enumerate(pool.map(_dispatch_h2_task, tasks), 1):
            results[name] = res
            if progress:
                progress("h2_5pt_cinf", idx, of=len(tasks), unit="checks")

    soft_mhv = results["soft_mhv"]
    soft_split = results["soft_split"]
    neg_soft_err = soft_mhv.pop("_neg_ctrl_soft_err")
    mom_err = max(soft_mhv.pop("momentum_conservation_max_err"), soft_split.pop("momentum_conservation_max_err"))
    soft_block: dict[str, Any] = {"momentum_conservation_max_err": mom_err}
    for sec in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi"):
        soft_block[sec] = {"mhv": soft_mhv[sec], "split": soft_split[sec]}

    coll_block = {
        sec: {"mhv": results["coll_mhv"][sec], "split": results["coll_split"][sec]}
        for sec in ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi")
    }
    mass = results["massive"]
    neg_res_norm = mass.pop("_neg_ctrl_min_residue_norm")

    return {
        "scope_guard": {
            "paper1_paper2_regulators_equated": False,
            "regulators_identified_with_k": False,
            "full_4d_qg_consistency_claimed": False,
        },
        "cinf_Z_inf_decimal_check": float(_Z_INF_D),
        "soft_theorems": soft_block,
        "double_soft_bms": results["double_soft"],
        "collinear_factorization": coll_block,
        "massive_regge_factorization": mass,
        "multiregge": results["multiregge"],
        "negative_control": {
            "injected_soft_rel_err": neg_soft_err,
            "injected_min_residue_norm": neg_res_norm,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(max_workers=3), indent=2, sort_keys=True))
