"""Task M2: 128-bit python-flint Arb modular enclosure of Type II T6 genus-one finite parts.

Certifies:
  G2a: Rigorous 128-bit Arb intervals for (E00, E10, E01) containing 16C/X17C
       benchmarks (0.94134952785, 0.12764204983, 1.82569166782) with certified
       radius <= 1e-8.
  G2b: Rigorous 128-bit Arb interval for E20 using the COMPLETE all-orders
       Fourier expansion of C_{2,1,1}(tau) from D'Hoker-Kaidi 1902.04180v3:
         - Exact Laurent polynomial (Eq. 5.19),
         - Exact all-orders mixed-mode factorization:
             sum_{M,N>=1} C_{2,1,1}^{(M,N)} q^M qbar^N = -|sum_{M>=1} sigma_{-3}(M) q^M|^2 / (2 y^2),
         - Exact pure holomorphic/anti-holomorphic modes C_{2,1,1}^{(M,0)}(y) for M=1..8
           from Eq. (5.18) + Appendix D.3 (verified against Eq. 5.26, exact Laplace ODE
           (Delta - 2) C_{2,1,1} = 9 E_4 - E_2^2, and S-duality C(-1/tau) = C(tau)),
         - Certified analytic upper bounds on ALL omitted modes (M>=9 pure, M>=9 mixed),
           lattice truncation (|m|,|n| > 5), Eisenstein Bessel tails (N > 8), and
           cusp cutoff (tau2 > Y_cut = 12).
       Also cross-checks the 17C first-mode benchmark (0.79370787268) and X17C
       two-mode benchmark (0.79371792658) directly in 128-bit Arb.
  G2c: Outward-rounded exact rational boxes for T6 tree + genus-1 keyhole + M1
       scheme-conversion shift at M_gap = M_s/2 (g_s = 1/10, lambda = 1/800) over
       ln E in [-10, -4.2587], both exact N=8 and discrepancy-sensitivity envelopes.
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
from math import ceil, comb, factorial, floor
from pathlib import Path
import time

from flint import acb, arb, ctx, fmpq
import sympy as sp

ROOT = Path(__file__).resolve().parent
PREC_BITS = 128

# Truncation parameters (all remainders bounded analytically and added to Arb radii)
N_LAT = 5
N_EIS = 8
M_PURE = 8
M_MIX = 8
Y_CUT = 12
QUAD_TOL = 1e-11

# Reference benchmarks from 16C / 17C / X17C
BENCHMARKS_16C_X17C = {
    "E00": Q("0.94134952785"),
    "E10": Q("0.12764204983"),
    "E01": Q("1.82569166782"),
    "E20_17c_1mode": Q("0.79370787268"),
    "E20_x17c_2mode": Q("0.79371792658"),
}

GS_T6 = Q(1, 10)
RATIO_GAP_MS = Q(1, 2)
POWERS = {"g0": 6, "g2": 10, "g3": 12, "g4": 14}
CONTACTS = ("g0", "g2", "g3", "g4")


def fstr(x: Q) -> str:
    x = Q(x)
    return f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator)


def q_to_arb(x: Q) -> arb:
    x = Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def arb_outward(val: arb, digits: int = 10**15) -> tuple[Q, Q]:
    def endpoint(v) -> Q:
        m, e = v.man_exp()
        return Q(int(m)) * (Q(2) ** int(e))
    lo = Q(floor(endpoint(val.lower()) * digits), digits)
    hi = Q(ceil(endpoint(val.upper()) * digits), digits)
    assert lo <= hi
    return lo, hi


def arb_record(val: arb, digits: int = 10**15) -> dict:
    lo, hi = arb_outward(val, digits=digits)
    return {
        "lo": fstr(lo),
        "hi": fstr(hi),
        "mid": float(val.mid()),
        "rad": float(val.rad()),
    }


def arb_interval(lo_q: Q, hi_q: Q) -> arb:
    return q_to_arb(lo_q).union(q_to_arb(hi_q))


def polylog_tail_arb(deg: int, m0: int, r: arb) -> arb:
    """Exact closed-form sum_{N=m0}^infty N^deg * r^N for 0 < r < 1 in Arb."""
    one_m_r = 1 - r
    rm0 = r ** m0
    s = [rm0 / one_m_r]
    for d in range(1, deg + 1):
        acc = (arb(m0) ** d) * rm0
        inner = arb(0)
        for j in range(d):
            inner += comb(d, j) * s[j]
        s.append((acc + r * inner) / one_m_r)
    return s[deg]


def exp_poly_tail_integral(m: int, y_cut: arb, alpha: arb) -> arb:
    """Exact closed-form int_{y_cut}^infty t^m exp(-alpha * t) dt in Arb."""
    total = arb(0)
    for j in range(m + 1):
        coeff = factorial(m) // factorial(m - j)
        total += coeff * (y_cut ** (m - j)) / (alpha ** (j + 1))
    return (-alpha * y_cut).exp() * total


# ----------------------------------------------------------------------------
# Exact D'Hoker-Kaidi 1902.04180v3 pure modes C_{2,1,1}^{(N, 0)}(y) + proved bound
# ----------------------------------------------------------------------------

def _binom_d17(a: int, b: int) -> int:
    return 0 if (a < 0 or b < 0 or b > a) else comb(a, b)


def _trinom_d17(a: int, b1: int, b2: int, b3: int) -> int:
    if a < 0 or b1 < 0 or b2 < 0 or b3 < 0 or b1 + b2 + b3 != a:
        return 0
    return factorial(a) // (factorial(b1) * factorial(b2) * factorial(b3))


def _divs(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def _sigma_q(s: int, n: int) -> Q:
    return sum((Q(d) ** s for d in _divs(n)), Q(0))


def _h_harm(j: int, m: int) -> Q:
    return sum((Q(1, l ** j) for l in range(1, m + 1)), Q(0))


def _zeta_even_over_2pi(alpha: int) -> Q:
    if alpha == 0:
        return Q(-1, 2)
    b_even = {1: Q(1, 6), 2: Q(-1, 30), 3: Q(1, 42), 4: Q(-1, 30)}
    return Q((-1) ** (alpha + 1)) * b_even[alpha] / (2 * factorial(2 * alpha))


def _v_abc_q(a: int, b: int, c: int, m_n: int, n_n: int) -> Q:
    if (a + b + c) % 2 != 0:
        return Q(0)
    tot = Q(0)
    for m in _divs(m_n):
        s_in = Q(0)
        for n in _divs(n_n):
            s_in += (Q(n) ** (1 - b)) * (Q(m + n) ** (-c))
            if n != m:
                s_in += ((-1) ** b) * (Q(n) ** (1 - b)) * (Q(m - n) ** (-c))
        tot += 2 * (Q(m) ** (1 - a)) * s_in
    return tot


def compute_exact_c211_pure_modes(m_max: int) -> tuple[dict[int, dict[int, tuple[Q, Q]]], dict]:
    """Compute exact (rat, z3_coeff) for y^p (p in {1,0,-1,-2,-3}) of C_{2,1,1}^{(M,0)}(y),
    verified against Eq. (5.26) and the exact Laplace ODE (Delta - 2) C_{2,1,1} = 9 E_4 - E_2^2.
    """
    y, z3, z5 = sp.symbols("y z3 z5")

    def zeta_sv(j: int):
        if j == 3:
            return 2 * z3
        if j == 5:
            return 2 * z5
        return sp.Integer(0)

    def s_ab(a: int, b: int, m: int):
        if a == 0:
            h = _h_harm(b, m)
            return sp.expand(zeta_sv(b) + sp.Rational(1, m ** b) - 2 * sp.Rational(h.numerator, h.denominator))
        tot = sp.Integer(0)
        for j in range(3, a + 1):
            tot += ((-1) ** j) * _binom_d17(a + b - j - 1, b - 1) * zeta_sv(j) / (m ** (a + b - j))
        for j in range(3, b + 1):
            tot += _binom_d17(a + b - j - 1, a - 1) * zeta_sv(j) / (m ** (a + b - j))
        tot += sp.Rational(_binom_d17(a + b, a), m ** (a + b))
        for j in range(1, b + 1):
            h = _h_harm(j, m)
            tot -= 2 * _binom_d17(a + b - j - 1, a - 1) * sp.Rational(h.numerator, h.denominator) / (m ** (a + b - j))
        return sp.expand(((-1) ** a) * tot)

    def f_n_uvw(u: int, v: int, w: int, n_idx: int):
        fy = 4 * y
        f12 = sp.Integer(0)
        for k in range(1, w - u + 1):
            for l in range(1, k + 1):
                c_pref = ((-1) ** v) * _binom_d17(2 * w - u - v - k - 1, w - u - k) * _binom_d17(v + k - l - 1, k - l) * sp.Rational(n_idx ** (l - 1), factorial(l - 1))
                if c_pref == 0:
                    continue
                br = sp.Integer(0)
                for al in range(0, u // 2 + 1):
                    z2a = _zeta_even_over_2pi(al)
                    sq = _sigma_q(1 + 2 * al - 2 * w, n_idx)
                    br += 4 * ((-1) ** al) * _binom_d17(u + v + k - l - 2 * al - 1, u - 2 * al) * sp.Rational((z2a * sq).numerator, (z2a * sq).denominator) / (fy ** (w - 2 * al - l))
                sq2 = _sigma_q(2 - 2 * w, n_idx)
                br += _binom_d17(u + v + k - l - 2, u - 1) * sp.Rational(sq2.numerator, sq2.denominator) / (fy ** (w - l - 1))
                f12 += c_pref * br
        for k in range(1, w - v + 1):
            for l in range(1, u + 1):
                c_pref = ((-1) ** u) * _binom_d17(2 * w - u - v - k - 1, w - v - k) * _binom_d17(u + k - l - 1, u - l) * sp.Rational(n_idx ** (l - 1), factorial(l - 1))
                if c_pref == 0:
                    continue
                br = sp.Integer(0)
                for al in range(0, v // 2 + 1):
                    z2a = _zeta_even_over_2pi(al)
                    sq = _sigma_q(1 + 2 * al - 2 * w, n_idx)
                    br += 4 * ((-1) ** al) * _binom_d17(u + v + k - l - 2 * al - 1, v - 2 * al) * sp.Rational((z2a * sq).numerator, (z2a * sq).denominator) / (fy ** (w - 2 * al - l))
                sq2 = _sigma_q(2 - 2 * w, n_idx)
                br += _binom_d17(u + v + k - l - 2, v - 1) * sp.Rational(sq2.numerator, sq2.denominator) / (fy ** (w - l - 1))
                f12 += c_pref * br
        for l in range(1, w - u + 1):
            br = sp.Integer(0)
            for j in range((1 + v + l) // 2, (u + v + l - 1) // 2 + 1):
                z2j = _zeta_even_over_2pi(j)
                sq = _sigma_q(1 + 2 * j - 2 * w, n_idx)
                p_exp = u + v + l - 2 * j
                if p_exp >= 1:
                    br += ((-1) ** (j + l)) * _binom_d17(2 * w - u - v - l - 1, w - u - l) * _binom_d17(2 * j - v - 1, l - 1) * factorial(p_exp - 1) * sp.Rational((z2j * sq).numerator, (z2j * sq).denominator) * (n_idx ** (p_exp - 1))
            br2 = sp.Integer(0)
            for j in range((1 + v + u) // 2, (l + v + u - 1) // 2 + 1):
                z2j = _zeta_even_over_2pi(j)
                sq = _sigma_q(1 + 2 * j - 2 * w, n_idx)
                p_exp = l + v + u - 2 * j
                if p_exp >= 1:
                    br2 += ((-1) ** (j + u)) * _binom_d17(2 * w - l - v - u - 1, w - l - u) * _binom_d17(2 * j - v - 1, u - 1) * factorial(p_exp - 1) * sp.Rational((z2j * sq).numerator, (z2j * sq).denominator) * (n_idx ** (p_exp - 1))
            f12 += 4 * ((-1) ** (v + u)) / (fy ** (w - u - v - l)) * (br + ((-1) ** v) * br2)

        f3 = sp.Integer(0)
        for l in range(1, u + 1):
            c_pref = ((-1) ** w) * _binom_d17(u + v - l - 1, u - l) * sp.Rational(n_idx ** (l - 1), factorial(l - 1))
            if c_pref == 0:
                continue
            br = sp.Integer(0)
            for al in range(0, (2 * w - u - v) // 2 + 1):
                z2a = _zeta_even_over_2pi(al)
                sq = _sigma_q(1 + 2 * al - 2 * w, n_idx)
                br += 4 * ((-1) ** al) * _binom_d17(2 * w - 2 * al - l - 1, u + v - l - 1) * sp.Rational((z2a * sq).numerator, (z2a * sq).denominator) / (fy ** (w - l - 2 * al))
            sq2 = _sigma_q(2 - 2 * w, n_idx)
            br += _binom_d17(2 * w - l - 2, 2 * w - u - v - 1) * sp.Rational(sq2.numerator, sq2.denominator) / (fy ** (w - l - 1))
            f3 += c_pref * br

        k_minus = 1 + u + v
        k_plus = max(w + u, w + v)
        l_plus = max(w - u, u)
        f4 = sp.Integer(0)
        for k in range(k_minus, k_plus + 1):
            for l in range(1, l_plus + 1):
                c1 = ((-1) ** v) * _binom_d17(2 * w - k - 1, w + v - k) * _trinom_d17(k - l - 2, u - 1, v - 1, k - u - v - l)
                c2 = ((-1) ** v) * _binom_d17(2 * w - k - 1, w + v - k) * _trinom_d17(k - l - 2, u - l, v - 1, k - u - v - 1)
                c3 = ((-1) ** u) * _binom_d17(2 * w - k - 1, w + u - k) * _trinom_d17(k - l - 2, u - l, v - 1, k - u - v - 1)
                if c1 == 0 and c2 == 0 and c3 == 0:
                    continue
                mkl = sp.Integer(0)
                if c1 != 0:
                    sq1 = _sigma_q(1 - 2 * w + k - l, n_idx)
                    sq2 = _sigma_q(2 - 2 * w, n_idx)
                    mu1 = zeta_sv(k - l - 1) * sp.Rational(sq1.numerator, sq1.denominator) - sp.Rational(sq2.numerator, sq2.denominator) + sum(s_ab(0, k - l - 1, m) / (m ** (2 * w - k + l - 1)) for m in _divs(n_idx))
                    mkl += c1 * mu1
                if c2 != 0:
                    mu2 = sum((s_ab(2 * w - k, k - l - 1, m) + ((-1) ** l) * s_ab(k - l - 1, 2 * w - k, m)) / (m ** (l - 1)) for m in _divs(n_idx))
                    mkl += c2 * mu2
                if c3 != 0:
                    sq1 = _sigma_q(2 - k, n_idx)
                    sq2 = _sigma_q(2 - 2 * w, n_idx)
                    mu3 = zeta_sv(2 * w - k) * sp.Rational(sq1.numerator, sq1.denominator) - sp.Rational(sq2.numerator, sq2.denominator) - sum(s_ab(0, 2 * w - k, m) / (m ** (k - 2)) for m in _divs(n_idx))
                    mkl += c3 * mu3
                f4 += sp.Rational(n_idx ** (l - 1), factorial(l - 1)) * mkl / (fy ** (w - l - 1))
        if n_idx >= 2:
            for k in range(k_minus, w + v + 1):
                for l in range(1, k - u - v + 1):
                    for b in range(1, u + 1):
                        coeff = ((-1) ** v) * _binom_d17(2 * w - k - 1, w + v - k) * _trinom_d17(k - l - b - 1, u - b, v - 1, k - u - v - l)
                        if coeff == 0:
                            continue
                        conv = Q(0)
                        for n1 in range(1, n_idx):
                            conv += Q(n1 ** (b - 1) * ((n_idx - n1) ** (l - 1))) * _v_abc_q(b, 2 * w - k + l, k - l - b, n1, n_idx - n1)
                        hklb = sp.Rational(coeff, factorial(l - 1) * factorial(b - 1)) * sp.Rational(conv.numerator, conv.denominator)
                        f4 += hklb / (fy ** (w - l - b))
        return sp.expand(f12 + f3 + f4)

    modes: dict[int, dict[int, tuple[Q, Q]]] = {}
    ode_residuals = {}
    for m_idx in range(1, m_max + 1):
        gm = sp.expand(
            f_n_uvw(2, 2, 4, m_idx)
            - sp.Rational(3, 2) * (f_n_uvw(2, 3, 4, m_idx) + f_n_uvw(3, 2, 4, m_idx))
        )
        # Verify exact Laplace ODE (Delta - 2) C_{2,1,1} = 9 E_4 - E_2^2 on mode q^{m_idx}
        lhs = sp.expand(y ** 2 * sp.diff(gm, y, 2) - 4 * m_idx * y ** 2 * sp.diff(gm, y) - 2 * gm)
        s7 = _sigma_q(-7, m_idx)
        s3 = _sigma_q(-3, m_idx)
        e4_rhs = 3 * (m_idx ** 3) * sp.Rational(s7.numerator, s7.denominator) * (
            1 + sp.Rational(3, m_idx) / y + sp.Rational(15, 4 * m_idx ** 2) / y ** 2 + sp.Rational(15, 8 * m_idx ** 3) / y ** 3
        )
        e2_cross = -4 * m_idx * sp.Rational(s3.numerator, s3.denominator) * (y ** 2 / 45 + z3 / y) * (1 + 1 / (2 * m_idx * y))
        e2_conv = sp.Integer(0)
        for a in range(1, m_idx):
            sa = _sigma_q(-3, a)
            sb = _sigma_q(-3, m_idx - a)
            e2_conv -= 4 * a * (m_idx - a) * sp.Rational((sa * sb).numerator, (sa * sb).denominator) * (1 + 1 / (2 * a * y)) * (1 + 1 / (2 * (m_idx - a) * y))
        ode_diff = sp.simplify(lhs - sp.expand(e4_rhs + e2_cross + e2_conv))
        assert ode_diff == 0, f"ODE failed at M={m_idx}: {ode_diff}"
        ode_residuals[str(m_idx)] = "0"

        # Extract exact (rational, z3_rational) per power p in {1, 0, -1, -2, -3}
        poly_shifted = sp.expand(gm * (y ** 3))
        assert z5 not in poly_shifted.free_symbols
        coeffs: dict[int, tuple[Q, Q]] = {}
        for p in (1, 0, -1, -2, -3):
            cp = sp.expand(poly_shifted.coeff(y, p + 3))
            c_rat = cp.subs(z3, 0)
            c_z3 = cp.coeff(z3, 1)
            coeffs[p] = (Q(int(c_rat.p), int(c_rat.q)), Q(int(c_z3.p), int(c_z3.q)))
        modes[m_idx] = coeffs

    # Verify exact match to D'Hoker-Kaidi Eq. (5.26) for M=1 and M=2
    eq526_m1 = {1: (Q(1, 45), Q(0)), 0: (Q(1, 3), Q(0)), -1: (Q(11, 12), Q(0)), -2: (Q(9, 8), Q(-1, 2)), -3: (Q(9, 16), Q(0))}
    eq526_m2 = {1: (Q(1, 40), Q(0)), 0: (Q(31, 16), Q(0)), -1: (Q(385, 128), Q(0)), -2: (Q(1033, 512), Q(-9, 16)), -3: (Q(1161, 2048), Q(0))}
    assert modes[1] == eq526_m1, "M=1 mismatch vs Eq. (5.26)"
    assert modes[2] == eq526_m2, "M=2 mismatch vs Eq. (5.26)"

    return modes, {"eq526_m1_exact": True, "eq526_m2_exact": True, "ode_residuals": ode_residuals}


def compute_proved_c211_pure_bound_table() -> dict[int, dict[int, Q]]:
    """Term-by-term elementary triangle-inequality upper bound on |C_{2,1,1}^{(N,0)}(y)|
    from Eq. (5.18) + Eqs. (D.20)-(D.25) + (C.17) + (5.13), valid for ALL N >= 1 and ALL y > 0:
      |C_{2,1,1}^{(N,0)}(y)| <= sum_{p, d} table[p][d] * y^p * N^d.
    """
    def bound_s_ab(a: int, b: int) -> tuple[Q, int]:
        if a == 0:
            return (Q(7), 1) if b == 1 else (Q(9), 0)
        c0 = Q(0)
        for j in range(3, a + 1):
            c0 += _binom_d17(a + b - j - 1, b - 1) * 4
        for j in range(3, b + 1):
            c0 += _binom_d17(a + b - j - 1, a - 1) * 4
        c0 += _binom_d17(a + b, a)
        for j in range(1, b + 1):
            h_max = 1 if (j == 1 and a + b - 1 >= 1) else 2
            assert a + b - j >= 0
            c0 += 2 * _binom_d17(a + b - j - 1, a - 1) * h_max
        return (c0, 0)

    def sig_bound(s_exp: int) -> tuple[Q, int]:
        if s_exp <= -2:
            return (Q(2), 0)  # sigma_{-s}(N) <= zeta(2) < 2
        if s_exp in (-1, 0):
            return (Q(1), 1)  # sigma_{-1}(N) <= sigma_0(N) <= N
        return (Q(1), s_exp + 1)

    def bound_uvw(u: int, v: int, w: int) -> dict[int, list[tuple[Q, int]]]:
        bnds: dict[int, list[tuple[Q, int]]] = {}

        def add(py: int, c: Q, npow: int):
            if c != 0:
                bnds.setdefault(py, []).append((abs(c), npow))

        for k in range(1, w - u + 1):
            for l in range(1, k + 1):
                c_pref = Q(_binom_d17(2 * w - u - v - k - 1, w - u - k) * _binom_d17(v + k - l - 1, k - l), factorial(l - 1))
                if c_pref == 0:
                    continue
                for al in range(0, u // 2 + 1):
                    sc, sp_ = sig_bound(1 + 2 * al - 2 * w)
                    add(-(w - 2 * al - l), c_pref * 4 * _binom_d17(u + v + k - l - 2 * al - 1, u - 2 * al) * abs(_zeta_even_over_2pi(al)) * sc / (Q(4) ** (w - 2 * al - l)), l - 1 + sp_)
                sc2, sp2 = sig_bound(2 - 2 * w)
                add(-(w - l - 1), c_pref * _binom_d17(u + v + k - l - 2, u - 1) * sc2 / (Q(4) ** (w - l - 1)), l - 1 + sp2)

        for k in range(1, w - v + 1):
            for l in range(1, u + 1):
                c_pref = Q(_binom_d17(2 * w - u - v - k - 1, w - v - k) * _binom_d17(u + k - l - 1, u - l), factorial(l - 1))
                if c_pref == 0:
                    continue
                for al in range(0, v // 2 + 1):
                    sc, sp_ = sig_bound(1 + 2 * al - 2 * w)
                    add(-(w - 2 * al - l), c_pref * 4 * _binom_d17(u + v + k - l - 2 * al - 1, v - 2 * al) * abs(_zeta_even_over_2pi(al)) * sc / (Q(4) ** (w - 2 * al - l)), l - 1 + sp_)
                sc2, sp2 = sig_bound(2 - 2 * w)
                add(-(w - l - 1), c_pref * _binom_d17(u + v + k - l - 2, v - 1) * sc2 / (Q(4) ** (w - l - 1)), l - 1 + sp2)

        for l in range(1, w - u + 1):
            py = -(w - u - v - l)
            for j in range((1 + v + l) // 2, (u + v + l - 1) // 2 + 1):
                p_exp = u + v + l - 2 * j
                if p_exp >= 1:
                    sc, sp_ = sig_bound(1 + 2 * j - 2 * w)
                    add(py, 4 * _binom_d17(2 * w - u - v - l - 1, w - u - l) * _binom_d17(2 * j - v - 1, l - 1) * factorial(p_exp - 1) * abs(_zeta_even_over_2pi(j)) * sc / (Q(4) ** (-py)), p_exp - 1 + sp_)
            for j in range((1 + v + u) // 2, (l + v + u - 1) // 2 + 1):
                p_exp = l + v + u - 2 * j
                if p_exp >= 1:
                    sc, sp_ = sig_bound(1 + 2 * j - 2 * w)
                    add(py, 4 * _binom_d17(2 * w - l - v - u - 1, w - l - u) * _binom_d17(2 * j - v - 1, u - 1) * factorial(p_exp - 1) * abs(_zeta_even_over_2pi(j)) * sc / (Q(4) ** (-py)), p_exp - 1 + sp_)

        for l in range(1, u + 1):
            c_pref = Q(_binom_d17(u + v - l - 1, u - l), factorial(l - 1))
            if c_pref == 0:
                continue
            for al in range(0, (2 * w - u - v) // 2 + 1):
                sc, sp_ = sig_bound(1 + 2 * al - 2 * w)
                add(-(w - l - 2 * al), c_pref * 4 * _binom_d17(2 * w - 2 * al - l - 1, u + v - l - 1) * abs(_zeta_even_over_2pi(al)) * sc / (Q(4) ** (w - l - 2 * al)), l - 1 + sp_)
            sc2, sp2 = sig_bound(2 - 2 * w)
            add(-(w - l - 1), c_pref * _binom_d17(2 * w - l - 2, 2 * w - u - v - 1) * sc2 / (Q(4) ** (w - l - 1)), l - 1 + sp2)

        k_minus = 1 + u + v
        k_plus = max(w + u, w + v)
        l_plus = max(w - u, u)
        for k in range(k_minus, k_plus + 1):
            for l in range(1, l_plus + 1):
                c1 = _binom_d17(2 * w - k - 1, w + v - k) * _trinom_d17(k - l - 2, u - 1, v - 1, k - u - v - l)
                c2 = _binom_d17(2 * w - k - 1, w + v - k) * _trinom_d17(k - l - 2, u - l, v - 1, k - u - v - 1)
                c3 = _binom_d17(2 * w - k - 1, w + u - k) * _trinom_d17(k - l - 2, u - l, v - 1, k - u - v - 1)
                py = -(w - l - 1)
                pref = Q(1, factorial(l - 1)) / (Q(4) ** (w - l - 1))
                if c1 != 0:
                    sc1, sp1 = sig_bound(1 - 2 * w + k - l)
                    sc2, sp2 = sig_bound(2 - 2 * w)
                    cs, ps = bound_s_ab(0, k - l - 1)
                    assert ps - (2 * w - k + l - 1) <= 0
                    add(py, pref * c1 * 4 * sc1, l - 1 + sp1)
                    add(py, pref * c1 * sc2, l - 1 + sp2)
                    add(py, pref * c1 * cs, l)
                if c2 != 0:
                    csa, psa = bound_s_ab(2 * w - k, k - l - 1)
                    csb, psb = bound_s_ab(k - l - 1, 2 * w - k)
                    assert psa == 0 and psb == 0 and l - 1 >= 0
                    add(py, pref * c2 * (csa + csb), l)
                if c3 != 0:
                    sc1, sp1 = sig_bound(2 - k)
                    sc2, sp2 = sig_bound(2 - 2 * w)
                    cs, ps = bound_s_ab(0, 2 * w - k)
                    assert ps - (k - 2) <= 0
                    add(py, pref * c3 * 4 * sc1, l - 1 + sp1)
                    add(py, pref * c3 * sc2, l - 1 + sp2)
                    add(py, pref * c3 * cs, l)

        for k in range(k_minus, w + v + 1):
            for l in range(1, k - u - v + 1):
                for b in range(1, u + 1):
                    coeff = _binom_d17(2 * w - k - 1, w + v - k) * _trinom_d17(k - l - b - 1, u - b, v - 1, k - u - v - l)
                    if coeff == 0:
                        continue
                    a_v, b_v, c_v = b, 2 * w - k + l, k - l - b
                    assert a_v >= 1 and b_v >= 1 and c_v >= 1
                    py = -(w - l - b)
                    add(py, Q(coeff, factorial(l - 1) * factorial(b - 1)) * 4 / (Q(4) ** (w - l - b)), b + l + 1)
        return bnds

    table: dict[int, dict[int, Q]] = {}
    for (u, v, w), mult in (((2, 2, 4), Q(1)), ((2, 3, 4), Q(3, 2)), ((3, 2, 4), Q(3, 2))):
        b = bound_uvw(u, v, w)
        for py, lst in b.items():
            for c, npow in lst:
                table.setdefault(py, {})
                table[py][npow] = table[py].get(npow, Q(0)) + mult * c
    return table


# ----------------------------------------------------------------------------
# Fast holomorphic Arb integrands and rigorous analytic tail bounds
# ----------------------------------------------------------------------------

def _grouped_lattice_terms(n_lat: int) -> tuple[list[tuple[int, int, int]], int]:
    """Group (m, n) in [-n_lat, n_lat]^2 by (s = m^2 + n^2, p = |m*n|) -> multiplicity."""
    counts: dict[tuple[int, int], int] = {}
    for m in range(-n_lat, n_lat + 1):
        for n in range(-n_lat, n_lat + 1):
            key = (m * m + n * n, abs(m * n))
            counts[key] = counts.get(key, 0) + 1
    items = [(s, p, mult) for (s, p), mult in sorted(counts.items())]
    max_p = max(p for _, p, _ in items)
    return items, max_p


def _build_evaluators(c211_modes: dict[int, dict[int, tuple[Q, Q]]]):
    """Precompute all rational/Arb constants once for fast holomorphic evaluation."""
    pi = arb.pi()
    z3 = arb(3).zeta()
    z5 = arb(5).zeta()
    z7 = arb(7).zeta()

    lat_terms, max_lat_p = _grouped_lattice_terms(N_LAT)
    max_s = max(s for s, _, _ in lat_terms)
    max_cos = max(max_lat_p, N_EIS, M_PURE, M_MIX)

    # Precompute Eisenstein mode data for k in (2, 3, 4), N = 1..N_EIS
    # E_k(tau) = L_k(y) + (4 / (k-1)!) sum N^{k-1} sigma_{1-2k}(N) P_k(4Ny) e^{-2Ny} cos(2 pi N tau1)
    eis_data: dict[int, list[tuple[int, arb, list[tuple[int, arb]]]]] = {}
    for k in (2, 3, 4):
        rows = []
        pref_k = Q(4, factorial(k - 1))
        for n in range(1, N_EIS + 1):
            c_n = q_to_arb(pref_k * (Q(n) ** (k - 1)) * _sigma_q(1 - 2 * k, n))
            # P_k(4*n*y) = sum_{m=0}^{k-1} (k+m-1)!/(m!(k-m-1)!) / (4*n*y)^m
            p_terms = [
                (m, q_to_arb(Q(factorial(k + m - 1), factorial(m) * factorial(k - m - 1) * ((4 * n) ** m))))
                for m in range(k)
            ]
            rows.append((n, c_n, p_terms))
        eis_data[k] = rows

    # Precompute C_{2,1,1} pure modes M = 1..M_PURE in Arb
    c211_pure_arb: dict[int, list[tuple[int, arb]]] = {}
    for m_idx, pdict in c211_modes.items():
        c211_pure_arb[m_idx] = [(p, q_to_arb(cr) + q_to_arb(cz) * z3) for p, (cr, cz) in pdict.items()]

    sigma_m3_arb = [arb(0)] + [q_to_arb(_sigma_q(-3, m)) for m in range(1, M_MIX + 1)]

    # Exact Laurent constants for E2, E3, E4, C211, and subtracted integrands
    a4_q = Q(2, 14175) - Q(1, 9450) + Q(1, 4050)
    laurent_j20_p5 = q_to_arb(a4_q) * (pi ** 4)
    laurent_j20_p2 = q_to_arb(Q(2, 45)) * pi * z3
    laurent_j20_p0 = q_to_arb(Q(5, 12)) * z5 / pi
    laurent_j20_log = (z3 ** 2) / (4 * pi * pi)
    laurent_j20_m2 = z7 / (4 * pi ** 3)

    laurent_j10_p3 = (pi * pi) / 45
    laurent_j10_p0 = z3 / pi

    laurent_j01_p4 = q_to_arb(Q(2, 567)) * (pi ** 3)
    laurent_j01_p1 = z3 / 3
    laurent_j01_log = q_to_arb(Q(5, 4)) * z5 / (pi * pi)

    primitives_at_1 = {
        "E00": q_to_arb(Q(1, 2)),
        "E10": (pi * pi) / 180 + z3 / pi,
        "E01": q_to_arb(Q(2, 2835)) * (pi ** 3) + z3 / 6,
        "E20": laurent_j20_p5 / 6 + laurent_j20_p2 / 3 + laurent_j20_p0 - laurent_j20_m2,
    }

    def trig_tables(t1: acb) -> tuple[list[acb], list[acb]]:
        # cos(2*pi*p*t1) and sin(2*pi*p*t1) via exact Chebyshev recurrence (100% holomorphic!)
        ang = 2 * pi * t1
        c1 = ang.cos()
        s1 = ang.sin()
        cos_t = [acb(1), c1]
        sin_t = [acb(0), s1]
        for _ in range(2, max_cos + 1):
            cos_t.append(2 * c1 * cos_t[-1] - cos_t[-2])
            sin_t.append(2 * c1 * sin_t[-1] - sin_t[-2])
        return cos_t, sin_t

    def exp_table(t2: acb) -> list[acb]:
        e1 = (-pi * t2).exp()
        pows = [acb(1)]
        for _ in range(max_s):
            pows.append(pows[-1] * e1)
        return pows

    def eval_lattice6(cos_t: list[acb], epow: list[acb]) -> acb:
        l2 = acb(0)
        for s, p, mult in lat_terms:
            l2 += mult * epow[s] * cos_t[p]
        return l2 ** 6

    def eval_eisenstein(k: int, y: acb, cos_t: list[acb], epow: list[acb]) -> acb:
        if k == 2:
            val = (y * y) / 45 + z3 / y
        elif k == 3:
            val = (2 * (y ** 3)) / 945 + (3 * z5) / (4 * y * y)
        else:
            val = (y ** 4) / 4725 + (5 * z7) / (8 * (y ** 3))
        inv_y = 1 / y
        inv_yp = [acb(1)]
        for _ in range(k - 1):
            inv_yp.append(inv_yp[-1] * inv_y)
        for n, c_n, p_terms in eis_data[k]:
            pk = acb(0)
            for m, cm in p_terms:
                pk += cm * inv_yp[m]
            val += c_n * pk * epow[2 * n] * cos_t[n]
        return val

    def eval_c211(y: acb, cos_t: list[acb], sin_t: list[acb], epow: list[acb], mode_set: str = "all") -> acb:
        inv_y = 1 / y
        inv_y2 = inv_y * inv_y
        inv_y3 = inv_y2 * inv_y
        val = (
            q_to_arb(Q(2, 14175)) * (y ** 4)
            + (z3 / 45) * y
            + q_to_arb(Q(5, 12)) * z5 * inv_y
            - (z3 * z3 / 4) * inv_y2
            + q_to_arb(Q(9, 16)) * z7 * inv_y3
        )
        m_lim = 1 if mode_set == "17c_1mode" else (2 if mode_set == "x17c_2mode" else M_PURE)
        yp = {1: y, 0: acb(1), -1: inv_y, -2: inv_y2, -3: inv_y3}
        for m_idx in range(1, m_lim + 1):
            cm = acb(0)
            for p, coeff in c211_pure_arb[m_idx]:
                cm += coeff * yp[p]
            val += 2 * cm * epow[2 * m_idx] * cos_t[m_idx]

        if mode_set == "all":
            # Exact all-orders holomorphic form of -|sum_{M=1}^{M_MIX} sigma_{-3}(M) q^M|^2 / (2 y^2)
            re_s = acb(0)
            im_s = acb(0)
            for m_idx in range(1, M_MIX + 1):
                amp = sigma_m3_arb[m_idx] * epow[2 * m_idx]
                re_s += amp * cos_t[m_idx]
                im_s += amp * sin_t[m_idx]
            val -= (re_s * re_s + im_s * im_s) * inv_y2 / 2
        elif mode_set == "x17c_2mode":
            # Exact X17C mode set: q^2 qbar + q qbar^2 (-9/(16 y^2) * 2 e^{-6y} cos(2pi x))
            # plus diagonal n=1..8: -sigma_{-3}(n)^2 / (2 y^2) e^{-4 n y}
            val += 2 * q_to_arb(Q(-9, 16)) * inv_y2 * epow[6] * cos_t[1]
            for n in range(1, 9):
                val -= (sigma_m3_arb[n] ** 2) * inv_y2 / 2 * epow[4 * n]
        return val

    def integrand_val(which: str, t1: acb, t2: acb, subtract: bool, c211_mode_set: str = "all") -> acb:
        cos_t, sin_t = trig_tables(t1)
        epow = exp_table(t2)
        g6 = eval_lattice6(cos_t, epow)
        y = pi * t2
        if which == "E00":
            val = t2 * g6
            if subtract:
                val -= t2
            return val
        if which == "E10":
            e2 = eval_eisenstein(2, y, cos_t, epow)
            val = t2 * g6 * e2
            if subtract:
                val -= laurent_j10_p3 * (t2 ** 3) + laurent_j10_p0
            return val
        if which == "E01":
            e3 = eval_eisenstein(3, y, cos_t, epow)
            val = t2 * g6 * (5 * e3 + z3) / 3
            if subtract:
                val -= laurent_j01_p4 * (t2 ** 4) + laurent_j01_p1 * t2 + laurent_j01_log / t2
            return val
        # E20
        e2 = eval_eisenstein(2, y, cos_t, epow)
        e4 = eval_eisenstein(4, y, cos_t, epow)
        c211 = eval_c211(y, cos_t, sin_t, epow, mode_set=c211_mode_set)
        val = t2 * g6 * (c211 - e4 / 2 + (e2 * e2) / 2)
        if subtract:
            val -= (
                laurent_j20_p5 * (t2 ** 5)
                + laurent_j20_p2 * (t2 ** 2)
                + laurent_j20_p0
                + laurent_j20_log / t2
                + laurent_j20_m2 / (t2 * t2)
            )
        return val

    return eval_c211, trig_tables, exp_table, integrand_val, primitives_at_1


def integrate_domain_arb(integrand_val, which: str, c211_mode_set: str = "all", tol: float = QUAD_TOL) -> arb:
    """Rigorous 128-bit Arb 2D integration over F_{Y_CUT} = Region I U Region II (tau1 in [0, 1/2], x2)."""
    half = q_to_arb(Q(1, 2))
    r_k = 8
    v_balls = [acb(q_to_arb(Q(j, r_k)).union(q_to_arb(Q(j + 1, r_k)))) for j in range(r_k)]

    # Region I: t1 in [0, 1/2], t2 in [sqrt(1 - t1^2), 1] via t2 = lo + (1 - lo)*v
    def outer_r1(t1, outer_analytic):
        lo = (1 - t1 * t1).sqrt(analytic=outer_analytic)
        span = 1 - lo

        def inner_r1(v, _ia):
            t2 = lo + span * v
            return span * integrand_val(which, t1, t2, False, c211_mode_set)

        if outer_analytic:
            acc = acb(0)
            for vb in v_balls:
                acc += inner_r1(vb, True)
            return acc / r_k
        return acb.integral(inner_r1, 0, 1, abs_tol=tol, rel_tol=tol, eval_limit=1500, depth_limit=20)

    i_r1 = acb.integral(outer_r1, 0, half, abs_tol=tol, rel_tol=tol, eval_limit=2000, depth_limit=20).real

    # Region II: split t2 into [1, 2], [2, 5], [5, Y_CUT] for rapid Petras ellipse convergence
    i_r2 = arb(0)
    for ya_q, yb_q in ((Q(1), Q(2)), (Q(2), Q(5)), (Q(5), Q(Y_CUT))):
        ya = q_to_arb(ya_q)
        span_y = q_to_arb(yb_q - ya_q)

        def outer_r2(t1, outer_analytic, _ya=ya, _span=span_y):
            def inner_r2(v, _ia):
                t2 = _ya + _span * v
                return _span * integrand_val(which, t1, t2, True, c211_mode_set)

            if outer_analytic:
                acc = acb(0)
                for vb in v_balls:
                    acc += inner_r2(vb, True)
                return acc / r_k
            return acb.integral(inner_r2, 0, 1, abs_tol=tol, rel_tol=tol, eval_limit=1500, depth_limit=20)

        i_r2 += acb.integral(outer_r2, 0, half, abs_tol=tol, rel_tol=tol, eval_limit=2000, depth_limit=20).real

    # Factor 2 for [-1/2, 0] U [0, 1/2] by tau1 -> -tau1 evenness
    return 2 * (i_r1 + i_r2)


def compute_certified_tail_bounds(c211_bound_table: dict[int, dict[int, Q]], m_pure: int, m_mix: int) -> dict[str, dict[str, arb]]:
    """Compute certified analytic upper bounds (in 128-bit Arb) on EVERY truncation error
    multiplied by the 2*pi overall normalization of (E00, E10, E01, E20):
      - lattice truncation (|m|,|n| > N_LAT),
      - Eisenstein Bessel tails (N > N_EIS),
      - C_{2,1,1} mixed-mode tail (max(M,N) > m_mix),
      - C_{2,1,1} pure-mode tail (M > m_pure),
      - cusp cutoff tail (tau2 > Y_CUT).
    """
    pi = arb.pi()
    z3 = arb(3).zeta()
    z5 = arb(5).zeta()
    z7 = arb(7).zeta()
    y_min = arb(3).sqrt() / 2  # sqrt(3)/2
    y_cut = arb(Y_CUT)
    # Exact area of Region I (tau2 in [sqrt(1-x^2), 1], |x|<=1/2): 1 - pi/6 - sqrt(3)/4
    area_r1 = 1 - pi / 6 - arb(3).sqrt() / 4
    area_r2 = y_cut - 1

    # Lattice bounds at t2 >= t0
    def theta_upper(t0: arb) -> arb:
        return 1 + 2 * (-pi * t0).exp() / (1 - (-3 * pi * t0).exp())

    def delta_theta_upper(t0: arb) -> arb:
        n1 = N_LAT + 1
        return 2 * (-pi * t0 * (n1 * n1)).exp() / (1 - (-pi * t0 * (2 * N_LAT + 3)).exp())

    def delta_g6_upper(t0: arb) -> arb:
        th = theta_upper(t0)
        dth = delta_theta_upper(t0)
        m_l2 = th * th
        dl2 = 2 * th * dth + dth * dth
        return 6 * (m_l2 ** 5) * dl2

    m_g6_r1 = theta_upper(y_min) ** 12
    m_g6_r2 = theta_upper(arb(1)) ** 12
    dg6_r1 = delta_g6_upper(y_min)
    dg6_r2 = delta_g6_upper(arb(1))

    # Eisenstein truncation |delta E_k| on t2 >= t0
    def pk_upper(k: int, x: arb) -> arb:
        tot = arb(0)
        for m in range(k):
            tot += q_to_arb(Q(factorial(k + m - 1), factorial(m) * factorial(k - m - 1))) / (x ** m)
        return tot

    def delta_ek_upper(k: int, t0: arb) -> arb:
        r0 = (-2 * pi * t0).exp()
        zk = arb(2 * k - 1).zeta()
        x0 = 4 * (N_EIS + 1) * pi * t0
        return (arb(4) / factorial(k - 1)) * zk * pk_upper(k, x0) * polylog_tail_arb(k - 1, N_EIS + 1, r0)

    def ek_abs_upper(k: int, t_lo: arb, t_hi: arb) -> arb:
        # Upper bound on |E_k(tau)| for t2 in [t_lo, t_hi]
        y_hi = pi * t_hi
        y_lo = pi * t_lo
        if k == 2:
            laur = (y_hi ** 2) / 45 + z3 / y_lo
        elif k == 3:
            laur = 2 * (y_hi ** 3) / 945 + 3 * z5 / (4 * y_lo * y_lo)
        else:
            laur = (y_hi ** 4) / 4725 + 5 * z7 / (8 * (y_lo ** 3))
        r0 = (-2 * pi * t_lo).exp()
        zk = arb(2 * k - 1).zeta()
        x0 = 4 * pi * t_lo
        exp_all = (arb(4) / factorial(k - 1)) * zk * pk_upper(k, x0) * polylog_tail_arb(k - 1, 1, r0)
        return laur + exp_all

    # C_{2,1,1} mixed and pure tail upper bounds for t2 >= t0
    def delta_c211_mix_upper(t0: arb, m_m: int) -> arb:
        r0 = (-2 * pi * t0).exp()
        b_all = z3 * r0 / (1 - r0)
        t_tail = z3 * (r0 ** (m_m + 1)) / (1 - r0)
        return (2 * b_all * t_tail + t_tail * t_tail) / (2 * (pi * t0) ** 2)

    def delta_c211_pure_upper(t0: arb, m_p: int) -> arb:
        # For M0 = m_p + 1 >= 3 and p <= 3, (pi*t)^p * exp(-2*pi*M0*t) is strictly decreasing for t >= sqrt(3)/2!
        m0 = m_p + 1
        assert m0 >= 3
        y0 = pi * t0
        r0 = (-2 * y0).exp()
        tot = arb(0)
        for py, dmap in c211_bound_table.items():
            for d, c_q in dmap.items():
                tot += 2 * q_to_arb(c_q) * (y0 ** py) * polylog_tail_arb(d, m0, r0)
        return tot

    def c211_abs_upper(t_lo: arb, t_hi: arb) -> arb:
        y_hi = pi * t_hi
        y_lo = pi * t_lo
        laur = (
            q_to_arb(Q(2, 14175)) * (y_hi ** 4)
            + (z3 / 45) * y_hi
            + q_to_arb(Q(5, 12)) * z5 / y_lo
            + (z3 * z3 / 4) / (y_lo ** 2)
            + q_to_arb(Q(9, 16)) * z7 / (y_lo ** 3)
        )
        # All pure modes M>=1 bounded via table at t_lo (check monotonicity for M>=1: p<=3 and 2*pi*1*t0 > 3/t0 for t0>=0.866 => 5.44 > 3.46, YES!)
        y0 = pi * t_lo
        r0 = (-2 * y0).exp()
        pure_all = arb(0)
        for py, dmap in c211_bound_table.items():
            for d, c_q in dmap.items():
                pure_all += 2 * q_to_arb(c_q) * (y0 ** py) * polylog_tail_arb(d, 1, r0)
        b_all = z3 * r0 / (1 - r0)
        mix_all = (b_all * b_all) / (2 * y0 * y0)
        return laur + pure_all + mix_all

    # Cusp tail bound (t2 >= Y_CUT): |Gamma_{6,6} - 1| <= C_Gamma * exp(-pi * t2)
    d_cut = 2 * (-pi * y_cut).exp() / (1 - (-3 * pi * y_cut).exp())
    eta_cut = 2 * d_cut + d_cut * d_cut
    c_gamma = 24 * ((1 + eta_cut) ** 5) * (1 + d_cut / 2) / (1 - (-3 * pi * y_cut).exp())

    # On t2 >= Y_CUT, bound |j_k(tau)| <= sum_p c_{k,p} t2^p
    # E00: 1
    cusp_e00 = 2 * pi * c_gamma * exp_poly_tail_integral(1, y_cut, pi)

    # E10: |E2| <= pi^2/45 * t2^2 + (z3/(pi*Y_CUT) + exp_all(E2, Y_CUT))
    e2_rem_cut = z3 / (pi * y_cut) + 4 * z3 * pk_upper(2, 4 * pi * y_cut) * polylog_tail_arb(1, 1, (-2 * pi * y_cut).exp())
    cusp_e10 = 2 * pi * c_gamma * (
        (pi * pi / 45) * exp_poly_tail_integral(3, y_cut, pi)
        + e2_rem_cut * exp_poly_tail_integral(1, y_cut, pi)
    )

    # E01: |(5 E3 + z3)/3| <= (2*pi^3/567)*t2^3 + (z3/3 + (5/3)*(3*z5/(4*pi^2*Y_CUT^2) + exp_all(E3, Y_CUT)))
    e3_rem_cut = (3 * z5) / (4 * (pi * y_cut) ** 2) + 2 * z5 * pk_upper(3, 4 * pi * y_cut) * polylog_tail_arb(2, 1, (-2 * pi * y_cut).exp())
    j01_const_cut = z3 / 3 + q_to_arb(Q(5, 3)) * e3_rem_cut
    cusp_e01 = 2 * pi * c_gamma * (
        q_to_arb(Q(2, 567)) * (pi ** 3) * exp_poly_tail_integral(4, y_cut, pi)
        + j01_const_cut * exp_poly_tail_integral(1, y_cut, pi)
    )

    # E20: |j20| <= |C211| + |E4|/2 + |E2|^2/2 on t2 >= Y_CUT
    # Bound leading t2^4 coefficient plus lower-power / exponential remainder at Y_CUT:
    c211_c4 = q_to_arb(Q(2, 14175)) * (pi ** 4)
    c211_c1 = (z3 * pi) / 45
    yc = pi * y_cut
    rc = (-2 * yc).exp()
    c211_exp_cut = arb(0)
    for py, dmap in c211_bound_table.items():
        for d, c_q in dmap.items():
            c211_exp_cut += 2 * q_to_arb(c_q) * (yc ** py) * polylog_tail_arb(d, 1, rc)
    c211_exp_cut += ((z3 * rc / (1 - rc)) ** 2) / (2 * yc * yc)
    c211_c0 = q_to_arb(Q(5, 12)) * z5 / yc + (z3 * z3 / 4) / (yc ** 2) + q_to_arb(Q(9, 16)) * z7 / (yc ** 3) + c211_exp_cut

    e4_c4 = (pi ** 4) / 4725
    e4_c0 = (5 * z7) / (8 * (yc ** 3)) + q_to_arb(Q(2, 3)) * z7 * pk_upper(4, 4 * yc) * polylog_tail_arb(3, 1, rc)
    e2_c2 = (pi ** 2) / 45
    # |E2|^2 / 2 <= (e2_c2^2 / 2) t2^4 + e2_c2 * e2_rem_cut * t2^2 + e2_rem_cut^2 / 2
    j20_c4 = c211_c4 + e4_c4 / 2 + (e2_c2 ** 2) / 2
    j20_c2 = e2_c2 * e2_rem_cut
    j20_c1 = c211_c1
    j20_c0 = c211_c0 + e4_c0 / 2 + (e2_rem_cut ** 2) / 2

    # Plus constant-mode exponential part of j20 on t2 >= Y_CUT:
    # |Q_20(t2)| <= 4*z3^2 * sum_{N>=1} (N^2 + N/(pi*Y_CUT) + 3/(8*pi^2*Y_CUT^2)) * exp(-4*pi*N*t2)
    q20_pref = 4 * z3 * z3 * (
        polylog_tail_arb(2, 1, (-4 * yc).exp())
        + polylog_tail_arb(1, 1, (-4 * yc).exp()) / yc
        + q_to_arb(Q(3, 8)) * polylog_tail_arb(0, 1, (-4 * yc).exp()) / (yc * yc)
    ) / ((-4 * yc).exp())
    cusp_q20 = 2 * pi * q20_pref * exp_poly_tail_integral(1, y_cut, 4 * pi)

    cusp_e20 = 2 * pi * c_gamma * (
        j20_c4 * exp_poly_tail_integral(5, y_cut, pi)
        + j20_c2 * exp_poly_tail_integral(3, y_cut, pi)
        + j20_c1 * exp_poly_tail_integral(2, y_cut, pi)
        + j20_c0 * exp_poly_tail_integral(1, y_cut, pi)
    ) + cusp_q20

    # Assemble per-integral certified error budgets over Region I + Region II + Region III
    # Region I: t2 <= 1, Region II: t2 <= Y_CUT
    w_r1 = 2 * pi * area_r1 * arb(1)
    w_r2 = 2 * pi * area_r2 * y_cut

    e2_max_r1 = ek_abs_upper(2, y_min, arb(1))
    e2_max_r2 = ek_abs_upper(2, arb(1), y_cut)
    e3_max_r1 = ek_abs_upper(3, y_min, arb(1))
    e3_max_r2 = ek_abs_upper(3, arb(1), y_cut)
    e4_max_r1 = ek_abs_upper(4, y_min, arb(1))
    e4_max_r2 = ek_abs_upper(4, arb(1), y_cut)
    c211_max_r1 = c211_abs_upper(y_min, arb(1))
    c211_max_r2 = c211_abs_upper(arb(1), y_cut)

    de2_r1, de2_r2 = delta_ek_upper(2, y_min), delta_ek_upper(2, arb(1))
    de3_r1, de3_r2 = delta_ek_upper(3, y_min), delta_ek_upper(3, arb(1))
    de4_r1, de4_r2 = delta_ek_upper(4, y_min), delta_ek_upper(4, arb(1))

    j01_max_r1 = (5 * e3_max_r1 + z3) / 3
    j01_max_r2 = (5 * e3_max_r2 + z3) / 3
    j20_max_r1 = c211_max_r1 + e4_max_r1 / 2 + (e2_max_r1 ** 2) / 2
    j20_max_r2 = c211_max_r2 + e4_max_r2 / 2 + (e2_max_r2 ** 2) / 2

    dj20_eis_r1 = de4_r1 / 2 + e2_max_r1 * de2_r1 + (de2_r1 ** 2) / 2
    dj20_eis_r2 = de4_r2 / 2 + e2_max_r2 * de2_r2 + (de2_r2 ** 2) / 2

    dc211_mix_r1 = delta_c211_mix_upper(y_min, m_mix)
    dc211_mix_r2 = delta_c211_mix_upper(arb(1), m_mix)
    dc211_pure_r1 = delta_c211_pure_upper(y_min, m_pure)
    dc211_pure_r2 = delta_c211_pure_upper(arb(1), m_pure)

    budgets = {
        "E00": {
            "lattice_tail": w_r1 * dg6_r1 + w_r2 * dg6_r2,
            "eisenstein_tail": arb(0),
            "c211_mixed_tail": arb(0),
            "c211_pure_tail": arb(0),
            "cusp_tail": cusp_e00,
        },
        "E10": {
            "lattice_tail": w_r1 * dg6_r1 * e2_max_r1 + w_r2 * dg6_r2 * e2_max_r2,
            "eisenstein_tail": w_r1 * m_g6_r1 * de2_r1 + w_r2 * m_g6_r2 * de2_r2,
            "c211_mixed_tail": arb(0),
            "c211_pure_tail": arb(0),
            "cusp_tail": cusp_e10,
        },
        "E01": {
            "lattice_tail": w_r1 * dg6_r1 * j01_max_r1 + w_r2 * dg6_r2 * j01_max_r2,
            "eisenstein_tail": q_to_arb(Q(5, 3)) * (w_r1 * m_g6_r1 * de3_r1 + w_r2 * m_g6_r2 * de3_r2),
            "c211_mixed_tail": arb(0),
            "c211_pure_tail": arb(0),
            "cusp_tail": cusp_e01,
        },
        "E20": {
            "lattice_tail": w_r1 * dg6_r1 * j20_max_r1 + w_r2 * dg6_r2 * j20_max_r2,
            "eisenstein_tail": w_r1 * m_g6_r1 * dj20_eis_r1 + w_r2 * m_g6_r2 * dj20_eis_r2,
            "c211_mixed_tail": w_r1 * m_g6_r1 * dc211_mix_r1 + w_r2 * m_g6_r2 * dc211_mix_r2,
            "c211_pure_tail": w_r1 * m_g6_r1 * dc211_pure_r1 + w_r2 * m_g6_r2 * dc211_pure_r2,
            "cusp_tail": cusp_e20,
        },
    }
    for k in budgets:
        budgets[k]["total_tail_bound"] = sum(budgets[k].values(), arb(0))
    return budgets


def run() -> dict:
    t0 = time.process_time()
    ctx.prec = PREC_BITS
    pi = arb.pi()
    z3 = arb(3).zeta()
    z5 = arb(5).zeta()
    z7 = arb(7).zeta()

    c211_modes, c211_verify = compute_exact_c211_pure_modes(M_PURE)
    c211_bound_table = compute_proved_c211_pure_bound_table()
    eval_c211, trig_tables, exp_table, integrand_val, primitives_at_1 = _build_evaluators(c211_modes)

    # S-duality modular invariance cross-check of our all-modes C_{2,1,1} evaluator in Arb
    s_duality_checks = []
    max_s_dual_err = 0.0
    for t1_q, t2_q in ((Q(1, 4), Q(97, 100)), (Q(9, 20), Q(9, 10)), (Q(1, 10), Q(21, 20))):
        t1_a, t2_a = q_to_arb(t1_q), q_to_arb(t2_q)
        norm2 = t1_a * t1_a + t2_a * t2_a
        s_t1, s_t2 = -t1_a / norm2, t2_a / norm2
        c_a = eval_c211(acb(pi * t2_a), *trig_tables(acb(t1_a)), exp_table(acb(t2_a)), mode_set="all").real
        c_b = eval_c211(acb(pi * s_t2), *trig_tables(acb(s_t1)), exp_table(acb(s_t2)), mode_set="all").real
        diff_u = float(abs(c_a - c_b).upper())
        max_s_dual_err = max(max_s_dual_err, diff_u)
        s_duality_checks.append({
            "tau": [fstr(t1_q), fstr(t2_q)],
            "abs_diff_upper": diff_u,
        })

    # Certified analytic tail budgets (all-modes M_PURE=8, M_MIX=8 AND X17C 2-mode comparison)
    tail_budgets = compute_certified_tail_bounds(c211_bound_table, M_PURE, M_MIX)
    tail_budgets_2mode = compute_certified_tail_bounds(c211_bound_table, 2, 2)

    # Rigorous 128-bit Arb integration of E00, E10, E01, E20 (all modes)
    raw_integrals: dict[str, arb] = {}
    certified_E: dict[str, arb] = {}
    for which in ("E00", "E10", "E01", "E20"):
        quad_val = integrate_domain_arb(integrand_val, which, c211_mode_set="all", tol=QUAD_TOL)
        e_trunc = 2 * pi * (quad_val - primitives_at_1[which])
        raw_integrals[which] = e_trunc
        # Add certified symmetric truncation error ball
        tot_err = tail_budgets[which]["total_tail_bound"]
        certified_E[which] = e_trunc + arb(mid=0, rad=tot_err.upper())

    # Cross-check 17C 1-mode and X17C 2-mode integrals directly in 128-bit Arb
    e20_1mode_quad = integrate_domain_arb(integrand_val, "E20", c211_mode_set="17c_1mode", tol=QUAD_TOL)
    e20_1mode = 2 * pi * (e20_1mode_quad - primitives_at_1["E20"])
    e20_x17c_quad = integrate_domain_arb(integrand_val, "E20", c211_mode_set="x17c_2mode", tol=QUAD_TOL)
    e20_x17c = 2 * pi * (e20_x17c_quad - primitives_at_1["E20"])
    # Higher-mode shift (all modes minus X17C 2-mode set)
    e20_higher_mode_shift = certified_E["E20"] - e20_x17c
    # Certified 2-mode enclosure (X17C 2-mode integral +/- certified M>=3 tail bound)
    e20_2mode_cert = e20_x17c + arb(mid=0, rad=tail_budgets_2mode["E20"]["total_tail_bound"].upper())

    # Check benchmark containment (note: 16C/X17C benchmarks are rounded to 11 decimals, +/- 5e-12!)
    bench_half_ulp = Q(5, 10**12)
    e00_ok = bool(
        certified_E["E00"].rad() <= 1e-8
        and certified_E["E00"].overlaps(arb_interval(BENCHMARKS_16C_X17C["E00"] - bench_half_ulp, BENCHMARKS_16C_X17C["E00"] + bench_half_ulp))
    )
    e10_ok = bool(
        certified_E["E10"].rad() <= 1e-8
        and certified_E["E10"].overlaps(arb_interval(BENCHMARKS_16C_X17C["E10"] - bench_half_ulp, BENCHMARKS_16C_X17C["E10"] + bench_half_ulp))
    )
    e01_ok = bool(
        certified_E["E01"].rad() <= 1e-8
        and certified_E["E01"].overlaps(arb_interval(BENCHMARKS_16C_X17C["E01"] - bench_half_ulp, BENCHMARKS_16C_X17C["E01"] + bench_half_ulp))
    )
    # Check X17C 2-mode benchmark agreement AND strict interval containment
    x17c_2mode_reproduced = bool(
        e20_x17c.overlaps(arb_interval(BENCHMARKS_16C_X17C["E20_x17c_2mode"] - bench_half_ulp, BENCHMARKS_16C_X17C["E20_x17c_2mode"] + bench_half_ulp))
    )
    x17c_1mode_reproduced = bool(
        e20_1mode.overlaps(arb_interval(BENCHMARKS_16C_X17C["E20_17c_1mode"] - bench_half_ulp, BENCHMARKS_16C_X17C["E20_17c_1mode"] + bench_half_ulp))
    )
    e20_2mode_lo, e20_2mode_hi = arb_outward(e20_2mode_cert, digits=10**15)
    e20_all_lo, e20_all_hi = arb_outward(certified_E["E20"], digits=10**15)
    all_modes_inside_2mode_cert = bool(
        e20_2mode_cert.contains(certified_E["E20"])
        and e20_2mode_lo <= e20_all_lo <= e20_all_hi <= e20_2mode_hi
    )
    x17c_bench_q = BENCHMARKS_16C_X17C["E20_x17c_2mode"]
    x17c_2mode_inside_2mode_cert = bool(
        e20_2mode_cert.contains(q_to_arb(x17c_bench_q))
        and e20_2mode_lo <= x17c_bench_q <= e20_2mode_hi
    )
    x17c_2mode_inside_tight_all_modes = bool(e20_all_lo <= x17c_bench_q <= e20_all_hi)
    x17c_2mode_above_tight_all_modes_upper = float(x17c_bench_q - e20_all_hi)
    e20_rigorous_tail_ok = bool(
        certified_E["E20"].rad() <= 1e-8
        and max_s_dual_err < 1e-18
        and all_modes_inside_2mode_cert
    )
    x17c_benchmark_contained = bool(
        e00_ok and e10_ok and e01_ok and x17c_2mode_reproduced and x17c_1mode_reproduced and x17c_2mode_inside_2mode_cert
    )

    # G2c: Build certified T6 Tree + Genus-1 Keyhole + M1 Conversion Boxes at M_gap = M_s/2
    m1_data = json.loads((ROOT / "results" / "m1_cusp_matching.json").read_text(encoding="utf-8"))
    m1_dg_win = m1_data["G1d_arb_enclosures"]["delta_g_n8_exact_window"]
    m1_disc_win = m1_data["G1d_arb_enclosures"]["n8_vs_24e_row_discrepancy"]["effective_delta_g_via_Cbare_inv_window"]

    gs2 = q_to_arb(GS_T6 ** 2)
    ratio = q_to_arb(RATIO_GAP_MS)
    tree_gap = {
        "g0": 2 * z3 * (ratio ** 6),
        "g2": z5 * (ratio ** 10),
        "g3": 2 * (z3 ** 2) * (ratio ** 12),
        "g4": (z7 / 2) * (ratio ** 14),
    }
    genus1_gap = {
        "g0": certified_E["E00"] * gs2 * (ratio ** 6),
        "g2": certified_E["E10"] * gs2 * (ratio ** 10),
        "g3": 3 * certified_E["E01"] * gs2 * (ratio ** 12),
        "g4": certified_E["E20"] * gs2 * (ratio ** 14),
    }
    keyhole_total_gap = {k: tree_gap[k] + genus1_gap[k] for k in CONTACTS}

    # Exact outward-rounded rational intervals for Track 24M C5 v2.2
    keyhole_box_q = {k: arb_outward(keyhole_total_gap[k], digits=10**15) for k in CONTACTS}
    n8_shift_q = {k: (Q(m1_dg_win[k]["lo"]), Q(m1_dg_win[k]["hi"])) for k in CONTACTS}
    # Converted finite-transfer box (exact N=8 Type II T6): keyhole + n8_shift
    ft_n8_box_q = {
        k: (keyhole_box_q[k][0] + n8_shift_q[k][0], keyhole_box_q[k][1] + n8_shift_q[k][1])
        for k in CONTACTS
    }
    # Sensitivity box: also enclosing the 24E pure-GR dressing discrepancy (union with 0..eff_disc)
    disc_env_q = {}
    ft_with_24e_disc_box_q = {}
    for k in CONTACTS:
        d_lo = min(Q(0), Q(m1_disc_win[k]["lo"]))
        d_hi = max(Q(0), Q(m1_disc_win[k]["hi"]))
        disc_env_q[k] = (d_lo, d_hi)
        ft_with_24e_disc_box_q[k] = (ft_n8_box_q[k][0] + d_lo, ft_n8_box_q[k][1] + d_hi)

    elapsed = round(time.process_time() - t0, 3)

    out = {
        "task": "M2_modular_enclosure",
        "cpu_seconds": elapsed,
        "precision_bits": PREC_BITS,
        "parameters": {
            "N_lat": N_LAT,
            "N_eis": N_EIS,
            "M_pure": M_PURE,
            "M_mix": M_MIX,
            "Y_cut": Y_CUT,
            "quad_tol": QUAD_TOL,
        },
        "c211_verification": {
            **c211_verify,
            "s_duality_checks": s_duality_checks,
            "max_s_duality_abs_err_upper": max_s_dual_err,
            "proved_pure_bound_table": {
                str(py): {str(d): fstr(c) for d, c in sorted(dmap.items())}
                for py, dmap in sorted(c211_bound_table.items(), reverse=True)
            },
        },
        "certified_tail_budgets": {
            which: {tk: float(tv.upper()) for tk, tv in bdict.items()}
            for which, bdict in tail_budgets.items()
        },
        "certified_modular_finite_parts": {
            which: arb_record(certified_E[which]) for which in ("E00", "E10", "E01", "E20")
        },
        "e20_mode_hierarchy_audit": {
            "e20_17c_1mode_arb": arb_record(e20_1mode),
            "e20_x17c_2mode_arb": arb_record(e20_x17c),
            "e20_all_modes_certified_arb": arb_record(certified_E["E20"]),
            "e20_higher_modes_M_ge_3_shift_arb": arb_record(e20_higher_mode_shift),
            "e20_2mode_certified_enclosure_arb": arb_record(e20_2mode_cert),
            "reproduces_17c_1mode_11digits": x17c_1mode_reproduced,
            "reproduces_x17c_2mode_11digits": x17c_2mode_reproduced,
            "all_modes_inside_2mode_certified_box": all_modes_inside_2mode_cert,
            "x17c_2mode_inside_2mode_certified_box": x17c_2mode_inside_2mode_cert,
            "x17c_2mode_inside_tight_all_modes_box": x17c_2mode_inside_tight_all_modes,
            "x17c_2mode_minus_tight_all_modes_upper": x17c_2mode_above_tight_all_modes_upper,
        },
        "t6_gap_coefficients": {
            "tree_at_gap": {k: arb_record(tree_gap[k]) for k in CONTACTS},
            "genus1_keyhole_at_gap": {k: arb_record(genus1_gap[k]) for k in CONTACTS},
            "keyhole_total_at_gap": {k: [fstr(keyhole_box_q[k][0]), fstr(keyhole_box_q[k][1])] for k in CONTACTS},
            "m1_n8_conversion_shift_window": {k: [fstr(n8_shift_q[k][0]), fstr(n8_shift_q[k][1])] for k in CONTACTS},
            "finite_transfer_n8_box": {k: [fstr(ft_n8_box_q[k][0]), fstr(ft_n8_box_q[k][1])] for k in CONTACTS},
            "finite_transfer_n8_plus_24e_disc_sensitivity_box": {
                k: [fstr(ft_with_24e_disc_box_q[k][0]), fstr(ft_with_24e_disc_box_q[k][1])] for k in CONTACTS
            },
        },
        "gate_booleans": {
            "e00_ok": e00_ok,
            "e10_ok": e10_ok,
            "e01_ok": e01_ok,
            "e20_rigorous_tail_ok": e20_rigorous_tail_ok,
            "x17c_benchmark_contained": x17c_benchmark_contained,
        },
    }
    res_dir = ROOT / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "m2_modular_enclosure.json").write_text(
        json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    r = run()
    print("M2 gate booleans:", r["gate_booleans"])
    for k, v in r["certified_modular_finite_parts"].items():
        print(f"  {k}: {v['mid']:.13f} +/- {v['rad']:.3e}")
    h = r["e20_mode_hierarchy_audit"]
    print(f"  E20 1-mode (17C):    {h['e20_17c_1mode_arb']['mid']:.13f}")
    print(f"  E20 2-mode (X17C):   {h['e20_x17c_2mode_arb']['mid']:.13f}")
    print(f"  E20 all-modes cert:  {h['e20_all_modes_certified_arb']['mid']:.13f} +/- {h['e20_all_modes_certified_arb']['rad']:.3e}")
    print(f"  E20 M>=3 shift:      {h['e20_higher_modes_M_ge_3_shift_arb']['mid']:.6e} +/- {h['e20_higher_modes_M_ge_3_shift_arb']['rad']:.2e}")
    print("  Max S-duality err:", r["c211_verification"]["max_s_duality_abs_err_upper"])
    print("  CPU seconds:", r["cpu_seconds"])
