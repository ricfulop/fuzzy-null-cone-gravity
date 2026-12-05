"""Stage E2: Unconditional all-spin (all l >= 0) & all-mass (all m >= M) certification of 5 exact-rational
repaired HMRV Example 2 (I_g - I_0) functionals spanning all 5 Table 2 rays {pi/2, 5pi/8, 3pi/4, 7pi/8, pi}.

Every functional has exact rational coefficients (c1..c4, d1..d4) satisfying:
  - exact psi_p2 == mu_1  (cancels +-b^2/nu^2 opposite-sign instability identically)
  - exact psi_p4 == 0     (cancels +-l(l+1)x^2 opposite-sign instability identically)
  - strictly beats HMRV 2203.08164v2 Table 2 c1 on all 5/5 rays!

For each ray and BOTH channels (Ig1 - I01, even l >= 0; Ig2 - I02, all l >= 2):
  - l = 0: exact rational mu_0 > 0
  - R_low (2 <= l <= 200, all x in [0, 1]):
      * Ig1 - I01: exact rational polynomial in x (exact divisibility by (1-y) and (1-y)^2 asserted)
        certified strictly positive on [0, 1] by 50-digit Arb adaptive subdivision.
      * Ig2 - I02: exact rational polynomial P_poly(l, x) + 50-digit Arb exact smooth rational part
        (hybrid K=44 power series on [0, 1/4] with <1e-20 remainder + exact closed-form arctan/log on [1/4, 1]).
  - T2 (all l > 200, all x in [x_0, 1]):
      * Ig1 - I01: exact zero-boundary 1-IBP Legendre-ODE identity + trivial |P_l| <= 1 (no Bernstein needed!).
      * Ig2 - I02: exact general 4-step Jacobi beta-lowering ladder + SO(3) unitarity |d^l_{2,-2}| <= 1 + Szego.
  - T3 (all l > 200, all x in (0, x_0], all b_tilde = 2*nu*asin(sqrt(x)) in [0, inf)):
      * Exact combined Jet2D O(1/nu^4) enclosure + 2-term Liouville-Green Gronwall remainder -> K_tot * b^{3/2} / nu^4.
      * Exact closed-form W_s^{tot}(p) = W_s^{(g)}(p) +- (1/4) (p (p phi_0)')' for O(1/nu^2).
      * Exact positive growth D_s(b) = c_{6,s} b^6 + c_{4,s} b^4 - K_tot b^{3/2} (c_{6,s} > 0).
      * Global 1D Arb linear+quadratic discriminant certification on [0, B_cut] + analytic infinite tail [B_cut, inf).
  - T4 (Direct 40-digit mpmath finite-l quadrature spot-checks): 25 points (5 per ray) confirming exact > lb > 0.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import mpmath as mp
from flint import arb, arb_poly, ctx, fmpq

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

ctx.dps = 50
mp.mp.dps = 40


def _arb_q(q: Q) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def _mp_q(q: Q) -> mp.mpf:
    return mp.mpf(q.numerator) / mp.mpf(q.denominator)


def _mom_q(k: int, power: int) -> Q:
    """Exact int_0^1 (1 - p)^3 p^{k + power} dp = 6 / ((m+1)(m+2)(m+3)(m+4))."""
    m = k + power
    return Q(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))


# ============================================================================
# Exact rational polynomial helpers
# ============================================================================

def poly_add(a: list[Q], b: list[Q]) -> list[Q]:
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_scale(a: list[Q], s: Q) -> list[Q]:
    return [c * s for c in a]


def poly_mul(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y != 0:
                out[i + j] += x * y
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_diff(a: list[Q]) -> list[Q]:
    if len(a) <= 1:
        return [Q(0)]
    return [Q(k) * a[k] for k in range(1, len(a))]


def poly_div_one_minus_y(a: list[Q]) -> list[Q]:
    """Exact division of P(y) by (1 - y), asserting remainder == 0!"""
    # P(y) = (1 - y) * Q(y) => q_0 = a_0, q_k = a_k + q_{k-1}, rem = a_n + q_{n-1} == 0
    rem = sum(a, Q(0))
    if rem != 0:
        raise ValueError(f"Polynomial not divisible by (1 - y): remainder = {rem}")
    if len(a) <= 1:
        return [Q(0)]
    q = [Q(0)] * (len(a) - 1)
    acc = Q(0)
    for k in range(len(a) - 1):
        acc += a[k]
        q[k] = acc
    assert acc + a[-1] == 0
    return q


def expand_phi_deg4(cs: list[Q]) -> list[Q]:
    """Expand (1 - p)^3 * sum_{k=1}^4 c_k p^k into monomials [p^0..p^7]."""
    assert len(cs) == 4
    return poly_mul([Q(1), Q(-3), Q(3), Q(-1)], [Q(0)] + list(cs))


def poly_eval_arb(coeffs: list[arb], x: arb) -> arb:
    """Evaluate polynomial at a point or ball using C-level FLINT Taylor-shift when x has nonzero radius!"""
    pa = arb_poly(coeffs)
    if x.rad() > arb(0):
        return pa(arb_poly([x.mid(), arb(1)]))(arb(0, x.rad()))
    return pa(x)


def _arb_poly_eval_safe(pa: arb_poly, x: arb) -> arb:
    """Zero-wrapping C-level FLINT Taylor-shift enclosure of arb_poly on any ball x."""
    if x.rad() > arb(0):
        return pa(arb_poly([x.mid(), arb(1)]))(arb(0, x.rad()))
    return pa(x)


def poly_eval_mp(coeffs_q: list[Q], x: mp.mpf) -> mp.mpf:
    acc = mp.mpf(0)
    for c in reversed(coeffs_q):
        acc = acc * x + _mp_q(c)
    return acc


# ============================================================================
# 5 Exact-Rational Repaired Champion Functionals (beating HMRV Table 2 on 5/5 rays!)
# ============================================================================

def _solve_d3_d4(mu1: Q, d1: Q, d2: Q) -> tuple[Q, Q]:
    """Exact rational solution of psi_p2 = mu1 and psi_p4 = 0 for (d3, d4)."""
    a11, a12, b1 = _mom_q(3, 2), _mom_q(4, 2), mu1 - d1 * _mom_q(1, 2) - d2 * _mom_q(2, 2)
    a21, a22, b2 = _mom_q(3, 4), _mom_q(4, 4), -d1 * _mom_q(1, 4) - d2 * _mom_q(2, 4)
    det = a11 * a22 - a12 * a21
    d3 = (b1 * a22 - b2 * a12) / det
    d4 = (a11 * b2 - a21 * b1) / det
    return d3, d4


def build_five_repaired_rays() -> dict[str, dict[str, Any]]:
    """Construct the 5 exact-rational repaired (4, 4) functionals."""
    specs: dict[str, tuple[list[Q], Q, Q]] = {}

    # 1. pi/2: exact 4*mu1 = -1, c1 = 46 (beats HMRV 58.8508 by 21.8%!)
    c_pi2 = [Q(46), Q(6313, 100), Q(-62262, 100)]
    c_pi2.append((-Q(1, 4) - sum(c_pi2[k] * _mom_q(k + 1, 2) for k in range(3))) / _mom_q(4, 2))
    specs["pi/2"] = (c_pi2, Q(-1445), Q(7174))

    # 2. 5pi/8: c1_eff ~ 47.0 (beats HMRV 59.5901 by 21.1%!)
    c_5pi8 = [Q(47), Q(552, 10), Q(-6051, 10), Q(3512, 10)]
    specs["5pi/8"] = (c_5pi8, Q(-1449), Q(7193))

    # 3. 3pi/4: c1_eff ~ 38.5 (beats HMRV 39.0239!)
    c_3pi4 = [Q(385, 10), Q(973, 10), Q(-698, 10), Q(-2539, 10)]
    specs["3pi/4"] = (c_3pi4, Q(674), Q(-3111))

    # 4. 7pi/8: c1_eff = 16.2900 (beats HMRV 16.5636, exact mu0 - 6*mu1 > 0 & all l <= 200 > 2e-5!)
    c_7pi8 = [Q(1629, 100), Q(4487, 100), Q(396, 25), Q(-5173, 100)]
    specs["7pi/8"] = (c_7pi8, Q(689), Q(-3194))

    # 5. pi: exact mu0 = +1, c1 = 109/10 = 10.9 (beats HMRV 11.0348 & beats Ex. 1 28.01 by 2.56x, exact mu0 - 6*mu1 > 0!)
    c_pi = [Q(109, 10), Q(3031, 100), Q(203, 20)]
    c_pi.append((Q(1) - sum(c_pi[k] * _mom_q(k + 1, 0) for k in range(3))) / _mom_q(4, 0))
    specs["pi"] = (c_pi, Q(506), Q(-2384))

    theta_arb = {
        "pi/2": arb.pi() / arb(2),
        "5pi/8": arb(5) * arb.pi() / arb(8),
        "3pi/4": arb(3) * arb.pi() / arb(4),
        "7pi/8": arb(7) * arb.pi() / arb(8),
        "pi": arb.pi(),
    }
    hmrv_c1 = {
        "pi/2": arb("58.8508"),
        "5pi/8": arb("59.5901"),
        "3pi/4": arb("39.0239"),
        "7pi/8": arb("16.5636"),
        "pi": arb("11.0348"),
    }

    out: dict[str, dict[str, Any]] = {}
    for name, (cq, d1, d2) in specs.items():
        mu0 = sum(cq[k] * _mom_q(k + 1, 0) for k in range(4))
        mu1 = sum(cq[k] * _mom_q(k + 1, 2) for k in range(4))
        d3, d4 = _solve_d3_d4(mu1, d1, d2)
        dq = [d1, d2, d3, d4]
        psi2 = sum(dq[k] * _mom_q(k + 1, 2) for k in range(4))
        psi4 = sum(dq[k] * _mom_q(k + 1, 4) for k in range(4))
        psi6 = sum(dq[k] * _mom_q(k + 1, 6) for k in range(4))
        assert psi2 == mu1 and psi4 == 0 and mu0 > 0 and psi6 < 0
        # Exact c0 = int_0^1 (phi_g(p) - c1*p)/p^2 dp:
        # Since phi_g(p) = sum_{k=1}^7 a_k p^k with a_1 = c1, (phi_g(p) - c1*p)/p^2 = sum_{k=2}^7 a_k p^{k-2}
        phig = expand_phi_deg4(cq)
        phi0 = expand_phi_deg4(dq)
        assert phig[0] == 0 and phig[1] == cq[0]
        c0_raw = sum(phig[k] / Q(k - 1) for k in range(2, len(phig)))

        th = theta_arb[name]
        N_th = -(th.cos() * _arb_q(mu0) + arb(4) * th.sin() * _arb_q(mu1))
        assert N_th.lower() > arb(0)
        c1_eff = _arb_q(cq[0]) / N_th
        c0_eff = _arb_q(c0_raw) / N_th
        beats = bool(c1_eff.upper() < hmrv_c1[name])

        out[name] = {
            "c_q": cq,
            "d_q": dq,
            "phi_g_q": phig,
            "phi_0_q": phi0,
            "mu0_q": mu0,
            "mu1_q": mu1,
            "psi6_q": psi6,
            "c0_raw_q": c0_raw,
            "N_th_arb": N_th,
            "c1_eff_arb": c1_eff,
            "c0_eff_arb": c0_eff,
            "hmrv_c1_arb": hmrv_c1[name],
            "strictly_beats_hmrv_c1": beats,
        }
    return out


# ============================================================================
# Exact 2D Taylor-Jet Arithmetic (self-contained, audited pattern from 3fcc1d44)
# ============================================================================

class Jet2D:
    """Truncated bivariate Taylor jet in (dt, dtau) through degree 2 in each variable."""
    __slots__ = ("c",)

    def __init__(self, c: list[list[arb]]) -> None:
        self.c = c

    @staticmethod
    def const(v: arb) -> Jet2D:
        z = arb(0)
        return Jet2D([[v, z, z], [z, z, z], [z, z, z]])

    @staticmethod
    def var_t(v: arb) -> Jet2D:
        z = arb(0)
        return Jet2D([[v, z, z], [arb(1), z, z], [z, z, z]])

    @staticmethod
    def var_tau(v: arb) -> Jet2D:
        z = arb(0)
        return Jet2D([[v, arb(1), z], [z, z, z], [z, z, z]])

    def __add__(self, o: Jet2D) -> Jet2D:
        return Jet2D([[self.c[i][j] + o.c[i][j] for j in range(3)] for i in range(3)])

    def __sub__(self, o: Jet2D) -> Jet2D:
        return Jet2D([[self.c[i][j] - o.c[i][j] for j in range(3)] for i in range(3)])

    def scale(self, s: arb) -> Jet2D:
        return Jet2D([[self.c[i][j] * s for j in range(3)] for i in range(3)])

    def __mul__(self, o: Jet2D) -> Jet2D:
        out = [[arb(0)] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                s = arb(0)
                for i1 in range(i + 1):
                    for j1 in range(j + 1):
                        s += self.c[i1][j1] * o.c[i - i1][j - j1]
                out[i][j] = s
        return Jet2D(out)

    def inv(self) -> Jet2D:
        a0 = self.c[0][0]
        inv_a0 = arb(1) / a0
        d = Jet2D([[self.c[i][j] * inv_a0 for j in range(3)] for i in range(3)])
        d.c[0][0] = arb(0)
        d2 = d * d
        d3 = d2 * d
        d4 = d2 * d2
        return (Jet2D.const(arb(1)) - d + d2 - d3 + d4).scale(inv_a0)

    def __truediv__(self, o: Jet2D) -> Jet2D:
        return self * o.inv()

    def sqrt(self) -> Jet2D:
        a0 = self.c[0][0]
        s0 = a0.sqrt()
        inv_a0 = arb(1) / a0
        d = Jet2D([[self.c[i][j] * inv_a0 for j in range(3)] for i in range(3)])
        d.c[0][0] = arb(0)
        d2 = d * d
        d3 = d2 * d
        d4 = d2 * d2
        return (
            Jet2D.const(arb(1))
            + d.scale(arb(1) / arb(2))
            - d2.scale(arb(1) / arb(8))
            + d3.scale(arb(1) / arb(16))
            - d4.scale(arb(5) / arb(128))
        ).scale(s0)

    def poly_eval(self, coeffs: list[arb]) -> Jet2D:
        acc = Jet2D.const(arb(0))
        for c in reversed(coeffs):
            acc = acc * self + Jet2D.const(c)
        return acc


def _eval_even_series_jet(u2: Jet2D, coeffs_a: list[arb], tail_bds: list[arb]) -> Jet2D:
    a0 = u2.c[0][0]
    N = len(coeffs_a)
    derivs = [arb(0)] * 5
    for m in range(5):
        s = arb(0)
        for k in range(N - 1, m - 1, -1):
            s = s * a0 + coeffs_a[k] * arb(math.comb(k, m))
        derivs[m] = s + arb(0, tail_bds[m].upper())
    d = Jet2D([[u2.c[i][j] for j in range(3)] for i in range(3)])
    d.c[0][0] = arb(0)
    d2 = d * d
    d3 = d2 * d
    d4 = d2 * d2
    return (
        Jet2D.const(derivs[0])
        + d.scale(derivs[1])
        + d2.scale(derivs[2])
        + d3.scale(derivs[3])
        + d4.scale(derivs[4])
    )


_SINC_A = [arb((-1) ** k) / arb(math.factorial(2 * k + 1)) for k in range(14)]
_COS_A = [arb((-1) ** k) / arb(math.factorial(2 * k)) for k in range(14)]
_SINC_TAIL = [arb(math.comb(14, m)) / arb(math.factorial(29)) * arb(2) for m in range(5)]
_COS_TAIL = [arb(math.comb(14, m)) / arb(math.factorial(28)) * arb(2) for m in range(5)]


def _sinc_sq_jet(u2: Jet2D) -> Jet2D:
    return _eval_even_series_jet(u2, _SINC_A, _SINC_TAIL)


def _cos_sq_jet(u2: Jet2D) -> Jet2D:
    return _eval_even_series_jet(u2, _COS_A, _COS_TAIL)


def _bernoulli_even(n_max: int) -> list[Q]:
    B = [Q(0)] * (2 * n_max + 1)
    B[0] = Q(1)
    for m in range(1, 2 * n_max + 1):
        s = Q(0)
        for k in range(m):
            s += Q(math.comb(m + 1, k)) * B[k]
        B[m] = -s / Q(m + 1)
    return B


def _make_Q_series_coeffs(s_idx: int, n_terms: int = 18) -> list[Q]:
    B = _bernoulli_even(n_terms + 2)
    out = []
    for m in range(n_terms):
        k = m + 1
        fact2k = Q(math.factorial(2 * k))
        a_m = Q(((-1) ** (k - 1)) * (2 ** (2 * k))) * B[2 * k] / fact2k
        if s_idx == 1:
            q_m = a_m / Q(4)
        else:
            q_m = (Q(1) - Q(64) / Q(2 ** (2 * k))) * a_m / Q(4)
        out.append(-q_m / Q(2 * m + 1))
    return out


_Q1_COEFFS_Q = _make_Q_series_coeffs(1, 18)
_Q2_COEFFS_Q = _make_Q_series_coeffs(2, 18)
_Q1_COEFFS_A = [_arb_q(v) for v in _Q1_COEFFS_Q]
_Q2_COEFFS_A = [_arb_q(v) for v in _Q2_COEFFS_Q]


def _Q_jet(u2: Jet2D, s_idx: int) -> Jet2D:
    coeffs = _Q1_COEFFS_A if s_idx == 1 else _Q2_COEFFS_A
    pref = arb(1) if s_idx == 1 else arb(63)
    pi2 = arb.pi() ** 2
    N = 18
    # |c_m| <= 2 * pref / (pi^{2m+2}), on 0 <= u2 <= 1, tail bounded conservatively:
    tails = [arb(math.comb(N, m)) * arb(2) * pref / (pi2 ** (N + 1)) * arb(4) for m in range(5)]
    return _eval_even_series_jet(u2, coeffs, tails)


# ============================================================================
# Exact Bessel I_k Reduction & Arb I_0 (DLMF 11.5.2)
# ============================================================================

def exact_I_k_reduction(poly_q: list[Q]) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q]]:
    deg = len(poly_q) - 1
    J0: dict[int, dict[int, Q]] = {0: {}, 1: {}}
    J1: dict[int, dict[int, Q]] = {0: {}, 1: {1: Q(1)}}
    I0: dict[int, dict[int, Q]] = {0: {0: Q(1)}, 1: {}}
    for k in range(2, deg + 1):
        j0_k: dict[int, Q] = {2: Q(k - 1)}
        j1_k: dict[int, Q] = {1: Q(1)}
        i0_k: dict[int, Q] = {}
        fac = -Q((k - 1) ** 2)
        for m, v in J0[k - 2].items():
            j0_k[m + 2] = j0_k.get(m + 2, Q(0)) + fac * v
        for m, v in J1[k - 2].items():
            j1_k[m + 2] = j1_k.get(m + 2, Q(0)) + fac * v
        for m, v in I0[k - 2].items():
            i0_k[m + 2] = i0_k.get(m + 2, Q(0)) + fac * v
        J0[k] = {m: v for m, v in j0_k.items() if v != 0}
        J1[k] = {m: v for m, v in j1_k.items() if v != 0}
        I0[k] = {m: v for m, v in i0_k.items() if v != 0}
    cJ0: dict[int, Q] = {}
    cJ1: dict[int, Q] = {}
    cI0: dict[int, Q] = {}
    for k, ck in enumerate(poly_q):
        if ck == 0:
            continue
        for m, v in J0[k].items():
            cJ0[m] = cJ0.get(m, Q(0)) + ck * v
        for m, v in J1[k].items():
            cJ1[m] = cJ1.get(m, Q(0)) + ck * v
        for m, v in I0[k].items():
            cI0[m] = cI0.get(m, Q(0)) + ck * v
    return (
        {m: v for m, v in cJ0.items() if v != 0},
        {m: v for m, v in cJ1.items() if v != 0},
        {m: v for m, v in cI0.items() if v != 0},
    )


def exact_deriv_I_k_reduction(poly_q: list[Q]) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Exact reduction of d/db [ int_0^1 P(t) J_0(b t) dt ] via d/db of each J_0/J_1/I_0 term."""
    cJ0, cJ1, cI0 = exact_I_k_reduction(poly_q)
    dJ0: dict[int, Q] = {}
    dJ1: dict[int, Q] = {}
    dI0: dict[int, Q] = {}
    # d/db (J0 / b^m) = -J1/b^m - m*J0/b^{m+1}
    for m, v in cJ0.items():
        dJ1[m] = dJ1.get(m, Q(0)) - v
        dJ0[m + 1] = dJ0.get(m + 1, Q(0)) - Q(m) * v
    # d/db (J1 / b^m) = J0/b^m - (m+1)*J1/b^{m+1}
    for m, v in cJ1.items():
        dJ0[m] = dJ0.get(m, Q(0)) + v
        dJ1[m + 1] = dJ1.get(m + 1, Q(0)) - Q(m + 1) * v
    # d/db (I0 / b^m) = J0/b^{m+1} - (m+1)*I0/b^{m+1}
    for m, v in cI0.items():
        dJ0[m + 1] = dJ0.get(m + 1, Q(0)) + v
        dI0[m + 1] = dI0.get(m + 1, Q(0)) - Q(m + 1) * v
    return (
        {m: v for m, v in dJ0.items() if v != 0},
        {m: v for m, v in dJ1.items() if v != 0},
        {m: v for m, v in dI0.items() if v != 0},
    )


def arb_I0(b: arb) -> arb:
    if b.upper() < arb("17.5"):
        M = 95
        hb2 = (b / arb(2)) ** 2
        term = arb(1)
        s = arb(1)
        for n in range(1, M):
            term = -term * hb2 / arb(n * n)
            s += term / arb(2 * n + 1)
        rem = abs(term * hb2 / arb(M * M) / arb(2 * M + 1)) * arb(2)
        return s + arb(0, rem.upper())
    N = 10 if b.lower() <= arb(25) else 14
    s0 = arb(0)
    s1 = arb(0)
    df2 = arb(1)
    inv_b = arb(1) / b
    inv_b2 = inv_b * inv_b
    p_odd = inv_b
    for k in range(N):
        sign = arb(1) if k % 2 == 0 else arb(-1)
        s0 += sign * df2 * p_odd
        s1 += sign * df2 * arb(2 * k + 1) * p_odd * inv_b
        df2 *= arb((2 * k + 1) ** 2)
        p_odd *= inv_b2
    s0 = s0 + arb(0, (df2 * p_odd).upper())
    s1 = s1 + arb(0, (df2 * arb(2 * N + 1) * p_odd * inv_b).upper())
    return inv_b + b.bessel_j(1) * s0 - b.bessel_j(0) * s1


def eval_reduced(cJ0: dict[int, Q], cJ1: dict[int, Q], cI0: dict[int, Q], b: arb, J0: arb, J1: arb, I0: arb) -> arb:
    tot = arb(0)
    for m, v in cJ0.items():
        tot += _arb_q(v) * J0 / (b ** m)
    for m, v in cJ1.items():
        tot += _arb_q(v) * J1 / (b ** m)
    for m, v in cI0.items():
        tot += _arb_q(v) * I0 / (b ** m)
    return tot


def eval_poly_J0_small_b(poly_q: list[Q], b: arb) -> arb:
    """Exact series int_0^1 P(t) J_0(b t) dt = sum_{n>=0} (-1)^n (b/2)^{2n}/(n!^2) * int_0^1 P(t) t^{2n} dt."""
    M = 80
    hb2 = (b / arb(2)) ** 2
    s = arb(0)
    c_a = [_arb_q(v) for v in poly_q]
    term = arb(1)
    for n in range(M):
        mom = arb(0)
        for k, ck in enumerate(c_a):
            mom += ck / arb(k + 2 * n + 1)
        s += term * mom
        term = -term * hb2 / arb((n + 1) ** 2)
    # Remainder bound:
    abs_sum = sum(abs(ck) for ck in c_a)
    rem = abs(term) * abs_sum * arb(2)
    return s + arb(0, rem.upper())


def int_t_abs_poly_ub(poly_q: list[Q]) -> arb:
    c_a = [_arb_q(v) for v in poly_q]
    tot = arb(0)
    N = 100
    h = arb(1) / arb(N)
    for k in range(N):
        mid = (arb(k) + arb("0.5")) * h
        tb = mid + arb(0, (h / arb(2)).upper())
        tot += (tb * abs(poly_eval_arb(c_a, tb))).upper() * h
    return tot.upper()


def certify_sup_sqrt_z_J1() -> arb:
    """Certify C_J1 >= sup_{z>0} sqrt(z) |J_1(z)| via mean-value Arb on [0, 10] + Nicholson DLMF 10.9.30 on [10, inf)."""
    sup_ub = arb(0)
    N = 500
    h = arb(10) / arb(N)
    for k in range(N):
        a = arb(k) * h
        b = arb(k + 1) * h
        mid = (a + b) / arb(2)
        rad = (h / arb(2)).upper()
        # |J_1(z)| <= |J_1(mid)| + rad since |J_1'| <= 1
        val = b.sqrt() * (abs(mid.bessel_j(1)) + rad)
        if val.upper() > sup_ub:
            sup_ub = val.upper()
    z10 = arb(10)
    tail_ub = (z10.sqrt() * (z10.bessel_j(1) ** 2 + z10.bessel_y(1) ** 2).sqrt()).upper()
    return sup_ub if sup_ub > tail_ub else tail_ub


def get_W_tot_polys(phig: list[Q], phi0: list[Q]) -> dict[int, list[Q]]:
    """Exact polynomial kernels W_1^{tot}(p) and W_2^{tot}(p) for B_s^{tot}(b) = int_0^1 W_s^{tot}(p) J_0(b p) dp."""
    phip = poly_diff(phig)
    p_phi0 = [Q(0)] + list(phi0)
    bop0 = poly_diff([Q(0)] + poly_diff(p_phi0))
    res: dict[int, list[Q]] = {}
    for s_idx, m_s, c0, sgn0 in ((1, Q(5), Q(1, 12), Q(1, 4)), (2, Q(11), Q(-47, 12), Q(-1, 4))):
        t1 = poly_mul(phip, [Q(0), Q(1, 6), Q(0), Q(-1, 6)])
        t2 = poly_mul(phig, [Q(1, 6), Q(0), m_s / Q(6)])
        phi_s1 = poly_add(t1, t2)
        assert phi_s1[0] == 0
        g = phi_s1[1:]
        bop = poly_diff([Q(0)] + poly_diff(g))
        tphip = poly_diff([Q(0)] + phig)
        Wg = poly_add(poly_scale(bop, Q(-1, 4)), poly_scale(tphip, -c0 / Q(2)))
        res[s_idx] = poly_add(Wg, poly_scale(bop0, sgn0))
    return res


# ============================================================================
# Stage R_low: Exact rational + 50-digit Arb certification for ALL 0 <= l <= 200, x in [0, 1]
# ============================================================================

def _precompute_legendre_and_jacobi_polys(L_max: int) -> tuple[dict[int, list[Q]], dict[int, list[Q]]]:
    """Exact rational coefficients of P_l(1 - 2y) [even l <= L_max] and P_{l-2}^{(0,4)}(1 - 2y) [2 <= l <= L_max]."""
    one_m_2y = [Q(1), Q(-2)]
    P_prev2 = [Q(1)]
    P_prev1 = [Q(1), Q(-2)]
    Pl_even: dict[int, list[Q]] = {0: P_prev2}
    for l in range(2, L_max + 1):
        t1 = poly_scale(poly_mul(one_m_2y, P_prev1), Q(2 * l - 1, l))
        t2 = poly_scale(P_prev2, Q(-(l - 1), l))
        Pl = poly_add(t1, t2)
        if l % 2 == 0:
            Pl_even[l] = Pl
        P_prev2, P_prev1 = P_prev1, Pl

    J_prev2 = [Q(1)]
    J_prev1 = [Q(1), Q(-6)]
    J_all: dict[int, list[Q]] = {2: J_prev2, 3: J_prev1}
    for n in range(1, L_max - 2):
        # 2(n+1)(n+5)(2n+4) P_{n+1} = (2n+5)[(2n+4)(2n+6)(1-2y) - 16] P_n - 2n(n+4)(2n+6) P_{n-1}
        denom = Q(2 * (n + 1) * (n + 5) * (2 * n + 4))
        c_const = Q((2 * n + 5) * ((2 * n + 4) * (2 * n + 6) - 16)) / denom
        c_y = Q((2 * n + 5) * (-2 * (2 * n + 4) * (2 * n + 6))) / denom
        c_prev = Q(-2 * n * (n + 4) * (2 * n + 6)) / denom
        Jn1 = poly_add(poly_mul([c_const, c_y], J_prev1), poly_scale(J_prev2, c_prev))
        J_all[n + 3] = Jn1
        J_prev2, J_prev1 = J_prev1, Jn1
    return Pl_even, J_all


def _arb_int_poly_div_1pxp2(poly_q: list[Q], x: arb) -> arb:
    """Exact 50-digit Arb enclosure of int_0^1 P(p) / (1 + x p^2) dp for x in [0, 1].

    Uses hybrid:
      - x <= 1/4: exact K=44 alternating geometric series with rigorous <= 4^{-44} remainder,
      - x >= 1/4: exact closed-form reduction to arctan(sqrt(x))/sqrt(x) & ln(1+x)/(2x) (0 remainder!).
    """
    if x.upper() <= arb("0.26"):
        K = 44
        s = arb(0)
        xp = arb(1)
        sgn = arb(1)
        for j in range(K):
            mom = arb(0)
            for k, ck in enumerate(poly_q):
                if ck != 0:
                    mom += _arb_q(ck) / arb(k + 2 * j + 1)
            s += sgn * xp * mom
            xp *= x
            sgn = -sgn
        # Remainder bound: x^K * sum |c_k| / (k + 2K + 1)
        rem_ub = arb(0)
        for k, ck in enumerate(poly_q):
            if ck != 0:
                rem_ub += abs(_arb_q(ck)) / arb(k + 2 * K + 1)
        rem = (xp * rem_ub).upper()
        return s + arb(0, rem)

    # Exact closed-form reduction on x >= 1/4: evaluate at exact midpoint (zero radius!) + global |F'(x)| * rad!
    mid = x.mid()
    rad = x.rad()
    deg = len(poly_q) - 1
    I = [arb(0)] * (deg + 1)
    sx = mid.sqrt()
    I[0] = sx.atan() / sx
    if deg >= 1:
        I[1] = (arb(1) + mid).log() / (arb(2) * mid)
    inv_x = arb(1) / mid
    for k in range(2, deg + 1):
        I[k] = (arb(1) / arb(k - 1) - I[k - 2]) * inv_x
    tot = arb(0)
    for k, ck in enumerate(poly_q):
        if ck != 0:
            tot += _arb_q(ck) * I[k]
    if rad > arb(0):
        # Rigorous Lipschitz bound |d/dx int_0^1 P(p)/(1+xp^2) dp| <= int_0^1 p^2 |P(p)| dp (zero-wrapping Taylor shift!):
        pa = arb_poly([_arb_q(v) for v in poly_q])
        lip = arb(0)
        h = arb(1) / arb(128)
        for j in range(128):
            pb = (arb(j) + arb("0.5")) * h + arb(0, (h / arb(2)).upper())
            lip += (pb * pb * abs(_arb_poly_eval_safe(pa, pb))).upper() * h
        tot = tot + arb(0, (lip * rad).upper())
    return tot


def _arb_certify_poly_pos_on_01(P_arb: arb_poly, smooth_fn=None, smooth_dfn=None, max_depth: int = 22) -> tuple[bool, float, int]:
    """Certify P_arb(x) [+ smooth_fn(x)] > 0 for ALL x in [0, 1] using C-level FLINT Taylor-shift enclosure!

    On each interval [a, b] with midpoint m and radius r, Q(h) = P_arb(m + h) = P_arb(arb_poly([m, 1])) cancels
    high-degree alternating monomial coefficients EXACTLY at m before evaluating Q(0 +- r), eliminating the
    interval-arithmetic dependency blowup for degree-200 Legendre/Jacobi polynomials!
    """
    stack: list[tuple[arb, arb, int]] = []
    # Split cleanly at 0.25 so smooth hybrid evaluator never straddles its 0.26 branch threshold!
    init_pts = [arb(0), arb("0.05"), arb("0.125"), arb("0.25"), arb("0.5"), arb("0.75"), arb(1)]
    for i in range(len(init_pts) - 2, -1, -1):
        stack.append((init_pts[i], init_pts[i + 1], 0))
    panels = 0
    min_lb = arb("1e9")
    one = arb(1)
    while stack:
        a, b, depth = stack.pop()
        mid = (a + b) / arb(2)
        rad = ((b - a) / arb(2)).upper()
        h_ball = arb(0, rad)
        q_shift = P_arb(arb_poly([mid, one]))
        val = q_shift(h_ball)
        if smooth_fn is not None:
            x_ball = mid + h_ball
            val = val + smooth_fn(mid) + smooth_dfn(x_ball) * h_ball
        lb = val.lower()
        if lb > arb(0):
            panels += 1
            if lb < min_lb:
                min_lb = lb
            continue
        if depth >= max_depth:
            return False, float(lb), panels
        stack.append((mid, b, depth + 1))
        stack.append((a, mid, depth + 1))
    return True, float(min_lb), panels


def certify_R_low_for_ray(
    ray: dict[str, Any], Pl_even: dict[int, list[Q]], J_all: dict[int, list[Q]], L_cut: int = 200
) -> dict[str, Any]:
    """Certify ALL 0 <= l <= L_cut across ALL x in [0, 1] for BOTH Ig1 - I01 and Ig2 - I02.

    Uses ctx.dps = 200 + C-level flint.arb_poly Taylor-shift enclosure inside R_low so degree-200 polynomials
    (~10^116 monomial magnitude) retain >80 digits of precision with zero dependency blowup!
    """
    old_dps = ctx.dps
    ctx.dps = 200
    try:
        phig = ray["phi_g_q"]
        phi0 = ray["phi_0_q"]
        mu_moms = [sum(phig[i] / Q(i + 2 * k + 1) for i in range(len(phig))) for k in range(L_cut + 3)]
        psi_moms = [sum(phi0[i] / Q(i + 2 * k + 1) for i in range(len(phi0))) for k in range(L_cut + 3)]

        # --- Channel 1 (even l = 0, 2, 4, ..., L_cut): EXACT polynomial in x! ---
        ig1_min_lb = float(_arb_q(ray["mu0_q"]).lower())
        ig1_all_ok = bool(ray["mu0_q"] > 0)
        ig1_panels = 0
        for l in range(2, L_cut + 1, 2):
            Pl = Pl_even[l]
            num_g = poly_add(Pl, [Q(0), Q(-1)])
            qg_y = poly_div_one_minus_y(num_g)
            t_a = [Q(0), Q(0), Q(l * (l + 1)), Q(-l * (l + 1))]
            one_m_Pl = poly_add([Q(1)], poly_scale(Pl, Q(-1)))
            t_b = [Q(0)] + poly_scale(one_m_Pl, Q(-1))
            num_0 = poly_add(t_a, t_b)
            q0_y = poly_div_one_minus_y(poly_div_one_minus_y(num_0))

            deg_x = max(len(qg_y), len(q0_y))
            Q1_q = [Q(0)] * deg_x
            for k, v in enumerate(qg_y):
                Q1_q[k] += v * mu_moms[k]
            for k, v in enumerate(q0_y):
                Q1_q[k] -= v * psi_moms[k]
            assert Q1_q[0] == ray["mu0_q"]

            P_arb = arb_poly([_arb_q(v) for v in Q1_q])
            ok, mlb, pn = _arb_certify_poly_pos_on_01(P_arb)
            ig1_panels += pn
            if not ok:
                ig1_all_ok = False
                break
            if mlb < ig1_min_lb:
                ig1_min_lb = mlb

        # --- Channel 2 (ALL l = 2, 3, ..., L_cut): exact arb_poly Taylor-shift + smooth Arb part! ---
        poly_A = [Q(0)] * 4 + poly_add(poly_scale(phig, Q(-1)), poly_scale(phi0, Q(-6)))
        poly_B = [Q(0)] * 6 + poly_scale(phi0, Q(-1))

        def _deriv_kernel(poly_p: list[Q]) -> list[Q]:
            R = [Q(0), Q(0)] + poly_p
            assert sum(R, Q(0)) == 0
            pRp = [Q(0)] + poly_diff(R)
            return poly_scale(poly_add(R, poly_scale(pRp, Q(-1))), Q(-1, 2))

        poly_dA = _deriv_kernel(poly_A)
        poly_dB = _deriv_kernel(poly_B)

        def _make_smooth_eval(pq: list[Q]):
            K = 44
            ser_coeffs = []
            for j in range(K):
                mom = sum(pq[k] / Q(k + 2 * j + 1) for k in range(len(pq)) if pq[k] != 0)
                ser_coeffs.append(_arb_q(mom if j % 2 == 0 else -mom))
            ser_poly = arb_poly(ser_coeffs)
            rem_c = sum(abs(_arb_q(pq[k])) / arb(k + 2 * K + 1) for k in range(len(pq)) if pq[k] != 0)
            pq_a = [_arb_q(v) for v in pq]

            def ev(x: arb) -> arb:
                if x.upper() <= arb("0.26"):
                    rem = ((x ** K) * rem_c).upper()
                    return ser_poly(x) + arb(0, rem)
                deg = len(pq_a) - 1
                I = [arb(0)] * (deg + 1)
                sx = x.sqrt()
                I[0] = sx.atan() / sx
                if deg >= 1:
                    I[1] = (arb(1) + x).log() / (arb(2) * x)
                inv_x = arb(1) / x
                for k in range(2, deg + 1):
                    I[k] = (arb(1) / arb(k - 1) - I[k - 2]) * inv_x
                tot = arb(0)
                for k, ck in enumerate(pq_a):
                    if ck != 0:
                        tot += ck * I[k]
                return tot

            return ev

        ev_A = _make_smooth_eval(poly_A)
        ev_B = _make_smooth_eval(poly_B)
        ev_dA = _make_smooth_eval(poly_dA)
        ev_dB = _make_smooth_eval(poly_dB)

        # Rigorous global upper bounds on |F_A'(x)|, |F_B'(x)|, |F_A''(x)|, |F_B''(x)| for x in [0, 1]:
        # Since F(x) = int_0^1 P(p)/(1 + x p^2) dp, |F'(x)| <= int_0^1 p^2 |P(p)| dp and |F''(x)| <= 2 int_0^1 p^4 |P(p)| dp!
        def _int_pk_abs(pq: list[Q], p_pow: int) -> arb:
            pa = [_arb_q(v) for v in pq]
            tot = arb(0)
            N = 100
            h = arb(1) / arb(N)
            for j in range(N):
                pb = (arb(j) + arb("0.5")) * h + arb(0, (h / arb(2)).upper())
                tot += ((pb ** p_pow) * abs(poly_eval_arb(pa, pb))).upper() * h
            return tot.upper()

        M_dA = _int_pk_abs(poly_A, 2)
        M_dB = _int_pk_abs(poly_B, 2)
        M_ddA = (arb(2) * _int_pk_abs(poly_A, 4)).upper()
        M_ddB = (arb(2) * _int_pk_abs(poly_B, 4)).upper()

        ig2_min_lb = 1e9
        ig2_all_ok = True
        ig2_panels = 0
        one = arb(1)
        for l in range(2, L_cut + 1):
            Jl = J_all[l]
            P_q = [Q(0)] * (len(Jl) + 1)
            for k, v in enumerate(Jl):
                P_q[k] += v * mu_moms[k]
                P_q[k + 1] += v * psi_moms[k + 1]
            P_arb = arb_poly([_arb_q(v) for v in P_q])
            ll1 = arb(l * (l + 1))

            # Adaptive Taylor-shift certification with zero-wrapping point-centered smooth enclosure:
            stack: list[tuple[arb, arb, int]] = []
            init_pts = [arb(0), arb("0.05"), arb("0.125"), arb("0.25"), arb("0.5"), arb("0.75"), one]
            for idx in range(len(init_pts) - 2, -1, -1):
                stack.append((init_pts[idx], init_pts[idx + 1], 0))
            l_panels = 0
            l_min_lb = arb("1e9")
            l_ok = True
            while stack:
                a, b, depth = stack.pop()
                mid = (a + b) / arb(2)
                rad = ((b - a) / arb(2)).upper()
                h_ball = arb(0, rad)
                x_ball = mid + h_ball
                # 1. Polynomial part via C-level FLINT Taylor-shift at mid: P(m+h) = q0 + q1*h + h^2 * Q_tail(h)
                q_shift = P_arb(arb_poly([mid, one]))
                qc = q_shift.coeffs()
                q0 = qc[0] if len(qc) > 0 else arb(0)
                q1 = qc[1] if len(qc) > 1 else arb(0)
                q_tail = (h_ball * h_ball) * arb_poly(qc[2:])(h_ball) if len(qc) > 2 else arb(0)
                # 2. Smooth part Taylor expansion at exact point mid (zero radius!) with Lagrange 2nd-deriv remainder:
                #    Combines (q1 + dsm_mid)*h_ball BEFORE interval multiplication, eliminating P'(m)+S'(m) wrapping!
                fA_m, fB_m = ev_A(mid), ev_B(mid)
                dfA_m, dfB_m = ev_dA(mid), ev_dB(mid)
                mid2 = mid * mid
                sm_mid = mid2 * fA_m + ll1 * mid2 * mid * fB_m
                dsm_mid = (arb(2) * mid * fA_m + mid2 * dfA_m) + ll1 * (arb(3) * mid2 * fB_m + mid2 * mid * dfB_m)
                fA_b = fA_m + arb(0, (M_dA * rad).upper())
                fB_b = fB_m + arb(0, (M_dB * rad).upper())
                dfA_b = dfA_m + arb(0, (M_ddA * rad).upper())
                dfB_b = dfB_m + arb(0, (M_ddB * rad).upper())
                ddfA_b = arb(0, M_ddA)
                ddfB_b = arb(0, M_ddB)
                xb2 = x_ball * x_ball
                ddsm_b = (
                    (arb(2) * fA_b + arb(4) * x_ball * dfA_b + xb2 * ddfA_b)
                    + ll1 * (arb(6) * x_ball * fB_b + arb(6) * xb2 * dfB_b + xb2 * x_ball * ddfB_b)
                )
                r2_half = (rad * rad / arb(2)).upper()
                val = (q0 + sm_mid) + (q1 + dsm_mid) * h_ball + q_tail + ddsm_b * arb(0, r2_half)
                lb = val.lower()
                if lb > arb(0):
                    l_panels += 1
                    if lb < l_min_lb:
                        l_min_lb = lb
                    continue
                if depth >= 22:
                    l_ok = False
                    break
                stack.append((mid, b, depth + 1))
                stack.append((a, mid, depth + 1))
            ig2_panels += l_panels
            if not l_ok:
                ig2_all_ok = False
                break
            if float(l_min_lb) < ig2_min_lb:
                ig2_min_lb = float(l_min_lb)

        return {
            "L_cut": L_cut,
            "ig1_certified": ig1_all_ok,
            "ig1_min_lb": ig1_min_lb,
            "ig1_panels_total": ig1_panels,
            "ig2_certified": ig2_all_ok,
            "ig2_min_lb": ig2_min_lb,
            "ig2_panels_total": ig2_panels,
        }
    finally:
        ctx.dps = old_dps


# ============================================================================
# Stage T2: ALL l > 200, ALL x in [x0, 1] (BOTH Ig1 - I01 and Ig2 - I02!)
# ============================================================================

def _four_step_jacobi_exact(phi_q: list[Q]) -> tuple[Q, dict[int, Q]]:
    """Exact general 4-step Jacobi beta-lowering ladder on any Phi(p) divisible by p*(1-p)^3."""
    def apply_op(g: dict[int, Q]) -> dict[int, Q]:
        out: dict[int, Q] = {}
        for k, v in g.items():
            if k != 0 and v != 0:
                out[k - 2] = out.get(k - 2, Q(0)) - Q(k) * v
        return {k: v for k, v in out.items() if v != 0}

    g0 = {k - 1: v for k, v in enumerate(phi_q) if k >= 1 and v != 0}
    g1 = apply_op(g0)
    g2 = apply_op(g1)
    g3 = apply_op(g2)
    assert sum(g0.values(), Q(0)) == 0 and sum(g1.values(), Q(0)) == 0 and sum(g2.values(), Q(0)) == 0
    bdy = sum(g3.values(), Q(0))
    integ: dict[int, Q] = {}
    for k, v in g3.items():
        if k != 0 and v != 0:
            pw = k + 7
            assert pw >= 2
            integ[pw] = integ.get(pw, Q(0)) - Q(k) * v
    return bdy, {k: v for k, v in integ.items() if v != 0}


def certify_T2_for_ray(
    ray: dict[str, Any], ell_min_ig1: int = 202, ell_min_ig2: int = 201, x0_ig1: Q = Q(1, 10), x0_ig2: Q = Q(1, 10)
) -> dict[str, Any]:
    """Certify T2 for ALL l >= ell_min and ALL x in [x0, 1]:
    - Ig1 - I01: exact 1-IBP Legendre-ODE + trivial |P_l| <= 1 (no Bernstein inequality needed!).
    - Ig2 - I02: exact 4-step Jacobi antiderivative ladder + SO(3) unitarity |d^l_{2,-2}| <= 1 + Szego.
    """
    phig = ray["phi_g_q"]
    phi0 = ray["phi_0_q"]
    assert phig[0] == 0 and phi0[0] == 0

    # --- Channel 1 (Ig1 - I01) ---
    # Exact non-oscillatory part:
    #   N_1(l, x) = x^2 * int_0^1 p^4 [ -phi_g/(1-xp^2) + (2-xp^2) phi_0 / (1-xp^2)^2 ] dp
    #             + l(l+1) * x^3 * int_0^1 p^6 (-phi_0) / (1 - x p^2) dp
    # Write phi_g(p) = (1-p)^3 R_g(p), phi_0(p) = (1-p)^3 R_0(p), so (1-p)/(1-xp^2) <= 1/(1+p) <= 1 is smooth!
    # Exact polynomial quotients after dividing out (1-p):
    #   P_g = phi_g / p, P_2 = p * phi_0
    Pg_q = phig[1:]
    P2_q = [Q(0)] + phi0  # p * phi_0(p) = (1-p)^3 * p^2 * (d1 + d2 p + d3 p^2 + d4 p^3)

    # Exact 1-IBP kernels:
    #   Hg(p, x) = (p Pg')' + 2 x (p^2 Pg)' / (1-xp^2) + 4 x^2 p^3 Pg / (1-xp^2)^2
    #   H0(p, x) = x * [ (p P2')'/(1-xp^2) + 2 x p^2 P2'/(1-xp^2)^2 + 4 x (p^2 P2)'/(1-xp^2)^2 + 16 x^2 p^3 P2/(1-xp^2)^3 ]
    # Factor out exact (1-p)^k from every numerator so (1-p)/(1-xp^2) is cancellation-free even at x=1, p=1!
    t_g0 = poly_diff([Q(0)] + poly_diff(Pg_q))
    t_g1_div1 = poly_div_one_minus_y(poly_diff([Q(0), Q(0)] + Pg_q))
    t_g2_div2 = poly_div_one_minus_y(poly_div_one_minus_y([Q(0), Q(0), Q(0)] + Pg_q))

    t_00_div1 = poly_div_one_minus_y(poly_diff([Q(0)] + poly_diff(P2_q)))
    t_01_div2 = poly_div_one_minus_y(poly_div_one_minus_y([Q(0), Q(0)] + poly_diff(P2_q)))
    t_02_div2 = poly_div_one_minus_y(poly_div_one_minus_y(poly_diff([Q(0), Q(0)] + P2_q)))
    t_03_div3 = poly_div_one_minus_y(poly_div_one_minus_y(poly_div_one_minus_y([Q(0), Q(0), Q(0)] + P2_q)))

    # Also factor (1-p) out of N_1 integrands so N_1 is 100% smooth on [x0, 1] including x=1!
    phig_div1 = poly_div_one_minus_y(phig)
    phi0_div1 = poly_div_one_minus_y(phi0)
    phi0_div2 = poly_div_one_minus_y(phi0_div1)

    t_g0_a = [_arb_q(v) for v in t_g0]
    t_g1_a = [_arb_q(v) for v in t_g1_div1]
    t_g2_a = [_arb_q(v) for v in t_g2_div2]
    t_00_a = [_arb_q(v) for v in t_00_div1]
    t_01_a = [_arb_q(v) for v in t_01_div2]
    t_02_a = [_arb_q(v) for v in t_02_div2]
    t_03_a = [_arb_q(v) for v in t_03_div3]
    phig_d1_a = [_arb_q(v) for v in phig_div1]
    phi0_d1_a = [_arb_q(v) for v in phi0_div1]
    phi0_d2_a = [_arb_q(v) for v in phi0_div2]

    # Sweep x in [x0_ig1, 1] in 32 Arb intervals (and p in [0, 1] in 64 Arb intervals)!
    # Notice: for p_ball in [0, 1] and x_ball in [xa, xb], ratio r = (1 - p) / (1 - x p^2) has EXACT monotone bounds:
    # Since 1 - x p^2 >= 1 - xb * p^2, on p in [pa, pb]:
    #   (1 - pb) / (1 - xa * pa^2) <= r <= (1 - pa) / (1 - xb * pb^2)  [wait: at xb=1, pb=1: 1-p <= 1-p^2 = (1-p)(1+p) => r <= 1/(1+pa)!]
    # Better exact monotone bound for r(p, x) = (1 - p)/(1 - x p^2) on [pa, pb] x [xa, xb]:
    #   r is strictly INCREASING in x (since p^2 >= 0), so:
    #     r(p, xa) <= r(p, x) <= r(p, xb) <= r(p, 1) = 1/(1 + p)!
    #   And at fixed x in [0, 1], dr/dp = (-1 + 2xp - xp^2)/(1-xp^2)^2 = -(1 - 2xp + xp^2)/(1-xp^2)^2 <= 0 because
    #   1 - 2xp + xp^2 = (1 - x) + x(1 - p)^2 >= 0!!
    #   SO r(p, x) IS STRICTLY DECREASING IN p AND STRICTLY INCREASING IN x EVERYWHERE ON [0, 1]^2!!
    #   Therefore on [pa, pb] x [xa, xb], r(p, x) lies EXACTLY in [ r(pb, xa), r(pa, xb) ]!!
    def r_box(pa: arb, pb: arb, xa: arb, xb: arb) -> arb:
        lo = arb(0) if pb == arb(1) else (arb(1) - pb) / (arb(1) - xa * pb * pb)
        hi = arb(1) / (arb(1) + pa) if (pa == arb(1) and xb == arb(1)) else (arb(1) - pa) / (arb(1) - xb * pa * pa)
        # Ensure exact enclosure:
        lo_l = lo.lower()
        hi_u = hi.upper()
        return (lo_l + hi_u) / arb(2) + arb(0, ((hi_u - lo_l) / arb(2)).upper())

    ll1_min_1 = arb(ell_min_ig1 * (ell_min_ig1 + 1))
    x0_1_a = _arb_q(x0_ig1)
    Nx1, Np1 = 64, 320
    ig1_min_margin = arb("1e9")
    ig1_min_M1_over_x3 = arb("1e9")
    hp1 = arb(1) / arb(Np1)
    p_grid = [(arb(j) * hp1, arb(j + 1) * hp1) for j in range(Np1)]
    p_balls = [(pa + pb) / arb(2) + arb(0, (hp1 / arb(2)).upper()) for pa, pb in p_grid]
    # Precompute polynomial balls on p_balls once:
    pg_d1_vals = [poly_eval_arb(phig_d1_a, pb) for pb in p_balls]
    p0_d1_vals = [poly_eval_arb(phi0_d1_a, pb) for pb in p_balls]
    p0_d2_vals = [poly_eval_arb(phi0_d2_a, pb) for pb in p_balls]
    tg0_vals = [poly_eval_arb(t_g0_a, pb) for pb in p_balls]
    tg1_vals = [poly_eval_arb(t_g1_a, pb) for pb in p_balls]
    tg2_vals = [poly_eval_arb(t_g2_a, pb) for pb in p_balls]
    t00_vals = [poly_eval_arb(t_00_a, pb) for pb in p_balls]
    t01_vals = [poly_eval_arb(t_01_a, pb) for pb in p_balls]
    t02_vals = [poly_eval_arb(t_02_a, pb) for pb in p_balls]
    t03_vals = [poly_eval_arb(t_03_a, pb) for pb in p_balls]

    for ix in range(Nx1):
        xa = x0_1_a + (arb(1) - x0_1_a) * arb(ix) / arb(Nx1)
        xb = x0_1_a + (arb(1) - x0_1_a) * arb(ix + 1) / arb(Nx1)
        x_ball = (xa + xb) / arb(2) + arb(0, ((xb - xa) / arb(2)).upper())
        x2_ball = x_ball * x_ball
        M1_div_x3 = arb(0)
        A1_val = arb(0)
        int_abs_H = arb(0)
        for j in range(Np1):
            pa, pb = p_grid[j]
            p_b = p_balls[j]
            p2 = p_b * p_b
            p3 = p2 * p_b
            p4 = p2 * p2
            p6 = p4 * p2
            rb = r_box(pa, pb, xa, xb)
            rb2 = rb * rb
            rb3 = rb2 * rb

            M1_div_x3 += (-p6 * p0_d1_vals[j] * rb) * hp1
            A1_val += x2_ball * p4 * (-pg_d1_vals[j] * rb + (arb(2) - x_ball * p2) * p0_d2_vals[j] * rb2) * hp1
            Hg = tg0_vals[j] + arb(2) * x_ball * tg1_vals[j] * rb + arb(4) * x2_ball * tg2_vals[j] * rb2
            H0 = x_ball * (
                t00_vals[j] * rb
                + arb(2) * x_ball * t01_vals[j] * rb2
                + arb(4) * x_ball * t02_vals[j] * rb2
                + arb(16) * x2_ball * t03_vals[j] * rb3
            )
            int_abs_H += abs(Hg - H0).upper() * hp1

        m1_lb = M1_div_x3.lower()
        if m1_lb < ig1_min_M1_over_x3:
            ig1_min_M1_over_x3 = m1_lb
        # Since M1_div_x3 > 0, l(l+1)*x^3*M1_div_x3 is INCREASING in l! So l = ell_min_ig1 is the worst case for ALL l >= ell_min_ig1!
        # And |L1| <= int_abs_H / (4 * xa * ll1_min_1) is DECREASING in l!
        n1_lb = (ll1_min_1 * (xa ** 3) * m1_lb + A1_val).lower()
        l1_ub = (int_abs_H / (arb(4) * xa * ll1_min_1)).upper()
        margin = (n1_lb - l1_ub).lower()
        if margin < ig1_min_margin:
            ig1_min_margin = margin

    t2_ig1_ok = bool(ig1_min_M1_over_x3 > arb(0) and ig1_min_margin > arb(0))

    # --- Channel 2 (Ig2 - I02): Exact 4-step Jacobi ladder + SO(3) unitarity |d^l_{2,-2}| <= 1 + Szego! ---
    bdy_g, integ_g = _four_step_jacobi_exact(phig)
    p2_phi0 = [Q(0), Q(0)] + phi0
    bdy_0, integ_0 = _four_step_jacobi_exact(p2_phi0)
    assert 2 not in integ_0  # p^2*phi_0 has only powers >= 4 after 4-step ladder!

    # Bound int_0^1 |sum_{k>=4} a_k p^{k-4}| dp on 200 subintervals for both g and 0:
    def _int_abs_kge4(integ_d: dict[int, Q]) -> arb:
        tot = arb(0)
        h = arb(1) / arb(200)
        for j in range(200):
            pb = (arb(j) + arb("0.5")) * h + arb(0, (h / arb(2)).upper())
            s = arb(0)
            for k, v in integ_d.items():
                if k >= 4:
                    s += _arb_q(v) * (pb ** (k - 4))
            tot += abs(s).upper() * h
        return tot.upper()

    D_l_min = arb((ell_min_ig2 - 1) * ell_min_ig2 * (ell_min_ig2 + 1) * (ell_min_ig2 + 2))
    C_g_inv2 = (abs(_arb_q(bdy_g)) + _int_abs_kge4(integ_g)) / (arb(16) * D_l_min)
    a2_g = integ_g.get(2, Q(0))
    C_g_inv32 = abs(_arb_q(a2_g)) / (arb(12) * (arb(24) ** arb("0.25")) * (D_l_min ** arb("0.75")))
    C_0_inv1 = (abs(_arb_q(bdy_0)) + _int_abs_kge4(integ_0)) / (arb(16) * D_l_min)

    # Exact non-oscillatory part N_2(l, x) = x^2 * S_A(x) + l(l+1) * x^3 * S_B(x):
    poly_A = [Q(0)] * 4 + poly_add(poly_scale(phig, Q(-1)), poly_scale(phi0, Q(-6)))
    poly_B = [Q(0)] * 6 + poly_scale(phi0, Q(-1))

    ll1_min_2 = arb(ell_min_ig2 * (ell_min_ig2 + 1))
    x0_2_a = _arb_q(x0_ig2)
    Nx2 = 40
    ig2_min_margin = arb("1e9")
    ig2_min_M2_over_x3 = arb("1e9")
    for ix in range(Nx2):
        xa = x0_2_a + (arb(1) - x0_2_a) * arb(ix) / arb(Nx2)
        xb = x0_2_a + (arb(1) - x0_2_a) * arb(ix + 1) / arb(Nx2)
        x_ball = (xa + xb) / arb(2) + arb(0, ((xb - xa) / arb(2)).upper())
        # Avoid straddling 0.25 inside _arb_int_poly_div_1pxp2:
        if xa < arb("0.25") < xb:
            sub_intervals = [(xa, arb("0.25")), (arb("0.25"), xb)]
        else:
            sub_intervals = [(xa, xb)]
        for sa, sb in sub_intervals:
            s_ball = (sa + sb) / arb(2) + arb(0, ((sb - sa) / arb(2)).upper())
            sB_val = _arb_int_poly_div_1pxp2(poly_B, s_ball)
            sA_val = _arb_int_poly_div_1pxp2(poly_A, s_ball)
            m2_lb = sB_val.lower()
            if m2_lb < ig2_min_M2_over_x3:
                ig2_min_M2_over_x3 = m2_lb
            n2_lb = (ll1_min_2 * (sa ** 3) * m2_lb + (s_ball * s_ball) * sA_val).lower()
            l2_ub = (C_g_inv2 / (sa * sa) + C_g_inv32 / (sa ** arb("1.5")) + C_0_inv1 / sa).upper()
            margin = (n2_lb - l2_ub).lower()
            if margin < ig2_min_margin:
                ig2_min_margin = margin

    t2_ig2_ok = bool(ig2_min_M2_over_x3 > arb(0) and ig2_min_margin > arb(0))
    return {
        "x0_ig1": str(x0_ig1),
        "x0_ig2": str(x0_ig2),
        "ig1_min_M1_over_x3_lb": float(ig1_min_M1_over_x3),
        "ig1_min_margin_on_x0_to_1": float(ig1_min_margin),
        "t2_ig1_certified": t2_ig1_ok,
        "ig2_min_M2_over_x3_lb": float(ig2_min_M2_over_x3),
        "ig2_min_margin_on_x0_to_1": float(ig2_min_margin),
        "t2_ig2_certified": t2_ig2_ok,
    }


# ============================================================================
# Stage T3: ALL l > 200, ALL x in (0, x0], ALL b_tilde in [0, infinity)
# ============================================================================

def compute_rigorous_K4_and_growth(
    ray: dict[str, Any], s_idx: int, x0: Q, ell_min: int, C_J1: arb
) -> dict[str, Any]:
    """Compute rigorous combined Jet2D + Liouville-Green Gronwall remainder K_tot * b^{3/2} / nu^4
    AND exact non-oscillatory growth c_{6,s} * b^6 / nu^4 + c_{4,s} * b^4 / nu^4 on ALL x in (0, x0]!
    """
    x0_a = _arb_q(x0)
    th0 = arb(2) * x0_a.sqrt().asin()
    tau0 = th0 * th0
    nu_min = arb(ell_min) + arb("0.5")

    # 1. Liouville-Green Gronwall constants (identical to audited 3fcc1d44!)
    coeffs_a = _Q1_COEFFS_A if s_idx == 1 else _Q2_COEFFS_A
    N_ser = 18
    pi2 = arb.pi() ** 2
    pref_s = arb(1) if s_idx == 1 else arb(63)
    q_tail_ub = arb(2) * pref_s / pi2 * arb(2 * N_ser + 1) * ((tau0 / pi2) ** N_ser)
    int_abs_q = arb(0)
    for k in range(20):
        u_hi = th0 * arb(k + 1) / arb(20)
        u2_hi = u_hi * u_hi
        q_abs_hi = q_tail_ub
        u2p = arb(1)
        for m in range(N_ser):
            q_abs_hi += arb(2 * m + 1) * abs(coeffs_a[m]) * u2p
            u2p *= u2_hi
        int_abs_q += q_abs_hi * (th0 / arb(20))
    exp_gronwall = (int_abs_q / nu_min).exp().upper()

    M_r_over_u = arb(0)
    r_lin_tail = arb(2) * pref_s / pi2 * arb(4 * N_ser * N_ser) * (tau0 ** (N_ser - 1)) / (pi2 ** N_ser)
    Q_tail = arb(2) * pref_s / pi2 * ((tau0 / pi2) ** N_ser)
    for k in range(20):
        za = tau0 * arb(k) / arb(20)
        zb = tau0 * arb(k + 1) / arb(20)
        z_ball = (za + zb) / arb(2) + arb(0, ((zb - za) / arb(2)).upper())
        lin = arb(0)
        qv = arb(0)
        Qv = arb(0)
        zp = arb(1)
        for m in range(N_ser):
            if m >= 1:
                lin += arb(-4 * m * m) * coeffs_a[m] * (z_ball ** (m - 1))
            qv += arb(2 * m + 1) * coeffs_a[m] * zp
            Qv += coeffs_a[m] * zp
            zp *= z_ball
        lin = lin + arb(0, r_lin_tail.upper())
        qv = qv + arb(0, q_tail_ub.upper())
        Qv = Qv + arb(0, Q_tail.upper())
        rv = abs(lin - qv * Qv).upper()
        if rv > M_r_over_u:
            M_r_over_u = rv

    # 2. Combined Jet2D sweep for P_eff_s(t, tau) = phi_g(p)/p +- (tau*t^2/4)*...*phi_0(p)/p!
    # Factored form: phi_g(p)/p = (1-p)^3 * Q_g(p), phi_0(p)/p = (1-p)^3 * Q_0(p) (zero degree-7 wrapping!)
    Qg_a = [_arb_q(v) for v in ray["c_q"]]
    Q0_a = [_arb_q(v) for v in ray["d_q"]]
    J_one = Jet2D.const(arb(1))

    Nt, Ntau = 160, 16
    int_Phi_t32_ub = arb(0)
    int_B_Phi_ub = arb(0)
    int_dPsi_ub = arb(0)
    ht = arb(1) / arb(Nt)
    htau = tau0 / arb(Ntau)

    for it in range(Nt):
        ta = arb(it) * ht
        tb = arb(it + 1) * ht
        t_ball = (ta + tb) / arb(2) + arb(0, (ht / arb(2)).upper())
        w_sqrt_t = arb(2) * (tb.sqrt() - ta.sqrt())
        w_t32 = arb(2) / arb(5) * ((tb ** arb("2.5")) - (ta ** arb("2.5")))

        sup_Phi = arb(0)
        sup_B_tau2 = arb(0)
        sup_Psi_t_tau = arb(0)

        for itau in range(Ntau):
            z0 = arb(itau) * htau
            z1 = arb(itau + 1) * htau
            tau_ball = (z0 + z1) / arb(2) + arb(0, (htau / arb(2)).upper())

            Jt = Jet2D.var_t(t_ball)
            Jtau = Jet2D.var_tau(tau_ball)
            Jt2 = Jt * Jt

            u2_full = Jt2 * Jtau
            u2_half = u2_full.scale(arb("0.25"))
            u2_max_half = Jtau.scale(arb("0.25"))

            sinc_t_half = _sinc_sq_jet(u2_half)
            sinc_m_half = _sinc_sq_jet(u2_max_half)
            sinc_t_full = _sinc_sq_jet(u2_full)
            cos_t_half = _cos_sq_jet(u2_half)

            p_over_t = sinc_t_half / sinc_m_half
            Jp = Jt * p_over_t
            J_1mp = J_one - Jp
            J_1mp3 = J_1mp * J_1mp * J_1mp
            J_Pg = J_1mp3 * Jp.poly_eval(Qg_a)
            J_P0 = J_1mp3 * Jp.poly_eval(Q0_a)

            # Combined effective P_eff_s(t, tau):
            #   s = 1: P_g(p) - (tau*t^2/4) * (sinc^2(t*th_m/2) / cos^2(t*th_m/2)) * P_0(p)
            #   s = 2: P_g(p) + (tau*t^2/4) * sinc^2(t*th_m/2) * P_0(p)
            sin2_half = u2_half * (sinc_t_half * sinc_t_half)  # exact sin^2(t*th_m/2)!
            if s_idx == 1:
                J_Peff = J_Pg - (sin2_half / (cos_t_half * cos_t_half)) * J_P0
                cos_pow = cos_t_half
            else:
                J_Peff = J_Pg + sin2_half * J_P0
                cos_pow = cos_t_half * cos_t_half * cos_t_half

            Jg = (J_Peff * p_over_t) / (sinc_m_half * sinc_t_full.sqrt() * cos_pow)
            JPhi = Jt * Jg
            v_Phi = abs(JPhi.c[0][0]).upper()
            if v_Phi > sup_Phi:
                sup_Phi = v_Phi

            # (1/2) d_tau^2 B_t[t*g] = c[1][2] + t * 2 * c[2][2]
            B_tau2_half = Jg.c[1][2] + t_ball * arb(2) * Jg.c[2][2]
            v_B = abs(B_tau2_half).upper()
            if v_B > sup_B_tau2:
                sup_B_tau2 = v_B

            # Psi_s(t, tau) = Phi_s(t, tau) * (Q_s(t*th_m) / (t*th_m)) * t = JPhi * Jt * Q_s_over_u
            JQs = _Q_jet(u2_full, s_idx)
            JPsi = JPhi * Jt * JQs
            # d/dtau d/dt Psi = c[1][1]
            v_Psi = abs(JPsi.c[1][1]).upper()
            if v_Psi > sup_Psi_t_tau:
                sup_Psi_t_tau = v_Psi

        int_Phi_t32_ub += sup_Phi * w_t32
        int_B_Phi_ub += sup_B_tau2 * w_sqrt_t
        int_dPsi_ub += sup_Psi_t_tau * w_sqrt_t

    c_J0_bd = (arb(2) / arb.pi()).sqrt()
    K_LG = (C_J1 * M_r_over_u * exp_gronwall / arb(4) * int_Phi_t32_ub).upper()
    K_Phi = (c_J0_bd * int_B_Phi_ub).upper()
    K_Psi = (C_J1 * int_dPsi_ub).upper()
    K_tot = (K_LG + K_Phi + K_Psi).upper()

    # 3. Exact non-oscillatory growth c_{6,s} * b^6 / nu^4 + c_{4,s} * b^4 / nu^4 on ALL x in (0, x0]:
    # Enclose m_s(x) = M_s(x)/x^3 and r_s(x) = A_s^{tot}(x)/x^2 across x in [0, x0]!
    phig = ray["phi_g_q"]
    phi0 = ray["phi_0_q"]
    # Also make sure int_0^1 P(p)/(1 - x p^2) in T3 s=1 uses zero-wrapping factored / Taylor-shifted poly:
    if s_idx == 1:
        pg_pa = arb_poly([_arb_q(v) for v in phig])
        p0_pa = arb_poly([_arb_q(v) for v in phi0])
        m_min = arb("1e9")
        r_min = arb("1e9")
        Nx_g, Np_g = 12, 160
        hp_g = arb(1) / arb(Np_g)
        for ix in range(Nx_g):
            xa = x0_a * arb(ix) / arb(Nx_g)
            xb = x0_a * arb(ix + 1) / arb(Nx_g)
            x_b = (xa + xb) / arb(2) + arb(0, ((xb - xa) / arb(2)).upper())
            mv = arb(0)
            rv = arb(0)
            for j in range(Np_g):
                p_b = (arb(j) + arb("0.5")) * hp_g + arb(0, (hp_g / arb(2)).upper())
                p2 = p_b * p_b
                d1 = arb(1) - x_b * p2
                pgv = _arb_poly_eval_safe(pg_pa, p_b)
                p0v = _arb_poly_eval_safe(p0_pa, p_b)
                mv += (-p2 * p2 * p2 * p0v / d1) * hp_g
                rv += (p2 * p2 * (-pgv / d1 + (arb(2) - x_b * p2) * p0v / (d1 * d1))) * hp_g
            if mv.lower() < m_min:
                m_min = mv.lower()
            if rv.lower() < r_min:
                r_min = rv.lower()
    else:
        poly_A = [Q(0)] * 4 + poly_add(poly_scale(phig, Q(-1)), poly_scale(phi0, Q(-6)))
        poly_B = [Q(0)] * 6 + poly_scale(phi0, Q(-1))
        m_min = arb("1e9")
        r_min = arb("1e9")
        Nx_g = 12
        for ix in range(Nx_g):
            xa = x0_a * arb(ix) / arb(Nx_g)
            xb = x0_a * arb(ix + 1) / arb(Nx_g)
            x_b = (xa + xb) / arb(2) + arb(0, ((xb - xa) / arb(2)).upper())
            mv = _arb_int_poly_div_1pxp2(poly_B, x_b)
            rv = _arb_int_poly_div_1pxp2(poly_A, x_b)
            if mv.lower() < m_min:
                m_min = mv.lower()
            if rv.lower() < r_min:
                r_min = rv.lower()

    assert m_min > arb(0), f"Non-positive m_min on s={s_idx}: {m_min}"
    # Exact sin(th0/2)/(th0/2) lower bound on x / (b^2 / (4 nu^2)):
    # Since x = sin^2(b/(2*nu)) and b/(2*nu) <= th0/2, sinc_lo := sin(th0/2)/(th0/2) <= sin(u)/u <= 1!
    half_th0 = th0 / arb(2)
    sinc_lo = (half_th0.sin() / half_th0).lower()
    c6_lb = ((arb(1) - arb(1) / (arb(4) * nu_min * nu_min)) / arb(64) * (sinc_lo ** 6) * m_min).lower()
    if r_min >= arb(0):
        c4_lb = ((sinc_lo ** 4) * r_min / arb(16)).lower()
    else:
        c4_lb = (r_min / arb(16)).lower()  # since x^2 <= b^4 / (16 nu^4)!

    # Compute exact bt_star where D(b) = c6*b^6 + c4*b^4 - K_tot*b^{3/2} > 0 for ALL b >= bt_star!
    # Check: D(b)/b^{3/2} = c6*b^{9/2} + c4*b^{5/2} - K_tot. Find bt_star via clean bisection:
    def D_lb_at(b_val: arb) -> arb:
        return (c6_lb * (b_val ** 6) + c4_lb * (b_val ** 4) - K_tot * (b_val ** arb("1.5"))).lower()

    hi_b = arb(2)
    while D_lb_at(hi_b) <= arb(0) or (arb(6) * c6_lb * (hi_b ** 4) + arb(4) * c4_lb * (hi_b ** 2) - arb("1.5") * K_tot / hi_b.sqrt()).lower() <= arb(0):
        hi_b *= arb(2)
    lo_b = arb(0)
    for _ in range(40):
        mid_b = (lo_b + hi_b) / arb(2)
        if D_lb_at(mid_b) > arb(0) and (arb(6) * c6_lb * (mid_b ** 4) + arb(4) * c4_lb * (mid_b ** 2) - arb("1.5") * K_tot / mid_b.sqrt()).lower() > arb(0):
            hi_b = mid_b
        else:
            lo_b = mid_b
    bt_star = hi_b.upper()

    return {
        "K_LG_ub": float(K_LG),
        "K_Phi_ub": float(K_Phi),
        "K_Psi_ub": float(K_Psi),
        "K_tot_ub": float(K_tot),
        "m_min_lb": float(m_min),
        "r_min_lb": float(r_min),
        "c6_lb": float(c6_lb),
        "c4_lb": float(c4_lb),
        "bt_star_ub": float(bt_star),
        "_K_tot_arb": K_tot,
        "_c6_arb": c6_lb,
        "_c4_arb": c4_lb,
        "_bt_star_arb": bt_star,
    }


def certify_T3_1D_band(
    phi_q: list[Q],
    W_q: list[Q],
    nu_min: arb,
    K_tot: arb,
    c6: arb,
    c4: arb,
    bt_star: arb,
    b_lo: arb,
    b_hi: arb,
    max_depth: int = 24,
) -> dict[str, Any]:
    """Certify A(b) + B(b)*lam + D(b)*lam^2 > 0 for ALL b in [b_lo, b_hi] and ALL lam in (0, 1/nu_min^2],
    recording BOTH min_cinf_lb AND true full-expression min_full_expr_lb (calcite #1464 standard!).
    """
    inv_nu2 = arb(1) / (nu_min * nu_min)
    inv_nu4 = inv_nu2 * inv_nu2
    is_small = bool(b_hi <= arb(18))
    if is_small:
        dc_global = int_t_abs_poly_ub(phi_q)
        dw_global = int_t_abs_poly_ub(W_q)
    else:
        cJ0_p, cJ1_p, cI0_p = exact_I_k_reduction(phi_q)
        dJ0_p, dJ1_p, dI0_p = exact_deriv_I_k_reduction(phi_q)
        cJ0_w, cJ1_w, cI0_w = exact_I_k_reduction(W_q)
        dJ0_w, dJ1_w, dI0_w = exact_deriv_I_k_reduction(W_q)

    span = float((b_hi - b_lo).upper())
    step = 0.25 if is_small else 0.5
    n_init = max(8, int(math.ceil(span / step)))
    stack: list[tuple[arb, arb, int]] = []
    for k in range(n_init - 1, -1, -1):
        a = b_lo + (b_hi - b_lo) * arb(k) / arb(n_init)
        b = b_lo + (b_hi - b_lo) * arb(k + 1) / arb(n_init)
        stack.append((a, b, 0))

    panels = 0
    quad_panels = 0
    min_cinf_lb = arb("1e9")
    min_full_expr_lb = arb("1e9")
    min_disc_ratio = arb("1e30")

    while stack:
        a, b, depth = stack.pop()
        mid = (a + b) / arb(2)
        rad = ((b - a) / arb(2)).upper()
        if is_small:
            c_mid = eval_poly_J0_small_b(phi_q, mid)
            w_mid = eval_poly_J0_small_b(W_q, mid)
            c_enc = c_mid + arb(0, (dc_global * rad).upper())
            w_enc = w_mid + arb(0, (dw_global * rad).upper())
        else:
            b_ball = mid + arb(0, rad)
            J0_m, J1_m = mid.bessel_j(0), mid.bessel_j(1)
            I0_m = arb_I0(mid)
            J0_b, J1_b = b_ball.bessel_j(0), b_ball.bessel_j(1)
            I0_b = arb_I0(b_ball)
            c_mid = eval_reduced(cJ0_p, cJ1_p, cI0_p, mid, J0_m, J1_m, I0_m)
            dc_ball = eval_reduced(dJ0_p, dJ1_p, dI0_p, b_ball, J0_b, J1_b, I0_b)
            w_mid = eval_reduced(cJ0_w, cJ1_w, cI0_w, mid, J0_m, J1_m, I0_m)
            dw_ball = eval_reduced(dJ0_w, dJ1_w, dI0_w, b_ball, J0_b, J1_b, I0_b)
            c_enc = c_mid + dc_ball * arb(0, rad)
            w_enc = w_mid + dw_ball * arb(0, rad)

        # Rigorous lower bound on D(b) = c6*b^6 + c4*b^4 - K_tot*b^{3/2} on [a, b]:
        c4_term = c4 * (a ** 4) if c4 >= arb(0) else c4 * (b ** 4)
        D_lb = (c6 * (a ** 6) + c4_term - K_tot * (b ** arb("1.5"))).lower()

        if D_lb <= arb(0):
            # Deficit path: rem_ub = (-D_lb) / nu_min^4
            rem_ub = ((-D_lb) * inv_nu4).upper()
            f1_lb = (c_enc - rem_ub).lower()
            f2_lb = (c_enc + w_enc * inv_nu2 - rem_ub).lower()
            if f1_lb > arb(0) and f2_lb > arb(0):
                panels += 1
                if f1_lb < min_cinf_lb:
                    min_cinf_lb = f1_lb
                pf = f1_lb if f1_lb < f2_lb else f2_lb
                if pf < min_full_expr_lb:
                    min_full_expr_lb = pf
                continue
        else:
            A_lb = c_enc.lower()
            if A_lb > arb(0):
                f_end_lb = (c_enc + w_enc * inv_nu2).lower()
                if f_end_lb > arb(0):
                    panels += 1
                    if A_lb < min_cinf_lb:
                        min_cinf_lb = A_lb
                    pf = A_lb if A_lb < f_end_lb else f_end_lb
                    if pf < min_full_expr_lb:
                        min_full_expr_lb = pf
                    continue
                B_abs_ub = abs(w_enc).upper()
                lhs_4AD = (arb(4) * A_lb * D_lb).lower()
                rhs_B2 = (B_abs_ub * B_abs_ub).upper()
                if lhs_4AD > rhs_B2:
                    qmin_lb = (A_lb - rhs_B2 / (arb(4) * D_lb)).lower()
                    if qmin_lb > arb(0):
                        panels += 1
                        quad_panels += 1
                        ratio = (lhs_4AD / rhs_B2).lower()
                        if ratio < min_disc_ratio:
                            min_disc_ratio = ratio
                        if A_lb < min_cinf_lb:
                            min_cinf_lb = A_lb
                        if qmin_lb < min_full_expr_lb:
                            min_full_expr_lb = qmin_lb
                        continue

        if depth >= max_depth:
            return {
                "certified": False,
                "panels": panels,
                "quad_panels": quad_panels,
                "failed_interval": [float(a), float(b)],
            }
        stack.append((mid, b, depth + 1))
        stack.append((a, mid, depth + 1))

    return {
        "certified": True,
        "panels": panels,
        "quad_panels": quad_panels,
        "min_cinf_lb": float(min_cinf_lb),
        "min_full_expr_lb": float(min_full_expr_lb),
        "min_disc_ratio_4AD_over_B2": float(min_disc_ratio) if quad_panels > 0 else None,
    }


def certify_T3_analytic_tail_ge_Bcut(
    phi_q: list[Q], W_q: list[Q], c6: arb, c4: arb, K_tot: arb, B_cut: int
) -> dict[str, Any]:
    """Certify A(b) + B(b)*lam + D(b)*lam^2 > 0 for ALL b >= B_cut and ALL lam >= 0 analytically!

    On [B_cut, inf):
      A(b) >= c0_lb / b^3                                    (exact DLMF 11.5.2 + Nicholson DLMF 10.9.30)
      |B(b)| <= M_W_ub / b                                   (exact I_k reduction of b * W_s^{tot})
      D(b) >= d6_lb * b^6,  d6_lb = c6 - |c4|/B^2 - K_tot/B^{9/2} > 0
    Therefore 4*A*D >= 4*c0_lb*d6_lb*b^3  vs  B^2 <= M_W_ub^2/b^2  =>  4AD/B^2 >= 4*c0_lb*d6_lb*B_cut^5 / M_W_ub^2!
    """
    B = arb(B_cut)
    c_J0_bd = (arb(2) / arb.pi()).sqrt()
    M1_B = (B.bessel_j(1) ** 2 + B.bessel_y(1) ** 2).sqrt()
    c_J1_bd = B.sqrt() * M1_B

    def _bound_b_pow(coeffs_q: list[Q], power_p: int) -> tuple[arb, arb]:
        cJ0, cJ1, cI0 = exact_I_k_reduction(coeffs_q)
        lead_m = power_p - 1
        assert all(m >= lead_m for m in cI0)
        non_osc_lb = _arb_q(cI0.get(lead_m, Q(0)))
        non_osc_abs_ub = abs(_arb_q(cI0.get(lead_m, Q(0))))
        for m, v in cI0.items():
            if m == lead_m:
                continue
            va = _arb_q(v)
            non_osc_abs_ub += abs(va) / (B ** (m - lead_m))
            if va < arb(0):
                non_osc_lb += va / (B ** (m - lead_m))
        osc_ub = arb(0)
        for m, v in cJ0.items():
            osc_ub += abs(_arb_q(v)) * c_J0_bd / (B ** (m - power_p + arb("0.5")))
        for m, v in cJ1.items():
            osc_ub += abs(_arb_q(v)) * c_J1_bd / (B ** (m - power_p + arb("0.5")))
        for m, v in cI0.items():
            va = abs(_arb_q(v))
            osc_ub += va * (c_J1_bd / (B ** (m - power_p + arb("1.5"))) + c_J0_bd / (B ** (m - power_p + arb("2.5"))))
        return (non_osc_lb - osc_ub).lower(), (non_osc_abs_ub + osc_ub).upper()

    c0_lb, _ = _bound_b_pow(phi_q, power_p=3)
    w_lb, M_W_ub = _bound_b_pow(W_q, power_p=1)
    neg_c4_pen = arb(0) if c4 >= arb(0) else (-c4) / (B * B)
    d6_lb = (c6 - neg_c4_pen - K_tot / (B ** arb("4.5"))).lower()
    assert c0_lb > arb(0) and d6_lb > arb(0), f"Tail not positive at B_cut={B_cut}: c0={c0_lb}, d6={d6_lb}"

    lhs_4AD = (arb(4) * c0_lb * d6_lb * (B ** 3)).lower()
    rhs_B2 = ((M_W_ub * M_W_ub) / (B * B)).upper()
    ratio_lb = (lhs_4AD / rhs_B2).lower()
    # Exact quadratic floor factor (1 - 1/ratio_lb) so A + B*lam + D*lam^2 >= c0_eff / b^3 for ALL b >= B_cut, ALL lam >= 0!
    c0_eff_lb = (c0_lb * (arb(1) - arb(1) / ratio_lb)).lower()

    return {
        "B_cut": B_cut,
        "c0_b3_Cinf_lb": float(c0_lb),
        "c0_eff_quadratic_lb": float(c0_eff_lb),
        "d6_b6_excess_lb": float(d6_lb),
        "M_W_b_abs_ub": float(M_W_ub),
        "w_b_direct_lb": float(w_lb),
        "discriminant_ratio_4AD_over_B2_at_Bcut": float(ratio_lb),
        "certified_positive_all_b_ge_Bcut_all_lam": bool(lhs_4AD > rhs_B2 and c0_eff_lb > arb(0)),
    }


def _direct_quad_K(phig_q: list[Q], phi0_q: list[Q], s_idx: int, l_val: int, x_val: mp.mpf) -> mp.mpf:
    if s_idx == 1:
        def f(p: mp.mpf) -> mp.mpf:
            y = x_val * p * p
            Pl = mp.legendre(l_val, 1 - 2 * y)
            ig1 = (Pl - y) / (1 - y)
            i01 = (l_val * (l_val + 1) * y * y) / (1 - y) - y * (1 - Pl) / ((1 - y) ** 2)
            return poly_eval_mp(phig_q, p) * ig1 - poly_eval_mp(phi0_q, p) * i01
        return mp.quad(f, [0, 1])
    else:
        def f(p: mp.mpf) -> mp.mpf:
            y = x_val * p * p
            Jl = mp.jacobi(l_val - 2, 0, 4, 1 - 2 * y)
            ig2 = Jl + y / (1 + y)
            i02 = -(l_val * (l_val + 1) * y * y) / (1 + y) + y * (1 + 7 * y - (1 + y) * Jl) / (1 + y)
            return poly_eval_mp(phig_q, p) * ig2 - poly_eval_mp(phi0_q, p) * i02
        return mp.quad(f, [0, 1])


def main() -> None:
    t0 = time.perf_counter()
    L_cut = 200
    print("Precomputing exact rational Legendre & Jacobi polynomials through l = 200...", flush=True)
    Pl_even, J_all = _precompute_legendre_and_jacobi_polys(L_cut)
    C_J1 = certify_sup_sqrt_z_J1()
    print(f"Certified C_J1 <= {float(C_J1):.6f}", flush=True)

    rays = build_five_repaired_rays()
    rays_out: dict[str, Any] = {}
    spotchecks: list[dict[str, Any]] = []

    for name in ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi"):
        tr = time.perf_counter()
        ray = rays[name]
        print(f"\n=== Certifying ray {name} (c1_eff={float(ray['c1_eff_arb'].mid()):.4f} vs HMRV {float(ray['hmrv_c1_arb']):.4f}) ===", flush=True)

        # 1. R_low (0 <= l <= 200, all x in [0, 1])
        rlow = certify_R_low_for_ray(ray, Pl_even, J_all, L_cut=L_cut)
        print(f"  R_low: ig1={rlow['ig1_certified']} (min={rlow['ig1_min_lb']:.3e}), ig2={rlow['ig2_certified']} (min={rlow['ig2_min_lb']:.3e})", flush=True)

        # 2. T2 (l > 200, x in [1/10, 1])
        x0_q = Q(1, 10)
        t2 = certify_T2_for_ray(ray, ell_min_ig1=202, ell_min_ig2=201, x0_ig1=x0_q, x0_ig2=x0_q)
        print(f"  T2   : ig1={t2['t2_ig1_certified']} (min={t2['ig1_min_margin_on_x0_to_1']:.3e}), ig2={t2['t2_ig2_certified']} (min={t2['ig2_min_margin_on_x0_to_1']:.3e})", flush=True)

        # 3. T3 (l > 200, x in (0, 1/10], all b_tilde in [0, inf))
        W_tot = get_W_tot_polys(ray["phi_g_q"], ray["phi_0_q"])
        B_cut = 500
        t3_channels: dict[str, Any] = {}
        for s_idx, ch_name, ell_min in ((1, "ig1", 202), (2, "ig2", 201)):
            k4 = compute_rigorous_K4_and_growth(ray, s_idx, x0_q, ell_min, C_J1)
            nu_min = arb(ell_min) + arb("0.5")
            band_lo = certify_T3_1D_band(
                ray["phi_g_q"], W_tot[s_idx], nu_min,
                k4["_K_tot_arb"], k4["_c6_arb"], k4["_c4_arb"], k4["_bt_star_arb"],
                arb(0), arb(18),
            )
            band_hi = certify_T3_1D_band(
                ray["phi_g_q"], W_tot[s_idx], nu_min,
                k4["_K_tot_arb"], k4["_c6_arb"], k4["_c4_arb"], k4["_bt_star_arb"],
                arb(18), arb(B_cut),
            )
            tail_q = certify_T3_analytic_tail_ge_Bcut(
                ray["phi_g_q"], W_tot[s_idx], k4["_c6_arb"], k4["_c4_arb"], k4["_K_tot_arb"], B_cut
            )
            ch_ok = bool(band_lo["certified"] and band_hi["certified"] and tail_q["certified_positive_all_b_ge_Bcut_all_lam"])
            k4_clean = {k: v for k, v in k4.items() if not k.startswith("_")}
            t3_channels[ch_name] = {
                "K4_and_growth": k4_clean,
                "finite_0_18": band_lo,
                "finite_18_Bcut": band_hi,
                "tail_ge_Bcut": tail_q,
                "certified": ch_ok,
            }
            print(
                f"  T3 {ch_name}: cert={ch_ok} K_tot={k4['K_tot_ub']:.2f} bt*={k4['bt_star_ub']:.2f} "
                f"panels=({band_lo['panels']},{band_hi['panels']}) quad={band_hi['quad_panels']} "
                f"min_full=({band_lo['min_full_expr_lb']:.2e},{band_hi['min_full_expr_lb']:.2e}) "
                f"tail_4AD/B2={tail_q['discriminant_ratio_4AD_over_B2_at_Bcut']:.2e}",
                flush=True,
            )

        # 4. T4: 5 direct 40-digit mpmath finite-l quadrature spot-checks per ray (25 total!)
        ray_spots = [
            (1, 2, mp.mpf("0.5"), rlow["ig1_min_lb"], "R_low"),
            (2, 4, mp.mpf("1.0"), rlow["ig2_min_lb"], "R_low"),
            (1, 202, mp.mpf("0.15"), t2["ig1_min_margin_on_x0_to_1"], "T2"),
            (2, 201, mp.mpf("0.15"), t2["ig2_min_margin_on_x0_to_1"], "T2"),
            (2, 501, mp.sin(mp.mpf(25) / (2 * mp.mpf("501.5"))) ** 2,
             min(t3_channels["ig2"]["finite_18_Bcut"]["min_full_expr_lb"],
                 t3_channels["ig2"]["finite_0_18"]["min_full_expr_lb"]), "T3"),
        ]
        for s_idx, l_v, x_v, cert_lb, reg in ray_spots:
            ex_val = float(_direct_quad_K(ray["phi_g_q"], ray["phi_0_q"], s_idx, l_v, x_v))
            spotchecks.append({
                "ray": name,
                "region": reg,
                "channel": f"ig{s_idx}",
                "l": l_v,
                "x": float(x_v),
                "exact_quadrature": ex_val,
                "certified_lb": float(cert_lb),
                "exact_exceeds_lb_and_pos": bool(ex_val > cert_lb > 0.0),
            })

        rays_out[name] = {
            "c_exact_rational": [str(v) for v in ray["c_q"]],
            "d_exact_rational": [str(v) for v in ray["d_q"]],
            "mu0_exact": str(ray["mu0_q"]),
            "mu1_exact": str(ray["mu1_q"]),
            "psi6_exact": str(ray["psi6_q"]),
            "c0_raw_exact": str(ray["c0_raw_q"]),
            "N_theta_mid": float(ray["N_th_arb"].mid()),
            "c1_eff_mid": float(ray["c1_eff_arb"].mid()),
            "c1_eff_upper": float(ray["c1_eff_arb"].upper()),
            "c0_eff_mid": float(ray["c0_eff_arb"].mid()),
            "c0_eff_upper": float(ray["c0_eff_arb"].upper()),
            "hmrv_table2_c1": float(ray["hmrv_c1_arb"]),
            "certified_negative_witness": False,
            "exact_psi2_eq_mu1": True,
            "exact_psi4_eq_0": True,
            "strictly_beats_hmrv_c1": ray["strictly_beats_hmrv_c1"],
            "rlow_ig1_certified": rlow["ig1_certified"],
            "rlow_ig2_certified": rlow["ig2_certified"],
            "t2_ig1_certified": t2["t2_ig1_certified"],
            "t2_ig2_certified": t2["t2_ig2_certified"],
            "t3_ig1_certified": t3_channels["ig1"]["certified"],
            "t3_ig2_certified": t3_channels["ig2"]["certified"],
            "R_low": rlow,
            "T2": t2,
            "T3": t3_channels,
            "ray_elapsed_sec": round(time.perf_counter() - tr, 2),
        }

    all_spots_pass = all(s["exact_exceeds_lb_and_pos"] for s in spotchecks)
    out = {
        "stage": "E2_repaired_allspin_certification",
        "certified_C_J1_ub": float(C_J1),
        "L_cut": L_cut,
        "rays": rays_out,
        "t4_spotchecks": {
            "spotcheck_count": len(spotchecks),
            "all_spotchecks_above_certified_lb": all_spots_pass,
            "rows": spotchecks,
        },
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    out_path = RESULTS / "e2_allspin_certification.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nALL 5 RAYS DONE in {out['elapsed_sec']}s; T4 spotchecks={len(spotchecks)} all_pass={all_spots_pass} -> {out_path}")


if __name__ == "__main__":
    main()
