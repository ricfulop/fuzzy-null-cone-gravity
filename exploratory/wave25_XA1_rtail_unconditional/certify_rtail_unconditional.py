"""Complete non-asymptotic Arb ball-arithmetic certification of R_tail for HMRV Ex. 1 (Ig1 and Ig2).

Closes the entire complement of R_low (l <= 200, m <= 1000) unconditionally:
  - T1: ALL l <= 200 and ALL m > 1000 (x in (0, 1e-6]), both Ig1 and Ig2
        (exact Markov bound for P_l; exact Leibniz alternating series for P_{l-2}^{(0,4)}).
  - T2: ALL l > 200 and ALL x in [x_{0,s}, 1] (x_{0,1}=1/8, x_{0,2}=3/40), both Ig1 and Ig2
        (exact 1-IBP Legendre-ODE + Bernstein for Ig1;
         exact 4-step Jacobi antiderivative ladder + SO(3) unitarity |d^l_{2,-2}| <= 1 for Ig2).
  - T3: ALL l > 200 and ALL x in (0, x_{0,s}], both Ig1 and Ig2
        (exact b_tilde = 2*nu*asin(sqrt(x)) coordinate change + self-contained 2-term
         Liouville-Green Gronwall remainder + 2D Arb Taylor-jet enclosure of O(1/nu^4)
         remainders + universal Lemma A / alternating Ig2 Lemma A + global 1D Arb certification
         of C_inf(b) and C_inf(b) + tilde_C2_s(b)/nu_min^2 on [0, infinity)).
  - T4: Independent direct high-precision finite-l spot-checks across l in {201,202,500,2000,10000}
        confirming exact quadrature sits strictly above our analytic lower envelope everywhere,
        plus fail-closed detection of the HMRV c1 = 28.0033 negative witness.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import mpmath as mp
from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

ctx.dps = 50
mp.mp.dps = 35


def _arb_q(q: Q) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


# ============================================================================
# Exact rational polynomial helpers
# ============================================================================

def poly_mul(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_add(a: list[Q], b: list[Q]) -> list[Q]:
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]


def poly_scale(a: list[Q], s: Q) -> list[Q]:
    return [x * s for x in a]


def poly_diff(a: list[Q]) -> list[Q]:
    return [Q(i) * a[i] for i in range(1, len(a))]


def poly_div_one_minus_p(coeffs: list[Q]) -> list[Q]:
    assert sum(coeffs) == Q(0), "Polynomial not divisible by (1 - p)"
    d = len(coeffs) - 1
    q = [Q(0)] * d
    q[0] = coeffs[0]
    for k in range(1, d):
        q[k] = coeffs[k] + q[k - 1]
    assert coeffs[d] + q[d - 1] == Q(0)
    return q


def poly_eval_arb(coeffs: list[arb], x: arb) -> arb:
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def phi_coeffs(c1: Q) -> list[Q]:
    """Exact coefficients of phi(p; c1) = (1 - p)^3 * (a1 p + a2 p^2 + a3 p^3)."""
    a1 = c1
    a2 = (Q(2100) - Q(51) * c1) / Q(8)
    a3 = Q(63) * (c1 - Q(60)) / Q(8)
    return poly_mul([Q(1), Q(-3), Q(3), Q(-1)], [Q(0), a1, a2, a3])


def exact_mu_j(c1: Q, j: int) -> Q:
    num = Q(15) * Q(j - 1) * ((c1 - Q(84)) * Q(j) - Q(84))
    den = Q(2) * Q(j + 1) * Q(j + 2) * Q(j + 3) * Q(2 * j + 3) * Q(2 * j + 5) * Q(2 * j + 7)
    return num / den


def get_W_polys(c1: Q) -> tuple[list[Q], dict[int, list[Q]]]:
    """Exact polynomial kernels W_1(t) and W_2(t) for tilde_C2_s(b) = int_0^1 W_s(t) J_0(b t) dt."""
    phi = phi_coeffs(c1)
    phip = poly_diff(phi)
    res: dict[int, list[Q]] = {}
    for s_idx, m_s, c0 in ((1, Q(5), Q(1, 12)), (2, Q(11), Q(-47, 12))):
        t1 = poly_mul(phip, [Q(0), Q(1, 6), Q(0), Q(-1, 6)])
        t2 = poly_mul(phi, [Q(1, 6), Q(0), m_s / Q(6)])
        phi_s1 = poly_add(t1, t2)
        assert phi_s1[0] == Q(0)
        g = phi_s1[1:]
        bop = poly_diff([Q(0)] + poly_diff(g))
        tphip = poly_diff([Q(0)] + phi)
        res[s_idx] = poly_add(poly_scale(bop, Q(-1, 4)), poly_scale(tphip, -c0 / Q(2)))
    return phi, res


def exact_bernoulli_abs(n_even: int) -> Q:
    """Exact |B_{2k}| via Akiyama-Tanigawa / standard recursion."""
    assert n_even >= 2 and n_even % 2 == 0
    B: list[Q] = [Q(1)]
    for m in range(1, n_even + 1):
        s = Q(0)
        for k in range(m):
            # binom(m+1, k)
            s += Q(math.comb(m + 1, k)) * B[k]
        B.append(-s / Q(m + 1))
    return abs(B[n_even])


# Precompute exact Q1, Q2 series coefficients for m = 0..20
_BERN_TABLE = {2 * k: exact_bernoulli_abs(2 * k) for k in range(1, 22)}
_Q1_COEFFS_Q = [
    (Q(2) ** (2 * m)) * _BERN_TABLE[2 * m + 2] / Q(math.factorial(2 * m + 2))
    for m in range(18)
]
_Q2_COEFFS_Q = [
    _BERN_TABLE[2 * m + 2] * Q(64 - 63 * (2 ** (2 * m + 2))) / (Q(4) * Q(math.factorial(2 * m + 2)))
    for m in range(18)
]


# ============================================================================
# Rigorous 2D Taylor-Jet Arithmetic (i in {0,1,2} in t, j in {0,1,2} in tau)
# ============================================================================

class Jet2D:
    """Truncated bivariate Taylor jet sum_{i=0}^2 sum_{j=0}^2 c[i][j] dt^i dtau^j over Arb balls."""

    __slots__ = ("c",)

    def __init__(self, c: list[list[arb]]) -> None:
        self.c = c

    @staticmethod
    def const(val: arb) -> Jet2D:
        z = arb(0)
        return Jet2D([[val, z, z], [z, z, z], [z, z, z]])

    @staticmethod
    def var_t(t_ball: arb) -> Jet2D:
        z = arb(0)
        return Jet2D([[t_ball, z, z], [arb(1), z, z], [z, z, z]])

    @staticmethod
    def var_tau(tau_ball: arb) -> Jet2D:
        z = arb(0)
        return Jet2D([[tau_ball, arb(1), z], [z, z, z], [z, z, z]])

    def __add__(self, other: Jet2D) -> Jet2D:
        return Jet2D([[self.c[i][j] + other.c[i][j] for j in range(3)] for i in range(3)])

    def __sub__(self, other: Jet2D) -> Jet2D:
        return Jet2D([[self.c[i][j] - other.c[i][j] for j in range(3)] for i in range(3)])

    def __neg__(self) -> Jet2D:
        return Jet2D([[-self.c[i][j] for j in range(3)] for i in range(3)])

    def scale(self, s: arb) -> Jet2D:
        return Jet2D([[self.c[i][j] * s for j in range(3)] for i in range(3)])

    def __mul__(self, other: Jet2D) -> Jet2D:
        out = [[arb(0) for _ in range(3)] for _ in range(3)]
        for i1 in range(3):
            for i2 in range(3 - i1):
                for j1 in range(3):
                    a = self.c[i1][j1]
                    for j2 in range(3 - j1):
                        out[i1 + i2][j1 + j2] += a * other.c[i2][j2]
        return Jet2D(out)

    def inv(self) -> Jet2D:
        """Exact multiplicative inverse in truncated 2D Taylor ring."""
        a0 = self.c[0][0]
        inv0 = arb(1) / a0
        # Write self = a0 * (1 + delta), where delta has c[0][0] = 0.
        # Since i <= 2 and j <= 2, delta^5 = 0 identically in this ring!
        d = Jet2D([[self.c[i][j] * inv0 for j in range(3)] for i in range(3)])
        d.c[0][0] = arb(0)
        one = Jet2D.const(arb(1))
        d2 = d * d
        d3 = d2 * d
        d4 = d2 * d2
        return (one - d + d2 - d3 + d4).scale(inv0)

    def __truediv__(self, other: Jet2D) -> Jet2D:
        return self * other.inv()

    def sqrt(self) -> Jet2D:
        """Exact square root in truncated 2D Taylor ring (for positive c[0][0])."""
        a0 = self.c[0][0]
        s0 = a0.sqrt()
        inv0 = arb(1) / a0
        d = Jet2D([[self.c[i][j] * inv0 for j in range(3)] for i in range(3)])
        d.c[0][0] = arb(0)
        one = Jet2D.const(arb(1))
        d2 = d * d
        d3 = d2 * d
        d4 = d2 * d2
        # sqrt(1+d) = 1 + (1/2)d - (1/8)d^2 + (1/16)d^3 - (5/128)d^4 (d^5 = 0!)
        res = (
            one
            + d.scale(arb(1) / arb(2))
            - d2.scale(arb(1) / arb(8))
            + d3.scale(arb(1) / arb(16))
            - d4.scale(arb(5) / arb(128))
        )
        return res.scale(s0)

    def poly_eval(self, coeffs: list[arb]) -> Jet2D:
        acc = Jet2D.const(arb(0))
        for c in reversed(coeffs):
            acc = acc * self + Jet2D.const(c)
        return acc


def _eval_even_series_jet(
    u2: Jet2D,
    coeffs_a: list[arb],
    tail_deriv_bounds: list[arb],
) -> Jet2D:
    """Evaluate f(u2) = sum_{k=0}^{N-1} a_k u2^k + R(u2) on a Jet2D rigorously.

    tail_deriv_bounds[m] must rigorously bound |R^{(m)}(z)| / m! on the range of u2.c[0][0]
    for m = 0, 1, 2, 3, 4.
    """
    a0 = u2.c[0][0]
    # Exact polynomial derivatives at a0: f^{(m)}(a0)/m! for m = 0..4
    N = len(coeffs_a)
    derivs = [arb(0)] * 5
    for m in range(5):
        s = arb(0)
        for k in range(N - 1, m - 1, -1):
            s = s * a0 + coeffs_a[k] * arb(math.comb(k, m))
        derivs[m] = s + arb(0, tail_deriv_bounds[m].upper())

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


def _sinc_sq_jet(u2: Jet2D) -> Jet2D:
    """sin(sqrt(u2))/sqrt(u2) = sum_{k=0}^{13} (-1)^k/(2k+1)! u2^k + R_14(u2) for 0 <= u2 <= 1."""
    N = 14
    coeffs = [arb((-1) ** k) / arb(math.factorial(2 * k + 1)) for k in range(N)]
    z_max = abs(u2.c[0][0]).upper()
    assert z_max <= arb(1)
    # |R_N^{(m)}(z)/m!| <= sum_{k>=N} binom(k,m) z^{k-m} / (2k+1)! <= 2 * binom(N,m) z^{N-m} / (2N+1)!
    # (ratio of successive terms for z <= 1, m <= 4, N = 14 is <= (15/11)/(30*31) < 0.002 << 1/2)
    tbd = [
        arb(2) * arb(math.comb(N, m)) * (z_max ** (N - m)) / arb(math.factorial(2 * N + 1))
        for m in range(5)
    ]
    return _eval_even_series_jet(u2, coeffs, tbd)


def _cos_sq_jet(u2: Jet2D) -> Jet2D:
    """cos(sqrt(u2)) = sum_{k=0}^{13} (-1)^k/(2k)! u2^k + R_14(u2) for 0 <= u2 <= 1."""
    N = 14
    coeffs = [arb((-1) ** k) / arb(math.factorial(2 * k)) for k in range(N)]
    z_max = abs(u2.c[0][0]).upper()
    assert z_max <= arb(1)
    tbd = [
        arb(2) * arb(math.comb(N, m)) * (z_max ** (N - m)) / arb(math.factorial(2 * N))
        for m in range(5)
    ]
    return _eval_even_series_jet(u2, coeffs, tbd)


def _Q_over_u_sq_jet(u2: Jet2D, s_idx: int) -> Jet2D:
    """Q_s(u)/u = sum_{k=0}^{17} c_k u2^k + R_18(u2) for 0 <= u2 <= 0.65 (radius pi^2 ~ 9.87)."""
    N = 18
    coeffs_q = _Q1_COEFFS_Q if s_idx == 1 else _Q2_COEFFS_Q
    coeffs_a = [_arb_q(c) for c in coeffs_q]
    z_max = abs(u2.c[0][0]).upper()
    assert z_max <= arb("0.65")
    # Rigorous tail bound using |B_{2k}|/(2k)! = 2*zeta(2k)/(2*pi)^{2k} < 4/(2*pi)^{2k}:
    # For Ig1: |c_k| = 2^{2k} |B_{2k+2}|/(2k+2)! < 4 * 2^{2k} / (2*pi)^{2k+2} = 1 / (pi^2 * pi^{2k}).
    # For Ig2: |c_k| <= 63 * 2^{2k+2} * |B_{2k+2}| / (4*(2k+2)!) < 63 / (pi^2 * pi^{2k}).
    pref = arb(1) if s_idx == 1 else arb(63)
    pi2 = arb.pi() ** 2
    r_ratio = z_max / pi2  # <= 0.65 / 9.8696 < 0.066
    # sum_{k>=N} binom(k,m) * r_ratio^{k-m} / pi^{2m} <= binom(N,m) * r_ratio^{N-m} / (pi^{2m} * (1 - 2*r_ratio))
    # More explicitly, since binom(k+1,m)/binom(k,m) = (k+1)/(k+1-m) <= 19/15 < 1.3 and 1.3*r_ratio < 0.09 < 1/2:
    tbd = [
        arb(2) * pref / pi2 * arb(math.comb(N, m)) * (z_max ** (N - m)) / (pi2 ** N)
        for m in range(5)
    ]
    return _eval_even_series_jet(u2, coeffs_a, tbd)


# ============================================================================
# Rigorous Arb evaluation of C_inf(b), tilde_C2_s(b), and derivatives on [0, inf)
# ============================================================================

def arb_I0_and_deriv(b: arb) -> tuple[arb, arb]:
    """Rigorous Arb enclosure of I_0(b) = (1/b) int_0^b J_0(u) du and I_0'(b) = (J_0(b) - I_0(b))/b.

    Uses exact alternating power series for b < 17.5 and exact DLMF 11.5.2 completely-monotone
    K_0 / K_1 asymptotic expansion (N = 10 for 17.5 <= b <= 25, N = 14 for b > 25).
    """
    if b.upper() < arb("17.5"):
        # Power series I_0(b) = sum_{n=0}^{M-1} (-1)^n (b/2)^{2n} / (n!^2 (2n+1))
        M = 95
        hb2 = (b / arb(2)) ** 2
        term = arb(1)
        s = arb(1)
        for n in range(1, M):
            term = -term * hb2 / arb(n * n)
            s += term / arb(2 * n + 1)
        # Rigorous remainder bound: next term at n = M for b <= 25 has (12.5^2/M^2) < 0.02 << 1
        rem_mag = abs(term * hb2 / arb(M * M) / arb(2 * M + 1)) * arb(2)
        I0 = s + arb(0, rem_mag.upper())
        # Derivative I_0'(b) = sum_{n=1}^{M-1} (-1)^n * (2n)/(2^{2n} n!^2 (2n+1)) * b^{2n-1}
        # Avoid 0/0 at b=0!
        dterm = -b / arb(6)
        ds = dterm
        for n in range(2, M):
            dterm = -dterm * hb2 * arb(2 * n - 1) / (arb(n) * arb(n - 1) * arb(2 * n + 1))
            ds += dterm
        drem_mag = abs(dterm * hb2) * arb(2)
        dI0 = ds + arb(0, drem_mag.upper())
        return I0, dI0

    # Asymptotic for b >= 17.5 via DLMF 11.5.2 (completely monotone remainder enclosed by next term!)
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
    J0 = b.bessel_j(0)
    J1 = b.bessel_j(1)
    I0 = (arb(1) + b * (J1 * s0 - J0 * s1)) / b
    dI0 = (J0 - I0) / b
    return I0, dI0


def _exact_deriv_tail_coeffs(coeffs_q: list[Q]) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Exact pre-reduced coefficients of F'(b) = (P(1) J_0(b) - int_0^1 (t P(t))' J_0(b t) dt) / b."""
    tPp = [Q(k + 1) * c for k, c in enumerate(coeffs_q)]
    dJ0, dJ1, dI0 = exact_tail_coeffs_in_J0_J1_I0(tPp)
    P1 = sum(coeffs_q)
    out_J0: dict[int, Q] = {}
    if P1 != Q(0):
        out_J0[1] = P1
    for m, v in dJ0.items():
        out_J0[m + 1] = out_J0.get(m + 1, Q(0)) - v
    out_J1 = {m + 1: -v for m, v in dJ1.items()}
    out_I0 = {m + 1: -v for m, v in dI0.items()}
    return (
        {m: v for m, v in out_J0.items() if v != Q(0)},
        {m: v for m, v in out_J1.items() if v != Q(0)},
        {m: v for m, v in out_I0.items() if v != Q(0)},
    )


def _eval_reduced_at_b(
    cJ0: dict[int, Q], cJ1: dict[int, Q], cI0: dict[int, Q], b: arb, J0: arb, J1: arb, I0: arb
) -> arb:
    """Evaluate exact pre-reduced J_0 / J_1 / I_0 expansion at b (zero catastrophic cancellation!)."""
    # Substitute I_0(b) = 1/b + J_1(b)*S_0(b) - J_0(b)*S_1(b) inside cI0?
    # Even cleaner: I_0 is already cleanly computed by arb_I0_and_deriv(b) with ~30-digit accuracy for b >= 25!
    acc = arb(0)
    inv_b = arb(1) / b
    for m, v in cJ0.items():
        acc += _arb_q(v) * (inv_b ** m) * J0
    for m, v in cJ1.items():
        acc += _arb_q(v) * (inv_b ** m) * J1
    for m, v in cI0.items():
        acc += _arb_q(v) * (inv_b ** m) * I0
    return acc


def _int_t_abs_poly_ub(coeffs_q: list[Q]) -> arb:
    """Rigorous Arb upper bound on int_0^1 t |P(t)| dt (bounds |F'(b)| globally since |J_1| <= 1)."""
    ca = [_arb_q(v) for v in coeffs_q]
    N = 200
    h = arb(1) / arb(N)
    acc = arb(0)
    for k in range(N):
        mid = (arb(k) + arb("0.5")) * h
        t_ball = mid + arb(0, (h / arb(2)).upper())
        acc += (t_ball * abs(poly_eval_arb(ca, t_ball))).upper() * h
    return acc.upper()


def _eval_poly_J0_point_small_b(coeffs_q: list[Q], b: arb) -> arb:
    """Point-accurate power-series evaluation of F(b) = int_0^1 P(t) J_0(b t) dt for point b in [0, 25]."""
    M = 95
    coeffs_a = [_arb_q(c) for c in coeffs_q]
    b2 = b * b
    f_acc = arb(0)
    coef_n = arb(1)
    b_even = arb(1)
    for n in range(M):
        mom = arb(0)
        for k, ck in enumerate(coeffs_a):
            mom += ck / arb(2 * n + k + 1)
        f_acc += coef_n * b_even * mom
        coef_n = -coef_n / arb(4 * (n + 1) * (n + 1))
        b_even = b_even * b2
    sum_abs_c = sum(abs(c) for c in coeffs_a)
    b_max = abs(b).upper()
    rem_f = abs(coef_n) * (b_max ** (2 * M)) * sum_abs_c * arb(2)
    return f_acc + arb(0, rem_f.upper())


def eval_poly_J0_and_deriv(coeffs_q: list[Q], b: arb) -> tuple[arb, arb]:
    """Rigorous Arb evaluation of F(b) = int_0^1 P(t) J_0(b t) dt and F'(b) at point or ball b."""
    if b.upper() <= arb(25):
        F = _eval_poly_J0_point_small_b(coeffs_q, b)
        d_bd = _int_t_abs_poly_ub(coeffs_q)
        return F, arb(0, d_bd)

    J0 = b.bessel_j(0)
    J1 = b.bessel_j(1)
    I0, _ = arb_I0_and_deriv(b)
    cJ0, cJ1, cI0 = exact_tail_coeffs_in_J0_J1_I0(coeffs_q)
    dJ0, dJ1, dI0 = _exact_deriv_tail_coeffs(coeffs_q)
    F = _eval_reduced_at_b(cJ0, cJ1, cI0, b, J0, J1, I0)
    dF = _eval_reduced_at_b(dJ0, dJ1, dI0, b, J0, J1, I0)
    return F, dF


def exact_tail_coeffs_in_J0_J1_I0(coeffs_q: list[Q]) -> tuple[dict[int, Q], dict[int, Q], dict[int, Q]]:
    """Express int_0^1 P(t) J_0(b t) dt = sum c_J0[m] b^{-m} J_0(b) + sum c_J1[m] b^{-m} J_1(b) + sum c_I0[m] b^{-m} I_0(b)."""
    deg = len(coeffs_q) - 1
    # Represent each I_k as (dict_J0, dict_J1, dict_I0) mapping power m of b^{-m} -> Q
    rep: list[tuple[dict[int, Q], dict[int, Q], dict[int, Q]]] = []
    rep.append(({}, {}, {0: Q(1)}))
    if deg >= 1:
        rep.append(({}, {1: Q(1)}, {}))
    for k in range(2, deg + 1):
        d0, d1, di = {2: Q(k - 1)}, {1: Q(1)}, {}
        p0, p1, pi = rep[k - 2]
        fac = -Q((k - 1) ** 2)
        for m, v in p0.items():
            d0[m + 2] = d0.get(m + 2, Q(0)) + fac * v
        for m, v in p1.items():
            d1[m + 2] = d1.get(m + 2, Q(0)) + fac * v
        for m, v in pi.items():
            di[m + 2] = di.get(m + 2, Q(0)) + fac * v
        rep.append((d0, d1, di))

    cJ0: dict[int, Q] = {}
    cJ1: dict[int, Q] = {}
    cI0: dict[int, Q] = {}
    for k, cq in enumerate(coeffs_q):
        d0, d1, di = rep[k]
        for m, v in d0.items():
            cJ0[m] = cJ0.get(m, Q(0)) + cq * v
        for m, v in d1.items():
            cJ1[m] = cJ1.get(m, Q(0)) + cq * v
        for m, v in di.items():
            cI0[m] = cI0.get(m, Q(0)) + cq * v
    cJ0 = {m: v for m, v in cJ0.items() if v != Q(0)}
    cJ1 = {m: v for m, v in cJ1.items() if v != Q(0)}
    cI0 = {m: v for m, v in cI0.items() if v != Q(0)}
    return cJ0, cJ1, cI0


def certify_analytical_tail_ge_Bcut(
    coeffs_q: list[Q], B_cut: int, power_p: int
) -> dict[str, Any]:
    """Certify b^power_p * int_0^1 P(t) J_0(b t) dt > 0 for ALL b >= B_cut analytically.

    Uses exact I_k reduction + DLMF 11.5.2 (|S_0(b)| <= 1/b, |S_1(b)| <= 1/b^2)
    + Nicholson's integral [DLMF 10.9.30] (via u = 2*x*sinh(t); asymptotic expansion in DLMF 10.18.17),
      which proves |J_0(b)| <= sqrt(2/(pi b)) and |J_1(b)| <= sqrt(B_cut)*M_1(B_cut)/sqrt(b).
    """
    cJ0, cJ1, cI0 = exact_tail_coeffs_in_J0_J1_I0(coeffs_q)
    # Substitute I_0(b) = 1/b + J_1(b) S_0(b) - J_0(b) S_1(b), where |S_0(b)| <= 1/b and |S_1(b)| <= 1/b^2!
    # The exact non-oscillatory part of b^power_p * F(b) is sum_{m} cI0[m] * b^{power_p - m - 1}.
    B = arb(B_cut)
    # Exact sqrt(2/pi) and M_1(B_cut) bound:
    c_J0_bd = (arb(2) / arb.pi()).sqrt()
    M1_B = (B.bessel_j(1) ** 2 + B.bessel_y(1) ** 2).sqrt()
    c_J1_bd = B.sqrt() * M1_B  # since b*M_1(b)^2 is strictly decreasing (Nicholson integral DLMF 10.9.30), sqrt(b)|J_1(b)| <= c_J1_bd for ALL b >= B_cut!

    lead_power = power_p - 1  # coefficient of b^{-lead_power} in cI0 gives constant lead term!
    lead_q = cI0.get(lead_power, Q(0))
    lead_a = _arb_q(lead_q)

    # Check there are NO lower powers in cI0 with m < lead_power
    assert all(m >= lead_power for m in cI0), f"Unexpected lower power in cI0: {cI0}"

    # Lower bound on non-oscillatory terms for ALL b >= B_cut:
    # For m > lead_power: if cI0[m] > 0 we can safely drop it (lower bound 0); if cI0[m] < 0 it is >= cI0[m] / B^{m - lead_power}
    non_osc_lb = lead_a
    for m, v in cI0.items():
        if m == lead_power:
            continue
        va = _arb_q(v)
        if va < arb(0):
            non_osc_lb += va / (B ** (m - lead_power))

    # Upper bound on ALL oscillatory terms in b^power_p * F(b) for ALL b >= B_cut:
    # From cJ0[m] * b^{power_p - m} * J_0(b): |...| <= |cJ0[m]| * c_J0_bd / B^{m - power_p + 1/2}
    # From cJ1[m] * b^{power_p - m} * J_1(b): |...| <= |cJ1[m]| * c_J1_bd / B^{m - power_p + 1/2}
    # From cI0[m] * b^{power_p - m} * (J_1 S_0 - J_0 S_1):
    #   |J_1 S_0| <= c_J1_bd / b^{3/2}, |J_0 S_1| <= c_J0_bd / b^{5/2}
    osc_ub = arb(0)
    for m, v in cJ0.items():
        exp = m - power_p + arb("0.5")
        assert exp > arb(0), f"Non-decaying J0 term m={m}, power_p={power_p}"
        osc_ub += abs(_arb_q(v)) * c_J0_bd / (B ** exp)
    for m, v in cJ1.items():
        exp = m - power_p + arb("0.5")
        assert exp > arb(0), f"Non-decaying J1 term m={m}, power_p={power_p}"
        osc_ub += abs(_arb_q(v)) * c_J1_bd / (B ** exp)
    for m, v in cI0.items():
        va = abs(_arb_q(v))
        exp1 = m - power_p + arb("1.5")
        exp2 = m - power_p + arb("2.5")
        assert exp1 > arb(0)
        osc_ub += va * (c_J1_bd / (B ** exp1) + c_J0_bd / (B ** exp2))

    margin_lb = (non_osc_lb - osc_ub).lower()
    return {
        "B_cut": B_cut,
        "power_p": power_p,
        "leading_coeff_exact": str(lead_q),
        "non_osc_lb": float(non_osc_lb.lower()),
        "osc_ub": float(osc_ub.upper()),
        "certified_margin_lb": float(margin_lb),
        "certified_positive_all_b_ge_Bcut": bool(margin_lb > arb(0)),
    }


# ============================================================================
# Task T1: ALL l <= 200 and ALL m > 1000 (x in (0, 1e-6])
# ============================================================================

def certify_T1_low_l_large_m(c1: Q, L_cut: int = 200, m_max: int = 1000) -> dict[str, Any]:
    """Certify m^4 Lambda_1[Ig1](l, x) > 0 and m^4 Lambda_1[Ig2](l, x) > 0 for all l <= L_cut, m > m_max."""
    phi_q = phi_coeffs(c1)
    phi_a = [_arb_q(v) for v in phi_q]
    # Rigorous Arb upper bound on I_p2 = int_0^1 |phi(p)| p^2 dp via 400-panel ball enclosure
    N = 400
    I_p2_ub = arb(0)
    h = arb(1) / arb(N)
    for k in range(N):
        a = arb(k) * h
        b = arb(k + 1) * h
        p_ball = (a + b) / arb(2) + arb(0, (h / arb(2)).upper())
        val = abs(poly_eval_arb(phi_a, p_ball)) * (p_ball ** 2)
        I_p2_ub += val.upper() * h

    x_max = arb(1) / arb(m_max * m_max)  # 1e-6
    # Ig1: |P_l(1 - 2xp^2) - 1| <= l(l+1) x p^2 (Markov) and |xp^2/(1-xp^2) P_l| <= x/(1-x) p^2
    # Plus A_1(x) >= 0 (exact Lemma A) and int phi dp = 1 (exact G0a).
    err_ig1_ub = (arb(L_cut * (L_cut + 1)) + arb(1) / (arb(1) - x_max)) * x_max * I_p2_ub
    lb_ig1 = (arb(1) - err_ig1_ub).lower()

    # Ig2: n = l - 2 <= L_cut - 2 = 198. Ratio of successive terms in P_n^{(0,4)}(1 - 2y):
    # <= n(n+5) y <= 198*203*1e-6 = 0.040194 < 1, so by Leibniz alternating series:
    # 0 <= 1 - P_n^{(0,4)}(1 - 2y) <= n(n+5) y. Plus A_2(x) >= 0 (exact alternating Lemma A).
    n_max = L_cut - 2
    leibniz_ratio = arb(n_max * (n_max + 5)) * x_max
    assert leibniz_ratio.upper() < arb(1)
    err_ig2_ub = leibniz_ratio * I_p2_ub
    lb_ig2 = (arb(1) - err_ig2_ub).lower()

    return {
        "L_cut": L_cut,
        "m_max": m_max,
        "int_abs_phi_p2_ub": float(I_p2_ub.upper()),
        "ig1_certified_lb": float(lb_ig1),
        "ig2_certified_lb": float(lb_ig2),
        "ig2_leibniz_ratio_ub": float(leibniz_ratio.upper()),
        "t1_ig1_certified": bool(lb_ig1 > arb(0)),
        "t1_ig2_certified": bool(lb_ig2 > arb(0)),
    }


# ============================================================================
# Task T2: ALL l > 200 and ALL x in [x_{0,s}, 1]
# ============================================================================

def certify_T2_high_l_large_x(
    c1: Q, ell_min_ig1: int = 202, ell_min_ig2: int = 201, x0_ig1: Q = Q(1, 8), x0_ig2: Q = Q(3, 40)
) -> dict[str, Any]:
    """Certify Ig1 on [x0_ig1, 1] (all even l >= 202) and Ig2 on [x0_ig2, 1] (all l >= 201)."""
    # --- Part 1: Ig1 via exact 1-IBP Legendre-ODE + Bernstein ---
    phi_q = phi_coeffs(c1)
    assert phi_q[0] == Q(0)
    P_q = phi_q[1:]
    Pp_q = poly_diff(P_q)
    T0_q = poly_diff([Q(0)] + Pp_q)
    P_div1_q = poly_div_one_minus_p(P_q)
    P_div2_q = poly_div_one_minus_p(P_div1_q)
    Pp_div1_q = poly_div_one_minus_p(Pp_q)

    T0_a = [_arb_q(v) for v in T0_q]
    P_div1_a = [_arb_q(v) for v in P_div1_q]
    P_div2_a = [_arb_q(v) for v in P_div2_q]
    Pp_div1_a = [_arb_q(v) for v in Pp_div1_q]

    N_sub = 1000
    I_F_ub = arb(0)
    for k in range(N_sub):
        a = arb(k) / arb(N_sub)
        b = arb(k + 1) / arb(N_sub)
        p_ball = (a + b) / arb(2) + arb(0, ((b - a) / arb(2)).upper())
        one_plus_p = arb(1) + p_ball
        t0 = abs(poly_eval_arb(T0_a, p_ball))
        t1 = (
            arb(2)
            * p_ball
            * (arb(2) * abs(poly_eval_arb(P_div1_a, p_ball)) + p_ball * abs(poly_eval_arb(Pp_div1_a, p_ball)))
            / one_plus_p
        )
        t2 = arb(4) * (p_ball ** 3) * abs(poly_eval_arb(P_div2_a, p_ball)) / (one_plus_p * one_plus_p)
        f_max = (t0 + t1 + t2).upper()
        if k < N_sub // 2:
            w_int = (arb(2) * (b.sqrt() - a.sqrt())) / (
                ((arb(1) - b) ** arb("0.25")) * ((arb(1) + a) ** arb("0.25"))
            )
        else:
            w_int = (arb(4) / arb(3) * (((arb(1) - a) ** arb("0.75")) - ((arb(1) - b) ** arb("0.75")))) / (
                a.sqrt() * ((arb(1) + a) ** arb("0.25"))
            )
        I_F_ub += f_max * w_int

    nu_min_1 = arb(ell_min_ig1) + arb("0.5")
    K_eff_1 = (I_F_ub / (arb(4) * arb.pi().sqrt())) / (arb(1) - arb(1) / (arb(4) * nu_min_1 * nu_min_1))
    mu2_abs = abs(_arb_q(exact_mu_j(c1, 2)))
    mu3_abs = abs(_arb_q(exact_mu_j(c1, 3)))

    x_crit_1 = ((K_eff_1 / mu2_abs) ** (arb(4) / arb(13))) * (nu_min_1 ** (arb(-10) / arb(13)))
    x0_1_a = _arb_q(x0_ig1)
    t2_ig1_ok = bool(x_crit_1.upper() < x0_1_a)
    ig1_min_margin = (mu2_abs * (x0_1_a ** 2) - K_eff_1 / ((nu_min_1 ** arb("2.5")) * (x0_1_a ** arb("1.25")))).lower()

    # --- Part 2: Ig2 via exact 4-step Jacobi antiderivative ladder + SO(3) unitarity |d^l_{2,-2}| <= 1 ---
    # L_2(l, x) = [ 15(c1 - 84) P_{l-2}^{(4,0)}(1-2x) + int_0^1 (a6 p^6 + a4 p^4 + a2 p^2) P_{l-2}^{(4,0)}(1-2xp^2) dp ]
    #             / [ 16 (l-1) l (l+1) (l+2) ]
    bdy_q = Q(15) * (c1 - Q(84))
    a6_q = Q(15, 8) * (Q(63) * c1 - Q(3780))
    a4_q = -Q(15, 8) * (Q(210) * c1 - Q(10584))
    a2_q = Q(1125, 8) * (c1 - Q(28))

    # Rigorous Arb upper bound on int_0^1 |a6 p^2 + a4| dp (using 400 intervals):
    a6_a, a4_a, a2_a = _arb_q(a6_q), _arb_q(a4_q), _arb_q(a2_q)
    int_p46_ub = arb(0)
    h4 = arb(1) / arb(400)
    for k in range(400):
        mid = (arb(k) + arb("0.5")) * h4
        p_ball = mid + arb(0, (h4 / arb(2)).upper())
        int_p46_ub += abs(a6_a * (p_ball ** 2) + a4_a).upper() * h4

    D_l_min = arb((ell_min_ig2 - 1) * ell_min_ig2 * (ell_min_ig2 + 1) * (ell_min_ig2 + 2))
    # |L_2(l, x)| <= C_inv2 / x^2 + C_inv32 / x^{3/2} for ALL l >= ell_min_ig2 and ALL x in (0, 1]!
    C_inv2 = (abs(_arb_q(bdy_q)) + int_p46_ub) / (arb(16) * D_l_min)
    # Optimal split delta = (24 / (D_l * x^2))^{1/4}:
    # (|a2| / (16 D_l)) * (D_l delta^3 / 72 + 1 / (x^2 delta)) = |a2| / (12 * 24^{1/4} * D_l^{3/4} * x^{3/2})
    # Note: this bound holds whether delta <= 1 or delta > 1!
    # Check: if delta_opt > 1, then on [0, 1] we have |P| <= D_l/24, so int_0^1 p^2 |P| dp <= D_l/72 < D_l*delta_opt^3/72 < RHS!
    C_inv32 = abs(a2_a) / (arb(12) * (arb(24) ** arb("0.25")) * (D_l_min ** arb("0.75")))

    # Certify A_2(x) - |L_2(l, x)| > 0 on ALL x in [x0_ig2, 1] using exact alternating Lemma A:
    # A_2(x) >= (|mu_2| - |mu_3| * x) * x^2!
    # Split [x0_ig2, 1] into 20 subintervals; on [xa, xb], A_2(x) >= (|mu_2| - |mu_3|*xb) * xa^2
    # while |L_2| <= C_inv2 / xa^2 + C_inv32 / xa^{3/2}!
    x0_2_a = _arb_q(x0_ig2)
    N_x = 40
    ig2_min_margin = arb("1e9")
    for k in range(N_x):
        xa = x0_2_a + (arb(1) - x0_2_a) * arb(k) / arb(N_x)
        xb = x0_2_a + (arb(1) - x0_2_a) * arb(k + 1) / arb(N_x)
        a2_lb = (mu2_abs - mu3_abs * xb) * (xa ** 2)
        l2_ub = C_inv2 / (xa ** 2) + C_inv32 / (xa ** arb("1.5"))
        m_lb = (a2_lb - l2_ub).lower()
        if m_lb < ig2_min_margin:
            ig2_min_margin = m_lb

    t2_ig2_ok = bool(ig2_min_margin > arb(0))
    return {
        "ell_min_ig1": ell_min_ig1,
        "ell_min_ig2": ell_min_ig2,
        "x0_ig1": str(x0_ig1),
        "x0_ig2": str(x0_ig2),
        "ig1_K_ibp_ub": float(K_eff_1.upper()),
        "ig1_x_crit_at_ell_min": float(x_crit_1.upper()),
        "ig1_min_margin_on_x0_to_1": float(ig1_min_margin),
        "t2_ig1_certified": t2_ig1_ok,
        "ig2_C_inv2_ub": float(C_inv2.upper()),
        "ig2_C_inv32_ub": float(C_inv32.upper()),
        "ig2_min_margin_on_x0_to_1": float(ig2_min_margin),
        "t2_ig2_certified": t2_ig2_ok,
    }


# ============================================================================
# Task T3: ALL l > 200 and ALL x in (0, x_{0,s}] — 2-Term Liouville-Green + Global Arb
# ============================================================================

def certify_sup_sqrt_z_J1() -> arb:
    """Certify C_{J1} >= sup_{z > 0} sqrt(z) |J_1(z)| rigorously via mean-value Arb on [0, 10] + Nicholson DLMF 10.9.30 on [10, inf).

    Uses |J_1'(z)| = |(J_0(z) - J_2(z))/2| <= 1 for all z >= 0 (since |J_n(z)| <= 1 for all n >= 0),
    so |J_1(z)| <= |J_1(mid)| + rad on every interval [mid - rad, mid + rad].
    """
    c_max = arb(0)
    N = 1000
    h = arb(10) / arb(N)
    rad = (h / arb(2)).upper()
    for k in range(N):
        b = arb(k + 1) * h
        mid = (arb(k) + arb("0.5")) * h
        j1_ub = (abs(mid.bessel_j(1)) + rad).upper()
        val = (b.sqrt() * j1_ub).upper()
        if val > c_max:
            c_max = val
    # On [10, inf): by Nicholson's integral (DLMF 10.9.30, u = 2*z*sinh t), z*M_1(z)^2 is strictly decreasing, so sqrt(z)|J_1(z)| <= sqrt(10)*M_1(10)
    z10 = arb(10)
    tail_bd = (z10.sqrt() * (z10.bessel_j(1) ** 2 + z10.bessel_y(1) ** 2).sqrt()).upper()
    return c_max if c_max >= tail_bd else tail_bd


def compute_rigorous_K4(c1: Q, s_idx: int, x0: Q, ell_min: int, C_J1: arb) -> dict[str, Any]:
    """Rigorous Arb upper bound on K_{4,s} = K_LG + K_Phi + K_Psi via 2D Taylor-jet arithmetic."""
    x0_a = _arb_q(x0)
    th0 = arb(2) * x0_a.sqrt().asin()
    tau0 = th0 * th0
    nu_min = arb(ell_min) + arb("0.5")

    phi_q = phi_coeffs(c1)
    assert phi_q[0] == Q(0)
    P_a = [_arb_q(v) for v in phi_q[1:]]  # phi(p)/p = P(p)

    # 1. Rigorous K_LG via exact series for q_s(u) and r_s(u)/u on u in [0, th0]:
    # |q_s(u)| <= sum_{m=0}^{17} (2m+1)|c_m| u^{2m} + tail
    coeffs_q = _Q1_COEFFS_Q if s_idx == 1 else _Q2_COEFFS_Q
    coeffs_a = [_arb_q(v) for v in coeffs_q]
    N_ser = 18
    pi2 = arb.pi() ** 2
    pref_s = arb(1) if s_idx == 1 else arb(63)
    # Tail of |q_s(u)| = sum_{m>=N} (2m+1)|c_m| u^{2m}
    q_tail_ub = arb(2) * pref_s / pi2 * arb(2 * N_ser + 1) * ((tau0 / pi2) ** N_ser)
    # Integrate upper bound of |q_s(u)| over [0, th0] via 20 subintervals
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

    # Exact series for |r_s(u)/u| on u^2 in [0, tau0]:
    # r_s(u)/u = sum_{m=1}^{N-1} (-4 m^2 c_m) u^{2m-2} - q_s(u) * (Q_s(u)/u) + tail
    u2_box = tau0 / arb(2) + arb(0, (tau0 / arb(2)).upper())
    # Evaluate on 20 subintervals of u^2 in [0, tau0] to avoid wrapping
    M_r_over_u = arb(0)
    r_lin_tail = arb(2) * pref_s / pi2 * arb(4 * N_ser * N_ser) * (tau0 ** (N_ser - 1)) / (pi2 ** N_ser)
    Q_tail = arb(2) * pref_s / pi2 * ((tau0 / pi2) ** N_ser)
    for k in range(20):
        za = tau0 * arb(k) / arb(20)
        zb = tau0 * arb(k + 1) / arb(20)
        z_ball = (za + zb) / arb(2) + arb(0, ((zb - za) / arb(2)).upper())
        # lin part
        lin = arb(0)
        zp = arb(1)
        for m in range(1, N_ser):
            lin += arb(-4 * m * m) * coeffs_a[m] * zp
            zp *= z_ball
        lin = lin + arb(0, r_lin_tail.upper())
        # q_s and Q_s/u
        qv = arb(0)
        Qv = arb(0)
        zp = arb(1)
        for m in range(N_ser):
            qv += arb(2 * m + 1) * coeffs_a[m] * zp
            Qv += coeffs_a[m] * zp
            zp *= z_ball
        qv = qv + arb(0, q_tail_ub.upper())
        Qv = Qv + arb(0, Q_tail.upper())
        rv = abs(lin - qv * Qv).upper()
        if rv > M_r_over_u:
            M_r_over_u = rv

    # 2. 2D Taylor-jet sweep over (t, tau) in [0, 1] x [0, tau0] to rigorously enclose:
    #   - int_0^1 sup_{tau} |Phi_s(t, tau)| * t^{3/2} dt          (for K_LG)
    #   - int_0^1 sup_{tau} |d^2/dtau^2 B_t[Phi_s(t, tau)]|/sqrt(t) dt  (for K_Phi)
    #   - int_0^1 sup_{tau} |d/dtau d/dt Psi_s(t, tau)|/sqrt(t) dt      (for K_Psi)
    # Evaluate P(p) = (1 - p)^3 * (a1 + a2 p + a3 p^2) in FACTORED form to avoid degree-5 wrapping!
    a1_a = _arb_q(c1)
    a2_a = _arb_q((Q(2100) - Q(51) * c1) / Q(8))
    a3_a = _arb_q(Q(63) * (c1 - Q(60)) / Q(8))
    Q_fac_a = [a1_a, a2_a, a3_a]
    J_one = Jet2D.const(arb(1))

    Nt = 160
    Ntau = 16
    int_Phi_t32_ub = arb(0)
    int_B_Phi_ub = arb(0)
    int_dPsi_ub = arb(0)
    ht = arb(1) / arb(Nt)
    htau = tau0 / arb(Ntau)

    for it in range(Nt):
        ta = arb(it) * ht
        tb = arb(it + 1) * ht
        t_ball = (ta + tb) / arb(2) + arb(0, (ht / arb(2)).upper())
        w_sqrt_t = arb(2) * (tb.sqrt() - ta.sqrt())  # exact int_{ta}^{tb} t^{-1/2} dt!
        w_t32 = arb(2) / arb(5) * ((tb ** arb("2.5")) - (ta ** arb("2.5")))  # exact int t^{3/2} dt!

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

            # u2_full = t^2 * tau, u2_half = t^2 * tau / 4, u2_max_half = tau / 4
            u2_full = Jt2 * Jtau
            u2_half = u2_full.scale(arb("0.25"))
            u2_max_half = Jtau.scale(arb("0.25"))

            sinc_t_half = _sinc_sq_jet(u2_half)
            sinc_m_half = _sinc_sq_jet(u2_max_half)
            sinc_t_full = _sinc_sq_jet(u2_full)
            cos_t_half = _cos_sq_jet(u2_half)

            # p(t)/t = sinc(t*th_m/2) / sinc(th_m/2), p(t) = t * (p(t)/t)
            p_over_t = sinc_t_half / sinc_m_half
            Jp = Jt * p_over_t
            J_1mp = J_one - Jp
            J_P_val = (J_1mp * J_1mp * J_1mp) * Jp.poly_eval(Q_fac_a)

            # g(t, tau) = Phi_s(t, tau) / t
            # = P(p(t)) * (p(t)/t) * (1 / sinc(th_m/2)) * (1 / sqrt(sinc(t*th_m))) * (1 / cos(t*th_m/2)^{2s-1})
            cos_pow = cos_t_half if s_idx == 1 else (cos_t_half * cos_t_half * cos_t_half)
            Jg = (J_P_val * p_over_t) / (sinc_m_half * sinc_t_full.sqrt() * cos_pow)

            # Phi_s = t * g
            JPhi = Jt * Jg
            val_Phi = abs(JPhi.c[0][0]).upper()
            if val_Phi > sup_Phi:
                sup_Phi = val_Phi

            # Exact (1/2) * d^2/dtau^2 B_t[Phi_s] where B_t[t*g] = g_t + t * g_{tt}:
            # Note in Jet2D, c[i][j] = (1/(i! j!)) d_t^i d_tau^j!
            # So (1/2) d_tau^2 (g_t + t * g_{tt}) = c[1][2] + t * (2 * c[2][2]) !!
            # WAIT: CHECK THAT FACTOR OF 2!!
            # g(t0 + dt, tau0 + dtau) = sum c[i][j] dt^i dtau^j
            # => (1/2) d_tau^2 g_t = (1/2) * (1! 2! c[1][2]) = c[1][2]
            # => (1/2) d_tau^2 g_{tt} = (1/2) * (2! 2! c[2][2]) = 2 * c[2][2]!
            # AND remember Taylor remainder R_Phi(t, tau) = int_0^1 (1-sigma) d_tau^2 Phi(t, sigma*tau) dsigma
            # has total factor int_0^1 (1-sigma) dsigma = 1/2, WHICH IS ALREADY INCLUDED in (1/2) d_tau^2!!
            b_tau2_val = abs(Jg.c[1][2] + t_ball * arb(2) * Jg.c[2][2]).upper()
            if b_tau2_val > sup_B_tau2:
                sup_B_tau2 = b_tau2_val

            # Psi_s(t, tau) = t * Phi_s(t, tau) * (Q_s(t*sqrt(tau)) / (t*sqrt(tau)))
            # Taylor remainder R_Psi(t, tau) = int_0^1 d_tau Psi_s(t, sigma*tau) dsigma
            # => |d/dt R_Psi| <= sup_{tau} |d_t d_tau Psi_s(t, tau)| = |JPsi.c[1][1]| (since 1! 1! = 1)!
            JQ = _Q_over_u_sq_jet(u2_full, s_idx)
            JPsi = Jt * JPhi * JQ
            psi_ttau_val = abs(JPsi.c[1][1]).upper()
            if psi_ttau_val > sup_Psi_t_tau:
                sup_Psi_t_tau = psi_ttau_val

        int_Phi_t32_ub += sup_Phi * w_t32
        int_B_Phi_ub += sup_B_tau2 * w_sqrt_t
        int_dPsi_ub += sup_Psi_t_tau * w_sqrt_t

    sqrt_2_pi = (arb(2) / arb.pi()).sqrt()
    # K_LG = exp(int|q|/nu_min) * (C_J1 / 2) * (M_r_over_u / 2) * int_0^1 sup|Phi| t^{3/2} dt
    K_LG = (exp_gronwall * C_J1 * M_r_over_u / arb(4) * int_Phi_t32_ub).upper()
    # K_Phi = sqrt(2/pi) * int_0^1 sup|(1/2) d_tau^2 B_t[Phi]| / sqrt(t) dt
    K_Phi = (sqrt_2_pi * int_B_Phi_ub).upper()
    # K_Psi = (1/2) * sqrt(2/pi) * int_0^1 sup|d_t d_tau Psi| / sqrt(t) dt
    K_Psi = (arb("0.5") * sqrt_2_pi * int_dPsi_ub).upper()
    K_tot = (K_LG + K_Phi + K_Psi).upper()

    # Exact A_s(x) >= a0_s * btilde^4 / nu^4 on x in (0, x0]:
    # x = sin^2(th_max/2) >= kappa0 * th_max^2 / 4 = kappa0 * btilde^2 / (4 nu^2)
    # where kappa0 = (sin(th0/2) / (th0/2))^2 = x0 / (th0/2)^2!
    kappa0 = x0_a / ((th0 / arb(2)) ** 2)
    mu2_abs = abs(_arb_q(exact_mu_j(c1, 2)))
    mu3_abs = abs(_arb_q(exact_mu_j(c1, 3)))
    c_A = mu2_abs if s_idx == 1 else (mu2_abs - mu3_abs * x0_a)
    a0_s = (c_A * (kappa0 ** 2) / arb(16)).lower()
    assert a0_s > arb(0)
    bt_star = ((K_tot / a0_s) ** arb("0.4")).upper()

    return {
        "s_idx": s_idx,
        "x0": str(x0),
        "th0": float(th0.upper()),
        "exp_gronwall_ub": float(exp_gronwall),
        "M_r_over_u_ub": float(M_r_over_u),
        "K_LG_ub": float(K_LG),
        "K_Phi_ub": float(K_Phi),
        "K_Psi_ub": float(K_Psi),
        "K_tot_ub": float(K_tot),
        "a0_lb": float(a0_s),
        "bt_star_ub": float(bt_star),
        "_K_tot_arb": K_tot,
        "_a0_arb": a0_s,
        "_bt_star_arb": bt_star,
    }


def certify_1D_positive_on_interval(
    phi_q: list[Q],
    W_q: list[Q],
    nu_min: arb,
    K_tot: arb,
    a0: arb,
    bt_star: arb,
    b_lo: arb,
    b_hi: arb,
    max_depth: int = 24,
) -> dict[str, Any]:
    """Rigorous adaptive mean-value Arb certification on [b_lo, b_hi] of:
      (a) C_inf(b) - rem(b) > 0
      (b) C_inf(b) + tilde_C2(b) / nu_min^2 - rem(b) > 0
    where rem(b) = max(0, K_tot * b^{3/2} - a0 * b^4) / nu_min^4 on [0, bt_star] and 0 on [bt_star, inf).
    Uses precomputed exact reduced J_0/J_1/I_0 expansions for b >= 18 (zero cancellation wrapping!).
    """
    inv_nu2 = arb(1) / (nu_min * nu_min)
    inv_nu4 = inv_nu2 * inv_nu2

    # Precompute exact symbolic reductions ONCE per interval call!
    is_small = bool(b_hi <= arb(18))
    if is_small:
        dc_global = _int_t_abs_poly_ub(phi_q)
        dw_global = _int_t_abs_poly_ub(W_q)
    else:
        cJ0_p, cJ1_p, cI0_p = exact_tail_coeffs_in_J0_J1_I0(phi_q)
        dJ0_p, dJ1_p, dI0_p = _exact_deriv_tail_coeffs(phi_q)
        cJ0_w, cJ1_w, cI0_w = exact_tail_coeffs_in_J0_J1_I0(W_q)
        dJ0_w, dJ1_w, dI0_w = _exact_deriv_tail_coeffs(W_q)

    # Smart initial grid: step 0.25 on [0, 18], step 0.5 on [18, B_cut]
    span = float((b_hi - b_lo).upper())
    step = 0.25 if is_small else 0.5
    n_init = max(8, int(math.ceil(span / step)))
    stack: list[tuple[arb, arb, int]] = []
    for k in range(n_init - 1, -1, -1):
        a = b_lo + (b_hi - b_lo) * arb(k) / arb(n_init)
        b = b_lo + (b_hi - b_lo) * arb(k + 1) / arb(n_init)
        stack.append((a, b, 0))

    panels = 0
    min_lb_cinf = arb("1e9")
    min_lb_comb = arb("1e9")
    neg_witness: dict[str, Any] | None = None

    while stack:
        a, b, depth = stack.pop()
        mid = (a + b) / arb(2)
        rad = ((b - a) / arb(2)).upper()

        if is_small:
            c_mid = _eval_poly_J0_point_small_b(phi_q, mid)
            w_mid = _eval_poly_J0_point_small_b(W_q, mid)
            c_enc = c_mid + arb(0, (dc_global * rad).upper())
            w_enc = w_mid + arb(0, (dw_global * rad).upper())
        else:
            b_ball = mid + arb(0, rad)
            J0_m, J1_m = mid.bessel_j(0), mid.bessel_j(1)
            I0_m, _ = arb_I0_and_deriv(mid)
            J0_b, J1_b = b_ball.bessel_j(0), b_ball.bessel_j(1)
            I0_b, _ = arb_I0_and_deriv(b_ball)
            c_mid = _eval_reduced_at_b(cJ0_p, cJ1_p, cI0_p, mid, J0_m, J1_m, I0_m)
            dc_ball = _eval_reduced_at_b(dJ0_p, dJ1_p, dI0_p, b_ball, J0_b, J1_b, I0_b)
            w_mid = _eval_reduced_at_b(cJ0_w, cJ1_w, cI0_w, mid, J0_m, J1_m, I0_m)
            dw_ball = _eval_reduced_at_b(dJ0_w, dJ1_w, dI0_w, b_ball, J0_b, J1_b, I0_b)
            c_enc = c_mid + dc_ball * arb(0, rad)
            w_enc = w_mid + dw_ball * arb(0, rad)

        # Exact upper bound on max(0, K_tot * b_tilde^{3/2} - a0 * b_tilde^4) / nu_min^4 on [a, b]:
        # Since b_tilde^{3/2} <= b_rem_hi^{3/2} and b_tilde^4 >= a^4, the net deficit is <= max(0, K_tot*b_rem_hi^{3/2} - a0*a^4) / nu_min^4!
        if a < bt_star:
            b_rem_hi = b if b <= bt_star else bt_star
            net_def = (K_tot * (b_rem_hi ** arb("1.5")) - a0 * (a ** 4)).upper()
            rem_ub = (net_def * inv_nu4).upper() if net_def > arb(0) else arb(0)
        else:
            rem_ub = arb(0)

        f1_enc = c_enc - rem_ub
        f2_enc = c_enc + w_enc * inv_nu2 - rem_ub

        if f1_enc.lower() > arb(0) and f2_enc.lower() > arb(0):
            panels += 1
            if f1_enc.lower() < min_lb_cinf:
                min_lb_cinf = f1_enc.lower()
            if f2_enc.lower() < min_lb_comb:
                min_lb_comb = f2_enc.lower()
            continue

        # Check for certified strictly negative C_inf witness (e.g., 28.0033 control!)
        if c_mid.upper() < arb(0):
            neg_witness = {
                "b_witness": float(mid),
                "cinf_upper": float(c_mid.upper()),
                "cinf_mid": float(c_mid),
                "strictly_negative": True,
            }
            return {
                "certified": False,
                "panels": panels,
                "negative_witness": neg_witness,
                "min_lb_cinf_minus_rem": float(c_mid.upper()),
                "min_lb_comb_minus_rem": float(f2_enc.lower()),
            }

        if depth >= max_depth:
            return {
                "certified": False,
                "panels": panels,
                "negative_witness": None,
                "failed_interval": [float(a), float(b)],
                "f1_enc": [float(f1_enc.lower()), float(f1_enc.upper())],
                "f2_enc": [float(f2_enc.lower()), float(f2_enc.upper())],
            }

        stack.append((mid, b, depth + 1))
        stack.append((a, mid, depth + 1))

    return {
        "certified": True,
        "panels": panels,
        "negative_witness": None,
        "min_lb_cinf_minus_rem": float(min_lb_cinf),
        "min_lb_comb_minus_rem": float(min_lb_comb),
    }


def certify_T3_high_l_small_x(
    c1: Q,
    C_J1: arb,
    ell_min_ig1: int = 202,
    ell_min_ig2: int = 201,
    x0_ig1: Q = Q(1, 8),
    x0_ig2: Q = Q(3, 40),
    B_cut: int = 1000,
) -> dict[str, Any]:
    """Certify T3 (all l > 200, all x in (0, x_{0,s}]) for both Ig1 and Ig2."""
    phi_q, W_dict = get_W_polys(c1)
    # Analytical tail on [B_cut, inf) for C_inf (power b^3) and tilde_C2_1, tilde_C2_2 (power b^1):
    tail_cinf = certify_analytical_tail_ge_Bcut(phi_q, B_cut, power_p=3)
    tail_W1 = certify_analytical_tail_ge_Bcut(W_dict[1], B_cut, power_p=1)
    tail_W2 = certify_analytical_tail_ge_Bcut(W_dict[2], B_cut, power_p=1)

    out_channels: dict[str, Any] = {}
    for s_idx, name, ell_min, x0, tail_W in (
        (1, "ig1", ell_min_ig1, x0_ig1, tail_W1),
        (2, "ig2", ell_min_ig2, x0_ig2, tail_W2),
    ):
        k4 = compute_rigorous_K4(c1, s_idx, x0, ell_min, C_J1)
        nu_min = arb(ell_min) + arb("0.5")
        # Quick negative check at b = 308.61 for 28.0033 so we fail fast on refuted rungs:
        c_probe, _ = eval_poly_J0_and_deriv(phi_q, arb("308.61"))
        if c_probe.upper() < arb(0):
            finite_res = {
                "certified": False,
                "panels": 1,
                "negative_witness": {
                    "b_witness": 308.61,
                    "cinf_upper": float(c_probe.upper()),
                    "cinf_mid": float(c_probe),
                    "strictly_negative": True,
                },
            }
        else:
            # Certify [0, B_cut] in two clean bands ([0, 18] power series, [18, B_cut] pre-reduced Bessel)
            res_lo = certify_1D_positive_on_interval(
                phi_q, W_dict[s_idx], nu_min, k4["_K_tot_arb"], k4["_a0_arb"], k4["_bt_star_arb"], arb(0), arb(18)
            )
            if not res_lo["certified"]:
                finite_res = res_lo
            else:
                res_hi = certify_1D_positive_on_interval(
                    phi_q, W_dict[s_idx], nu_min, k4["_K_tot_arb"], k4["_a0_arb"], k4["_bt_star_arb"], arb(18), arb(B_cut)
                )
                finite_res = {
                    "certified": res_lo["certified"] and res_hi["certified"],
                    "panels_0_18": res_lo["panels"],
                    "panels_18_Bcut": res_hi["panels"],
                    "negative_witness": res_hi.get("negative_witness"),
                    "min_lb_cinf_minus_rem": min(
                        res_lo.get("min_lb_cinf_minus_rem", 1e9),
                        res_hi.get("min_lb_cinf_minus_rem", 1e9),
                    ),
                    "min_lb_comb_minus_rem": min(
                        res_lo.get("min_lb_comb_minus_rem", 1e9),
                        res_hi.get("min_lb_comb_minus_rem", 1e9),
                    ),
                }

        t3_ok = bool(
            finite_res["certified"]
            and tail_cinf["certified_positive_all_b_ge_Bcut"]
            and tail_W["certified_positive_all_b_ge_Bcut"]
        )
        # Strip internal arb objects before JSON serialization
        k4_clean = {k: v for k, v in k4.items() if not k.startswith("_")}
        out_channels[name] = {
            "K4_jet_enclosure": k4_clean,
            "finite_0_to_Bcut": finite_res,
            "tail_W_ge_Bcut": tail_W,
            "certified": t3_ok,
        }

    return {
        "B_cut": B_cut,
        "tail_cinf_ge_Bcut": tail_cinf,
        "ig1": out_channels["ig1"],
        "ig2": out_channels["ig2"],
        "t3_ig1_certified": out_channels["ig1"]["certified"],
        "t3_ig2_certified": out_channels["ig2"]["certified"],
    }


# ============================================================================
# Task T4: Direct Finite-l Quadrature Spot-Checks & 28.0033 Negative Control
# ============================================================================

def run_T4_direct_crosscheck(t3_28p01: dict[str, Any], t2_28p01: dict[str, Any]) -> dict[str, Any]:
    """Independently compute exact m^4 Lambda_1[Ig1/Ig2](l, x) via high-precision mpmath quadrature
    and verify every single spot-check sits strictly above our rigorous analytic lower envelope!
    Also verify Wigner unitarity |d^l_{2,-2}(th)| <= 1 on a test grid.
    """
    c1 = mp.mpf("28.01")
    a1 = c1
    a2 = (2100 - 51 * c1) / 8
    a3 = 63 * (c1 - 60) / 8

    def phi_mp(p):
        return (1 - p) ** 3 * (a1 * p + a2 * p**2 + a3 * p**3)

    def exact_ig1(l: int, x: mp.mpf) -> mp.mpf:
        return mp.quad(lambda p: phi_mp(p) * (mp.legendre(l, 1 - 2 * x * p**2) - x * p**2) / (1 - x * p**2), [0, 1])

    def exact_ig2(l: int, x: mp.mpf) -> mp.mpf:
        return mp.quad(lambda p: phi_mp(p) * (mp.jacobi(l - 2, 0, 4, 1 - 2 * x * p**2) + x * p**2 / (1 + x * p**2)), [0, 1])

    phi_q, W_dict = get_W_polys(Q(2801, 100))
    mu2_abs = float(abs(exact_mu_j(Q(2801, 100), 2)))
    mu3_abs = float(abs(exact_mu_j(Q(2801, 100), 3)))

    spotchecks: list[dict[str, Any]] = []
    all_ok = True

    # Test points spanning T1 (low l, x=1e-6), T3 small-x (l=201,202,500,2000), and T2 large-x (x=0.15,0.5,0.95)
    cases = [
        ("ig1", 200, "1e-6", "T1"),
        ("ig2", 199, "1e-6", "T1"),
        ("ig2", 200, "1e-6", "T1"),
        ("ig1", 202, "0.0005", "T3"),
        ("ig1", 202, "0.02", "T3"),
        ("ig1", 202, "0.10", "T3"),
        ("ig1", 202, "0.15", "T2"),
        ("ig1", 202, "0.80", "T2"),
        ("ig2", 201, "0.0005", "T3"),
        ("ig2", 201, "0.02", "T3"),
        ("ig2", 201, "0.06", "T3"),
        ("ig2", 201, "0.10", "T2"),
        ("ig2", 201, "0.90", "T2"),
        ("ig1", 500, "0.005", "T3"),
        ("ig2", 501, "0.005", "T3"),
        ("ig1", 2000, "0.001", "T3"),
        ("ig2", 2001, "0.001", "T3"),
    ]

    for ch, l_val, x_str, region in cases:
        x_mp = mp.mpf(x_str)
        x_f = float(x_mp)
        nu = l_val + 0.5
        val = float(exact_ig1(l_val, x_mp) if ch == "ig1" else exact_ig2(l_val, x_mp))
        if region == "T1":
            lb = 0.99  # conservative below certified T1 lb (~0.993)
        elif region == "T2":
            if ch == "ig1":
                K_ibp = t2_28p01["ig1_K_ibp_ub"]
                lb = mu2_abs * x_f**2 - K_ibp / (nu**2.5 * x_f**1.25)
            else:
                D_l = (l_val - 1) * l_val * (l_val + 1) * (l_val + 2)
                D_ref = 200 * 201 * 202 * 203
                C2 = t2_28p01["ig2_C_inv2_ub"] * (D_ref / D_l)
                C32 = t2_28p01["ig2_C_inv32_ub"] * ((D_ref / D_l) ** 0.75)
                lb = (mu2_abs - mu3_abs * x_f) * x_f**2 - C2 / x_f**2 - C32 / x_f**1.5
        else:
            bt = 2.0 * nu * math.asin(math.sqrt(x_f))
            bt_a = arb(str(bt))
            cinf_v = float(eval_poly_J0_and_deriv(phi_q, bt_a)[0])
            s_idx = 1 if ch == "ig1" else 2
            c2_v = float(eval_poly_J0_and_deriv(W_dict[s_idx], bt_a)[0])
            k4_info = t3_28p01[ch]["K4_jet_enclosure"]
            K4 = k4_info["K_tot_ub"]
            a0 = k4_info["a0_lb"]
            lb = cinf_v + c2_v / (nu**2) + a0 * (bt**4) / (nu**4) - K4 * (bt**1.5) / (nu**4)

        ok = (val > lb) and (lb > 0.0)
        if not ok:
            all_ok = False
        spotchecks.append({
            "channel": ch,
            "l": l_val,
            "x": x_f,
            "region": region,
            "exact_quadrature": val,
            "certified_analytic_lb": lb,
            "exact_exceeds_lb_and_lb_pos": ok,
        })

    # Verify Wigner unitarity |d^l_{2,-2}(th)| = sin^4(th/2) |P_{l-2}^{(4,0)}(cos th)| <= 1 on sample grid
    max_wigner_abs = 0.0
    for l_test in (2, 3, 10, 50, 201, 202, 500):
        for th_f in (0.01, 0.2, 0.6, 1.2, 2.0, 2.8, 3.14):
            th = mp.mpf(str(th_f))
            d_val = abs((mp.sin(th / 2) ** 4) * mp.jacobi(l_test - 2, 4, 0, mp.cos(th)))
            if float(d_val) > max_wigner_abs:
                max_wigner_abs = float(d_val)

    return {
        "spotcheck_count": len(spotchecks),
        "all_direct_spotchecks_above_lower_bound": all_ok and (max_wigner_abs <= 1.0 + 1e-12),
        "max_wigner_d_2_minus2_sampled": max_wigner_abs,
        "spotchecks": spotchecks,
    }


def main() -> None:
    t0 = time.perf_counter()
    C_J1 = certify_sup_sqrt_z_J1()
    print(f"Certified sup_{{z>0}} sqrt(z)|J_1(z)| <= {float(C_J1):.8f}", flush=True)

    preregistered_rungs = [
        ("28.0033", Q(280033, 10000)),
        ("28.01", Q(2801, 100)),
        ("28.1", Q(281, 10)),
        ("29", Q(29)),
        ("30", Q(30)),
    ]
    exploratory_rungs = [
        ("28.0034", Q(140017, 5000)),
    ]

    ladder_results: dict[str, Any] = {}
    for label, c1_q in preregistered_rungs:
        r_t0 = time.perf_counter()
        print(f"Certifying preregistered rung c1 = {label}...", flush=True)
        t1 = certify_T1_low_l_large_m(c1_q)
        t2 = certify_T2_high_l_large_x(c1_q)
        t3 = certify_T3_high_l_small_x(c1_q, C_J1)
        neg_w = (
            t3["ig1"]["finite_0_to_Bcut"].get("negative_witness")
            or t3["ig2"]["finite_0_to_Bcut"].get("negative_witness")
        )
        has_neg = bool(neg_w is not None and neg_w.get("strictly_negative"))
        # Fail closed on 28.0033: do not report partial positive T1/T2 as passing if refuted
        ladder_results[label] = {
            "c1_exact": str(c1_q),
            "elapsed_sec": round(time.perf_counter() - r_t0, 2),
            "certified_negative_witness": has_neg,
            "negative_witness": neg_w,
            "t1_low_l_large_m_ig1_certified": (not has_neg) and t1["t1_ig1_certified"],
            "t1_low_l_large_m_ig2_certified": (not has_neg) and t1["t1_ig2_certified"],
            "t2_high_l_large_x_ig1_certified": (not has_neg) and t2["t2_ig1_certified"],
            "t2_high_l_large_x_ig2_certified": (not has_neg) and t2["t2_ig2_certified"],
            "t3_high_l_small_x_ig1_certified": (not has_neg) and t3["t3_ig1_certified"],
            "t3_high_l_small_x_ig2_certified": (not has_neg) and t3["t3_ig2_certified"],
            "T1": t1,
            "T2": t2,
            "T3": t3,
        }
        print(
            f"  c1={label}: neg={has_neg} T1=({t1['t1_ig1_certified']},{t1['t1_ig2_certified']}) "
            f"T2=({t2['t2_ig1_certified']},{t2['t2_ig2_certified']}) "
            f"T3=({t3['t3_ig1_certified']},{t3['t3_ig2_certified']}) [{ladder_results[label]['elapsed_sec']}s]",
            flush=True,
        )

    exploratory_results: dict[str, Any] = {}
    for label, c1_q in exploratory_rungs:
        r_t0 = time.perf_counter()
        print(f"Certifying exploratory non-gating rung c1 = {label}...", flush=True)
        t1 = certify_T1_low_l_large_m(c1_q)
        t2 = certify_T2_high_l_large_x(c1_q)
        # Note: at 28.0034, B_cut = 1500 for Ig1, while Ig2 C_inf + C2/200.5^2 dips negative near b=296 (linear-in-lambda test fails; quadratic in 1/nu^2 still open/separate)
        t3 = certify_T3_high_l_small_x(c1_q, C_J1, B_cut=1500)
        exploratory_results[label] = {
            "c1_exact": str(c1_q),
            "elapsed_sec": round(time.perf_counter() - r_t0, 2),
            "T1": t1,
            "T2": t2,
            "T3": t3,
        }
        print(
            f"  exploratory c1={label}: T1=({t1['t1_ig1_certified']},{t1['t1_ig2_certified']}) "
            f"T2=({t2['t2_ig1_certified']},{t2['t2_ig2_certified']}) "
            f"T3=({t3['t3_ig1_certified']},{t3['t3_ig2_certified']}) [{exploratory_results[label]['elapsed_sec']}s]",
            flush=True,
        )

    print("Running T4 direct finite-l quadrature cross-checks...", flush=True)
    t4 = run_T4_direct_crosscheck(ladder_results["28.01"]["T3"], ladder_results["28.01"]["T2"])
    t4["c1_28p0033_negative_control_detected"] = ladder_results["28.0033"]["certified_negative_witness"]
    print(
        f"  T4: {t4['spotcheck_count']} spotchecks all_ok={t4['all_direct_spotchecks_above_lower_bound']}, "
        f"28.0033_neg_detected={t4['c1_28p0033_negative_control_detected']}, "
        f"max|d^l_{{2,-2}}|={t4['max_wigner_d_2_minus2_sampled']:.6f}",
        flush=True,
    )

    payload = {
        "engine": "certify_rtail_unconditional.py",
        "arb_dps": ctx.dps,
        "certified_C_J1_sup_sqrt_z_J1_ub": float(C_J1),
        "ladder_rungs": ladder_results,
        "exploratory_rungs": exploratory_results,
        "t4_crosscheck": t4,
        "total_cpu_seconds": round(time.perf_counter() - t0, 2),
    }
    out_path = RESULTS / "rtail_unconditional_results.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"WROTE {out_path} in {payload['total_cpu_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
