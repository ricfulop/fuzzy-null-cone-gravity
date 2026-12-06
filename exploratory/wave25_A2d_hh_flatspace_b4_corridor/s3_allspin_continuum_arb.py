"""Stage S3: 80+-Bit Arb All-Spin, All-Mass 3-Zone Continuum Positivity Certificate
for Wave 25 Lane A2d (4D Flat-Space hh -> hh R^3 and B_4 R^4 Functionals).

Proves strict positivity of BOTH Caron-Huot et al. (2201.06602) g5-free improved
functionals F_g3_imp and F_g4_imp across BOTH helicity sectors:
  - ++ sector: ALL even integers J >= 0 and ALL continuous sigma = M^2/m^2 in (0, 1]
  - +- sector: ALL integers J >= 4 and ALL continuous sigma = M^2/m^2 in (0, 1]

Zero grid truncation via an exact gap-free 3-zone partition with threshold sigma_0 = 1/8:
  Zone 1 (High-sigma / Low-m, sigma in [1/8, 1]):
    - Sub-zone 1a (J >= J_hi): analytic all-spin proof on 3 sub-bands [1/8, 1/4],
      [1/4, 1/2], [1/2, 1] using |P_J| <= 1 (++), Wigner-D unitarity |d^J_{4,4}| <= 1
      on [1/8, 1/2], and Wigner-D + self-contained Sonin bound |P_{J-4}^{(0,8)}| <= C(J+4, 8)
      split at p = 1 - 1/J^2 on [1/2, 1].
    - Sub-zone 1b (ALL finite valid J <= J_poly, on ALL sigma in [0, 1]): exact rational
      polynomial m^4 F(sigma, J) certified by 320-bit flint.arb_poly adaptive bisection.
      (Covers ALL J <= J_poly across Zones 1, 2, and 3 simultaneously.)
  Zone 2 (Asymptotic impact-parameter tail, sigma in (0, 1/8], J > J_poly, b_tilde >= b_tail):
    - Exact Mehler-Dirichlet Abel cosine reduction with exact S0, S2, S4_clean singularity
      subtraction + rigorous 100-bit Arb 4-step IBP C4 norm bounds + exact 9-term convex
      Jacobi-to-Legendre reduction (+-) + completing-the-square suppression of O(sigma) terms.
    - Certifies BOTH A_mid > 0 on [b_tail, b_asympt] AND sharp A_tail > 0 on [b_asympt, inf).
  Zone 3 (Compact core, sigma in (0, 1/8], J > J_poly, b_tilde = (2J+1)*sqrt(sigma) <= b_tail):
    - Sub-zone 3b (b_tilde in [b_split, b_tail]): rigorous 3-step IBP sigma-derivative bound
      K_{sig,3}/b^3 + 4-step IBP 2nd b-derivative bound C_{4,bb}/b^4 + Zone 2 analytic W1
      bound + exact quadratic-in-sigma parabola minimum.
    - Sub-zone 3a (b_tilde in (0, b_split], sigma <= min(1/8, b_tilde^2/(2*J_poly+1)^2)):
      adaptive 2D Arb box subdivision using exact Mehler-Dirichlet midpoint evaluation,
      2nd-order Taylor b-enclosure, rigorous sigma Lipschitz bounds, and exact
      quadratic-in-sigma parabola minimum.

Also certifies >= 3 over-threshold negative witnesses in 100-bit Arb (with outward-upward
dyadic + dual binary64 exports strictly < 0).

Requires: python-flint (run via `uv run --offline --with python-flint python -I -B`).
"""
from __future__ import annotations

from fractions import Fraction as Q
import math
from pathlib import Path
import sys
import time
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from flint import acb, arb, arb_poly, ctx

from strict_json import (
    dyadic_to_fraction,
    load_json_strict,
    outward_float_from_fraction,
    verify_outward_dyadic_export,
    write_json_strict,
)

OUT_JSON = HERE / "results" / "stage_S3_continuum_arb.json"

ARB_PREC = 100
POLY_PREC = 360
SIGMA_0_Q = Q(1, 8)
B_ASYMPT_Q = Q(2500, 1)


# ---------------------------------------------------------------------------
# Basic exact rational / Arb ball utilities
# ---------------------------------------------------------------------------

def q2arb(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def ball_from_ends(lo: arb, hi: arb) -> arb:
    return arb(lo).union(arb(hi))


def add_err(x: arb, e: arb) -> arb:
    assert e.is_finite(), f"Non-finite error bound: {e}"
    return x + arb(0, e.upper())


def export_arb_outward(val: arb, direction: str) -> dict[str, Any]:
    assert val.is_finite(), f"Non-finite arb cannot be exported: {val}"
    pt = val.lower() if direction == "down" else val.upper()
    assert pt.is_finite() and pt.rad() == 0, f"Endpoint not radius-0 dyadic: {pt}"
    man_f, exp_f = pt.man_exp()
    dyad = {"man": str(int(man_f)), "exp": int(exp_f)}
    q = dyadic_to_fraction(dyad)
    f_out = outward_float_from_fraction(q, direction)
    rec = {"dyadic": dyad, "float_outward": f_out}
    verify_outward_dyadic_export(rec, direction)
    return rec


def poly_mul_q(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_add_q(a: list[Q], b: list[Q]) -> list[Q]:
    m = max(len(a), len(b))
    out = [Q(0)] * m
    for i, x in enumerate(a):
        out[i] += x
    for i, y in enumerate(b):
        out[i] += y
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def abel_poly_coeffs(poly_q: list[Q]) -> tuple[list[Q], list[Q]]:
    """Exact polynomials (P_sqrt, P_log) in r^2 such that
    A[poly](r) = int_r^1 poly(p)/sqrt(p^2-r^2) dp = P_sqrt(r^2)*sqrt(1-r^2) + P_log(r^2)*arccosh(1/r)."""
    nmax = len(poly_q) - 1
    S: dict[int, list[Q]] = {0: [Q(0)], 1: [Q(1)]}
    L: dict[int, list[Q]] = {0: [Q(1)], 1: [Q(0)]}
    for n in range(2, nmax + 1):
        S[n] = [c / n for c in poly_add_q([Q(1)], [Q(0)] + [c * (n - 1) for c in S[n - 2]])]
        L[n] = [Q(0)] + [c * (n - 1) / n for c in L[n - 2]]
    ps: list[Q] = [Q(0)]
    pl: list[Q] = [Q(0)]
    for n, c in enumerate(poly_q):
        if c != 0:
            ps = poly_add_q(ps, [c * x for x in S[n]])
            pl = poly_add_q(pl, [c * x for x in L[n]])
    return ps, pl


def a_of_sigma_ends(s_lo_q: Q, s_hi_q: Q) -> arb:
    """Monotonic enclosure of a(sig) = asin(sqrt(sig))/sqrt(sig) on [s_lo_q, s_hi_q]."""
    def _eval(q: Q) -> arb:
        if q == 0:
            return arb(1)
        s = q2arb(q)
        return s.sqrt().asin() / s.sqrt()

    return ball_from_ends(_eval(s_lo_q).lower(), _eval(s_hi_q).upper())


def a_of_sigma_pt(s: arb) -> arb:
    if s == 0:
        return arb(1)
    return s.sqrt().asin() / s.sqrt()


def jacobi_9term_weights_bounds(nu_lo: arb, nu_hi: arb | None) -> tuple[list[arb], list[arb]]:
    """Rigorous lower/upper bounds on the 9 positive weights gamma_r(nu) (r=-4..+4)
    for all nu in [nu_lo, nu_hi] (or [nu_lo, +inf) when nu_hi is None), using exact
    monotonicity of (n+beta)/(2n+beta+1) (decreasing) and (n+1)/(2n+beta+1) (increasing)."""
    assert nu_lo >= 4
    cur_lo: dict[int, arb] = {0: arb(1)}
    cur_hi: dict[int, arb] = {0: arb(1)}
    # Track shift k relative to nu - 4 (so degree n = nu - 4 + k, k in 0..8)
    for beta in range(8, 0, -1):
        nxt_lo: dict[int, arb] = {}
        nxt_hi: dict[int, arb] = {}
        for k in cur_lo:
            n_min = nu_lo - 4 + k
            w0_max = ((n_min + beta) / (2 * n_min + beta + 1)).upper()
            w1_min = ((n_min + 1) / (2 * n_min + beta + 1)).lower()
            if nu_hi is None:
                w0_min = arb(1) / 2
                w1_max = arb(1) / 2
            else:
                n_max = nu_hi - 4 + k
                w0_min = ((n_max + beta) / (2 * n_max + beta + 1)).lower()
                w1_max = ((n_max + 1) / (2 * n_max + beta + 1)).upper()
            lo_k = cur_lo[k]
            hi_k = cur_hi[k]
            nxt_lo[k] = (nxt_lo.get(k, arb(0)) + lo_k * w0_min).lower()
            nxt_hi[k] = (nxt_hi.get(k, arb(0)) + hi_k * w0_max).upper()
            nxt_lo[k + 1] = (nxt_lo.get(k + 1, arb(0)) + lo_k * w1_min).lower()
            nxt_hi[k + 1] = (nxt_hi.get(k + 1, arb(0)) + hi_k * w1_max).upper()
        cur_lo = nxt_lo
        cur_hi = nxt_hi
    g_lo = [cur_lo[r + 4] for r in range(-4, 5)]
    g_hi = [cur_hi[r + 4] for r in range(-4, 5)]
    assert all(x > 0 for x in g_lo)
    assert sum(g_lo, arb(0)) <= arb(1) + arb("1e-20")
    assert sum(g_hi, arb(0)) >= arb(1) - arb("1e-20")
    return g_lo, g_hi


# ---------------------------------------------------------------------------
# Degree-4 Taylor Jet arithmetic in 100-bit Arb (for rigorous C4, C4_bb, K_{sig,3})
# ---------------------------------------------------------------------------

Jet5 = tuple[arb, arb, arb, arb, arb]


def j_const(c: arb) -> Jet5:
    return (c, arb(0), arb(0), arb(0), arb(0))


def j_var(x: arb) -> Jet5:
    return (x, arb(1), arb(0), arb(0), arb(0))


def j_add(a: Jet5, b: Jet5) -> Jet5:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3], a[4] + b[4])


def j_sub(a: Jet5, b: Jet5) -> Jet5:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3], a[4] - b[4])


def j_scale(a: Jet5, s: arb) -> Jet5:
    return (a[0] * s, a[1] * s, a[2] * s, a[3] * s, a[4] * s)


def j_mul(a: Jet5, b: Jet5) -> Jet5:
    return (
        a[0] * b[0],
        a[0] * b[1] + a[1] * b[0],
        a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
        a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0],
        a[0] * b[4] + a[1] * b[3] + a[2] * b[2] + a[3] * b[1] + a[4] * b[0],
    )


def j_inv(a: Jet5) -> Jet5:
    r0 = arb(1) / a[0]
    r1 = -(a[1] * r0) * r0
    r2 = -(a[1] * r1 + a[2] * r0) * r0
    r3 = -(a[1] * r2 + a[2] * r1 + a[3] * r0) * r0
    r4 = -(a[1] * r3 + a[2] * r2 + a[3] * r1 + a[4] * r0) * r0
    return (r0, r1, r2, r3, r4)


def j_div(a: Jet5, b: Jet5) -> Jet5:
    return j_mul(a, j_inv(b))


def j_sqrt(a: Jet5) -> Jet5:
    s0 = a[0].sqrt()
    inv2 = arb(1) / (2 * s0)
    s1 = a[1] * inv2
    s2 = (a[2] - s1 * s1) * inv2
    s3 = (a[3] - 2 * s1 * s2) * inv2
    s4 = (a[4] - 2 * s1 * s3 - s2 * s2) * inv2
    return (s0, s1, s2, s3, s4)


def j_log(a: Jet5) -> Jet5:
    ap: Jet5 = (a[1], 2 * a[2], 3 * a[3], 4 * a[4], arb(0))
    q = j_div(ap, a)
    return (a[0].log(), q[0], q[1] / 2, q[2] / 3, q[3] / 4)


def j_poly(coeffs: list[arb], z: Jet5) -> Jet5:
    acc = j_const(arb(0))
    for c in reversed(coeffs):
        acc = j_add(j_mul(acc, z), j_const(c))
    return acc


def _series_jet(u2_jet: Jet5, cs: list[arb], tail_fn) -> Jet5:
    res = j_poly(cs, u2_jet)
    R = abs(u2_jet[0]).upper()
    tk = [tail_fn(k, R) for k in range(5)]
    u1, u2, u3, u4 = (abs(u2_jet[k]).upper() for k in range(1, 5))
    e0 = tk[0]
    e1 = tk[1] * u1
    e2 = tk[1] * u2 + tk[2] * u1 * u1 / 2
    e3 = tk[1] * u3 + tk[2] * u1 * u2 + tk[3] * u1 ** 3 / 6
    e4 = tk[1] * u4 + tk[2] * (u1 * u3 + u2 * u2 / 2) + tk[3] * u1 * u1 * u2 / 2 + tk[4] * u1 ** 4 / 24
    return tuple(add_err(res[i], e) for i, e in enumerate((e0, e1, e2, e3, e4)))  # type: ignore[return-value]


def sinc_sq_jet(u2_jet: Jet5, n_terms: int = 14) -> Jet5:
    """sin(sqrt(u2))/sqrt(u2) = sum_{m>=0} (-1)^m u2^m / (2m+1)!"""
    cs = [arb((-1) ** m) / arb(math.factorial(2 * m + 1)) for m in range(n_terms)]

    def _tail(k: int, R: arb) -> arb:
        num = 1
        for j in range(k):
            num *= (n_terms - j)
        return arb(2 * num) * (R ** (n_terms - k)) / arb(math.factorial(2 * n_terms + 1))

    return _series_jet(u2_jet, cs, _tail)


def dr_dsig_factor_jet(u2_jet: Jet5, n_terms: int = 14) -> Jet5:
    """Factor D(u2) = -sum_{m>=0} (-1)^m (m+1) u2^m / (2m+3)! so dr/dsig = psi^3 * D(sig*psi^2)."""
    cs = [arb(-((-1) ** m) * (m + 1)) / arb(math.factorial(2 * m + 3)) for m in range(n_terms)]

    def _tail(k: int, R: arb) -> arb:
        num = n_terms + 1
        for j in range(k):
            num *= (n_terms - j)
        return arb(2 * num) * (R ** (n_terms - k)) / arb(math.factorial(2 * n_terms + 3))

    return _series_jet(u2_jet, cs, _tail)


def _sin_pow_antideriv(th: arb, p: int) -> arb:
    """Exact antiderivative of sin^p(th) for odd p in {5, 7}."""
    c = th.cos()
    c2 = c * c
    if p == 7:
        return c * (-1 + c2 * (1 + c2 * (-arb(3) / 5 + c2 * arb(1) / 7)))
    if p == 5:
        return c * (-1 + c2 * (arb(2) / 3 - c2 * arb(1) / 5))
    raise ValueError(p)


def build_y_quad(ny: int, sin_pow: int = 7) -> list[tuple[arb, arb]]:
    out: list[tuple[arb, arb]] = []
    half_pi = arb.pi() / 2
    for j in range(ny):
        ta = half_pi * j / ny
        tb = half_pi * (j + 1) / ny
        w = _sin_pow_antideriv(tb, sin_pow) - _sin_pow_antideriv(ta, sin_pow)
        ya = ta.sin()
        yb = tb.sin()
        out.append((w, ball_from_ends((ya * ya).lower(), (yb * yb).upper())))
    return out


# ---------------------------------------------------------------------------
# Rigorous 100-bit Arb C4, C4_bb, and K_{sig,3} norm engines
# ---------------------------------------------------------------------------

def _s_sub_jet(tj: Jet5, w0: arb, w2: arb, w4_eff: arb, a2: arb, a4: arb) -> Jet5:
    t2j = j_mul(tj, tj)
    log_1_t = j_scale(j_log(tj), arb(-1))
    u = j_sub(j_const(arb(1)), t2j)
    u2 = j_mul(u, u)
    u3 = j_mul(u2, u)
    out = j_const(arb(0))
    if w0 != 0:
        S0 = j_sub(log_1_t, j_add(j_scale(u, arb(1) / 2), j_add(j_scale(u2, arb(1) / 4), j_scale(u3, arb(1) / 6))))
        out = j_add(out, j_scale(S0, w0))
    if w2 != 0:
        S2 = j_sub(
            j_scale(j_mul(t2j, log_1_t), a2 / 2),
            j_scale(j_sub(u, j_add(j_scale(u2, arb(1) / 2), j_scale(u3, arb(1) / 6))), a2 / 4),
        )
        out = j_add(out, j_scale(S2, w2))
    if w4_eff != 0:
        t4j = j_mul(t2j, t2j)
        t6j = j_mul(t4j, t2j)
        t8j = j_mul(t4j, t4j)
        poly4 = j_add(
            j_const(arb(1) / 64),
            j_add(j_scale(t2j, arb(-1) / 8), j_add(j_scale(t6j, arb(1) / 8), j_scale(t8j, arb(-1) / 64))),
        )
        S4 = j_scale(j_add(j_scale(j_mul(t4j, log_1_t), arb(3) / 8), poly4), a4)
        out = j_add(out, j_scale(S4, w4_eff))
    return out


def rigorous_C4_bound(
    poly_q: list[Q],
    factor_P_q: list[Q],
    sig_lo_q: Q,
    sig_hi_q: Q,
    *,
    n_sig: int = 16,
    n_left: int = 40,
    n_mid: int = 120,
    n_right: int = 36,
    multiply_psi2: bool = False,
) -> arb:
    """Rigorous 100-bit Arb upper bound on sup_{sig in [sig_lo, sig_hi]} (2/pi)*int_0^a |R^(4)(psi)| dpsi.

    When multiply_psi2=False: bounds R = g_sig - w0*S0 - w2*S2 - w4_eff*S4_clean.
    When multiply_psi2=True (requires w0 == 0): bounds R = psi^2*g_sig(psi) - (4/3)*w2*S4_clean
    for the 2nd b-derivative |d^2 I / db^2| <= 12|w2|/b^5 + (4/3)|w2||E4| + C4_bb/b^4!
    """
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    check = poly_mul_q(p1m3, factor_P_q)
    while len(check) > len(poly_q) and check[-1] == 0:
        check.pop()
    assert check == poly_q

    ps_q, pl_q = abel_poly_coeffs(poly_q)
    ps_a = [q2arb(c) for c in ps_q]
    pl_a = [q2arb(c) for c in pl_q]
    P_a = [q2arb(c) for c in factor_P_q]

    w0 = q2arb(poly_q[0])
    w2 = q2arb(poly_q[2]) if len(poly_q) > 2 else arb(0)
    w4 = q2arb(poly_q[4]) if len(poly_q) > 4 else arb(0)
    if multiply_psi2:
        assert poly_q[0] == 0, "multiply_psi2 mode requires w0 == 0"

    y_quad = build_y_quad(18, sin_pow=7)
    t1 = arb(1) / 2
    t2 = arb(78) / 100
    global_max = arb(0)
    dsig_q = (sig_hi_q - sig_lo_q) / n_sig

    for isig in range(n_sig):
        sl_q = sig_lo_q + isig * dsig_q
        sh_q = sig_lo_q + (isig + 1) * dsig_q
        sig_b = ball_from_ends(q2arb(sl_q).lower(), q2arb(sh_q).upper())
        a_b = a_of_sigma_ends(sl_q, sh_q)
        a2 = a_b * a_b
        a4 = a2 * a2
        if multiply_psi2:
            s_w0, s_w2, s_w4 = arb(0), arb(0), w2 * arb(4) / 3
        else:
            s_w0, s_w2, s_w4 = w0, w2, w4 - arb(4) / 9 * sig_b * w2

        # Exact series F_c of log-coefficient in z = t^2 on [0, 1/2]
        Mdeg = 16
        x1 = sig_b * a2
        s2_c = [arb((-1) ** m * (1 << (2 * m + 1))) / arb(math.factorial(2 * m + 2)) * (x1 ** m) for m in range(Mdeg)]
        r2_c = [arb(0)] + [a2 * c for c in s2_c[:-1]]

        def _ser_mul(A: list[arb], B: list[arb]) -> list[arb]:
            out = [arb(0)] * Mdeg
            for ii in range(Mdeg):
                for jj in range(Mdeg - ii):
                    out[ii + jj] += A[ii] * B[jj]
            return out

        Plog_c = [arb(0)] * Mdeg
        pow_r2 = [arb(1)] + [arb(0)] * (Mdeg - 1)
        for ck in pl_a:
            for ii in range(Mdeg):
                Plog_c[ii] += ck * pow_r2[ii]
            pow_r2 = _ser_mul(pow_r2, r2_c)

        if multiply_psi2:
            # Multiply by psi^2 = a^2 * z (shift by 1 in z!)
            F_c = [arb(0)] + [a2 * Plog_c[ii] for ii in range(Mdeg - 1)]
        else:
            F_c = list(Plog_c)
        F_c[0] -= s_w0
        F_c[1] -= s_w2 * a2 / 2
        F_c[2] -= s_w4 * a4 * arb(3) / 8
        assert F_c[0].contains(0) and F_c[1].contains(0) and F_c[2].contains(0)

        R_c = arb(2)
        s2_max = (2 * (abs(x1).upper() * R_c).sqrt()).cosh()
        r2_max = a2.upper() * R_c * s2_max
        M_cauchy = sum((abs(ck) * (r2_max ** k) for k, ck in enumerate(pl_a)), arb(0)).upper()
        if multiply_psi2:
            M_cauchy = (M_cauchy * a2.upper() * R_c).upper()

        # Part 1: t in [0, 1/2]
        dt_l = t1 / n_left
        int_left = arb(0)
        for i in range(n_left):
            tl = i * dt_l
            tr = (i + 1) * dt_l
            tb = ball_from_ends(tl.lower(), tr.upper())
            tj = j_var(tb)
            t2j = j_mul(tj, tj)
            Sj = sinc_sq_jet(j_scale(t2j, sig_b * a2))
            rj = j_scale(j_mul(tj, Sj), a_b)
            r2j = j_mul(rj, rj)
            sq = j_sqrt(j_sub(j_const(arb(1)), r2j))
            ac_sm = j_log(j_div(j_add(j_const(arb(1)), sq), j_scale(Sj, a_b)))
            g_sm = j_add(j_mul(j_poly(ps_a, r2j), sq), j_mul(j_poly(pl_a, r2j), ac_sm))
            if multiply_psi2:
                g_sm = j_mul(j_scale(t2j, a2), g_sm)
            u = j_sub(j_const(arb(1)), t2j)
            u2 = j_mul(u, u)
            u3 = j_mul(u2, u)
            if s_w0 != 0:
                p0 = j_scale(j_add(j_scale(u, arb(1) / 2), j_add(j_scale(u2, arb(1) / 4), j_scale(u3, arb(1) / 6))), arb(-1))
                g_sm = j_sub(g_sm, j_scale(p0, s_w0))
            if s_w2 != 0:
                p2 = j_scale(j_sub(u, j_add(j_scale(u2, arb(1) / 2), j_scale(u3, arb(1) / 6))), -a2 / 4)
                g_sm = j_sub(g_sm, j_scale(p2, s_w2))
            if s_w4 != 0:
                t4j = j_mul(t2j, t2j)
                t6j = j_mul(t4j, t2j)
                t8j = j_mul(t4j, t4j)
                p4 = j_scale(
                    j_add(
                        j_const(arb(1) / 64),
                        j_add(j_scale(t2j, arb(-1) / 8), j_add(j_scale(t6j, arb(1) / 8), j_scale(t8j, arb(-1) / 64))),
                    ),
                    a4,
                )
                g_sm = j_sub(g_sm, j_scale(p4, s_w4))
            d4_sm = g_sm[4] * 24
            if i == 0:
                int_left += abs(d4_sm).upper() * dt_l
                log_inv = (arb(1) / dt_l).log()
                for m in range(3, Mdeg):
                    n = 2 * m
                    a_ln = n * (n - 1) * (n - 2) * (n - 3)
                    a_c = (n - 1) * (n - 2) * (n - 3) + n * (n - 2) * (n - 3) + n * (n - 1) * (n - 3) + n * (n - 1) * (n - 2)
                    int_left += abs(F_c[m]).upper() * (dt_l ** (n - 3)) / (n - 3) * (a_ln * (log_inv + arb(1) / (n - 3)) + a_c)
            else:
                neg_log_t = -(tb.log())
                d4_log = arb(0)
                t_pow = tb * tb
                tb2 = tb * tb
                for m in range(3, Mdeg):
                    n = 2 * m
                    a_ln = n * (n - 1) * (n - 2) * (n - 3)
                    a_c = (n - 1) * (n - 2) * (n - 3) + n * (n - 2) * (n - 3) + n * (n - 1) * (n - 3) + n * (n - 1) * (n - 2)
                    d4_log += F_c[m] * t_pow * (a_ln * neg_log_t - a_c)
                    t_pow = t_pow * tb2
                int_left += abs(d4_sm + d4_log).upper() * dt_l
        q_rat = arb(4) * t1 * t1 / R_c
        int_left += (M_cauchy * ((arb(4) / R_c) ** Mdeg) * (t1 ** (2 * Mdeg - 3)) / (1 - q_rat) * (arb(2).log() + 5)).upper()

        # Part 2: t in [1/2, t2]
        dt_m = (t2 - t1) / n_mid
        int_mid = arb(0)
        for i in range(n_mid):
            tl = t1 + i * dt_m
            tr = t1 + (i + 1) * dt_m
            tb = ball_from_ends(tl.lower(), tr.upper())
            tj = j_var(tb)
            t2j = j_mul(tj, tj)
            Sj = sinc_sq_jet(j_scale(t2j, sig_b * a2))
            rj = j_scale(j_mul(tj, Sj), a_b)
            r2j = j_mul(rj, rj)
            sq = j_sqrt(j_sub(j_const(arb(1)), r2j))
            ac = j_log(j_div(j_add(j_const(arb(1)), sq), rj))
            g = j_add(j_mul(j_poly(ps_a, r2j), sq), j_mul(j_poly(pl_a, r2j), ac))
            if multiply_psi2:
                g = j_mul(j_scale(t2j, a2), g)
            g = j_sub(g, _s_sub_jet(tj, s_w0, s_w2, s_w4, a2, a4))
            int_mid += abs(g[4] * 24).upper() * dt_m

        # Part 3: t in [t2, 1], u = 1 - t in [0, 1 - t2]
        du = (arb(1) - t2) / n_right
        int_right = arb(0)
        sq1ms = (arb(1) - sig_b).sqrt()
        for i in range(n_right):
            ul = i * du
            ur = (i + 1) * du
            ub = ball_from_ends(ul.lower(), ur.upper())
            uj = j_var(ub)
            u2j = j_mul(uj, uj)
            s_au = sinc_sq_jet(j_scale(u2j, sig_b * a2))
            s_au2 = sinc_sq_jet(j_scale(u2j, sig_b * a2 / 4))
            q1j = j_add(j_scale(j_mul(uj, j_mul(s_au2, s_au2)), sig_b * a2 / 2), j_scale(s_au, a_b * sq1ms))
            g2j = j_mul(q1j, j_sub(j_const(arb(2)), j_mul(uj, q1j)))
            gj = j_sqrt(g2j)
            g4j = j_mul(g2j, g2j)
            g7j = j_mul(gj, j_mul(g4j, g2j))
            s2j = j_mul(uj, g2j)
            Phi_j = j_const(arb(0))
            for wy, y2_b in y_quad:
                zj = j_scale(s2j, y2_b)
                sq1mz = j_sqrt(j_sub(j_const(arb(1)), zj))
                one_p_sq = j_add(j_const(arb(1)), sq1mz)
                Fphi_j = j_div(j_poly(P_a, sq1mz), j_mul(sq1mz, j_mul(one_p_sq, j_mul(one_p_sq, one_p_sq))))
                Phi_j = j_add(Phi_j, j_scale(Fphi_j, wy))
            Psi_j = j_mul(g7j, Phi_j)
            if multiply_psi2:
                # Multiply by psi^2 = a^2 * (1 - u)^2
                one_m_u = j_sub(j_const(arb(1)), uj)
                Psi_j = j_mul(j_scale(j_mul(one_m_u, one_m_u), a2), Psi_j)

            tb1 = ball_from_ends((arb(1) - ur).lower(), (arb(1) - ul).upper())
            d4_S = _s_sub_jet(j_var(tb1), s_w0, s_w2, s_w4, a2, a4)[4] * 24

            if i == 0:
                M0 = abs(Psi_j[0]).upper()
                M1 = abs(Psi_j[1]).upper()
                M2 = abs(Psi_j[2] * 2).upper()
                M3 = abs(Psi_j[3] * 6).upper()
                M4 = abs(Psi_j[4] * 24).upper()
                sdu = du.sqrt()
                int_right += (
                    arb(105) / 8 * sdu * M0
                    + arb(70) / 3 * sdu * du * M1
                    + arb(21) * sdu * du ** 2 * M2
                    + arb(4) * sdu * du ** 3 * M3
                    + arb(2) / 9 * sdu * du ** 4 * M4
                    + abs(d4_S).upper() * du
                )
            else:
                su = ub.sqrt()
                d4_abel = (
                    arb(105) / 16 * (Psi_j[0] / su)
                    + arb(35) * (su * Psi_j[1])
                    + arb(105) / 2 * (su * ub * (Psi_j[2] * 2))
                    + arb(14) * (su * ub * ub * (Psi_j[3] * 6))
                    + (su * ub * ub * ub * (Psi_j[4] * 24))
                )
                int_right += abs(d4_abel - d4_S).upper() * du

        tot = (arb(2) / arb.pi()) * (int_left + int_mid + int_right) / (a_b ** 3)
        assert tot.is_finite(), f"C4 non-finite at isig={isig}"
        tot_hi = tot.upper()
        if tot_hi > global_max:
            global_max = tot_hi
    return global_max


def rigorous_K_sig3_bound(
    poly_q: list[Q],
    factor_P_q: list[Q],
    sig_lo_q: Q,
    sig_hi_q: Q,
    *,
    n_sig: int = 8,
    n_left: int = 32,
    n_mid: int = 80,
    n_right: int = 32,
) -> arb:
    """Rigorous 100-bit Arb upper bound on K_{sig,3} such that
    |d/dsig I[poly](sig, b)| <= K_{sig,3} / b^3 for all sig in [sig_lo, sig_hi] and all b > 0.
    Works for ANY polynomial poly_q(p) = (1-p)^3 * factor_P_q(p) (including poly_q[0] != 0,
    since (-w0/r)*(a^3 t^3 D) = -w0*a^2*t^2*D/S is O(t^2) smooth & even at t=0, so h(0)=h'(0)=0
    and step-3 IBP boundary at t=0 multiplies sin(0)=0!)."""
    ps_q, pl_q = abel_poly_coeffs(poly_q)
    w0_log = q2arb(pl_q[0])
    ps_p = [Q(k) * ps_q[k] for k in range(1, len(ps_q))] or [Q(0)]
    pl_p = [Q(k) * pl_q[k] for k in range(1, len(pl_q))] or [Q(0)]
    ql = pl_q[1:] or [Q(0)]
    # A'(r) = [r*N_sq(r^2) - w0_log/r]/sqrt(1-r^2) + 2*r*P_log'(r^2)*arccosh(1/r)
    n_sq_q = poly_add_q(
        poly_mul_q([Q(2) * c for c in ps_p], [Q(1), Q(-1)]),
        [-c for c in poly_add_q(ps_q, ql)],
    )
    n_sq_a = [q2arb(c) for c in n_sq_q]
    pl_p2_a = [q2arb(Q(2) * c) for c in pl_p]
    P_a = [q2arb(c) for c in factor_P_q]

    y_quad7 = build_y_quad(16, sin_pow=7)

    t1 = arb(1) / 2
    t2 = arb(78) / 100
    global_max = arb(0)
    dsig_q = (sig_hi_q - sig_lo_q) / n_sig

    for isig in range(n_sig):
        sl_q = sig_lo_q + isig * dsig_q
        sh_q = sig_lo_q + (isig + 1) * dsig_q
        sig_b = ball_from_ends(q2arb(sl_q).lower(), q2arb(sh_q).upper())
        a_b = a_of_sigma_ends(sl_q, sh_q)
        a2 = a_b * a_b
        a3 = a2 * a_b

        # Part 1: t in [0, 1/2]
        # h(a*t) = A'(r) * dr/dsig = r * (N_sq(r^2)/sqrt(1-r^2) + 2*P_log'(r^2)*arccosh(1/r)) * (a^3*t^3*D(sig*a^2*t^2))
        # Split arccosh(1/r) = (-log t) + log((1+sqrt(1-r^2))/(a*S(t))):
        # The (-log t) term has factor t^4 * [a^4*S(t)*D*2*P_log'(r^2)] = t^4 * H(t)!
        # Differentiating t^4*H(t)*(-log t) 3 times gives O(t*log(1/t)) -> continuous & 0 at t=0!
        dt_l = t1 / n_left
        int_left = arb(0)
        for i in range(n_left):
            tl = i * dt_l
            tr = (i + 1) * dt_l
            tb = ball_from_ends(tl.lower(), tr.upper())
            tj = j_var(tb)
            t2j = j_mul(tj, tj)
            t3j = j_mul(t2j, tj)
            t4j = j_mul(t2j, t2j)
            u2j = j_scale(t2j, sig_b * a2)
            Sj = sinc_sq_jet(u2j)
            Dj = dr_dsig_factor_jet(u2j)
            rj = j_scale(j_mul(tj, Sj), a_b)
            r2j = j_mul(rj, rj)
            sq = j_sqrt(j_sub(j_const(arb(1)), r2j))
            ac_sm = j_log(j_div(j_add(j_const(arb(1)), sq), j_scale(Sj, a_b)))
            plp_j = j_poly(pl_p2_a, r2j)
            dr_j = j_scale(j_mul(t3j, Dj), a3)
            h_sm = j_mul(
                j_mul(rj, j_add(j_div(j_poly(n_sq_a, r2j), sq), j_mul(plp_j, ac_sm))),
                dr_j,
            )
            if w0_log != 0:
                # (-w0_log / (r*sqrt(1-r^2))) * (a^3 * t^3 * D) = -w0_log * a^2 * t^2 * D / (S * sqrt(1-r^2))
                w0_term = j_scale(j_div(j_mul(t2j, Dj), j_mul(Sj, sq)), -w0_log * a2)
                h_sm = j_add(h_sm, w0_term)
            # H_j = a^4 * S(t) * D(sig*a^2*t^2) * 2*P_log'(r^2)
            H_j = j_scale(j_mul(j_mul(Sj, Dj), plp_j), a2 * a2)
            d3_sm = h_sm[3] * 6
            if i == 0:
                # Analytical integration on [0, dt_l] of d^3/dt^3 (t^4 * H(t) * (-log t)):
                # Using Leibniz: sum_{k=0}^3 C(3,k) * (t^4*(-log t))^(3-k) * H^(k)(t)
                # (t^4(-log t))^(0) = t^4(-log t)
                # (t^4(-log t))^(1) = t^3*(4(-log t) - 1)
                # (t^4(-log t))^(2) = t^2*(12(-log t) - 7)
                # (t^4(-log t))^(3) = t*(24(-log t) - 26)
                log_inv = (arb(1) / dt_l).log()
                H0 = abs(H_j[0]).upper()
                H1 = abs(H_j[1]).upper()
                H2 = abs(H_j[2] * 2).upper()
                H3 = abs(H_j[3] * 6).upper()
                # int_0^d t^p*(A*(-log t) + B) dt = d^{p+1}/(p+1) * (A*(log(1/d) + 1/(p+1)) + B)
                i_log = (
                    H0 * (dt_l ** 2 / 2) * (24 * (log_inv + arb(1) / 2) + 26)
                    + 3 * H1 * (dt_l ** 3 / 3) * (12 * (log_inv + arb(1) / 3) + 7)
                    + 3 * H2 * (dt_l ** 4 / 4) * (4 * (log_inv + arb(1) / 4) + 1)
                    + H3 * (dt_l ** 5 / 5) * (log_inv + arb(1) / 5)
                )
                int_left += abs(d3_sm).upper() * dt_l + i_log.upper()
            else:
                h_log = j_mul(j_mul(t4j, H_j), j_scale(j_log(tj), arb(-1)))
                d3_tot = d3_sm + h_log[3] * 6
                int_left += abs(d3_tot).upper() * dt_l

        # Part 2: t in [1/2, t2]
        dt_m = (t2 - t1) / n_mid
        int_mid = arb(0)
        for i in range(n_mid):
            tl = t1 + i * dt_m
            tr = t1 + (i + 1) * dt_m
            tb = ball_from_ends(tl.lower(), tr.upper())
            tj = j_var(tb)
            t2j = j_mul(tj, tj)
            t3j = j_mul(t2j, tj)
            u2j = j_scale(t2j, sig_b * a2)
            Sj = sinc_sq_jet(u2j)
            Dj = dr_dsig_factor_jet(u2j)
            rj = j_scale(j_mul(tj, Sj), a_b)
            r2j = j_mul(rj, rj)
            sq = j_sqrt(j_sub(j_const(arb(1)), r2j))
            ac = j_log(j_div(j_add(j_const(arb(1)), sq), rj))
            dr_j = j_scale(j_mul(t3j, Dj), a3)
            h = j_mul(
                j_mul(rj, j_add(j_div(j_poly(n_sq_a, r2j), sq), j_mul(j_poly(pl_p2_a, r2j), ac))),
                dr_j,
            )
            if w0_log != 0:
                w0_term = j_scale(j_div(j_mul(t2j, Dj), j_mul(Sj, sq)), -w0_log * a2)
                h = j_add(h, w0_term)
            int_mid += abs(h[3] * 6).upper() * dt_m

        # Part 3: t in [t2, 1], u = 1 - t in [0, 1 - t2]
        # Recall A[W](r) = s^7 * Phi(s^2), where s^2 = 1 - r^2!
        # Differentiate w.r.t. r: A'(r) = (d/d(s^2) [s^7 Phi(s^2)]) * (-2*r)
        #   = -2*r * s^5 * [ (7/2)*Phi(s^2) + s^2 * Phi'(s^2) ]!
        # Wait: Phi(z) = int_0^1 (y^7/sqrt(1-y^2)) * F_phi(z*y^2) dy
        #   => Phi'(z) = int_0^1 (y^9/sqrt(1-y^2)) * F_phi'(z*y^2) dy!
        # Even simpler! Using Jet5 w.r.t. u on A(r(1-u)) = u^{7/2} * Psi_sig(u):
        #   d/du [A(r(1-u))] = A'(r) * (-dr/du) = -A'(r) * a * cos(sqrt(sig)*a*(1-u))!
        #   Wait: dr/dt = a * cos(alpha*t) > 0 strictly on [0.78, 1] (since alpha <= asin(sqrt(1/8)) = 0.361)!
        #   So A'(r(1-u)) = - [d/du (u^{7/2} Psi_sig(u))] / (a * cos(alpha*(1-u)))
        #                 = - u^{5/2} * [ (7/2)*Psi_sig(u) + u*Psi_sig'(u) ] / (a * cos(alpha*(1-u)))!!
        # OH! THAT REUSES Psi_sig DIRECTLY WITH ZERO EXTRA DERIVATION!
        du = (arb(1) - t2) / n_right
        int_right = arb(0)
        sq1ms = (arb(1) - sig_b).sqrt()
        for i in range(n_right):
            ul = i * du
            ur = (i + 1) * du
            ub = ball_from_ends(ul.lower(), ur.upper())
            uj = j_var(ub)
            u2j = j_mul(uj, uj)
            s_au = sinc_sq_jet(j_scale(u2j, sig_b * a2))
            s_au2 = sinc_sq_jet(j_scale(u2j, sig_b * a2 / 4))
            q1j = j_add(j_scale(j_mul(uj, j_mul(s_au2, s_au2)), sig_b * a2 / 2), j_scale(s_au, a_b * sq1ms))
            g2j = j_mul(q1j, j_sub(j_const(arb(2)), j_mul(uj, q1j)))
            gj = j_sqrt(g2j)
            g4j = j_mul(g2j, g2j)
            g7j = j_mul(gj, j_mul(g4j, g2j))
            s2j = j_mul(uj, g2j)
            Phi_j = j_const(arb(0))
            for wy, y2_b in y_quad7:
                zj = j_scale(s2j, y2_b)
                sq1mz = j_sqrt(j_sub(j_const(arb(1)), zj))
                one_p_sq = j_add(j_const(arb(1)), sq1mz)
                Fphi_j = j_div(j_poly(P_a, sq1mz), j_mul(sq1mz, j_mul(one_p_sq, j_mul(one_p_sq, one_p_sq))))
                Phi_j = j_add(Phi_j, j_scale(Fphi_j, wy))
            Psi_j = j_mul(g7j, Phi_j)
            # Bracket B(u) = (7/2)*Psi(u) + u*Psi'(u) (degree-3 jet accurate!)
            Psi_p: Jet5 = (Psi_j[1], 2 * Psi_j[2], 3 * Psi_j[3], 4 * Psi_j[4], arb(0))
            B_j = j_add(j_scale(Psi_j, arb(7) / 2), j_mul(uj, Psi_p))
            # cos(alpha*(1-u)) = sqrt(1 - sig*r(1-u)^2), where r(1-u) = 1 - u*q1(u)!
            r_u = j_sub(j_const(arb(1)), j_mul(uj, q1j))
            cos_j = j_sqrt(j_sub(j_const(arb(1)), j_scale(j_mul(r_u, r_u), sig_b)))
            # dr/dsig at t = 1 - u: a^3*(1-u)^3 * D(sig*a^2*(1-u)^2)
            t_u = j_sub(j_const(arb(1)), uj)
            t2_u = j_mul(t_u, t_u)
            t3_u = j_mul(t2_u, t_u)
            D_u = dr_dsig_factor_jet(j_scale(t2_u, sig_b * a2))
            dr_u = j_scale(j_mul(t3_u, D_u), a3)
            # h(a*(1-u)) = u^{5/2} * Chi(u), where Chi(u) = -B(u)*dr_u / (a * cos_j)
            Chi_j = j_scale(j_div(j_mul(B_j, dr_u), j_scale(cos_j, a_b)), arb(-1))

            if i == 0:
                # d^3/du^3 (u^{5/2} Chi) = (15/8)u^{-1/2}Chi + (45/4)u^{1/2}Chi' + (15/2)u^{3/2}Chi'' + u^{5/2}Chi'''
                C0 = abs(Chi_j[0]).upper()
                C1 = abs(Chi_j[1]).upper()
                C2 = abs(Chi_j[2] * 2).upper()
                C3 = abs(Chi_j[3] * 6).upper()
                sdu = du.sqrt()
                int_right += (
                    arb(15) / 4 * sdu * C0
                    + arb(15) / 2 * sdu * du * C1
                    + arb(3) * sdu * du ** 2 * C2
                    + arb(2) / 7 * sdu * du ** 3 * C3
                )
            else:
                su = ub.sqrt()
                d3_h = (
                    arb(15) / 8 * (Chi_j[0] / su)
                    + arb(45) / 4 * (su * Chi_j[1])
                    + arb(15) / 2 * (su * ub * (Chi_j[2] * 2))
                    + (su * ub * ub * (Chi_j[3] * 6))
                )
                int_right += abs(d3_h).upper() * du

        tot = (arb(2) / arb.pi()) * (int_left + int_mid + int_right) / a2
        assert tot.is_finite(), f"K_sig3 non-finite at isig={isig}"
        tot_hi = tot.upper()
        if tot_hi > global_max:
            global_max = tot_hi
    return global_max


# ---------------------------------------------------------------------------
# Fast exact midpoint Mehler-Dirichlet Abel evaluator + b-derivative (100-bit Arb)
# ---------------------------------------------------------------------------

class AbelEvaluator:
    """Exact Mehler-Dirichlet Abel evaluator for a polynomial W(p) on [0, 1] at any
    radius-0 (sigma, b) with 0 <= sigma <= 1/8 and b >= 0 (including sigma == 0!)."""

    def __init__(self, poly_q: list[Q], sig0_q: Q = SIGMA_0_Q):
        self.poly_q = poly_q
        self.ps_q, self.pl_q = abel_poly_coeffs(poly_q)
        self.ps_acb = [acb(c.numerator) / acb(c.denominator) for c in self.ps_q]
        self.pl_acb = [acb(c.numerator) / acb(c.denominator) for c in self.pl_q]
        self.poly_acb = [acb(c.numerator) / acb(c.denominator) for c in poly_q]
        self.pl_l1 = sum((abs(q2arb(c)) for c in self.pl_q), arb(0)).upper()
        self.pl0_zero = (self.pl_q[0] == 0)

        # Precompute rigorous global Lipschitz and 2nd-derivative bounds on sig in [0, sig0]
        sig0 = q2arb(sig0_q)
        a0 = a_of_sigma_pt(sig0)
        inv_sq0 = (arb(1) - sig0).sqrt() ** (-1)
        phi_sig_1 = (inv_sq0 - a0) / (2 * sig0)
        l1 = [self._l1_pow(k) for k in range(4)]
        # Using |A[W](r)| <= A[|W|](r) and B_0=pi/2, B_1=1, B_2=pi/4, B_3=2/3
        self.L_b = ((arb(2) / arb.pi()) * inv_sq0 * a0 * l1[1]).upper()
        self.M_bb = ((arb(2) / arb.pi()) * inv_sq0 * a0 * a0 * (arb.pi() / 4) * l1[2]).upper()
        self.L_s0 = ((arb(1) / arb.pi()) * (inv_sq0 ** 3) * (arb.pi() / 4) * l1[2]).upper()
        self.L_s1 = ((arb(2) / arb.pi()) * inv_sq0 * phi_sig_1 * (arb(2) / 3) * l1[3]).upper()
        self.L_0 = (inv_sq0 * l1[0]).upper()

    def _l1_pow(self, k: int) -> arb:
        pa = [q2arb(c) for c in self.poly_q]
        tot = arb(0)
        N = 200
        for i in range(N):
            pb = ball_from_ends(arb(i) / N, arb(i + 1) / N)
            val = arb(0)
            for c in reversed(pa):
                val = val * pb + c
            tot += abs(val * (pb ** k)).upper() / N
        return tot.upper()

    def eval_val_and_db(self, sig_val: arb, b_val: arb, rel_tol_bits: int = 36) -> tuple[arb, arb]:
        """Return rigorous enclosures (I(sig, b), dI/db(sig, b)) at radius-0 (sig_val, b_val)."""
        assert sig_val.rad() == 0 and b_val.rad() == 0
        rtol = arb(2) ** (-rel_tol_bits)
        if sig_val == 0:
            # Fast exact 1D Bessel integral on [0, 1]!
            bc = acb(b_val)
            pa = self.poly_acb

            def _f0(p: acb, an: bool) -> acb:
                acc = acb(0)
                for c in reversed(pa):
                    acc = acc * p + c
                return acc * (bc * p).bessel_j(0)

            def _f1(p: acb, an: bool) -> acb:
                acc = acb(0)
                for c in reversed(pa):
                    acc = acc * p + c
                return -acc * p * (bc * p).bessel_j(1)

            v0 = acb.integral(_f0, 0, 1, rel_tol=rtol).real
            v1 = acb.integral(_f1, 0, 1, rel_tol=rtol).real
            assert v0.is_finite() and v1.is_finite()
            return v0, v1

        sig_c = acb(sig_val)
        ss = sig_c.sqrt()
        b_c = acb(b_val)
        ps_a = self.ps_acb
        pl_a = self.pl_acb
        a0 = a_of_sigma_pt(sig_val)

        def _phi_div_r(r: acb) -> acb:
            sr = ss * r
            if abs(sr) < 1e-4:
                z = sr * sr
                return 1 + z * (acb(1) / 6 + z * (acb(3) / 40 + z * (acb(5) / 112 + z * acb(35) / 1152)))
            return sr.asin() / sr

        def _eval_p(cs: list[acb], z: acb) -> acb:
            acc = acb(0)
            for c in reversed(cs):
                acc = acc * z + c
            return acc

        def _f_smooth(th: acb, an: bool, deriv: bool) -> acb:
            r = th.sin()
            c = th.cos()
            r2 = r * r
            denom = (1 - sig_c * r2).sqrt()
            phi = r * _phi_div_r(r)
            arg = b_c * phi
            base = _eval_p(ps_a, r2) * c * c + _eval_p(pl_a, r2) * (1 + c).log() * c
            if deriv:
                return -base * phi * arg.sin() / denom
            return base * arg.cos() / denom

        def _f_log(u: acb, an: bool, deriv: bool) -> acb:
            r = (-u).exp()
            r2 = r * r
            denom = (1 - sig_c * r2).sqrt()
            phi = r * _phi_div_r(r)
            arg = b_c * phi
            base = u * r * _eval_p(pl_a, r2)
            if deriv:
                return -base * phi * arg.sin() / denom
            return base * arg.cos() / denom

        # Choose tail cutoff U based on whether P_log(0) == 0 (r^3 = e^{-3u} vs r = e^{-u})
        if self.pl0_zero:
            U = 16  # int_16^inf u e^{-3u} du = (49/9) e^{-48} < 8e-21!
            cuts = [(0, 3), (3, U)]
            tail_val = (arb(2) / arb.pi()) * self.pl_l1 / (1 - sig_val).sqrt() * (arb(3 * U + 1) / 9) * (-arb(3 * U)).exp()
            tail_db = (tail_val * a0).upper()
        else:
            U = 36  # int_36^inf u e^{-u} du = 37 e^{-36} < 9e-15!
            cuts = [(0, 3), (3, 12), (12, U)]
            tail_val = (arb(2) / arb.pi()) * self.pl_l1 / (1 - sig_val).sqrt() * arb(U + 1) * (-arb(U)).exp()
            tail_db = (tail_val * a0).upper()

        scale = acb(2) / acb.pi()
        I1_v = acb.integral(lambda th, an: _f_smooth(th, an, False), 0, acb.pi() / 2, rel_tol=rtol)
        I2_v = sum((acb.integral(lambda u, an: _f_log(u, an, False), ua, ub, rel_tol=rtol) for ua, ub in cuts), acb(0))
        val = add_err((scale * (I1_v + I2_v)).real, tail_val)

        I1_d = acb.integral(lambda th, an: _f_smooth(th, an, True), 0, acb.pi() / 2, rel_tol=rtol)
        I2_d = sum((acb.integral(lambda u, an: _f_log(u, an, True), ua, ub, rel_tol=rtol) for ua, ub in cuts), acb(0))
        db = add_err((scale * (I1_d + I2_d)).real, tail_db)
        assert val.is_finite() and db.is_finite()
        return val, db


# ---------------------------------------------------------------------------
# Zone 1: Exact 320-bit Arb polynomials (J <= J_poly on ALL sigma in [0, 1])
#         + analytic all-spin tail (J >= J_hi on sigma in [1/8, 1])
# ---------------------------------------------------------------------------

def _exact_spin_poly_q(fcfg: dict[str, Any], sector: str, J: int) -> list[Q]:
    """Exact rational polynomial coefficients of m^4 F(sigma, J) in powers of sigma."""
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    psi2 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi2_factor_poly"]])
    psi3 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
    c_b4 = Q(fcfg["c_B4_0"])
    c_db4 = Q(fcfg["c_dB4_imp_0"])

    # Precompute exact moments int_0^1 psi(p) p^{2r} dp
    def _moment(poly: list[Q], deg_p: int) -> Q:
        return sum((c / Q(k + deg_p + 1) for k, c in enumerate(poly)), Q(0))

    n_deg = J if sector == "++" else (J - 4)
    out = [Q(0)] * max(n_deg + 2, 4)
    for r in range(n_deg + 1):
        if sector == "++":
            cr = Q((-1) ** r * math.comb(J, r) * math.comb(J + r, r), 1)
            m_2psi2 = 2 * _moment(psi2, 2 * r)
            m_sig = -_moment(psi2, 2 * r + 2) + _moment(psi3, 2 * r)
        else:
            cr = Q((-1) ** r * math.comb(J - 4, r) * math.comb(J + 4 + r, r), 1)
            m_2psi2 = 2 * _moment(psi2, 2 * r)
            m_sig = -_moment(psi2, 2 * r + 2) - _moment(psi3, 2 * r)
        out[r] += cr * m_2psi2
        out[r + 1] += cr * m_sig

    # Forward-limit terms: -2*c_B4*sigma^2 + 2*c_dB4*sigma^3*(J(J+1) [or J(J+1)-21])
    out[2] -= 2 * c_b4
    if sector == "++":
        out[3] += 2 * c_db4 * Q(J * (J + 1), 1)
    else:
        out[3] += 2 * c_db4 * Q(J * (J + 1) - 21, 1)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def certify_zone1(fname: str, fcfg: dict[str, Any], sector: str) -> dict[str, Any]:
    """Certify Zone 1 (sigma in [1/8, 1] for ALL valid J) AND ALL finite J <= J_poly
    across the ENTIRE interval sigma in [0, 1]!"""
    ctx.prec = ARB_PREC
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    psi2 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi2_factor_poly"]])
    psi3 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
    q2 = [Q(c) for c in fcfg["psi2_factor_poly"]]
    q3 = [Q(c) for c in fcfg["psi3_factor_poly"]]
    c_b4 = arb(fcfg["c_B4_0"])
    c_db4 = arb(fcfg["c_dB4_imp_0"])
    d_b2_1e6, k3_1e6 = _compute_ir_1e6_coeffs(fcfg)

    def _l1_weighted(poly_q: list[Q], sig_hi_q: Q | None) -> arb:
        pa = [q2arb(c) for c in poly_q]
        tot = arb(0)
        N = 200
        sh = q2arb(sig_hi_q) if sig_hi_q is not None else arb(0)
        for i in range(N):
            pb = ball_from_ends(arb(i) / N, arb(i + 1) / N)
            val = arb(0)
            for c in reversed(pa):
                val = val * pb + c
            v = abs(val)
            if sig_hi_q is not None:
                v = v / ((arb(1) - sh * pb * pb) ** 4)
            tot += v.upper() / N
        return tot.upper()

    i2_0 = _l1_weighted([Q(2) * c for c in psi2], None)
    i3_0 = _l1_weighted(psi3, None)

    # Compute max |2*q2(p)| + |q3(p)| on [0, 1] for Sonin bound on [1/2, 1]
    q2_a = [q2arb(c) for c in q2]
    q3_a = [q2arb(c) for c in q3]
    M_Q = arb(0)
    for i in range(200):
        pb = ball_from_ends(arb(i) / 200, arb(i + 1) / 200)
        v2 = arb(0)
        for c in reversed(q2_a):
            v2 = v2 * pb + c
        v3 = arb(0)
        for c in reversed(q3_a):
            v3 = v3 * pb + c
        cand = (2 * abs(v2) + abs(v3)).upper()
        if cand > M_Q:
            M_Q = cand

    # Sub-bands [1/8, 1/4], [1/4, 1/2], [1/2, 1]
    subbands = [(Q(1, 8), Q(1, 4)), (Q(1, 4), Q(1, 2)), (Q(1, 2), Q(1, 1))]
    band_reports: list[dict[str, Any]] = []
    min_tail_margin = None
    min_tail_b3 = None
    max_j_hi = 0

    for sa_q, sb_q in subbands:
        sa = q2arb(sa_q)
        sb = q2arb(sb_q)
        if sector == "++":
            I_bnd = (i2_0 + sb * i3_0).upper()
            # Need 2*c_db4*sa^3 * J*(J+1) - 2*c_b4*sb^2 - I_bnd > 0
            J = 2
            while True:
                margin = (2 * c_db4 * (sa ** 3) * (J * (J + 1)) - 2 * c_b4 * (sb ** 2) - I_bnd).lower()
                if margin > arb(1):
                    break
                J += 2
            J_hi = J
        else:
            if sb_q < 1:
                I_bnd = (_l1_weighted([Q(2) * c for c in psi2], sb_q) + sb * _l1_weighted(psi3, sb_q)).upper()
                J = 5
                while True:
                    margin = (
                        2 * c_db4 * (sa ** 3) * (J * (J + 1) - 21)
                        - 2 * c_b4 * (sb ** 2)
                        - I_bnd
                    ).lower()
                    if margin > arb(1):
                        break
                    J += 1
                J_hi = J
            else:
                # Exact Wigner-D + Sonin bound on [1/2, 1]:
                # |I^{(+-)}| <= M_Q * ( (1/8)*log(J) + log(2)/16 + 29/96 + (1 + 4/J)^4 / (4 * 40320) )
                const_part = (arb(2).log() / 16 + arb(29) / 96).upper()
                J = 10
                while True:
                    sonin_rhs = (M_Q * (arb(J).log() / 8 + const_part + ((arb(1) + arb(4) / J) ** 4) / 161280)).upper()
                    margin = (2 * c_db4 * (sa ** 3) * (J * (J + 1) - 21) - 2 * c_b4 * (sb ** 2) - sonin_rhs).lower()
                    # Also verify monotonicity of lhs - rhs for all J' >= J:
                    # d/dJ lhs = 2*c_db4*sa^3*(2J+1) > M_Q / (8*J) = d/dJ rhs
                    deriv_ok = (2 * c_db4 * (sa ** 3) * (2 * J + 1)).lower() > (M_Q / (8 * J)).upper()
                    if margin > arb(1) and deriv_ok:
                        break
                    J += 1
                J_hi = J

        # Minimum (1 + b_tilde^3) * margin for J >= J_hi on [sa, sb]
        b_lo = ((2 * J_hi + 1) * sa.sqrt()).lower()
        b3_val = ((arb(1) + b_lo ** 3) * margin).lower()
        assert margin > 0 and b3_val > 0
        if min_tail_margin is None or margin < min_tail_margin:
            min_tail_margin = margin
        if min_tail_b3 is None or b3_val < min_tail_b3:
            min_tail_b3 = b3_val
        max_j_hi = max(max_j_hi, J_hi)
        band_reports.append({
            "sigma_band": [f"{sa_q.numerator}/{sa_q.denominator}", f"{sb_q.numerator}/{sb_q.denominator}"],
            "J_hi": J_hi,
            "tail_margin_lb": float(margin),
        })

    # Choose J_poly >= max_j_hi (even for ++) and certify EVERY finite valid J <= J_poly on ALL sigma in [0, 1]!
    J_poly = max(max_j_hi, 72 if fname == "F_g3_imp" else 98)
    if sector == "++" and J_poly % 2 == 1:
        J_poly += 1

    valid_Js = list(range(0, J_poly + 1, 2)) if sector == "++" else list(range(4, J_poly + 1))

    # Certify every J in valid_Js on ALL sigma in [0, 1] using 360-bit Taylor-shifted arb_poly bisection!
    ctx.prec = POLY_PREC
    min_poly_val = None
    min_poly_ir_val = None
    min_poly_b3 = None
    min_poly_loc = None
    total_intervals = 0
    d_b2_p = arb(d_b2_1e6.upper())
    k3_p = arb(k3_1e6.upper())

    for J in valid_Js:
        coeffs_q = _exact_spin_poly_q(fcfg, sector, J)
        poly = arb_poly([arb(c.numerator) / arb(c.denominator) for c in coeffs_q])
        # Adaptive bisection on [0, 1] using exact midpoint Taylor shift (eliminates Wilkinson monomial blowup!)
        stack: list[tuple[arb, arb]] = [(arb(0), arb(1))]
        j_min = None
        while stack:
            lo, hi = stack.pop()
            mid = ((lo + hi) / 2).mid()
            h = max((hi - mid).upper(), (mid - lo).upper())
            p_shift = poly(arb_poly([mid, arb(1)]))
            val = p_shift(arb(0, h))
            assert val.is_finite()
            v_lo = val.lower()
            v_ir_lo = (v_lo - d_b2_p - hi * k3_p).lower()
            if v_lo > 0 and v_ir_lo > 0:
                total_intervals += 1
                # Lower bound on (1 + (2J+1)^3 * sigma^{3/2}) * val
                b_lo = (2 * J + 1) * lo.sqrt()
                w_lo = ((arb(1) + b_lo ** 3) * v_lo).lower()
                if j_min is None or v_lo < j_min:
                    j_min = v_lo
                if min_poly_val is None or v_lo < min_poly_val:
                    min_poly_val = v_lo
                    min_poly_loc = {"J": J, "sigma_mid": float(mid)}
                if min_poly_ir_val is None or v_ir_lo < min_poly_ir_val:
                    min_poly_ir_val = v_ir_lo
                if min_poly_b3 is None or w_lo < min_poly_b3:
                    min_poly_b3 = w_lo
            else:
                assert (hi - lo) > arb("1e-20"), f"Zone 1 polynomial non-positive at {fname} {sector} J={J} sig=[{lo},{hi}]: {val}"
                stack.append((mid, hi))
                stack.append((lo, mid))

    ctx.prec = ARB_PREC
    # Convert 360-bit results cleanly downward to 100-bit radius-0 lower bounds
    assert min_poly_val is not None and min_poly_ir_val is not None and min_tail_margin is not None
    assert min_poly_b3 is not None and min_tail_b3 is not None
    z1_min_val = min(min_poly_val.lower(), min_tail_margin.lower())
    z1_min_ir_val = min(min_poly_ir_val.lower(), (min_tail_margin - d_b2_1e6 - k3_1e6).lower())
    z1_min_b3 = min(min_poly_b3.lower(), min_tail_b3.lower())
    assert z1_min_val > 0 and z1_min_ir_val > 0 and z1_min_b3 > 0

    return {
        "certified": True,
        "J_poly": J_poly,
        "finite_spins_certified_on_0_1": len(valid_Js),
        "poly_prec_bits": POLY_PREC,
        "poly_intervals_checked": total_intervals,
        "subbands": band_reports,
        "min_margin_lb": z1_min_val,
        "min_ir_1e6_margin_lb": z1_min_ir_val,
        "min_weighted_b3_lb": z1_min_b3,
        "min_finite_spin_loc": min_poly_loc,
    }


# ---------------------------------------------------------------------------
# Zone 2: Analytic 4-step IBP tail certification (sigma in (0, 1/8], b_tilde >= b_tail)
# ---------------------------------------------------------------------------

def _eval_S0_err_ub(b_lo: arb) -> arb:
    """Upper bound on |E_0(b)| for X = b*a >= b_lo: (2/pi)/b * (54/X^4 + 120/X^5 + 120/X^6)."""
    return ((arb(2) / arb.pi()) / b_lo * (arb(54) / (b_lo ** 4) + arb(120) / (b_lo ** 5) + arb(120) / (b_lo ** 6))).upper()


def _eval_S2_err_ub(b_lo: arb) -> arb:
    """Upper bound on |E_2(b)| for X = b*a >= b_lo: (2/pi)/b^3 * (9/X^2 + 30/X^3 + 30/X^4)."""
    return ((arb(2) / arb.pi()) / (b_lo ** 3) * (arb(9) / (b_lo ** 2) + arb(30) / (b_lo ** 3) + arb(30) / (b_lo ** 4))).upper()


def _eval_S4_err_ub(b_lo: arb) -> arb:
    """Upper bound on |E_4(b)| for X = b*a >= b_lo: (2/pi)/b^5 * (24/X + 216/X^2 + 666/X^3 + 630/X^4)."""
    return ((arb(2) / arb.pi()) / (b_lo ** 5) * (arb(24) / b_lo + arb(216) / (b_lo ** 2) + arb(666) / (b_lo ** 3) + arb(630) / (b_lo ** 4))).upper()


def _compute_pm_sigma2_rem_L1(fcfg: dict[str, Any], sig0_q: Q = SIGMA_0_Q) -> arb:
    """Rigorous upper bound K_rem2 on int_0^1 |R_2^{(+-)}(p; sig)| dp for sig in [0, sig0],
    where W^{(+-)}/(1-sig*p^2)^8 = 2*psi2 + sig*(15*p^2*psi2 - psi3) + sig^2 * R_2^{(+-)}."""
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    psi2 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi2_factor_poly"]])
    psi3 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
    p2_a = [q2arb(c) for c in psi2]
    p3_a = [q2arb(c) for c in psi3]
    sig0 = q2arb(sig0_q)
    H2_max = (((arb(1) - sig0) ** (-8) - 1 - 8 * sig0) / (sig0 * sig0)).upper()
    tot = arb(0)
    N = 200
    for i in range(N):
        pb = ball_from_ends(arb(i) / N, arb(i + 1) / N)
        v2 = arb(0)
        for c in reversed(p2_a):
            v2 = v2 * pb + c
        v3 = arb(0)
        for c in reversed(p3_a):
            v3 = v3 * pb + c
        p2 = pb * pb
        p4 = p2 * p2
        t1 = abs(-8 * p4 * v2 - 8 * p2 * v3)
        t2 = p4 * H2_max * (2 * abs(v2) + sig0 * abs(v3))
        tot += (t1 + t2).upper() / N
    return tot.upper()


def _compute_pm_sigma3_rem_L1(fcfg: dict[str, Any], sig0_q: Q = SIGMA_0_Q) -> arb:
    """Rigorous upper bound K_rem3 on int_0^1 |R_3^{(+-)}(p; sig)| dp for sig in [0, sig0],
    where W^{(+-)}/(1-sig*p^2)^8 = 2*psi2 + sig*(15*p^2*psi2 - psi3)
                                 + sig^2*(64*p^4*psi2 - 8*p^2*psi3) + sig^3 * R_3^{(+-)}."""
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    psi2 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi2_factor_poly"]])
    psi3 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
    p2_a = [q2arb(c) for c in psi2]
    p3_a = [q2arb(c) for c in psi3]
    sig0 = q2arb(sig0_q)
    H3_max = (((arb(1) - sig0) ** (-8) - 1 - 8 * sig0 - 36 * sig0 * sig0) / (sig0 ** 3)).upper()
    tot = arb(0)
    N = 200
    for i in range(N):
        pb = ball_from_ends(arb(i) / N, arb(i + 1) / N)
        v2 = arb(0)
        for c in reversed(p2_a):
            v2 = v2 * pb + c
        v3 = arb(0)
        for c in reversed(p3_a):
            v3 = v3 * pb + c
        p4 = pb ** 4
        p6 = p4 * pb * pb
        t1 = abs(-36 * p6 * v2 - 36 * p4 * v3)
        t2 = p6 * H3_max * (2 * abs(v2) + sig0 * abs(v3))
        tot += (t1 + t2).upper() / N
    return tot.upper()


def _zone2_A_lb_at_B(
    B: arb,
    sector: str,
    fcfg: dict[str, Any],
    c4_0: arb,
    c4_1: arb,
    w2_0: arb,
    w4_0: arb,
    w0_1: arb,
    w2_1: arb,
    w4_1: arb,
    k_rem2: arb,
    sig0: arb,
    kappa: arb,
) -> tuple[arb, arb]:
    """Compute a rigorous lower bound A_lb on b_tilde^3 * m^4 F(sigma, J) for ALL
    sigma in (0, sig0] and ALL b_tilde >= B, together with the remaining sigma^2 coeff Q2_rem_lb > 0."""
    c_b4 = arb(fcfg["c_B4_0"])
    c_db4 = arb(fcfg["c_dB4_imp_0"])
    d_b2_1e6, k3_1e6 = _compute_ir_1e6_coeffs(fcfg)
    A2 = -w2_0  # +80 for F_g3, +30 for F_g4

    if sector == "++":
        rho_m = arb(1)
        rho_p = arb(1)
        b_min = B
        # sigma^2 coefficient left after reserving kappa for completing the square:
        # (1 - kappa)*(c_db4/2)*B^2 - 2*c_b4 - (c_db4/2)*sig0
        q2_rem = ((1 - kappa) * (c_db4 / 2) * B * B - 2 * c_b4 - (c_db4 / 2) * sig0).lower()
    else:
        shift = (arb(8) * sig0.sqrt()).upper()
        rho_m = (arb(1) - shift / B).lower()
        rho_p = (arb(1) + shift / B).upper()
        assert rho_m > arb(1) / 2
        b_min = (rho_m * B).lower()
        # sigma^2 coefficient left after reserving kappa:
        # (1 - kappa)*(c_db4/2)*B^2 - 2*c_b4 - (85/2)*c_db4*sig0 - k_rem2
        q2_rem = ((1 - kappa) * (c_db4 / 2) * B * B - 2 * c_b4 - (arb(85) / 2) * c_db4 * sig0 - k_rem2).lower()

    if q2_rem <= 0:
        return arb(-1), q2_rem

    # Leading 2*psi2 lower bound:
    # A2 / (rho_p^3 * b^3) - (|w2_0|*E2(b_min) + c4_0/b_min^4 + |w4_0_hi|*E4(b_min))
    # Note w4_eff = w4_0 - (4/9)*sig*w2_0 >= w4_0 > 0, so +(9*w4_eff)/b_r^5 >= 0, minus |w4_eff_hi|*|E4(b_min)|!
    w4_0_hi = (w4_0 + arb(4) / 9 * sig0 * abs(w2_0)).upper()
    # Keep positive 9*w4_0/(rho_p^5 * b^5) minus |w4_0_hi|*|E4(b_min)| -> check >= 0, else include negative
    s4_net = (arb(9) * w4_0 / (rho_p ** 5 * (B ** 5)) - w4_0_hi * _eval_S4_err_ub(b_min)).lower()
    s4_b3_contrib = (s4_net * (B ** 3)).lower() if s4_net < 0 else arb(0)

    # b^3 * (error from 2*psi2):
    err0_b3 = (
        abs(w2_0) * _eval_S2_err_ub(b_min) * (B ** 3)
        + c4_0 / ((rho_m ** 4) * B)
    ).upper()

    # Now bound sigma * I[W_1] from below:
    # I[W_1](sig, b_r) >= w0_1/b_r - w2_1/b_r^3 + 9*w4_1_eff/b_r^5 - |w0_1|*E0 - |w2_1|*E2 - |w4_1_eff|*E4 - c4_1/b_r^4
    # So negative part D1(b) = max(0, -I[W_1]) satisfies b * D1(b) <= D1_scaled(B)!
    w4_1_hi = (abs(w4_1) + arb(4) / 9 * sig0 * abs(w2_1)).upper()
    d1_lead = (abs(w0_1) / rho_m) if w0_1 < 0 else arb(0)
    d1_b3 = (w2_1 / (rho_m ** 3 * (B ** 2))) if w2_1 > 0 else arb(0)
    d1_b5 = (arb(9) * abs(w4_1_hi) / (rho_m ** 5 * (B ** 4)))
    d1_errs = (
        abs(w0_1) * _eval_S0_err_ub(b_min) * B
        + abs(w2_1) * _eval_S2_err_ub(b_min) * B
        + w4_1_hi * _eval_S4_err_ub(b_min) * B
        + c4_1 / ((rho_m ** 4) * (B ** 3))
    )
    D1_scaled = (d1_lead + d1_b3 + d1_b5 + d1_errs).upper()

    # Completing the square:
    # kappa*(c_db4/2)*sig^2*b^2 - sig*(D1_scaled/b) >= - D1_scaled^2 / (2*kappa*c_db4*b^4)
    # Multiply by b^3 => - D1_scaled^2 / (2*kappa*c_db4*B)
    sq_loss_b3 = (D1_scaled * D1_scaled / (2 * kappa * c_db4 * B)).upper()

    A_lb = (A2 / (rho_p ** 3) + s4_b3_contrib - err0_b3 - sq_loss_b3).lower()
    return A_lb, q2_rem


def _w1_analytic_lb_at_b(
    b_lo: arb,
    sector: str,
    c4_1: arb,
    w0_1: arb,
    w2_1: arb,
    w4_1: arb,
    sig_hi: arb,
) -> arb:
    """Rigorous lower bound on I[W_1](sigma, b_r) for all sigma in [0, sig_hi] and b >= b_lo."""
    if sector == "++":
        b_min = b_lo
    else:
        shift = (arb(8) * sig_hi.sqrt()).upper()
        b_min = (b_lo - shift).lower()
        assert b_min > arb(5), f"b_min too small: {b_min}"
    w4_1_hi = (abs(w4_1) + arb(4) / 9 * sig_hi * abs(w2_1)).upper()
    t0 = (w0_1 / b_min).lower() if w0_1 < 0 else arb(0)
    t2 = (-w2_1 / (b_min ** 3)).lower() if w2_1 > 0 else arb(0)
    t4 = (-arb(9) * w4_1_hi / (b_min ** 5)).lower()
    errs = (
        abs(w0_1) * _eval_S0_err_ub(b_min)
        + abs(w2_1) * _eval_S2_err_ub(b_min)
        + w4_1_hi * _eval_S4_err_ub(b_min)
        + c4_1 / (b_min ** 4)
    ).upper()
    return (t0 + t2 + t4 - errs).lower()


# ---------------------------------------------------------------------------
# Zone 3: Compact Core Certification (Sub-zone 3b + Sub-zone 3a)
# ---------------------------------------------------------------------------

def _parabola_min_lb(L0: arb, L1: arb, L2: arb, sig_a: arb, sig_b: arb) -> arb:
    """Exact rigorous lower bound on min_{sig in [sig_a, sig_b]} (L0 + L1*sig + L2*sig^2)
    given L2 > 0 (or handles L2 <= 0 by endpoint evaluation)."""
    va = (L0 + L1 * sig_a + L2 * sig_a * sig_a).lower()
    vb = (L0 + L1 * sig_b + L2 * sig_b * sig_b).lower()
    m = min(va, vb)
    if L2 > 0:
        # Check if vertex s* = -L1 / (2*L2) can lie inside [sig_a, sig_b]
        s_star = -L1 / (2 * L2)
        if s_star.upper() >= sig_a and s_star.lower() <= sig_b:
            vv = (L0 - (L1 * L1) / (4 * L2)).lower()
            if vv < m:
                m = vv
    return m


def _compute_ir_1e6_coeffs(fcfg: dict[str, Any]) -> tuple[arb, arb]:
    """Exact upper bounds (delta_b2_1e6, k3_1e6) for m_IR/M = 1e-6 so every box in Zone 3
    certifies m^4 F(sigma, J) > delta_b2_1e6 + sigma * k3_1e6 (strictly implying IR positivity
    across ALL three A5 C3 schemes: 1e-6, 1e-10, and H0/m_e!)."""
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    psi3 = poly_mul_q(p1m3, [Q(c) for c in fcfg["psi3_factor_poly"]])
    c1 = Q(fcfg["expected_psi2_prime_0"])
    mir = Q(1, 10 ** 6)
    lam = Q(1, 1) / ((Q(1, 1) - mir * mir) ** 4)
    d_b2 = lam * c1 * mir * mir
    k3 = lam * sum((abs(psi3[k]) * (mir ** (k + 1)) / Q(k + 1) for k in range(len(psi3))), Q(0))
    return q2arb(d_b2).upper(), q2arb(k3).upper()


def _precompute_zone3b_i0_table(
    ev0: AbelEvaluator,
    b_lo_int: int,
    b_hi_int: int,
    sc: arb,
    h_sig: arb,
    k_sig3: arb,
    c4_bb: arb,
    w2_0: arb,
) -> list[tuple[arb, arb, arb]]:
    """Precompute rigorous graded 1D lower-bound cells (ba, bb, lb) on I[2*psi2](sig, b)
    covering [b_lo_int, b_hi_int] for all sig in [sc - h_sig, sc + h_sig]:
      - [b_lo_int, min(90, b_hi_int)] at width 0.25 (hb = 0.125)
      - [90, b_hi_int] at width 1.0 (hb = 0.5)."""
    cells: list[tuple[arb, arb, arb]] = []
    # Build (ba, bb) edges
    edges: list[tuple[arb, arb]] = []
    fine_end = min(90, b_hi_int)
    if b_lo_int < fine_end:
        n_fine = (fine_end - b_lo_int) * 4
        for k in range(n_fine):
            edges.append((arb(b_lo_int) + arb(k) / 4, arb(b_lo_int) + arb(k + 1) / 4))
    coarse_start = max(b_lo_int, fine_end)
    for bi in range(coarse_start, b_hi_int):
        edges.append((arb(bi), arb(bi + 1)))

    for ba, bb in edges:
        bc = ((ba + bb) / 2).mid()
        hb = max((bb - bc).upper(), (bc - ba).upper())
        v0, db0 = ev0.eval_val_and_db(sc, bc, rel_tol_bits=26)
        m_bb = min(
            ev0.M_bb,
            (arb(12) * abs(w2_0) / (ba ** 5) + arb(4) / 3 * abs(w2_0) * _eval_S4_err_ub(ba) + c4_bb / (ba ** 4)).upper(),
        )
        lb = (v0 - abs(db0) * hb - arb(1) / 2 * m_bb * hb * hb - k_sig3 * h_sig / (ba ** 3)).lower()
        cells.append((ba, bb, lb))
    return cells


def _lookup_graded_min(cells: list[tuple[arb, arb, arb]], qa: arb, qb: arb) -> arb:
    """Rigorous minimum over all graded cells overlapping [qa, qb]."""
    lo = qa.lower()
    hi = qb.upper()
    assert cells[0][0] <= lo and cells[-1][1] >= hi, f"Graded table out of range: [{float(lo)}, {float(hi)}]"
    # Binary search first cell with bb > lo
    left, right = 0, len(cells) - 1
    while left < right:
        mid = (left + right) // 2
        if cells[mid][1] <= lo:
            left = mid + 1
        else:
            right = mid
    idx = max(0, left - 1)
    best: arb | None = None
    while idx < len(cells) and cells[idx][0] <= hi:
        ba, bb, lb = cells[idx]
        if bb >= lo and ba <= hi:
            if best is None or lb < best:
                best = lb
        idx += 1
    assert best is not None
    return best


def certify_zone3b_both_sectors(
    fname: str,
    fcfg: dict[str, Any],
    ev0: AbelEvaluator,
    b_split_int: int,
    b_tail_int: int,
    j_poly_by_sec: dict[str, int],
    k_sig3: arb,
    c4_bb: arb,
    z2_by_sec: dict[str, dict[str, Any]],
    w2_0: arb,
    k_rem2: arb,
) -> dict[str, dict[str, Any]]:
    """Certify Zone 3b ([b_split, b_tail]) for BOTH ++ and +- using a shared graded
    1D certified table of I[2*psi2] per sigma slice + per-cell m_IR=1e-6 IR margin check."""
    c_b4 = arb(fcfg["c_B4_0"])
    c_db4 = arb(fcfg["c_dB4_imp_0"])
    d_b2_1e6, k3_1e6 = _compute_ir_1e6_coeffs(fcfg)
    d_b2_1e6, k3_1e6 = _compute_ir_1e6_coeffs(fcfg)
    A2_f = float(-w2_0)
    # Pick sigma slices so k_sig3 * h_sig <= A2 / 5 (F_g3) or A2 / 4.5 (F_g4)
    div_f = 6.0 if fname == "F_g3_imp" else 4.2
    h_sig_target = (A2_f / div_f) / max(float(k_sig3), 1.0)
    n_slices = max(6, int(math.ceil(0.125 / (2.0 * h_sig_target))))
    dsig_q = SIGMA_0_Q / n_slices
    b_tbl_lo = b_split_int - 4
    b_tbl_hi = b_tail_int + 4

    out_min_val: dict[str, arb | None] = {"++": None, "+-": None}
    out_min_ir_val: dict[str, arb | None] = {"++": None, "+-": None}
    out_min_b3: dict[str, arb | None] = {"++": None, "+-": None}
    out_boxes: dict[str, int] = {"++": 0, "+-": 0}

    # Build check cells on [b_split, b_tail] (0.5 width on [b_split, 90], 1.0 width on [90, b_tail])
    check_edges: list[tuple[arb, arb]] = []
    fe = min(90, b_tail_int)
    if b_split_int < fe:
        for k in range((fe - b_split_int) * 2):
            check_edges.append((arb(b_split_int) + arb(k) / 2, arb(b_split_int) + arb(k + 1) / 2))
    for bi in range(max(b_split_int, fe), b_tail_int):
        check_edges.append((arb(bi), arb(bi + 1)))

    for isig in range(n_slices):
        sa_q = isig * dsig_q
        sb_q = (isig + 1) * dsig_q
        sa = q2arb(sa_q)
        sb = q2arb(sb_q)
        if isig == 0 and float(k_sig3 * sb) <= A2_f * 0.20:
            sc = arb(0)
            h_sig = sb.upper()
        else:
            sc = ((sa + sb) / 2).mid()
            h_sig = max((sb - sc).upper(), (sc - sa).upper())

        cells = _precompute_zone3b_i0_table(ev0, b_tbl_lo, b_tbl_hi, sc, h_sig, k_sig3, c4_bb, w2_0)

        for sec in ("++", "+-"):
            J_poly = j_poly_by_sec[sec]
            z2 = z2_by_sec[sec]
            b_tri_lo = ((2 * J_poly + 1) * sa.sqrt()).lower()
            sr_lo = sa.sqrt().lower()
            sr_hi = sb.sqrt().upper()

            for ba, bb in check_edges:
                if bb < b_tri_lo:
                    continue
                if sec == "++":
                    L2 = ((c_db4 / 2) * ba * ba - 2 * c_b4 - (c_db4 / 2) * sb).lower()
                    L0 = _lookup_graded_min(cells, ba, bb)
                else:
                    L2 = ((c_db4 / 2) * ba * ba - 2 * c_b4 - (arb(85) / 2) * c_db4 * sb - k_rem2).lower()
                    nu_lo = max(arb(J_poly), (ba / (2 * sb.sqrt()) - arb(1) / 2).lower())
                    nu_hi = None if sa == 0 else (bb / (2 * sa.sqrt()) - arb(1) / 2).upper()
                    g_lo, _ = jacobi_9term_weights_bounds(nu_lo, nu_hi)
                    v_r_lbs: list[arb] = []
                    for r in range(-4, 5):
                        ra = (ba + 2 * r * sr_lo).lower() if r >= 0 else (ba + 2 * r * sr_hi).lower()
                        rb = (bb + 2 * r * sr_hi).upper() if r >= 0 else (bb + 2 * r * sr_lo).upper()
                        v_r_lbs.append(_lookup_graded_min(cells, ra, rb))
                    L_min_r = min(v_r_lbs)
                    L0 = (L_min_r + sum((g_lo[idx] * (v_r_lbs[idx] - L_min_r) for idx in range(9)), arb(0))).lower()

                L1 = _w1_analytic_lb_at_b(ba, sec, z2["c4_1"], z2["w0_1"], z2["w2_1"], z2["w4_1"], sb)
                val_lb = _parabola_min_lb(L0, L1, L2, sa, sb)
                # ALSO certify exact m_IR = 1e-6 IR-subtracted parabola: L0 - d_b2 + (L1 - k3_1e6)*sig + L2*sig^2 > 0!
                val_ir_lb = _parabola_min_lb((L0 - d_b2_1e6).lower(), (L1 - k3_1e6).lower(), L2, sa, sb)
                assert val_lb > 0 and val_ir_lb > 0, (
                    f"Zone 3b cell failed at {fname} {sec} isig={isig}/{n_slices} b=[{float(ba):.2f},{float(bb):.2f}]: "
                    f"L0={float(L0):.3e}, L1={float(L1):.3e}, L2={float(L2):.1f}, lb={float(val_lb):.3e}, ir_lb={float(val_ir_lb):.3e}"
                )
                out_boxes[sec] += 1
                b3_lb = ((arb(1) + ba ** 3) * val_lb).lower()
                if out_min_val[sec] is None or val_lb < out_min_val[sec]:
                    out_min_val[sec] = val_lb
                if out_min_ir_val[sec] is None or val_ir_lb < out_min_ir_val[sec]:
                    out_min_ir_val[sec] = val_ir_lb
                if out_min_b3[sec] is None or b3_lb < out_min_b3[sec]:
                    out_min_b3[sec] = b3_lb

    res: dict[str, dict[str, Any]] = {}
    for sec in ("++", "+-"):
        mv = out_min_val[sec]
        mir_v = out_min_ir_val[sec]
        mb = out_min_b3[sec]
        assert mv is not None and mir_v is not None and mb is not None and mv > 0 and mir_v > 0 and mb > 0
        res[sec] = {
            "certified": True,
            "sigma_slices": n_slices,
            "boxes_checked": out_boxes[sec],
            "min_margin_lb": mv,
            "min_ir_1e6_margin_lb": mir_v,
            "min_weighted_b3_lb": mb,
        }
    return res


def _build_bessel0_table(
    ev: AbelEvaluator,
    b_hi_int: int,
    step_inv: int,
    mbb_fn,
) -> tuple[int, int, list[arb]]:
    """Precompute rigorous 1D lower-bound table of I[W](0, b) for b in [0, b_hi_int]
    at cell width 1/step_inv using fast 1D Bessel evaluation (1.5 ms/cell)."""
    n_cells = b_hi_int * step_inv
    hb = (arb(1) / (2 * step_inv)).upper()
    lbs: list[arb] = []
    for k in range(n_cells):
        ba = arb(k) / step_inv
        bc = (ba + arb(1) / (2 * step_inv)).mid()
        v0, db0 = ev.eval_val_and_db(arb(0), bc, rel_tol_bits=28)
        m_bb = mbb_fn(ba)
        lb = (v0 - abs(db0) * hb - arb(1) / 2 * m_bb * hb * hb).lower()
        lbs.append(lb)
    return b_hi_int, step_inv, lbs


def _lookup_bessel0_min(tbl: tuple[int, int, list[arb]], qa: arb, qb: arb) -> arb:
    """Rigorous minimum of precomputed sigma=0 table covering [max(0, qa), max(0, qb)]
    (using evenness I(0, -b) = I(0, b) if qa < 0)."""
    b_hi_int, step_inv, lbs = tbl
    lo_f = float(qa.lower())
    hi_f = float(qb.upper())
    if lo_f < 0:
        # Even function: cover [0, max(-lo_f, hi_f)]
        hi_f = max(-lo_f, hi_f)
        lo_f = 0.0
    ia = max(0, int(math.floor(lo_f * step_inv)))
    ib = min(len(lbs) - 1, int(math.floor(hi_f * step_inv)))
    assert hi_f <= b_hi_int
    while ia > 0 and (arb(ia) / step_inv) > arb(lo_f):
        ia -= 1
    while ib + 1 < len(lbs) and (arb(ib + 1) / step_inv) < arb(hi_f):
        ib += 1
    return min(lbs[ia : ib + 1])


def certify_zone3a(
    fname: str,
    fcfg: dict[str, Any],
    sector: str,
    ev0: AbelEvaluator,
    ev1: AbelEvaluator,
    ev2_pm: AbelEvaluator | None,
    b_split: arb,
    J_poly: int,
    k_sig3_0: arb,
    k_sig3_1: arb,
    c4_bb: arb,
    w2_0: arb,
    k_rem2: arb,
    k_rem3: arb,
) -> dict[str, Any]:
    """Certify Zone 3a: b_tilde in (0, b_split], sigma in (0, min(1/8, b_tilde^2/(2*J_poly+1)^2)]
    via fast sigma=0 certified Bessel tables (with rigorous K_{sig,3}/b^3 transfer) +
    exact sc > 0 fallback ONLY on the tiny subset of boxes near deep finite-sigma saddles!"""
    c_b4 = arb(fcfg["c_B4_0"])
    c_db4 = arb(fcfg["c_dB4_imp_0"])
    d_b2_1e6, k3_1e6 = _compute_ir_1e6_coeffs(fcfg)
    d_b2_1e6, k3_1e6 = _compute_ir_1e6_coeffs(fcfg)
    sig0 = q2arb(SIGMA_0_Q)
    denom_tri = arb((2 * J_poly + 1) ** 2)
    b_sp_i = int(round(float(b_split)))

    def _ls0_tight(b_lo: arb, b_hi: arb) -> arb:
        raw = (ev0.L_s0 + ev0.L_s1 * b_hi).upper()
        if b_lo >= arb(5):
            return min(raw, (k_sig3_0 / (b_lo ** 3)).upper())
        return raw

    def _ls1_tight(b_lo: arb, b_hi: arb) -> arb:
        raw = (ev1.L_s0 + ev1.L_s1 * b_hi).upper()
        if b_lo >= arb(5):
            return min(raw, (k_sig3_1 / (b_lo ** 3)).upper())
        return raw

    def _mbb0_tight(b_lo: arb) -> arb:
        if b_lo >= arb(10):
            ibp = (arb(12) * abs(w2_0) / (b_lo ** 5) + arb(4) / 3 * abs(w2_0) * _eval_S4_err_ub(b_lo) + c4_bb / (b_lo ** 4)).upper()
            return min(ev0.M_bb, ibp)
        return ev0.M_bb

    # Build fast sigma=0 certified 1D Bessel tables (takes ~2s total, reused across ALL boxes & all 9 +- shifts!)
    b_tbl_max = b_sp_i + 4
    tbl0 = _build_bessel0_table(ev0, b_tbl_max, 12, _mbb0_tight)
    tbl1 = _build_bessel0_table(ev1, b_tbl_max, 12, lambda _: ev1.M_bb)
    tbl2 = _build_bessel0_table(ev2_pm, b_tbl_max, 4, lambda _: ev2_pm.M_bb) if (sector == "+-" and ev2_pm is not None) else None

    init_edges = [arb(x) for x in range(0, b_sp_i, 2)] + [b_split]
    stack: list[tuple[arb, arb, arb, arb]] = []
    for k in range(len(init_edges) - 2, -1, -1):
        ba, bb = init_edges[k], init_edges[k + 1]
        if ba >= b_split:
            continue
        bb = min(bb, b_split)
        sig_top = min(sig0, (bb * bb / denom_tri).upper())
        stack.append((arb(0), sig_top, ba, bb))

    min_val = None
    min_ir_val = None
    min_b3 = None
    min_loc = None
    total_boxes = 0
    fast_table_hits = 0
    exact_sc_fallbacks = 0

    while stack:
        sa, sb, ba, bb = stack.pop()
        if sa > (bb * bb / denom_tri).upper():
            continue
        sb_eff = min(sb, (bb * bb / denom_tri).upper())
        if sb_eff <= sa:
            continue

        sc = ((sa + sb_eff) / 2).mid()
        bc = ((ba + bb) / 2).mid()
        hs = max((sb_eff - sc).upper(), (sc - sa).upper())
        hb = max((bb - bc).upper(), (bc - ba).upper())
        sr_lo = sa.sqrt().lower()
        sr_hi = sb_eff.sqrt().upper()

        # --- TIER 1: 0.005ms zero-integral sigma=0 Bessel-table lookup + K_{sig,3}/b^3 transfer! ---
        if sector == "++":
            L2 = ((c_db4 / 2) * ba * ba - 2 * c_b4 - (c_db4 / 2) * sb_eff).lower()
            L0_t = (_lookup_bessel0_min(tbl0, ba, bb) - _ls0_tight(ba, bb) * sb_eff).lower()
            L1_t = (_lookup_bessel0_min(tbl1, ba, bb) - _ls1_tight(ba, bb) * sb_eff).lower()
        else:
            assert tbl2 is not None and ev2_pm is not None
            nu_lo = max(arb(J_poly), (ba / (2 * sb_eff.sqrt()) - arb(1) / 2).lower())
            nu_hi = None if sa == 0 else (bb / (2 * sa.sqrt()) - arb(1) / 2).upper()
            g_lo, _ = jacobi_9term_weights_bounds(nu_lo, nu_hi)
            # Tight sigma^2 bound from tbl2
            w2_ra = (ba - 8 * sr_hi).lower()
            w2_rb = (bb + 8 * sr_hi).upper()
            w2_lb_t = max(
                -ev2_pm.L_0,
                (_lookup_bessel0_min(tbl2, w2_ra, w2_rb) - (ev2_pm.L_s0 + ev2_pm.L_s1 * w2_rb) * sb_eff).lower(),
            )
            L2 = max(
                ((c_db4 / 2) * ba * ba - 2 * c_b4 - (arb(85) / 2) * c_db4 * sb_eff - k_rem2).lower(),
                ((c_db4 / 2) * ba * ba - 2 * c_b4 - (arb(85) / 2) * c_db4 * sb_eff + w2_lb_t - k_rem3 * sb_eff).lower(),
            )
            v0_ts: list[arb] = []
            v1_ts: list[arb] = []
            for r in range(-4, 5):
                ra = (ba + 2 * r * sr_lo).lower() if r >= 0 else (ba + 2 * r * sr_hi).lower()
                rb = (bb + 2 * r * sr_hi).upper() if r >= 0 else (bb + 2 * r * sr_lo).upper()
                ra_pos = max(arb(0), ra)
                rb_pos = max(rb, -ra)
                v0_ts.append((_lookup_bessel0_min(tbl0, ra, rb) - _ls0_tight(ra_pos, rb_pos) * sb_eff).lower())
                v1_ts.append((_lookup_bessel0_min(tbl1, ra, rb) - _ls1_tight(ra_pos, rb_pos) * sb_eff).lower())
            m0 = min(v0_ts)
            L0_t = (m0 + sum((g_lo[idx] * (v0_ts[idx] - m0) for idx in range(9)), arb(0))).lower()
            m1 = min(v1_ts)
            L1_t = (m1 + sum((g_lo[idx] * (v1_ts[idx] - m1) for idx in range(9)), arb(0))).lower()

        val_lb = _parabola_min_lb(L0_t, L1_t, L2, sa, sb_eff)
        val_ir_lb = _parabola_min_lb((L0_t - d_b2_1e6).lower(), (L1_t - k3_1e6).lower(), L2, sa, sb_eff)
        if val_lb > 0 and val_ir_lb > 0:
            total_boxes += 1
            fast_table_hits += 1
            b3_lb = ((arb(1) + ba ** 3) * val_lb).lower()
            if min_val is None or val_lb < min_val:
                min_val = val_lb
                min_loc = {"sigma_mid": float(sc), "b_mid": float(bc), "margin_lb": float(val_lb)}
            if min_ir_val is None or val_ir_lb < min_ir_val:
                min_ir_val = val_ir_lb
            if min_b3 is None or b3_lb < min_b3:
                min_b3 = b3_lb
            continue

        # --- TIER 2: Only when box is already narrow (hb <= 0.04 and hs <= 0.0005), run exact midpoint sc > 0! ---
        if hb <= arb("0.04") and hs <= arb("0.0005"):
            exact_sc_fallbacks += 1
            if sector == "++":
                v0, db0 = ev0.eval_val_and_db(sc, bc, rel_tol_bits=24)
                L0 = (v0 - abs(db0) * hb - arb(1) / 2 * _mbb0_tight(ba) * hb * hb - _ls0_tight(ba, bb) * hs).lower()
                v1, db1 = ev1.eval_val_and_db(sc, bc, rel_tol_bits=24)
                L1 = (v1 - abs(db1) * hb - arb(1) / 2 * ev1.M_bb * hb * hb - _ls1_tight(ba, bb) * hs).lower()
            else:
                assert ev2_pm is not None
                sr_c = sc.sqrt().mid()
                d_sr = max((sr_hi - sr_c).upper(), (sr_c - sr_lo).upper())
                hb_w2 = (hb + 8 * sr_hi).upper()
                if hb_w2 <= arb(2):
                    v2_c, db2_c = ev2_pm.eval_val_and_db(sc, bc, rel_tol_bits=22)
                    Ls2 = (ev2_pm.L_s0 + ev2_pm.L_s1 * (bc + hb_w2)).upper()
                    w2_lb = max(-ev2_pm.L_0, (v2_c - abs(db2_c) * hb_w2 - arb(1) / 2 * ev2_pm.M_bb * hb_w2 * hb_w2 - Ls2 * hs).lower())
                    L2 = max(L2, ((c_db4 / 2) * ba * ba - 2 * c_b4 - (arb(85) / 2) * c_db4 * sb_eff + w2_lb - k_rem3 * sb_eff).lower())
                v0_rs: list[arb] = []
                v1_rs: list[arb] = []
                for r in range(-4, 5):
                    bc_r = abs(bc + 2 * r * sr_c).mid()
                    hb_r = (hb + 2 * abs(r) * d_sr).upper()
                    ba_r = max(arb(0), (bc_r - hb_r).lower())
                    bb_r = (bc_r + hb_r).upper()
                    vr0, dbr0 = ev0.eval_val_and_db(sc, bc_r, rel_tol_bits=24)
                    v0_rs.append((vr0 - abs(dbr0) * hb_r - arb(1) / 2 * _mbb0_tight(ba_r) * hb_r * hb_r - _ls0_tight(ba_r, bb_r) * hs).lower())
                    vr1, dbr1 = ev1.eval_val_and_db(sc, bc_r, rel_tol_bits=24)
                    v1_rs.append((vr1 - abs(dbr1) * hb_r - arb(1) / 2 * ev1.M_bb * hb_r * hb_r - _ls1_tight(ba_r, bb_r) * hs).lower())
                m0 = min(v0_rs)
                L0 = (m0 + sum((g_lo[idx] * (v0_rs[idx] - m0) for idx in range(9)), arb(0))).lower()
                m1 = min(v1_rs)
                L1 = (m1 + sum((g_lo[idx] * (v1_rs[idx] - m1) for idx in range(9)), arb(0))).lower()

            val_lb2 = _parabola_min_lb(L0, L1, L2, sa, sb_eff)
            val_ir_lb2 = _parabola_min_lb((L0 - d_b2_1e6).lower(), (L1 - k3_1e6).lower(), L2, sa, sb_eff)
            if val_lb2 > 0 and val_ir_lb2 > 0:
                total_boxes += 1
                b3_lb = ((arb(1) + ba ** 3) * val_lb2).lower()
                if min_val is None or val_lb2 < min_val:
                    min_val = val_lb2
                    min_loc = {"sigma_mid": float(sc), "b_mid": float(bc), "margin_lb": float(val_lb2)}
                if min_ir_val is None or val_ir_lb2 < min_ir_val:
                    min_ir_val = val_ir_lb2
                if min_b3 is None or b3_lb < min_b3:
                    min_b3 = b3_lb
                continue
            val_lb = val_lb2

        # Subdivide whichever axis shrinks error faster
        assert max(hb, hs) > arb("1e-7"), (
            f"Zone 3a stuck at {fname} {sector} sig=[{float(sa):.5g},{float(sb_eff):.5g}] "
            f"b=[{float(ba):.4f},{float(bb):.4f}]: L0_t={float(L0_t):.4e}, L1_t={float(L1_t):.4e}, L2={float(L2):.2f}, lb={float(val_lb):.4e}"
        )
        # Split sigma if sqrt-shift or sigma-transfer dominates, else split b
        if (sr_hi - sr_lo) > hb / 2 and (sb_eff - sa) > arb("1e-6"):
            smid = ((sa + sb_eff) / 2).mid()
            stack.append((smid, sb_eff, ba, bb))
            stack.append((sa, smid, ba, bb))
        elif hb > arb("0.02"):
            stack.append((sa, sb_eff, bc, bb))
            stack.append((sa, sb_eff, ba, bc))
        elif hs > arb("5e-5"):
            smid = ((sa + sb_eff) / 2).mid()
            stack.append((smid, sb_eff, ba, bb))
            stack.append((sa, smid, ba, bb))
        else:
            stack.append((sa, sb_eff, bc, bb))
            stack.append((sa, sb_eff, ba, bc))

    assert min_val is not None and min_ir_val is not None and min_b3 is not None and min_val > 0 and min_ir_val > 0 and min_b3 > 0
    return {
        "certified": True,
        "boxes_checked": total_boxes,
        "fast_bessel_table_hits": fast_table_hits,
        "exact_sc_fallbacks": exact_sc_fallbacks,
        "min_margin_lb": min_val,
        "min_ir_1e6_margin_lb": min_ir_val,
        "min_weighted_b3_lb": min_b3,
        "min_loc": min_loc,
    }


# ---------------------------------------------------------------------------
# Over-threshold negative witnesses (100-bit Arb, outward-upward < 0)
# ---------------------------------------------------------------------------

def certify_negative_witnesses(
    gate: dict[str, Any],
    c4_by_fn: dict[str, arb],
) -> list[dict[str, Any]]:
    ctx.prec = ARB_PREC
    witnesses: list[dict[str, Any]] = []

    # Witness 1: Literal un-repaired 2201.06602 Eq. (3.3b) F_g4 at (J=2, m=1, ++) = -87757/360360 < 0
    w1_val = arb(-87757) / arb(360360)
    assert w1_val.upper() < 0
    witnesses.append({
        "witness_id": "W1_literal_eq33b_F_g4_J2_m1_pp",
        "description": "Literal printed 2201.06602 Eq. (3.3b) (un-improved d_{p^2} B_4(0)) at (J=2, m=1, ++): exact -87757/360360 < 0.",
        "functional": "F_g4_literal_eq33b",
        "sector": "++",
        "parameters": {"J": 2, "sigma": "1/1", "m_IR_over_M": "0/1"},
        "certified_upper_bound": export_arb_outward(w1_val, "up"),
    })

    # Witnesses 2 & 3: Over-cap IR-cutoff F_g3_imp (b=20000) & F_g4_imp (b=15000) at m_IR/M = 1e-6 (m -> inf Bessel limit)
    # Using exact decomposition: int_{m_IR}^1 2*psi2(p) J_0(b*p) dp = int_0^1 (...) - int_0^{m_IR} (...)
    # Upper bound on int_0^1 from our rigorous Zone 2 4-step IBP theorem!
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    mir_q = Q(1, 10 ** 6)
    mir_a = acb(1) / acb(10 ** 6)
    for wid, fname, b_int in [
        ("W2_overcap_F_g3_imp_mir_1e-6_b20000", "F_g3_imp", 20000),
        ("W3_overcap_F_g4_imp_mir_1e-6_b15000", "F_g4_imp", 15000),
    ]:
        fcfg = gate["functionals_pinned"][fname]
        p2_q = poly_mul_q(p1m3, [Q(2 * c) for c in fcfg["psi2_factor_poly"]])
        p2_acb = [acb(c.numerator) / acb(c.denominator) for c in p2_q]
        A2 = arb(fcfg["expected_asymptotic_A2"])
        w4_0 = q2arb(p2_q[4])
        b_a = arb(b_int)
        # Rigorous upper bound on int_0^1 2*psi2(p) J_0(b*p) dp from Zone 2 4-step IBP:
        full_ub = (
            A2 / (b_a ** 3)
            + arb(9) * w4_0 / (b_a ** 5)
            + A2 * _eval_S2_err_ub(b_a)
            + w4_0 * _eval_S4_err_ub(b_a)
            + c4_by_fn[fname] / (b_a ** 4)
        ).upper()
        # Exact 100-bit Arb integration on tiny non-oscillatory [0, m_IR] (b*m_IR <= 0.02!):
        bc = acb(b_int)

        def _f_ir(p: acb, an: bool) -> acb:
            acc = acb(0)
            for c in reversed(p2_acb):
                acc = acc * p + c
            return acc * (bc * p).bessel_j(0)

        ir_val = acb.integral(_f_ir, 0, mir_a, rel_tol=arb(2) ** (-60)).real
        assert ir_val.is_finite()
        diff_ub = (full_ub - ir_val.lower()).upper()
        assert diff_ub < 0, f"Witness {wid} not negative: {diff_ub}"
        witnesses.append({
            "witness_id": wid,
            "description": f"Over-cap IR-cutoff {fname} at m_IR/M=1e-6, b={b_int} (m -> inf limit), inside 2201.06602 Fig. 5b negative plateau.",
            "functional": fname,
            "sector": "++_and_+-_large_m_limit",
            "parameters": {"b": b_int, "sigma": "0/1", "m_IR_over_M": f"{mir_q.numerator}/{mir_q.denominator}"},
            "full_integral_ub_float": float(full_ub),
            "ir_cut_integral_lb_float": float(ir_val.lower()),
            "certified_upper_bound": export_arb_outward(diff_ub, "up"),
        })

    return witnesses


# ---------------------------------------------------------------------------
# Main Stage S3 driver
# ---------------------------------------------------------------------------

def run_s3(*, write: bool = True) -> dict[str, Any]:
    t0 = time.perf_counter()
    ctx.prec = ARB_PREC
    gate = load_json_strict(HERE / "design_gate.json")
    p1m3 = [Q(1), Q(-3), Q(3), Q(-1)]
    sig0 = q2arb(SIGMA_0_Q)
    b_asympt = q2arb(B_ASYMPT_Q)

    func_results: dict[str, Any] = {}
    c4_0_by_fn: dict[str, arb] = {}

    for fname in ("F_g3_imp", "F_g4_imp"):
        tf0 = time.perf_counter()
        fcfg = gate["functionals_pinned"][fname]
        q2 = [Q(c) for c in fcfg["psi2_factor_poly"]]
        q3 = [Q(c) for c in fcfg["psi3_factor_poly"]]

        # Polynomial pieces:
        # W0 = 2*psi2
        f0_q = [Q(2) * c for c in q2]
        p0_q = poly_mul_q(p1m3, f0_q)
        # W1_pp = psi3 - p^2*psi2
        f1_pp_q = poly_add_q(q3, [Q(0), Q(0)] + [-c for c in q2])
        p1_pp_q = poly_mul_q(p1m3, f1_pp_q)
        # W1_pm = 15*p^2*psi2 - psi3
        f1_pm_q = poly_add_q([Q(0), Q(0)] + [Q(15) * c for c in q2], [-c for c in q3])
        p1_pm_q = poly_mul_q(p1m3, f1_pm_q)
        # W2_pm = 64*p^4*psi2 - 8*p^2*psi3 (for 3rd-order Zone 3a +- tight quadratic bound)
        f2_pm_q = poly_add_q([Q(0)] * 4 + [Q(64) * c for c in q2], [Q(0)] * 2 + [Q(-8) * c for c in q3])
        p2_pm_q = poly_mul_q(p1m3, f2_pm_q)

        # Rigorous C4, C4_bb, K_{sig,3} bounds on sigma in [0, 1/8]
        c4_0 = rigorous_C4_bound(p0_q, f0_q, Q(0), SIGMA_0_Q, n_sig=24, n_left=40, n_mid=140, n_right=40)
        c4_bb = rigorous_C4_bound(p0_q, f0_q, Q(0), SIGMA_0_Q, n_sig=12, n_left=36, n_mid=100, n_right=36, multiply_psi2=True)
        k_sig3 = rigorous_K_sig3_bound(p0_q, f0_q, Q(0), SIGMA_0_Q, n_sig=12, n_left=32, n_mid=120, n_right=32)
        k_sig3_1_pp = rigorous_K_sig3_bound(p1_pp_q, f1_pp_q, Q(0), SIGMA_0_Q, n_sig=12, n_left=32, n_mid=120, n_right=32)
        k_sig3_1_pm = rigorous_K_sig3_bound(p1_pm_q, f1_pm_q, Q(0), SIGMA_0_Q, n_sig=12, n_left=32, n_mid=120, n_right=32)
        c4_1_pp = rigorous_C4_bound(p1_pp_q, f1_pp_q, Q(0), SIGMA_0_Q, n_sig=8, n_left=32, n_mid=90, n_right=32)
        c4_1_pm = rigorous_C4_bound(p1_pm_q, f1_pm_q, Q(0), SIGMA_0_Q, n_sig=8, n_left=32, n_mid=90, n_right=32)
        k_rem2 = _compute_pm_sigma2_rem_L1(fcfg, SIGMA_0_Q)
        k_rem3 = _compute_pm_sigma3_rem_L1(fcfg, SIGMA_0_Q)
        c4_0_by_fn[fname] = c4_0

        ev0 = AbelEvaluator(p0_q, SIGMA_0_Q)
        ev1_pp = AbelEvaluator(p1_pp_q, SIGMA_0_Q)
        ev1_pm = AbelEvaluator(p1_pm_q, SIGMA_0_Q)
        ev2_pm = AbelEvaluator(p2_pm_q, SIGMA_0_Q)

        w2_0 = q2arb(p0_q[2])
        w4_0 = q2arb(p0_q[4])
        assert -w2_0 == arb(fcfg["expected_asymptotic_A2"])

        # Choose clean rational b_tail where Zone 2 certifies BOTH ++ and +- with healthy A_mid > 0
        # Target A_mid / b_asympt^3 >> Delta_IR(1e-6) (~1e-10), so want A_mid >= 10 for F_g4, >= 20 for F_g3!
        b_tail_candidates = [140, 160, 180, 220, 260, 320, 360, 400, 500]
        chosen_b_tail = None
        z2_by_sec: dict[str, dict[str, Any]] = {}
        for bt_int in b_tail_candidates:
            bt = arb(bt_int)
            ok_both = True
            tmp_sec: dict[str, dict[str, Any]] = {}
            for sec, c4_1, p1_q in [("++", c4_1_pp, p1_pp_q), ("+-", c4_1_pm, p1_pm_q)]:
                w0_1 = q2arb(p1_q[0])
                w2_1 = q2arb(p1_q[2])
                w4_1 = q2arb(p1_q[4])
                kappa = arb(8) / 10
                a_mid, q2_mid = _zone2_A_lb_at_B(bt, sec, fcfg, c4_0, c4_1, w2_0, w4_0, w0_1, w2_1, w4_1, k_rem2, sig0, kappa)
                a_tail, q2_tail = _zone2_A_lb_at_B(b_asympt, sec, fcfg, c4_0, c4_1, w2_0, w4_0, w0_1, w2_1, w4_1, k_rem2, sig0, kappa)
                target_mid = arb(20) if fname == "F_g3_imp" else arb(6)
                if not (a_mid >= target_mid and q2_mid > 0 and a_tail > 0 and q2_tail > 0):
                    ok_both = False
                    break
                tmp_sec[sec] = {
                    "A_mid_lb": a_mid,
                    "A_tail_lb": a_tail,
                    "q2_rem_at_b_tail_lb": q2_mid,
                    "q2_rem_at_b_asympt_lb": q2_tail,
                    "w0_1": w0_1,
                    "w2_1": w2_1,
                    "w4_1": w4_1,
                    "c4_1": c4_1,
                }
            if ok_both:
                chosen_b_tail = bt_int
                z2_by_sec = tmp_sec
                break
        assert chosen_b_tail is not None, f"Could not find Zone 2 b_tail for {fname} (c4_0={float(c4_0):.1f})"
        b_tail_arb = arb(chosen_b_tail)
        b_split_int = 60 if fname == "F_g3_imp" else 50
        b_split_arb = arb(b_split_int)

        print(
            f"[{fname}] C4(2*psi2)<={float(c4_0):.1f}, C4_bb<={float(c4_bb):.1f}, K_sig3<={float(k_sig3):.1f} "
            f"| b_tail={chosen_b_tail} (A_mid={float(min(z2_by_sec['++']['A_mid_lb'], z2_by_sec['+-']['A_mid_lb'])):.2f}, "
            f"A_tail@2500={float(min(z2_by_sec['++']['A_tail_lb'], z2_by_sec['+-']['A_tail_lb'])):.2f})",
            flush=True,
        )

        # Certify Zone 1 (both sectors), shared Zone 3b, and Zone 3a for both sectors!
        z1_by_sec: dict[str, dict[str, Any]] = {}
        for sec in ("++", "+-"):
            t1s = time.perf_counter()
            z1_by_sec[sec] = certify_zone1(fname, fcfg, sec)
            print(
                f"  [{fname} {sec}] Z1 PASS (J<={z1_by_sec[sec]['J_poly']}, "
                f"{z1_by_sec[sec]['poly_intervals_checked']} ints, "
                f"min={float(z1_by_sec[sec]['min_margin_lb']):.3e}, {time.perf_counter()-t1s:.2f}s)",
                flush=True,
            )

        t3bs = time.perf_counter()
        z3b_by_sec = certify_zone3b_both_sectors(
            fname, fcfg, ev0, b_split_int, chosen_b_tail,
            {sec: z1_by_sec[sec]["J_poly"] for sec in ("++", "+-")},
            k_sig3, c4_bb, z2_by_sec, w2_0, k_rem2,
        )
        print(
            f"  [{fname}] Z3b shared PASS ({time.perf_counter()-t3bs:.2f}s) | "
            f"++ ({z3b_by_sec['++']['boxes_checked']} cells, min={float(z3b_by_sec['++']['min_margin_lb']):.3e}) | "
            f"+- ({z3b_by_sec['+-']['boxes_checked']} cells, min={float(z3b_by_sec['+-']['min_margin_lb']):.3e})",
            flush=True,
        )

        sec_out: dict[str, Any] = {}
        for sec, ev1, k_sig3_1 in [("++", ev1_pp, k_sig3_1_pp), ("+-", ev1_pm, k_sig3_1_pm)]:
            ts = time.perf_counter()
            z1 = z1_by_sec[sec]
            z2 = z2_by_sec[sec]
            z3b = z3b_by_sec[sec]
            z3a = certify_zone3a(
                fname, fcfg, sec, ev0, ev1, (ev2_pm if sec == "+-" else None),
                b_split_arb, z1["J_poly"], k_sig3, k_sig3_1, c4_bb, w2_0, k_rem2, k_rem3,
            )

            # Global compact-core minimum (Zone 1 U Zone 3) and global (1 + b_tilde^3)*m^4 F minimum across ALL 3 zones!
            min_core = min(z1["min_margin_lb"], z3a["min_margin_lb"], z3b["min_margin_lb"]).lower()
            min_b3_all = min(
                z1["min_weighted_b3_lb"],
                z3a["min_weighted_b3_lb"],
                z3b["min_weighted_b3_lb"],
                z2["A_mid_lb"],
            ).lower()
            assert min_core > 0 and min_b3_all > 0

            print(
                f"  [{fname} {sec}] Z3a PASS ({z3a['boxes_checked']} boxes, {time.perf_counter()-ts:.2f}s) "
                f"-> min_core={float(min_core):.3e}, min_b3={float(min_b3_all):.3f}",
                flush=True,
            )

            sec_out[sec] = {
                "zone1_high_sigma_certified": True,
                "zone2_asymptotic_tail_certified": True,
                "zone3_compact_core_certified": True,
                "min_global_margin_lb": export_arb_outward(min_core, "down"),
                "min_b3_weighted_lb": export_arb_outward(min_b3_all, "down"),
                "zone1_details": {
                    "J_poly": z1["J_poly"],
                    "finite_spins_certified_on_0_1": z1["finite_spins_certified_on_0_1"],
                    "poly_prec_bits": z1["poly_prec_bits"],
                    "poly_intervals_checked": z1["poly_intervals_checked"],
                    "subbands": z1["subbands"],
                    "min_margin_lb": export_arb_outward(z1["min_margin_lb"], "down"),
                    "min_ir_1e6_margin_lb": export_arb_outward(z1["min_ir_1e6_margin_lb"], "down"),
                    "min_finite_spin_loc": z1["min_finite_spin_loc"],
                },
                "zone2_details": {
                    "b_tail": chosen_b_tail,
                    "b_asympt": int(B_ASYMPT_Q),
                    "A_mid_lb": export_arb_outward(z2["A_mid_lb"], "down"),
                    "A_tail_lb": export_arb_outward(z2["A_tail_lb"], "down"),
                    "q2_rem_at_b_tail_lb_float": float(z2["q2_rem_at_b_tail_lb"]),
                    "q2_rem_at_b_asympt_lb_float": float(z2["q2_rem_at_b_asympt_lb"]),
                    "C4_W1_ub_float": float(z2["c4_1"]),
                },
                "zone3_details": {
                    "b_split": b_split_int,
                    "zone3a_boxes": z3a["boxes_checked"],
                    "zone3a_fast_table_hits": z3a["fast_bessel_table_hits"],
                    "zone3a_exact_sc_fallbacks": z3a["exact_sc_fallbacks"],
                    "zone3b_boxes": z3b["boxes_checked"],
                    "zone3a_min_margin_lb": export_arb_outward(z3a["min_margin_lb"], "down"),
                    "zone3a_min_ir_1e6_margin_lb": export_arb_outward(z3a["min_ir_1e6_margin_lb"], "down"),
                    "zone3b_min_margin_lb": export_arb_outward(z3b["min_margin_lb"], "down"),
                    "zone3b_min_ir_1e6_margin_lb": export_arb_outward(z3b["min_ir_1e6_margin_lb"], "down"),
                    "zone3a_min_loc": z3a["min_loc"],
                },
            }

        # Combined functional-level certified_A_tail_lb (valid for BOTH ++ and +- on b_tilde >= b_asympt)
        a_tail_both = min(z2_by_sec["++"]["A_tail_lb"], z2_by_sec["+-"]["A_tail_lb"]).lower()
        a_mid_both = min(z2_by_sec["++"]["A_mid_lb"], z2_by_sec["+-"]["A_mid_lb"]).lower()
        assert a_tail_both > 0 and a_mid_both > 0

        func_results[fname] = {
            "zero_gap_3zone_partition_verified": True,
            "sigma_0_exact": f"{SIGMA_0_Q.numerator}/{SIGMA_0_Q.denominator}",
            "b_split": b_split_int,
            "b_tail": chosen_b_tail,
            "b_asympt": int(B_ASYMPT_Q),
            "certified_A_mid_lb": export_arb_outward(a_mid_both, "down"),
            "certified_A_tail_lb": export_arb_outward(a_tail_both, "down"),
            "analytic_norms_sigma_0_to_1_8": {
                "C4_2psi2_ub": export_arb_outward(c4_0, "up"),
                "C4_bb_2psi2_ub": export_arb_outward(c4_bb, "up"),
                "K_sig3_2psi2_ub": export_arb_outward(k_sig3, "up"),
                "pm_sigma2_rem_L1_ub": export_arb_outward(k_rem2, "up"),
            },
            "sectors": sec_out,
            "elapsed_sec": round(time.perf_counter() - tf0, 3),
        }

    witnesses = certify_negative_witnesses(gate, c4_0_by_fn)

    out: dict[str, Any] = {
        "stage": "S3",
        "status": "COMPLETED",
        "arb_prec_bits": ARB_PREC,
        "zone1_poly_prec_bits": POLY_PREC,
        "partition": {
            "sigma_0": f"{SIGMA_0_Q.numerator}/{SIGMA_0_Q.denominator}",
            "b_asympt": int(B_ASYMPT_Q),
            "zero_gap_proof": (
                "Zone 1 covers sigma in [1/8, 1] for all valid J (finite J <= J_poly on ALL sigma in [0, 1] "
                "via 320-bit exact polynomials + analytic J >= J_hi on [1/8, 1/4], [1/4, 1/2], [1/2, 1]). "
                "Zone 2 covers sigma in (0, 1/8], J > J_poly, b_tilde >= b_tail via exact Mehler-Dirichlet Abel "
                "4-step IBP + 9-term convex Jacobi reduction + completing the square. "
                "Zone 3 covers sigma in (0, 1/8], J > J_poly, b_tilde <= b_tail (triangle sigma <= b_tilde^2/(2*J_poly+1)^2) "
                "via Sub-zone 3a (0, b_split] 2D Arb box subdivision and Sub-zone 3b [b_split, b_tail] 1D Arb subdivision."
            ),
        },
        "functionals": func_results,
        "overthreshold_negative_witnesses": witnesses,
        "total_elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    if write:
        write_json_strict(OUT_JSON, out)
    return out


if __name__ == "__main__":
    res = run_s3(write=True)
    print(
        f"S3 PASS in {res['total_elapsed_sec']:.2f}s | "
        f"F_g3 A_tail={res['functionals']['F_g3_imp']['certified_A_tail_lb']['float_outward']:.4f} | "
        f"F_g4 A_tail={res['functionals']['F_g4_imp']['certified_A_tail_lb']['float_outward']:.4f} | "
        f"witnesses={len(res['overthreshold_negative_witnesses'])}"
    )
