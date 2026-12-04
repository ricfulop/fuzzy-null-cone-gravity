"""Probes 3-4: support of the S3-Beta22 moment, its exact symmetry, and a weight-independent floor.

Notation (21G separators/smooth_cf3.md, re-derived here). For a mass x >= 1 the
cf3 rows are Wigner coefficients a_J^f(x) = int_{-1}^{1} h_f(z) d^J_f(z) dz with
z = 1 - 2q/x and
    h_00 = w(q)/(2x)                  (equal helicity, even J only),
    h_44 = w(q)/(2x (1-q/x)^5)        (opposite helicity, J >= 4).
The complete-spin x^-3 cap is 2(2J+1)/(pi lambda x^3) per dx for every J.

Symmetry lemma (exact). If w vanishes near q = 0 (any IR cutoff q >= a > 0) then
h_f(1) = h_f(-1) = 0, hence sum_J (2J+1) a_J^f(x) = 0 for each x and channel
(absolutely convergent by the 21G tail bound). Therefore the capped positive and
negative supports are equal: the feasible set of the projected moment is the
symmetric interval [-N, N], N = int dx/(pi lambda x^3) sum_J (2J+1)|a_J(x)|.

Parseval floor (exact). sum (2J+1)|a_J| >= sum (2J+1) a_J^2 / max|a_J| and
max|a_J| <= ||h||_1, sum_even (2J+1) a_J^2 = ||h_00||_2^2 (supports of h(z), h(-z)
are disjoint because b <= 1/4 < x/2), sum_{J>=4} (2J+1) a_J^2 = 2||h_44||_2^2. For
b <= 1/4 this gives
    N >= [1/6 + (1-b)^5/3] * int w^2 / (pi lambda int|w|)      (cf3),
    N >= [1/10 + (1-b)^7/5] * int w^2 / (pi lambda int|w|)     (cf5),
and int w^2 / int|w| >= int|w|/(b-a) >= |int w|/(b-a) by Cauchy-Schwarz.
"""
from fractions import Fraction as Q
from math import comb, ceil, pi, sqrt
import subprocess

import numpy as np

from x21g_common import (AUDITED, LAM, PI_HI, PI_LO, QA, QB, TRACK, ROOT, beta_l2, beta_moment,
                         fstr, read_json, write_json)


# ---------------------------------------------------------------- exact inner witness

def equal_row_coeffs(j, a=QA, b=QB):
    """R_eq(J,x) = sum_k c_k x^-(k+2): shifted Legendre P_J(1-2y) = sum (-1)^k C(J,k) C(J+k,k) y^k."""
    return [(k + 2, (-1) ** k * comb(j, k) * comb(j + k, k) * beta_moment(k, a, b)) for k in range(j + 1)]


def inner_continuum(a=QA, b=QB, spins=range(0, 13, 2), cells=32):
    """Same witness family as 21G (constant capped densities on [1,2]) recomputed independently."""
    neg = pos = Q(0)
    for i in range(cells):
        lo, hi = Q(cells + i, cells), Q(cells + i + 1, cells)
        for j in spins:
            measure = sum(c * (lo ** (1 - k) - hi ** (1 - k)) / (k - 1) for k, c in equal_row_coeffs(j, a, b))
            contribution = measure * 2 * (2 * j + 1) / (PI_HI * hi ** 3)
            neg += min(Q(0), contribution)
            pos += max(Q(0), contribution)
    return neg, pos


def inner_binned(nodes, a=QA, b=QB, spins=range(0, 13, 2)):
    neg = pos = Q(0)
    for x, dx in nodes:
        if x > 2:
            continue
        for j in spins:
            measure = sum(c / x ** k for k, c in equal_row_coeffs(j, a, b))
            contribution = measure * 2 * (2 * j + 1) * dx / (PI_HI * x ** 3)
            neg += min(Q(0), contribution)
            pos += max(Q(0), contribution)
    return neg, pos


def audited_island():
    raw = subprocess.check_output(["git", "show", f"{AUDITED}:{TRACK}/island.json"], cwd=ROOT)
    import json
    return json.loads(raw)


# ---------------------------------------------------------------- exact Parseval floor

def floor_coefficients(b=QB):
    cf3 = Q(1, 6) + (1 - b) ** 5 / 3
    cf5 = Q(1, 10) + (1 - b) ** 7 / 5
    return cf3, cf5


def parseval_floor(l2_over_l1, coeff, lam=LAM):
    """Lower bound on N (moment units), using pi_hi so that the bound is rigorous."""
    return coeff * l2_over_l1 / (PI_HI * lam)


# ---------------------------------------------------------------- numerical support

def legendre_rows(x, q, wq, jmax):
    """a_J^00(x) for J = 0..jmax and a_J^44 for J = 4..jmax (Gauss nodes q, weights wq incl. w(q))."""
    z = 1 - 2 * q / x
    eq = np.empty(jmax + 1)
    p0, p1 = np.ones_like(z), z.copy()
    eq[0] = np.dot(p0, wq) / x**2
    eq[1] = np.dot(p1, wq) / x**2
    for n in range(1, jmax):
        p0, p1 = p1, ((2 * n + 1) * z * p1 - n * p0) / (n + 1)
        eq[n + 1] = np.dot(p1, wq) / x**2
    # Jacobi P_n^(0,8)(z), n = J-4, own recurrence; row weight 1/(x (x - q)).
    opp = np.zeros(jmax + 1)
    a, bb = 0.0, 8.0
    w2 = wq / (x * (x - q))
    j0, j1 = np.ones_like(z), (a - bb) / 2 + (a + bb + 2) / 2 * z
    if jmax >= 4:
        opp[4] = np.dot(j0, w2)
    if jmax >= 5:
        opp[5] = np.dot(j1, w2)
    for n in range(1, jmax - 4):
        c = 2 * n + a + bb
        d = 2 * (n + 1) * (n + a + bb + 1) * c
        j2 = ((c + 1) * (a * a - bb * bb) + c * (c + 1) * (c + 2) * z) * j1 - 2 * (n + a) * (n + bb) * (c + 2) * j0
        j0, j1 = j1, j2 / d
        opp[n + 5] = np.dot(j1, w2)
    return eq, opp


def numerical_support(beta=128, nx=48, nq=600, a=float(QA), b=float(QB)):
    """Continuum: int_1^inf dx (2/(pi x^3)) sum_J (2J+1) {max,min}(a_J,0), times lambda (units 1/lambda).

    Substitute y = 1/x on (0,1]; Gauss-Legendre in y and in t (q = a + (b-a)t). Spins up to
    ceil(beta sqrt(x)); the omitted tail is bounded by the measured kappa-type decay (reported).
    """
    t, wt = np.polynomial.legendre.leggauss(nq)
    t, wt = (t + 1) / 2, wt / 2
    q = a + (b - a) * t
    wq = 30 * t**2 * (1 - t)**2 * wt
    y, wy = np.polynomial.legendre.leggauss(nx)
    # cluster near y = 0 (large x) and y = 1 (threshold) with two panels
    y1, w1 = (y + 1) / 2 * 0.1, wy / 2 * 0.1
    y2, w2 = 0.1 + (y + 1) / 2 * 0.9, wy / 2 * 0.9
    ys, ws = np.r_[y1, y2], np.r_[w1, w2]
    pos = neg = 0.0
    asym = []
    for yv, wv in zip(ys, ws):
        x = 1 / yv
        jmax = int(ceil(beta * sqrt(x)))
        eq, opp = legendre_rows(x, q, wq, jmax)
        jj = np.arange(jmax + 1)
        even = (jj % 2 == 0)
        weq = (2 * jj + 1) * eq * even
        wop = (2 * jj + 1) * opp
        cap = 2 / (pi * x**3)
        # dx = dy / y^2
        meas = wv / yv**2 * cap
        pos += meas * (np.clip(weq, 0, None).sum() + np.clip(wop, 0, None).sum())
        neg += meas * (np.clip(weq, None, 0).sum() + np.clip(wop, None, 0).sum())
        asym.append((x, float(weq.sum()), float(wop.sum()), float(np.abs(weq).sum() + np.abs(wop).sum())))
    worst = max(abs(e) + abs(o) for _, e, o, _ in asym) / max(t for _, _, _, t in asym)
    return {"pos_times_lambda": pos, "neg_times_lambda": neg, "beta": beta, "nx": 2 * nx, "nq": nq,
            "max_relative_weighted_sum": worst}


def tail_constants_check(xs=(1.0, 1.0625, 1.125)):
    """Check sqrt(x) kappa_f(x) <= C_f and x^2 ||h_f||_1 <= B_f on 21G's first cell [1, 9/8]."""
    import mpmath as mp
    mp.mp.dps = 25
    a, b = mp.mpf(QA.numerator) / QA.denominator, mp.mpf(1) / 4
    width = b - a
    out = []
    for xv in xs:
        x = mp.mpf(xv)

        def w(q, d=0):
            t = (q - a) / width
            if d == 0:
                return 30 * (t * (1 - t))**2 / width
            if d == 1:
                return 60 * t * (1 - t) * (1 - 2 * t) / width**2
            return 60 * (1 - 6 * t + 6 * t * t) / width**3

        def lh(q, f):
            den = 1 - q / x
            if f == "00":
                F0, F1, F2, V = w(q), w(q, 1), w(q, 2), 0
            else:
                F0 = w(q) / den**5
                F1 = w(q, 1) / den**5 + 5 * w(q) / (x * den**6)
                F2 = w(q, 2) / den**5 + 10 * w(q, 1) / (x * den**6) + 30 * w(q) / (x * x * den**7)
                V = 16 / den
            return (q * den * F2 + (1 - 2 * q / x) * F1) / 2 - V * F0 / (2 * x)

        row = {"x": xv}
        for f in ("00", "44"):
            integral = mp.quad(lambda q: lh(q, f)**2 * 2 / x, [a, (a + b) / 2, b])  # dz = 2 dq / x
            kappa = mp.sqrt(2 * integral)
            l1 = mp.quad(lambda q: (w(q) if f == "00" else w(q) / (1 - q / x)**5), [a, b])
            row[f"sqrt_x_kappa_{f}"] = float(mp.sqrt(x) * kappa)
            row[f"x2_L1_{f}"] = float(l1)  # ||h||_1 = int |F| dq / x^2
        out.append(row)
    return out


def parseval_identity_check(x=1.0625, jmax=1500, nq=4000):
    """sum_J (2J+1)(J(J+1))^2 a_J^2 / 2 against int |L h|^2 dz for f = 00 (all J), numerically."""
    a, b = float(QA), float(QB)
    t, wt = np.polynomial.legendre.leggauss(nq)
    t, wt = (t + 1) / 2, wt / 2
    q = a + (b - a) * t
    width = b - a
    w0 = 30 * (t * (1 - t))**2 / width
    w1 = 60 * t * (1 - t) * (1 - 2 * t) / width**2
    w2 = 60 * (1 - 6 * t + 6 * t * t) / width**3
    z = 1 - 2 * q / x
    h = w0 / (2 * x)
    dz = 2 * width * wt / x
    coeffs = np.empty(jmax + 1)
    p0, p1 = np.ones_like(z), z.copy()
    coeffs[0], coeffs[1] = np.dot(h * p0, dz), np.dot(h * p1, dz)
    for n in range(1, jmax):
        p0, p1 = p1, ((2 * n + 1) * z * p1 - n * p0) / (n + 1)
        coeffs[n + 1] = np.dot(h * p1, dz)
    jj = np.arange(jmax + 1)
    lhs = float(((2 * jj + 1) * (jj * (jj + 1))**2 * coeffs**2).sum() / 2)
    lh = (q * (1 - q / x) * w2 + (1 - 2 * q / x) * w1) / 2
    rhs = float(np.dot(lh**2, dz))
    return {"x": x, "jmax": jmax, "sum_side": lhs, "integral_side": rhs,
            "relative_difference": abs(lhs - rhs) / rhs,
            "weighted_sum_all_J": float(((2 * jj + 1) * coeffs).sum()),
            "weighted_abs_sum": float(((2 * jj + 1) * np.abs(coeffs)).sum())}


def run():
    out = {}
    neg, pos = inner_continuum()
    out["inner_continuum_times_lambda"] = [fstr(neg), fstr(pos)]
    out["inner_continuum_moment"] = [float(neg / LAM), float(pos / LAM)]
    isl = audited_island()
    nodes = [(Q(x), Q(dx)) for x, dx in isl["bins"]["4"]]
    bneg, bpos = inner_binned(nodes)
    out["inner_binned4_moment"] = [float(bneg / LAM), float(bpos / LAM)]
    # Symmetrized exact inner interval (symmetry lemma: complement density cap - rho).
    out["symmetric_inner_continuum_moment"] = float(max(-neg, pos) / LAM)
    cf3c, cf5c = floor_coefficients()
    l2 = beta_l2()
    out["floor_coefficients"] = {"cf3": fstr(cf3c), "cf5": fstr(cf5c)}
    out["beta_int_w2"] = fstr(l2)
    out["N_floor_S3Beta22_cf3_moment"] = float(parseval_floor(l2, cf3c))
    out["N_floor_any_weight_cf3_moment"] = float(parseval_floor(Q(4), cf3c))
    out["N_floor_any_weight_cf3_moment_b_lt_half"] = float(
        (Q(1, 6) + Q(1, 32) / 3) * 2 / (PI_HI * LAM))
    out["N_floor_S3Beta22_cf5_moment"] = float(parseval_floor(l2, cf5c))
    out["N_floor_any_weight_cf5_moment"] = float(parseval_floor(Q(4), cf5c))
    out["numerical_support"] = numerical_support()
    out["numerical_support_beta64"] = numerical_support(beta=64)
    out["tail_constants"] = tail_constants_check()
    cell0 = isl["scans"]["4"]["mass_cells"][0]
    out["audited_cell0"] = {"x": cell0["x"], "L1_x2_hi": cell0["L1_x2_hi"], "C_sqrt_x_hi": cell0["C_sqrt_x_hi"]}
    out["parseval_check"] = parseval_identity_check()
    return out


if __name__ == "__main__":
    res = run()
    write_json("results/support.json", res)
    for k, v in res.items():
        print(k, v)
