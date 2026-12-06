"""L1-a: continuum all-spin support bound N_f (units 1/lambda) for the frozen rows R1..R4.

Generalizes the 21G separator proof (support.py at f7c90c8, checked by X21G) from the
cf3 row on [4E^2, 1/4] to the cf3 and cf5 rows on [a, b].

For a heavy mass x >= 1 the row values are Wigner coefficients
    a_J^f(x) = int_{-1}^{1} h_f(z) d^J_f(z) dz,   z = 1 - 2q/x,
    h_00 = w(q) / (2 x^p),            (equal helicity, even J)
    h_44 = w(q) / (2 x^p den^(4+k)),  (opposite helicity, J >= 4), den = 1 - q/x,
with (p, k) = (1, 1) for cf3 and (3, 3) for cf5 (kernels P_J/x^(k+1) and
P^(0,8)_(J-4)/(x (x-q)^k)). With F = 2 x^p h (a function of q at fixed inv_x),
the Sturm-Liouville operators of d^J_00 and d^J_44 (eigenvalue J(J+1); potential
32/(1+z) = 16/den for m = m' = 4) act as
    L h = -x^(1-p) lh,  lh = (q den F'' + (1 - 2q/x) F')/2 - 8 F/(x den)   (last term for 44 only),
so int (L h)^2 dz = 2 x^(1-2p) int lh^2 dq, and the Parseval/Cauchy-Schwarz argument
(sum_{J>A} (2J+1)/(J(J+1))^2 = 1/(A+1)^2) gives, for any beta >= 1 and A = beta sqrt(x),
    sum_J (2J+1) |a_J| <= [(beta+1)^2 M + C/beta] / x^p,
    M = x^(p+1) ||h||_1 = int F dq,   C = 2 sqrt(int (lh)^2 dq)   (uniform on a mass cell).
The reflection lemma (X21G) makes the capped image symmetric, so the support for
either sign is (1/(pi lambda)) int dx x^-3 sum_J (2J+1)|a_J|, i.e.
    N_f <= sum_cells [(beta+1)^2 M + C/beta] / pi_low * int_cell x^-(p+3) dx.
All quantities are Arb balls over q-panels with inv_x a ball over the cell, then
rounded outward to rationals. Valid for every J >= 0 and every measurable capped
density on x >= 1.
"""
from math import ceil, floor, pi, sqrt
import sys
import time

import numpy as np
from flint import arb, ctx, fmpq

import common24e as c

X_SPLIT = c.Q(62710)
MASS_EDGES = [c.Q(1), c.Q(9, 8), c.Q(5, 4), c.Q(3, 2), c.Q(2), c.Q(3), c.Q(4),
              c.Q(8), c.Q(16), c.Q(32), c.Q(128), X_SPLIT]
BETA_CHOICES = tuple(range(1, 33))
PANELS = 256
DIGITS = 10**10


def ball(x):
    x = c.Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def box(lo, hi):
    return ball((lo + hi) / 2) + arb(0, ball((hi - lo) / 2))


def _endpoint(v):
    m, e = v.man_exp()
    return c.Q(int(m)) * c.Q(2) ** int(e)


def upper(v):
    return c.Q(ceil(_endpoint(v.upper()) * DIGITS), DIGITS)


def row_powers(row):
    moment = c.ROWS[row][0]
    return (1, 1) if moment == "cf3" else (3, 3)


def spin_envelope(row, x_lo, x_hi, panels=PANELS):
    """Uniform constants (M_eq, M_opp, C_eq, C_opp) on the mass cell [x_lo, x_hi] (x_hi None = inf)."""
    _, a, b, _ = c.ROWS[row]
    _, k = row_powers(row)
    m = 4 + k
    inv_x = box(c.Q(0) if x_hi is None else 1 / x_hi, 1 / x_lo)
    width = ball(b - a)
    lh_sq = [arb(0), arb(0)]
    norm1_opp = arb(0)
    for i in range(panels):
        t = box(c.Q(i, panels), c.Q(i + 1, panels))
        q = ball(a) + width * t
        w = 30 * (t * (1 - t)) ** 2 / width
        wp = 60 * t * (1 - t) * (1 - 2 * t) / width**2
        wpp = 60 * (1 - 6 * t + 6 * t * t) / width**3
        den = 1 - q * inv_x
        fo = w / den**m
        fop = wp / den**m + m * inv_x * w / den ** (m + 1)
        fopp = (wpp / den**m + 2 * m * inv_x * wp / den ** (m + 1)
                + m * (m + 1) * inv_x**2 * w / den ** (m + 2))
        leh = (q * den * wpp + (1 - 2 * q * inv_x) * wp) / 2
        loh = (q * den * fopp + (1 - 2 * q * inv_x) * fop) / 2 - 8 * inv_x * fo / den
        lh_sq[0] += abs(leh) ** 2 * width / panels
        lh_sq[1] += abs(loh) ** 2 * width / panels
        norm1_opp += fo * width / panels
    norm1 = [c.Q(1), upper(norm1_opp)]
    consts = [upper(2 * v.upper().sqrt()) for v in lh_sq]
    m1, cc = sum(norm1), sum(consts)
    coefficient, beta = min(((beta + 1) ** 2 * m1 + cc / beta, beta) for beta in BETA_CHOICES)
    return {"x": [c.fstr(x_lo), "inf" if x_hi is None else c.fstr(x_hi)],
            "M": [c.fstr(v) for v in norm1], "C": [c.fstr(v) for v in consts],
            "beta": beta, "prefactor": c.fstr(coefficient)}


def mass_integral(lo, hi, power):
    """Exact int_lo^hi x^-power dx (hi None = infinity), power >= 2."""
    e = power - 1
    return (1 / lo**e - (0 if hi is None else 1 / hi**e)) / e


def support(row, panels=PANELS):
    p, _ = row_powers(row)
    edges = [*MASS_EDGES, None]
    cells = [spin_envelope(row, lo, hi, panels) for lo, hi in zip(edges, edges[1:])]
    total = c.Q(0)
    for (lo, hi), cell in zip(zip(edges, edges[1:]), cells):
        total += c.Q(cell["prefactor"]) / c.PI_LOW * mass_integral(lo, hi, p + 3)
    return c.Q(ceil(total * DIGITS), DIGITS), cells


# ----------------------------------------------------------------- numerical estimate

def legendre_rows(x, q, wq, jmax, k):
    """Equal a_J (all J) and opposite a_J (J >= 4) for the row with kernel power k (float)."""
    z = 1 - 2 * q / x
    eq = np.empty(jmax + 1)
    p0, p1 = np.ones_like(z), z.copy()
    we = wq / x ** (k + 1)
    eq[0], eq[1] = np.dot(p0, we), np.dot(p1, we)
    for n in range(1, jmax):
        p0, p1 = p1, ((2 * n + 1) * z * p1 - n * p0) / (n + 1)
        eq[n + 1] = np.dot(p1, we)
    opp = np.zeros(jmax + 1)
    aa, bb = 0.0, 8.0
    wo = wq / (x * (x - q) ** k)
    j0, j1 = np.ones_like(z), (aa - bb) / 2 + (aa + bb + 2) / 2 * z
    if jmax >= 4:
        opp[4] = np.dot(j0, wo)
    if jmax >= 5:
        opp[5] = np.dot(j1, wo)
    for n in range(1, jmax - 4):
        cc = 2 * n + aa + bb
        d = 2 * (n + 1) * (n + aa + bb + 1) * cc
        j2 = ((cc + 1) * (aa * aa - bb * bb) + cc * (cc + 1) * (cc + 2) * z) * j1 \
            - 2 * (n + aa) * (n + bb) * (cc + 2) * j0
        j0, j1 = j1, j2 / d
        opp[n + 5] = np.dot(j1, wo)
    return eq, opp


def numerical_support(row, beta=96, nx=40, nq=500):
    """Float estimate of N_f (units 1/lambda), spins J <= beta sqrt(x); not used in any certificate."""
    _, a, b, _ = c.ROWS[row]
    _, k = row_powers(row)
    t, wt = np.polynomial.legendre.leggauss(nq)
    t, wt = (t + 1) / 2, wt / 2
    q = float(a) + float(b - a) * t
    wq = 30 * t**2 * (1 - t) ** 2 * wt
    y, wy = np.polynomial.legendre.leggauss(nx)
    ys = np.r_[(y + 1) / 2 * 0.1, 0.1 + (y + 1) / 2 * 0.9]
    ws = np.r_[wy / 2 * 0.1, wy / 2 * 0.9]
    total = 0.0
    for yv, wv in zip(ys, ws):
        x = 1 / yv
        jmax = int(ceil(beta * sqrt(x)))
        eq, opp = legendre_rows(x, q, wq, jmax, k)
        jj = np.arange(jmax + 1)
        weq = (2 * jj + 1) * eq * (jj % 2 == 0)
        wop = (2 * jj + 1) * opp
        total += wv / yv**2 * (np.abs(weq).sum() + np.abs(wop).sum()) / (pi * x**3)
    return total


def run(log=sys.stderr):
    ctx.prec = 128
    out = {"panels": PANELS, "mass_edges": [c.fstr(e) for e in MASS_EDGES] + ["inf"],
           "pi_low": c.fstr(c.PI_LOW), "rows": {}}
    cpu0 = time.process_time()
    for row in c.ROW_IDS:
        c.wait_for_load(log=log)
        t0 = time.process_time()
        n_up, cells = support(row)
        est = numerical_support(row)
        out["rows"][row] = {"method": "arb_parseval_continuum_all_spin", "N_upper": c.fstr(n_up),
                            "N_upper_float": float(n_up), "numerical_estimate": est,
                            "looseness": float(n_up) / est, "cells": cells,
                            "cpu_s": round(time.process_time() - t0, 1)}
        print(row, float(n_up), "numerical", est, file=log, flush=True)
    out["cpu_seconds"] = round(time.process_time() - cpu0, 1)
    return out


def crosscheck_21g():
    """R1 equals the 21G S3-Beta22 row; its vendored raw_upper(intervals(4e-4)) must agree."""
    import support as s21  # vendor/21g
    ctx.prec = 128
    return s21.raw_upper(s21.intervals(c.Q(4, 10000)))


def load():
    data = c.read_json("certificates/support.json")
    return {row: c.Q(v["N_upper"]) for row, v in data["rows"].items()}


if __name__ == "__main__":
    res = run()
    ref = crosscheck_21g()
    res["crosscheck_21g_R1"] = {"vendored_raw_upper": c.fstr(ref), "ours": res["rows"]["R1"]["N_upper"],
                                "equal": c.Q(res["rows"]["R1"]["N_upper"]) == ref}
    c.write_json("certificates/support.json", res)
    print({r: v["N_upper_float"] for r, v in res["rows"].items()}, res["crosscheck_21g_R1"])
