"""Exact checks for Track 17C certificates (no solver, no float decisions).

Outside (Farkas) certificate for the complete-spin hybrid model H(beta, j0):
    for y in V (exact rationals) and the ray g(t) = center + t d,
        y . b(g(t)) = y . b(center) + t y . (C d)  >  sigma_explicit(y) + Tail(y)
    excludes g(t), because every feasible spectral measure gives y . b = sum_states <y, state>
    <= sum_states cap (y . row)_+ (scalars) or cap tr(Y_+) (blocks).
    sigma_explicit is evaluated exactly on the exported float rows (dyadic) with J <= J_A(x);
    Tail(y) = sum_x kappa_up(x)/(J_A(x)+1) sum_f sqrt(2 N_f(x)) bounds every J > J_A(x)
    (tail.py, rigorous norms from tailcert.py), kappa_up = 2 dx/(pi_low lam x^4).
    A robust variant adds, per state, eps = rel * sum_i |y_i| |row_i|, so the certificate also
    holds for every row set within entrywise relative distance rel of the exported rows.

Inside witnesses are checked by vendored 16C reproduce.check (exact dyadic moment equalities,
box and PSD cones) on the explicit-state model with the same exported rows.
"""
from __future__ import annotations

import sys
from fractions import Fraction as F
from math import isqrt, lcm

import numpy as np

# exact supports on the factor-8 grid have numerators beyond Python's default 4300-digit str limit
sys.set_int_max_str_digits(0)

PI_LOW = F(3141592653589793, 10 ** 15)  # < pi


def frac_of_float(v):
    return F(float(v))


def common_den(y):
    D = lcm(*(F(v).denominator for v in y))
    return [int(F(v) * D) for v in y], D


def _mant_exp(rows):
    m, e = np.frexp(np.asarray(rows, dtype=float))
    M = (m * float(1 << 53)).astype(np.int64)
    E = (e - 53).astype(np.int64)
    E[M == 0] = 10 ** 6
    return M, E


def exact_pairings(Yint, rows):
    """For each row (float, read as dyadic) return (num, exp) with y.row = num * 2^exp / D."""
    M, E = _mant_exp(rows)
    out = []
    nz = [j for j, v in enumerate(Yint) if v]
    for i in range(M.shape[0]):
        e_row = E[i]
        e0 = int(min(e_row[j] for j in nz)) if nz else 0
        if e0 >= 10 ** 6:
            out.append((0, 0)); continue
        s = 0
        Mi = M[i]
        for j in nz:
            mj = int(Mi[j])
            if mj:
                s += (Yint[j] * mj) << int(e_row[j] - e0)
        out.append((s, e0))
    return out


def _sqrt_up(n):
    s = isqrt(n)
    return s if s * s == n else s + 1


def _dy(v):
    """float -> (m, e) with v == m * 2^e exactly."""
    m, e = np.frexp(float(v))
    return int(m * float(1 << 53)), int(e) - 53


def _add(a, b):
    (m1, e1), (m2, e2) = a, b
    if not m1:
        return b
    if not m2:
        return a
    k = min(e1, e2)
    return (m1 << (e1 - k)) + (m2 << (e2 - k)), k


def support_upper(Yint, D, sc_rows, sc_cap, bl_rows, bl_cap, rel=0.0):
    """Exact rational upper bound of sum c (y.n)_+ + sum c tr(Y_+) over the given states, y = Yint/D.
    With rel > 0 each pairing is first increased by eps = rel * (1+1e-6) * sum |y||row| (robust):
    the bound then holds for every row set within entrywise relative distance rel of the rows.
    All arithmetic is on integers times powers of two (values scaled by D)."""
    yabs = np.abs(np.array([float(F(v, D)) for v in Yint]))
    if rel:
        eps_sc = (np.abs(sc_rows) @ yabs) * rel * (1 + 1e-6)
        eps_bl = sum(np.abs(bl_rows[:, k]) @ yabs for k in range(3)) * rel * (1 + 1e-6)
    acc = []  # (num, exp) of cap * value * D
    for i, pe in enumerate(exact_pairings(Yint, sc_rows)):
        v = pe
        if rel:
            m, e = _dy(eps_sc[i]); v = _add(v, (m * D, e))
        if v[0] > 0:
            mc, ec = _dy(sc_cap[i]); acc.append((v[0] * mc, v[1] + ec))
    pe = exact_pairings(Yint, bl_rows[:, 0]); po = exact_pairings(Yint, bl_rows[:, 1]); pm = exact_pairings(Yint, bl_rows[:, 2])
    for i in range(len(pe)):
        (se, ee), (so, eo), (sm, em) = pe[i], po[i], pm[i]
        k = min(ee, eo, em)
        e_, o_, m_ = se << (ee - k), so << (eo - k), sm << (em - k)
        det4 = 4 * e_ * o_ - m_ * m_
        if e_ + o_ <= 0 and det4 >= 0:
            num2 = 0
        elif det4 >= 0:
            num2 = 2 * (e_ + o_)
        else:
            num2 = (e_ + o_) + _sqrt_up((e_ - o_) ** 2 + m_ * m_)
        v = (num2, k - 1)  # tr(Y_+) * D upper bound
        if rel:
            m, e = _dy(eps_bl[i]); v = _add(v, (m * D, e))
        if v[0] > 0:
            mc, ec = _dy(bl_cap[i]); acc.append((v[0] * mc, v[1] + ec))
    if not acc:
        return F(0)
    k = min(e for _, e in acc)
    num = sum(m << (e - k) for m, e in acc)
    return F(num * (1 << k), D) if k >= 0 else F(num, D * (1 << -k))


def kappa_upper(x, dx, lam, power=4):
    """Exact upper bound of 2 dx / (pi lam x^power) with x, dx, lam the given floats (dyadic)."""
    x, dx, lam = F(float(x)), F(float(dx)), F(float(lam))
    return 2 * dx / (PI_LOW * lam * x ** power)


def tail_upper(nodes, tail_out, lam, power=4):
    """Sum_x kappa_up(x) / (J_A(x)+1) * sum_f sqrt(2 N_f)_up; nodes carry x, dx, J_A."""
    tot = F(0)
    per = []
    for nd, tn in zip(nodes, tail_out["nodes"]):
        assert F(tn["x"]) == F(float(nd["x"]))
        s = sum((F(tn[f]["sqrt2N_upper"]) for f in ("eq", "opp", "mix")), F(0))
        v = kappa_upper(nd["x"], nd["dx"], lam, power) * s / (nd["J_A"] + 1)
        per.append(v)
        tot += v
    return tot, per


def dot_exact(y, v):
    return sum((F(a) * F(float(b)) for a, b in zip(y, v) if a), F(0))


def ceil_dyadic(q, bits=20):
    """Smallest k/2^bits >= q."""
    n = -((-q.numerator << bits) // q.denominator)
    return F(n, 1 << bits)
