"""Topology of complete intersections in products of projective spaces (favourable case).

All quantities are exact integers/rationals computed with sympy in the truncated ring
Z[J_1..J_m]/(J_r^{n_r+1}), with the ambient top class J_1^{n_1}...J_m^{n_m} integrating to 1.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations_with_replacement

import sympy as sp


def _setup(dims):
    J = sp.symbols(f"J1:{len(dims) + 1}")
    return J


def _truncate(expr, J, dims):
    poly = sp.Poly(sp.expand(expr), *J)
    out = 0
    for mon, c in poly.terms():
        if all(e <= n for e, n in zip(mon, dims)):
            out += c * sp.Mul(*[j ** e for j, e in zip(J, mon)])
    return sp.expand(out)


def _integrate_ambient(expr, J, dims):
    poly = sp.Poly(sp.expand(expr), *J)
    top = tuple(dims)
    for mon, c in poly.terms():
        if tuple(mon) == top:
            return sp.Rational(c)
    return sp.Rational(0)


def _degree_part(expr, J, deg):
    poly = sp.Poly(sp.expand(expr), *J)
    out = 0
    for mon, c in poly.terms():
        if sum(mon) == deg:
            out += c * sp.Mul(*[j ** e for j, e in zip(J, mon)])
    return sp.expand(out)


def cicy_topology(dims, conf):
    """dims: tuple n_r; conf: list of columns (multidegrees q_alpha) of the configuration matrix."""
    J = _setup(dims)
    m = len(dims)
    mu = sp.Mul(*[sum(q[r] * J[r] for r in range(m)) for q in conf])
    # intersection numbers
    d = {}
    for (i, j, k) in combinations_with_replacement(range(m), 3):
        d[(i, j, k)] = int(_integrate_ambient(_truncate(J[i] * J[j] * J[k] * mu, J, dims), J, dims))
    # total Chern class, expanded to degree 3
    num = sp.Mul(*[(1 + J[r]) ** (dims[r] + 1) for r in range(m)])
    den_inv = 1
    for q in conf:
        D = sum(q[r] * J[r] for r in range(m))
        den_inv *= sum((-D) ** t for t in range(0, 4))
    c = _truncate(sp.expand(num * den_inv), J, dims)
    c1 = _degree_part(c, J, 1)
    c2 = _degree_part(c, J, 2)
    c3 = _degree_part(c, J, 3)
    c2_dot = [int(_integrate_ambient(_truncate(c2 * J[i] * mu, J, dims), J, dims)) for i in range(m)]
    euler = int(_integrate_ambient(_truncate(c3 * mu, J, dims), J, dims))
    return {"d": d, "c1_zero": sp.expand(c1) == 0, "c2": c2_dot, "euler": euler}


def dijk_full(d, m):
    """Fully symmetric d_{ijk} as a nested list."""
    out = [[[0] * m for _ in range(m)] for _ in range(m)]
    for (i, j, k), v in d.items():
        for (a, b, c) in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
            out[a][b][c] = v
    return out


def cubic(dfull, a, b, c):
    m = len(dfull)
    return sum(dfull[i][j][k] * a[i] * b[j] * c[k] for i in range(m) for j in range(m) for k in range(m))


def slope_vector(dfull, t):
    """kappa_i(t) = d_ijk t^j t^k (exact Fractions); mu(O(k)) = k . kappa(t)."""
    m = len(dfull)
    return [sum(Fraction(dfull[i][j][k]) * t[j] * t[k] for j in range(m) for k in range(m)) for i in range(m)]


def ch2_vector(dfull, ks):
    """ch2(V)_i = (1/2) d_ijk sum_a k_a^j k_a^k, returned as Fractions (component dual to J_i)."""
    m = len(dfull)
    return [Fraction(1, 2) * sum(dfull[i][j][k] * ka[j] * ka[k] for ka in ks for j in range(m) for k in range(m))
            for i in range(m)]


def index_line(dfull, c2, k):
    """HRR on a CY threefold: ind(O(k)) = k^3/6 + c2.k/12."""
    return Fraction(cubic(dfull, k, k, k), 6) + Fraction(sum(a * b for a, b in zip(c2, k)), 12)
