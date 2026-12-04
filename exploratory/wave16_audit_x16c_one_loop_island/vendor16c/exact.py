# Source: ea6b3ae:exploratory/wave15_audit_x15b_one_loop/exact.py (adapted below).

"""Exact rational tools for Audit X15B (own implementation, no Track 15B imports).

All binary64 inputs are read as the exact dyadic rationals they denote. Dot products
are accumulated as Python integers on a common power-of-two grid.
"""

from __future__ import annotations

from fractions import Fraction as F
from math import frexp, lcm

import numpy as np


def dyadic(x):
    """Return (m, e) with float x == m * 2**e exactly (m an int)."""
    x = float(x)
    if x == 0.0:
        return 0, 0
    mant, ex = frexp(x)
    m = int(mant * (1 << 53))
    return m, ex - 53


def to_frac(x):
    m, e = dyadic(x)
    return F(m * (1 << e)) if e >= 0 else F(m, 1 << -e)


def dyadic_vector(v):
    return [dyadic(x) for x in np.asarray(v, dtype=float).ravel()]


def exact_dot(row, weights):
    """Exact sum_i row_i * w_i with row floats and w a list of (m, e) dyadics or Fractions."""
    terms = []
    fr = []
    for a, w in zip(np.asarray(row, dtype=float).ravel(), weights):
        if a == 0.0:
            continue
        ma, ea = dyadic(a)
        if isinstance(w, tuple):
            mw, ew = w
            if mw:
                terms.append((ma * mw, ea + ew))
        else:
            if w:
                fr.append(F(ma) * (2 ** ea if ea >= 0 else F(1, 2 ** -ea)) * w)
    total = F(0)
    if terms:
        low = min(e for _, e in terms)
        num = sum(m << (e - low) for m, e in terms)
        total = F(num * (1 << low)) if low >= 0 else F(num, 1 << -low)
    return total + sum(fr, F(0))


def solve_exact(a, b):
    """Solve square system a x = b over the rationals by fraction-free Gaussian elimination."""
    n = len(a)
    m = []
    for row, rhs in zip(a,b):
        q = [*row, rhs]
        den = lcm(*(v.denominator for v in q))
        m.append([v.numerator * (den // v.denominator) for v in q])
    previous = 1
    for col in range(n-1):
        pivot = max(range(col, n), key=lambda i: abs(m[i][col]))
        m[col], m[pivot] = m[pivot], m[col]
        top = m[col][col]
        if not top:
            raise ZeroDivisionError("singular pivot block")
        for row in m[col+1:]:
            left = row[col]
            for k in range(col+1,n+1):
                row[k] = (top * row[k] - left * m[col][k]) // previous
            row[col] = 0
        previous = top
    out = [F(0)] * n
    for i in reversed(range(n)):
        out[i] = (F(m[i][n]) - sum(m[i][j] * out[j] for j in range(i+1,n))) / m[i][i]
    return out


# ----------------------------------------------------------------------------
# primal witnesses
# ----------------------------------------------------------------------------

def physical_matrix(nn, psd, contacts):
    """Columns: scalar rays, block equal diag, block opposite diag, block off-diag, -contacts.
    A block [[a,w],[w,b]] contributes a*eq + b*opp + w*off."""
    return np.column_stack([nn.T, psd[:, 0, :].T, psd[:, 1, :].T, psd[:, 2, :].T, -contacts])
