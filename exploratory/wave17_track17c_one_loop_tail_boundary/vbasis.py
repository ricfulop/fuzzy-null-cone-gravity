"""Exact rational basis of the tail-summable separator subspace V(2, 2, 4) (Track 17C, Task 1).

A separator y in R^38 (16C layout b2[0:9] f2[9:18] b3[18:27] mixed[27:36] cf3[36] cf5[37]) lies
in V(o_b2, o_f2, o_mix) when

  * y_cf3 = y_cf5 = 0;
  * the b2 smearing has Chebyshev degree <= 4 and Phi_b3 = -p^4 Phi_b2 (b3 = -T(p^4) * b2),
    which removes every unsmeared reference term P_J(z0) and every bare contact;
  * each family polynomial c(u) = sum_k c_k T_k(u), u = 2p/p_max - 1, vanishes to the stated
    order at u0 = 2 p_min/p_max - 1 (p_min = 1/100, p_max = 199/200, u0 = -195/199).

Everything here is exact (fractions.Fraction). The basis is the reduced-row-echelon nullspace
basis of each family's vanishing conditions, so columns have small rational entries.
"""
from __future__ import annotations

from fractions import Fraction as F

P_MIN = F(1, 100)
P_MAX = F(199, 200)
U0 = 2 * P_MIN / P_MAX - 1
R = 8
W = R + 1


def cheb_power(k):
    """Power-basis coefficients (in u) of T_k(u), exact integers."""
    a, b = [1], [0, 1]
    if k == 0:
        return a
    for _ in range(k - 1):
        c = [0] + [2 * v for v in b]
        for i, v in enumerate(a):
            c[i] -= v
        a, b = b, c
    return b


def poly_deriv_at(coeffs, m, u):
    """m-th derivative of the power-basis polynomial at u (exact)."""
    c = list(coeffs)
    for _ in range(m):
        c = [i * c[i] for i in range(1, len(c))]
    return sum((F(v) * u ** i for i, v in enumerate(c)), F(0))


def vanishing_rows(k_max, order, u0=U0):
    return [[poly_deriv_at(cheb_power(k), m, u0) for k in range(k_max + 1)] for m in range(order)]


def nullspace(rows, n):
    """Exact nullspace basis of the matrix `rows` (list of lists of Fractions) with n columns."""
    A = [list(r) for r in rows]
    piv_cols, r = [], 0
    for col in range(n):
        p = next((i for i in range(r, len(A)) if A[i][col] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][col]
        A[r] = [v * inv for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][col] != 0:
                f = A[i][col]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv_cols.append(col)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(n) if c not in piv_cols]
    basis = []
    for fcol in free:
        v = [F(0)] * n
        v[fcol] = F(1)
        for i, pc in enumerate(piv_cols):
            v[pc] = -A[i][fcol]
        basis.append(v)
    return basis


def cheb_mul(a, b):
    """Exact product of two Chebyshev series: T_m T_n = (T_{m+n} + T_{|m-n|}) / 2."""
    out = [F(0)] * (len(a) + len(b) - 1)
    for m, x in enumerate(a):
        for n, y in enumerate(b):
            if x and y:
                out[m + n] += F(x) * y / 2
                out[abs(m - n)] += F(x) * y / 2
    return out


def power_to_cheb(c):
    """Exact Chebyshev coefficients of the power-basis polynomial c(u)."""
    out = [F(0)] * len(c)
    upow = [F(1)]  # u^k in Chebyshev basis
    for k, v in enumerate(c):
        for i, t in enumerate(upow):
            out[i] += F(v) * t
        upow = cheb_mul(upow, [F(0), F(1)]) if k + 1 < len(c) else upow
    return out


def p4_cheb():
    """p^4 = (p_max/2)^4 (1 + u)^4 in the T_k(u) basis (exact)."""
    s = (P_MAX / 2) ** 4
    return [s * v for v in power_to_cheb([1, 4, 6, 4, 1])]


def basis(order_b2=2, order_f2=2, order_mix=4):
    """Return (columns, labels): exact 38-vectors spanning V(order_b2, order_f2, order_mix)."""
    cols, labels = [], []
    kb = R - 4
    p4 = p4_cheb()
    for i, c in enumerate(nullspace(vanishing_rows(kb, order_b2), kb + 1)):
        y = [F(0)] * (4 * W + 2)
        y[0:kb + 1] = c
        prod = cheb_mul(c, p4)
        assert len(prod) <= W
        for k, v in enumerate(prod):
            y[2 * W + k] = -v
        cols.append(y); labels.append(f"b2b3_{i}")
    for i, c in enumerate(nullspace(vanishing_rows(R, order_f2), R + 1)):
        y = [F(0)] * (4 * W + 2); y[W:2 * W] = c
        cols.append(y); labels.append(f"f2_{i}")
    for i, c in enumerate(nullspace(vanishing_rows(R, order_mix), R + 1)):
        y = [F(0)] * (4 * W + 2); y[3 * W:4 * W] = c
        cols.append(y); labels.append(f"mix_{i}")
    return cols, labels


def in_V(y, order_b2=2, order_f2=2, order_mix=4):
    """Exact membership test of a 38-vector of Fractions in V(order_b2, order_f2, order_mix)."""
    y = [F(v) for v in y]
    if y[36] or y[37] or any(y[5:W]):
        return False
    b3 = [-v for v in cheb_mul(y[0:5], p4_cheb())] + [F(0)] * W
    if any(y[2 * W + k] != b3[k] for k in range(W)):
        return False
    for fam, order, k_max in ((y[0:5], order_b2, 4), (y[W:2 * W], order_f2, R), (y[3 * W:4 * W], order_mix, R)):
        for row in vanishing_rows(k_max, order):
            if sum((a * b for a, b in zip(row, fam)), F(0)):
                return False
    return True


if __name__ == "__main__":
    cols, labels = basis()
    print(len(cols), labels)
    assert all(in_V(c) for c in cols)
