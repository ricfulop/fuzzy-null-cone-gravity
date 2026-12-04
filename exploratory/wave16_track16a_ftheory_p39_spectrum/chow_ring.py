"""Fast exact Chow ring of X5 = P39 x P_F11 in a Poincare-dual basis.

A*(B): degree 0 scalar, degree 1 coefficients in the Picard basis
(D1, D5, D6, D7, D8, D9, D10, D11), degree 2 represented faithfully by its
pairing vector against that basis (Poincare duality on the smooth projective
toric threefold), degree 3 by its integral.
A*(F): degree 0 scalar, degree 1 coefficients in (u, e1, e2, e3, e4),
degree 2 by its integral.
A class on X is a dict {(dB, dF): matrix dimB(dB) x dimF(dF)} of Fractions.
Only the (3, 2) block contributes to int_X.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product

import p39_base as pb
import toric_core as tc

DIMB = [1, 8, 8, 1]
DIMF = [1, 5, 1]
B_BASIS = [1, 5, 6, 7, 8, 9, 10, 11]
F_BASIS = ["u", "e1", "e2", "e3", "e4"]
# fiber divisor classes in the F_BASIS (from the two linear relations of the F11 fan)
F_CLASS = {
    "u": [1, 0, 0, 0, 0],
    "e1": [0, 1, 0, 0, 0],
    "e2": [0, 0, 1, 0, 0],
    "e3": [0, 0, 0, 1, 0],
    "e4": [0, 0, 0, 0, 1],
    "w": [1, 0, 1, 1, 1],      # D_w = D_u + D_e2 + D_e3 + D_e4
    "v": [1, 1, 0, -1, 2],     # D_v = D_u + D_e1 - D_e3 + 2 D_e4
}


def check_fiber_classes():
    """Verify the F_CLASS relations from the fan: sum_k <m, rho_k> D_k = 0."""
    names = tc.F11_NAMES
    for mm in ((1, 0), (0, 1)):
        tot = [0] * 5
        for k, nm in enumerate(names):
            c = tc.dot(mm, tc.F11_RAYS[k])
            for t in range(5):
                tot[t] += c * F_CLASS[nm][t]
        assert tot == [0] * 5
    return True


@lru_cache(None)
def TB():
    I = pb.intersections()
    T = [[[Fr(0)] * 8 for _ in range(8)] for _ in range(8)]
    for a in range(8):
        for b in range(8):
            for c in range(8):
                e = [0] * 11
                e[B_BASIS[a] - 1] += 1
                e[B_BASIS[b] - 1] += 1
                e[B_BASIS[c] - 1] += 1
                T[a][b][c] = I[tuple(e)]
    return T


@lru_cache(None)
def fiber_intersections():
    _, cones = tc.fiber_cones()
    return tc.top_intersections(tc.F11_RAYS, cones, 2)


@lru_cache(None)
def TF():
    I = fiber_intersections()
    idx = {n: k for k, n in enumerate(tc.F11_NAMES)}
    T = [[Fr(0)] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(5):
            e = [0] * 7
            e[idx[F_BASIS[a]]] += 1
            e[idx[F_BASIS[b]]] += 1
            T[a][b] = I[tuple(e)]
    return T


def zero_block(dB, dF):
    return [[Fr(0)] * DIMF[dF] for _ in range(DIMB[dB])]


class Cls:
    __slots__ = ("b",)

    def __init__(self, blocks=None):
        self.b = blocks or {}

    @staticmethod
    def const(c):
        return Cls({(0, 0): [[Fr(c)]]})

    @staticmethod
    def base_div(i, c=1):
        vec = pb.class_vector(i)
        return Cls({(1, 0): [[Fr(c * x)] for x in vec]})

    @staticmethod
    def fib_div(name, c=1):
        return Cls({(0, 1): [[Fr(c * x) for x in F_CLASS[name]]]})

    def __add__(self, other):
        out = {k: [row[:] for row in v] for k, v in self.b.items()}
        for k, v in other.b.items():
            if k not in out:
                out[k] = [row[:] for row in v]
            else:
                out[k] = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(out[k], v)]
        return Cls(out)

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, other):
        return self + (-other)

    def scale(self, c):
        c = Fr(c)
        return Cls({k: [[x * c for x in row] for row in v] for k, v in self.b.items()})

    def __rmul__(self, c):
        return self.scale(c)

    def __mul__(self, other):
        if not isinstance(other, Cls):
            return self.scale(other)
        out = {}
        for (b1, f1), M1 in self.b.items():
            for (b2, f2), M2 in other.b.items():
                b, f = b1 + b2, f1 + f2
                if b > 3 or f > 2:
                    continue
                M = mult_block(b1, f1, M1, b2, f2, M2)
                if (b, f) in out:
                    out[(b, f)] = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(out[(b, f)], M)]
                else:
                    out[(b, f)] = M
        return Cls(out)

    def integral_X(self):
        M = self.b.get((3, 2))
        return M[0][0] if M else Fr(0)


def _bprod(b1, x, b2, y):
    """Product of base components x (deg b1) and y (deg b2); returns component of deg b1+b2."""
    T = TB()
    if b1 == 0:
        return [x[0] * t for t in y]
    if b2 == 0:
        return [y[0] * t for t in x]
    if b1 == 1 and b2 == 1:
        return [sum(x[i] * y[j] * T[i][j][k] for i in range(8) if x[i] for j in range(8) if y[j])
                for k in range(8)]
    if b1 == 1 and b2 == 2:
        return [sum(x[i] * y[i] for i in range(8))]
    if b1 == 2 and b2 == 1:
        return [sum(x[i] * y[i] for i in range(8))]
    raise ValueError


def _fprod(f1, x, f2, y):
    T = TF()
    if f1 == 0:
        return [x[0] * t for t in y]
    if f2 == 0:
        return [y[0] * t for t in x]
    if f1 == 1 and f2 == 1:
        return [sum(x[i] * y[j] * T[i][j] for i in range(5) for j in range(5))]
    raise ValueError


@lru_cache(None)
def BP(b1, b2):
    tab = {}
    for i in range(DIMB[b1]):
        for k in range(DIMB[b2]):
            ei = [Fr(int(t == i)) for t in range(DIMB[b1])]
            ek = [Fr(int(t == k)) for t in range(DIMB[b2])]
            v = _bprod(b1, ei, b2, ek)
            nz = [(r, x) for r, x in enumerate(v) if x]
            if nz:
                tab[(i, k)] = nz
    return tab


@lru_cache(None)
def FP(f1, f2):
    tab = {}
    for j in range(DIMF[f1]):
        for l in range(DIMF[f2]):
            ej = [Fr(int(t == j)) for t in range(DIMF[f1])]
            el = [Fr(int(t == l)) for t in range(DIMF[f2])]
            v = _fprod(f1, ej, f2, el)
            nz = [(r, x) for r, x in enumerate(v) if x]
            if nz:
                tab[(j, l)] = nz
    return tab


def mult_block(b1, f1, M1, b2, f2, M2):
    b, f = b1 + b2, f1 + f2
    out = zero_block(b, f)
    bt = BP(b1, b2)
    ft = FP(f1, f2)
    nz1 = [(i, j, M1[i][j]) for i in range(DIMB[b1]) for j in range(DIMF[f1]) if M1[i][j]]
    nz2 = [(k, l, M2[k][l]) for k in range(DIMB[b2]) for l in range(DIMF[f2]) if M2[k][l]]
    for i, j, a1 in nz1:
        for k, l, a2 in nz2:
            bp = bt.get((i, k))
            if not bp:
                continue
            fp = ft.get((j, l))
            if not fp:
                continue
            c = a1 * a2
            for r, x in bp:
                for s_, y in fp:
                    out[r][s_] += c * x * y
    return out
