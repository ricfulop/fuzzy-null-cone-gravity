"""Audit X19B: the Y31 complete intersection inside the toric ambient.

Lifted rows (n3 != 1):  Q2 = e0 e1 - z W2(a,b,c,d),  Q3 = f0 f1 f2 - v W3(a,b,c,d),
                        P  = sum_i d_i(a,b,c,d) * monomial_i.
Toric-W3 rows (n3 = 1): Q2 = e0 e1 - z W2(w,a,b,c) with w = f0 f1 f2,
                        P  = sum_i d_i(w,a,b,c) * monomial_i.
The z and v exponents of each monomial are DERIVED here as the minimal ones that
make P homogeneous; a test compares them with the X18B snapshot.
"""
from fractions import Fraction
from itertools import combinations_with_replacement

from sage.all__sagemath_singular import QQ, matrix

from chowring import ChowRing
from paperdata import (A1, EXCEPTIONAL, FIBRE, TABLE_3_2, TARGET, coefficient_degrees,
                       d_u1, evaluate_class, flux_basis, symbol_classes)


def qq(a, b=1):
    return QQ(a) / QQ(b)


def to_fraction(v):
    v = QQ(v)
    return Fraction(int(v.numerator()), int(v.denominator()))


class Y31:
    def __init__(self, row):
        self.row = row
        self.C = C = ChowRing(row)
        self.lifted = C.lifted
        self.degrees = coefficient_degrees(row)
        D = C.D
        self.compensators = ["z", "v"] if self.lifted else ["z"]
        raw = {}
        for i in FIBRE:
            names = FIBRE[i].split() + EXCEPTIONAL[i].split()
            raw[i] = (names, self.degrees[i] * C.H + sum(D[k] for k in names))
        # minimal compensator exponents: classes differ only by Z and V multiples
        coeff = {}
        for i, (_, cls) in raw.items():
            coeff[i] = {k: cls.monomial_coefficient(C.R.gens()[C.basis_names.index(k)])
                        for k in C.basis_names}
        target = {k: max(coeff[i][k] for i in coeff) for k in self.compensators}
        self.monomials = {}
        for i, (names, cls) in raw.items():
            extra = []
            for k in self.compensators:
                e = target[k] - coeff[i][k]
                assert e >= 0 and e == int(e)
                extra += [k] * int(e)
            self.monomials[i] = names + extra
        classes = {self.degrees[i] * C.H + sum(D[k] for k in m) for i, m in self.monomials.items()}
        assert len(classes) == 1, "P not homogeneous"
        self.P = classes.pop()
        self.Q = [D["e0"] + D["e1"]] + ([D["f0"] + D["f1"] + D["f2"]] if self.lifted else [])
        # Q2, Q3 homogeneity
        n2, n3 = row[0], row[1]
        assert self.Q[0] == D["z"] + n2 * C.H
        if self.lifted:
            assert self.Q[1] == D["v"] + n3 * C.H
        else:
            assert D["f0"] + D["f1"] + D["f2"] == C.H  # w = f0 f1 f2 is a base coordinate
        self.normal = self.Q + [self.P]
        self.cy = C.reduce(C._prod(self.normal))
        chern = C.chern_total(list(D.values()), self.normal, 4)
        self.c1, self.c2, self.c3, self.c4 = chern[1:5]
        # c1(Y) = 0: c1 restricted to Y must vanish (c1 = -V on lifted rows; V.Q3 = 0)
        self.c1_restricts_to_zero = C.reduce(self.c1 * self.cy) == 0

    # integration on Y
    def iY(self, f):
        return self.C.integrate(f * self.cy)

    def chi(self):
        return self.iY(self.c4)


class Flux:
    """Three-family flux of Table 3.2 on a row, solved and published."""

    def __init__(self, model, two1="2_1", onep="literal"):
        self.m = m = model
        C = m.C
        self.sym = sym = symbol_classes(C)
        self.names, self.products = self._products()
        self.gram = matrix(QQ, [[m.iY(p * q) for q in self.products] for p in self.products])
        self.rank_L = self.gram.rank()
        surf = {k: evaluate_class(A1[k if k != "2_1" else two1], sym) for k in TARGET}
        if onep != "literal":
            surf["1p"] = surf["1p"] + onep
        self.surf = surf
        conds = [C.H * C.div(b) for b in C.basis6] + [surf[k] for k in TARGET]
        rhs = [0] * len(C.basis6) + [TARGET[k] for k in TARGET]
        A = matrix(QQ, [[m.iY(c * p) for p in self.products] for c in conds])
        self.cond_rank = A.rank()
        sol = A.solve_right(matrix(QQ, rhs).transpose())
        assert A * sol == matrix(QQ, rhs).transpose()
        self.G = sum(sol[i, 0] * self.products[i] for i in range(len(self.products)))
        n2, n3, s7, s9 = m.row
        gcl = {"g32": C.H * (s7 + s9 - n3), "g34": C.H * (12 + s9 - s7)}
        basis = flux_basis(sym, surf, gcl, q=qq) + [d_u1(sym, q=qq) * C.H]
        self.flux_basis = basis

    def _products(self):
        C = self.m.C
        names = list(combinations_with_replacement(C.basis6, 2))
        return names, [C.div(i) * C.div(j) for i, j in names]

    def published(self, vector):
        return sum(QQ(v.numerator) / QQ(v.denominator) * b for v, b in zip(vector, self.flux_basis))

    def pair_vector(self, cls):
        return [self.m.iY(cls * p) for p in self.products]

    def same_in_L(self, a, b):
        return all(x == 0 for x in self.pair_vector(a - b))


def table_vector(row):
    return TABLE_3_2[row][0]
