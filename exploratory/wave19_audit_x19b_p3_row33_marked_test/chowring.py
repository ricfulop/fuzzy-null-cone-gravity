"""Audit X19B: rational Chow ring of the smooth toric ambient by Groebner bases.

Third independent integration method in this program.
  * Audit X18B used torus fixed-point localization.
  * Track 19B used a recursive square-free cone reduction.
  * This file presents A*(X)_Q = Q[D_rho] / (I_SR + I_lin), eliminates the linear
    relations by choosing a divisor basis, computes one Groebner basis of the
    Stanley-Reisner ideal in that basis (Singular, via passagemath), and
    normalizes the top degree with a maximal cone: int prod_{rho in sigma} D_rho = 1.
"""
from fractions import Fraction
from itertools import combinations_with_replacement

from sage.all__sagemath_singular import QQ, PolynomialRing, matrix

from toricfan import build_fan, faces, fan_checks, linear_relations, minimal_nonfaces


class ChowRing:
    def __init__(self, row):
        self.row = row
        self.rays, self.cones = build_fan(row)
        self.checks = fan_checks(self.rays, self.cones)
        assert self.checks["unimodular"] and self.checks["every_facet_in_two_cones"]
        self.dim = self.checks["dimension"]
        self.lifted = row[1] != 1
        self.sr = minimal_nonfaces(self.rays, self.cones)
        self.faceset = faces(self.cones)
        names = sorted(self.rays)
        # divisor basis: the rays not solved for by the linear relations
        if self.lifted:
            solved = {"a": 0, "b": 1, "c": 2, "e0": 3, "f0": 4, "t": 5, "s": 6}
        else:
            solved = {"f0": 0, "a": 1, "b": 2, "e0": 3, "t": 4, "s": 5}
        self.basis_names = [k for k in names if k not in solved]
        assert len(self.basis_names) == len(names) - self.dim
        self.R = PolynomialRing(QQ, self.basis_names, order="degrevlex")
        gens = dict(zip(self.basis_names, self.R.gens()))
        rel = linear_relations(self.rays)
        # Solve rel[j] = 0 for the designated ray of each coordinate j.
        # Unknown rays are solved in an order that keeps everything linear.
        D = dict(gens)
        remaining = dict(solved)
        while remaining:
            progress = False
            for k, j in list(remaining.items()):
                r = rel[j]
                others = [m for m in r if m != k]
                if all(m in D for m in others):
                    assert r[k] in (1, -1)
                    D[k] = -sum(QQ(r[m]) * D[m] for m in others) / QQ(r[k])
                    del remaining[k]
                    progress = True
            assert progress, remaining
        self.D = {k: self.R(D[k]) for k in names}
        for r in rel:
            assert sum(QQ(c) * self.D[k] for k, c in r.items()) == 0
        self.I = self.R.ideal([self._prod([self.D[k] for k in m]) for m in self.sr])
        self.gb = self.I.groebner_basis()
        top_cone = self.cones[0]
        self.vol = self.reduce(self._prod([self.D[k] for k in top_cone]))
        assert self.vol != 0 and len(self.vol.monomials()) == 1
        self.top_monomial = self.vol.monomials()[0]
        self.vol_coeff = self.vol.monomial_coefficient(self.top_monomial)
        self.H = self.D["d"] if self.lifted else self.D["c"]
        assert all(self.D[k] == self.H for k in (("a", "b", "c") if self.lifted else ("a", "b")))
        self.basis6 = ("H", "x", "y", "e1", "f1", "f2")

    @staticmethod
    def _prod(items):
        out = 1
        for v in items:
            out = out * v
        return out

    def reduce(self, f):
        f = self.R(f)
        # drop degrees above the dimension before reduction
        f = sum((c * m for c, m in zip(f.coefficients(), f.monomials()) if m.degree() <= self.dim), self.R(0))
        return f.reduce(self.gb)

    def integrate(self, f):
        """Degree of the top-degree part of f on the ambient."""
        f = self.R(f)
        top = sum((c * m for c, m in zip(f.coefficients(), f.monomials()) if m.degree() == self.dim), self.R(0))
        if top == 0:
            return Fraction(0)
        nf = top.reduce(self.gb)
        if nf == 0:
            return Fraction(0)
        assert nf.monomials() == [self.top_monomial], nf
        q = nf.monomial_coefficient(self.top_monomial) / self.vol_coeff
        return Fraction(int(q.numerator()), int(q.denominator()))

    def all_cones_degree_one(self):
        return all(self.integrate(self._prod([self.D[k] for k in c])) == 1 for c in self.cones)

    def div(self, name):
        if name == "H":
            return self.H
        return self.D[name]

    def chern_total(self, tangent, normal, degree):
        """Truncated c(T)/c(N) as a list of graded pieces in R."""
        c = [self.R(1)] + [self.R(0)] * degree
        for t in tangent:
            for k in range(degree, 0, -1):
                c[k] = self.reduce(c[k] + t * c[k - 1])
        for nrm in normal:
            for k in range(1, degree + 1):
                c[k] = self.reduce(c[k] - nrm * c[k - 1])
        return c

    def is_face(self, names):
        return frozenset(names) in self.faceset


def products(chow, basis=None):
    basis = basis or chow.basis6
    names = list(combinations_with_replacement(basis, 2))
    return names, [chow.div(i) * chow.div(j) for i, j in names]


def to_matrix(rows):
    return matrix(QQ, rows)
