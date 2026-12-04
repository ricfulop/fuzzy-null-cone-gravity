"""Chow-ring engine for row (3, 1, 5, 1) in 17A's six-dimensional fan (passagemath-singular).

PROVENANCE: the class Chow is copied from Audit X17A, commit 1ab4db9,
exploratory/wave17_audit_x17a_matter_parity_p3/engine.py (Groebner basis of the
Stanley-Reisner ideal plus the linear relations over QQ; integrals by normal
form).  The fan is toric43.build_fan (17A's cones, X17A's twist ray).

Y = {Q = P = 0} in the smooth toric sixfold X, with [Q] = E0 + E1 and
[P] = -K_X - [Q].  For a class f of degree 4 on X restricted to Y,
int_Y f = int_X f Q P.  A surface S in Y is entered through its pushforward
class [S]_X (degree 4 on X) and its normal data; then S.(D D') = int_X [S]_X D D'.
"""
from sage.all__sagemath_singular import QQ, PolynomialRing

import toric43


class Chow:
    """Chow ring of a smooth complete toric variety via a Groebner basis over QQ."""

    def __init__(self, rays, cones):
        self.names = sorted(rays)
        self.rays = rays
        self.cones = cones
        self.dim = len(next(iter(rays.values())))
        self.R = PolynomialRing(QQ, self.names, order="degrevlex")
        self.v = dict(zip(self.names, self.R.gens()))
        sr = toric43.stanley_reisner(rays, cones)
        self.sr = sr
        lin = [sum(rays[n][k] * self.v[n] for n in self.names) for k in range(self.dim)]
        gens = [self.R.prod(self.v[n] for n in g) for g in sr] + lin
        self.G = self.R.ideal(gens).groebner_basis()
        top = self.R.prod(self.v[n] for n in sorted(cones[0]))
        nf = top.reduce(self.G)
        assert len(nf.monomials()) == 1
        self.top_mono = nf.monomials()[0]
        self.top_coeff = nf.monomial_coefficient(self.top_mono)
        for c in cones[1:]:
            assert self.integrate(self.R.prod(self.v[n] for n in c)) == 1

    def nf(self, f):
        return self.R(f).reduce(self.G)

    def mul(self, *fs):
        out = self.R.one()
        for f in fs:
            out = self.nf(out * f)
        return out

    def integrate(self, f):
        g = self.nf(f)
        if g == 0:
            return QQ(0)
        assert g.monomials() == [self.top_mono], g
        return g.monomial_coefficient(self.top_mono) / self.top_coeff


def truncate(ch, f, deg):
    parts = [ch.R.zero() for _ in range(deg + 1)]
    for c, m in zip(f.coefficients(), f.monomials()):
        d = m.degree()
        if d <= deg:
            parts[d] += c * m
    return parts


def inverse_series(ch, a, deg):
    out, term = ch.R.one(), ch.R.one()
    for _ in range(deg):
        term = ch.mul(term, -a)
        out += term
    return out


def chern_parts(ch, numer, denoms, deg):
    """Homogeneous parts of prod(1 + numer) / prod(1 + denoms) up to degree deg."""
    # The ideal is homogeneous, so normal forms stay homogeneous and the
    # truncation after each factor is exact.
    tot = ch.R.one()
    for r in numer:
        tot = sum(truncate(ch, ch.mul(tot, 1 + r), deg))
    for a in denoms:
        tot = sum(truncate(ch, ch.mul(tot, inverse_series(ch, a, deg)), deg))
    return truncate(ch, tot, deg)


class Row43:
    """The fourfold Y and its divisor-product lattice."""

    def __init__(self, cones=None):
        self.rays, base_cones = toric43.build_fan()
        self.cones = [frozenset(c) for c in (base_cones if cones is None else cones)]
        self.ch = Chow(self.rays, self.cones)
        v = self.ch.v
        self.v = v
        self.H = v["a"]
        self.Q = v["e0"] + v["e1"]
        self.K = sum(v[n] for n in self.ch.names)
        self.P = self.K - self.Q
        self.Ycls = self.ch.mul(self.Q, self.P)
        self.divisors = [v[n] for n in self.ch.names]
        self.cY = chern_parts(self.ch, self.divisors, [self.Q, self.P], 4)
        self.basis_names = ("H", "x", "y", "e1", "f1", "f2")
        self.basis = {"H": self.H, "x": v["x"], "y": v["y"], "e1": v["e1"],
                      "f1": v["f1"], "f2": v["f2"]}
        names = self.basis_names
        self.product_names = [(names[i], names[j]) for i in range(6) for j in range(i, 6)]
        self.prods = [self.ch.mul(self.basis[a], self.basis[b]) for a, b in self.product_names]

    def onY(self, f):
        return self.ch.integrate(self.ch.mul(f, self.Ycls))

    def vec(self, f):
        """Pairing vector of a degree-2 class f restricted to Y with the 21 products."""
        return [self.onY(self.ch.mul(f, p)) for p in self.prods]

    def svec(self, S):
        """Pairing vector of a surface with pushforward class S (degree 4 on X)."""
        return [self.ch.integrate(self.ch.mul(S, p)) for p in self.prods]
