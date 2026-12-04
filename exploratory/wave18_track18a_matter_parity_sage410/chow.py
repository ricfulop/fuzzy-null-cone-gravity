"""Chow reducer copied from clean 1ab4db9,
exploratory/wave17_audit_x17a_matter_parity_p3/engine.py."""
from sage.all__sagemath_singular import QQ, PolynomialRing
from toric_fan import stanley_reisner

class Chow:
    """Chow ring of a smooth complete toric variety via a Groebner basis over QQ."""

    def __init__(self, rays, cones):
        self.names = sorted(rays)
        self.rays = rays
        self.cones = cones
        self.dim = len(next(iter(rays.values())))
        self.R = PolynomialRing(QQ, self.names, order="degrevlex")
        self.v = dict(zip(self.names, self.R.gens()))
        sr = stanley_reisner(rays, cones)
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

    def lin(self, coeffs):
        return sum(QQ(c) * self.v[n] for n, c in coeffs.items())
