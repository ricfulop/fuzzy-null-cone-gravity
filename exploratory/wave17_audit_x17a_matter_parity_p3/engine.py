"""Independent toric engine for audit X17A (runs under passagemath-singular).

Construction (written for this audit, not copied from Track 17A):
  * Base P^3 with homogeneous coordinates u0..u3 (u3 carries the twists).
  * Two quadric-type lifts realise BOTH gauge divisors non-torically:
        Q2 = e0*e1 - z2*W2(u),      Q3 = f0*f1*f2 - z3*W3(u),
    so a single code path serves every Table 3.2 row, including the rows with
    a quadric or cubic SU(3) divisor.  Track 17A used a 6-dimensional ambient
    in which W3 is the coordinate plane w; for the (2,1,5,2) row the present
    7-dimensional ambient gives an independent realisation of the same family.
  * Fibre P^1 x P^1 twisted by eq. (3.3)/(3.9) of arXiv:1807.01320,
    subdivided along (e0,t)->e1, (f0,y)->f1, (f1,t)->f2 (top of Section 3.2).
  * Chow ring of the ambient: Groebner basis over QQ of the Stanley-Reisner
    ideal plus the linear relations, integrals by normal form.  This differs
    from 17A's fixed-point localisation and recursive Chow reduction.
"""
from itertools import combinations, product

from sage.all__sagemath_singular import QQ, PolynomialRing

from toric_fan import check_fan, det_int, stanley_reisner  # noqa: F401  (re-exported)

FIBRE_ORDER = (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2"))


def build_fan(n2, n3, s7, s9, order=FIBRE_ORDER):
    """Rays and maximal cones of the 7-dimensional ambient for row (n2,n3,s7,s9)."""
    def unit(k):
        return tuple(int(i == k) for i in range(7))

    def neg(v):
        return tuple(-a for a in v)

    rays = {
        "u0": unit(0), "u1": unit(1), "u2": unit(2),
        "u3": (-1, -1, -1, -n2, -n3, 4 - s9, 4 - s7),
        "e0": unit(3), "z2": neg(unit(3)),
        "f0": unit(4), "z3": neg(unit(4)),
        "x": unit(5), "t": neg(unit(5)),
        "y": unit(6), "s": neg(unit(6)),
    }
    cones = [frozenset((*b, p, q, r, w)) for b, p, q, r, w in product(
        combinations(("u0", "u1", "u2", "u3"), 3), ("e0", "z2"), ("f0", "z3"),
        ("x", "t"), ("y", "s"))]
    for i, j, new in order:
        rays[new] = tuple(a + b for a, b in zip(rays[i], rays[j]))
        nxt = []
        for c in cones:
            if i in c and j in c:
                nxt.append((c - {i}) | {new})
                nxt.append((c - {j}) | {new})
            else:
                nxt.append(c)
        cones = nxt
    return rays, sorted(cones, key=lambda c: tuple(sorted(c)))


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


class RowGeometry:
    """Complete intersection Y = {Q2 = Q3 = P = 0} for one Table 3.2 row."""

    def __init__(self, n2, n3, s7, s9, order=FIBRE_ORDER):
        self.row = (n2, n3, s7, s9)
        self.rays, self.cones = build_fan(n2, n3, s7, s9, order)
        check_fan(self.rays, self.cones)
        self.ch = Chow(self.rays, self.cones)
        v = self.ch.v
        self.H = v["u3"]
        self.Q2 = v["e0"] + v["e1"]
        self.Q3 = v["f0"] + v["f1"] + v["f2"]
        self.K = sum(v.values())
        self.P = self.K - self.Q2 - self.Q3
        self.Ycls = self.ch.mul(self.Q2, self.Q3, self.P)
        self._c = None

    def onY(self, f):
        return self.ch.integrate(self.ch.mul(f, self.Ycls))

    def chern(self):
        """Homogeneous pieces c0..c4 of c(TY) = prod(1+D)/((1+Q2)(1+Q3)(1+P))."""
        if self._c is not None:
            return self._c
        ch = self.ch

        def trunc_mul(a, b):
            out = [0] * 5
            for i in range(5):
                for j in range(5 - i):
                    if a[i] != 0 and b[j] != 0:
                        out[i + j] = ch.nf(out[i + j] + ch.mul(a[i], b[j]))
            return out

        total = [ch.R.one(), 0, 0, 0, 0]
        for n in ch.names:
            total = trunc_mul(total, [ch.R.one(), ch.v[n], 0, 0, 0])
        for d in (self.Q2, self.Q3, self.P):
            inv = [ch.R.one()] + [ch.mul(*([-d] * k)) for k in range(1, 5)]
            total = trunc_mul(total, inv)
        assert total[1] == 0 or self.onY(ch.mul(total[1], self.H, self.H, self.H)) == 0
        self._c = total
        return total
