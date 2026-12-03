"""Fivefold top over toric W2 and W3. The subdivision and Cox monomials
generalize X17A 1ab4db9 engine.py and ambient_twist.py to the stored KS fans.
"""
import json
from itertools import product
from math import prod
from pathlib import Path
from random import Random

from base import COEFF, degrees, fan, monomials, unit
from toric_fan import check_fan, stanley_reisner

HERE = Path(__file__).resolve().parent
MONOMIALS = {
    1: "x x y y e0 f1", 2: "x x s y e0 f0 f1", 3: "x x s s e0 f0 f0 f1",
    5: "x t y y f1 f2", 6: "x t s y", 7: "x t s s f0",
    8: "t t y y e1 f1 f2 f2", 9: "t t s y e1 f2", 10: "t t s s e1 f0 f2",
}
SUBDIVISIONS = (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2"))


def dump(path, data):
    (HERE / path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


class Geometry:
    def __init__(self, index, w2, w3, s7=None, s9=None):
        self.index = index
        self.stacks = (w2,w3)
        self.base = fan(index)
        self.s7 = (1,)*9 if s7 is None else s7
        self.s9 = (1,)*9 if s9 is None else s9
        self.classes = degrees(unit(w2),unit(w3),self.s7,self.s9)
        self.sections = {i: monomials(self.base.rays,self.classes[i],self.base.cones) for i in COEFF}
        self.bnames = tuple("e0" if j == w2 else "f0" if j == w3 else f"u{j}" for j in range(9))
        self.pulls = tuple(("e0","e1") if j == w2 else ("f0","f1","f2") if j == w3 else (n,)
                           for j,n in enumerate(self.bnames))
        self.rays = {n: (*v, 1-self.s9[i], 1-self.s7[i])
                     for i,(n,v) in enumerate(zip(self.bnames,self.base.rays, strict=True))}
        self.rays.update(x=(0,0,0,1,0),t=(0,0,0,-1,0),y=(0,0,0,0,1),s=(0,0,0,0,-1))
        cones = [frozenset([*(self.bnames[j] for j in c), a, b])
                 for c,a,b in product(self.base.cones,("x","t"),("y","s"))]
        for i,j,n in SUBDIVISIONS:
            self.rays[n] = tuple(a+b for a,b in zip(self.rays[i],self.rays[j],strict=True))
            cones = [d for c in cones for d in (
                ((c-{i})|{n}, (c-{j})|{n}) if {i,j} <= c else (c,))]
        self.cones = sorted(cones,key=lambda c:sorted(c))
        check_fan(self.rays, self.cones)
        self.sr = stanley_reisner(self.rays,self.cones)
        self.names = sorted(self.rays)
        # Compare each Cox exponent to the sum of toric divisors in Cl(X).
        from sympy import Matrix
        cone = sorted(cones[0])
        inverse = Matrix([self.rays[n] for n in cone]).inv()
        for i,elements in self.sections.items():
            for e in elements:
                names = self.term_names(i,e)
                diff = {n: names.count(n)-1 for n in self.names}
                m = inverse * Matrix([diff[n] for n in cone])
                assert all(sum(m[j]*self.rays[n][j] for j in range(5)) == diff[n]
                           for n in self.names)

    def term_names(self,i,e):
        return MONOMIALS[i].split() + [n for k,names in zip(e,self.pulls,strict=True)
                                       for n in names for _ in range(k)]

    def coefficients(self, seed=18):
        rand = Random(seed)
        return {i: {e:rand.choice(tuple(range(-67,0))+tuple(range(1,68))) for e in es}
                for i,es in self.sections.items()}

    def graph_coefficients(self, base_ray, seed=18):
        """d10=m+u_i L10, d9=-d8-w3 m+u_i L9 for X17A's x graph."""
        coeff = self.coefficients(seed)
        assert self.s7 == self.s9 == (1,)*9
        rand = Random(seed+100)
        w3 = self.stacks[1]

        def residual(k):
            return {e:rand.randrange(1,39) for e in self.sections[k] if e[base_ray]}

        m = coeff[10]
        d10 = dict(m)
        for powers,c in residual(10).items():
            d10[powers] += c
        d9 = {e:-c for e,c in coeff[8].items()}
        for e,c in m.items():
            ep = tuple(a+int(j==w3) for j,a in enumerate(e))
            d9[ep] -= c
        for e,c in residual(9).items():
            d9[e] += c
        assert all(set(d) <= set(self.sections[k]) for k,d in [(9,d9),(10,d10)])
        coeff.update({9:d9,10:d10})
        return coeff

    def data(self,coeff):
        return {"index": self.index,"W2_W3": self.stacks,"S7_base_coefficients":self.s7,
                "S9_base_coefficients":self.s9,"rays":self.rays,"cones":list(map(sorted,self.cones)),
                "SR":self.sr,"base_pullbacks":self.pulls,"fiber_monomials":MONOMIALS,
                "coefficient_bundle_representatives":self.classes,
                "coefficients":{i:[[list(e),c] for e,c in terms.items()] for i,terms in coeff.items()}}

    def polynomial(self,ring,generators,coeff):
        return sum(ring(c)*prod(generators.get(n,ring.one()) for n in self.term_names(i,e))
                   for i,terms in coeff.items() for e,c in terms.items())
