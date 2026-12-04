"""Seven-dimensional row engine (passagemath-singular), used for the row-33 cheap pass.

PROVENANCE: build_fan and RowGeometry are copied from Audit X17A, commit 1ab4db9,
exploratory/wave17_audit_x17a_matter_parity_p3/engine.py (base P^3 with
coordinates u0..u3, both gauge divisors lifted non-torically by
Q2 = e0 e1 - z2 W2 and Q3 = f0 f1 f2 - z3 W3, fibre subdivisions
(e0,t)->e1, (f0,y)->f1, (f1,t)->f2).  The Chow class is chow43.Chow (itself
X17A's), and det_int / check_fan / stanley_reisner come from toric43.py
(X17A toric_fan.py).  The only Track 18B change is the chern() truncation,
written with chow43.chern_parts.
"""
from itertools import combinations, product

from chow43 import Chow, chern_parts
from toric43 import check_fan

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


class RowGeometry:
    """Complete intersection Y = {Q2 = Q3 = P = 0} for one Table 3.2 row."""

    def __init__(self, n2, n3, s7, s9, order=FIBRE_ORDER):
        self.row = (n2, n3, s7, s9)
        self.rays, self.cones = build_fan(n2, n3, s7, s9, order)
        check_fan(self.rays, self.cones)
        self.ch = Chow(self.rays, self.cones)
        v = self.ch.v
        self.v = v
        self.H = v["u3"]
        self.Q2 = v["e0"] + v["e1"]
        self.Q3 = v["f0"] + v["f1"] + v["f2"]
        self.K = sum(v.values())
        self.P = self.K - self.Q2 - self.Q3
        self.Ycls = self.ch.mul(self.Q2, self.Q3, self.P)
        self.divisors = [v[n] for n in self.ch.names]
        self.cY = chern_parts(self.ch, self.divisors, [self.Q2, self.Q3, self.P], 4)

    def onY(self, f):
        return self.ch.integrate(self.ch.mul(f, self.Ycls))
