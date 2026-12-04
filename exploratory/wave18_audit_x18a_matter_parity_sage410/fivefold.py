"""Audit construction of the 18A ambient fivefold and its anticanonical monomials.

Independent rebuild (written for X18A).  The fiber top follows 1807.01320
Eqs. (3.7) and (3.9) for S7 = S9 = Kbar, where (3.3) makes the P1 x P1 bundle
trivial.  Star subdivisions (e0,t)->e1, (f0,y)->f1, (f1,t)->f2.  The
anticanonical lattice polytope is enumerated directly and decomposed by
fiber exponents, so the coefficient classes (3.8) and the factorization (3.7)
are *derived*, not assumed.
"""
from fractions import Fraction as Fr
from itertools import product

from ring import Ambient, Fan, load_base

FIBER = {"x": (1, 0), "t": (-1, 0), "y": (0, 1), "s": (0, -1)}
SUBDIV = (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2"))
# Paper (3.1) monomial for each b_i, as exponents of (x, t, y, s).
B_FIBER = {1: (2, 0, 2, 0), 2: (2, 0, 1, 1), 3: (2, 0, 0, 2), 5: (1, 1, 2, 0), 6: (1, 1, 1, 1),
           7: (1, 1, 0, 2), 8: (0, 2, 2, 0), 9: (0, 2, 1, 1), 10: (0, 2, 0, 2)}
# Paper (3.7): exceptional factors of b_i.
B_EXC = {1: {"e0": 1, "f1": 1}, 2: {"e0": 1, "f0": 1, "f1": 1}, 3: {"e0": 1, "f0": 2, "f1": 1},
         5: {"f1": 1, "f2": 1}, 6: {}, 7: {"f0": 1}, 8: {"e1": 1, "f1": 1, "f2": 2},
         9: {"e1": 1, "f2": 1}, 10: {"e1": 1, "f0": 1, "f2": 1}}


class Model:
    def __init__(self, w2=4, w3=6, index=410):
        rays3, cones3, self.row = load_base(index)
        self.w2, self.w3 = w2, w3
        self.base = Fan({f"b{i}": r for i, r in enumerate(rays3)},
                        [[f"b{i}" for i in c] for c in cones3])
        self.base.check()
        self.bname = ["e0" if i == w2 else "f0" if i == w3 else f"u{i}" for i in range(len(rays3))]
        rays = {n: (*v, 0, 0) for n, v in zip(self.bname, rays3)}
        for n, (a, b) in FIBER.items():
            rays[n] = (0, 0, 0, a, b)
        cones = [frozenset([self.bname[i] for i in c] + [p, q])
                 for c, p, q in product(cones3, ("x", "t"), ("y", "s"))]
        for a, b, n in SUBDIV:
            rays[n] = tuple(i + j for i, j in zip(rays[a], rays[b]))
            new = []
            for c in cones:
                if a in c and b in c:
                    new += [(c - {a}) | {n}, (c - {b}) | {n}]
                else:
                    new.append(c)
            cones = new
        self.fan = Fan(rays, cones)
        self.fan.check()
        self.amb = Ambient(self.fan)
        self.sr = self.fan.stanley_reisner()
        # pullback of base toric divisors
        self.pull = {}
        for i, n in enumerate(self.bname):
            self.pull[i] = ("e0", "e1") if i == w2 else ("f0", "f1", "f2") if i == w3 else (n,)

    # ---- classes ----
    def D(self, i):
        """Pullback of base toric divisor D_i (0-based KS index) as a linear class."""
        return {(n,): Fr(1) for n in self.pull[i]}

    def anticanonical_points(self, box=12):
        rays = self.fan.rays
        pts = []
        for m in product(range(-box, box + 1), repeat=3):
            for m4 in (-1, 0, 1):
                for m5 in (-1, 0, 1):
                    mm = (*m, m4, m5)
                    if all(sum(a * b for a, b in zip(mm, v)) >= -1 for v in rays.values()):
                        pts.append(mm)
        # the box must not be binding
        assert max(max(abs(c) for c in p[:3]) for p in pts) < box
        return pts

    def cox_exponents(self, m):
        return {n: sum(a * b for a, b in zip(m, v)) + 1 for n, v in self.fan.rays.items()}

    def coefficient_sections(self):
        """Group anticanonical monomials by the paper's b_i and return d_i base exponents."""
        out = {i: [] for i in B_FIBER}
        for m in self.anticanonical_points():
            e = self.cox_exponents(m)
            fib = (e["x"], e["t"], e["y"], e["s"])
            hits = [i for i, f in B_FIBER.items() if f == fib]
            assert len(hits) == 1, (m, fib)
            i = hits[0]
            # strip the paper's exceptional factor and read the base monomial
            rem = dict(e)
            for n, k in B_EXC[i].items():
                rem[n] -= k
            base = []
            for j in range(len(self.bname)):
                names = self.pull[j]
                ks = {rem[n] for n in names}
                assert len(ks) == 1, (i, j, {n: rem[n] for n in names})
                base.append(ks.pop())
            assert all(k >= 0 for k in base)
            out[i].append(tuple(base))
        return {i: sorted(v) for i, v in out.items()}
