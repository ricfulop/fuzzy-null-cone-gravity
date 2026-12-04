"""Audit X18A core: fourfold invariants, vertical lattice, symmetric flux space,
anomaly identities, unique three-family flux and the split-singlet witnesses.

Everything here is recomputed with the audit's own ring (ring.py) and linear
algebra (linalg.py).  Matter-surface classes are transcribed from
1807.01320 Table A.1 (v2, p. 20) and the 17A/X17A residuals, then *tested*
(two of them against toric complete intersections derived here).
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations_with_replacement as cwr

from fivefold import Model
from linalg import hnf_basis, lcm_den, nullspace, rank, rref, smith_diagonal, solve
from ring import add, lin, mul, one, scale

TABLE_A1 = {  # 1807.01320 v2 Table A.1 (first top), audit transcription
    "2_1": "-E1*F1 -E1*K +E1*S7 -E1*S9 +F1*W2 +K*W2 -S7*W2 +S9*W2 -W2*X -2*E1*Y +2*W2*Y",
    "2_2": "3*E1*K -E1*S7 -E1*S9 +F2*W2 -K*W2 +S9*W2 -W2*X +2*E1*Y",
    "3_1": "F2*F2 -F2*K +F2*S9 +F2*W2 -E1*W3 -F2*W3 +K*W3 -S9*W3 +W3*X",
    "3_2": "-E1*F1 +F2*F2 +F1*K +F2*K -F2*S7 +W3*Y",
    "3_3": "-2*F1*F2 -F2*F2 +F2*S7",
    "3_4": ("E1*F1 +2*F1*F2 +F2*F2 -2*F1*K -F2*K -F2*S9 +F1*W3 +2*K*W3 "
            "-S7*W3 +S9*W3 -W3*X +W3*Y"),
    "32": "E1*F0",
    "1m": ("-2*F1*F2 -F2*F2 +E1*K +3*F1*K +F2*K +2*K*K -E1*S7 -F1*S7 -3*K*S7 +S7*S7 "
           "+E1*S9 -F1*S9 +F2*S9 +2*K*S9 -S7*S9 -F1*W2 -K*W2 +S7*W2 -S9*W2 "
           "-4*K*X +2*S7*X +W2*X +2*E1*Y +2*K*Y +2*S9*Y -2*W2*Y -2*W3*Y -4*X*Y"),
    "1p_literal": ("-E1*F1 -2*F1*F2 -F2*F2 -2*E1*K +F1*K -3*F2*K +2*K*K -E1*S7 -F1*S7 "
                   "+2*K*S7 +E1*S9 -F1*S9 +F2*S9 -3*K*S9 -S7*S9 +S9*S9 +E1*W2 +F2*W2 "
                   "-K*W2 +2*E1*W3 +F1*W3 +2*F2*W3 -3*K*W3 +2*S9*W3 +2*K*X +2*S7*X "
                   "-W2*X -3*W3*X +2*E1*Y -4*K*Y +2*S9*Y +W3*Y -4*X*Y"),
}
MATTER = ("2_1", "2_2", "3_1", "3_2", "3_3", "3_4", "32", "1p", "1m")
TARGET = dict(zip(MATTER, (-3, 0, 3, 0, 3, 0, -3, 0, 3)))
# Table 3.1: U(1) charge, dimension, SU(3) cubic index sign, SU(3)/SU(2) Dynkin index
CHARGE = {"2_1": Fr(1, 2), "2_2": Fr(1, 2), "3_1": Fr(-2, 3), "3_2": Fr(2, 3), "3_3": Fr(1, 3),
          "3_4": Fr(1, 3), "32": Fr(-1, 6), "1p": Fr(-1), "1m": Fr(1)}
DIM = {"2_1": 2, "2_2": 2, "3_1": 3, "3_2": 3, "3_3": 3, "3_4": 3, "32": 6, "1p": 1, "1m": 1}


def parse(expr, sym):
    total = {}
    for term in expr.replace("-", " -").replace("+", " +").split():
        sign = -1 if term.startswith("-") else 1
        f = term.lstrip("+-").split("*")
        c = 1
        if f[0].isdigit():
            c = int(f.pop(0))
        total = add(total, scale(sign * c, mul(*(sym[x] for x in f))))
    return total


class Core:
    def __init__(self, w2=4, w3=6, index=410):
        self.m = Model(w2, w3, index)
        self.amb = self.m.amb
        self.names = self.m.fan.names
        self.K = self.amb.K
        self.pairs = list(cwr(self.names, 2))
        self.prod = {p: mul(lin({p[0]: 1}), lin({p[1]: 1})) for p in self.pairs}

    @lru_cache(maxsize=None)
    def q4(self, quad):
        return self.amb.integrate_X(mul(self.K, *(lin({n: 1}) for n in quad)))

    def pair_vec_Y(self, cls):
        """Pairings of a degree-2 class on Y with all 136 ray products."""
        out = []
        for a, b in self.pairs:
            tot = Fr(0)
            for mono, c in cls.items():
                assert len(mono) == 2
                tot += c * self.q4(tuple(sorted(mono + (a, b))))
            out.append(tot)
        return out

    def pair_vec_X(self, surf):
        """Pairings of a surface given by its degree-3 class in X."""
        out = []
        for a, b in self.pairs:
            out.append(self.amb.integrate_X(mul(surf, lin({a: 1}), lin({b: 1}))))
        return out

    def build_lattice(self):
        gram = [self.pair_vec_Y(self.prod[p]) for p in self.pairs]
        assert all(x.denominator == 1 for r in gram for x in r)
        self.gram = [[int(x) for x in r] for r in gram]
        _, piv = rref(self.gram)
        self.basis_idx = piv  # independent columns = independent products (symmetric)
        self.rank = len(piv)
        self.A = [[Fr(self.gram[i][j]) for j in piv] for i in piv]
        return self.rank

    def coords(self, vec136):
        """Coordinates g (in the chosen basis products) of the vertical class whose
        pairings with all products are vec136 (the vertical projection)."""
        rhs = [vec136[i] for i in self.basis_idx]
        g, _ = solve(self.A, rhs)
        return g

    def pair(self, g, vec136):
        return sum(gi * vec136[i] for gi, i in zip(g, self.basis_idx))

    def full_vec(self, g):
        """Pairings of the vertical class g with all 136 products."""
        return [sum(gi * self.gram[i][j] for gi, i in zip(g, self.basis_idx)) for j in range(len(self.pairs))]

    def symbols(self):
        m = self.m
        K = add(*(m.D(i) for i in range(9)))
        return dict(K=K, S7=K, S9=K, W2=m.D(m.w2), W3=m.D(m.w3), E1=lin({"e1": 1}),
                    E0=lin({"e0": 1}), F0=lin({"f0": 1}), F1=lin({"f1": 1}), F2=lin({"f2": 1}),
                    X=lin({"x": 1}), Y=lin({"y": 1}), T=lin({"t": 1}), S=lin({"s": 1}))

    def d_class(self, i):
        """Base class of d_i from (3.8) for S7 = S9 = Kbar, as a pulled-back linear class."""
        s = self.symbols()
        K, W2, W3 = s["K"], s["W2"], s["W3"]
        table = {1: add(K, scale(-1, W2)), 2: add(K, scale(-1, W2), scale(-1, W3)),
                 3: add(K, scale(-1, W2), scale(-2, W3)), 5: K, 6: K, 7: add(K, scale(-1, W3)),
                 8: K, 9: K, 10: add(K, scale(-1, W3))}
        return table[i]

    def matter(self):
        s = self.symbols()
        out = {k: parse(v, s) for k, v in TABLE_A1.items()}
        # 17A residual for S_1(1,+) as generalized in 18A; tested below
        a = add(self.d_class(1), s["E0"], scale(2, s["X"]))
        c = add(self.d_class(7), s["X"], s["T"])
        out["1p"] = add(mul(a, c), scale(-1, mul(s["Y"], a)), scale(-1, mul(s["S"], c)),
                        scale(-1, mul(s["T"], s["F0"])))
        return out

    def d_u1(self):
        s = self.symbols()
        h = Fr(1, 2)
        return add(s["X"], scale(-1, s["Y"]), scale(-h, s["E1"]), scale(Fr(-1, 3), s["F1"]),
                   scale(Fr(-2, 3), s["F2"]), scale(Fr(-1, 3), s["W3"]), scale(h, s["K"]),
                   scale(h, s["S7"]), scale(-h, s["S9"]))
