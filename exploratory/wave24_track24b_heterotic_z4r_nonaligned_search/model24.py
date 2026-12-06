"""Named spectrum and hidden invariant polynomials in the fixed weight basis."""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "x23f"))
import exact as X
import spectrum as S
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

W = (2, 2, 2, 0, 0, 0, 0, 0, 0)
MULT = (1, 1, 1, 2, 2, 2, 2, 2, 2)
HIGGS = ([f"hb{i}" for i in range(1, 7)], [f"h{i}" for i in range(1, 7)])
TRIPLETS = ([f"deltab{i}" for i in range(1, 4)], [f"delta{i}" for i in range(1, 4)])


def add(vectors, size):
    return tuple(sum(column) for column in zip(*vectors)) if vectors else (0,) * size


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def phase4(e, geo):
    return sum(x * y * m for x, y, m in zip(e, geo, MULT)) % 4


def discrete_parts(kind):
    return tuple(e for e in product(range(4), range(4), range(4), *([range(2)] * 6))
                 if (sum(e[:3]) % 4 == 1 if kind == "R" else sum(e[:3]) % 2 == 0))


@dataclass(frozen=True)
class Invariant:
    names: tuple
    q: tuple
    geo: tuple
    slots: tuple


class Model:
    def __init__(self):
        self.data = S.build()
        self.fields = fields = self.data["fields"]
        self.geo = {n: S.geo(f) for n, f in fields.items()}
        rows, scale = X.to_int_matrix([f["pab"] for f in fields.values()] + [self.data["T"]])
        # Primitive for the projected characters of all reconstructed multiplets.
        lattice = hermite_normal_form(Matrix(rows[:-1]).T)
        pivots = lattice.T.rref()[1]
        basis_minor = lattice[list(pivots), :]
        inverse = basis_minor.inv()

        def coordinates(row):
            col = inverse * Matrix([row[i] for i in pivots])
            assert list(lattice * col) == row and all(x.q == 1 for x in col)
            return tuple(map(int, col))

        self.basis = [[F(int(x), scale) for x in row] for row in lattice.T.tolist()]
        self.q = {n: coordinates(row) for n, row in zip(fields, rows)}
        self.trace = coordinates(rows[-1])
        self.rhs = tuple(-x for x in self.trace)
        self.n = len(self.trace)
        self.candidates = tuple(n for n, f in fields.items()
                                if f["rep"][:2] == ("1", "1") and dot(f["pab"], S.YVEC) == 0)
        self.blocks = (("x", 3), ("y", 2), ("z", 2))
        self.block = {}
        self.weights = {}
        for prefix, size in self.blocks:
            reference = fields[prefix + "1"]
            labels = sorted(tuple(x - a for x, a in zip(w, reference["pab"])) for w in reference["weights"])
            assert len(labels) == size
            for name in self.candidates:
                if not name.startswith(prefix):
                    continue
                sign = -1 if name.startswith("xb") else 1
                self.block[name] = (prefix, sign)
                charges = {tuple(sign * (x - a) for x, a in zip(w, fields[name]["pab"])): w
                           for w in fields[name]["weights"]}
                assert set(labels) == charges.keys()
                self.weights[name] = tuple(charges[label] for label in labels)

        singles = [(n,) for n in self.candidates if n not in self.block]
        fundamentals = sorted(n for n in self.block if self.block[n] == ("x", 1))
        duals = sorted(n for n in self.block if self.block[n] == ("x", -1))
        names = singles + list(product(fundamentals, duals))
        names += list(combinations(fundamentals, 3)) + list(combinations(duals, 3))
        for prefix in ("y", "z"):
            names += list(combinations(sorted(n for n in self.block if self.block[n][0] == prefix), 2))
        self.invariants = tuple(self.invariant(members) for members in names)
        assert self.n == 9 and len(self.invariants) == 112
        assert all(len(fields[n]["weights"]) == 1 for (n,) in singles)
        # The external bilinears are hidden singlets and can be contracted in the visible factors.
        assert all(fields[n]["rep"][2:] == ("1", "1", "1")
                   for block in (HIGGS, TRIPLETS) for side in block for n in side)

    def invariant(self, names):
        d = len(names)
        if d == 1:
            slots = ((0,),)
        elif names[0].startswith("x") and d == 2:
            slots = ((0, 0), (1, 1), (2, 2))
        else:
            from itertools import permutations
            slots = tuple(permutations(range(d)))
        return Invariant(names, add([self.q[n] for n in names], self.n),
                         add([self.geo[n] for n in names], 9), slots)

    def phase_constraint(self, pair):
        a, b = pair
        return add([self.q[a], self.q[b]], self.n), tuple(
            x + y - z for x, y, z in zip(self.geo[a], self.geo[b], W))
