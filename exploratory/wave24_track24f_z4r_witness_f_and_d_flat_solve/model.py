"""Construct the charged holomorphic system from frozen spectrum and lift data."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ORDERS = (4, 4, 4, 2, 2, 2, 2, 2, 2)
W = (0,) * 16 + (2, 2, 2, 0, 0, 0, 0, 0, 0)
ZERO = (0,) * len(W)


def read(path):
    return json.loads((ROOT / path).read_text())


def write(path, obj):
    (ROOT / path).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def char(a):
    return tuple(a[:16]) + tuple(x % m for x, m in zip(a[16:], ORDERS, strict=True))


def block(name):
    return next((p for p in ("xb", "x", "y", "z")
                 if name.startswith(p) and name[len(p):].isdigit()), "")


def phases(discrete, weights, lift):
    geometric = sum(Fraction(e * q, m) for e, q, m in
                    zip(lift["e"], discrete, ORDERS, strict=True))
    return [(dot(map(Fraction, lift["cartan_lift"]), w) + geometric) % 1 for w in weights]


def permutations_with_sign(n):
    for p in permutations(range(n)):
        yield p, (-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))


@cache
def contractions(core):
    n = len(core)
    if n == 1:
        return [((0,), 1)]
    if n == 2 and block(core[0]) == "x":
        return [((i, i), 1) for i in range(3)]
    return list(permutations_with_sign(n))


class Model:
    def __init__(self):
        self.spectrum = data = read("inputs/spectrum.json")
        self.witness = read("inputs/witness.json")
        self.fields = data["fields"]
        self.weights = {k: [tuple(map(Fraction, w)) for w in f["weights"]]
                        for k, f in self.fields.items()}
        self.pab = {k: tuple(map(Fraction, f["pab"])) for k, f in self.fields.items()}
        self.flavor = {k: f["geo"] for k, f in self.fields.items()}
        self.trace = tuple(map(Fraction, data["trace"]))
        self.y = tuple(map(Fraction, data["Y"]))
        self.singlets = [k for k, f in self.fields.items() if f["rep"][:2] == ["1", "1"]
                         and dot(self.pab[k], self.y) == 0]
        self.lift = {p: {n: phases(self.flavor[n], self.weights[n], self.witness[p])
                         for n in self.fields} for p in ("parity", "odd")}
        self.r0 = self.direction_list(0)
        self.r2 = self.direction_list(Fraction(1, 2))
        self.names = sorted({n for n, _ in self.r0})
        self.full = {(n, i) for n, i in self.r0}
        self.linear = {(n, i) for n, i in self.r2}
        self.by_name = dict(self.r0)
        self.by_name.update(x4=1, x5=2)
        self.representative = {(n, i) for n, i in self.by_name.items()}
        self.kept_f = [name for name, _ in self.r2 if name not in ("y1", "y2")]
        self.source_cores = [g for g in self.generators() if self.on_chart(g, linear=True)]
        self.active = [g for g in self.generators() if self.on_chart(g)]
        assert len(self.active) == 27
        assert len(self.r0) == 28 and len(self.r2) == 18
        assert len(self.by_name) == 26 and len(self.kept_f) == 16
        assert {n for n, _ in self.r0} == set(self.witness["Dflat"]["directions"])
        self.chars = [self.character(g) for g in self.active]

    def direction_list(self, value):
        return [(n, i) for n in self.singlets if block(n) != "z"
                for i, p in enumerate(self.lift["parity"][n])
                if p == 0 and self.lift["odd"][n][i] == value]

    def generators(self):
        groups = {p: [n for n in self.singlets if block(n) == p]
                  for p in ("", "x", "xb", "y", "z")}
        return ([(n,) for n in groups[""]] + list(product(groups["x"], groups["xb"])) +
                [g for p in ("x", "xb") for g in combinations(groups[p], 3)] +
                [g for p in ("y", "z") for g in combinations(groups[p], 2)])

    def character(self, names):
        continuous = [sum(self.pab[n][i] for n in names) * 12 for i in range(16)]
        assert all(t.denominator == 1 for t in continuous)
        discrete = [sum(self.flavor[n][i] for n in names) for i in range(9)]
        return char(tuple(map(int, continuous)) + tuple(discrete))

    def on_chart(self, g, linear=False):
        terms = []
        for slots, sign in contractions(g):
            components = tuple(zip(g, slots))
            others = [c for c in components if c not in self.representative]
            if not linear and not others:
                terms.append((None, g, sign))
            if linear and len(others) == 1 and others[0] in self.linear:
                name = others[0][0]
                terms.append((name, tuple(n for n in g if n != name), sign))
        return terms

    def monomials(self, core, dressing):
        factors = tuple(n for k in dressing for n in self.active[k])
        orientation = prod(self.on_chart(self.active[k])[0][2] for k in dressing)
        return [(fid, Counter(members + factors), sg * orientation)
                for fid, members, sg in self.on_chart(core, linear=True)]

    def charge_check(self, core, dressing):
        factors = tuple(n for idx in dressing for n in self.active[idx])
        assert self.character(core + factors) == W

    def verify_witness_moment(self):
        coeff = {n: Fraction(c) for n, c in self.witness["Dflat"]["norms_squared"].items()}
        aligned = [self.weights[n][self.by_name[n]] for n in self.names]
        # The two aligned plane vectors have equal norms, and their rotation changes no moment.
        assert coeff["x4"] == coeff["x5"]
        d = [a + dot(row, [coeff[n] for n in self.names])
             for a, row in zip(self.trace, zip(*aligned), strict=True)]
        assert not any(d)
        return aligned
