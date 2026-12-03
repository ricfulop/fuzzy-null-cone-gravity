"""Independent toric intersection engine for Audit X18A (pure Python, exact).

Written for this audit; no code is imported or copied from Track 18A.
The base fan is read as data from 17B (33e9d78, results/hit_bases.json).

Top intersection numbers of the smooth complete toric fivefold are computed
by the linear-relation recursion: a repeated divisor D_r inside a cone sigma
is replaced using the character m dual to r in sigma.  This is a third
method, distinct from 18A's Groebner Chow ring and its fixed-point
localization.  Classes on Y are polynomials in the ray divisors and are
integrated as int_X (sum_r D_r) * a.
"""
import json
import random
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent


def det(m):
    """Exact determinant (Bareiss)."""
    m = [list(map(int, r)) for r in m]
    n = len(m)
    sign, prev = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if m[i][k]), None)
            if sw is None:
                return 0
            m[k], m[sw] = m[sw], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def inverse_int(m):
    """Inverse of a unimodular integer matrix (Fraction Gauss-Jordan, checked integral)."""
    n = len(m)
    a = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [x / piv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    inv = [row[n:] for row in a]
    assert all(x.denominator == 1 for row in inv for x in row)
    return [[int(x) for x in row] for row in inv]


def load_base(index=410):
    rows = json.loads((HERE / "inputs/hit_bases_17b.json").read_text())
    row = next(r for r in rows if r["polytope_index_sage"] == index)
    rays = [tuple(p) for p in row["points"]]
    cones = [tuple(c) for c in row["cones"]]
    return rays, cones, row


class Fan:
    """Smooth complete fan with named rays."""

    def __init__(self, rays, cones):
        self.rays = dict(rays)
        self.names = sorted(self.rays)
        self.cones = [frozenset(c) for c in cones]
        self.dim = len(next(iter(self.rays.values())))
        self.faces = set()
        for c in self.cones:
            for k in range(len(c) + 1):
                self.faces.update(frozenset(s) for s in combinations(sorted(c), k))
        self._dual = {}
        for c in self.cones:
            names = sorted(c)
            inv = inverse_int([list(self.rays[n]) for n in names])
            # rows of inv^T: m_i with <m_i, v_j> = delta_ij
            for i, n in enumerate(names):
                self._dual[(c, n)] = tuple(inv[k][i] for k in range(self.dim))

    def check(self, samples=400, seed=7):
        for c in self.cones:
            assert abs(det([self.rays[n] for n in sorted(c)])) == 1, c
        walls = {}
        for c in self.cones:
            for r in c:
                walls.setdefault(c - {r}, []).append(r)
        for wall, opp in walls.items():
            assert len(opp) == 2, (sorted(wall), opp)
            base = [self.rays[n] for n in sorted(wall)]
            assert det(base + [self.rays[opp[0]]]) * det(base + [self.rays[opp[1]]]) < 0
        # completeness: generic integer vectors lie in exactly one cone
        rnd = random.Random(seed)
        for _ in range(samples):
            v = [rnd.randint(-10**6, 10**6) for _ in range(self.dim)]
            hits = 0
            for c in self.cones:
                names = sorted(c)
                coeff = [sum(self._dual[(c, n)][k] * v[k] for k in range(self.dim)) for n in names]
                if all(t > 0 for t in coeff):
                    hits += 1
            assert hits == 1, (v, hits)
        return True

    def stanley_reisner(self):
        gens = []
        for k in range(2, self.dim + 2):
            for sub in combinations(self.names, k):
                s = frozenset(sub)
                if s in self.faces or any(g <= s for g in gens):
                    continue
                if all(frozenset(t) in self.faces for t in combinations(sub, k - 1)):
                    gens.append(s)
        return sorted(tuple(sorted(g)) for g in gens)

    def cone_containing(self, support):
        for c in self.cones:
            if support <= c:
                return c
        return None

    @lru_cache(maxsize=None)
    def intnum(self, mono):
        """int_X prod D over the sorted tuple mono (length = dim)."""
        support = frozenset(mono)
        if support not in self.faces:
            return Fr(0)
        if len(support) == self.dim:
            return Fr(1)
        rep = next(n for n in mono if mono.count(n) > 1)
        sigma = self.cone_containing(support)
        m = self._dual[(sigma, rep)]
        rest = list(mono)
        rest.remove(rep)
        total = Fr(0)
        for n in self.names:
            if n in sigma:
                continue
            a = sum(mk * vk for mk, vk in zip(m, self.rays[n]))
            if a:
                new = tuple(sorted(rest + [n]))
                if frozenset(new) in self.faces:
                    total -= a * self.intnum(new)
        return total


# ---- polynomial classes: dict {sorted tuple of names: Fraction} ----

def P(*terms):
    out = {}
    for coeff, mono in terms:
        key = tuple(sorted(mono))
        out[key] = out.get(key, 0) + Fr(coeff)
    return {k: v for k, v in out.items() if v}


def lin(d):
    """Linear class from {name: coeff}."""
    return {(n,): Fr(c) for n, c in d.items() if c}


def add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def scale(c, p):
    return {k: Fr(c) * v for k, v in p.items() if c and v}


def mul(*ps):
    out = {(): Fr(1)}
    for p in ps:
        new = {}
        for k1, v1 in out.items():
            for k2, v2 in p.items():
                k = tuple(sorted(k1 + k2))
                new[k] = new.get(k, 0) + v1 * v2
        out = {k: v for k, v in new.items() if v}
    return out


def one():
    return {(): Fr(1)}


def elementary(names, k):
    return {tuple(sorted(c)): Fr(1) for c in combinations(names, k)}


class Ambient:
    def __init__(self, fan):
        self.fan = fan
        self.K = lin({n: 1 for n in fan.names})

    def integrate_X(self, p):
        tot = Fr(0)
        for mono, c in p.items():
            if len(mono) != self.fan.dim:
                assert False, ("degree", mono)
            tot += c * self.fan.intnum(mono)
        return tot

    def on_Y(self, *ps):
        return self.integrate_X(mul(self.K, *ps))

    def chern_Y(self):
        names = self.fan.names
        e = [elementary(names, k) for k in range(5)]
        K = self.K
        c2 = e[2]  # e2 - K e1 + K^2 with e1 = K
        c3 = add(e[3], scale(-1, mul(K, e[2])))
        c4 = add(e[4], scale(-1, mul(K, e[3])), mul(K, K, e[2]))
        # sanity: c2 = e2 - K*e1 + K^2 exactly
        alt = add(e[2], scale(-1, mul(K, e[1])), mul(K, K))
        assert alt == c2
        return {2: c2, 3: c3, 4: c4}
