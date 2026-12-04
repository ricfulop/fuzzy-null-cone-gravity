"""Independent toric engine for the audit of Track 23C (auditor code, written from scratch).

Everything here is exact (integers and Fractions) except the linear programs that only
bound the lattice-point boxes used in line-bundle cohomology; the boxes are then
enumerated exactly, so an LP rounding error can only enlarge a box, never drop a point.

Method choices deliberately differ from 23C:
* top intersections on the ambient space use the recursive cone-substitution rule
  (Fulton, Sec. 5.2) instead of solving the global Stanley-Reisner linear system;
* line-bundle cohomology uses the full-subcomplex formula
  H^p(O(D))_m = reduced H^{p-1}(K_{N(m)}) for simplicial complete fans
  (Cox-Little-Schenck, Thm. 9.1.3), with exact lattice-point counts.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import math

import numpy as np
from scipy.optimize import linprog


class ToricSpace:
    """Smooth complete toric variety given by a GLSM weight matrix Q = [I | A] and an SR ideal."""

    def __init__(self, weights, sr_ideal):
        self.Q = [list(map(int, row)) for row in weights]
        self.r = len(self.Q)
        self.n = len(self.Q[0])
        self.dim = self.n - self.r
        for a in range(self.r):
            assert self.Q[a][:self.r] == [int(a == b) for b in range(self.r)], "need Q = [I | A]"
        # Gale dual rays: v_a = -A[a], v_{r+j} = e_j.
        self.rays = []
        for a in range(self.r):
            self.rays.append(tuple(-self.Q[a][self.r + j] for j in range(self.dim)))
        for j in range(self.dim):
            self.rays.append(tuple(int(j == k) for k in range(self.dim)))
        self.sr = [frozenset(i - 1 for i in gen) for gen in sr_ideal]
        self.max_cones = [frozenset(c) for c in combinations(range(self.n), self.dim)
                          if self.is_cone(c)]
        self._dual = {}

    # ----- fan combinatorics -------------------------------------------------
    def is_cone(self, subset):
        s = frozenset(subset)
        return not any(gen <= s for gen in self.sr)

    def class_of(self, coeffs):
        """Divisor class (in Z^r) of sum_i coeffs[i] D_i."""
        return tuple(sum(self.Q[a][i] * coeffs[i] for i in range(self.n)) for a in range(self.r))

    def det(self, cone):
        return round(np.linalg.det(np.array([self.rays[i] for i in sorted(cone)], dtype=float)))

    def dual_basis(self, cone):
        """Integral dual basis m_i (i in cone) with <m_i, v_j> = delta_ij, for a unimodular cone."""
        key = frozenset(cone)
        if key not in self._dual:
            idx = sorted(key)
            mat = [[Fraction(self.rays[i][k]) for k in range(self.dim)] for i in idx]
            inv = _inverse(mat)  # rows of mat are rays; m_i = column i of inv
            out = {}
            for col, i in enumerate(idx):
                m = tuple(inv[k][col] for k in range(self.dim))
                assert all(x.denominator == 1 for x in m)
                out[i] = tuple(int(x) for x in m)
            self._dual[key] = out
        return self._dual[key]

    def pair(self, m, i):
        return sum(m[k] * self.rays[i][k] for k in range(self.dim))

    def check_fan(self, n_random=64, seed=7):
        """Unimodularity, two-sided walls and degree one at random generic points."""
        dets = [abs(self.det(c)) for c in self.max_cones]
        walls = {}
        for c in self.max_cones:
            for i in c:
                walls.setdefault(c - {i}, []).append((c, i))
        two_sided = True
        for wall, owners in walls.items():
            if len(owners) != 2:
                two_sided = False
                continue
            (c1, i1), (c2, i2) = owners
            m = self.dual_basis(c1)[i1]  # vanishes on the wall, positive on v_i1
            if not (self.pair(m, i1) > 0 > self.pair(m, i2)):
                two_sided = False
        rng = np.random.default_rng(seed)
        degrees = []
        for _ in range(n_random):
            p = rng.integers(-10**6, 10**6, size=self.dim)
            count = 0
            for c in self.max_cones:
                lam = [sum(self.dual_basis(c)[i][k] * int(p[k]) for k in range(self.dim)) for i in c]
                if all(x > 0 for x in lam):
                    count += 1
            degrees.append(count)
        return {"n_max_cones": len(self.max_cones), "all_unimodular": all(d == 1 for d in dets),
                "n_walls": len(walls), "walls_two_sided": two_sided,
                "random_point_degrees": sorted(set(degrees))}

    def mori_generators(self):
        """Intersection vectors (D_rho . C_wall)_rho for all torus-invariant curves."""
        curves = set()
        walls = {}
        for c in self.max_cones:
            for i in c:
                walls.setdefault(c - {i}, []).append((c, i))
        for wall, owners in walls.items():
            (c1, i1), (c2, i2) = owners
            # relation v_i1 + v_i2 + sum_{k in wall} b_k v_k = 0
            vec = [0] * self.n
            vec[i1] = 1
            vec[i2] = 1
            target = [self.rays[i1][k] + self.rays[i2][k] for k in range(self.dim)]
            m = self.dual_basis(c1)
            for k in wall:
                vec[k] = -sum(m[k][a] * target[a] for a in range(self.dim))
            assert all(sum(vec[j] * self.rays[j][a] for j in range(self.n)) == 0 for a in range(self.dim))
            curves.add(tuple(vec))
        return sorted(curves)

    def curve_class_pairing(self, curve):
        """Linear form on divisor classes q in Z^r induced by a curve (via D_a, a < r, basis)."""
        # D_rho = sum_a Q[a][rho] D_a, and D_a . C = curve[a] for a < r only if we use the
        # representative sum_a q_a D_a; this is valid because the pairing is class-level.
        return tuple(curve[a] for a in range(self.r))

    # ----- intersection ring ---------------------------------------------------
    @lru_cache(maxsize=None)
    def top(self, exps, depth=0):
        """Exact integral over the toric variety of prod_i D_i^{exps[i]} (degree = dim)."""
        assert sum(exps) == self.dim and depth < 200
        support = [i for i, e in enumerate(exps) if e > 0]
        if not self.is_cone(support):
            return 0
        if all(e <= 1 for e in exps):
            return 1
        tau = next(c for c in self.max_cones if set(support) <= c)
        i = next(k for k, e in enumerate(exps) if e >= 2)
        m = self.dual_basis(tau)[i]
        total = 0
        for k in range(self.n):
            if k in tau:
                continue
            c = self.pair(m, k)
            if c:
                new = list(exps)
                new[i] -= 1
                new[k] += 1
                total -= c * self.top(tuple(new), depth + 1)
        return total

    def integrate(self, poly):
        total = Fraction(0)
        for exps, coeff in poly.items():
            if sum(exps) == self.dim:
                total += coeff * self.top(exps)
        return total

    # ----- line-bundle cohomology ---------------------------------------------
    @lru_cache(maxsize=None)
    def _reduced_betti(self, subset):
        """Reduced rational Betti numbers of the full subcomplex of the fan on `subset`."""
        verts = sorted(subset)
        if not verts:
            return {-1: 1}
        faces = {}
        for size in range(1, self.dim + 1):
            faces[size] = [f for f in combinations(verts, size) if self.is_cone(f)]
        faces[0] = [()]
        ranks = {}
        for size in range(1, self.dim + 1):
            rows = faces[size - 1]
            cols = faces[size]
            if not rows or not cols:
                ranks[size] = 0
                continue
            index = {f: j for j, f in enumerate(rows)}
            mat = np.zeros((len(rows), len(cols)))
            for j, f in enumerate(cols):
                for pos in range(len(f)):
                    face = f[:pos] + f[pos + 1:]
                    mat[index[face], j] = (-1) ** pos
            ranks[size] = int(np.linalg.matrix_rank(mat))
        betti = {}
        for size in range(0, self.dim + 1):
            # reduced chain complex: C_{size-1} = faces of `size` vertices (dimension size-1)
            dim_c = len(faces[size])
            rank_out = ranks.get(size, 0)  # boundary from size to size-1
            rank_in = ranks.get(size + 1, 0)
            b = dim_c - rank_out - rank_in
            if b:
                betti[size - 1] = b
        return betti

    def cohomology_subsets(self):
        out = []
        for k in range(self.n + 1):
            for subset in combinations(range(self.n), k):
                b = self._reduced_betti(frozenset(subset))
                if b:
                    out.append((frozenset(subset), b))
        return out

    def _count_points(self, a, subset):
        """#{m in Z^dim : <m,v_rho> <= -a_rho-1 (rho in subset), >= -a_rho otherwise}."""
        A_ub, b_ub = [], []
        for rho in range(self.n):
            v = self.rays[rho]
            if rho in subset:
                A_ub.append(list(v))
                b_ub.append(-a[rho] - 1)
            else:
                A_ub.append([-x for x in v])
                b_ub.append(a[rho])
        lo, hi = [], []
        for k in range(self.dim):
            bounds = []
            for sign in (1, -1):
                c = [0] * self.dim
                c[k] = sign
                res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * self.dim, method="highs")
                if res.status == 2:
                    return 0
                if res.status == 3:
                    raise ValueError("unbounded cohomology region")
                assert res.status == 0
                bounds.append(sign * res.fun)
            lo.append(math.floor(bounds[0] - 1e-6) - 1)
            hi.append(math.ceil(bounds[1] + 1e-6) + 1)
        axes = [np.arange(l, h + 1) for l, h in zip(lo, hi)]
        size = int(np.prod([len(x) for x in axes]))
        assert size <= 5 * 10**7, "box too large"
        grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, self.dim)
        V = np.array(self.rays, dtype=np.int64).T
        pairing = grid @ V
        ok = np.ones(len(grid), dtype=bool)
        for rho in range(self.n):
            if rho in subset:
                ok &= pairing[:, rho] <= -a[rho] - 1
            else:
                ok &= pairing[:, rho] >= -a[rho]
        return int(ok.sum())

    def line_bundle_cohomology(self, q):
        """h^p(O(D)) for the class q, p = 0..dim, with representative D = sum_a q_a D_a."""
        a = list(q) + [0] * (self.n - self.r)
        h = [0] * (self.dim + 1)
        for subset, betti in self._subsets_cached():
            weight = self._count_points(tuple(a), subset)
            if weight:
                for deg, b in betti.items():
                    h[deg + 1] += b * weight
        return h

    def _subsets_cached(self):
        if not hasattr(self, "_subsets"):
            self._subsets = self.cohomology_subsets()
        return self._subsets

    def monomials(self, q):
        A = self.Q
        free = self.n - self.r
        out = []
        ranges = []
        for j in range(free):
            col = [A[a][self.r + j] for a in range(self.r)]
            limit = min((q[a] // col[a]) for a in range(self.r) if col[a] > 0)
            ranges.append(range(0, max(limit, 0) + 1))
        for exps in _product(ranges):
            first = [q[a] - sum(A[a][self.r + j] * exps[j] for j in range(free)) for a in range(self.r)]
            if all(x >= 0 for x in first):
                out.append(tuple(first) + tuple(exps))
        return out


def _product(ranges):
    if not ranges:
        yield ()
        return
    for x in ranges[0]:
        for rest in _product(ranges[1:]):
            yield (x,) + rest


def _inverse(mat):
    n = len(mat)
    aug = [list(row) + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        aug[col] = [x / p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


# ----- polynomials in the toric divisors D_1..D_n ----------------------------------
class Poly(dict):
    """Sparse polynomial in D_1..D_n: {exponent tuple: Fraction}."""

    @classmethod
    def linear(cls, n, coeffs):
        p = cls()
        for i, c in enumerate(coeffs):
            if c:
                e = [0] * n
                e[i] = 1
                p[tuple(e)] = Fraction(c)
        return p

    @classmethod
    def const(cls, n, c):
        p = cls()
        if c:
            p[(0,) * n] = Fraction(c)
        return p

    def __add__(self, other):
        out = Poly(self)
        for k, v in other.items():
            out[k] = out.get(k, 0) + v
            if out[k] == 0:
                del out[k]
        return out

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def scale(self, c):
        return Poly({k: v * c for k, v in self.items() if v * c != 0})

    def __mul__(self, other):
        out = Poly()
        for k1, v1 in self.items():
            for k2, v2 in other.items():
                k = tuple(x + y for x, y in zip(k1, k2))
                out[k] = out.get(k, 0) + v1 * v2
        return Poly({k: v for k, v in out.items() if v != 0})

    def __pow__(self, e):
        n = len(next(iter(self))) if self else 0
        out = Poly.const(n, 1)
        for _ in range(e):
            out = out * self
        return out

    def truncate(self, max_degree):
        return Poly({k: v for k, v in self.items() if sum(k) <= max_degree})

    def degree_part(self, d):
        return Poly({k: v for k, v in self.items() if sum(k) == d})


def exp_series(x, n, max_degree):
    """exp(x) truncated at max_degree for a linear Poly x."""
    out = Poly.const(n, 1)
    term = Poly.const(n, 1)
    for k in range(1, max_degree + 1):
        term = (term * x).scale(Fraction(1, k)).truncate(max_degree)
        out = out + term
    return out


def les_quotient(hA, hB):
    """h(C) for 0 -> A -> B -> C -> 0 when every map H^p(A) -> H^p(B) is forced to vanish."""
    n = len(hA)
    for p in range(n):
        if hA[p] and hB[p]:
            return None
    return [hB[p] + (hA[p + 1] if p + 1 < n else 0) for p in range(n)]


def les_kernel(hB, hC):
    """h(A) for 0 -> A -> B -> C -> 0 when every map H^p(B) -> H^p(C) is forced to vanish."""
    n = len(hB)
    for p in range(n):
        if hB[p] and hC[p]:
            return None
    return [hB[p] + (hC[p - 1] if p >= 1 else 0) for p in range(n)]
