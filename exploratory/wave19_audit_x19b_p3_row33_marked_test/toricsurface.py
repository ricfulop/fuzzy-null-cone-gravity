"""Audit X19B: restriction of ambient divisors to a two-dimensional orbit closure.

For a cone tau of a smooth complete fan with dim tau = n - 2, the orbit closure
V(tau) is a smooth complete toric surface whose fan lives in N / span(tau).
  * rays rho' with tau + rho' a cone (the star) give the surface divisors u_i;
    in cyclic order, u_{i-1} + u_{i+1} = b_i u_i gives u_i^2 = -b_i and
    u_i . u_{i+1} = 1, all other products 0;
  * a ray outside tau and outside the star restricts to 0;
  * a ray rho in tau restricts via a character m with <m, rho> = 1 and
    <m, rho''> = 0 for the other rays of tau:  D_rho = - sum <m, rho'> D_rho'.
This uses neither the Groebner ring nor any cone-reduction recursion.
"""
from fractions import Fraction
from itertools import combinations


def _solve(rows, rhs):
    """Exact solution of a square or overdetermined consistent system (Fractions)."""
    m = [[Fraction(v) for v in r] + [Fraction(b)] for r, b in zip(rows, rhs)]
    ncol = len(rows[0])
    piv_cols = []
    r = 0
    for c in range(ncol):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        m[r] = [v / m[r][c] for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv_cols.append(c)
        r += 1
    assert all(all(v == 0 for v in row[:-1]) <= (row[-1] == 0) for row in m)
    sol = [Fraction(0)] * ncol
    for i, c in enumerate(piv_cols):
        sol[c] = m[i][-1]
    return sol


def _dot(a, b):
    return sum(Fraction(x) * Fraction(y) for x, y in zip(a, b))


class OrbitSurface:
    def __init__(self, rays, cones, tau):
        self.rays = rays
        self.tau = tuple(tau)
        cone_sets = [frozenset(c) for c in cones]
        tau_set = frozenset(tau)
        assert any(tau_set <= c for c in cone_sets), "tau is not a cone"
        n = len(next(iter(rays.values())))
        assert len(tau) == n - 2
        self.star = sorted({r for c in cone_sets if tau_set <= c for r in c - tau_set})
        # adjacency in the star: rho, rho' adjacent iff tau + {rho, rho'} is a cone
        adj = {r: set() for r in self.star}
        for r1, r2 in combinations(self.star, 2):
            if any(tau_set | {r1, r2} <= c for c in cone_sets):
                adj[r1].add(r2)
                adj[r2].add(r1)
        assert all(len(v) == 2 for v in adj.values()), adj
        order = [self.star[0]]
        prev = None
        while len(order) < len(self.star):
            nxt = sorted(adj[order[-1]] - ({prev} if prev else set()))[0]
            prev = order[-1]
            order.append(nxt)
        assert order[0] in adj[order[-1]]
        self.cycle = order
        # quotient lattice coordinates: solve for a basis complement
        # project each star ray modulo span(tau): find characters m1, m2 vanishing on tau
        tau_vecs = [rays[t] for t in tau]
        self.characters = self._annihilator(tau_vecs, n)
        assert len(self.characters) == 2
        self.proj = {r: tuple(_dot(m, rays[r]) for m in self.characters) for r in self.star}
        # self-intersections from u_{i-1} + u_{i+1} = b_i u_i in N/span(tau)
        k = len(order)
        self.selfint = {}
        for i, r in enumerate(order):
            a, b = self.proj[order[i - 1]], self.proj[order[(i + 1) % k]]
            u = self.proj[r]
            s = (a[0] + b[0], a[1] + b[1])
            # s = bi * u (projected lattice is 2D and the cone is smooth)
            if u[0] != 0:
                bi = s[0] / u[0]
            else:
                bi = s[1] / u[1]
            assert (bi * u[0], bi * u[1]) == s, (r, u, s)
            self.selfint[r] = -bi
        self.order = order

    @staticmethod
    def _annihilator(vecs, n):
        """Integer basis-like vectors m with <m, v> = 0 for v in vecs (rational is fine)."""
        # Row-reduce vecs, pick free coordinates
        rows = [[Fraction(x) for x in v] for v in vecs]
        piv = []
        r = 0
        m = [row[:] for row in rows]
        for c in range(n):
            p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
            if p is None:
                continue
            m[r], m[p] = m[p], m[r]
            m[r] = [v / m[r][c] for v in m[r]]
            for i in range(len(m)):
                if i != r and m[i][c] != 0:
                    f = m[i][c]
                    m[i] = [a - f * b for a, b in zip(m[i], m[r])]
            piv.append(c)
            r += 1
        free = [c for c in range(n) if c not in piv]
        out = []
        for fcol in free:
            vec = [Fraction(0)] * n
            vec[fcol] = Fraction(1)
            for i, c in enumerate(piv):
                vec[c] = -m[i][fcol]
            out.append(vec)
        return out

    def pairing(self, r1, r2):
        if r1 == r2:
            return self.selfint[r1]
        i, j = self.order.index(r1), self.order.index(r2)
        k = len(self.order)
        return Fraction(1) if (i - j) % k in (1, k - 1) else Fraction(0)

    def restriction(self, rho):
        """Restriction of D_rho as a dict over star rays."""
        if rho in self.star:
            return {rho: Fraction(1)}
        if rho not in self.tau:
            return {}
        # character m with <m, rho> = 1, <m, other tau rays> = 0
        others = [t for t in self.tau if t != rho]
        rows = [self.rays[rho]] + [self.rays[t] for t in others]
        rhs = [1] + [0] * len(others)
        m = _solve(rows, rhs)
        assert _dot(m, self.rays[rho]) == 1 and all(_dot(m, self.rays[t]) == 0 for t in others)
        out = {}
        for r in self.star:
            c = -_dot(m, self.rays[r])
            if c:
                out[r] = c
        # rays outside tau and star restrict to zero, so they do not contribute
        return out

    def product(self, a, b):
        return sum(ca * cb * self.pairing(r1, r2) for r1, ca in a.items() for r2, cb in b.items())


def add(a, b, s=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v}


def scale(a, s):
    return {k: s * v for k, v in a.items() if s * v}
