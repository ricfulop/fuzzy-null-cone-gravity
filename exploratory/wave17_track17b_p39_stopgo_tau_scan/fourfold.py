"""F11 (QSM) fourfold Y over an arbitrary smooth toric base B: exact intersection
theory on the product ambient X5 = B x F11 by fixed-point localization, the toric
divisor-product lattice L, and the QSM three-family flux.

Method provenance: the localization / lattice pattern of the Wave 16 audit X16A
flux.py (commit 6a4e603), rewritten here for an arbitrary base fan.  The QSM
flux is X16A's expression G4 = 5/6 * matter flux + 1/6 * Kbar * Shioda
(equal to (B.7)/18 of arXiv:2102.10115; the printed (B.6) has a sign typo).
All arithmetic is exact (Fractions; FLINT for integer HNF/SNF).
"""
from __future__ import annotations

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import gcd, prod

import flint

FIBRE = dict(u=(1, 1), v=(0, -1), w=(-1, 0), e1=(0, 1), e2=(1, 0), e3=(1, -1), e4=(1, 2))
CYCLE = ('e2', 'u', 'e4', 'e1', 'w', 'v', 'e3')
FIBRE_CONES = tuple(zip(CYCLE, CYCLE[1:] + CYCLE[:1]))


def _inv(cols):
    n = len(cols)
    M = [[Q(cols[j][i]) for j in range(n)] + [Q(int(i == k)) for k in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]
        M[c] = [x * iv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def localization(rays, cones, weight):
    out = []
    for cone in cones:
        inv = _inv([rays[i] for i in cone])
        coords = [sum(inv[r][k] * weight[k] for k in range(len(weight))) for r in range(len(cone))]
        if not all(c.denominator == 1 and c != 0 for c in coords):
            return None
        coords = [int(c) for c in coords]
        out.append((dict(zip(cone, coords)), prod(coords)))
    return out


class Fourfold:
    def __init__(self, base_rays, base_cones):
        """base_rays: list of Z^3 vectors (divisors named 1..n); base_cones: 0-based triples."""
        self.n = len(base_rays)
        self.base = {i + 1: tuple(r) for i, r in enumerate(base_rays)}
        self.base_cones = tuple(tuple(i + 1 for i in c) for c in base_cones)
        self.names = tuple(range(1, self.n + 1)) + tuple(FIBRE)
        for wgt in ((13, 37, 101), (17, 41, 103), (19, 53, 107), (23, 59, 113)):
            fb = localization(self.base, self.base_cones, wgt)
            if fb is not None:
                break
        assert fb is not None
        self.fixed_b = fb
        self.fixed_f = localization(FIBRE, FIBRE_CONES, (11, 29))
        self.top_base = lru_cache(None)(self._top_base)
        self.top_fibre = lru_cache(None)(self._top_fibre)
        self.on_y = lru_cache(None)(self._on_y)
        self.K = {(i,): Q(1) for i in range(1, self.n + 1)}
        self.products = tuple(combinations_with_replacement(self.names, 2))

    # integration ----------------------------------------------------------------
    def monomial(self, *names):
        return tuple(sorted(names, key=self.names.index))

    def _top_base(self, m):
        if len(m) != 3:
            return Q(0)
        return sum(Q(prod(w.get(i, 0) for i in m), e) for w, e in self.fixed_b)

    def _top_fibre(self, m):
        if len(m) != 2:
            return Q(0)
        return sum(Q(prod(w.get(i, 0) for i in m), e) for w, e in self.fixed_f)

    def ambient(self, m):
        return self.top_base(tuple(i for i in m if isinstance(i, int))) * \
            self.top_fibre(tuple(i for i in m if isinstance(i, str)))

    def _on_y(self, m):
        return sum(self.ambient(self.monomial(*m, i)) for i in self.names)

    # polynomial algebra ---------------------------------------------------------
    @staticmethod
    def divisor(name):
        return {(name,): Q(1)}

    @staticmethod
    def scale(a, k):
        return {m: k * c for m, c in a.items() if k * c}

    @staticmethod
    def add(*args):
        out = {}
        for a in args:
            for m, c in a.items():
                out[m] = out.get(m, 0) + c
        return {m: c for m, c in out.items() if c}

    def mul(self, a, b):
        out = {}
        for m, c in a.items():
            for n_, d in b.items():
                key = self.monomial(*m, *n_)
                out[key] = out.get(key, 0) + c * d
        return {m: c for m, c in out.items() if c}

    def integrate(self, a, integration):
        return sum(c * integration(m) for m, c in a.items())

    # QSM flux ---------------------------------------------------------------------
    def flux_classes(self):
        d = self.divisor
        add, scale, mul, K = self.add, self.scale, self.mul, self.K
        u, v, w, e1, e2, e3, e4 = (d(n) for n in FIBRE)
        parts = add(scale(e1, Q(1, 2)), scale(e2, Q(1, 3)), scale(u, Q(2, 3)))
        shioda = add(e4, scale(v, -1), scale(K, -1), parts)
        matter_flux = add(mul(e4, add(e4, K)), mul(K, parts))
        g = add(scale(matter_flux, Q(5, 6)), scale(mul(K, shioda), Q(1, 6)))
        c2 = {m: Q(1) for m in combinations(self.names, 2)}
        x = add(g, scale(c2, Q(1, 2)))
        p1, q1 = add(w, K), add(v, K, e3)
        surfaces = {
            'Q': mul(add(K, scale(e1, -1)), e4),
            'L/H': add(mul(add(K, scale(e1, -1)), p1), scale(mul(K, v), -1)),
            'u': mul(add(K, scale(v, -1)), e3),
            'd': add(mul(K, add(q1, scale(e3, -1))), mul(e2, e3), scale(mul(add(scale(e2, 2), u), q1), -1)),
            'e': mul(v, add(K, scale(w, -1))),
        }
        return g, c2, x, shioda, surfaces

    def euler(self):
        names = self.names
        add, scale, mul = self.add, self.scale, self.mul
        A = {(i,): Q(1) for i in names}
        el = lambda k: {m: Q(1) for m in combinations(names, k)}
        c2 = el(2)
        c4 = add(el(4), scale(mul(el(3), A), -1), mul(c2, mul(A, A)))
        return self.integrate(c4, self.on_y)

    # lattice ----------------------------------------------------------------------
    def pair_vec(self, a, prods=None):
        prods = self.products if prods is None else prods
        return [self.integrate(self.mul({self.monomial(*m): Q(1)}, a), self.on_y) for m in prods]

    @property
    def lattice(self):
        if hasattr(self, "_lat"):
            return self._lat
        P = self.products
        G = [[self.on_y(self.monomial(*a, *b)) for b in P] for a in P]
        assert all(x.denominator == 1 for row in G for x in row)
        G = [[int(x) for x in row] for row in G]
        Gm = flint.fmpq_mat(len(G), len(G), [flint.fmpq(x) for row in G for x in row])
        R, r = Gm.rref()
        piv = [next(j for j in range(len(G)) if R[i, j] != 0) for i in range(r)]
        G33 = [[G[a][b] for b in piv] for a in piv]
        G33inv = _inv([[Q(G33[i][j]) for i in range(r)] for j in range(r)])
        coords = []
        for a in range(len(G)):
            pv = [Q(G[a][b]) for b in piv]
            coords.append([sum(G33inv[i][k] * pv[k] for k in range(r)) for i in range(r)])
        den = 1
        for row in coords:
            for x in row:
                den = den * x.denominator // gcd(den, x.denominator)
        Mi = flint.fmpz_mat(len(coords), r, [int(x * den) for row in coords for x in row])
        H = Mi.hnf()
        basis = []
        for i in range(H.nrows()):
            row = [Q(int(H[i, j]), den) for j in range(r)]
            if any(row):
                basis.append(row)
        assert len(basis) == r
        GL = [[sum(bi[k] * G33[k][l] * bj[l] for k in range(r) for l in range(r)) for bj in basis] for bi in basis]
        assert all(x.denominator == 1 for row in GL for x in row)
        GL = [[int(x) for x in row] for row in GL]
        BT = [[basis[j][i] for j in range(r)] for i in range(r)]
        BTinv = _inv([[BT[i][j] for i in range(r)] for j in range(r)])
        self._lat = {"piv": piv, "G33": G33, "G33inv": G33inv, "basis": basis, "GL": GL,
                     "rank": r, "BTinv": BTinv}
        return self._lat

    def coords_in_L(self, a):
        lat = self.lattice
        r = lat["rank"]
        pv = self.pair_vec(a, [self.products[i] for i in lat["piv"]])
        c = [sum(lat["G33inv"][i][k] * pv[k] for k in range(r)) for i in range(r)]
        return [sum(lat["BTinv"][i][k] * c[k] for k in range(r)) for i in range(r)]

    def in_L(self, a):
        return all(x.denominator == 1 for x in self.coords_in_L(a))

    def in_Ldual(self, a):
        return all(x.denominator == 1 for x in self.pair_vec(a))

    def order_mod_L(self, a):
        o = 1
        for x in self.coords_in_L(a):
            o = o * x.denominator // gcd(o, x.denominator)
        return o

    def smith(self):
        GL = self.lattice["GL"]
        n = len(GL)
        S = flint.fmpz_mat(n, n, [x for row in GL for x in row]).snf()
        return [abs(int(S[i, i])) for i in range(n)]

    # necessary three-family conditions ------------------------------------------
    def qsm_necessary(self):
        """NECESSARY three-family conditions only.  The QSM flux line is G = lam * g with g the
        X16A normalisation (chirality 3 on P39, Kbar^3 = 18); chirality scales with Kbar^3, so the
        three-family member is lam = 3 / chi_Q(g) (lam = 18 / Kbar^3)."""
        g0, c2, x0, shioda, surfaces = self.flux_classes()
        mul, integrate, on_y = self.mul, self.integrate, self.on_y
        K = self.K
        chi = self.euler()
        chi_g0 = {k: integrate(mul(g0, s), on_y) for k, s in surfaces.items()}
        lam = Q(3) / chi_g0['Q']
        g = self.scale(g0, lam)
        x = self.add(g, self.scale(c2, Q(1, 2)))
        gg = integrate(mul(g, g), on_y)
        xx = integrate(mul(x, x), on_y)
        xc = integrate(mul(x, c2), on_y)
        k3 = integrate(mul(K, mul(K, K)), self.top_base)
        chir = {k: integrate(mul(g, s), on_y) for k, s in surfaces.items()}
        # vertical transversality: G4 . D_a D_b = 0 (base), G4 . D_a . (Cartans, Shioda) = 0
        d = self.divisor
        conds = [mul(d(i), d(j)) for i in range(1, self.n + 1) for j in range(1, self.n + 1)]
        conds += [mul(d(i), d(j)) for i in range(1, self.n + 1) for j in ('e1', 'e2', 'u')]
        conds += [mul(d(i), shioda) for i in range(1, self.n + 1)]
        transversal = all(integrate(mul(g, c), on_y) == 0 for c in conds)
        sm = self.smith()
        nonunit = [s for s in sm if s > 1]
        return {
            "label": "necessary pairings only",
            "lambda_three_family": str(lam), "chiralities_unit_lambda": {k: str(v) for k, v in chi_g0.items()},
            "Kbar3": str(k3), "chi_Y": str(chi), "chiralities": {k: str(v) for k, v in chir.items()},
            "three_families": all(v == 3 for v in chir.values()),
            "G4_squared": str(gg), "N_D3": str(chi / 24 - gg / 2),
            "N_D3_formula_12+5K3/8-45/(2K3)": str(12 + Q(5, 8) * k3 - Q(45, 2) / k3),
            "transversality": transversal,
            "rank_L": self.lattice["rank"], "smith_nonunit_L": nonunit, "disc_L": prod(nonunit),
            "x_in_Ldual": self.in_Ldual(x), "x_in_L": self.in_L(x), "order_x_mod_L": self.order_mod_L(x),
            "x_dot_x": str(xx), "x_dot_c2": str(xc),
            "isotropic": xx.denominator == 1,
            "wu_parity_ok": (xx - xc).denominator == 1 and int(xx - xc) % 2 == 0,
            "x_minus_SQ_over_3_in_L": self.in_L(self.add(x, self.scale(surfaces['Q'], Q(-1, 3)))),
        }
