"""Probe 6: divisibility of the bifundamental matter surface in the vertical lattice.

M = Z-span of all products D_i D_j |_Y of the seven divisor generators (h^{1,1}(Y) = 7 by
Shioda-Tate-Wazir for a smooth flat I x A resolution over a base with h^{1,1} = 1; for product
bases the base generators add accordingly).  The intersection form on M_Q = H^{2,2}_vert is
nondegenerate (Lefschetz decomposition plus Hodge-Riemann), so an integral vector x with
Gram (9x - s_Q) = 0 certifies S_Q = 9x in H^4(Y, Q) with x integral, hence
chi(Q) = G4 . S_Q in 9Z for EVERY G4 with G4 - c2/2 integral (vertical or not).
On the P^3 row (W = 3H, alpha = 2H, beta = 0) no such x exists for d = 9 or d = 3
("in_dM": False), and S_Q . S_Q = -18 shows S_Q / 9 is not integral: the 9Z statement holds
for G4 - c2/2 in M only, not for every integral flux.
Wu's formula on the spin fourfold (x.x = c2.x mod 2) is checked on every generator.
"""
from fractions import Fraction as Fr
from math import gcd

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp

from chow import IxA


def shioda(m):
    """Lin-Weigand eq. (I-A-U(1)-generators): omega_1, omega_2 with [c1;0,0] = Kbar - alpha."""
    R = m.R
    c1res = R.add(m.Kbar, R.scale(-1, m.alpha))
    s1 = R.add(m.S1, R.scale(-1, m.F1))   # LW's S_1 is the proper transform [s1] = S1 - F1
    w1 = R.add(s1, R.scale(-1, m.S0), R.scale(-1, m.Kbar), R.scale(Fr(1, 2), m.E1),
               R.scale(Fr(2, 3), m.F1), R.scale(Fr(1, 3), m.F2))
    w2 = R.add(m.U, R.scale(-1, m.S0), R.scale(-1, m.Kbar), R.scale(-1, c1res),
               R.scale(Fr(2, 3), m.F1), R.scale(Fr(1, 3), m.F2))
    return w1, w2


def surface_Q(m):
    """(3,2) highest-weight surface: [e0]([f0] + [f2]) = (W2 - E1)(W3 - F1) (Lin-Weigand sec. 5)."""
    R = m.R
    return R.mul(R.add(m.W2, R.scale(-1, m.E1)), R.add(m.W3, R.scale(-1, m.F1)))


def int_solve(G, b):
    """Integer x with G x = b (G integer matrix, b integer vector), or None."""
    Gm = DomainMatrix.from_Matrix(sp.Matrix(G)).convert_to(sp.ZZ)
    D, Lm, Rm = (x.to_Matrix() for x in smith_normal_decomp(Gm))
    assert Lm * sp.Matrix(G) * Rm == D
    c = Lm * sp.Matrix(b)
    y = sp.zeros(D.cols, 1)
    for i in range(D.rows):
        d = D[i, i] if i < D.cols else 0
        if d == 0:
            if c[i] != 0:
                return None
        else:
            if c[i] % d:
                return None
            y[i] = c[i] // d
    x = Rm * y
    assert sp.Matrix(G) * x == sp.Matrix(b)
    return [int(v) for v in x]


def analyse(base, W2, W3, alpha, beta, divisors=(9, 3)):
    m = IxA(base, W2, W3, alpha, beta)
    R = m.R
    prods = m.products()
    names = list(prods)
    G = [[m.on_Y(R.mul(prods[a], prods[b])) for b in names] for a in names]
    assert all(v.denominator == 1 for row in G for v in row)
    G = [[int(v) for v in row] for row in G]
    rank = sp.Matrix(G).rank()
    SQ = surface_Q(m)
    sQ_pair = [m.on_Y(R.mul(SQ, prods[a])) for a in names]
    assert all(v.denominator == 1 for v in sQ_pair)
    sQ_pair = [int(v) for v in sQ_pair]
    g = 0
    for v in sQ_pair:
        g = gcd(g, v)
    # Identification: charges and Cartan weights of the fibral curve over C_Q.
    Dv = m.divisors()
    H = Dv[base.gens[0]]
    w1, w2 = shioda(m)
    norm = m.integrate(R.prod(m.W2, m.W3, H, m.U, m.S0))  # = deg(C_Q . H) via the point class
    charges = tuple(m.on_Y(R.prod(SQ, H, w)) / norm for w in (w1, w2))
    weights = {k: m.on_Y(R.prod(SQ, H, Dv[k])) / norm for k in ("S0", "S1", "U", "E1", "F1", "F2")}
    # c2 and Wu.
    cY = m.chern_Y()
    c2 = cY[2]
    c2_pair = [m.on_Y(R.mul(c2, prods[a])) for a in names]
    wu_ok = all((G[i][i] - c2_pair[i]) % 2 == 0 for i in range(len(names)))
    chi = m.on_Y(cY[4])
    # Divisibility of S_Q in M: integer x with G x = G s_Q / d.
    div = {}
    for d in divisors:
        if g % d:
            div[d] = {"possible": False}
            continue
        x = int_solve(G, [v // d for v in sQ_pair])
        div[d] = {"possible": True, "in_dM": x is not None,
                  "witness": {names[i]: x[i] for i in range(len(names)) if x and x[i]} if x else None}
    c2SQ = m.on_Y(R.mul(c2, SQ))
    return {"base": base.name, "W2": W2, "W3": W3, "alpha": alpha, "beta": beta, "chi": int(chi),
            "products": names, "gram_rank": int(rank), "Q_curve_H_degree": int(norm),
            "Q_charges": [str(c) for c in charges], "Q_weights": {k: str(v) for k, v in weights.items()},
            "SQ_pairings": dict(zip(names, sQ_pair)), "gcd_SQ_M": g, "c2_SQ": int(c2SQ),
            "SQ_self": int(m.on_Y(R.mul(SQ, SQ))), "wu_on_generators": wu_ok,
            "divisibility": div, "gram": G, "c2_pairings": [int(v) for v in c2_pair]}


if __name__ == "__main__":
    import json
    import sys
    from chow import P3
    rows = [({"H": 3}, {"H": 3}, {"H": 2}, {}), ({"H": 1}, {"H": 1}, {"H": 2}, {"H": 1}),
            ({"H": 2}, {"H": 3}, {"H": 2}, {})]
    for r in rows:
        out = analyse(P3(), *r)
        out.pop("gram")
        out.pop("c2_pairings")
        print(json.dumps(out, indent=None, default=str))
        sys.stdout.flush()


# ---------------------------------------------------------------------------------------------
# Vertical lattice M, its dual and the discriminant group A = M^v / M.
def smith(Mat):
    D, L, R = (x.to_Matrix() for x in smith_normal_decomp(DomainMatrix.from_Matrix(sp.Matrix(Mat)).convert_to(sp.ZZ)))
    assert L * sp.Matrix(Mat) * R == D
    return D, L, R


class Vertical:
    """Coordinates on V = M_Q via a basis of products; Z-basis of M; Gram of M."""

    def __init__(self, m):
        self.m, R = m, m.R
        self.prods = m.products()
        self.names = list(self.prods)
        G = sp.Matrix([[m.on_Y(R.mul(self.prods[a], self.prods[b])) for b in self.names] for a in self.names])
        self.G = G
        idx, cur = [], sp.zeros(0, G.cols)
        for i in range(G.rows):
            trial = cur.col_join(G.row(i))
            if trial.rank() > cur.rows:
                cur, idx = trial, idx + [i]
        self.idx, self.r = idx, len(idx)
        self.G_II = G.extract(idx, idx)
        assert self.G_II.det() != 0
        C = (self.G_II.inv() * G.extract(idx, list(range(G.cols)))).T   # rows: coords of products
        den = sp.ilcm(*[x.q for x in C], 1)
        D, L, Rm = smith((den * C).applyfunc(int))
        Rinv = Rm.inv()
        rows = [D[i, i] * Rinv.row(i) / den for i in range(self.r)]
        self.Bm = sp.Matrix.vstack(*rows)                               # M basis (coords on V)
        self.GM = self.Bm * self.G_II * self.Bm.T
        assert all(x.q == 1 for x in self.GM)
        self.coords_of_products = C

    def vcoords(self, poly, ambient_surface=False):
        """V-coordinates of a class from its pairings with the basis products.
        ambient_surface=True: poly is a codim-3 cycle of X5 lying in Y (no [Y] factor)."""
        R, m = self.m.R, self.m
        f = (lambda x: m.integrate(R.mul(poly, x))) if ambient_surface else (lambda x: m.on_Y(R.mul(poly, x)))
        pair = sp.Matrix([f(self.prods[self.names[i]]) for i in self.idx])
        return (self.G_II.inv() * pair).T

    def mcoords(self, v):
        return v * self.Bm.inv()

    def discriminant(self):
        D, _, _ = smith(self.GM)
        return [abs(int(D[i, i])) for i in range(D.rows) if abs(D[i, i]) != 1]


def solve_functional(rows, target, extra_dual_rows=()):
    """Integer phi with rows.phi = target, phi additionally integral on the rational vectors in
    extra_dual_rows (phi lives on M; extra rows are overlattice generators in M-coords).
    Unknowns: phi in Z^r and t in Z^k with extra.phi - t = 0 (cleared of denominators)."""
    rows = sp.Matrix(rows)
    r = rows.cols
    k = len(extra_dual_rows)
    big = []
    rhs = []
    for i in range(rows.rows):
        big.append(list(rows.row(i)) + [0] * k)
        rhs.append(target[i])
    for j, x in enumerate(extra_dual_rows):
        den = sp.ilcm(*[v.q for v in x], 1)
        big.append([den * v for v in x] + [(-den if jj == j else 0) for jj in range(k)])
        rhs.append(0)
    Mbig = sp.Matrix(big)
    den = [sp.ilcm(*[v.q for v in Mbig.row(i)], sp.Rational(rhs[i]).q, 1) for i in range(Mbig.rows)]
    Mint = sp.Matrix([[int(den[i] * v) for v in Mbig.row(i)] for i in range(Mbig.rows)])
    bint = [int(den[i] * rhs[i]) for i in range(Mbig.rows)]
    return int_solve(Mint, bint)
