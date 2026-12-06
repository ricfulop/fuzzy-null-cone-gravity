"""Wave 25 lane C1, P5 part 2: chi(Y4) of the resolved tau_{4,1} fourfold over the P4 base.

c(Y4) = c(B) prod_rho (1 + D_rho) / ((1 + Z)(1 + P)); chi = int_Y4 c4 = int_B pi_*(c4 Z P), with
c(B) = 1 + Kbar + C2 + C3 (C2.D from Riemann-Roch, C3 = chi(B) = 8).
Fast exact route: pi_* of a degree-(k+2) fibre class is a homogeneous polynomial of degree k-1 in
(H, S, G, tau) when the torus parameters are t = tau * (a1, a2, a3). We evaluate the localization
sum exactly in Fractions, extract the tau^0 part by Lagrange interpolation in tau, and recover the
base polynomial by interpolation on a monomial basis; the symbolic engine p5_fourfold.py gives the
same classes (Cartan and CY checks) and is used for cross-checks of low-degree pieces.
"""
import itertools
import json
import random
from fractions import Fraction as Fr

import p5_fourfold as m

A_T = (Fr(3), Fr(7), Fr(-5))  # generic direction for torus parameters
CONES, _ = m.build_fan()
MONO_B1 = m.MONOS["b1"]


def inv3(Mx):
    a, b, c = Mx
    det = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
           + a[2] * (b[0] * c[1] - b[1] * c[0]))
    cof = [[(b[1] * c[2] - b[2] * c[1]), -(a[1] * c[2] - a[2] * c[1]), (a[1] * b[2] - a[2] * b[1])],
           [-(b[0] * c[2] - b[2] * c[0]), (a[0] * c[2] - a[2] * c[0]), -(a[0] * b[2] - a[2] * b[0])],
           [(b[0] * c[1] - b[1] * c[0]), -(a[0] * c[1] - a[1] * c[0]), (a[0] * b[1] - a[1] * b[0])]]
    return [[Fr(cof[i][j], det) for j in range(3)] for i in range(3)]


INV = {}
for c in CONES:
    Mx = [[m.RAYS[r][i] for r in c] for i in range(3)]
    INV[c] = inv3(Mx)


def base_vals(h, s, g):
    K = 4 * h - 2 * s - g
    L = K - h
    return K, L, s


def restrict_num(c, h, s, g, tau):
    K, L, S = base_vals(h, s, g)
    B = [-L + tau * A_T[0], (K - L) + tau * A_T[1], S + tau * A_T[2]]
    Mi = INV[c]
    sol = [sum(Mi[i][j] * B[j] for j in range(3)) for i in range(3)]
    R = {r: Fr(0) for r in m.NAMES}
    for k, r in enumerate(c):
        R[r] = sol[k]
    return R


def ZP(R, h, s, g, tau):
    K, L, S = base_vals(h, s, g)
    Z = sum(R[f"e{i}"] for i in range(5))
    mm = MONO_B1
    P = K + sum((sum(mm[i] * m.RAYS[r][i] for i in range(3)) + 1) * R[r] for r in m.NAMES) \
        - sum(mm[i] * tau * A_T[i] for i in range(3))
    return Z, P


def graded(R, Z, P):
    """Degree 1..4 parts of prod(1 + D)/((1 + Z)(1 + P)) as numbers (truncated power series)."""
    poly = [Fr(1)] + [Fr(0)] * 4
    for r in m.NAMES:
        d = R[r]
        poly = [poly[k] + (d * poly[k - 1] if k else 0) for k in range(5)]
    for y in (Z, P):
        inv = [(-y) ** k for k in range(5)]
        poly = [sum(poly[j] * inv[k - j] for j in range(k + 1)) for k in range(5)]
    return poly


def push_values(h, s, g, tau):
    out = [Fr(0)] * 5
    for c in CONES:
        R = restrict_num(c, h, s, g, tau)
        Z, P = ZP(R, h, s, g, tau)
        A = graded(R, Z, P)
        den = R[c[0]] * R[c[1]] * R[c[2]]
        for k in range(1, 5):
            out[k] += A[k] * Z * P / den
    return out


def tau0(h, s, g, deg):
    """tau^0 coefficient of a polynomial of degree deg in tau, via deg + 1 exact evaluations."""
    taus = [Fr(j + 1, 7) for j in range(deg + 1)]
    vals = [push_values(h, s, g, tt) for tt in taus]
    res = []
    for k in range(5):
        # Lagrange evaluation at tau = 0
        acc = Fr(0)
        for i, ti in enumerate(taus):
            w = Fr(1)
            for j, tj in enumerate(taus):
                if j != i:
                    w *= (0 - tj) / (ti - tj)
            acc += w * vals[i][k]
        res.append(acc)
    return res


def monomials(d):
    return [mn for mn in itertools.product(range(d + 1), repeat=3) if sum(mn) == d]


def solve(Amat, bvec):
    n = len(bvec)
    M = [row[:] + [bvec[i]] for i, row in enumerate(Amat)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [M[i][n] / M[i][i] for i in range(n)]


def base_polys():
    """Recover pi_*(A_k Z P) as polynomials in (H, S, G) of degree k - 1, k = 1..4."""
    rng = random.Random(25)
    pts = [(Fr(rng.randint(-40, 40), rng.randint(1, 9)), Fr(rng.randint(-40, 40), rng.randint(1, 9)),
            Fr(rng.randint(-40, 40), rng.randint(1, 9))) for _ in range(12)]
    vals = [tau0(*p, deg=3) for p in pts]
    polys = {}
    for k in range(1, 5):
        d = k - 1
        mons = monomials(d)
        Amat = [[p[0] ** a * p[1] ** b * p[2] ** c for (a, b, c) in mons] for p in pts[:len(mons)]]
        coef = solve(Amat, [vals[i][k] for i in range(len(mons))])
        # verify on the remaining points
        for i in range(len(mons), len(pts)):
            p = pts[i]
            pred = sum(cf * p[0] ** a * p[1] ** b * p[2] ** c for cf, (a, b, c) in zip(coef, mons))
            assert pred == vals[i][k], ("interpolation check failed", k)
        polys[k] = dict(zip(mons, coef))
    return polys


def integrate(poly_terms_list):
    """poly_terms_list: list of (coef, (a,b,c), kind) with kind in {'D3','C2D','C3'}."""
    tot = Fr(0)
    for cf, mn, kind in poly_terms_list:
        if kind == "D3":
            key = tuple(sorted(["H"] * mn[0] + ["S"] * mn[1] + ["G"] * mn[2]))
            tot += cf * m.TRIPLE.get(key, 0)
        elif kind == "C2D":
            key = "H" if mn[0] else ("S" if mn[1] else "G")
            tot += cf * m.C2DOT[key]
        elif kind == "C3":
            tot += cf * m.CHI_B
    return tot


def run():
    polys = base_polys()
    terms = []
    for mn, cf in polys[4].items():
        terms.append((cf, mn, "D3"))
    kb = {(1, 0, 0): 4, (0, 1, 0): -2, (0, 0, 1): -1}
    for mn, cf in polys[3].items():
        for kmn, kcf in kb.items():
            terms.append((cf * kcf, tuple(x + y for x, y in zip(mn, kmn)), "D3"))
    for mn, cf in polys[2].items():
        terms.append((cf, mn, "C2D"))
    for mn, cf in polys[1].items():
        terms.append((cf, mn, "C3"))
    chi = integrate(terms)
    return {"chi_Y4": str(chi), "chi_over_24": str(chi / 24), "chi_mod_6": int(chi % 6),
            "pi_star_A1ZP": {str(k): str(v) for k, v in polys[1].items()},
            "pi_star_A2ZP": {str(k): str(v) for k, v in polys[2].items()}}


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
