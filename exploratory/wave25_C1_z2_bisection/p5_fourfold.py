"""Wave 25 lane C1, stage P5 (part 1): intersection ring of the resolved tau_{4,1} fourfold.

Construction. Rays (fit exactly to 1408.6831 eq. (4.3) in p5 rays fit, recorded below):
  fibre (z = 0): u = (1,0,0), v = (-1,-2,0), w = (0,1,0), s = (0,-1,0) [s misses the quartic];
  top (z = 1): e0 = (0,0,1), e1 = (-1,-1,1), e2 = (-1,0,1), e3 = (0,2,1), e4 = (0,1,1);
  bottom: inf = (0,0,-1).
Y6 is the toric-variety bundle over B with this complete fan and base twists beta_u = -L,
beta_w = Kbar - L, beta_inf = -S (so sum_rho v_rho beta_rho = (-L, Kbar - L, S), fit to the
coefficient classes). X5 = {e0 e1 e2 e3 e4 = sigma_S e_inf}, class Z = D_e0 + ... + D_e4, and
Y4 = {P = 0} in X5. Integrals: int_Y4 a = int_B pi_*(a Z P), with pi_* by torus localization over
the maximal cones (equivariant parameters t1, t2, t3, set to zero at the end).
Base B = Bl_{Gamma~} Bl_p P^3 from p4_global.py: H, S, G with the TRIPLE table; c2(B).D from
Riemann-Roch (H: 9, S: 2, G: 8; c1 c2 = 24) and chi(B) = 8.
"""
import itertools
import json
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.spatial import ConvexHull

RAYS = {
    "u": (1, 0, 0), "v": (-1, -2, 0), "w": (0, 1, 0), "s": (0, -1, 0),
    "e0": (0, 0, 1), "e1": (-1, -1, 1), "e2": (-1, 0, 1), "e3": (0, 2, 1), "e4": (0, 1, 1),
    "inf": (0, 0, -1),
}
NAMES = list(RAYS)
Hs, Ss, Gs, C2s, C3s = sp.symbols("H S G C2 C3")
t = sp.symbols("t1:4")
KBAR = 4 * Hs - 2 * Ss - Gs
LCLS = KBAR - Hs
BETA = {"u": -LCLS, "w": KBAR - LCLS, "inf": -Ss}
BVEC = [sum(RAYS[r][i] * BETA.get(r, 0) for r in NAMES) for i in range(3)]

TRIPLE = {("H", "H", "H"): 1, ("S", "S", "S"): 1, ("G", "G", "G"): -6,
          ("G", "G", "S"): -2, ("G", "G", "H"): -3}
C2DOT = {"H": 9, "S": 2, "G": 8}
CHI_B = 8

# coefficient classes and monomial m-tilde (fit in rays fit): class = Kbar - S + L m1 + (L - Kbar) m2 - S m3
MONOS = {"w2": (-1, 1, -1), "b0": (1, 0, 0), "b1": (0, 0, -1), "b2": (-1, 0, -1),
         "c0": (3, -1, 2), "c1": (2, -1, 1), "c2": (1, -1, 1), "c3": (0, -1, 1), "c4": (-1, -1, 1)}
COEF = {"w2": 0, "b0": KBAR + LCLS - Ss, "b1": KBAR, "b2": KBAR - LCLS,
        "c0": 2 * KBAR + 2 * LCLS - 3 * Ss, "c1": 2 * KBAR + LCLS - 2 * Ss, "c2": 2 * KBAR - 2 * Ss,
        "c3": 2 * KBAR - LCLS - 2 * Ss, "c4": 2 * KBAR - 2 * LCLS - 2 * Ss}


def det3(a, b, c):
    return int(round(np.linalg.det(np.array([a, b, c], dtype=float))))


def build_fan():
    """Upper cones: fine triangulation of the upper boundary facets of the top; lower: 4 cones."""
    upper = [r for r in NAMES if r != "inf"]
    pts = np.array([RAYS[r] for r in upper], dtype=float)
    hull = ConvexHull(pts)
    cones = set()
    facets = {}
    for eq in hull.equations:
        n = tuple(np.round(eq[:3], 9))
        off = round(eq[3], 9)
        if abs(off) < 1e-9:  # facet through the origin: the z = 0 face
            continue
        facets[(n, off)] = [r for r in upper
                            if abs(np.dot(eq[:3], RAYS[r]) + eq[3]) < 1e-9]
    for (n, off), members in facets.items():
        # 2D coordinates in the facet plane, Delaunay with all points (fine), check unimodular
        nn = np.array(n)
        a = np.array(RAYS[members[1]]) - np.array(RAYS[members[0]])
        a = a / np.linalg.norm(a)
        b = np.cross(nn, a)
        P2 = np.array([[np.dot(np.array(RAYS[m]), a), np.dot(np.array(RAYS[m]), b)] for m in members])
        if len(members) == 3:
            tri = [tuple(range(3))]
        else:
            from scipy.spatial import Delaunay
            tri = [tuple(s) for s in Delaunay(P2 + 1e-7 * np.arange(len(members))[:, None]).simplices]
        for s_ in tri:
            cones.add(tuple(sorted(members[i] for i in s_)))
    for a, b in (("u", "w"), ("w", "v"), ("v", "s"), ("s", "u")):
        cones.add(tuple(sorted((a, b, "inf"))))
    cones = sorted(cones)
    dets = [abs(det3(*[RAYS[r] for r in c])) for c in cones]
    return cones, dets


def restrict(cone):
    """Equivariant restriction of each D_rho to the fixed point of a maximal cone."""
    M = sp.Matrix([[RAYS[r][i] for r in cone] for i in range(3)])
    rhs = sp.Matrix([BVEC[i] + t[i] for i in range(3)])
    sol = M.LUsolve(rhs)
    out = {r: sp.Integer(0) for r in NAMES}
    for k, r in enumerate(cone):
        out[r] = sp.expand(sol[k])
    return out


def classes_at(R):
    """Z, P, c(Y4) data at a fixed point (dict of D values)."""
    Z = sum(R[f"e{i}"] for i in range(5))
    # equivariant lift: monomial m carries torus weight <m, t>; remove it so all monomials agree
    Ps = set()
    for k, m in MONOS.items():
        Pk = COEF[k] + sum((sum(m[i] * RAYS[r][i] for i in range(3)) + 1) * R[r] for r in NAMES)
        Pk -= sum(m[i] * t[i] for i in range(3))
        Ps.add(sp.expand(Pk))
    return Z, Ps


def pushforward(fn, cones, deg_fibre=3):
    """pi_* of a class given as fn(R) -> polynomial, via localization; returns base polynomial."""
    total = 0
    for c in cones:
        R = restrict(c)
        num = fn(R)
        den = sp.prod([R[r] for r in c])
        total += num / den
    res = sp.cancel(sp.together(total))
    res = sp.expand(res.subs({ti: 0 for ti in t}))
    return res


def integrate_base(poly):
    """Evaluate a degree-3 base polynomial in H, S, G, C2 (curve), C3 (point)."""
    poly = sp.expand(poly)
    val = Fraction(0)
    for mon, coeff in sp.Poly(poly, Hs, Ss, Gs, C2s, C3s).terms():
        a, b, c, d, e = mon
        cf = Fraction(int(sp.numer(coeff)), int(sp.denom(coeff)))
        if e == 1 and a + b + c + d == 0:
            val += cf * CHI_B
        elif d == 1 and a + b + c == 1 and e == 0:
            key = "H" if a else ("S" if b else "G")
            val += cf * C2DOT[key]
        elif d == 0 and e == 0 and a + b + c == 3:
            key = tuple(sorted(["H"] * a + ["S"] * b + ["G"] * c))
            val += cf * TRIPLE.get(key, 0)
        elif sp.Integer(0) == coeff:
            continue
        else:
            raise ValueError(f"bad monomial {mon}")
    return val


def run():
    cones, dets = build_fan()
    res = {"n_cones": len(cones), "cones": [list(c) for c in cones], "unimodular": all(d == 1 for d in dets)}
    # homogeneity: every monomial gives the same P at every fixed point
    homog = True
    for c in cones:
        _, Ps = classes_at(restrict(c))
        homog &= len(Ps) == 1
    res["P_homogeneous"] = homog

    def P_of(R):
        return classes_at(R)[1].pop()

    def Z_of(R):
        return classes_at(R)[0]

    # integral of the base pullback K^3 over a fibre check: int_Y4 pi^*(A) pi^*(B) . (fibre stuff)
    # (1) degree of the bisection-type: int_Y4 D_w * D_a D_b D_c? Use generic checks instead:
    # Cartan block: int_Y4 E_i E_j pi^*(H) pi^*(H) should be -C_ij * (S.H.H) with S.H.H = 0 here,
    # so use S-directions: int E_i E_j pi^*(S) pi^*(Kbar)
    def cartan(i, j, A, B):
        return integrate_base(pushforward(lambda R: R[f"e{i}"] * R[f"e{j}"] * A * B * Z_of(R) * P_of(R), cones))

    sk = integrate_base(Ss * Ss * KBAR)  # S.S.Kbar on B
    cart = [[cartan(i, j, Ss, KBAR) for j in range(1, 5)] for i in range(1, 5)]
    res["S_S_Kbar"] = str(sk)
    res["cartan_block"] = [[str(x) for x in row] for row in cart]
    # CY check: c1(Y4) = c1(B) + sum D - Z - P paired with three base classes
    def c1Y(R):
        return KBAR + sum(R[r] for r in NAMES) - Z_of(R) - P_of(R)
    res["c1_pairings"] = [str(integrate_base(pushforward(
        lambda R, A=A: c1Y(R) * A * Hs * Hs * Z_of(R) * P_of(R), cones)))
        for A in (Hs, Ss, Gs)]
    res["c1_pairings_fibral"] = [str(integrate_base(pushforward(
        lambda R, i=i: c1Y(R) * R[f"e{i}"] * Ss * Hs * Z_of(R) * P_of(R), cones))) for i in range(1, 5)]
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
