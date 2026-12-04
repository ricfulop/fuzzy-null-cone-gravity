"""Explicit reference CY4: Krause-Mayrhofer-Weigand (arXiv:1109.3454, sec. 4.4) base B3 = P^4[3] blown up
over two curves and a point, GUT divisor W = {y1 = 0} (a dP4), U(1)-restricted SU(5) x U(1)_X.

1. Reproduces KMW's published numbers with our symbolic formulas (chi/24 = 45/2, tadpole 15/2,
   chiralities -3/-3/0, 315 singlets) from the intersection form (4.25).
2. Proves a hypercharge root exists on W: the restriction lattice H^2(B) -> H^2(W) has rank 4 and
   Gram determinant -2, so its orthogonal complement in the unimodular H^2(dP4) is <M>, M^2 = -2.
3. Searches U(1)_X fluxes F in (1/50) H^2(B,Z) for every hypercharge unit m in {0,1,2,5}, imposing
   necessary conditions for G4 + c2/2 in H^4(Y4,Z): pairings with s.D, s.s, Z.D, e_i.e_j and Gamma^2 in Z,
   N_D3 integral and >= 0, 3 generations, D-term solvable inside the Kahler cone (KMW (4.30)).
Writes kmw_reference.json.
"""
from __future__ import annotations

import itertools
import json
import os
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
# KMW (4.25): monomial -> intersection number (H1..H4)
INTERSECTION = {(1, 2, 4): 2, (3, 3, 3): 1, (1, 2, 2): 1, (2, 2, 2): -2, (1, 1, 3): 1, (1, 3, 3): -1,
                (1, 1, 4): -2, (2, 4, 4): -2, (1, 1, 1): -1, (2, 2, 4): -2, (1, 3, 4): 2, (3, 3, 4): -2}
C1 = (2, 1, 2, 1)
W = (1, 1, 0, 0)
KAHLER_GENERATORS = {"v1": (1, 0, 1, 0), "v2": (1, 0, 1, 1), "v3": (1, 1, 0, 0), "v4": (1, 1, 1, 0), "v5": (2, 2, 0, -1)}
KMW_FLUX = (Fr(1, 2), Fr(1, 2), Fr(10, 2), Fr(-8, 2))
TAT = 30          # t^T A4 t, t = (2,4,6,3)
M2 = -2           # hypercharge root on dP4


def tri(a, b, c):
    tot = 0
    for i, j, k in itertools.product(range(4), repeat=3):
        tot += a[i] * b[j] * c[k] * INTERSECTION.get(tuple(sorted((i + 1, j + 1, k + 1))), 0)
    return tot


def lin(*terms):
    return tuple(sum(c * v[i] for v, c in terms) for i in range(4))


E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
L, S = C1, W


def numbers():
    n = {"L3": tri(L, L, L), "L2S": tri(L, L, S), "LS2": tri(L, S, S), "S3": tri(S, S, S), "Lc2": 24}
    # c2(B).S = chi_top(S) + c1(S).N_S  (adjunction), chi_top(dP4) = 7
    n["c1S_sq"] = n["L2S"] - 2 * n["LS2"] + n["S3"]
    n["Sc2"] = 7 + (n["LS2"] - n["S3"])
    chi = 144 * n["L3"] - 264 * n["L2S"] + 162 * n["LS2"] - 30 * n["S3"] + 12 * n["Lc2"]
    n["chi_Y4"] = chi
    n["int_c2_sq"] = 48 * n["L3"] - 88 * n["L2S"] + 54 * n["LS2"] - 10 * n["S3"] + 24 * n["Lc2"]
    return n


def kmw_reproduction():
    n = numbers()
    F = KMW_FLUX
    w = lin((S, 15), (L, -25))
    out = {"chi_over_24": str(Fr(n["chi_Y4"], 24)), "tadpole": str(tri(F, F, w)),
           "chi_10": str(-tri(F, L, S)), "chi_5bar": str(3 * tri(F, S, lin((L, 3), (S, -2)))),
           "chi_5H": str(2 * tri(F, S, lin((L, 5), (S, -3)))),
           "singlets": str(5 * tri(F, lin((L, 3), (S, -2)), lin((L, 4), (S, -3)))),
           "dterm_on_generators": {k: str(tri(v, F, w)) for k, v in KAHLER_GENERATORS.items()},
           "published": {"chi_over_24": "45/2", "tadpole": "15/2", "chi_10": "-3", "chi_5bar": "-3", "chi_5H": "0",
                         "singlets": "-315", "dterm": "100 r1 + 190 r2 + 75 r3 - 90 r4 (r5 coefficient 0)"}}
    out["todd_identity_3c2sq_minus_chi"] = 3 * n["int_c2_sq"] - n["chi_Y4"]
    return out, n


def restriction_lattice():
    G = sp.Matrix(4, 4, lambda i, j: tri(E[i], E[j], S))
    return {"gram": [[int(x) for x in G.row(i)] for i in range(4)], "det": int(G.det()), "rank": int(G.rank()),
            "h11_dP4": 5, "conclusion": "orthogonal complement rank 1, discriminant 2 -> generator M with M^2 = -2"}


def matter_curves(n):
    D2, DN, NN = n["L2S"], n["LS2"], n["S3"]
    Dc = D2 - DN
    cc = n["c1S_sq"]

    def genus(a, b):         # curve a D + b c1(S)
        sq = a * a * D2 + 2 * a * b * Dc + b * b * cc
        kc = a * Dc + b * cc
        return 1 + (sq - kc) // 2
    return {"genus_10": genus(1, 0), "genus_5bar": genus(1, 2), "genus_Higgs": genus(2, 3),
            "n_E6_points": D2 + Dc, "n_SO12_points": D2 + 2 * Dc,
            "n_SU7_points": (D2 + 2 * Dc * 1 + 0) and (lambda a, b: a)(None, None) or None,
            "Higgs_dot_D": 2 * D2 + 3 * Dc, "Higgs_dot_c1S": 2 * Dc + 3 * cc}


def flux_search(m, denom=50, R=1600):
    """Exact search over F = u/denom, u in Z^4, two free coordinates in [-R, R]."""
    n = numbers()
    LS = [tri(e, L, S) for e in E]
    SS = [tri(e, S, S) for e in E]
    LL = [tri(e, L, L) for e in E]
    c34 = [tri(e, lin((L, 3), (S, -2)), lin((L, 4), (S, -3))) for e in E]
    Qt = np.array([[tri(E[i], E[j], lin((S, 15), (L, -25))) for j in range(4)] for i in range(4)], dtype=object)
    P = np.array([[tri(lin((S, 6), (L, -10)), E[i], E[j]) for j in range(4)] for i in range(4)], dtype=np.int64)
    dt = np.array([[tri(v, E[i], lin((S, 15), (L, -25))) for i in range(4)] for v in KAHLER_GENERATORS.values()],
                  dtype=np.int64)
    # solve for u2, u3 given u0, u1:  LS.u = -3 d, SS.u = -5 d
    A = sp.Matrix([[LS[2], LS[3]], [SS[2], SS[3]]])
    det = int(A.det())
    grid = np.arange(-R, R + 1, dtype=np.int64)
    u0, u1 = np.meshgrid(grid, grid, indexing="ij")
    u0, u1 = u0.ravel(), u1.ravel()
    r1 = -3 * denom - LS[0] * u0 - LS[1] * u1
    r2 = -5 * denom - SS[0] * u0 - SS[1] * u1
    xn = r1 * SS[3] - LS[3] * r2
    yn = LS[2] * r2 - SS[2] * r1
    ok = (xn % det == 0) & (yn % det == 0)
    U = np.column_stack([u0[ok], u1[ok], xn[ok] // det, yn[ok] // det])
    stats = {"three_generation_points": int(len(U))}
    # pairing with s.H_j : (6S - 10L).F.H_j in Z
    pair = U @ P
    keep = np.all(pair % denom == 0, axis=1)
    U = U[keep]
    stats["after_s_dot_D_pairing"] = int(len(U))
    # singlet chirality 5 F.C34 in Z
    keep = ((U @ np.array(c34, dtype=np.int64)) * 5) % denom == 0
    U = U[keep]
    stats["after_singlet_integrality"] = int(len(U))
    # G.s.s needs -50 F.L^2 integral (other parts fixed integral by 3 generations)
    keep = ((U @ np.array(LL, dtype=np.int64)) * 50) % denom == 0
    U = U[keep]
    stats["after_s_dot_s_pairing"] = int(len(U))
    # D-term solvable in the Kahler cone (values on generators of both signs, or all zero)
    D = U @ dt.T
    keep = (np.any(D > 0, axis=1) & np.any(D < 0, axis=1)) | np.all(D == 0, axis=1)
    U = U[keep]
    stats["after_dterm"] = int(len(U))
    sols = []
    cnt = {"ND3_integral": 0, "Gamma_sq_integral": 0, "UX_tadpole_nonneg_selfdual": 0, "ND3_nonneg": 0}
    for u in U:
        F = [Fr(int(x), denom) for x in u]
        tad = sum(F[i] * Qt[i][j] * F[j] for i in range(4) for j in range(4))
        ydt = Fr(TAT * m * m * (-M2), 50)            # (1/2) G_Y^2 = (m/5)^2 * 30 * 2 / 2
        nd3 = Fr(n["chi_Y4"], 24) - tad - ydt
        FL2 = sum(F[i] * LL[i] for i in range(4))
        gamma2 = 2 * tad + 2 * ydt + (30 * Fr(-5) - 84 * Fr(-3) + 60 * FL2) + Fr(n["int_c2_sq"], 4)
        c = (nd3.denominator == 1, gamma2.denominator == 1, tad >= 0, nd3 >= 0)
        for key, flag in zip(cnt, c):
            cnt[key] += int(flag)
        if not all(c):
            continue
        sols.append({"F": [str(x) for x in F], "tadpole_UX": str(tad), "tadpole_Y": str(ydt), "N_D3": int(nd3),
                     "Gamma_sq": str(gamma2)})
    stats["individually_passing_among_dterm_points"] = cnt
    stats["after_ND3_Gamma_sq_selfdual"] = len(sols)
    sols.sort(key=lambda s: -s["N_D3"])
    return stats, sols[:5]


def main():
    repro, n = kmw_reproduction()
    out = {"source": "KMW arXiv:1109.3454 sec 4.4 base and intersection form (4.25); numbers recomputed here",
           "base_numbers": {k: v for k, v in n.items()}, "reproduction": repro,
           "restriction_lattice_W": restriction_lattice(), "matter_curves_on_W": matter_curves(n)}
    out["matter_curves_on_W"].pop("n_SU7_points")
    searches = {}
    for m in (0, 1, 2, 5):
        stats, sols = flux_search(m)
        searches[f"hypercharge_unit_m={m}"] = {"stats": stats, "best": sols}
    out["flux_searches_denominator_50_box_1600"] = searches
    with open(os.path.join(HERE, "kmw_reference.json"), "w") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    print(json.dumps(out, indent=1)[:4000])


if __name__ == "__main__":
    main()
