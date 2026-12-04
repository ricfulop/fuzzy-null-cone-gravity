"""Audit X18A probe 3: equal-volume screen, tree gauge couplings and the
unification no-go for the 1807.01320 Y31 model.

* Stretched polyhedron P = {J : J.C >= 1 for every torus-invariant curve C of B}
  is vertex-enumerated exactly (own code).  tau_W(J) = W.J^2/2.
* Tree couplings from the verified height pairing b = 2Kbar - W2/2 - 2W3/3
  (core: checked on all 45 base pairs):  alpha_3^-1 = tau(W3), alpha_2^-1 = tau(W2),
  alpha_Y^-1 = b.J^2, alpha_1^-1 = (3/5) alpha_Y^-1 (SU(5) normalization).
  Normalization check: W2 = W3 = Kbar gives b = 5/6 Kbar and alpha_1 = alpha_2 = alpha_3.
* Exact LP over divisor volumes v(D) = D.J^2 (linear in D, >= 0 on effective D):
  minimum of alpha_1^-1/alpha_2^-1 at alpha_2 = alpha_3, using only effectivity of
  the coefficient classes (3.8), for general S7, S9 and for S7 = S9 = Kbar.
"""
import json
from fractions import Fraction as Fr
from itertools import combinations
from pathlib import Path

from linalg import solve
from ring import Fan, load_base

HERE = Path(__file__).resolve().parent


def base_ring():
    rays, cones, row = load_base(410)
    fan = Fan({f"b{i}": r for i, r in enumerate(rays)}, [[f"b{i}" for i in c] for c in cones])
    fan.check()
    return fan, row


def triple(fan, a, b, c):
    return fan.intnum(tuple(sorted((f"b{a}", f"b{b}", f"b{c}"))))


def vol(fan, D, J):
    """D.J.J for D, J given as length-9 coefficient vectors on toric divisors."""
    return sum(D[a] * J[b] * J[c] * triple(fan, a, b, c)
               for a in range(9) if D[a] for b in range(9) if J[b] for c in range(9) if J[c])


def mixed(fan, D, J1, J2):
    return sum(D[a] * J1[b] * J2[c] * triple(fan, a, b, c)
               for a in range(9) if D[a] for b in range(9) if J1[b] for c in range(9) if J2[c])


def unit(i):
    return [int(j == i) for j in range(9)]


def stretched_vertices(fan, basis):
    walls = sorted({tuple(sorted(int(n[1:]) for n in w)) for w in fan.faces if len(w) == 2})
    # area of wall curve D_a D_b for J = sum_k j_k D_basis[k]
    rows = []
    for a, b in walls:
        rows.append(tuple(triple(fan, k, a, b) for k in basis))
    distinct = sorted(set(rows))
    verts = set()
    for sub in combinations(distinct, len(basis)):
        sol, ns = solve([list(r) for r in sub], [Fr(1)] * len(basis))
        if sol is None or ns:
            continue
        if all(sum(r[i] * sol[i] for i in range(len(basis))) >= 1 for r in distinct):
            verts.add(tuple(sol))
    return walls, distinct, sorted(verts)


def lp_min_ratio(classes, extra=()):
    """min vK over the polytope {v(d_i) >= 0} with v(W2) = v(W3) = 1, exact vertex
    enumeration in (vK, v7, v9).  classes: list of (cK, c7, c9, cW2, cW3)."""
    cons = [(cK, c7, c9, cW2 + cW3) for (cK, c7, c9, cW2, cW3) in classes] + list(extra)
    best = None
    for sub in combinations(cons, 3):
        A = [[r[0], r[1], r[2]] for r in sub]
        rhs = [-r[3] for r in sub]
        sol, ns = solve(A, rhs)
        if sol is None or ns:
            continue
        if all(r[0] * sol[0] + r[1] * sol[1] + r[2] * sol[2] + r[3] >= 0 for r in cons):
            if best is None or sol[0] < best[0]:
                best = (sol[0], sol)
    return best


Y31 = {  # (Kbar, S7, S9, W2, W3) coefficients of [d_i], 1807.01320 (3.4)+(3.8)
    1: (3, -1, -1, -1, 0), 2: (2, 0, -1, -1, -1), 3: (1, 1, -1, -1, -2), 5: (2, -1, 0, 0, 0),
    6: (1, 0, 0, 0, 0), 7: (0, 1, 0, 0, -1), 8: (1, -1, 1, 0, 0), 9: (0, 0, 1, 0, 0),
    10: (-1, 1, 1, 0, -1)}


def ratio_from_vK(vK):
    # alpha_1^-1 / alpha_2^-1 with v(W2) = v(W3) = 1: (3/5)(2 vK - 1/2 - 2/3) / (1/2)
    return Fr(3, 5) * (2 * vK - Fr(1, 2) - Fr(2, 3)) / Fr(1, 2)


def run():
    fan, row = base_ring()
    basis = row["basis_rays"]
    K = [1] * 9
    out = {"Kbar3": str(vol(fan, K, K))}
    walls, distinct, verts = stretched_vertices(fan, basis)
    out["n_walls"] = len(walls)
    out["n_distinct_wall_classes"] = len(distinct)
    verts9 = []
    for v in verts:
        j = [Fr(0)] * 9
        for k, i in enumerate(basis):
            j[i] = v[k]
        verts9.append(j)
    out["stretched_vertices"] = [[str(x) for x in v] for v in verts9]
    res = {}
    for (w2, w3) in ((4, 6), (2, 3)):
        W2, W3 = unit(w2), unit(w3)
        mix2 = [[mixed(fan, W2, a, b) / 2 for b in verts9] for a in verts9]
        mix3 = [[mixed(fan, W3, a, b) / 2 for b in verts9] for a in verts9]
        res[f"{w2}_{w3}"] = {"tau_W2_vertex_matrix": [[str(x) for x in r] for r in mix2],
                             "tau_W3_vertex_matrix": [[str(x) for x in r] for r in mix3],
                             "lower_bound_W2": str(min(min(r) for r in mix2)),
                             "lower_bound_W3": str(min(min(r) for r in mix3))}
    Jeq = [Fr(0), Fr(0), Fr(0), Fr(1), Fr(3, 2), Fr(5, 2), Fr(5, 2), Fr(3), Fr(7, 2)]
    areas = [sum(Jeq[k] * triple(fan, k, a, b) for k in range(9)) for a, b in walls]
    tW2, tW3, tK = vol(fan, unit(4), Jeq) / 2, vol(fan, unit(6), Jeq) / 2, vol(fan, K, Jeq) / 2
    bJ2 = 2 * vol(fan, K, Jeq) - Fr(1, 2) * vol(fan, unit(4), Jeq) - Fr(2, 3) * vol(fan, unit(6), Jeq)
    out["J_eq"] = {"J": [str(x) for x in Jeq], "min_wall_area": str(min(areas)),
                   "all_walls_ge_1": all(a >= 1 for a in areas),
                   "tau_W2": str(tW2), "tau_W3": str(tW3), "tau_Kbar": str(tK),
                   "b_J2": str(bJ2), "alpha1_inv_over_alpha2_inv": str(Fr(3, 5) * bJ2 / tW2),
                   "tau_Kbar_minus_W2_minus_W3_positive": tK - tW2 - tW3 > 0}
    Jstar = [Fr(x) for x in row["J_divisor"]]
    t2, t3 = vol(fan, unit(2), Jstar) / 2, vol(fan, unit(3), Jstar) / 2
    bJ = 2 * vol(fan, K, Jstar) - Fr(1, 2) * vol(fan, unit(2), Jstar) - Fr(2, 3) * vol(fan, unit(3), Jstar)
    out["J_star_D2_D3"] = {"tau_W2": str(t2), "tau_W3": str(t3), "tau_Kbar": str(vol(fan, K, Jstar) / 2),
                           "alpha1_inv_over_alpha2_inv": str(Fr(3, 5) * bJ / t2)}
    out["assignments"] = res
    # normalization check: W2 = W3 = Kbar
    out["QSM_like_check_b_over_Kbar"] = str(2 - Fr(1, 2) - Fr(2, 3))
    out["QSM_like_check_alpha1_over_alpha2"] = str(Fr(3, 5) * (2 - Fr(1, 2) - Fr(2, 3)) * 2)
    # unification LP (volumes of effective classes >= 0)
    gen = lp_min_ratio(list(Y31.values()))
    slice_ = lp_min_ratio(list(Y31.values()), extra=[(-1, 1, 0, 0), (-1, 0, 1, 0), (1, -1, 0, 0), (1, 0, -1, 0)])
    out["unification_LP"] = {
        "general_S7_S9_min_tauK_over_tau": str(gen[0]), "general_min_ratio": str(ratio_from_vK(gen[0])),
        "slice_S7_S9_Kbar_min_tauK_over_tau": str(slice_[0]), "slice_min_ratio": str(ratio_from_vK(slice_[0])),
        "unification_needs_tauK_over_tau": "1"}
    drop = {}
    for i in Y31:
        rest = [v for k, v in Y31.items() if k != i]
        b = lp_min_ratio(rest)
        drop[str(i)] = None if b is None else str(ratio_from_vK(b[0]))
    out["unification_LP"]["min_ratio_if_d_i_identically_zero"] = drop
    return out


if __name__ == "__main__":
    data = run()
    (HERE / "volumes.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in data.items() if k not in ("stretched_vertices",)}, indent=1))
