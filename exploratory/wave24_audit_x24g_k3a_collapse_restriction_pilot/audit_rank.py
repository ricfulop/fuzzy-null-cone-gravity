"""Per-phase, per-mark restriction-rank audit (independent of Track 24G code).

For every prime toric mark S = D_s|_X of a frozen physical phase:
  * G_ij(S) = kappa_ijs on the rays meeting S, its exact rank r and inertia;
  * an explicit nonzero 2x2 minor when r >= 2;
  * S^3, c2.S, chi(O_S) = (2 S^3 + c2.S)/12 checked against Braun's h^bullet;
  * disjoint-class ranks: published support (d_pub), rigid toric (d_rigid), all toric (d_all);
  * the strict-stencil deficit (h11-1)-d_pub and the generalized (rho = r) deficit (h11-r)-d_pub;
  * a weak-del-Pezzo necessary filter and, for survivors, an exact toric point-contraction LP.
"""

import hashlib
import json
import math
import random
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

from src_read import Dkmmr, checked_path, mmns_row, mmns_table
from toric_x import (Reflexive, Ring, class_rank, dot, inertia_q, nullspace_q, rank_q, solve_q,
                     star_triangulation)

DKMMR_RECORDS = (
    ("D1", "5-113-4627-main", 113, 5),
    ("D1", "5-113-4627-alternative", 113, 5),
    ("D2", "7-51-13590", 51, 7),
    ("D3", "5-81-3213", 81, 5),
    ("D4", "4-214-647", 214, 4),
)
MMNS_RECORDS = (("M1", "aule"), ("M2", "orome"), ("M3", "manwe"), ("M3", "lorien"), ("M3", "tulkas"))


def parity_bits(v):
    return tuple(int(x) % 2 for x in v)


def load_phases(which=None):
    """Yield the frozen phase inputs. `which` filters by 'record/phase' labels."""
    anc = Dkmmr(checked_path("dkmmr"))
    for slot, rec, h11, h21 in DKMMR_RECORDS:
        label = f"{rec}/corrected"
        if which and label not in which:
            continue
        points = [tuple(r) for r in anc.rows(rec, "points")]
        heights = anc.rows(rec, "corrected_heights", cast=Fraction)[0]
        op = anc.rows(rec, "kklt_basis")[0]
        cox = anc.rows(rec, "target_volumes")[0]
        o7 = None
        if slot == "D1":
            t = parity_bits(points[1])
            o7 = [i for i in range(1, len(heights)) if parity_bits(points[i]) == t]
        yield {"slot": slot, "record": rec, "phase": "corrected", "label": label,
               "h11": h11, "h21": h21, "points": points, "heights": heights,
               "dual": [tuple(r) for r in anc.rows(rec, "dual_points")],
               "op": op, "so8": [i for i, c in zip(op, cox) if c == 6],
               "o7": o7, "o3_given": None,
               "M": anc.rows(rec, "M_vec")[0], "K": anc.rows(rec, "K_vec")[0]}
    table = mmns_table(checked_path("mmns"))
    for slot, name in MMNS_RECORDS:
        row = mmns_row(table, name)
        for state in ("AdS", "dS"):
            label = f"{name}/{state}"
            if which and label not in which:
                continue
            o3 = [list(map(int, a)) for a in row["O3s"]]
            yield {"slot": slot, "record": name, "phase": state, "label": label,
                   "h11": int(row["h11"]), "h21": int(row["h21"]),
                   "points": [tuple(int(x) for x in p) for p in row["points"]],
                   "heights": [Fraction(int(x)) for x in row[f"heights {state}"]],
                   "dual": [tuple(int(x) for x in p) for p in row["dual points"]],
                   "op": sorted(int(i) for i in row[f"pure rigids {state}"]),
                   "so8": None, "o7": sorted(int(i) for i in row["O7s"]),
                   "o3_given": sum(a[3] for a in o3),
                   "M": [int(x) for x in row["M vector"]], "K": [int(x) for x in row["K vector"]]}


def explicit_minor(G, idx):
    """First nonzero 2x2 minor in a fixed scan order (principal first)."""
    n = len(idx)
    for a, b in combinations(range(n), 2):
        d = G[a][a] * G[b][b] - G[a][b] * G[b][a]
        if d:
            return {"rows": [idx[a], idx[b]], "cols": [idx[a], idx[b]],
                    "entries": [int(G[a][a]), int(G[a][b]), int(G[b][a]), int(G[b][b])], "det": int(d)}
    for a, b in combinations(range(n), 2):
        for c, d_ in combinations(range(n), 2):
            d = G[a][c] * G[b][d_] - G[a][d_] * G[b][c]
            if d:
                return {"rows": [idx[a], idx[b]], "cols": [idx[c], idx[d_]],
                        "entries": [int(G[a][c]), int(G[a][d_]), int(G[b][c]), int(G[b][d_])],
                        "det": int(d)}
    return None


def _lp_solve(N, rows, lower, cap_rows=()):
    """Feasibility/max-positivity LP in coefficient space (floats, HiGHS)."""
    k = N.shape[1]
    B = np.array([[float(x) for x in r] for r in rows]) @ N if rows else np.zeros((0, k))
    m = len(cap_rows)
    # variables: c (k, free) then t (m, 0..1); maximize sum t
    A_ub, b_ub = [], []
    for i, r in enumerate(B):
        A_ub.append(list(-r) + [0.0] * m)
        b_ub.append(-float(lower[i]))
    for j, idx in enumerate(cap_rows):
        A_ub.append(list(-B[idx]) + [1.0 if q == j else 0.0 for q in range(m)])
        b_ub.append(0.0)
    res = linprog([0.0] * k + [-1.0] * m, A_ub=np.array(A_ub) if A_ub else None,
                  b_ub=np.array(b_ub) if b_ub else None,
                  bounds=[(None, None)] * k + [(0, 1)] * m, method="highs")
    return res


def contraction_cert(ring, P, cones, walls, active, s, wall_face_dim, gram_rays, want_psi=False):
    """Exact toric certificate that the prime surface S = D_s|X contracts to a point.

    Find a divisor J = sum psi_rho D_rho with
      (i)   J nef on the ambient: J.V(tau) >= 0 on every wall tau;
      (ii)  J|S numerically trivial: J.D_j.S = 0 for every ray j meeting S
            (the restricted span carries a nondegenerate form by Hodge index);
      (iii) phi_J finite on X n O(sigma) for every torus orbit with s not in
            sigma, dim sigma <= 2 and O(sigma) meeting X: either the face of
            the polytope P_J dual to sigma has full dimension 4 - dim sigma,
            or sigma lies in a 2-face and that face together with the dual
            edge direction spans sigma-perp (see the 2-face pass below).
    Then phi_J restricted to X contracts exactly the curves of S, so S goes to
    a point. Phase 1 maximizes the set of walls with J.V(tau) > 0 among
    J satisfying (i)-(ii) (the relative interior of that face of the nef cone),
    phase 2 fixes the zero walls exactly and rescales, psi is rationalized and
    every condition is rechecked in exact arithmetic. INFEASIBLE / NOT_BIG are
    inconclusive for X (the CY Kaehler cone can exceed the ambient one).
    """
    pos = {r: k for k, r in enumerate(active)}
    n = len(active)
    eq_rows = []
    for j in gram_rays:
        row = [Fraction(0)] * n
        for rho in active:
            v = ring.kappa(rho, j, s)
            if v:
                row[pos[rho]] += v
        eq_rows.append(row)
    wall_list = sorted(walls)
    wrows = []
    for wall in wall_list:
        row = [Fraction(0)] * n
        for rho in set(wall) | ring.link[frozenset(wall)]:
            row[pos[rho]] += ring.A(rho, *wall)
        wrows.append(row)
    basis = nullspace_q(eq_rows, n)
    if not basis:
        return {"status": "INFEASIBLE"}
    N = np.array([[float(x) for x in b] for b in basis]).T
    relevant = [i for i, w in enumerate(wall_list) if s not in w and wall_face_dim[w] <= 2]
    # maximize positivity on every wall, so J lies in the relative interior of its nef face
    res = _lp_solve(N, wrows, [0] * len(wrows), list(range(len(wrows))))
    if res.status != 0:
        return {"status": "INFEASIBLE" if res.status == 2 else f"LP_STATUS_{res.status}"}
    vals = (np.array([[float(x) for x in r] for r in wrows]) @ N) @ res.x[:N.shape[1]]
    zero = [i for i, v in enumerate(vals) if v <= 1e-7]
    basis2 = nullspace_q(eq_rows + [wrows[i] for i in zero], n)
    if not basis2:
        return {"status": "NOT_BIG", "zero_walls": len(zero)}
    N2 = np.array([[float(x) for x in b] for b in basis2]).T
    keep = [i for i in range(len(wrows)) if i not in set(zero)]
    res2 = _lp_solve(N2, [wrows[i] for i in keep], [1] * len(keep))
    if res2.status != 0:
        return {"status": "ROUNDING_FAILED", "phase": 2}
    c = [Fraction(float(x)).limit_denominator(10 ** 6) for x in res2.x[:N2.shape[1]]]
    psi = [sum(b[k] * c[j] for j, b in enumerate(basis2)) for k in range(n)]
    for row in eq_rows:
        if sum(a * q for a, q in zip(row, psi) if a) != 0:
            return {"status": "ROUNDING_FAILED", "phase": "eq"}
    wall_val = [sum(a * q for a, q in zip(row, psi) if a) for row in wrows]
    if min(wall_val) < 0:
        return {"status": "ROUNDING_FAILED", "phase": "nef"}
    # polytope vertices m_C: <m_C, v_rho> = -psi_rho on the rays of C
    psi_of = {r: psi[pos[r]] for r in active}
    mC = {cone: solve_q([P.points[i] for i in cone], [-psi_of[i] for i in cone]) for cone in cones}
    by_face = {}
    for cone in cones:
        for k in range(0, 3):
            for sub in combinations(cone, k):
                by_face.setdefault(frozenset(sub), []).append(cone)
    # Orbit test. phi_J on O(sigma) is the quotient by a subtorus T' whose
    # character annihilator is lin(F_sigma) (F_sigma = face of P_J dual to
    # sigma). Strict pass: T' trivial (dim F_sigma = 4 - |sigma|), so phi_J is
    # finite on all of O(sigma), hence on X n O(sigma). 2-face pass: when the
    # minimal face of sigma is a 2-face Theta, the equation of X restricted to
    # O(sigma) is a polynomial in the single character chi^{m_e}, m_e the
    # direction of the dual edge Theta*, so X n O(sigma) is a finite union of
    # translates of K = ker chi^{m_e}; phi_J is finite there iff Lie T' and
    # Lie K meet only in 0, i.e. lin(F_sigma) + R m_e is all of sigma-perp.
    # No genericity of the complex structure is used in either pass.
    failures, relaxed = [], 0
    for sigma, cs in by_face.items():
        if s in sigma:
            continue
        common = frozenset.intersection(*(P.tight[i] for i in sigma)) if sigma else frozenset()
        fdim = 4 - rank_q([P.normals[k] for k in common]) if common else 4
        if sigma and fdim > 2:
            continue  # X does not meet O(sigma)
        base = mC[cs[0]]
        diffs = [[x - y for x, y in zip(mC[c_], base)] for c_ in cs[1:]]
        need = 4 - len(sigma)
        if (rank_q(diffs) if diffs else 0) == need:
            continue
        if sigma and fdim == 2:
            u1, u2 = sorted(common)[:2]
            m_e = [x - y for x, y in zip(P.normals[u1], P.normals[u2])]
            if rank_q(diffs + [m_e]) == need:
                relaxed += 1
                continue
        failures.append(sorted(sigma))
    den = math.lcm(*(q.denominator for q in psi))
    out = {"psi_denominator_digits": len(str(den)), "zero_walls": len(zero), "walls": len(wrows),
           "zero_walls_without_s_meeting_X": sum(1 for i in zero if i in set(relevant)),
           "orbits_checked": sum(1 for f in by_face if s not in f), "orbits_passed_by_2face_rule": relaxed}
    if want_psi:
        out["psi"] = [str(q) for q in psi]
    if failures:
        return {"status": "NOT_BIG", **out, "not_big_examples": failures[:5]}
    return {"status": "CERTIFIED", **out}


def p2_phase_screen(P, op, h11, active):
    """Phase-independent screen for P^2 point walls at 2-face-interior points.

    A 2-face-interior point s meets only rays inside its 2-face, and D_s|_X is
    1+l*(dual edge) disjoint toric surfaces whose fan is s's star inside the
    2-face. The surface is P^2 (restriction rank one) in some fine triangulation
    of that 2-face iff three lattice points a, b, c of the face span a triangle
    whose only non-vertex lattice point is s. This enumerates every such triple,
    so an empty result is a certificate for all fine 2-face triangulations
    (regularity of a completion is not needed for the negative statement).
    """
    out = []
    faces = {}
    for i in range(1, len(P.points)):
        if P.face_dim[i] == 2:
            faces.setdefault(P.tight[i], []).append(i)
    for tight, interior in faces.items():
        members = [i for i in range(1, len(P.points)) if tight <= P.tight[i]]
        base = P.points[members[0]]
        diffs = [tuple(p - q for p, q in zip(P.points[i], base)) for i in members]
        # two coordinates on which the face's direction space projects isomorphically
        pair = None
        for a, b in combinations(range(4), 2):
            if rank_q([[d[a], d[b]] for d in diffs]) == 2:
                pair = (a, b)
                break
        xy = {i: (P.points[i][pair[0]], P.points[i][pair[1]]) for i in members}

        def orient(p, q, r):
            return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

        for s in interior:
            g = P.dual_interior_count(s)
            hits = []
            others = [i for i in members if i != s]
            for a, b, c in combinations(others, 3):
                A, B, C = xy[a], xy[b], xy[c]
                area = orient(A, B, C)
                if area == 0:
                    continue
                sgn = 1 if area > 0 else -1
                S = xy[s]
                if not (sgn * orient(A, B, S) > 0 and sgn * orient(B, C, S) > 0 and sgn * orient(C, A, S) > 0):
                    continue
                clean = True
                for q in others:
                    if q in (a, b, c):
                        continue
                    Q = xy[q]
                    if sgn * orient(A, B, Q) >= 0 and sgn * orient(B, C, Q) >= 0 and sgn * orient(C, A, Q) >= 0:
                        clean = False
                        break
                if clean:
                    rest = sorted(set(op) - {a, b, c, s})
                    hits.append({"triangle": [a, b, c],
                                 "barycentre": all(3 * x == y1 + y2 + y3 for x, y1, y2, y3 in
                                                   zip(P.points[s], P.points[a], P.points[b], P.points[c])),
                                 "op_rank_without_star": class_rank(active, P.points, rest),
                                 "strict_ready": class_rank(active, P.points, rest) == h11 - 1})
            out.append({"ray": s, "components": 1 + g, "p2_triangles": hits})
    return out


def audit_phase(ph, lp=True):
    out = {k: ph[k] for k in ("slot", "record", "phase", "label", "h11", "h21")}
    P = Reflexive(ph["points"], ph["dual"])
    h11c, h21c = P.hodge()
    out["hodge_recomputed"] = [h11c, h21c]
    out["hodge_match"] = (h11c, h21c) == (ph["h11"], ph["h21"])
    nh = len(ph["heights"])
    active = [i for i in range(1, len(P.points)) if P.face_dim[i] <= 2]
    if active != list(range(1, nh)):
        raise ValueError("height vector does not cover exactly origin + non-facet-interior points")
    cones, walls, vol, hull_strategies = star_triangulation(P.points, ph["heights"], active, P.normals)
    fan_key = json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":"))
    out["fan"] = {"cones": len(cones), "walls": len(walls), "normalized_volume": vol,
                  "active_rays": len(active), "sha256": hashlib.sha256(fan_key.encode()).hexdigest(),
                  "certificate": "per-facet exact lifting inequality per cone, per-facet and total volume, wall pairing, fineness",
                  "hull_strategy_facets": hull_strategies}
    ring = Ring(P.points, cones)
    split = {i: 1 + P.dual_interior_count(i) for i in active
             if P.face_dim[i] == 2 and P.dual_interior_count(i) > 0}
    out["favorable"] = not split
    out["split_rays"] = {str(k): v for k, v in sorted(split.items())}
    # triple numbers and integrality
    cubes, c2 = {}, {}
    nonint = 0
    for s in active:
        cubes[s] = ring.kappa(s, s, s)
        c2[s] = ring.c2_dot(s)
        if cubes[s].denominator != 1 or c2[s].denominator != 1:
            nonint += 1
    braun_mismatch = []
    for s in active:
        chi = (2 * cubes[s] + c2[s]) / 12
        h = P.braun(s)
        if chi != h[0] - h[1] + h[2]:
            braun_mismatch.append(s)
    out["nonintegral_rays"] = nonint
    out["chi_vs_braun_mismatch"] = braun_mismatch
    wall_face_dim = {}
    for w in walls:
        common = P.tight[w[0]] & P.tight[w[1]] & P.tight[w[2]]
        wall_face_dim[w] = 4 - (rank_q([P.normals[k] for k in common]) if common else 0)
    h11 = ph["h11"]
    pure_rigid = [s for s in active if P.braun(s) == (1, 0, 0)]
    marks = []
    for s in active:
        nb = ring.neighbours(s)
        idx = [s] + nb
        G = [[ring.kappa(i, j, s) for j in idx] for i in idx]
        meet = {idx[a] for a in range(len(idx)) if any(G[a][b] for b in range(len(idx)))}
        meet.discard(s)
        keep = [a for a in range(len(idx)) if any(G[a][b] for b in range(len(idx)))]
        Gk = [[G[a][b] for b in keep] for a in keep]
        idxk = [idx[a] for a in keep]
        r = rank_q(Gk) if Gk else 0
        npos, nneg, nzero = inertia_q(Gk) if Gk else (0, 0, 0)
        minor = explicit_minor(Gk, idxk) if r >= 2 else None
        disjoint_pub = sorted(set(ph["op"]) - meet - {s})
        disjoint_all = sorted(set(active) - meet - {s})
        disjoint_rigid = sorted(set(pure_rigid) - meet - {s})
        d_pub = class_rank(active, P.points, disjoint_pub)
        d_all = class_rank(active, P.points, disjoint_all)
        d_rigid = class_rank(active, P.points, disjoint_rigid)
        toric_dim = len(active) - 4
        if d_all > toric_dim - r:
            raise ValueError(f"kernel bound violated at ray {s}")
        h = P.braun(s)
        chi_o = (2 * cubes[s] + c2[s]) / 12
        kssj = {j: G[0][idx.index(j)] for j in meet}
        irreducible = s not in split
        weak_dp = (irreducible and h == (1, 0, 0) and cubes[s] > 0 and chi_o == 1
                   and all(v <= 0 for v in kssj.values()))
        dp = weak_dp and all(v < 0 for v in kssj.values())
        rec = {"ray": s, "face_dim": P.face_dim[s], "braun": list(h), "split_components": split.get(s, 1),
               "S3": int(cubes[s]), "c2S": int(c2[s]), "chi_O": str(chi_o),
               "chi_top": int(c2[s] + cubes[s]),
               "n_meet": len(meet), "gram_dim": len(idxk), "rank": r,
               "inertia": [npos, nneg, nzero], "minor": minor,
               "gram": [[int(x) for x in row] for row in Gk], "gram_rays": idxk,
               "d_pub": d_pub, "d_rigid": d_rigid, "d_all": d_all,
               "kernel_dim_toric": toric_dim - r,
               "deficit_strict": (h11 - 1) - d_pub,
               "deficit_generalized": (h11 - r) - d_pub,
               "deficit_generalized_rigid": (h11 - r) - d_rigid,
               "weak_dP_filter": weak_dp, "dP_filter": dp, "contraction": None}
        if lp and weak_dp:
            rec["contraction"] = contraction_cert(ring, P, cones, walls, active, s, wall_face_dim, idxk)
        marks.append(rec)
    out["marks"] = marks
    out["p2_phase_screen"] = p2_phase_screen(P, ph["op"], h11, active)
    # split components: every toric pairing must be divisible by the component count
    out["split_component_divisibility"] = {
        str(m["ray"]): all(x % m["split_components"] == 0 for row in m["gram"] for x in row)
        for m in marks if m["split_components"] > 1}
    # Lefschetz curvature check: sum chi_top(O7) + N_O3 = 2 (2 + h11 + h21)
    if ph["o7"] is not None:
        chi_sum = sum(c2[s] + cubes[s] for s in ph["o7"])
        target = 2 * (2 + ph["h11"] + ph["h21"])
        out["lefschetz"] = {"o7_rays": ph["o7"], "sum_chi_top_O7": int(chi_sum),
                            "target_2(2+h11+h21)": target,
                            "N_O3_implied": int(target - chi_sum),
                            "N_O3_published_list": ph["o3_given"]}
    out["L_budget"] = str(Fraction(2 + ph["h11"] + ph["h21"], 2))
    out["Q_flux"] = str(-Fraction(dot(ph["M"], ph["K"]), 2))
    return out


def summarize(rows):
    """Phase-level counts derived from per-mark rows."""
    summ = []
    for ph in rows:
        irr = [m for m in ph["marks"] if m["split_components"] == 1]
        summ.append({
            "label": ph["label"], "slot": ph["slot"], "h11": ph["h11"],
            "prime_marks": len(ph["marks"]),
            "irreducible_marks": len(irr),
            "rank_ge2_irreducible": sum(1 for m in irr if m["rank"] >= 2),
            "rank_le1_irreducible": sum(1 for m in irr if m["rank"] <= 1),
            "hodge_violations": sum(1 for m in irr if m["inertia"][0] != 1 or m["inertia"][0] + m["inertia"][1] != m["rank"]),
            "min_deficit_strict": min(m["deficit_strict"] for m in ph["marks"]),
            "min_deficit_generalized": min(m["deficit_generalized"] for m in ph["marks"]),
            "zero_generalized_deficit_marks": [m["ray"] for m in ph["marks"] if m["deficit_generalized"] <= 0],
            "weak_dP_marks": [m["ray"] for m in ph["marks"] if m["weak_dP_filter"]],
            "certified_contractions": [m["ray"] for m in ph["marks"]
                                       if m["contraction"] and m["contraction"]["status"] == "CERTIFIED"],
        })
    return summ


def sample_marks(rows, k=100, seed=24):
    pool = [(ph["label"], m["ray"]) for ph in rows for m in ph["marks"]]
    rng = random.Random(seed)
    return sorted(rng.sample(pool, k))


if __name__ == "__main__":
    import sys
    which = set(sys.argv[2:]) or None
    rows = [audit_phase(ph) for ph in load_phases(which)]
    with open(sys.argv[1], "w") as handle:
        json.dump(rows, handle, allow_nan=False, separators=(",", ":"))
