"""Task 2: every FRST of the P39 polytope, with tau_* on each.

The P39 polytope is the convex hull of the eleven pinned rays of (B.46)-(B.47).
It is identified in the Sage/Kreuzer-Skarke 3D list (polytopes_db-20170220) as
index 744 (and the polar of index 743), by an explicit GL(3,Z) map
(polytopes3d.equivalent); the QSM/Bies numbering "#39" is not Sage's order
(Sage index 39 is a different polytope), see decisions.tsv.

Enumeration (complete): fine triangulations of each facet by the advancing-front
search in frst.py, cross-checked by an independent brute force over all subsets
of unimodular facet triangles with the right total area and pairwise disjoint
interiors; every combination is glued, its regularity decided exactly, and
tau_* computed by exact vertex enumeration and an exact Handelman certificate.
Writes results/p39_frst.json.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Fr
from itertools import combinations, product

import frst
import p39_data as P
import polytopes3d as PP
import taustar as ts
from toric3d import SmoothFan

HERE = os.path.dirname(os.path.abspath(__file__))


def brute_force_facet(F):
    """All fine triangulations of facet F by subset search (independent of the front search)."""
    tris = [t for t in combinations(sorted(F.idx), 3) if abs(F.orient(*t)) == 1]
    area = F.normalized_area()
    ccw = [t if F.orient(*t) > 0 else (t[0], t[2], t[1]) for t in tris]
    out = []
    for sub in combinations(range(len(ccw)), area):
        ts_ = [ccw[i] for i in sub]
        if all(F.disjoint(a, b) for a, b in combinations(ts_, 2)):
            used = {v for t in ts_ for v in t}
            if used == set(F.idx):
                out.append(tuple(sorted(tuple(sorted(t)) for t in ts_)))
    return sorted(set(out))


def identify():
    L = PP.load_list()
    poly = frst.Polytope3(P.P39_RAYS)
    verts = [P.P39_RAYS[i] for i in poly.vertices]
    a744 = PP.equivalent(verts, list(L[744]))
    pol743 = PP.polar_vertices(L[743])
    a743 = PP.equivalent(verts, pol743)
    sage39 = L[39]
    return {"sage_index_fan": 744, "map_to_744": a744, "sage_index_polar": 743, "map_to_polar_743": a743,
            "sage_index_39_is_different": PP.equivalent(verts, list(sage39)) is None,
            "sage39_vertices": [list(v) for v in sage39]}


def main():
    ident = identify()
    poly = frst.Polytope3(P.P39_RAYS)
    autos = frst.automorphisms(poly.points, poly.vertices)
    per = [F.triangulations() for F in poly.F]
    brute = [brute_force_facet(F) for F in poly.F]
    agree = [sorted(a) == sorted(b) for a, b in zip(per, brute)]
    pinned = sorted(tuple(sorted(c)) for c in P.p39_cones())
    rows = []
    for combo in product(*per):
        cones = tuple(sorted({c for tr in combo for c in tr}))
        fan = SmoothFan(poly.points, cones)
        pr = ts.problem_from_fan(fan)
        walls = [list(c) for c in pr["wall_classes"]]
        st, cert = ts.projectivity(walls)
        row = {"cones_1based": [[i + 1 for i in c] for c in cones], "projective": st == "projective",
               "is_pinned_16A_fan": list(cones) == pinned}
        if st == "projective":
            for name, curves in (("mori", pr["mori"]), ("walls", pr["wall_classes"])):
                r = ts.solve_tau(pr["Q"], [list(c) for c in curves], exact_vertices=True)
                row[name] = {"tau_star": str(r["tau_vertex_min"]), "tau_ub": str(r["tau_ub"]),
                             "tau_lb": str(r["tau_lb"]), "certified_exact": r["certified_exact"],
                             "n_vertices_of_P": r["n_vertices"], "n_curves": len(curves),
                             "minimizers_basis": [[str(x) for x in v] for v in r["minimizers"]],
                             "binding": [[[i + 1 for i in t] for t in pr["wall_taus"][tuple(curves[k])]]
                                         for k in r["binding"]]}
            row["basis_rays_1based"] = [b + 1 for b in pr["basis"]]
            row["mori_generators_basis"] = [list(c) for c in pr["mori"]]
            row["n_wall_classes"] = len(walls)
            row["Kbar3"] = fan.kbar3()
            row["c1c2"] = fan.c1c2()
            row["ample_witness_basis"] = [str(x) for x in cert]
        else:
            row["farkas"] = [str(x) for x in cert]
        rows.append(row)
    out = {
        "identification": ident,
        "facets": [{"normal": list(m), "points_1based": [i + 1 for i in on]} for m, on in poly.facets],
        "facet_fine_triangulation_counts": [len(x) for x in per],
        "brute_force_counts": [len(x) for x in brute], "brute_force_agrees": all(agree),
        "n_automorphisms": len(autos),
        "n_fine_star_triangulations": len(rows),
        "n_frst": sum(r["projective"] for r in rows),
        "frsts": rows,
        "completeness": "complete: all fine triangulations of every facet (two independent enumerations), "
                        "all combinations glued, regularity decided exactly",
    }
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "p39_frst.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    print(json.dumps({k: v for k, v in out.items() if k != "frsts"}, indent=1))
    for r in rows:
        print(r["projective"], r["is_pinned_16A_fan"], r.get("mori", {}).get("tau_star"), r.get("walls", {}).get("tau_star"))


if __name__ == "__main__":
    main()
