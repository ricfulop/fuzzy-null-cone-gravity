"""tau_* scan over the QSM bases (Kbar^3 in {6, 10, 18, 30}) and over the FRSTs of P39.

Sampling rule (fixed, seeded, stated in the report):
  * every one of the 708 polytopes of the four families is visited (none skipped);
  * fine triangulations of each facet are enumerated exhaustively up to a cap of
    FACET_CAP per facet; if the product of the per-facet counts is <= EXHAUSTIVE_MAX,
    every fine star triangulation is built and its regularity decided exactly
    (ample class or Farkas certificate) -> the polytope is COMPLETE;
  * otherwise DRAWS seeded random height vectors (seed = polytope index) give
    regular FRSTs; non-fine draws are discarded; FRSTs equivalent under the
    lattice automorphisms of the polytope are merged; the first KEEP[Kbar^3]
    distinct classes in draw order are kept -> the polytope is SAMPLED.
For every kept FRST: tau_* on the Mori generators (brief definition) with an exact
feasible J (upper bound) and an exact Handelman certificate (lower bound); if the two
differ, recover() tries further exact Mori-feasible candidates (walls minimiser, more
starts) and the row records the recovery; the
all-torus-invariant-curve variant is certified equal whenever the Mori minimiser
satisfies J.C >= 1 on every wall class, and solved separately otherwise.

Usage: python tau_scan.py [family ...]    (appends to results/tau_scan_raw.jsonl)
       python tau_scan.py --redo-uncertified  (re-scan rows written before recover() existed)
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
from fractions import Fraction as Fr
from math import prod

import frst
import polytopes3d as PP
import taustar as ts
from toric3d import SmoothFan

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "results", "tau_scan_raw.jsonl")
FACET_CAP = 2000
EXHAUSTIVE_MAX = 48
DRAWS = 300
KEEP = {30: 12, 18: 12, 10: 6, 6: 6}
FAMILIES = (30, 18, 10, 6)


def families():
    L = PP.load_list()
    fam = {k: [] for k in FAMILIES}
    for n, v in enumerate(L):
        pol = PP.polar_vertices(v)
        k3 = 2 * len(PP.boundary_points(pol)) - 4
        if k3 in fam:
            fam[k3].append(n)
    return L, fam


def fstr(x):
    return str(Fr(x))


def feasible(curves, J):
    return all(sum(Fr(a) * b for a, b in zip(c, J)) >= 1 for c in curves)


def recover(Q, mori, walls, r):
    """Close a gap tau_ub > tau_lb left by the local upper-bound walk.

    q is indefinite (Lorentzian), so the successive-linearisation walk can stop at a
    non-global vertex while the exact Handelman lower bound is already tight.  Runs only
    when the first solve is not certified, so certified rows are unchanged.  Deterministic
    candidates, each accepted only if exactly Mori-feasible:
      1. the exact minimiser of the walls problem (every Mori generator is a wall class,
         so it is Mori-feasible; its value is >= tau_*(Mori));
      2. the Mori upper-bound walk with 32 starts for seeds 1, 2, 3.
    Certification still requires value == the exact lower bound."""
    rw = ts.solve_tau(Q, walls)
    steps = []

    def take(J, label):
        nonlocal r
        if J is not None and feasible(mori, J):
            val = ts.qval(Q, J) / 2
            if val < r["tau_ub"]:
                r = dict(r, tau_ub=val, J_ub=J)
                steps.append(label)
        r["certified_exact"] = r.get("tau_lb") is not None and r["tau_lb"] == r["tau_ub"]
        return r["certified_exact"]

    if not take(rw["J_ub"], "walls minimiser"):
        for seed in (1, 2, 3):
            ub = ts.upper_bound(Q, mori, starts=32, seed=seed)
            if take(ub["J"] if ub else None, f"upper-bound walk seed {seed}, 32 starts"):
                break
    r["binding"] = [i for i, c in enumerate(mori) if sum(Fr(a) * b for a, b in zip(c, r["J_ub"])) == 1]
    return r, rw, steps


def analyse(poly, cones, k3_expected):
    fan = SmoothFan(poly.points, cones)
    k3 = fan.kbar3()
    assert k3 == k3_expected, (k3, k3_expected)
    pr = ts.problem_from_fan(fan)
    walls = [list(c) for c in pr["wall_classes"]]
    status, cert = ts.projectivity(walls)
    rec = {"projective": status == "projective", "h11": fan.n - 3, "n_wall_classes": len(walls),
           "n_mori": len(pr["mori"]), "c1c2": fan.c1c2()}
    if status != "projective":
        rec["farkas"] = [fstr(x) for x in cert]
        return rec
    mori = [list(c) for c in pr["mori"]]
    r = ts.solve_tau(pr["Q"], mori)
    rw = None
    if not r["certified_exact"] and r.get("tau_ub") is not None:
        ub0 = r["tau_ub"]
        r, rw, steps = recover(pr["Q"], mori, walls, r)
        rec["recovery"] = {"first_tau_ub": fstr(ub0), "steps": steps, "closed": bool(r["certified_exact"])}
    J = r["J_ub"]
    rec["tau_mori"] = fstr(r["tau_ub"])
    rec["tau_mori_lb"] = fstr(r["tau_lb"]) if r["tau_lb"] is not None else None
    rec["certified"] = bool(r["certified_exact"])
    rec["lb_status"] = r["lb_status"]
    rec["J_basis"] = [fstr(x) for x in J]
    rec["basis_rays"] = pr["basis"]
    # binding Mori generators, reported as the torus-invariant curves (2-cones) in their class
    bind = r["binding"]
    rec["binding_mori"] = [[list(t) for t in pr["wall_taus"][tuple(mori[i])]] for i in bind]
    rec["n_binding"] = len(bind)
    wall_ok = all(sum(Fr(a) * b for a, b in zip(c, J)) >= 1 for c in walls)
    if wall_ok and rec["certified"]:
        rec["tau_walls"] = rec["tau_mori"]
        rec["tau_walls_certified"] = True
        rec["walls_method"] = "mori minimiser feasible on all walls"
    else:
        if rw is None:
            rw = ts.solve_tau(pr["Q"], walls)
        rec["tau_walls"] = fstr(rw["tau_ub"])
        rec["tau_walls_certified"] = bool(rw["certified_exact"])
        rec["walls_method"] = "separate solve"
    rec["kbar_basis"] = pr["kbar"]
    return rec


def scan_polytope(L, n, k3, rng_seed=None):
    t0 = time.time()
    pts = PP.boundary_points(L[n])
    poly = frst.Polytope3(pts)
    autos = frst.automorphisms(poly.points, poly.vertices)
    counts = []
    pers = []
    for F in poly.F:
        tl = F.triangulations(limit=FACET_CAP)
        counts.append(len(tl))
        pers.append(tl)
    capped = any(c >= FACET_CAP for c in counts)
    total = prod(counts)
    out = {"index": n, "kbar3": k3, "n_points": len(pts) + 1, "n_facets": len(poly.F),
           "facet_counts": counts, "facet_cap_hit": capped, "n_automorphisms": len(autos),
           "fine_star_upper": None if capped else total}
    frsts = []
    if not capped and total <= EXHAUSTIVE_MAX:
        out["mode"] = "exhaustive"
        from itertools import product as iprod
        seen = set()
        for combo in iprod(*pers):
            cones = tuple(sorted({c for tr in combo for c in tr}))
            key = frst.canonical(cones, autos)
            if key in seen:
                continue
            seen.add(key)
            frsts.append(cones)
        out["n_fine_star_classes"] = len(frsts)
    else:
        out["mode"] = "sampled"
        rng = random.Random(n if rng_seed is None else rng_seed)
        seen = set()
        nonfine = 0
        for d in range(DRAWS):
            cones, h = poly.sample_regular(rng)
            if cones is None:
                nonfine += 1
                continue
            key = frst.canonical(cones, autos)
            if key in seen:
                continue
            seen.add(key)
            frsts.append(cones)
            if len(frsts) >= KEEP[k3]:
                break
        out["draws_used"] = d + 1
        out["nonfine_draws"] = nonfine
    recs = []
    for cones in frsts:
        rec = analyse(poly, cones, k3)
        rec["cones"] = [list(c) for c in cones]
        recs.append(rec)
    out["frsts"] = recs
    out["points"] = [list(p) for p in poly.points]
    out["n_frst_classes_kept"] = sum(1 for r in recs if r["projective"])
    out["seconds"] = round(time.time() - t0, 2)
    return out


def done_indices():
    if not os.path.exists(RAW):
        return set()
    s = set()
    with open(RAW) as fh:
        for line in fh:
            s.add(json.loads(line)["index"])
    return s


def main(fams):
    os.makedirs(os.path.dirname(RAW), exist_ok=True)
    L, fam = families()
    done = done_indices()
    for k3 in fams:
        for n in fam[k3]:
            if n in done:
                continue
            out = scan_polytope(L, n, k3)
            with open(RAW, "a") as fh:
                fh.write(json.dumps(out, allow_nan=False) + "\n")
            taus = [Fr(r["tau_mori"]) for r in out["frsts"] if r["projective"]]
            print(k3, n, out["mode"], out["facet_counts"], "kept", len(out["frsts"]),
                  "min tau", str(min(taus)) if taus else None, "t", out["seconds"], flush=True)


def redo_uncertified():
    """Re-scan, in place, every stored polytope that has an uncertified projective row and no
    recovery record (rows written before recover() existed).  Certified rows are produced
    identically by the current code, so the file then equals a fresh run up to 'seconds'."""
    L, _ = families()
    with open(RAW) as fh:
        rows = [json.loads(line) for line in fh]
    redo = [i for i, r in enumerate(rows)
            if any(f["projective"] and not f["certified"] and "recovery" not in f for f in r["frsts"])]
    for i in redo:
        rows[i] = scan_polytope(L, rows[i]["index"], rows[i]["kbar3"])
        print("redo", rows[i]["kbar3"], rows[i]["index"],
              [(f["tau_mori"], f["certified"], f.get("recovery", {}).get("steps"))
               for f in rows[i]["frsts"] if "recovery" in f], flush=True)
    with open(RAW + ".tmp", "w") as fh:
        for r in rows:
            fh.write(json.dumps(r, allow_nan=False) + "\n")
    os.replace(RAW + ".tmp", RAW)


if __name__ == "__main__":
    if sys.argv[1:] == ["--redo-uncertified"]:
        redo_uncertified()
    else:
        fams = [int(x) for x in sys.argv[1:]] or list(FAMILIES)
        main(fams)
