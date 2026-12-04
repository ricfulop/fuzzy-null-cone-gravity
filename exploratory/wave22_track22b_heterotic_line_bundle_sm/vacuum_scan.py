"""Amendment A02, part 2: exhaustive scan of singlet-VEV sets S (subsets of the downstairs singlet
charges) for every C2-PASS model.

  uv run --isolated --no-project --with scipy==1.14.1 --with sympy==1.13.3 python -I -B vacuum_scan.py

For each S the script records:
  * theta_broken     some charge in S has theta . q != 0 (no massless U(1) left in Lambda_S);
  * dflat            exists slope vector mu = K s (s in R^4) with mu = -sum_S c_alpha q_alpha, c > 0.
                     Certified by an exact rational witness (c, mu).  Because every C2-PASS model has
                     an FI-zero point t* with kappa a local diffeomorphism there (Jacobian 16(J-I),
                     det != 0), a cone witness implies a real Kahler point near t* (inverse function
                     theorem; slopes scale linearly along the cone).  Infeasibility is numerical (LP).
                     For m4/m5 t* is the algebraic point of amendment A01; the argument is the same.
  * fflat_pert       no directed cycle in S (no gauge-invariant monomial of VEV fields) and no
                     present non-VEV singlet chi with  q_chi in -Semigroup(S) + Z(1..1)  (no linear
                     term).  Non-perturbative F-terms are not analysed (OPEN).
  * tier A (EXACT with Lambda_S), PERTP counts, Yukawa ranks (PERTP), matter parity.
Writes results/vacuum_scan.json.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from itertools import combinations

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.optimize import linprog  # noqa: E402

from candidates import AGLP_7862_Z2Z2, BCL_V0  # noqa: E402
from selection import (anomaly_vector, classify_ops, collect, hd_scenarios, instanton_lattice_rows,  # noqa: E402
                       lattice, operator_instances, pert_allowed, remnant_group, tier_a, yukawa_ranks)
from task4 import matter_parity, singlet_edges  # noqa: E402
from task4b import edge_charge, theta_direction  # noqa: E402

DIAG = (1, 1, 1, 1, 1)


def has_directed_cycle(edges):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, []).append(b)
    color = {}

    def dfs(u):
        color[u] = 1
        for v in adj.get(u, []):
            if color.get(v) == 1:
                return True
            if color.get(v) is None and dfs(v):
                return True
        color[u] = 2
        return False

    return any(color.get(u) is None and dfs(u) for u in list(adj))


def dflat_witness(ks, S):
    """LP: K s + sum c_a q_a = 0, c_a >= 1.  Return exact rational witness or None."""
    K = np.array([list(k) for k in ks], dtype=float)        # 5 x 4, mu = K s
    Q = np.array([edge_charge(*e) for e in S], dtype=float).T  # 5 x |S|
    n_s, n_c = 4, len(S)
    A_eq = np.hstack([K, Q])
    b_eq = np.zeros(5)
    bounds = [(None, None)] * n_s + [(1, None)] * n_c
    res = linprog(np.zeros(n_s + n_c), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if res.status != 0:
        return None
    # exact certification: fix c to rationals, solve K s = -Q c exactly
    c = [Fraction(x).limit_denominator(1000) for x in res.x[n_s:]]
    c = [max(x, Fraction(1)) for x in c]
    rhs = [-sum(Fraction(int(Q[i][j])) * c[j] for j in range(n_c)) for i in range(5)]
    Km = sp.Matrix([[int(x) for x in row] for row in K])
    sol = sp.Matrix(Km).gauss_jordan_solve(sp.Matrix([sp.Rational(r.numerator, r.denominator) for r in rhs]))
    try:
        s_vec, params = sol
    except Exception:  # noqa: BLE001
        return None
    s_vec = s_vec.subs({p: 0 for p in params})
    mu = [sum(Km[i, j] * s_vec[j] for j in range(4)) for i in range(5)]
    ok = all(sp.simplify(mu[i] - sp.Rational(rhs[i].numerator, rhs[i].denominator)) == 0 for i in range(5))
    if not ok:
        return None
    return {"c": [str(x) for x in c], "mu": [str(x) for x in mu], "s_particular": [str(x) for x in s_vec]}


def fflat_pert(fields, S):
    if has_directed_cycle(S):
        return False, "directed cycle among VEV charges"
    vev = [edge_charge(*e) for e in S]
    for f in fields:
        if f["kind"] != "1":
            continue
        q = tuple(f["charge"])
        a = q.index(1)
        b = q.index(-1)
        in_S = (a, b) in S
        # a field of the same charge as a VEV'd one counts as non-VEV only if extra copies exist
        if in_S and f["mult"] <= 1:
            continue
        if pert_allowed(q, vev):
            return False, f"linear term in singlet {list(q)}"
    return True, ""


def scan_model(ks, fields):
    theta = theta_direction(ks)
    inst = instanton_lattice_rows(ks)
    A = anomaly_vector(fields)
    tens, fivebars, fives, singlets = collect(fields)
    hd = sorted(hd_scenarios(fivebars))[0]
    ops = operator_instances(fields, hd)
    edges = singlet_edges(fields)
    rows = []
    for r in range(1, len(edges) + 1):
        for S in combinations(edges, r):
            S = list(S)
            if not any(sum(t * q for t, q in zip(theta, edge_charge(*e))) for e in S):
                continue
            w = dflat_witness(ks, S)
            if w is None:
                continue
            ff, why = fflat_pert(fields, S)
            vev = [edge_charge(*e) for e in S]
            gens = inst + [A] + vev
            hnf = lattice(gens)
            cl = classify_ops(ops, tuple(vev), hnf)
            v, bad = tier_a(cl)
            yr = yukawa_ranks(fields, hd, tuple(vev))
            mp, _ = matter_parity(fields, hd, [list(DIAG)] + [list(x) for x in hnf], vev)
            rows.append({"S": [list(e) for e in S], "dflat_witness": w, "fflat_pert": ff, "fflat_note": why,
                         "remnant": remnant_group(gens), "tier_a": v, "allowed_dim4": bad,
                         "dim4_pertP": {k: cl[k]["pertP"] for k in ("QLd", "LLe", "udd", "LHu")},
                         "dim5": {k: [cl[k]["pertP"], cl[k]["exact"], cl[k]["n"]] for k in ("QQQL", "udue")},
                         "mu_term": [cl["mu"]["pertP"], cl["mu"]["exact"]],
                         "yukawa_ranks_pertP": yr, "matter_parity": mp})
    return {"theta": theta, "hd": list(hd), "edges": [list(e) for e in edges], "vacua": rows}


def main():
    with open(os.path.join(HERE, "results", "scan.json")) as fh:
        scan = json.load(fh)
    models = dict(AGLP_7862_Z2Z2)
    models["bcl_v0"] = BCL_V0
    res = {}
    for name, ks in models.items():
        passes = scan[name]["c2_pass_configs"]
        if not passes:
            continue
        contents = {}
        for cfg in passes:
            key = tuple(sorted((tuple(f["charge"]), f["mult"]) for f in cfg["fields"] if f["kind"] == "1"))
            contents.setdefault(key, cfg)
        out = []
        for key, cfg in contents.items():
            out.append(scan_model(ks, cfg["fields"]))
        res[name] = {"n_singlet_contents": len(contents), "scans": out}
        for sc in out:
            vac = sc["vacua"]
            good = [r for r in vac if r["fflat_pert"]]
            tp = [r for r in good if r["tier_a"] == "PASS"]
            print(name, "theta", sc["theta"], "dflat theta-broken vacua:", len(vac), "pert F-flat:", len(good),
                  "tierA PASS among them:", len(tp))
            for r in tp:
                print("    PASS vacuum S=", r["S"], r["remnant"], "Yuk", r["yukawa_ranks_pertP"], "dim5", r["dim5"],
                      "MP", r["matter_parity"], "mu", r["mu_term"])
            if good and not tp:
                best = max(good, key=lambda r: (r["yukawa_ranks_pertP"].get("Yu", 0), r["yukawa_ranks_pertP"].get("Yd", 0)))
                print("    best Yukawa among F-flat vacua:", best["S"], best["yukawa_ranks_pertP"], best["tier_a"], best["allowed_dim4"])
    with open(os.path.join(HERE, "results", "vacuum_scan.json"), "w") as fh:
        json.dump(res, fh, indent=0, sort_keys=True, allow_nan=False)


if __name__ == "__main__":
    main()
