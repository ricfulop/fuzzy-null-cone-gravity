"""Explicit tuned instance of another n3 = 1 row in 17A's six-dimensional fan.

For rows with W3 a plane (n3 = 1), 17A's fan carries over with only the twist
ray changed: c = (-1, -1, -1, -n2, 4 - s9, 4 - s7) (derived from the linear
relations Z = E0 + E1 - n2 H, [t] = [x] - E1 - F2 + K - S9,
[s] = [y] + F1 + F2 + K - S7).  This script
  1. builds the fan from 17A's cone list with the new c ray and checks it with
     engine.check_fan (unimodular, closed pseudomanifold, opposite-sign walls)
     plus a one-cone covering test on random vectors, and the SR ideal, and
     checks that Q and every monomial of P are homogeneous in Cl(X);
  2. draws a seeded random instance: W2 of degree n2, d_i of the (3.4)/(3.8)
     degrees, with the graph tuning d9 = -d8 l - w m + p0 L9, d10 = l m + p0 L10
     (17A's plane, l, m, L9, L10 reused);
  3. runs the chart certificate of C (c_charts.chart) over QQ and the full-minor
     smoothness test of Y (smooth_subset.chart_unit) at p = 65521 on every
     z-free chart (Y lies in z != 0 by SR e0 z, e1 z).
Usage: row_instance.py n2 n3 s7 s9 seed [--charts-only|--smooth-only]
Writes row_instance_<row>.json (stage results are saved after each stage).
"""
import json
import random
import sys
import time
from itertools import combinations_with_replacement
from pathlib import Path

from ambient_twist import fan_for_row, homogeneity, load
from c_charts import chart
from paper_data import coefficient_degrees
from smooth_subset import chart_unit

HERE = Path(__file__).resolve().parent


def random_poly(rng, degree, lo=-4, hi=4):
    out = {}
    for combo in combinations_with_replacement(range(4), degree):
        e = [0, 0, 0, 0]
        for i in combo:
            e[i] += 1
        out[tuple(e)] = rng.randint(lo, hi)
    return out


def lin(t):
    return {tuple(int(i == k) for i in range(4)): t[k] for k in range(4) if t[k]}


def mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c}


def add(*ps):
    out = {}
    for p in ps:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def scale(p, s):
    return {e: s * c for e, c in p.items()}


def instance(row, seed):
    n2, n3, s7, s9 = row
    deg = coefficient_degrees(*row)
    rng = random.Random(seed)
    _, _, obs = load()
    p0, ell, m, L9, L10 = (lin(obs[k]) for k in ("plane", "ell", "m", "L9", "L10"))
    w = lin((1, 0, 0, 0))
    k = s7 - 4
    assert k == 1 and deg[10] - k == 1 and deg[9] == 2, "graph tuning implemented for linear l, m"
    coeffs = {i: random_poly(rng, deg[i]) for i in (1, 2, 3, 5, 6, 7, 8)}
    coeffs[9] = add(scale(mul(coeffs[8], ell), -1), scale(mul(w, m), -1), mul(p0, L9))
    coeffs[10] = add(mul(ell, m), mul(p0, L10))
    w2 = random_poly(rng, n2)
    return coeffs, w2, obs


def main(argv):
    n2, n3, s7, s9, seed = map(int, argv[:5])
    mode = argv[5] if len(argv) > 5 else "--all"
    row = (n2, n3, s7, s9)
    tag = "%d_%d_%d_%d" % row
    path = HERE / f"row_instance_{tag}.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    rays, cones, sr, hits, obs, _ = fan_for_row(*row)
    coeffs, w2, obs = instance(row, seed)
    res.update({"row": list(row), "seed": seed, "c_ray": list(rays["c"]),
                "n_cones": len(cones), "fan_check": "unimodular, closed, opposite-sign walls",
                "covering_counts": sorted(set(hits)),
                "homogeneity": homogeneity(rays, cones, row),
                "sr": [list(g) for g in sr],
                "W2": [[*e, c] for e, c in sorted(w2.items())],
                "coefficients": {str(i): [[*e, c] for e, c in sorted(p.items())]
                                 for i, p in sorted(coeffs.items())}})
    path.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    zfree = [c for c in cones if "z" not in c]
    if mode in ("--all", "--charts-only"):
        out = []
        for cone in zfree:
            r = chart(cone, coeffs, obs, w2=w2)
            out.append(r)
            print(json.dumps(r), flush=True)
        meet = [r for r in out if r["meets_C"]]
        res["C_charts"] = {"n": len(out), "meeting": len(meet),
                           "all_pass": all(r["P_in_J"] for r in out) and all(
                               r["prime"] and r["C_smooth"] and r["Y_smooth_along_C"]
                               and r["dimension"] == 2 for r in meet),
                           "charts": out}
        path.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    if mode in ("--all", "--smooth-only"):
        sm = []
        for i, cone in enumerate(zfree):
            t0 = time.time()
            u = chart_unit(cone, coeffs, w2=w2)
            sm.append({"index": i, "cone": sorted(cone), "unit": bool(u),
                       "seconds": round(time.time() - t0, 1)})
            print(json.dumps(sm[-1]), flush=True)
            res["smooth_65521"] = {"n": len(sm), "all_unit": all(s["unit"] for s in sm), "charts": sm}
            path.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
            if not u:
                break


if __name__ == "__main__":
    main(sys.argv[1:])
