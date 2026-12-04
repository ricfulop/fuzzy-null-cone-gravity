"""Erratum-33 reachability demonstration for Track 22B (part of the design gate).

1. The cohomology engine reproduces textbook cohomology:
   Bott on P^n, Kunneth on P1xP1, the quintic, a (2,2) elliptic curve in P1xP1 (a case where the
   Koszul map rank matters), a bicubic complete intersection in P^5 (two equations), and the
   tetraquadric (HRR, O_X, O(1,1,1,1)), plus Gamma-equivariant consistency (free action =>
   every character carries chi/|Gamma|; Serre duality).
2. The frozen C2 and C4 classifiers emit PASS and FAIL (STOP) on synthetic inputs built for that.
Writes results/reachability.json.
"""
from __future__ import annotations

import json
import os
import random
import sys
from math import comb

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from ambient import AmbientGroup, h_factor  # noqa: E402
from koszul import check_group_relations, ci_cohomology_e1, hypersurface_cohomology  # noqa: E402
from selection import classify_ops, lattice, operator_instances, tier_a  # noqa: E402
from spectrum import c2_matter  # noqa: E402
import tetraquadric as tq  # noqa: E402


def bott_pn():
    bad = []
    for n in (1, 2, 3):
        for d in range(-9, 9):
            t, dim = h_factor(n, d)
            exp0 = comb(n + d, n) if d >= 0 else 0
            expn = comb(-d - 1, n) if d <= -n - 1 else 0
            got0 = dim if t == 0 else 0
            gotn = dim if (t == n and n > 0) else 0
            if (got0, gotn) != (exp0, expn):
                bad.append((n, d))
    return {"cases": 3 * 18, "mismatches": bad}


def kunneth_p1p1():
    bad = []
    for a in range(-6, 7):
        for b in range(-6, 7):
            g = AmbientGroup((1, 1), (a, b))
            h = [0, 0, 0]
            if g.q is not None:
                h[g.q] = g.dim

            def h0(x):
                return x + 1 if x >= 0 else 0

            def h1(x):
                return -x - 1 if x <= -2 else 0
            exp = [h0(a) * h0(b), h1(a) * h0(b) + h0(a) * h1(b), h1(a) * h1(b)]
            if h != exp:
                bad.append((a, b))
    return {"cases": 13 * 13, "mismatches": bad}


def random_poly(dims, degs, seed, bound=30):
    from itertools import product as iprod
    from ambient import compositions
    rng = random.Random(seed)
    per = [list(compositions(d, n + 1, 0)) for n, d in zip(dims, degs)]
    poly = {}
    for mono in iprod(*per):
        c = rng.randint(-bound, bound)
        if c:
            poly[mono] = c
    return poly


def quintic():
    poly = random_poly((4,), (5,), 11)
    rows = []
    bad = []
    for k in range(-4, 5):
        r = hypersurface_cohomology((4,), (5,), (k,), poly)
        if k >= 0:
            exp = [comb(k + 4, 4) - (comb(k - 1, 4) if k >= 5 else 0), 0, 0, 0]
        else:
            kk = -k
            exp = [0, 0, 0, comb(kk + 4, 4) - (comb(kk - 1, 4) if kk >= 5 else 0)]
        if k == 0:
            exp = [1, 0, 0, 1]
        rows.append({"k": k, "h": r["h"], "expected": exp})
        if r["h"] != exp:
            bad.append(k)
    return {"rows": rows, "mismatches": bad}


def elliptic_curve():
    poly = random_poly((1, 1), (2, 2), 7)
    rows = []
    bad = []
    for (a, b) in [(0, 0), (1, 0), (2, 1), (1, -1), (2, -2), (3, -3), (-1, -2), (3, -1), (-2, 2), (0, -3)]:
        r = hypersurface_cohomology((1, 1), (2, 2), (a, b), poly)
        deg = 2 * a + 2 * b
        if (a, b) == (0, 0):
            exp = [1, 1]
        elif deg > 0:
            exp = [deg, 0]
        elif deg < 0:
            exp = [0, -deg]
        else:
            exp = [0, 0]   # generic degree-0 line bundle on an elliptic curve is non-trivial
        rows.append({"k": [a, b], "h": r["h"], "expected": exp, "map_needed": r["map_needed"]})
        if r["h"] != exp:
            bad.append((a, b))
    return {"rows": rows, "mismatches": bad}


def bicubic_p5():
    p1 = random_poly((5,), (3,), 21, bound=5)
    p2 = random_poly((5,), (3,), 22, bound=5)
    rows = []
    bad = []
    for k, exp in [(0, [1, 0, 0, 1]), (1, [6, 0, 0, 0]), (-1, [0, 0, 0, 6]), (2, [21, 0, 0, 0])]:
        r = ci_cohomology_e1((5,), [(3,), (3,)], (k,), [p1, p2])
        rows.append({"k": k, "h": r["h"], "expected": exp, "needs_higher": r["needs_higher_differentials"]})
        if r["h"] != exp or r["needs_higher_differentials"]:
            bad.append(k)
    return {"rows": rows, "mismatches": bad}


def tetraquadric_checks():
    poly, _ = tq.random_invariant_poly(20261203)
    rng = random.Random(5)
    bad_hrr = []
    bad_free = []
    bad_serre = []
    bad_rel = []
    n = 0
    tested = []
    while n < 120:
        k = tuple(rng.randint(-4, 4) for _ in range(4))
        if sum(k) % 2:
            continue
        n += 1
        tested.append(k)
        r = tq.line_cohomology(k, poly)
        h = r["h"]
        chi = h[0] - h[1] + h[2] - h[3]
        if chi != tq.euler_char(k):
            bad_hrr.append(k)
        for lab, hc in r["h_chi"].items():
            if 4 * (hc[0] - hc[1] + hc[2] - hc[3]) != tq.euler_char(k):
                bad_free.append((k, lab))
        rd = tq.line_cohomology(tuple(-x for x in k), poly)
        for lab in r["h_chi"]:
            if r["h_chi"][lab] != list(reversed(rd["h_chi"][lab])):
                bad_serre.append((k, lab))
        for kk in (k, tuple(a - 2 for a in k)):
            g = AmbientGroup(tq.DIMS, kk)
            if g.dim and not check_group_relations(g, tq.gamma_data()):
                bad_rel.append(kk)
    ox = tq.line_cohomology((0, 0, 0, 0), poly)
    o1 = tq.line_cohomology((1, 1, 1, 1), poly)
    return {
        "n_random_bundles": n,
        "hrr_mismatches": bad_hrr,
        "free_action_character_mismatches": bad_free,
        "serre_duality_mismatches": bad_serre,
        "group_relation_failures": bad_rel,
        "O_X": ox["h"], "O_X_H3_character": [lab for lab, v in ox["h_chi"].items() if v[3]],
        "O_1111": o1["h"],
    }


def synthetic_c2():
    def f(kind, comp, charge, mult):
        return {"kind": kind, "component": comp, "charge": charge, "mult": mult, "sector": []}
    mssm = [f("10", "Q", [1, 0, 0, 0, 0], 3), f("10", "u", [1, 0, 0, 0, 0], 3), f("10", "e", [1, 0, 0, 0, 0], 3),
            f("5b", "T", [0, 1, 1, 0, 0], 3), f("5b", "D", [0, 1, 1, 0, 0], 3),
            f("5b", "D", [0, 0, 0, 1, 1], 1), f("5", "D", [0, 0, 0, -1, -1], 1),
            f("1", "S", [1, -1, 0, 0, 0], 2)]
    extra_triplet = mssm + [f("5b", "T", [0, 0, 0, 1, 1], 1), f("5", "T", [0, 0, 0, -1, -1], 1)]
    two_higgs = mssm + [f("5b", "D", [0, 0, 0, 1, 1], 1), f("5", "D", [0, 0, 0, -1, -1], 1)]
    mirror = mssm + [f("10b", "Q", [-1, 0, 0, 0, 0], 1), f("10", "Q", [1, 0, 0, 0, 0], 1)]
    four_gen = [g if g["component"] not in ("Q", "u", "e") else dict(g, mult=4) for g in mssm]
    out = {}
    for name, flds in [("mssm", mssm), ("extra_triplet_pair", extra_triplet), ("two_higgs_pairs", two_higgs),
                       ("mirror_10_pair", mirror), ("four_families_in_10", four_gen)]:
        v, why = c2_matter(flds)
        out[name] = {"verdict": v, "reasons": why}
    return out


def synthetic_c4():
    def f(kind, comp, charge, mult):
        return {"kind": kind, "component": comp, "charge": charge, "mult": mult, "sector": []}
    mssm = [f("10", "Q", [1, 0, 0, 0, 0], 3), f("10", "u", [1, 0, 0, 0, 0], 3), f("10", "e", [1, 0, 0, 0, 0], 3),
            f("5b", "T", [0, 1, 1, 0, 0], 3), f("5b", "D", [0, 1, 1, 0, 0], 3),
            f("5b", "D", [0, 0, 0, 1, 1], 1), f("5", "D", [0, 0, 0, -1, -1], 1)]
    ops = operator_instances(mssm, (0, 0, 0, 1, 1))
    z2 = lattice([(2, -2, 0, 0, 0), (0, 2, -2, 0, 0), (0, 0, 2, -2, 0), (0, 0, 0, 2, -2)])
    full = lattice([(1, -1, 0, 0, 0), (0, 1, -1, 0, 0), (0, 0, 1, -1, 0), (0, 0, 0, 1, -1)])
    res = {}
    for name, hnf in [("z2_remnant_lattice", z2), ("no_remnant_lattice", full)]:
        cl = classify_ops(ops, (), hnf)
        v, bad = tier_a(cl)
        res[name] = {"verdict": v, "allowed_dim4_classes": bad, "classified": cl}
    return res


def main():
    out = {
        "bott_pn": bott_pn(),
        "kunneth_p1p1": kunneth_p1p1(),
        "quintic": quintic(),
        "elliptic_curve_22": elliptic_curve(),
        "bicubic_p5": bicubic_p5(),
        "tetraquadric": tetraquadric_checks(),
        "synthetic_c2": synthetic_c2(),
        "synthetic_c4": synthetic_c4(),
    }
    ok = (not out["bott_pn"]["mismatches"] and not out["kunneth_p1p1"]["mismatches"]
          and not out["quintic"]["mismatches"] and not out["elliptic_curve_22"]["mismatches"]
          and not out["bicubic_p5"]["mismatches"]
          and not out["tetraquadric"]["hrr_mismatches"]
          and not out["tetraquadric"]["free_action_character_mismatches"]
          and not out["tetraquadric"]["serre_duality_mismatches"]
          and not out["tetraquadric"]["group_relation_failures"]
          and out["tetraquadric"]["O_X"] == [1, 0, 0, 1]
          and out["tetraquadric"]["O_X_H3_character"] == [(0, 0)]
          and out["tetraquadric"]["O_1111"] == [16, 0, 0, 0]
          and out["synthetic_c2"]["mssm"]["verdict"] == "PASS"
          and all(v["verdict"] == "FAIL" for k, v in out["synthetic_c2"].items() if k != "mssm")
          and out["synthetic_c4"]["z2_remnant_lattice"]["verdict"] == "PASS"
          and out["synthetic_c4"]["no_remnant_lattice"]["verdict"] == "STOP")
    out["all_reachability_checks_pass"] = ok
    path = os.path.join(HERE, "results", "reachability.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)

    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        return o
    with open(path, "w") as fh:
        json.dump(conv(out), fh, indent=1, sort_keys=True, allow_nan=False)
    print("all_reachability_checks_pass", ok)
    return out


if __name__ == "__main__":
    main()
