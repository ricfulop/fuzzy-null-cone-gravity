"""A3b G1 (D40): exact check of the D38 spinor prefactor column (@helix #1893 could not check it without the kit).

For each class, P is a product of angle and square brackets. Checks on exact Gaussian-rational on-shell kinematics
(src/contact_basis.kinematics, all outgoing):
  (i) little-group weights: h_i = (#square_i - #angle_i)/2 equals the class's all-outgoing helicity on every leg;
  (ii) P * Pbar (angle <-> square swapped) = sign * |P_JW|^2 written in s = s12, t = s13, u = s14 with
       s_ij = <ij>[ji], the same constant sign at every point.
Writes results/a3b_g1_prefactor_check.json.
"""
from __future__ import annotations

import os
import random
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
import contact_basis as CB  # noqa: E402

# (bracket type 'a' angle / 's' square, i, j, power), legs 1..4
CLASSES = {
    "elastic_-1": ((-1, -2, 1, 2), [("a", 1, 2, 4), ("s", 1, 4, 2), ("s", 3, 4, 2)], lambda s, t, u: (s ** 3 * u) ** 2),
    "elastic_3": ((-1, 2, 1, -2), [("a", 1, 4, 4), ("s", 1, 2, 2), ("s", 3, 2, 2)], lambda s, t, u: (s * u ** 3) ** 2),
    "flip_-1_+1": ((-1, -2, -1, -2), [("a", 1, 3, 2), ("a", 2, 4, 4)], lambda s, t, u: t ** 6),
    "flip_-1_-3": ((-1, -2, -1, 2), [("a", 1, 2, 2), ("a", 2, 3, 2), ("s", 4, 1, 2), ("a", 1, 3, 2), ("s", 3, 4, 2)],
                   lambda s, t, u: (s * s * u * u * t) ** 2),
    "flip_-1_3": ((-1, -2, 1, -2), [("a", 2, 4, 4), ("a", 1, 2, 2), ("s", 2, 3, 2)], lambda s, t, u: (s * u * t * t) ** 2),
    "flip_3_-3": ((-1, 2, -1, 2), [("a", 1, 3, 2), ("s", 2, 4, 4)], lambda s, t, u: t ** 6),
}


def weights(brs):
    w = {i: 0 for i in range(1, 5)}
    for typ, i, j, p in brs:
        for k in (i, j):
            w[k] += p if typ == "s" else -p
    return tuple(w[i] // 2 if w[i] % 2 == 0 else None for i in range(1, 5))


def value(brs, lam, lt, swap=False):
    v = CB.Q(1)
    for typ, i, j, p in brs:
        if swap:
            typ = "s" if typ == "a" else "a"
        b = CB.ang(lam[i - 1], lam[j - 1]) if typ == "a" else CB.ang(lt[i - 1], lt[j - 1])
        for _ in range(p):
            v = v * b
    return v


def sij(lam, lt, i, j):
    return CB.ang(lam[i - 1], lam[j - 1]) * CB.ang(lt[j - 1], lt[i - 1])


def build(n=5, seed=1893):
    rng = random.Random(seed)
    pts = [CB.kinematics(rng) for _ in range(n)]
    rows = {}
    for name, (hel, brs, target) in CLASSES.items():
        signs = []
        for lam, lt in pts:
            s, t, u = sij(lam, lt, 1, 2), sij(lam, lt, 1, 3), sij(lam, lt, 1, 4)
            ratio = value(brs, lam, lt) * value(brs, lam, lt, swap=True) / target(s, t, u)
            signs.append(str(ratio.a) if ratio.b == 0 else "complex:%s" % ratio)
        rows[name] = {"all_out_helicities": list(hel), "weights_from_brackets": list(weights(brs)),
                      "weights_match": weights(brs) == hel, "PPbar_over_target": sorted(set(signs)),
                      "constant_sign": len(set(signs)) == 1 and signs[0] in ("1", "-1")}
    return {"unit": "A3b G1: exact check of the D38 spinor prefactors (weights and P Pbar = +-|P_JW|^2)",
            "n_points": n, "mandelstam": "s = s12, t = s13, u = s14, s_ij = <ij>[ji]", "classes": rows,
            "all_pass": all(r["weights_match"] and r["constant_sign"] for r in rows.values())}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_prefactor_check.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    for k, r in d["classes"].items():
        print(k, r["weights_from_brackets"], r["weights_match"], r["PPbar_over_target"])
    print("all_pass", d["all_pass"])
