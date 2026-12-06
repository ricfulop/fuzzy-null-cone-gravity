"""A3b G1 pre-design: s <-> u crossing at fixed t (graviton-exchange variable) for gamma h -> gamma h.

Engine labels: 1 gamma in, 2 h in, 3 gamma out, 4 h out; t = (p1 - p3)^2 carries the graviton pole, so the frozen
G1 text's 'fixed-u ... -k_pole/(MP^2 u)' is the engine's fixed t (HMRV place the graviton pole in u).
Crossing 2 <-> 4 (s <-> u) maps a gamma h state (h_g, h_h) -> (h_g', h_h') by flipping both graviton helicities and
swapping in/out graviton legs. This script (exact rationals) checks that the signed D30 closed forms are mapped into
each other by s <-> u, so the u-channel cut of every channel is again a gamma h -> gamma h entry of the same 6-class
matrix. Writes results/a3b_g1_crossing_map.json.
"""
from __future__ import annotations

import os
import sys
import random
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402

# signed closed forms (D30), engine units MP = 1, phi = 0; key = (lam_phys tuple, beta order)
FORMS = {
    ((1, 2, 1, 2), 0): lambda s, t, u: s * s / -t,
    ((1, 2, 1, 2), 2): lambda s, t, u: 4 * u * s * s,
    ((1, -2, 1, -2), 0): lambda s, t, u: u * u / -t,
    ((1, -2, 1, -2), 2): lambda s, t, u: 4 * s * u * u,
    ((1, 2, -1, -2), 1): lambda s, t, u: -2 * t * t,
    ((1, 2, -1, -2), 2): lambda s, t, u: -4 * t * (s * s + u * u),
    ((1, 2, -1, 2), 1): lambda s, t, u: 2 * s * -u,
}


def jw(lam):
    return lam[0] - lam[1], lam[2] - lam[3]


def cross_su(lam):
    """2 <-> 4: incoming graviton of the u channel is the old outgoing one with flipped helicity, and vice versa."""
    return lam[0], -lam[3], lam[2], -lam[1]


def parity(lam):
    return tuple(-x for x in lam)


def canon(lam):
    """Representative of {lam, parity(lam)} with the convention of FORMS (incoming photon helicity +1)."""
    return lam if lam[0] == 1 else parity(lam)


def build(n=6, seed=20261204):
    rng = random.Random(seed)
    pts = []
    for _ in range(n):
        s, t = Fr(rng.randint(1, 97), rng.randint(1, 13)), -Fr(rng.randint(1, 97), rng.randint(1, 13))
        pts.append((s, t, -s - t))
    rows = []
    for (lam, k), f in FORMS.items():
        cl = canon(cross_su(lam))
        g = FORMS.get((cl, k))
        partner_tr = canon((cl[2], cl[3], cl[0], cl[1]))  # time reversal (in <-> out) of the crossed state
        g_tr = FORMS.get((partner_tr, k))
        target = g or g_tr
        ok = target is not None and all(f(s, t, u) == target(u, t, s) for s, t, u in pts)
        rows.append({"lam_phys": list(lam), "beta_order": k, "lambda_in_out": list(jw(lam)),
                     "crossed_lam_phys": list(cl), "crossed_lambda_in_out": list(jw(cl)),
                     "matched_via": "direct" if g else ("time_reversal" if g_tr else None),
                     "f(s,t,u) == crossed(u,t,s) exact": ok})
    return {"unit": "A3b G1 pre-design: fixed-t s<->u crossing of the signed tree forms",
            "label_map": "frozen G1 'fixed-u' (graviton pole in u, HMRV) == engine fixed t = (p1-p3)^2",
            "n_points": n, "rows": rows, "all_closed": all(r["f(s,t,u) == crossed(u,t,s) exact"] for r in rows)}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_crossing_map.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    for r in d["rows"]:
        print(r["lambda_in_out"], r["beta_order"], "->", r["crossed_lambda_in_out"], r["matched_via"],
              r["f(s,t,u) == crossed(u,t,s) exact"])
    print("all_closed", d["all_closed"])
