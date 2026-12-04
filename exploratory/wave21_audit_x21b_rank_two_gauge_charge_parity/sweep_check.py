"""Independent recomputation of Track 21B's 27-row product-base sweep (P1^3 and P2 x P1, I x A,
massless U(1)') and of the P^3 row with the auditor's own flux lattice (probe6.FluxLattice).

Inputs: the 27 (base, W2, W3, alpha, beta) rows of 21B's product_sweep.json at commit
254adb9c40d5b262368a6105639ab538f79dc149, path
exploratory/wave21_track21b_rank_two_gauge_charge_parity/product_sweep.json, read as data from a
clean clone (argument) and recorded in sweep_check.json (no 21B code is used).  For each row the auditor reports rational
consistency, the M^dual test (phi integral on the product lattice M), the M test (lambda in M,
21B's integral witness) and the vertical-integrality screen (lambda.lambda in Z with Wu parity).
"""
import pathlib
import json
import os
import sys
import time
from fractions import Fraction as Fr

import sympy as sp

from chow import P1cubed, P2xP1
from probe6 import FluxLattice, vertical_screen

HERE = os.path.dirname(os.path.abspath(__file__))

def load_inputs(path):
    rows = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
    return [(r["base_cap"], r["input"]) for r in rows]


def massive_theta_dim(kbar, W2, W3, alpha, beta):
    """Dimension of the space of Stueckelberg gaugings Theta (functionals on H^{1,1}(B)) that vanish
    on W2, W3, 6 b_YY = 6 Kbar - 3 alpha - W3 and 3 b_12 = 3 Kbar - 3 alpha + 3 beta + W3, the four
    Green-Schwarz combinations whose spectrum anomalies vanish for the I x A survivor.  Zero means
    the massive branch is impossible on that row (U(1)' must stay massless)."""
    v = lambda c: [Fr(x) for x in c]
    K, W2, W3, a, b = v(kbar), v(W2), v(W3), v(alpha), v(beta)
    byy = [6 * k - 3 * x - w for k, x, w in zip(K, a, W3)]
    b12 = [3 * k - 3 * x + 3 * y + w for k, x, y, w in zip(K, a, b, W3)]
    rank = sp.Matrix([W2, W3, byy, b12]).rank()
    return len(K) - int(rank)


def check(cap, inp):
    base = P1cubed() if list(cap) == [1, 1, 1] else P2xP1()
    as_d = lambda v: {g: c for g, c in zip(base.gens, v) if c}
    L = FluxLattice(base, *[as_d(v) for v in inp])
    res = L.analyse("massless")
    scr = vertical_screen(L, L._last) if res.get("rational_consistent") else None
    kbar = [2, 2, 2] if list(cap) == [1, 1, 1] else [3, 2]
    tdim = massive_theta_dim(kbar, *inp)
    out = {"base_cap": cap, "input": inp, "rank_M": L.r, "chi": str(L.chi), **res,
           "massive_theta_dim": tdim,
           "vertical_integral_candidate_exists": None if scr is None else scr.get("vertical_integral_candidate_exists"),
           "vertical_screen_local": None if scr is None else scr.get("local"),
           "lambda0_sq": None if scr is None else scr.get("lambda0_sq")}
    if tdim:
        m = L.analyse("massive")
        ms = vertical_screen(L, L._last) if m.get("rational_consistent") else None
        out["massive"] = {**m, "vertical_integral_candidate_exists":
                          None if ms is None else ms.get("vertical_integral_candidate_exists"),
                          "vertical_screen_local": None if ms is None else ms.get("local")}
    return out


if __name__ == "__main__":
    inputs = load_inputs(sys.argv[1])
    out = []
    t0 = time.time()
    for cap, inp in inputs:
        r = check(cap, inp)
        out.append(r)
        print(cap, inp, r["verdict"], "rank", r["rank_M"], "vertical candidate", r["vertical_integral_candidate_exists"],
              "theta", r["massive_theta_dim"], r.get("massive", {}).get("verdict"),
              r.get("massive", {}).get("vertical_integral_candidate_exists"), round(time.time() - t0, 1), flush=True)
    with open(os.path.join(HERE, "sweep_check.json"), "w") as fh:
        json.dump({"source": {"commit": "254adb9c40d5b262368a6105639ab538f79dc149",
                              "path": "exploratory/wave21_track21b_rank_two_gauge_charge_parity/product_sweep.json"},
                   "rows": out}, fh, indent=1, allow_nan=False, default=str)
