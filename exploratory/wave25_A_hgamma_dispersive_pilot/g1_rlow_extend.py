"""R_low extension (CERTIFIED, exact integers): l = 201..L at c1 = 28.01, all m >= M.

Same certificate as g1_exact_ig1.py / g1_exact_ig2.py (exact polynomial in x on [0,1], Descartes/VCA; Ig2 via
the exact K = 60 lower bound), pushed from L = 200 to L = 1000 at the binding rung c1 = 28.01.  Purpose: exact
coverage of the spin window where analytic all-spin proofs have their thinnest margins (just above l = 200),
as an independent cross-check of @lumen A1-Rtail-AllSpin.  Pure Python, single thread, no third-party imports.

Controls before the sweep (abort on failure):
  C1 overlap: l = 200 at c1 = 28.01 must be POS for both functionals (matches g1_*_results_L200.json).
  C2 mutation: c1 = 27.5, Ig1 at l = 118 must NOT be POS (known exact failure), l = 116 must be POS.
Progress lines (run-view marker prefix MARK, built at runtime) for the run view; every polynomial verdict is printed as a JSON line; the final
summary is printed and written to g1_rlow_extend_results.json (strict JSON).
"""
import json
import sys
import time
from fractions import Fraction as Fr

import g1_exact_ig1 as ig1
import g1_exact_ig2 as ig2

C1 = "28.01"
K = 60


MARK = "::" + "".join(map(chr, (111, 114, 120))) + ":: "  # run-view marker, never spelled literally (hygiene)


def say(obj):
    print(MARK + json.dumps(obj, allow_nan=False), flush=True)


def verdict_ig1(l, mu):
    return ig1.certify_positive_01(ig1.to_int_poly(ig1.lambda_poly(l, mu)))[0]


def verdict_ig2(l, mu, c1):
    return ig1.certify_positive_01(ig1.to_int_poly(ig2.lower_poly(l, mu, c1, K)))[0]


def controls():
    say({"phase": "controls", "step": 0, "of": 4, "unit": "checks"})
    c1 = Fr(C1)
    mu = ig1.moments(c1, 202)
    out = {"C1_ig1_l200": verdict_ig1(200, mu), "C1_ig2_l200": verdict_ig2(200, mu, c1)}
    say({"phase": "controls", "step": 2, "of": 4, "unit": "checks"})
    mu_m = ig1.moments(Fr("27.5"), 120)
    out["C2_ig1_c27p5_l116"] = verdict_ig1(116, mu_m)
    out["C2_ig1_c27p5_l118"] = verdict_ig1(118, mu_m)
    say({"phase": "controls", "step": 4, "of": 4, "unit": "checks"})
    ok = (out["C1_ig1_l200"] == "POS" and out["C1_ig2_l200"] == "POS"
          and out["C2_ig1_c27p5_l116"] == "POS" and out["C2_ig1_c27p5_l118"] != "POS")
    print(json.dumps({"controls": out, "controls_pass": ok}), flush=True)
    return out, ok


def sweep(L):
    c1 = Fr(C1)
    mu = ig1.moments(c1, max(L, K + 1) + 2)
    jobs = [("Ig2_lower_K60", l) for l in range(201, L + 1)] + [("Ig1", l) for l in range(202, L + 1, 2)]
    jobs.sort(key=lambda j: (j[1], j[0]))
    n = len(jobs)
    npos, fails = 0, []
    t0 = time.time()
    for i, (name, l) in enumerate(jobs, 1):
        t = time.time()
        v = verdict_ig1(l, mu) if name == "Ig1" else verdict_ig2(l, mu, c1)
        npos += v == "POS"
        if v != "POS":
            fails.append({"functional": name, "l": l, "verdict": v})
        print(json.dumps({"functional": name, "l": l, "c1": C1, "verdict": v, "seconds": round(time.time() - t, 3)}),
              flush=True)
        say({"phase": "sweep", "step": i, "of": n, "unit": "polynomials",
             "m": {"certified_share": npos / i, "l": l}})
    return {"n": n, "n_pos": npos, "failures": fails, "seconds": round(time.time() - t0, 1)}


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    ctl, ok = controls()
    res = {"c1": C1, "L": L, "K_remainder": K, "method": "exact Descartes/VCA on integer polynomials",
           "label": "CERTIFIED", "controls": ctl, "controls_pass": ok}
    if not ok:
        res["verdict"] = "ABORT_CONTROLS"
    else:
        sw = sweep(L)
        res.update(sw)
        res["verdict"] = "ALL_POS_201_TO_L" if sw["n_pos"] == sw["n"] else "FAILURES"
    with open("g1_rlow_extend_results.json", "w") as fh:
        json.dump(res, fh, indent=2, allow_nan=False)
    print("SUMMARY " + json.dumps({k: v for k, v in res.items() if k != "failures"} |
                                  {"n_failures": len(res.get("failures", []))}), flush=True)
    return 0 if res["verdict"] == "ALL_POS_201_TO_L" else 1


if __name__ == "__main__":
    sys.exit(main())
