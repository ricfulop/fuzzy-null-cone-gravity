"""Control for the J2E charts of task2_smooth.py (passagemath-singular 10.8.15, GF(32003)).

Every J2E unit ideal returned in at most 0.01 s. This control shows the ideals are not vacuous:
in each of the 80 distinct J2E charts (chart variables + X), the base locus (B~, r_k) has
dimension 3 (the surface B~ n E_k times the free X line) and (B~, W1, r_k) has dimension 2 (the
y = 0 points of the Weierstrass fibres over that surface). So B~ and Y4 do meet every
exceptional divisor in every chart, and the unit ideal comes from the Jacobian minors.
Writes task2_j2e_control.json.
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from sage.all__sagemath_singular import GF, PolynomialRing, ideal  # noqa: E402

import task2_smooth as T  # noqa: E402


def main():
    _, jobs = T.y4_jobs(("L1+", "L2+", "L3+"))
    rows = []
    for kind, chart, (bt, ft, gt, r) in (j for j in jobs if j[0] == "J2E"):
        names = list(chart) + ["X"]
        R = PolynomialRing(GF(T.PRIME), names, order="degrevlex")
        g = dict(zip(names, R.gens()))
        cv = [g[n] for n in chart]

        def poly(terms):
            out = R(0)
            for k, c in terms:
                m = R(c)
                for x, a in zip(cv, k):
                    if a:
                        m *= x ** a
                out += m
            return out

        B, f3, g5 = poly(bt), poly(ft), poly(gt)
        zA = g["zA"] if "zA" in chart else R(1)
        W1 = zA * g["X"] ** 3 + f3 * g["X"] + g5
        rows.append({"chart": list(chart), "r": r, "dim_B_r": int(ideal([B, g[r]]).dimension()),
                     "dim_B_W1_r": int(ideal([B, W1, g[r]]).dimension())})
    out = {"n_J2E_charts": len(rows),
           "dimension_pattern": {f"{a},{b}": n for (a, b), n in Counter((x["dim_B_r"], x["dim_B_W1_r"]) for x in rows).items()},
           "all_nonvacuous": all(x["dim_B_r"] == 3 and x["dim_B_W1_r"] == 2 for x in rows), "rows": rows}
    return out


if __name__ == "__main__":
    res = main()
    (HERE / "task2_j2e_control.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print({k: v for k, v in res.items() if k != "rows"})
