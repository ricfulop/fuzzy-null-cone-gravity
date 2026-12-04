"""Audit X19B: a tuned row-38 member (1,2,5,3) carrying the point surface V(e1, f1).

Construction (seeded, exact integers):
  W2 = a + b + c + d (plane), p = [0:0:1:-1] in W2;
  W3 = random quadric with integer coefficients in [1, 29], then the c^2
       coefficient is fixed so that W3(p) = 0;
  d_k random of the (3.8) degrees with coefficients in [1, 29]; for the needed
       coefficients (d6, d7) the c^deg coefficient is fixed so that d_k(p) = 0.
Smoothness is certified separately (run_smooth.py); the surface containment and
its pairing are exact.
"""
import json
import random
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

from model import Y31
from pointfibre import needed_coefficients
from smooth import evaluate, surface_in_charts
from toricfan import ROW38
from witness33 import base_values, surface_generators

HERE = Path(__file__).resolve().parent
POINT = (0, 0, 1, -1)
SEED = 38019


def random_form(rng, degree, point=None, fix_index=2):
    mons = {}
    for comb in combinations_with_replacement(range(4), degree):
        e = tuple(comb.count(i) for i in range(4))
        mons[e] = rng.randint(1, 29)
    if point is not None:
        pure = tuple(degree if i == fix_index else 0 for i in range(4))
        rest = sum(v * evaluate([[*e, 1]], point) for e, v in mons.items() if e != pure)
        val = evaluate([[*pure, 1]], point)
        assert rest % val == 0
        mons[pure] = -rest // val
    return [[*e, v] for e, v in mons.items() if v]


def build(seed=SEED):
    model = Y31(ROW38)
    rng = random.Random(seed)
    needed = needed_coefficients(model, "e1", "f1")
    data = {"seed": seed, "row": list(ROW38), "point": list(POINT),
            "W2": [[1, 0, 0, 0, 1], [0, 1, 0, 0, 1], [0, 0, 1, 0, 1], [0, 0, 0, 1, 1]],
            "W3": random_form(rng, ROW38[1], POINT), "coefficients": {}}
    for k in sorted(model.degrees):
        deg = model.degrees[k]
        data["coefficients"][str(k)] = random_form(rng, deg, POINT if k in needed else None)
    return model, data, needed


def main():
    model, data, needed = build()
    (HERE / "row38_tuned.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    vals = base_values(data, POINT, needed)
    assert all(v == 0 for v in vals.values())
    recs = surface_in_charts(data, model, surface_generators(POINT, "e1", "f1"))
    assert recs and all(r["dimension"] == 2 and r["contained_in_Y"] and r["linear_generators"]
                        and r["prime_ideal"] for r in recs)
    scope = json.loads((HERE / "scope_rows.json").read_text())["1,2,5,3"]["point_fibre_surfaces"]["e1,f1"]
    out = {"row": list(ROW38), "point": list(POINT), "needed": needed, "values_at_point": vals,
           "surface_charts": recs, "mark": scope, "x": scope["x"],
           "x_integral": Fraction(scope["x"]).denominator == 1}
    (HERE / "row38_geometry.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(vals, len(recs), scope)


if __name__ == "__main__":
    main()
