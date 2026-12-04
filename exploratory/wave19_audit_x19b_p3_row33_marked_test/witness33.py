"""Audit X19B: exact (rational) checks of the row-33 witness and the second witness.

* family membership: same W2, W3 as the X18B reference, same degrees, d8 a nonzero constant;
* base point p in W2 n W3 and the needed coefficients vanish there (exact integers);
* in every chart the surface ideal is five independent affine-linear equations
  (a smooth affine plane, prime) and contains Q2, Q3 and P (Groebner over QQ);
* the second witness V(e0, f1) over p2 = [1:-1:0:0] is built here from the
  reference by adjusting one monomial per needed coefficient (seeded, documented).
"""
import json
import random
from itertools import combinations_with_replacement
from pathlib import Path

from sage.all__sagemath_singular import QQ, PolynomialRing, matrix

from model import Y31
from pointfibre import needed_coefficients
from smooth import evaluate, surface_in_charts
from toricfan import ROW33

HERE = Path(__file__).resolve().parent
P_WITNESS = (0, 0, 1, -1)
P_SECOND = (1, -1, 0, 0)
SECOND_SEED = 1931


def load(name):
    return json.loads((HERE / name).read_text())


def base_values(data, point, keys):
    out = {"W2": evaluate(data["W2"], point), "W3": evaluate(data["W3"], point)}
    for k in keys:
        out[f"d{k}"] = evaluate(data["coefficients"][str(k)], point)
    return out


def point_ideal_generators(point):
    """Linear forms in (a,b,c,d) cutting the point (2x2 minors with the point vector)."""
    def gens(coord):
        v = [coord[k] for k in "abcd"]
        out = []
        for i in range(4):
            for j in range(i + 1, 4):
                out.append(point[i] * v[j] - point[j] * v[i])
        return out
    return gens


def surface_generators(point, ei, fj):
    pg = point_ideal_generators(point)

    def gens(coord):
        return pg(coord) + [coord[ei], coord[fj]]
    return gens


def transversality_det(data, point, needed):
    """det d(W3, d_k1, d_k2) at p in an affine chart (only for two needed coefficients)."""
    R = PolynomialRing(QQ, list("abcd"))
    a, b, c, d = R.gens()
    chart = next(i for i in range(4) if point[i] != 0)
    vars_ = [g for i, g in enumerate(R.gens()) if i != chart]
    subs = {R.gens()[i]: QQ(point[i]) / QQ(point[chart]) for i in range(4)}
    fs = [evaluate(data["W3"], R.gens())] + [evaluate(data["coefficients"][str(k)], R.gens()) for k in needed]
    M = matrix(QQ, [[f.derivative(v).subs(subs) for v in vars_] for f in fs])
    return int(M.det()) if M.nrows() == M.ncols() else None


def build_second_witness(reference, model, point=P_SECOND, pair=("e0", "f1"), seed=SECOND_SEED):
    """Reference coefficients; for each needed d_k reset the coefficients of the
    monomials of d_k to fresh seeded random integers in [1, 29] and then fix the
    coefficient of the pure power of the first nonzero coordinate so that d_k(p) = 0."""
    needed = needed_coefficients(model, *pair)
    rng = random.Random(seed)
    data = json.loads(json.dumps(reference))
    lead = next(i for i in range(4) if point[i] != 0)
    for k in needed:
        deg = model.degrees[k]
        mons = {}
        for comb in combinations_with_replacement(range(4), deg):
            e = tuple(comb.count(i) for i in range(4))
            mons[e] = rng.randint(1, 29)
        pure = tuple(deg if i == lead else 0 for i in range(4))
        rest = sum(v * evaluate([[*e, 1]], point) for e, v in mons.items() if e != pure)
        val_pure = evaluate([[*pure, 1]], point)
        assert rest % val_pure == 0
        mons[pure] = -rest // val_pure
        data["coefficients"][str(k)] = [[*e, v] for e, v in mons.items() if v]
    data["seed"] = seed
    data["construction"] = (f"Audit X19B second witness: reference X18B seed 331 with d{needed} "
                            f"re-drawn (seed {seed}) and forced to vanish at {list(point)}")
    return data, needed


def main():
    model = Y31(ROW33)
    ref = load("inputs/reference33_x18b_trial33.json")
    wit = load("inputs/witness33_19b.json")
    out = {}
    out["same_W2_W3_as_reference"] = (wit["W2"] == ref["W2"] and wit["W3"] == ref["W3"])
    out["d8_witness"] = wit["coefficients"]["8"]
    out["d8_reference"] = ref["coefficients"]["8"]
    needed = needed_coefficients(model, "e1", "f1")
    out["needed_coefficients_e1_f1"] = needed
    vals = base_values(wit, P_WITNESS, range(1, 11) if False else needed)
    out["witness_point"] = list(P_WITNESS)
    out["witness_values_at_point"] = vals
    assert all(v == 0 for v in vals.values())
    out["reference_values_at_point"] = base_values(ref, P_WITNESS, needed)
    out["det_dW3_dd6_dd7_chart"] = transversality_det(wit, P_WITNESS, needed)
    recs = surface_in_charts(wit, model, surface_generators(P_WITNESS, "e1", "f1"))
    out["witness_surface_charts"] = recs
    assert recs and all(r["dimension"] == 2 and r["contained_in_Y"] and r["linear_generators"]
                        and r["prime_ideal"] for r in recs)
    # reference does NOT contain it (sanity / negative control)
    rec_ref = surface_in_charts(ref, model, surface_generators(P_WITNESS, "e1", "f1"))
    out["reference_contains_witness_surface"] = all(r["contained_in_Y"] for r in rec_ref)
    # second witness
    sec, needed2 = build_second_witness(ref, model)
    (HERE / "second_witness33.json").write_text(json.dumps(sec, indent=1, allow_nan=False) + "\n")
    out["second_witness"] = {"pair": ["e0", "f1"], "point": list(P_SECOND), "needed": needed2,
                             "values_at_point": base_values(sec, P_SECOND, needed2),
                             "same_W2_W3": sec["W2"] == ref["W2"] and sec["W3"] == ref["W3"]}
    assert all(v == 0 for v in out["second_witness"]["values_at_point"].values())
    recs2 = surface_in_charts(sec, model, surface_generators(P_SECOND, "e0", "f1"))
    out["second_witness"]["surface_charts"] = recs2
    assert recs2 and all(r["dimension"] == 2 and r["contained_in_Y"] and r["linear_generators"]
                         and r["prime_ideal"] for r in recs2)
    (HERE / "witness_geometry.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if "charts" not in k and k != "second_witness"}))
    print("witness charts", len(recs), "second charts", len(recs2),
          "reference contains", out["reference_contains_witness_surface"])


if __name__ == "__main__":
    main()
