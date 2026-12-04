"""Audit X19B: class-level recomputation of Track 19B's integral controls (F3, F4).

The cycle classes are those stated in 19B's report and controls.py (commit
89ed222): split g_{3_2} sheets over f1 = 0, the line sheets, graph surfaces of
x and t.  Only the classes are taken from 19B; the integration is this audit's
Groebner ring.  The geometric certification of these cycles (reducedness,
irreducibility) is not re-derived except the base-curve facts in split_base().
"""
import json
from fractions import Fraction
from pathlib import Path

from sage.all__sagemath_singular import GF, PolynomialRing

from analysis33 import row_core
from smooth import evaluate
from toricfan import ROW33

HERE = Path(__file__).resolve().parent


def classes(m):
    C = m.C
    D, H = C.D, C.H
    q2, q3 = m.Q
    deg = m.degrees
    line = lambda k, other: D[k] * other * H ** 2
    out = {
        "graph_x_1": q2 * q3 * H * D["x"] * (D["y"] + D["f1"] + D["f2"]),
        "graph_x_2": q2 * q3 * H * D["x"] * ((deg[10] - 3) * H + D["y"]),
        "graph_t_1": q2 * q3 * H * D["t"] * D["y"],
        "split_x_total": q2 * q3 * D["f1"] * (deg[6] * H + D["x"]) * (deg[7] * H + D["x"]),
        "split_y_total": q2 * q3 * D["f1"] * (deg[6] * H + D["y"]) * (deg[9] * H + D["y"]),
    }
    f1_line = line("f1", q2) * m.P
    out["split_y_line"] = line("f1", q2) * D["y"]
    out["split_x_line"] = f1_line - out["split_y_line"]
    out["split_x_residual"] = out["split_x_total"] - out["split_x_line"]
    out["split_y_residual"] = out["split_y_total"] - out["split_y_line"]
    return out


def split_base(data, prime=32003):
    """Base facts for the split locus on the reference: the cubic line l = V(c, d)
    divides g = d6 d10 - d7 d9 on W3 with saturation exponent 1, the residual curve
    is smooth (2x2 minors), and d6 = d7 = 0 has no common zero with W2 n W3."""
    R = PolynomialRing(GF(prime), list("abcd"), order="degrevlex")
    a, b, c, d = base = R.gens()
    W2 = evaluate(data["W2"], base)
    W3 = evaluate(data["W3"], base)
    co = {i: evaluate(data["coefficients"][str(i)], base) for i in (6, 7, 9, 10)}
    g = co[6] * co[10] - co[7] * co[9]
    line = R.ideal([c, d])
    I = R.ideal([W3, g])
    res, e = I.saturation(line)
    from sage.all__sagemath_singular import matrix
    gens = list(res.groebner_basis())
    jac = matrix(R, [[f.derivative(v) for v in base] for f in gens])
    sing = R.ideal(gens + list(jac.minors(2)))

    def proj_empty(J):
        return all(list((J + R.ideal([v - 1])).groebner_basis()) == [1] for v in base)

    return {"prime": prime, "line_in_W3_and_g": all(f.reduce(line.groebner_basis()) == 0 for f in (W3, g)),
            "saturation_exponent": int(e), "residual_affine_cone_dimension": int(res.dimension()),
            "residual_smooth": proj_empty(sing),
            "no_d6_d7_zero_on_W2_W3": proj_empty(R.ideal([W2, W3, co[6], co[7]]))}


def main():
    m, F, G, x, pub, _ = row_core(ROW33)
    out = {}
    for k, cls in classes(m).items():
        g = m.C.integrate(cls * G)
        c2 = m.C.integrate(cls * m.c2)
        out[k] = {"G": str(g), "c2": str(c2), "x": str(g + Fraction(c2) / 2)}
    ref = json.loads((HERE / "inputs/reference33_x18b_trial33.json").read_text())
    res = {"class_marks": out, "split_base_reference": split_base(ref)}
    (HERE / "controls33.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(res))


if __name__ == "__main__":
    main()
