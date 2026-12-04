"""Export exact lattice data per Table 3.2 row for the pure-Python verifier.

Runs under passagemath-singular (engine.py).  For each row it writes the
21 x 21 Gram matrix of the divisor products of (H, x, y, e1, f1, f2), rational
coefficient representatives of the unique flux G and of c2(Y) in those
products, the pairing vectors of the two graph surfaces C (x-graph) and C_y
(y-graph) with the products, their self-intersections from the normal-bundle
formula, and, for row (2,1,5,2) only, the M2 primitivity data (G.t.D and the
degree row of the toric ruling e1 = f0 = t = 0 over W2 n W3 n {d1 = 0}).
Writes lattice_data.json (strict JSON, rationals as strings).
"""
import json
import sys
from pathlib import Path

from sage.all__sagemath_singular import QQ, matrix, vector

from rows import analyse

HERE = Path(__file__).resolve().parent


def export(row):
    out, (g, G, surf, prods, gram) = analyse(row)
    ch, v, H = g.ch, g.ch.v, g.H
    c2 = g.chern()[2]

    def vec(f):
        return vector(QQ, [g.onY(ch.mul(f, p)) for p in prods])

    coef_G = gram.solve_right(vec(G))
    coef_c2 = gram.solve_right(vec(c2))
    data = {"row": list(row), "gram": [[int(a) for a in r] for r in gram.rows()],
            "coef_G": [str(a) for a in coef_G], "coef_c2": [str(a) for a in coef_c2],
            "chi": out["chi"], "N_D3_paper": out["N_D3_paper"],
            "matter": {m: [str(a) for a in gram.solve_right(vec(surf[m]))] for m in
                       ("2_1", "2_2", "3_1", "3_2", "3_3", "3_4", "32", "1p", "1m")}}
    surfaces = {}
    for name, (fib, gcl) in {"C": (v["x"], v["y"] + v["f1"] + v["f2"]),
                              "C_y": (v["y"], v["e0"] + v["f1"] + v["x"])}.items():
        cls = ch.mul(g.Q2, g.Q3, H, fib, gcl)
        normal = (ch.mul(H, fib) + ch.mul(H, gcl) + ch.mul(fib, gcl)
                  - ch.mul(g.P, H + fib + gcl) + ch.mul(g.P, g.P))
        surfaces[name] = {
            "pairings": [str(ch.integrate(ch.mul(cls, p))) for p in prods],
            "self_intersection": str(ch.integrate(ch.mul(cls, normal))),
            "c2_pairing_direct": str(ch.integrate(ch.mul(cls, c2))),
            "G_pairing_direct": str(ch.integrate(ch.mul(cls, G)))}
    data["surfaces"] = surfaces
    if tuple(row) == (2, 1, 5, 2):
        basis = {"H": H, "t": v["t"], "y": v["y"], "E1": v["e1"], "F1": v["f1"], "F2": v["f2"]}
        Gt = {k: str(g.onY(ch.mul(G, v["t"], d))) for k, d in basis.items()}
        ruling = ch.mul(H, H, H, v["e1"], v["f0"], v["t"])
        deg = {k: str(ch.integrate(ch.mul(ruling, d))) for k, d in basis.items()}
        data["M2"] = {"G_t_D": Gt, "ruling_degree_row": deg}
    return data


def main(rows):
    res = {}
    for row in rows:
        d = export(tuple(row))
        res["%d,%d,%d,%d" % tuple(row)] = d
        print(row, "done", flush=True)
    (HERE / "lattice_data.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    rows = [tuple(map(int, a.split(","))) for a in sys.argv[1:]] or [
        (2, 1, 5, 2), (3, 1, 5, 2), (1, 2, 5, 3), (1, 3, 7, 3), (3, 1, 5, 1)]
    main(rows)
