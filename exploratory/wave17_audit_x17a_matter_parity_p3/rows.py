"""Row-by-row lattice, flux and graph-surface analysis (runs under passagemath-singular).

For every Table 3.2 row the ambient of engine.py is built, the vertical flux is
fixed by the transversality, gauge and D-term conditions plus the target
indices (3.20), and the graph surface C = {Q2 = Q3 = p0 = x = y f1 f2 - s l = 0}
is paired with G4 and c2 through its ambient class Q2 Q3 H [x] ([y]+F1+F2).
Writes rows_data.json (strict JSON, exact rationals as strings).
"""
import json
import sys
from itertools import combinations_with_replacement
from pathlib import Path

from sage.all__sagemath_singular import QQ, ZZ, matrix, vector

from engine import RowGeometry
from paper_data import (MATTER, TABLE_3_2, TABLE_A1, TARGET, EXOTICS, coefficient_degrees,
                        d_u1, flux_basis, parse)

HERE = Path(__file__).resolve().parent


def q(a, b):
    return QQ(a) / QQ(b)


def fr(c):
    return QQ(c.numerator) / QQ(c.denominator)


def analyse(row):
    n2, n3, s7, s9 = row
    g = RowGeometry(*row)
    ch, v, H = g.ch, g.ch.v, g.H
    deg = coefficient_degrees(*row)
    sym = {"K": 4 * H, "S7": s7 * H, "S9": s9 * H, "W2": n2 * H, "W3": n3 * H,
           "E1": v["e1"], "F1": v["f1"], "F2": v["f2"], "F0": v["f0"], "X": v["x"], "Y": v["y"]}
    surf = {k: ch.nf(parse(e, sym)) for k, e in TABLE_A1.items()}
    a_cls = (deg[1]) * H + v["e0"] + 2 * v["x"]          # [A'], A' = d1 e0 x^2 + ...
    c_cls = (deg[7]) * H + v["x"] + v["t"]               # [C'], C' = d7 x t + ...
    surf["1p_literal"] = surf["1p"]
    surf["1p"] = ch.nf(a_cls * c_cls - v["y"] * a_cls - v["s"] * c_cls - v["t"] * v["f0"])
    basis = {"H": H, "x": v["x"], "y": v["y"], "e1": v["e1"], "f1": v["f1"], "f2": v["f2"]}
    names = list(basis)
    pairs = list(combinations_with_replacement(names, 2))
    prods = [ch.mul(basis[a], basis[b]) for a, b in pairs]

    def vec(f):
        return vector(QQ, [g.onY(ch.mul(f, p)) for p in prods])

    gram = matrix(QQ, [vec(p) for p in prods])
    rank = gram.rank()
    c = g.chern()
    chi = g.onY(c[4])
    c2sq = g.onY(ch.mul(c[2], c[2]))
    # unique flux: G in span(prods), G.H.D = 0, indices = target
    cond = [ch.mul(H, basis[d]) for d in names]
    rows_ = [vec(cc) for cc in cond] + [vec(surf[m]) for m in MATTER]
    rhs = [0] * len(cond) + [TARGET[m] for m in MATTER]
    A = matrix(QQ, rows_)                   # acting on coefficient vectors of prods
    sol = A.solve_right(vector(QQ, rhs))
    kernel_dim = A.right_kernel().dimension() - gram.right_kernel().dimension()
    G = sum(s * p for s, p in zip(sol, prods))
    G = ch.nf(G)
    assert all(g.onY(ch.mul(G, cc)) == 0 for cc in cond)
    idx = {m: g.onY(ch.mul(G, surf[m])) for m in MATTER}
    assert idx == {m: TARGET[m] for m in MATTER}
    # paper flux (3.19) with corrected S_{1(1,+)}
    coef, nd3_paper = TABLE_3_2[row]
    gcls = {"g32": (s7 + s9 - n3) * H, "g34": (12 + s9 - s7) * H}
    Abasis = flux_basis(sym, surf, gcls, q)
    Gp = ch.nf(sum(fr(cf) * a for cf, a in zip(coef[:5], Abasis)) + fr(coef[5]) * d_u1(sym, q) * H)
    paper_same = vec(Gp - G) == 0
    G2 = g.onY(ch.mul(G, G))
    x = G + c[2] / 2
    xpair = vec(x)
    # order of x in L_Q / L: L = Z-span of prods (as functionals); use Smith on gram
    D, U, V = gram.change_ring(ZZ).smith_form()
    # graph surface data
    k = s7 - 4
    out = {"row": list(row), "degrees": {str(i): d for i, d in deg.items()},
           "chi": int(chi), "c2_squared": int(c2sq), "todd_check": int(3 * c2sq - chi),
           "rank_L": int(rank), "smith": [int(D[i, i]) for i in range(rank)],
           "flux_unique": kernel_dim == 0, "flux_matches_table_3_2": bool(paper_same),
           "G_squared": str(G2), "N_D3": str(chi / 24 - G2 / 2), "N_D3_paper": nd3_paper,
           "x_pairs_integrally_on_L": all(t in ZZ for t in xpair),
           "x_squared": str(g.onY(ch.mul(x, x)))}
    graph_ok = k >= 0 and deg[10] - k >= 0 and deg[9] - 1 >= 0 and deg[10] - 1 >= 0
    out["graph_degrees"] = {"ell": k, "m": deg[10] - k, "L9": deg[9] - 1, "L10": deg[10] - 1}
    out["graph_constructible"] = bool(graph_ok)
    if graph_ok:
        gcl = v["y"] + v["f1"] + v["f2"]
        Cx = ch.mul(g.Q2, g.Q3, H, v["x"], gcl)
        normal = (ch.mul(H, v["x"]) + ch.mul(H, gcl) + ch.mul(v["x"], gcl)
                  - ch.mul(g.P, H + v["x"] + gcl) + ch.mul(g.P, g.P))
        vC = vector(QQ, [ch.integrate(ch.mul(Cx, p)) for p in prods])
        # projection square via a basis of the row space
        piv = gram.pivot_rows()
        Gb = gram.matrix_from_rows_and_columns(piv, piv)
        cv = Gb.inverse() * vector(QQ, [vC[i] for i in piv])
        Cvert2 = cv * Gb * cv
        CC = ch.integrate(ch.mul(Cx, normal))
        out["graph"] = {
            "N_blowup_points": n3 * k, "c2_C": str(ch.integrate(ch.mul(Cx, c[2]))),
            "C_C": str(CC), "G_C": str(ch.integrate(ch.mul(Cx, G))),
            "x_C": str(ch.integrate(ch.mul(Cx, x))),
            "C_vert_squared": str(Cvert2), "C_perp_squared": str(CC - Cvert2),
            "C_vert_in_span_HD": bool(matrix(QQ, [vec(cc) for cc in cond] + [vC]).rank()
                                      == matrix(QQ, [vec(cc) for cc in cond]).rank()),
            "pairings": [str(t) for t in vC]}
    # zero-exotic family line: transversal fluxes with exotic indices zero
    T = matrix(QQ, [vec(cc) for cc in cond])
    E = matrix(QQ, [vec(surf[m]) for m in EXOTICS])
    K = T.stack(E).right_kernel()
    out["zero_exotic_dimension"] = int(K.dimension() - gram.right_kernel().dimension())
    return out, (g, G, surf, prods, gram)


def main(rows):
    data = {}
    for row in rows:
        out, _ = analyse(tuple(row))
        data["%d,%d,%d,%d" % tuple(row)] = out
        print(json.dumps(out), flush=True)
    (HERE / "rows_data.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    rows = [tuple(map(int, a.split(","))) for a in sys.argv[1:]] or list(TABLE_3_2)
    main(rows)
