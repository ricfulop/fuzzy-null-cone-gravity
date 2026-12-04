"""Class-level obstruction finder in the seven-dimensional engine (passagemath-singular).

Rows: (1, 3, 7, 3) (row 33, the Task 3 cheap pass) and (3, 1, 5, 1) (row 43,
an independent cross-check of geometry43.py in a different ambient).

PROVENANCE: the flux determination (transversality, gauge and target indices
(3.20), corrected 1p class) follows Audit X17A, commit 1ab4db9,
exploratory/wave17_audit_x17a_matter_parity_p3/rows.py:analyse.  The surface
list (graph surfaces of all four bisections and their other sheets, fibral
surfaces over lines of the gauge divisors) is new for Track 18B.

Surfaces here are entered by their complete-intersection classes only.  On row
43 the same generators are certified on explicit members (surfaces43.py); on
row 33 they are class-level: the tunings exist degree-wise (recorded in
"tunings") but no member is certified, so row-33 classes are labelled
"class-level".  Writes rows7.json.
"""
import json
from pathlib import Path

from sage.all__sagemath_singular import QQ, ZZ, matrix, vector

from chow43 import chern_parts
from engine7 import RowGeometry
from paper_data import EXOTICS, MATTER, TABLE_A1, TARGET, coefficient_degrees, parse
from toric43 import MONOMIALS

HERE = Path(__file__).resolve().parent
ROWS = ((1, 3, 7, 3), (3, 1, 5, 1))
BASIS = ("H", "x", "y", "e1", "f1", "f2")
FIBRAL = ("e0", "e1", "f0", "f1", "f2")
SECTIONS = ("x", "t", "y", "s")


def section_requirements(row, V, D):
    """Coefficients that must vanish on the base line for V(V, line, D) to lie in Y:
    every monomial of P without the coordinates V and D (eq. 3.7).  A requirement
    on a degree-0 coefficient (d8) cannot be met on a member of the row."""
    deg = coefficient_degrees(*row)
    need = sorted(i for i, m in MONOMIALS.items() if V not in m.split() and D not in m.split())
    return need, [i for i in need if deg[i] == 0]


def tunings(row):
    """Degree bookkeeping for the four graph tunings (all degrees must be >= 0)."""
    n2, n3, s7, s9 = row
    d = coefficient_degrees(*row)
    k = s7 - 4
    return {
        "T_x": {"ell": k, "m": d[10] - k, "L9": d[9] - 1, "L10": d[10] - 1},
        "T_t": {"lam": d[2] - d[1], "R3": d[3] - 1, "consistent": d[3] - d[2] == d[2] - d[1]},
        "T_s": {"mu": d[5] - d[1], "R5": d[5] - 1, "consistent": d[8] + n2 - d[5] == d[5] - d[1]},
        "T_y": {"ell_prime": d[10], "R7": d[7] - 1, "consistent": d[3] + d[10] == d[7] == n2 + n3},
    }


def analyse(row):
    n2, n3, s7, s9 = row
    g = RowGeometry(*row)
    ch, v, H = g.ch, g.v, g.H
    deg = coefficient_degrees(*row)
    sym = {"K": 4 * H, "S7": s7 * H, "S9": s9 * H, "W2": n2 * H, "W3": n3 * H,
           "E1": v["e1"], "F1": v["f1"], "F2": v["f2"], "F0": v["f0"], "X": v["x"], "Y": v["y"]}
    surf = {k: ch.nf(parse(e, sym)) for k, e in TABLE_A1.items()}
    a_cls = deg[1] * H + v["e0"] + 2 * v["x"]
    c_cls = deg[7] * H + v["x"] + v["t"]
    surf["1p"] = ch.nf(a_cls * c_cls - v["y"] * a_cls - v["s"] * c_cls - v["t"] * v["f0"])
    basis = {"H": H, "x": v["x"], "y": v["y"], "e1": v["e1"], "f1": v["f1"], "f2": v["f2"]}
    pairs = [(BASIS[i], BASIS[j]) for i in range(6) for j in range(i, 6)]
    prods = [ch.mul(basis[a], basis[b]) for a, b in pairs]

    def vec(f):
        return [g.onY(ch.mul(f, p)) for p in prods]

    def svec(S):
        return [ch.integrate(ch.mul(S, p)) for p in prods]

    gram = matrix(QQ, [vec(p) for p in prods])
    rank = gram.rank()
    D, _, _ = gram.change_ring(ZZ).smith_form()
    cY = g.cY
    chi = g.onY(cY[4])
    c2 = cY[2]
    cond = [ch.mul(H, basis[d]) for d in BASIS]
    A = matrix(QQ, [vec(cc) for cc in cond] + [vec(surf[m]) for m in MATTER])
    rhs = [0] * len(cond) + [TARGET[m] for m in MATTER]
    sol = A.solve_right(vector(QQ, rhs))
    kernel_extra = A.right_kernel().dimension() - gram.right_kernel().dimension()
    G = ch.nf(sum(s * p for s, p in zip(sol, prods)))
    assert {m: g.onY(ch.mul(G, surf[m])) for m in MATTER} == {m: TARGET[m] for m in MATTER}
    G2 = g.onY(ch.mul(G, G))
    x = G + c2 / 2
    X, T, Yd, S = v["x"], v["t"], v["y"], v["s"]
    E0, E1, F0, F1, F2 = v["e0"], v["e1"], v["f0"], v["f1"], v["f2"]
    Q2, Q3, P = g.Q2, g.Q3, g.P
    gens = {
        "C_x": [Q2, Q3, H, X, Yd + F1 + F2],
        "C_x_sheet2": [Q2, Q3, H, X, (deg[10] - (s7 - 4)) * H + Yd],
        "C_t": [Q2, Q3, H, T, Yd],
        "C_t_sheet2": [Q2, Q3, H, T, deg[1] * H + Yd],
        "C_s": [Q2, Q3, H, S, E0 + X],
        "C_s_sheet2": [Q2, Q3, H, S, deg[1] * H + X],
        "C_y": [Q2, Q3, H, Yd, E0 + F0 + F1 + X],
        "C_y_sheet2": [Q2, Q3, H, Yd, deg[3] * H + X],
        "E0_line": [E0, H, H, Q3, P], "E1_line": [E1, H, H, Q3, P],
        "F0_line": [F0, H, H, Q2, P], "F1_line": [F1, H, H, Q2, P], "F2_line": [F2, H, H, Q2, P],
    }
    # sections of fibral divisors over a line of the gauge divisor (Track 18B, new):
    # E_i over a line l of W2:  W2 cubic/quadric -> l = {L1 = L2 = 0} in W2, Q2 implied,
    #                           class E_i H H [D] Q3;
    #                           W2 plane         -> l = W2 cap {L = 0}, class E_i H [D] Q3 Q2.
    # F_i over a line of W3 likewise with Q2 and Q3 exchanged.
    sections = {}
    sr = {tuple(sorted(c)) for c in ch.sr}
    for V in FIBRAL:
        for Dn in SECTIONS:
            if any(set(c) <= {V, Dn} for c in sr):
                continue
            need, const = section_requirements(row, V, Dn)
            other, own = (Q3, Q2) if V.startswith("e") else (Q2, Q3)
            nV = n2 if V.startswith("e") else n3
            # degree > 1: own lift implied by V and the two planes; plane: keep own lift
            sg = ([v[V], H, H, v[Dn], other] if nV > 1 else [v[V], H, v[Dn], other, own])
            sections[f"{V}|{Dn}"] = (sg, need, const)
            if not const:
                gens[f"sec_{V}|{Dn}"] = sg
    surfaces = {}
    for name, gl in gens.items():
        cls = ch.mul(*gl)
        rec = {"pairings": [str(a) for a in svec(cls)],
               "c2_S": str(ch.integrate(ch.mul(cls, c2))),
               "G_S": str(ch.integrate(ch.mul(cls, G))),
               "x_S": str(ch.integrate(ch.mul(cls, x)))}
        nY = chern_parts(ch, gl, [Q2, Q3, P], 2)
        rec["S_S"] = str(ch.integrate(ch.mul(cls, nY[2])))
        tS = chern_parts(ch, g.divisors, gl, 2)
        rec["chi_top"] = str(ch.integrate(ch.mul(cls, tS[2])))
        rec["K_S_squared"] = str(ch.integrate(ch.mul(cls, tS[1], tS[1])))
        surfaces[name] = rec
    fam = {}
    for n in range(0, 19):
        xn = ch.nf(QQ(n) / 3 * G + c2 / 2)
        fam[str(n)] = {"pairings": [str(a) for a in vec(xn)],
                       "N_D3": str(chi / 24 - QQ(n * n) / 9 * G2 / 2)}
    T_ = matrix(QQ, [vec(cc) for cc in cond])
    E_ = matrix(QQ, [vec(surf[m]) for m in EXOTICS])
    return {"row": list(row), "degrees": {str(i): d for i, d in deg.items()},
            "chi": int(chi), "c2_squared": int(g.onY(ch.mul(c2, c2))),
            "product_names": ["%s*%s" % p for p in pairs],
            "gram": [[int(a) for a in r] for r in gram.rows()], "rank_L_sage": int(rank),
            "smith_sage": [int(D[i, i]) for i in range(rank)],
            "flux_kernel_beyond_L": int(kernel_extra),
            "zero_exotic_dimension": int(T_.stack(E_).right_kernel().dimension()
                                         - gram.right_kernel().dimension()),
            "c2_pairings": [str(a) for a in vec(c2)], "G_pairings": [str(a) for a in vec(G)],
            "x_pairings": [str(a) for a in vec(x)], "G_squared": str(G2),
            "x_squared": str(g.onY(ch.mul(x, x))), "N_D3": str(chi / 24 - G2 / 2),
            "tunings": tunings(row), "surfaces": surfaces, "family_line": fam,
            "section_requirements": {k: {"vanish_on_line": need, "needs_constant_zero": const,
                                         "realizable": not const}
                                     for k, (_, need, const) in sections.items()}}


def main():
    out = {}
    for row in ROWS:
        res = analyse(row)
        out["%d,%d,%d,%d" % row] = res
        print(json.dumps({k: res[k] for k in ("row", "chi", "smith_sage", "G_squared", "N_D3",
                                              "x_squared", "tunings")}), flush=True)
        for k, s in res["surfaces"].items():
            print(" ", k, s["c2_S"], s["G_S"], s["x_S"], s["S_S"], s["chi_top"], s["K_S_squared"],
                  flush=True)
    (HERE / "rows7.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
