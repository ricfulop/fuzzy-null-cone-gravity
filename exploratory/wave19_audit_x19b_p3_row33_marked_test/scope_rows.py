"""Audit X19B: point-fibre screen on every P^3 row of Table 3.2 (class level).

For each row: the solved three-family flux (Table A.1 classes with the X17A
positive-singlet residual), agreement with the printed vector (corrected vector
for row 43), the rank of L and a relation upper bound, and the marks of the
point-fibre surfaces V(e_i, f_j) over a point of W2 n W3 with the coefficients
that must vanish there.  A mark is only a certified obstruction once a smooth
member containing the surface is exhibited (done for rows 33, 43 and 38 elsewhere).
"""
import json
from fractions import Fraction
from pathlib import Path

from analysis33 import onep_residual
from lattice import rank_upper_bound
from model import Flux, Y31, table_vector
from paperdata import CORRECTED_ROW43
from pointfibre import surface_records
from toricfan import ROW33, ROW38, ROW39, ROW43, ROW44

HERE = Path(__file__).resolve().parent


def row_screen(row):
    m = Y31(row)
    C = m.C
    F_lit = Flux(m)
    corr = onep_residual(m) - F_lit.surf["1p"]
    F = Flux(m, onep=corr)
    G = F.G
    chi = Fraction(m.chi())
    g2 = m.iY(G * G)
    vec = CORRECTED_ROW43 if row == ROW43 else table_vector(row)
    extra = [C.D[k] for k in m.compensators]
    if m.degrees[8] == 0:
        extra.append(C.D["x"] * C.D["s"])
    out = {"row": list(row), "lifted": m.lifted, "deg_d8": m.degrees[8], "chi": str(chi),
           "G_squared": str(g2), "N_D3": str(chi / 24 - g2 / 2),
           "rank_L_gram": F.rank_L, "rank_conditions": F.cond_rank,
           "rank_upper_bound_relations": rank_upper_bound(C, extra),
           "table_vector_equals_solved": F.same_in_L(F.published(vec), G),
           "table_vector_equals_solved_with_literal_1p": F_lit.same_in_L(F_lit.published(vec), G),
           "onep_residual_minus_literal_equals_kH2_in_L": [
               k for k in range(-8, 9) if F_lit.same_in_L(corr, k * C.H * C.H)],
           "chiral_indices": {k: str(m.iY(G * F.surf[k])) for k in F.surf}}
    recs = surface_records(m, {"G": C.reduce(G), "c2": m.c2})
    surf = {}
    for k, r in recs.items():
        if not r.get("cone"):
            surf[k] = {"cone": False}
            continue
        g, c2 = Fraction(r["G_groebner"]), Fraction(r["c2_groebner"])
        xs = g + c2 / 2
        surf[k] = {"needed_d": r["needed_d"],
                   "needs_constant_d8": r["needs_d8"] and m.degrees[8] == 0,
                   "G": str(g), "c2": str(c2), "x": str(xs), "x_integral": xs.denominator == 1,
                   "S_dot_S": r["S_dot_S_in_Y"], "wu_parity_ok": r["wu_parity_ok"]}
    out["point_fibre_surfaces"] = surf
    return out


def main():
    res = {}
    for row in (ROW33, ROW43, ROW38, ROW44, ROW39):
        res[",".join(map(str, row))] = row_screen(row)
        r = res[",".join(map(str, row))]
        print(row, r["N_D3"], r["rank_L_gram"], r["rank_upper_bound_relations"], r["table_vector_equals_solved"],
              {k: (v.get("x"), v.get("needed_d")) for k, v in r["point_fibre_surfaces"].items()}, flush=True)
    (HERE / "scope_rows.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
