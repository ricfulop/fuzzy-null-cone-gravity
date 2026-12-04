"""Audit X19B: exact row-33 invariants, flux, lattice and point-fibre pairings.

Writes row33_intersections.json.  All numbers are exact rationals.
"""
import json
from fractions import Fraction
from pathlib import Path

from sage.all__sagemath_singular import QQ

from lattice import coordinates, lattice_data, order_mod_L, rank_upper_bound
from model import Flux, Y31, table_vector
from pointfibre import surface_records
from toricfan import ROW33

HERE = Path(__file__).resolve().parent


def onep_residual(model):
    """X17A positive-singlet residual class: a*c - y*a - s*c - t*f0 (see decisions A05)."""
    C, D, H, deg = model.C, model.C.D, model.C.H, model.degrees
    a = deg[1] * H + D["e0"] + 2 * D["x"]
    c = deg[7] * H + D["x"] + D["t"]
    return a * c - D["y"] * a - D["s"] * c - D["t"] * D["f0"]


def row_core(row):
    m = Y31(row)
    C = m.C
    F_lit = Flux(m)
    corr = onep_residual(m) - F_lit.surf["1p"]
    k_h2 = [k for k in range(-8, 9) if F_lit.same_in_L(corr, k * C.H * C.H)]
    F = Flux(m, onep=corr)
    G = F.G
    x = G + m.c2 / 2
    chi = m.chi()
    g2 = m.iY(G * G)
    gram = [[int(v) for v in row_] for row_ in F.gram.rows()]
    assert all(F.gram[i, j] == int(F.gram[i, j]) for i in range(21) for j in range(21))
    lat = lattice_data(gram)
    xc = coordinates(lat, F.pair_vector(x))
    x6 = 2 * G + m.c2 / 2
    x6c = coordinates(lat, F.pair_vector(x6))
    extra = [C.D[k] for k in m.compensators] + [C.D["x"] * C.D["s"]]
    upper = rank_upper_bound(C, extra)
    pub_lit = F_lit.published(table_vector(row))
    pub_cor = F.published(table_vector(row))
    out = {
        "row": list(row),
        "ambient": C.checks,
        "basis_divisors": C.basis_names,
        "all_cones_degree_one": C.all_cones_degree_one(),
        "monomials": {str(i): v for i, v in m.monomials.items()},
        "c1_restricts_to_zero": m.c1_restricts_to_zero,
        "chi": str(chi), "G_squared": str(g2), "N_D3": str(Fraction(chi) / 24 - g2 / 2),
        "rank_L_gram": F.rank_L, "rank_conditions": F.cond_rank,
        "rank_upper_bound_relations": upper,
        "relations_used_for_upper_bound": "SR + linear + compensators restrict to 0 + D_x D_s = 0 (d8 != 0)",
        "smith": lat["smith"], "discriminant": lat["discriminant"],
        "x_order_mod_L": order_mod_L(xc),
        "x_square": str(m.iY(x * x)), "c2_square": str(m.iY(m.c2 * m.c2)),
        "x_c2": str(m.iY(x * m.c2)),
        "six_family_order_mod_L": order_mod_L(x6c),
        "six_family_N_D3": str(Fraction(chi) / 24 - 2 * g2),
        "chiral_indices": {k: str(m.iY(G * F.surf[k])) for k in F.surf},
        "onep_residual_minus_literal_equals_kH2_in_L": k_h2,
        "published_literal_1p_equals_solved": F_lit.same_in_L(pub_lit, G),
        "published_residual_1p_equals_solved": F.same_in_L(pub_cor, G),
    }
    # 2_1 reading independence
    F_alt = Flux(m, two1="2_1_alt", onep=corr)
    out["solution_independent_of_2_1_reading"] = F_alt.same_in_L(F_alt.G, G)
    return m, F, G, x, pub_cor, out


def main():
    m, F, G, x, pub, out = row_core(ROW33)
    C = m.C
    recs = surface_records(m, {"G": C.reduce(G), "G_published": C.reduce(pub), "c2": m.c2})
    for k, r in recs.items():
        if r.get("cone"):
            g = Fraction(r["G_groebner"])
            # published and solved agree in H^4(Y); a surface can only see a
            # difference if it is NOT contained in any member (needs d8 = 0).
            r["realizable_with_d8_nonzero"] = not (r["needs_d8"] and m.degrees[8] == 0)
            r["published_equals_solved_on_surface"] = Fraction(r["G_published_groebner"]) == g
            if r["realizable_with_d8_nonzero"]:
                assert r["published_equals_solved_on_surface"]
            c2 = Fraction(r["c2_groebner"])
            assert Fraction(r["c2_normal_bundle"]) == c2
            r["x"] = str(g + c2 / 2)
            r["four_x"] = str(4 * (g + c2 / 2))
            r["x_integral"] = (g + c2 / 2).denominator == 1
            # six-family and general n/3 family checks on the same surface
            r["six_family_x"] = str(2 * g + c2 / 2)
    out["point_fibre_surfaces"] = recs
    s = recs["e1,f1"]
    out["witness_surface"] = {
        "pair": ["e1", "f1"], "class": "H^3 E1 F1",
        "G": s["G_groebner"], "c2": s["c2_groebner"], "x": s["x"], "four_x": s["four_x"],
        "marked_residue_mod4": int(Fraction(s["four_x"])) % 4,
        "S_dot_S": s["S_dot_S_in_Y"], "euler_S": s["euler_S"], "wu_parity_ok": s["wu_parity_ok"],
    }
    (HERE / "row33_intersections.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps(out["witness_surface"]), out["chi"], out["G_squared"], out["N_D3"], out["smith"],
          out["x_order_mod_L"], out["rank_upper_bound_relations"])


if __name__ == "__main__":
    main()
