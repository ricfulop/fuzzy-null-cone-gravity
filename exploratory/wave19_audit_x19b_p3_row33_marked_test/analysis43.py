"""Audit X19B: row-43 Cartan-compensated candidate x' = x + 3U and the point surface Z.

Definitions (X18B, commit e83de7e, report section "Flux rank ..." OPEN item):
  S       = V(e1, L1, L2, s), the fibral section over the X18B line l on W2,
            ambient class E1 H^2 [s];
  q       = S . (E1 H)  (fibre charge, X18B: -1);
  S_perp  = S - pi_L(S)  (orthogonal projection onto L_Q);
  T_f     = j_* p^* f for a curve class f on the cubic W2, with
            T_f . T_g = -2 f.g and S . T_f = q (l . f)   (X18B, MAJOR item);
  U       = S_perp + (q/2) T_{l - H/3},   U^2 = S_perp^2 - (2/3) q^2;
  x'      = x + 3U = x - 3 pi_L(S) + 3S - (3/2) T_l + (1/2) E1 H   (q = -1).
The point surface Z = V(a, b, e1, f1) over p' = [w:a:b:c] = [0:0:0:1] misses the
supports of S and T_l (both over l, and p' is not on l), and H restricts to zero
on Z, so x'.Z = (x - 3 pi_L(S)) . Z.  Exact numbers only.
"""
import json
from fractions import Fraction
from pathlib import Path

from sage.all__sagemath_singular import QQ, PolynomialRing

from analysis33 import onep_residual
from lattice import coordinates, lattice_data, order_mod_L, rank_upper_bound
from model import Flux, Y31, table_vector, to_fraction
from paperdata import CORRECTED_ROW43
from pointfibre import surface_records
from smooth import evaluate, surface_in_charts
from toricfan import ROW43

HERE = Path(__file__).resolve().parent
P_PRIME = (0, 0, 0, 1)  # (w, a, b, c)


def projection(F, lat, pair_vec):
    """pi_L of a class with given pairings, as a ring element in the product span."""
    alpha = coordinates(lat, pair_vec)
    coeffs = lat["coeffs"]
    out = 0
    for k, a in enumerate(alpha):
        if a:
            out += QQ(a.numerator) / QQ(a.denominator) * sum(int(coeffs[k, j]) * F.products[j]
                                                            for j in range(len(F.products)))
    return out, alpha


def line_checks(data, line):
    R = PolynomialRing(QQ, ["r", "t"])
    r, t = R.gens()
    # parametrize the line V(L1, L2) in (w, a, b, c) by a kernel basis
    from sage.all__sagemath_singular import matrix
    K = matrix(QQ, line).right_kernel().basis()
    pt = [K[0][i] * r + K[1][i] * t for i in range(4)]
    return {
        "W2_on_line": evaluate(data["W2"], pt) == 0,
        "d1_on_line": evaluate(data["coefficients"]["1"], pt) == 0,
        "d5_on_line": evaluate(data["coefficients"]["5"], pt) == 0,
    }


def main():
    m = Y31(ROW43)
    C = m.C
    D, H = C.D, C.H
    F_lit = Flux(m)
    corr = onep_residual(m) - F_lit.surf["1p"]
    F = Flux(m, onep=corr)
    G = F.G
    x = G + m.c2 / 2
    chi = Fraction(m.chi())
    g2 = m.iY(G * G)
    out = {"row": list(ROW43), "chi": str(chi), "G_squared": str(g2), "N_D3": str(chi / 24 - g2 / 2)}
    out["rank_L_gram"] = F.rank_L
    out["rank_upper_bound_relations"] = rank_upper_bound(C, [D["z"], D["x"] * D["s"]])
    out["corrected_vector_equals_solved"] = F.same_in_L(F.published(CORRECTED_ROW43), G)
    out["printed_vector_equals_solved"] = F.same_in_L(F.published(table_vector(ROW43)), G)
    gram = [[int(v) for v in r] for r in F.gram.rows()]
    lat = lattice_data(gram)
    out["smith"] = lat["smith"]
    out["x_order_mod_L"] = order_mod_L(coordinates(lat, F.pair_vector(x)))
    # the X18B section S over the line
    Scls = D["e1"] * H * H * D["s"]
    sv = [C.integrate(Scls * p) for p in F.products]
    piS, alpha = projection(F, lat, sv)
    assert all(a == b for a, b in zip(F.pair_vector(piS), sv))
    proj_sq = m.iY(piS * piS)
    # normal bundle of S in Y: c(N_{S/X}) / c(N_{Y/X})
    cN = C.chern_total([D["e1"], D["s"], H, H], m.normal, 2)
    S_self = C.integrate(Scls * cN[2])
    q = C.integrate(Scls * D["e1"] * H)
    GS = C.integrate(Scls * G)
    c2S = C.integrate(Scls * m.c2)
    out["S43"] = {"class": "E1 H^2 [s]", "S_dot_S": str(S_self), "charge_q": str(q),
                  "pi_L_S_square": str(proj_sq), "G": str(GS), "c2": str(c2S),
                  "x": str(GS + c2S / 2)}
    # T_H = E1 H check of the Cartan formula T_f.T_g = -2 f.g with f = g = H|W2 (H.H on cubic = 3)
    out["T_H_square"] = str(m.iY(D["e1"] * H * D["e1"] * H))
    out["T_H_square_expected"] = str(-2 * 3 * 1)
    U2 = S_self - proj_sq - Fraction(2, 3) * q * q
    out["U_square"] = str(U2)
    a = 3
    Gp2 = g2 + a * a * U2
    out["Gprime_square"] = str(Gp2)
    out["N_D3_prime"] = str(chi / 24 - Gp2 / 2)
    # x'.S and G'.S using S.T_l = q l.l = q(-1), S.T_H = q
    S_T_prim = q * (Fraction(-1) - Fraction(1, 3))
    U_S = S_self - proj_sq + (q / 2) * S_T_prim
    out["U_dot_S"] = str(U_S)
    out["x_prime_dot_S"] = str(GS + c2S / 2 + a * U_S)
    out["G_prime_dot_S"] = str(GS + a * U_S)
    # point surface Z and the vertical part of x'
    vert = x - 3 * piS + D["e1"] * H / 2
    recs = surface_records(m, {"G": C.reduce(G), "c2": m.c2, "piS": C.reduce(piS),
                               "vert": C.reduce(vert), "E1H": C.reduce(D["e1"] * H)},
                           pairs=[("e1", "f1"), ("e0", "f1"), ("e1", "f2"), ("e1", "f0"), ("e0", "f0")])
    z = recs["e1,f1"]
    out["Z"] = {k: z[k] for k in ("needed_d", "star_cycle", "G_groebner", "c2_groebner", "c2_normal_bundle",
                                 "piS_groebner", "vert_groebner", "E1H_groebner", "S_dot_S_in_Y",
                                 "euler_S", "wu_parity_ok")}
    xZ = Fraction(z["G_groebner"]) + Fraction(z["c2_groebner"]) / 2
    xpZ = xZ - 3 * Fraction(z["piS_groebner"]) + Fraction(z["E1H_groebner"]) / 2
    assert xpZ == Fraction(z["vert_groebner"])
    out["Z"]["x"] = str(xZ)
    out["Z"]["x_prime"] = str(xpZ)
    out["Z"]["four_x_prime"] = str(4 * xpZ)
    out["Z"]["marked_residue_mod4"] = int(4 * xpZ) % 4 if (4 * xpZ).denominator == 1 else None
    # four times the vertical part: integral combination of products?
    vc = coordinates(lat, F.pair_vector(vert))
    out["vertical_part_order_mod_L"] = order_mod_L(vc)
    out["other_point_surfaces"] = {k: {kk: r[kk] for kk in ("needed_d", "G_groebner", "c2_groebner")}
                                   for k, r in recs.items() if r.get("cone") and k != "e1,f1"}
    for k, r in out["other_point_surfaces"].items():
        r["x"] = str(Fraction(r["G_groebner"]) + Fraction(r["c2_groebner"]) / 2)
    # exact geometry of the tuned member
    tuned = json.loads((HERE / "inputs/row43_tuned_19b.json").read_text())
    ref = json.loads((HERE / "inputs/row43_reference_19b.json").read_text())
    line = tuned["line"]
    out["line"] = line
    out["p_prime_off_line"] = [sum(c * p for c, p in zip(L, P_PRIME)) for L in line]
    assert any(out["p_prime_off_line"])
    vals = {"W2": evaluate(tuned["W2"], P_PRIME)}
    for k in z["needed_d"]:
        vals[f"d{k}"] = evaluate(tuned["coefficients"][str(k)], P_PRIME)
    out["tuned_values_at_p_prime"] = vals
    assert all(v == 0 for v in vals.values())
    out["tuned_line_conditions"] = line_checks(tuned, line)
    out["reference_line_conditions"] = line_checks(ref, line)
    out["same_line"] = ref["line"] == tuned["line"]
    assert all(out["tuned_line_conditions"].values()) and all(out["reference_line_conditions"].values())

    def zgens(coord):
        return [coord["a"], coord["b"], coord["e1"], coord["f1"]]

    def sgens(coord):
        w = coord["f0"] * coord["f1"] * coord["f2"]
        base = [w, coord["a"], coord["b"], coord["c"]]
        return [coord["e1"], coord["s"]] + [sum(c * b for c, b in zip(L, base)) for L in line]

    zr = surface_in_charts(tuned, m, zgens)
    sr = surface_in_charts(tuned, m, sgens)
    out["Z_charts"] = zr
    out["S43_charts_in_tuned"] = [{k: r[k] for k in ("cone", "dimension", "contained_in_Y")} for r in sr]
    assert zr and all(r["dimension"] == 2 and r["contained_in_Y"] and r["linear_generators"] for r in zr)
    assert sr and all(r["dimension"] == 2 and r["contained_in_Y"] for r in sr)
    (HERE / "row43_candidate.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("Z_charts", "S43_charts_in_tuned")}, indent=0))


if __name__ == "__main__":
    main()
