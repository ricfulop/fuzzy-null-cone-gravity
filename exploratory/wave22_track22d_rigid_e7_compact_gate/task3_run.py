"""Task 3 driver: the three global checks on the amended lift (exact), written to task3.json.

C06  chi(Y4) by route E1 (Stanley-Reisner integration on the smooth toric 6-fold V, ring.py) on
     L1+, L2+, L3+ and route E2 (symbolic pushforward, pushforward.py) on X, L1, L1+, L2+, L3+.
C07  half-squares (1/2) G_vert^2 by ambient integration on L1+ (P0, B45, C45), remainder
     half-square from the Sigma lattice, N_D3 = chi/24 - (1/2)G_vert^2 - (1/2)G_rem^2.
C08  shifted quantization on L1+: x_vert = G_vert + c2/2 against L_amb (task3.membership), with
     two mutation controls (the c2/2 shift dropped; G_vert shifted by half a Cartan surface).
C10  point-fibre screen: the surface S_p over each of the 25 (4,6,12) points by two routes
     (nonambient.point_surface toric star, nonambient.point_surface_ambient), x.S = c2.S/2; the
     Cartan-over-curve surfaces T_jk; no new codimension-3 loci over the exceptional divisors.
C11  verticality and transversality for every base divisor of the lift (incl. r1..r5), and
     (x3 - x4).D|Sigma = 0 for the restricted generators (G_rem is orthogonal to L_amb's base part).
C13  x3 - x4 pairs to zero with the restrictions of all 14 toric divisors of X~+, which generate
     H^2(B~+, Z) and H^2(B~+, Z/n) for all n (g003.py; Smith invariants all 1), so it pushes
     forward to zero in H_2(B~+, Z).
C05  over the exceptional divisors (all inside {wA = 0}, where zA != 0) the fibration is the
     Weierstrass model W = y^2 z - x^3 - zA^3 f3 x z^2 - zA^5 g5 z^3 with f3, g5 total transforms;
     its fibres are plane cubics (flat), and ord_E(f, g, Delta) = (0, 0, 0) when f3 and g5 have
     multiplicity 0 along every centre (read off from the monomials).
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import base  # noqa: E402
import fluxdata as FD  # noqa: E402
import members  # noqa: E402
import nonambient as NA  # noqa: E402
import pushforward as PF  # noqa: E402
import ring  # noqa: E402
import task3  # noqa: E402

CREM = NA.CREM


def mutation_polys(Lf):
    """Mutation controls for C08: (a) G_vert without the c2/2 shift for B45; (b) x_vert(B45)
    plus half of one Cartan surface C_1 . D_E1 (a half-integral change in the ambient lattice)."""
    g = Lf.g_vert("B45")
    half = {k: Fr(v, 2) for k, v in ring.pmul(Lf.lin(Lf.cartan(1)), Lf.lin(Lf.base_div("u4")), 2).items()}
    return {"MUT_no_c2_shift_B45": g, "MUT_half_cartan_B45": ring.padd(Lf.x_vert("B45"), half)}


def c05(lift="L1+", seed=22041):
    fx = base.fan_x()
    mem = members.random_member(seed, fx)
    steps = base.lift_steps(lift)
    out = {}
    for key in ("f3", "g5"):
        _, mults, _ = base.transform_monomials(fx, steps, [e for _, e in mem[key]], proper=False)
        out[f"{key}_multiplicity_along_centres"] = mults
    out["ord_E_f_g_Delta"] = [0, 0, 0] if all(m == 0 for k in out for m in out[k]) else None
    return out


def main(skip_membership=False):
    t0 = time.process_time()
    res = {"lift": "L1+"}
    # C06 route E2 everywhere, route E1 on the three amended lifts
    poly = PF.chi_polynomial()
    res["chi_E2"] = {}
    for b in ("X", "L1", "L1+", "L2+", "L3+"):
        nums, c1L = PF.base_numbers(b)
        res["chi_E2"][b] = {"chi": int(PF.evaluate(poly, nums)), "c1_equals_L": c1L}
    res["chi_E1"] = {}
    lifts = {}
    for b in ("L1+", "L2+", "L3+"):
        Lf = task3.Lift(b)
        lifts[b] = Lf
        chi, c1zero = Lf.R.euler()
        res["chi_E1"][b] = {"chi": int(chi), "c1_zero": bool(c1zero)}
    res["C06_euler_two_routes"] = len({v["chi"] for v in res["chi_E1"].values()} |
                                      {v["chi"] for v in res["chi_E2"].values()}) == 1
    chi = res["chi_E1"]["L1+"]["chi"]
    Lf = lifts["L1+"]
    lab = Lf.labels()
    res["cartan_labels"] = {"labels": lab["labels"], "affine_check_all_ab": lab["affine_check_all_ab"],
                            "sigma_gram": [[str(x) for x in r] for r in lab["sigma_gram"]]}
    # C07
    hs = {c: Lf.half_square(c) for c in FD.COSETS}
    rem = NA.remainder_half_square()
    res["half_squares_vertical"] = {c: str(v) for c, v in hs.items()}
    res["half_square_remainder"] = str(rem)
    res["half_squares_match_frozen"] = all(hs[c] == FD.HALF_SQUARES_FROZEN[c] for c in hs) and rem == FD.REMAINDER_HALF_SQUARE_FROZEN
    nd3 = {c: Fr(chi, 24) - hs[c] - rem for c in hs}
    res["N_D3"] = {c: str(v) for c, v in nd3.items()}
    res["C07_ND3_nonneg_integer"] = {c: v.denominator == 1 and v >= 0 for c, v in nd3.items()}
    # C10
    pb = NA.point_surface()
    pa = NA.point_surface_ambient(Lf)
    res["point_fibre"] = {"route_B": {"chi_S": int(pb["chi_S"]), "c2Y_dot_S": int(pb["c2Y_dot_S"]),
                                      "self_intersections": pb["self_intersections"], "neighbours": pb["neighbours"]},
                          "route_A": {"chi_S": str(pa["chi_S"]), "c2Y_dot_S": str(pa["c2Y_dot_S"])}}
    res["point_fibre"]["x_dot_S"] = str(Fr(pb["c2Y_dot_S"], 2))
    res["point_fibre"]["routes_agree"] = (Fr(pa["c2Y_dot_S"]) == Fr(pb["c2Y_dot_S"])
                                          and Fr(pa["chi_S"]) == Fr(pb["chi_S"]))
    tjk = {}
    for c in FD.COSETS:
        rows = NA.remainder_screen(Lf, c)
        tjk[c] = {"n_surfaces": len(rows), "non_integral": [(r["j"], r["k"], str(r["x_dot_T"])) for r in rows
                                                            if Fr(r["x_dot_T"]).denominator != 1]}
    res["cartan_over_curve_T_jk"] = tjk
    res["C10_point_fibre_screen"] = {c: Fr(pb["c2Y_dot_S"], 2).denominator == 1 and not tjk[c]["non_integral"]
                                     for c in FD.COSETS}
    res["C05_exceptional_fibres"] = c05()
    # C11 and C13
    res["transversality_violations"] = {c: [list(map(str, v)) for v in Lf.transversality(c)] for c in FD.COSETS}
    res["crem_dot_restricted_generators"] = {n: str(NA.dot(CREM, NA.MARK[n])) for n in FD.BASE_A}
    res["C11_vertical_transversal"] = {c: not res["transversality_violations"][c]
                                       and all(NA.dot(CREM, NA.MARK[n]) == 0 for n in FD.BASE_A) for c in FD.COSETS}
    import mu
    res["crem_dot_all_14_divisors"] = {n: str(NA.dot(CREM, v)) for n, v in mu.SIGMA_RES.items()}
    res["C13_hypercharge_massless"] = all(NA.dot(CREM, v) == 0 for v in mu.SIGMA_RES.values())
    # C08
    if not skip_membership:
        res["membership"] = task3.membership(Lf, extra=mutation_polys(Lf))
        res["C08_shifted_quantization"] = {c: res["membership"][c]["member"] for c in FD.COSETS}
        res["C08_mutations_fail"] = all(not res["membership"][k]["member"] for k in res["membership"] if k.startswith("MUT_"))
    res["cpu_seconds"] = round(time.process_time() - t0, 1)
    return res


if __name__ == "__main__":
    out = main(skip_membership="--skip-membership" in sys.argv)
    (HERE / "task3.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False, default=str) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k.startswith("C") or k in ("N_D3", "chi_E1", "chi_E2", "cpu_seconds")},
                     indent=1, default=str))
