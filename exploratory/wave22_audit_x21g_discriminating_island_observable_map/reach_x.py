"""Probe 4: can any capped complete-spin island of the 21G class physically exclude a nearby control?

Inputs are this audit's own results (support.json, one_loop.json, certs.json, joint_lp.json).
The decisive structural statement is the reflection lemma (support_x.py): for any row whose
q-weight vanishes on a neighbourhood of q = 0 (every IR-safe D = 4 row), the half-cap density
rho = cap/2 contributes exactly zero, so the heavy image H of [0, cap] is centrally symmetric
about 0 for any finite set of such rows. Hence c is feasible iff S + C c lies in H = -H, and
at tree level (S = 0) the island is invariant under c -> -c.
"""
from fractions import Fraction as Q
import math

import sympy as sp

from x21g_common import LAM, T6, beta_moment, fstr, read_json, write_json

VIOLATIONS = {  # frozen controls.json wording, in coefficient units
    "reverse_T6": "309/8192 in forward g0",
    "negative_g0_eighth": "1/8 in forward g0",
    "negative_g2_only": "17/8192 in the s^2 forward coefficient",
}


def cf3_cf5_columns(expr, s, q):
    """Bare cf3 column (value at s = 0) and cf5 column (s^2 coefficient) of a contact, as <q^k> sums."""
    poly = sp.Poly(sp.expand(expr), s)
    at0 = sp.Poly(sp.expand(poly.as_expr().subs(s, 0)), q)
    s2 = sp.Poly(sp.expand(poly.coeff_monomial(s**2)), q)

    def smear(p):
        return sum(Q(int(c.p), int(c.q)) * beta_moment(int(m[0])) for m, c in zip(p.monoms(), p.coeffs()))
    return smear(at0), smear(s2)


def higher_local_terms():
    s, q = sp.symbols("s q")
    t, u = -q, q - s
    sig2 = s**2 + t**2 + u**2
    sig3 = s * t * u
    basis = {"g0": sp.Integer(1), "g2": sig2, "g3": sig3, "g4": sig2**2,
             "g5_sig2_sig3": sig2 * sig3, "g6a_sig3_sq": sig3**2, "g6b_sig2_cubed": sig2**3}
    cols = {k: cf3_cf5_columns(v, s, q) for k, v in basis.items()}
    # violation sizes projected on each row (bare columns; dressing changes these by <= 10 %)
    c3 = cols
    viol_cf3 = {"reverse_T6": sum(abs(T6[i]) * abs(c3[k][0]) for i, k in enumerate(("g0", "g2", "g3", "g4"))),
                "negative_g0_eighth": Q(1, 8) * c3["g0"][0],
                "negative_g2_only": Q(17, 16384) * c3["g2"][0]}
    viol_cf5 = {"reverse_T6": sum(abs(T6[i]) * abs(c3[k][1]) for i, k in enumerate(("g0", "g2", "g3", "g4"))),
                "negative_g0_eighth": Q(0),
                "negative_g2_only": Q(17, 16384) * c3["g2"][1]}
    breakeven = {}
    for k in ("g5_sig2_sig3", "g6a_sig3_sq", "g6b_sig2_cubed"):
        a3, a5 = cols[k]
        breakeven[k] = {
            "cf3_column": fstr(a3), "cf5_column": fstr(a5),
            "coefficient_matching_each_violation_cf3": {n: (float(v / abs(a3)) if a3 else None)
                                                        for n, v in viol_cf3.items()},
            "coefficient_matching_each_violation_cf5": {n: (float(v / abs(a5)) if a5 else None)
                                                        for n, v in viol_cf5.items()},
        }
    # geometric continuation of T6 magnitudes (g2 -> g3 -> g4 ratio ~ 0.08-0.7) as a natural size
    t6_ratio = float(T6[3] / T6[1])
    return {"columns": {k: [fstr(a), fstr(b)] for k, (a, b) in cols.items()},
            "violation_projection_cf3": {k: float(v) for k, v in viol_cf3.items()},
            "violation_projection_cf5": {k: float(v) for k, v in viol_cf5.items()},
            "breakeven_coefficients": breakeven,
            "T6_g4_over_g2": t6_ratio,
            "natural_size_g6_estimate_T6_continuation": float(T6[3]) * t6_ratio}


def one_loop_allowance(one, viol_cf3):
    rows = []
    for r in one["E_scan"]:
        rows.append({"E": r["E"], "allowance_cf3_lambda_1_800": r["cf3_at_lambda_1_800_tied"],
                     **{f"ratio_to_{k}": r["cf3_at_lambda_1_800_tied"] / v for k, v in viol_cf3.items()}})
    # log-linear crossing E where the one-loop shift equals each violation (a tied to 4E^2)
    crossing = {}
    pts = [(math.log(r["E"]), r["cf3_at_lambda_1_800_tied"]) for r in one["E_scan"]]
    for k, v in viol_cf3.items():
        crossing[k] = None
        for (l0, a0), (l1, a1) in zip(pts, pts[1:]):
            if (a0 - v) * (a1 - v) <= 0 and a0 != a1:
                crossing[k] = math.exp(l0 + (v - a0) * (l1 - l0) / (a1 - a0))
    return rows, crossing


def lambda_thresholds(floors, viol, src_per_lambda):
    """Smallest lambda for which |S + C c| can exceed the floor N >= F / lambda (size alone).

    Solves src * lambda^2 + v * lambda - F = 0. A root lambda >~ 0.1 means lambda ln(1/E) ~ 1:
    perturbative control is lost there and the source alone excludes the origin.
    """
    out = {}
    for fname, F in floors.items():
        out[fname] = {}
        for k, v in viol.items():
            no_src = F / v if v else None
            disc = v * v + 4 * src_per_lambda * F
            with_src = (-v + math.sqrt(disc)) / (2 * src_per_lambda)
            out[fname][k] = {"lambda_min_without_source": no_src, "lambda_min_with_source": with_src,
                             "source_at_that_lambda": src_per_lambda * with_src}
    return out


def run():
    sup = read_json("results/support.json")
    one = read_json("results/one_loop.json")
    certs = read_json("results/certs.json")
    lp = read_json("results/joint_lp.json")["results"]
    lam = float(LAM)
    hlt = higher_local_terms()
    viol_cf3 = hlt["violation_projection_cf3"]
    floors_cf3 = {  # N * lambda (moment units per unit g0 pairing)
        "certified_any_IR_safe_cf3_weight_b_le_quarter": sup["N_floor_any_weight_cf3_moment"] * lam,
        "certified_any_IR_safe_cf3_weight_b_lt_half": sup["N_floor_any_weight_cf3_moment_b_lt_half"] * lam,
        "certified_S3Beta22": sup["N_floor_S3Beta22_cf3_moment"] * lam,
        "numerical_joint_cf3_cf5_f2_LP": lp["cf3_cf5_f2_g0_refined"]["N_min_per_unit_pairing_times_lambda"],
        "numerical_S3Beta22_beta128": sup["numerical_support"]["pos_times_lambda"],
    }
    rows, crossing = one_loop_allowance(one, viol_cf3)
    dist = certs["symmetry_centre_distances"]
    t6 = max(abs(v) for v in dist["T6"])
    single_row = {
        k: {"target_abs": max(abs(v) for v in dist[k]), "closer_than_T6": max(abs(v) for v in dist[k]) < t6}
        for k in ("reverse_T6", "negative_g0_eighth", "negative_g2_only")}
    s_cf3 = one["cf3"]["S_nominal_per_lambda"]
    vT6 = float(sum(T6[i] * Q(certs["independent_comparison"]["bare_columns"][i]) for i in range(4)))
    # For S3-Beta22: reverse_T6 separable from T6 only if S * v_T6 < 0; g0/8 only if S < (0.1243 - 0.0375)/2.
    g0e = Q(1, 8)
    g0col = certs["independent_comparison"]["g0_column_audit"]
    s_max = (float(g0e) * g0col - vT6) / 2      # |S - g0col/8| > |S + v_T6| iff S < s_max (S > 0)
    out = {
        "reflection_lemma": {
            "statement": ("IR-safe rows (weights vanishing near q = 0): heavy image H of [0, cap] is centrally "
                          "symmetric about 0; at tree level the island is invariant under c -> -c, so "
                          "reverse_T6 is inside whenever T6 is, for every finite system of such rows."),
            "status": "CERTIFIED analytic lemma (Legendre/Wigner completeness at z = +-1) with numerical illustration",
            "consequence_one_loop": ("a sign control can be separated from T6 only through the one-loop source S "
                                     "(order lambda ln(1/E)) or through rows touching q = 0, which diverge at one loop in D = 4"),
        },
        "S3Beta22_single_row": {
            "T6_target_abs": t6, "controls": single_row,
            "reverse_T6_separable_any_N_any_lambda": False,
            "reason_reverse": "S > 0 and C.T6 > 0 at every scanned E <= 1/10, so |S - v| < |S + v|",
            "negative_g0_eighth_requires_S_below": s_max,
            "negative_g0_eighth_requires_lambda_below": s_max / s_cf3,
            "negative_g0_eighth_also_requires_N_below_this_minus_S": float(g0e) * g0col,
        },
        "minimum_excludable_g0_times_lambda": floors_cf3,
        "minimum_excludable_g0_at_lambda_1_800": {k: v / lam for k, v in floors_cf3.items()},
        "minimum_excludable_g2_times_lambda_numerical_joint": lp["cf3_cf5_f2_g2_refined"]["N_min_per_unit_pairing_times_lambda"],
        "controls_g0_times_lambda": {"reverse_T6": float(T6[0]) * lam, "negative_g0_eighth": 0.125 * lam},
        "shortfall_factor_certified": floors_cf3["certified_any_IR_safe_cf3_weight_b_le_quarter"] / (0.125 * lam),
        "shortfall_factor_numerical_joint": floors_cf3["numerical_joint_cf3_cf5_f2_LP"] / (0.125 * lam),
        "shortfall_factor_g2_numerical_joint": lp["cf3_cf5_f2_g2_refined"]["N_min_per_unit_pairing_times_lambda"] / (17 / 16384 * lam),
        "lambda_thresholds": lambda_thresholds(
            {k: floors_cf3[k] for k in ("certified_any_IR_safe_cf3_weight_b_le_quarter", "numerical_joint_cf3_cf5_f2_LP")},
            {"reverse_T6": viol_cf3["reverse_T6"], "negative_g0_eighth": viol_cf3["negative_g0_eighth"]}, s_cf3),
        "one_loop_allowance_cf3_vs_E": rows,
        "allowance_equals_violation_at_E": crossing,
        "cf5_source_vs_g2_violation": {"S_cf5": one["cf5"]["S_nominal"],
                                       "g2_violation_cf5": hlt["violation_projection_cf5"]["negative_g2_only"],
                                       "ratio": one["cf5"]["S_nominal"] / hlt["violation_projection_cf5"]["negative_g2_only"]},
        "higher_local_terms": hlt,
        "X17C_full_16C_rows": {
            "source": "21G vendor/x17c/reach.json (X17C 8fda276), not rerun here",
            "sign_flip_exact": True, "negative_tree_g0_exact": True,
        },
        "verdict": "NOT ACHIEVABLE",
        "verdict_scope": ("capped complete-spin box-unitarity class with IR-safe rows at lambda = 1/800; "
                          "certified for every single row and, at tree level, for reverse_T6 in every joint system; "
                          "numerical (finite-basis LP) for g0/8 and g2-only in the joint cf3+cf5+f2 system"),
    }
    return out


if __name__ == "__main__":
    res = run()
    write_json("results/reach.json", res)
    for k, v in res.items():
        print(k, v)
