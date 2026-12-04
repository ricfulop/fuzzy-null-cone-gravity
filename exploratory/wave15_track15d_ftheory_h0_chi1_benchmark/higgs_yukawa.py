"""Higgs-curve zero modes (h^0 - chi = 1), doublet-triplet splitting and Yukawa ranks on the KMW reference
geometry (W = dP4, numbers from kmw_reference.json).  Exact integers; the moduli-dependent statements are
reduced to explicit codimension counts and sufficient conditions.  Writes matter_and_yukawa.json.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as Fr

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def load():
    with open(os.path.join(HERE, "kmw_reference.json")) as f:
        return json.load(f)


def vandermonde_rank(nodes):
    """Rank of sum_p v(t_p) v(t_p)^T, v = (1, t, t^2): up-type Yukawa on a rational 10-curve with O(2) zero modes."""
    M = sp.zeros(3, 3)
    for k, t in enumerate(nodes):
        v = sp.Matrix([1, t, t * t])
        M += (k + 1) * v * v.T            # distinct positive weights stand in for Higgs-profile values
    V = sp.Matrix([[1, t, t * t] for t in nodes[:3]])
    return int(M.rank()), int(V.det()), [[int(x) for x in M.row(i)] for i in range(3)]


def main():
    ref = load()
    mc = ref["matter_curves_on_W"]
    base = ref["base_numbers"]
    g10, g5, gH = mc["genus_10"], mc["genus_5bar"], mc["genus_Higgs"]
    # KMW flux: F.c1.S = -3, F.S^2 = -5 -> degrees of flux bundles on curves (charge q times F.Sigma)
    FC10, FC5, FCH = 3, 1, 0          # -F.C10 = 3 (charge -1), F.C5m: 3F.C5m = -3 -> F.C5m = -1, so q F = 3; F.CH = 0
    deg10 = (g10 - 1) + FC10          # K^(1/2) (x) L_X^(-1)|_C10
    deg5 = (g5 - 1) + 3
    degH = (gH - 1) + 0
    out = {
        "geometry": "KMW base, W = dP4 (see kmw_reference.json)",
        "ten_curve": {"genus": g10, "bundle_degree": deg10, "h0_generic": deg10 - g10 + 1,
                      "h1_vanishes_since_deg_gt_2g_minus_2": bool(deg10 > 2 * g10 - 2)},
        "five_bar_curve": {"genus": g5, "bundle_degree": deg5, "h0_generic": deg5 - g5 + 1,
                           "h1_generic": 0, "note": "deg >= g: a generic line bundle is non-special (h1 = 0); special loci add vector-like pairs"},
        "higgs_curve": {
            "genus": gH, "bundle_degree": degH, "chi": degH - gH + 1,
            "doublet_bundle": "P_D = K^(1/2) (x) L_X^2|_Sigma (x) tau^(-3)  (m=5) in Pic^(g-1)",
            "triplet_bundle": "P_T = P_D (x) tau^5  (m=5); P_D (x) tau (m=1)",
            "N_H": "h^0(P_D) - chi = h^0(P_D): 0 for generic P_D, 1 iff P_D in Theta minus Sing(Theta)",
            "theta_divisor_codimension_in_Pic": 1, "sing_theta_codimension_in_Pic": ">= 4 for a non-hyperelliptic curve (Sing Theta = W^1_(g-1), dim <= g-4 by Martens)",
            "triplets_lifted_condition": "P_D (x) tau^(5) not in Theta; generic point of Theta satisfies this iff tau^5 != O (Theta of a ppav has trivial translation stabiliser)",
            "tau5_nontrivial_sufficient": "Sigma_H - 5M nef on W (then H^1(W, 5M - Sigma_H) = 0 and H^0(W, 5M) = 0 give H^0(Sigma, 5M) = 0)",
            "Sigma_H_minus_5M_squared": 165 + 25 * (-2), "Sigma_H_dot_minus_K": mc["Higgs_dot_c1S"],
            "nefness_status": "NOT verified: needs S.E >= 0 for every (-1)-curve E of W with M.E = 1 (explicit embedding of W not reconstructed)",
            "mu_term": "mu = 0 exactly on Theta (massless vector-like pair); off Theta the pair is lifted at ~ M_KK: the mu-problem is this codimension-one tuning",
            "moduli_count": {"dim_Pic": gH, "h31_lower_bound": 77,
                             "statement": "N_H = 1 is a codimension-one condition on the moduli that fix P_D (complex structure + G4); no explicit point on it is exhibited"}},
        "yukawa": {},
        "singlets": {"chiral_index_1_-5": int(ref["reproduction"]["singlets"]), "curve_class": "(3c1-2S)(4c1-3S)"},
    }
    rank, vdet, mat = vandermonde_rank([0, 1, 2, 3])
    out["yukawa"]["up_type"] = {"E6_points": mc["n_E6_points"],
                                "rational_curve_model": {"nodes": [0, 1, 2, 3], "matrix": mat, "rank": rank,
                                                         "vandermonde_det_first_three": vdet},
                                "KMW_10_curve": "zero modes = 3 sections of a degree-4 bundle on a genus-2 curve; evaluation at 16 > 4 points is injective, "
                                                "so the 16 vectors span C^3 and sum_p c_p v_p v_p^T has rank 3 for generic c_p (Higgs profile at E6 points)",
                                "rank_generic": 3, "hierarchy": "not explained: global sum over 16 points gives anarchic O(1) textures unless extra structure"}
    out["yukawa"]["down_type"] = {"SO12_points": mc["n_SO12_points"], "rank_generic": 3,
                                  "argument": "5bar zero modes are 3 sections of a degree-23 bundle on the genus-21 curve; evaluation at the 23 SO(12) points fails to be injective only if some section has exactly these points as its zero divisor (a codimension >= 1 coincidence), so rank 3 generically"}
    out["yukawa"]["dim4_RPV"] = "10_-1 5bar_3 5bar_3 carries U(1)_X charge +5: forbidden while U(1)_X is unbroken (singlet 1_-5 vevs would regenerate it)"
    with open(os.path.join(HERE, "matter_and_yukawa.json"), "w") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    print(json.dumps(out, indent=1)[:2500])


if __name__ == "__main__":
    main()
