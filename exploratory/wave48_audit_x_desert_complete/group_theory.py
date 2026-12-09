"""Exact group-theory invariants for the W48-XDESERT independent RGE rebuild.

Everything here is exact (fractions.Fraction) and derived from general
formulas, never copied from the audited Wave 47 lane:

* one- and two-loop gauge coefficients b_i, b_ij for Weyl fermions, complex
  scalars and real scalars (Machacek-Vaughn; Luo-Wang-Xiao hep-ph/0211440
  Eq. 30), GUT-normalised hypercharge C2_1 = (3/5) Y^2;
* the two-loop gauge coefficients of a Yukawa trace,
  c_i = n_terms (C2_i(f1) + C2_i(f2)) / d(G_i);
* the gauge-only vacuum-polarisation terms of LWX Eq. 35 (Yukawa),
  g^4 [(10/3) kappa S2(F) + (11/12) S2(S)] {C2(F), Y}
  - g^4 C2(S) [2 kappa S2(F) + (1/4) S2(S)] Y,
  and of LWX Eq. 44 (quartic),
  + g^4 [(10/3) kappa S2(F) + (11/12) S2(S)] Lambda^S
  - g^6 [(32/3) kappa S2(F) + (7/3) S2(S)] A,
  with kappa = 1/2 per two-component fermion and S2(S) over real scalars.

The module also evaluates the amend trigger A1 (Wave 47's two claimed
corrections to Wave 46) as exact fractions.
"""
from __future__ import annotations

from fractions import Fraction as Fr

KAPPA = Fr(1, 2)
C2_ADJ = (Fr(0), Fr(2), Fr(3))
DIM_ADJ = (1, 3, 8)

# (SU(3) dim, SU(2) dim, hypercharge Y) with Q = T3 + Y
REP = {
    "Q": (3, 2, Fr(1, 6)),
    "uc": (3, 1, Fr(-2, 3)),
    "dc": (3, 1, Fr(1, 3)),
    "L": (1, 2, Fr(-1, 2)),
    "ec": (1, 1, Fr(1)),
    "nuc": (1, 1, Fr(0)),
    "H": (1, 2, Fr(1, 2)),
    "Phi": (1, 2, Fr(1, 2)),
    "VLQ": (3, 2, Fr(1, 6)),
    "VLD": (3, 1, Fr(-1, 3)),
    "VLU": (3, 1, Fr(2, 3)),
    "VLL": (1, 2, Fr(-1, 2)),
    "VLE": (1, 1, Fr(-1)),
    "singlet": (1, 1, Fr(0)),
}


def casimirs(rep: tuple[int, int, Fr]) -> tuple[Fr, Fr, Fr]:
    d3, d2, y = rep
    return (
        Fr(3, 5) * y * y,
        Fr(3, 4) if d2 == 2 else Fr(0),
        Fr(4, 3) if d3 == 3 else Fr(0),
    )


def dynkins(rep: tuple[int, int, Fr]) -> tuple[Fr, Fr, Fr]:
    """Dynkin index of the full multiplet under each factor (multiplicity of the
    other factors included); U(1) uses the GUT normalisation."""
    d3, d2, y = rep
    return (
        Fr(3, 5) * y * y * d3 * d2,
        Fr(1, 2) * d3 if d2 == 2 else Fr(0),
        Fr(1, 2) * d2 if d3 == 3 else Fr(0),
    )


SM_WEYL_PER_GEN = ("Q", "uc", "dc", "L", "ec", "nuc")


def sm_content(n_gen: int = 3) -> dict[str, list[tuple[str, int]]]:
    return {
        "weyl": [(name, n_gen) for name in SM_WEYL_PER_GEN],
        "cscalar": [("H", 1)],
        "rscalar": [],
    }


def beta_coefficients(content: dict[str, list[tuple[str, int]]]) -> tuple[list[Fr], list[list[Fr]]]:
    """Exact (b_i, b_ij) for d g_i / dt = g_i^3/(16 pi^2) [b_i + sum_j b_ij g_j^2/(16 pi^2) - Yukawa]."""
    b = [-Fr(11, 3) * C2_ADJ[i] for i in range(3)]
    bij = [[(-Fr(34, 3) * C2_ADJ[i] ** 2 if i == j else Fr(0)) for j in range(3)] for i in range(3)]
    weights = {
        "weyl": (Fr(2, 3), Fr(2), Fr(10, 3)),
        "cscalar": (Fr(1, 3), Fr(4), Fr(2, 3)),
        "rscalar": (Fr(1, 6), Fr(2), Fr(1, 3)),
    }
    for kind, (w1, wc, wg) in weights.items():
        for name, mult in content.get(kind, []):
            if mult == 0:
                continue
            rep = REP[name]
            s2 = dynkins(rep)
            c2 = casimirs(rep)
            for i in range(3):
                b[i] += w1 * s2[i] * mult
                for j in range(3):
                    term = wc * c2[j] + (wg * C2_ADJ[i] if i == j else Fr(0))
                    bij[i][j] += term * s2[i] * mult
    return b, bij


def yukawa_gauge_coefficients(f1: str, f2: str, n_terms: int) -> list[Fr]:
    """Two-loop gauge coefficient c_i of Tr(Y^dag Y) for a Yukawa f1 f2 s with n_terms components."""
    c_a = casimirs(REP[f1])
    c_b = casimirs(REP[f2])
    return [Fr(n_terms) * (c_a[i] + c_b[i]) / DIM_ADJ[i] for i in range(3)]


def extra_dynkin_sums(content: dict[str, list[tuple[str, int]]]) -> tuple[list[Fr], list[Fr]]:
    """(S2 summed over Weyl fermions, S2 summed over real scalar components)."""
    sf = [Fr(0)] * 3
    ss = [Fr(0)] * 3
    for name, mult in content.get("weyl", []):
        s2 = dynkins(REP[name])
        sf = [sf[i] + s2[i] * mult for i in range(3)]
    for name, mult in content.get("cscalar", []):
        s2 = dynkins(REP[name])
        ss = [ss[i] + 2 * s2[i] * mult for i in range(3)]
    for name, mult in content.get("rscalar", []):
        s2 = dynkins(REP[name])
        ss = [ss[i] + s2[i] * mult for i in range(3)]
    return sf, ss


def yukawa_vp_rule(f1: str, f2: str, scalar: str) -> tuple[list[Fr], list[Fr]]:
    """LWX Eq. 35 gauge-only vacuum polarisation, per unit Weyl S2(F) and per unit real S2(S)."""
    ca, cb, cs = casimirs(REP[f1]), casimirs(REP[f2]), casimirs(REP[scalar])
    per_f = [Fr(10, 3) * KAPPA * (ca[i] + cb[i]) - 2 * KAPPA * cs[i] for i in range(3)]
    per_s = [Fr(11, 12) * (ca[i] + cb[i]) - Fr(1, 4) * cs[i] for i in range(3)]
    return per_f, per_s


def quartic_linear_vp_rule(legs: tuple[str, ...]) -> tuple[list[Fr], list[Fr]]:
    """LWX Eq. 44 term g^4 [(10/3) kappa S2(F) + (11/12) S2(S)] Lambda^S, per unit S2."""
    tot = [sum((casimirs(REP[leg])[i] for leg in legs), Fr(0)) for i in range(3)]
    return [Fr(10, 3) * KAPPA * tot[i] for i in range(3)], [Fr(11, 12) * tot[i] for i in range(3)]


# A_ij for the Higgs quartic: sum_ij A_ij g_i^2 g_j^2 = (1/8)(2 g2^4 + (g2^2 + gY^2)^2)
A_HIGGS = [[Fr(9, 200), Fr(3, 40), Fr(0)], [Fr(3, 40), Fr(3, 8), Fr(0)], [Fr(0), Fr(0), Fr(0)]]


def quartic_cubic_vp_rule() -> tuple[list[list[Fr]], list[list[Fr]]]:
    """LWX Eq. 44 term -g^6 [(32/3) kappa S2(F) + (7/3) S2(S)] A for lambda_H.

    Returns per unit S2_i the coefficient matrix M[i][j] of g_i^4 g_j^2."""
    per_f = [[-Fr(32, 3) * KAPPA * A_HIGGS[i][j] for j in range(3)] for i in range(3)]
    per_s = [[-Fr(7, 3) * A_HIGGS[i][j] for j in range(3)] for i in range(3)]
    return per_f, per_s


def fr_str(x: Fr) -> str:
    return f"{x.numerator}/{x.denominator}"


def a1_rule_values() -> dict[str, object]:
    """Exact rule values behind amend trigger A1 (no file access)."""
    pf_b, _ = yukawa_vp_rule("Q", "dc", "H")
    pf_t, _ = yukawa_vp_rule("Q", "uc", "H")
    pf_e, _ = yukawa_vp_rule("L", "ec", "H")
    lin_f, lin_s = quartic_linear_vp_rule(("H", "H", "H", "H"))
    cub_f, cub_s = quartic_cubic_vp_rule()
    # SM n_g slopes of the LX SM two-loop functions (per generation), divided by
    # the per-generation Weyl Dynkin sums (2, 2, 2) give the per-unit-S2 values.
    per_gen_s2 = [sum(dynkins(REP[n])[i] for n in SM_WEYL_PER_GEN) for i in range(3)]
    ng_slopes = {
        "yt_g1^4": Fr(29, 45), "yb_g1^4": -Fr(1, 45), "ytau_g1^4": Fr(11, 5),
        "y_g2^4": Fr(1), "yq_g3^4": Fr(80, 9),
        "lambda_g1^4_lambda": Fr(2), "lambda_g2^4_lambda": Fr(10),
    }
    checks = {
        "yt_U1": pf_t[0] == ng_slopes["yt_g1^4"] / per_gen_s2[0],
        "yb_U1": pf_b[0] == ng_slopes["yb_g1^4"] / per_gen_s2[0],
        "ytau_U1": pf_e[0] == ng_slopes["ytau_g1^4"] / per_gen_s2[0],
        "yt_SU2": pf_t[1] == ng_slopes["y_g2^4"] / per_gen_s2[1],
        "yt_SU3": pf_t[2] == ng_slopes["yq_g3^4"] / per_gen_s2[2],
        "lambda_U1_linear": lin_f[0] == ng_slopes["lambda_g1^4_lambda"] / per_gen_s2[0],
        "lambda_SU2_linear": lin_f[1] == ng_slopes["lambda_g2^4_lambda"] / per_gen_s2[1],
    }
    return {
        "per_generation_weyl_S2": [fr_str(v) for v in per_gen_s2],
        "yukawa_vp_per_weyl_S2": {"yt": [fr_str(v) for v in pf_t], "yb": [fr_str(v) for v in pf_b], "ytau": [fr_str(v) for v in pf_e]},
        "yb_U1_fermion_entry": fr_str(pf_b[0]),
        "lambda_linear_per_weyl_S2": [fr_str(v) for v in lin_f],
        "lambda_linear_per_real_S2": [fr_str(v) for v in lin_s],
        "lambda_cubic_per_weyl_S2_U1": {"g1^6": fr_str(cub_f[0][0]), "g1^4 g2^2": fr_str(cub_f[0][1])},
        "lambda_cubic_per_weyl_S2_SU2": {"g2^6": fr_str(cub_f[1][1]), "g2^4 g1^2": fr_str(cub_f[1][0])},
        "lambda_cubic_per_real_S2_U1": {"g1^6": fr_str(cub_s[0][0]), "g1^4 g2^2": fr_str(cub_s[0][1])},
        "lambda_cubic_per_real_S2_SU2": {"g2^6": fr_str(cub_s[1][1]), "g2^4 g1^2": fr_str(cub_s[1][0])},
        "sm_ng_slope_consistency": checks,
        "claim_i_holds": pf_b[0] == Fr(-1, 90),
        "claim_ii_holds": (
            lin_f[0] == 1 and lin_f[1] == 5
            and cub_f[0][0] == -Fr(6, 25) and cub_f[0][1] == -Fr(2, 5)
            and cub_f[1][1] == -2 and cub_f[1][0] == -Fr(2, 5)
        ),
    }


def sm_gauge_check() -> dict[str, object]:
    """SM coefficients from the general formulas (must equal the textbook values)."""
    b, bij = beta_coefficients(sm_content())
    expected_b = [Fr(41, 10), Fr(-19, 6), Fr(-7)]
    expected_bij = [[Fr(199, 50), Fr(27, 10), Fr(44, 5)], [Fr(9, 10), Fr(35, 6), Fr(12)], [Fr(11, 10), Fr(9, 2), Fr(-26)]]
    yt = yukawa_gauge_coefficients("Q", "uc", 6)
    yb = yukawa_gauge_coefficients("Q", "dc", 6)
    ye = yukawa_gauge_coefficients("L", "ec", 2)
    return {
        "b": [fr_str(v) for v in b],
        "bij": [[fr_str(v) for v in row] for row in bij],
        "matches_textbook": b == expected_b and bij == expected_bij,
        "yukawa_c": {"yt": [fr_str(v) for v in yt], "yb": [fr_str(v) for v in yb], "ytau": [fr_str(v) for v in ye]},
        "yukawa_c_textbook": (
            yt == [Fr(17, 10), Fr(3, 2), Fr(2)] and yb == [Fr(1, 2), Fr(3, 2), Fr(2)] and ye == [Fr(3, 2), Fr(1, 2), Fr(0)]
        ),
    }
