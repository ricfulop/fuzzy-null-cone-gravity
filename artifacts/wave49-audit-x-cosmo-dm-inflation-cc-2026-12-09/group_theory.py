"""Exact group-theory invariants for the W49-XCOSMO independent RGE engine.

Provenance: copied from exploratory/wave48_audit_x_desert_complete/group_theory.py
(git blob 6a9d996a79debd473cedbf8f16b650b28d4a0888, merged on main in 3b5960d9),
an independent rebuild that never imported the Wave 47 or Wave 48 cosmology lanes.
Changes for W49: this docstring, and the W48-XDESERT-specific helper
a1_rule_values() removed.  Nothing is imported from any other lane.

Everything here is exact (fractions.Fraction) and derived from general formulas:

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
