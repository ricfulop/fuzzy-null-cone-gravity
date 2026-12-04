"""Formulas transcribed from arXiv:1807.01320 (v2).

PROVENANCE: copied byte-for-byte (apart from this paragraph) from Audit X17A,
commit 1ab4db9, exploratory/wave17_audit_x17a_matter_parity_p3/paper_data.py.
X17A validated these transcriptions on all five Table 3.2 rows (unique flux,
target indices, M1 residual for S_{1(1,+)}).  Track 18B uses them for row
(3, 1, 5, 1) only and re-derives the row-43 corrected flux independently.


Sources: eq. (3.4), (3.8) coefficient classes; (3.11) D_U(1); (3.13) matter
curves; (3.18)-(3.19) flux basis; Table 3.2 rows and fluxes; Table A.1
matter-surface classes (first top, Y_31).  Every class is a polynomial in the
symbols K, S7, S9, W2, W3, E1, F1, F2, F0, X, Y (X=[x], Y=[y]); base classes
are multiples of the P^3 hyperplane class H.
"""
from fractions import Fraction as Fr

TABLE_3_2 = {  # (n2, n3, s7, s9): ((a1, a2, a3, a4, a5, lambda), n_D3)
    (1, 3, 7, 3): ((Fr(0), Fr(7, 4), Fr(-3, 4), Fr(-2), Fr(3, 4), Fr(-3, 2)), 33),
    (3, 1, 5, 1): ((Fr(0), Fr(-5, 12), Fr(-1, 12), Fr(-2, 3), Fr(1, 12), Fr(-1, 2)), 43),
    (1, 2, 5, 3): ((Fr(7, 48), Fr(1, 6), Fr(-1, 48), Fr(-5, 6), Fr(1, 48), Fr(5, 24)), 38),
    (2, 1, 5, 2): ((Fr(1, 12), Fr(7, 24), Fr(-1, 48), Fr(-5, 6), Fr(1, 48), Fr(5, 24)), 44),
    (3, 1, 5, 2): ((Fr(7, 96), Fr(7, 16), Fr(-1, 32), Fr(-5, 6), Fr(1, 32), Fr(5, 16)), 39),
}

# Target chiral indices (3.20), in the order used throughout this audit.
MATTER = ("2_1", "2_2", "3_1", "3_2", "3_3", "3_4", "32", "1p", "1m")
TARGET = {"2_1": -3, "2_2": 0, "3_1": 3, "3_2": 0, "3_3": 3, "3_4": 0,
          "32": -3, "1p": 0, "1m": 3}
EXOTICS = ("2_2", "3_2", "3_4", "1p")  # must carry zero chirality (C2)

# Table A.1, transcribed term by term.  "2_1" has an extraction ambiguity
# (the term -W2[x] appears at a line break); both readings are tested.
TABLE_A1 = {
    "2_1": "-E1*F1 -E1*K +E1*S7 -E1*S9 +F1*W2 +K*W2 -S7*W2 +S9*W2 -W2*X -2*E1*Y +2*W2*Y",
    "2_1_alt": "-E1*F1 -E1*K +E1*S7 -E1*S9 +F1*W2 +K*W2 -S7*W2 +S9*W2 -2*W2*X -2*E1*Y +2*W2*Y",
    "2_2": "3*E1*K -E1*S7 -E1*S9 +F2*W2 -K*W2 +S9*W2 -W2*X +2*E1*Y",
    "3_1": "F2*F2 -F2*K +F2*S9 +F2*W2 -E1*W3 -F2*W3 +K*W3 -S9*W3 +W3*X",
    "3_2": "-E1*F1 +F2*F2 +F1*K +F2*K -F2*S7 +W3*Y",
    "3_3": "-2*F1*F2 -F2*F2 +F2*S7",
    "3_4": ("E1*F1 +2*F1*F2 +F2*F2 -2*F1*K -F2*K -F2*S9 +F1*W3 +2*K*W3 "
            "-S7*W3 +S9*W3 -W3*X +W3*Y"),
    "32": "E1*F0",
    "1m": ("-2*F1*F2 -F2*F2 +E1*K +3*F1*K +F2*K +2*K*K -E1*S7 -F1*S7 -3*K*S7 +S7*S7 "
           "+E1*S9 -F1*S9 +F2*S9 +2*K*S9 -S7*S9 -F1*W2 -K*W2 +S7*W2 -S9*W2 "
           "-4*K*X +2*S7*X +W2*X +2*E1*Y +2*K*Y +2*S9*Y -2*W2*Y -2*W3*Y -4*X*Y"),
    "1p": ("-E1*F1 -2*F1*F2 -F2*F2 -2*E1*K +F1*K -3*F2*K +2*K*K -E1*S7 -F1*S7 "
           "+2*K*S7 +E1*S9 -F1*S9 +F2*S9 -3*K*S9 -S7*S9 +S9*S9 +E1*W2 +F2*W2 "
           "-K*W2 +2*E1*W3 +F1*W3 +2*F2*W3 -3*K*W3 +2*S9*W3 +2*K*X +2*S7*X "
           "-W2*X -3*W3*X +2*E1*Y -4*K*Y +2*S9*Y +W3*Y -4*X*Y"),
}


def coefficient_degrees(n2, n3, s7, s9):
    """Degrees of d1..d10 on P^3 from (3.4) and (3.8) (K = 4H)."""
    k = 4
    return {1: 3*k - s7 - s9 - n2, 2: 2*k - s9 - n2 - n3, 3: k + s7 - s9 - n2 - 2*n3,
            5: 2*k - s7, 6: k, 7: s7 - n3, 8: k + s9 - s7, 9: s9, 10: s7 + s9 - k - n3}


def parse(expr, sym):
    """Evaluate a '+/-c*A*B' string with a dict sym of ring elements."""
    total = 0
    for term in expr.replace("-", " -").replace("+", " +").split():
        sign = -1 if term.startswith("-") else 1
        factors = term.lstrip("+-").split("*")
        coeff = 1
        if factors[0].isdigit():
            coeff = int(factors.pop(0))
        prod = sign * coeff
        for f in factors:
            prod = prod * sym[f]
        total = total + prod
    return total


def flux_basis(sym, surf, gclass, q=Fr):
    """(3.18) corrected matter-surface fluxes; gclass maps 'g32','g34' to classes."""
    E1, F1, F2, K, S7, S9, W2, W3 = (sym[k] for k in ("E1", "F1", "F2", "K", "S7", "S9", "W2", "W3"))
    third, half, sixth = q(1, 3), q(1, 2), q(1, 6)
    return [
        surf["2_2"] + E1 * (W2 + W3 - 3 * K + S9),
        surf["3_2"] + third * (F2 - F1) * (S7 + S9 - W3) - third * W3 * gclass["g32"],
        surf["3_4"] + third * (F1 + 2 * F2) * (3 * K - S7 + S9) - 2 * third * W3 * gclass["g34"],
        surf["32"] + third * (F1 + 2 * F2) * W2 - half * E1 * W3 - sixth * W2 * W3,
        surf["1p"],
    ]


def d_u1(sym, q=Fr):
    """(3.11)."""
    h = q(1, 2)
    return (sym["X"] - sym["Y"] - h * sym["E1"] - q(1, 3) * sym["F1"] - q(2, 3) * sym["F2"]
            - q(1, 3) * sym["W3"] + h * sym["K"] + h * sym["S7"] - h * sym["S9"])


def d_z2(sym, q=Fr):
    """(3.10)."""
    return sym["X"] + q(1, 3) * (2 * sym["F1"] + sym["F2"])
