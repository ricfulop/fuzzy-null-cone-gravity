"""Audit X19B: data of arXiv:1807.01320 v2 used by the audit, typed for this audit.

Each item was re-read from the arXiv v2 text on 2026-12-03 (see decisions.tsv,
row A03): (3.1) and (3.7) fibre polynomial, (3.4) and (3.8) coefficient classes,
(3.9) linear relations and SR ideal, (3.11) D_U(1), (3.18) flux basis, (3.19)
ansatz, (3.20) target chiralities, Table 3.2 flux vectors, Table A.1 matter
surface classes (first top, Y31).  It agrees term by term with the X18B
transcription (commit e83de7e, paper_classes.py); the 2_1 entry carries the same
line-break ambiguity (-W2[x] printed at the end of one line and again at the
start of the next), and both readings are tested.
"""
from fractions import Fraction as Fr

# Table 3.2: (n2, n3, s7, s9) -> ((a1, a2, a3, a4, a5, lambda), n_D3)
TABLE_3_2 = {
    (1, 3, 7, 3): ((Fr(0), Fr(7, 4), Fr(-3, 4), Fr(-2), Fr(3, 4), Fr(-3, 2)), 33),
    (3, 1, 5, 1): ((Fr(0), Fr(-5, 12), Fr(-1, 12), Fr(-2, 3), Fr(1, 12), Fr(-1, 2)), 43),
    (1, 2, 5, 3): ((Fr(7, 48), Fr(1, 6), Fr(-1, 48), Fr(-5, 6), Fr(1, 48), Fr(5, 24)), 38),
    (2, 1, 5, 2): ((Fr(1, 12), Fr(7, 24), Fr(-1, 48), Fr(-5, 6), Fr(1, 48), Fr(5, 24)), 44),
    (3, 1, 5, 2): ((Fr(7, 96), Fr(7, 16), Fr(-1, 32), Fr(-5, 6), Fr(1, 32), Fr(5, 16)), 39),
}
# Erratum 18 (X17A): the printed row-43 vector is wrong; the unique target flux is
CORRECTED_ROW43 = (Fr(1, 24), Fr(1, 3), Fr(-1, 24), Fr(-2, 3), Fr(1, 24), Fr(0))

# (3.20)
TARGET = {"2_1": -3, "2_2": 0, "3_1": 3, "3_2": 0, "3_3": 3, "3_4": 0,
          "32": -3, "1p": 0, "1m": 3}

# Table A.1 (first top).  Symbols: E1 F0 F1 F2 X Y K S7 S9 W2 W3.
A1 = {
    "2_1": [(-1, "E1 F1"), (-1, "E1 K"), (1, "E1 S7"), (-1, "E1 S9"), (1, "F1 W2"), (1, "K W2"),
            (-1, "S7 W2"), (1, "S9 W2"), (-1, "W2 X"), (-2, "E1 Y"), (2, "W2 Y")],
    "2_1_alt": [(-1, "E1 F1"), (-1, "E1 K"), (1, "E1 S7"), (-1, "E1 S9"), (1, "F1 W2"), (1, "K W2"),
                (-1, "S7 W2"), (1, "S9 W2"), (-2, "W2 X"), (-2, "E1 Y"), (2, "W2 Y")],
    "2_2": [(3, "E1 K"), (-1, "E1 S7"), (-1, "E1 S9"), (1, "F2 W2"), (-1, "K W2"), (1, "S9 W2"),
            (-1, "W2 X"), (2, "E1 Y")],
    "3_1": [(1, "F2 F2"), (-1, "F2 K"), (1, "F2 S9"), (1, "F2 W2"), (-1, "E1 W3"), (-1, "F2 W3"),
            (1, "K W3"), (-1, "S9 W3"), (1, "W3 X")],
    "3_2": [(-1, "E1 F1"), (1, "F2 F2"), (1, "F1 K"), (1, "F2 K"), (-1, "F2 S7"), (1, "W3 Y")],
    "3_3": [(-2, "F1 F2"), (-1, "F2 F2"), (1, "F2 S7")],
    "3_4": [(1, "E1 F1"), (2, "F1 F2"), (1, "F2 F2"), (-2, "F1 K"), (-1, "F2 K"), (-1, "F2 S9"),
            (1, "F1 W3"), (2, "K W3"), (-1, "S7 W3"), (1, "S9 W3"), (-1, "W3 X"), (1, "W3 Y")],
    "32": [(1, "E1 F0")],
    "1m": [(-2, "F1 F2"), (-1, "F2 F2"), (1, "E1 K"), (3, "F1 K"), (1, "F2 K"), (2, "K K"),
           (-1, "E1 S7"), (-1, "F1 S7"), (-3, "K S7"), (1, "S7 S7"), (1, "E1 S9"), (-1, "F1 S9"),
           (1, "F2 S9"), (2, "K S9"), (-1, "S7 S9"), (-1, "F1 W2"), (-1, "K W2"), (1, "S7 W2"),
           (-1, "S9 W2"), (-4, "K X"), (2, "S7 X"), (1, "W2 X"), (2, "E1 Y"), (2, "K Y"),
           (2, "S9 Y"), (-2, "W2 Y"), (-2, "W3 Y"), (-4, "X Y")],
    "1p": [(-1, "E1 F1"), (-2, "F1 F2"), (-1, "F2 F2"), (-2, "E1 K"), (1, "F1 K"), (-3, "F2 K"),
           (2, "K K"), (-1, "E1 S7"), (-1, "F1 S7"), (2, "K S7"), (1, "E1 S9"), (-1, "F1 S9"),
           (1, "F2 S9"), (-3, "K S9"), (-1, "S7 S9"), (1, "S9 S9"), (1, "E1 W2"), (1, "F2 W2"),
           (-1, "K W2"), (2, "E1 W3"), (1, "F1 W3"), (2, "F2 W3"), (-3, "K W3"), (2, "S9 W3"),
           (2, "K X"), (2, "S7 X"), (-1, "W2 X"), (-3, "W3 X"), (2, "E1 Y"), (-4, "K Y"),
           (2, "S9 Y"), (1, "W3 Y"), (-4, "X Y")],
}

# (3.1) with (3.7): fibre monomial and exceptional factor of each b_i
FIBRE = {1: "x x y y", 2: "x x y s", 3: "x x s s", 5: "x t y y", 6: "x t y s",
         7: "x t s s", 8: "t t y y", 9: "t t y s", 10: "t t s s"}
EXCEPTIONAL = {1: "e0 f1", 2: "e0 f0 f1", 3: "e0 f0 f0 f1", 5: "f1 f2", 6: "",
               7: "f0", 8: "e1 f1 f2 f2", 9: "e1 f2", 10: "e1 f0 f2"}


def coefficient_degrees(row):
    """(3.4) and (3.8) on P^3 with K = 4H."""
    n2, n3, s7, s9 = row
    k = 4
    b = {1: 3 * k - s7 - s9, 2: 2 * k - s9, 3: k + s7 - s9, 5: 2 * k - s7, 6: k, 7: s7,
         8: k + s9 - s7, 9: s9, 10: s7 + s9 - k}
    shift = {1: n2, 2: n2 + n3, 3: n2 + 2 * n3, 5: 0, 6: 0, 7: n3, 8: 0, 9: 0, 10: n3}
    return {i: b[i] - shift[i] for i in b}


def symbol_classes(chow):
    """Classes of the paper symbols in the audit Chow ring."""
    n2, n3, s7, s9 = chow.row
    H = chow.H
    D = chow.D
    return {"K": 4 * H, "S7": s7 * H, "S9": s9 * H, "W2": n2 * H, "W3": n3 * H,
            "E1": D["e1"], "F0": D["f0"], "F1": D["f1"], "F2": D["f2"], "X": D["x"], "Y": D["y"]}


def evaluate_class(terms, sym):
    out = 0
    for coeff, word in terms:
        prod = coeff
        for w in word.split():
            prod = prod * sym[w]
        out = out + prod
    return out


def flux_basis(sym, surf, gclass, q=Fr):
    """(3.18)."""
    E1, F1, F2, K, S7, S9, W2, W3 = (sym[k] for k in ("E1", "F1", "F2", "K", "S7", "S9", "W2", "W3"))
    t, h, s = q(1, 3), q(1, 2), q(1, 6)
    return [
        surf["2_2"] + E1 * (W2 + W3 - 3 * K + S9),
        surf["3_2"] + t * (F2 - F1) * (S7 + S9 - W3) - t * W3 * gclass["g32"],
        surf["3_4"] + t * (F1 + 2 * F2) * (3 * K - S7 + S9) - 2 * t * W3 * gclass["g34"],
        surf["32"] + t * (F1 + 2 * F2) * W2 - h * E1 * W3 - s * W2 * W3,
        surf["1p"],
    ]


def d_u1(sym, q=Fr):
    """(3.11)."""
    h, t = q(1, 2), q(1, 3)
    return (sym["X"] - sym["Y"] - h * sym["E1"] - t * sym["F1"] - 2 * t * sym["F2"]
            - t * sym["W3"] + h * sym["K"] + h * sym["S7"] - h * sym["S9"])
