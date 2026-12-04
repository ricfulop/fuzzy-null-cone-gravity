"""Probe 2 (CR1): the trace-character contradiction in 1512.09148, re-derived independently.

Everything here is exact symbolic algebra in the coefficient sections a1..a8, c.
"""

import random
from itertools import product

from sympy import Rational, discriminant, expand, symbols, Poly

A1, A4, A5, A6, A7, A8, CC, S = symbols("A1 A4 A5 A6 A7 A8 CC S")
COLUMNS = [(i, j, k) for k in (1, -1) for j in (1, -1) for i in (1, -1)]  # Table 5 column order


def ansatz():
    a2 = -CC * (A6 * A7 + A5 * A8)
    a3 = CC * A6 * A8
    return a2, a3


def cover(a1, a2, a3, a4, a5, a6, a7, a8, s=S):
    return expand((a1 + a2 * s + a3 * s**2) * (a4 + a5 * s + a6 * s**2) * (a7 + a8 * s))


def bks(a1, a4, a5, a6, a7, a8, c):
    a2 = -c * (a6 * a7 + a5 * a8)
    a3 = c * a6 * a8
    P = Poly(cover(a1, a2, a3, a4, a5, a6, a7, a8), S)
    return {k: expand(P.coeff_monomial(S**(5 - k))) for k in range(6)}


def curve_polys():
    D = A6 * A7**2 + A8 * (A5 * A7 + A4 * A8)
    return {
        "10_1": A1, "10_3": A4, "10_5": A7, "5_1": A6 * A7 + A5 * A8,
        "5_13": A1**2 - A1 * (A5 * A7 + 2 * A4 * A8) * CC + A4 * D * CC**2,
        "5_15": A1 - A5 * A7 * CC, "5_35": D, "5_3": A5,
    }


def singlet_factors():
    """The thirteen-factor split (5.24) of P0, grouped as in Table 7 / Table 9."""
    return {
        "theta_a6": A6,
        "theta_a8": A8,
        "theta3_c": CC,
        "theta4": A5**2 - 4 * A4 * A6,
        "theta5": A8 * (A4 * A8 - A5 * A7) + A6 * A7**2,
        "theta6": CC * (A5 * A8 + A6 * A7)**2 - 4 * A1 * A6 * A8,
        "theta7": A1 * A8 + A7 * CC * (A5 * A8 + 2 * A6 * A7),
        "theta_last": (A1**2 * A6 + A1 * CC * (-2 * A4 * A6 * A8 + 2 * A5**2 * A8 + A5 * A6 * A7)
                       + A4 * CC**2 * (A6 * A8 * (A4 * A8 + 3 * A5 * A7) + 2 * A5**2 * A8**2
                                       + A6**2 * A7**2)),
    }


SINGLET_POWERS = {"theta_a6": 2, "theta_a8": 2, "theta3_c": 1, "theta4": 1, "theta5": 2,
                  "theta6": 1, "theta7": 2, "theta_last": 2}


def P0_printed(b):
    """Eq. (5.23) of 1512.09148, transcribed term by term."""
    b0, b2, b3, b4, b5 = b[0], b[2], b[3], b[4], b[5]
    return (3125 * b5**4 * b0**4 + 256 * b4**5 * b0**3 - 3750 * b2 * b3 * b5**3 * b0**3
            + 2000 * b2 * b4**2 * b5**2 * b0**3 + 2250 * b3**2 * b4 * b5**2 * b0**3
            - 1600 * b3 * b4**3 * b5 * b0**3 - 128 * b2**2 * b4**4 * b0**2
            + 144 * b2 * b3**2 * b4**3 * b0**2 - 27 * b3**4 * b4**2 * b0**2
            + 825 * b2**2 * b3**2 * b5**2 * b0**2 - 900 * b2**3 * b4 * b5**2 * b0**2
            + 108 * b3**5 * b5 * b0**2 + 560 * b2**2 * b3 * b4**2 * b5 * b0**2
            - 630 * b2 * b3**3 * b4 * b5 * b0**2 + 16 * b2**4 * b4**3 * b0
            - 4 * b2**3 * b3**2 * b4**2 * b0 + 108 * b2**5 * b5**2 * b0
            + 16 * b2**3 * b3**3 * b5 * b0 - 72 * b2**4 * b3 * b4 * b5 * b0)


def substitution(i, j, k, pc, rho=-1):
    """Coefficient characters under s -> rho s with factor characters i, j, k (a1, a4, a7)."""
    return {A1: i * A1, A4: j * A4, A5: j * rho * A5, A6: j * A6, A7: k * A7,
            A8: k * rho * A8, CC: pc * CC}


def char_of(expr, sub):
    image = expand(expr.xreplace(sub))
    e = expand(expr)
    if expand(image - e) == 0:
        return 1
    if expand(image + e) == 0:
        return -1
    return 0


def phase_formula_c():
    """Paper (5.11)-(5.17) at phi = 3 pi with psi_n in {0, pi}; phases as multiples of pi."""
    rows = []
    phi = 3  # units of pi
    for psiA, psiB, psiC in product((0, 1), repeat=3):
        psi = {1: psiA, 2: psiA, 3: psiA, 4: psiB, 5: psiB, 6: psiB, 7: psiC, 8: psiC}
        phase = {n: psi[n] + (Rational(11, 3) - n) * phi for n in range(1, 9)}
        sign = {n: (-1) ** int(phase[n] % 2) for n in phase}
        assert all(phase[n].q == 1 for n in phase)
        i, j, k = sign[1], sign[4], sign[7]
        # (5.17), both printed forms (the first prints psi7, equal to psi8 by (5.14))
        phic_1 = psi[3] - psi[6] - psi[7] + (Rational(-11, 3) + 11) * phi
        phic_2 = psi[2] - psi[5] - psi[8] + (Rational(-11, 3) + 11) * phi
        pc1, pc2 = (-1) ** int(phic_1 % 2), (-1) ** int(phic_2 % 2)
        rows.append({"psi_over_pi": [psiA, psiB, psiC], "ijk": [i, j, k],
                     "a_signs": [sign[n] for n in range(1, 9)],
                     "p_c_from_5_17": [pc1, pc2], "minus_ijk": -i * j * k, "printed_ijk": i * j * k})
    return rows


def cover_equivariance(i, j, k, pc, rho=-1):
    """True iff every b_k maps to eps * rho^(5-k) * b_k for one common eps."""
    b = bks(A1, A4, A5, A6, A7, A8, CC)
    sub = substitution(i, j, k, pc, rho)
    eps = None
    for kk in (0, 2, 3, 4, 5):
        ch = char_of(b[kk], sub)
        if ch == 0:
            return False
        e = ch * rho ** (5 - kk)
        if eps is None:
            eps = e
        elif e != eps:
            return False
    assert b[1] == 0
    return True


PRINTED_TABLE5 = {  # parity as a function of (i, j, k)
    "10_1": lambda i, j, k: i, "10_3": lambda i, j, k: j, "10_5": lambda i, j, k: k,
    "5_1": lambda i, j, k: j * k, "5_13": lambda i, j, k: 1, "5_15": lambda i, j, k: i,
    "5_35": lambda i, j, k: j, "5_3": lambda i, j, k: -j,
}
PRINTED_TABLE7 = {  # parity column of Table 7 (and Table 9 via theta labels)
    "theta_a6": lambda i, j, k: j, "theta_a8": lambda i, j, k: -k, "theta3_c": lambda i, j, k: i * j * k,
    "theta4": lambda i, j, k: 1, "theta5": lambda i, j, k: j, "theta6": lambda i, j, k: i * j * k,
    "theta7": lambda i, j, k: -i * k, "theta_last": lambda i, j, k: j,
}
# Table 9 rows as printed (column order of Table 5); theta1/theta8 come from a6 and the last
# factor, theta2 from a8, theta3 = c, theta4, theta5, theta6, theta7.
PRINTED_TABLE9 = {
    "theta1": "++--++--", "theta2": "----++++", "theta3": "+--+-++-", "theta4": "++++++++",
    "theta5": "++--++--", "theta6": "+--+-++-", "theta7": "-+-++-+-", "theta8": "++--++--",
}
TABLE9_SOURCE = {"theta1": "theta_a6", "theta2": "theta_a8", "theta3": "theta3_c", "theta4": "theta4",
                 "theta5": "theta5", "theta6": "theta6", "theta7": "theta7", "theta8": "theta_last"}

# Appendix A singlet superpotential (A.1): theta indices of the 51 monomials (bars dropped,
# since a conjugate carries the same parity).
APPENDIX_A = {
    17: (1, 1, 3), 18: (1, 1, 4), 19: (1, 1, 6), 4: (1, 1), 20: (1, 2, 5), 21: (1, 3, 8),
    22: (1, 4, 8), 23: (1, 6, 8), 5: (1, 8), 24: (1, 2, 5), 25: (1, 3, 8), 26: (1, 4, 8),
    27: (1, 6, 8), 6: (1, 8), 28: (2, 2, 3), 29: (2, 2, 4), 30: (2, 2, 6), 7: (2, 2),
    31: (2, 5, 8), 32: (2, 5, 8), 33: (3, 3, 3), 34: (3, 3, 4), 35: (3, 3, 6), 8: (3, 3),
    36: (3, 4, 4), 37: (3, 4, 6), 9: (3, 4), 38: (3, 5, 5), 39: (3, 6, 6), 10: (3, 6),
    40: (3, 7, 7), 41: (3, 8, 8), 1: (3,), 42: (4, 4, 4), 43: (4, 4, 6), 11: (4, 4),
    44: (4, 5, 5), 45: (4, 6, 6), 12: (4, 6), 46: (4, 7, 7), 47: (4, 8, 8), 2: (4,),
    48: (5, 5, 6), 13: (5, 5), 49: (6, 6, 6), 14: (6, 6), 50: (6, 7, 7), 51: (6, 8, 8), 3: (6,),
    15: (7, 7), 16: (8, 8),
}


def p0_factorization_check(trials=4, seed=2112):
    """Exact check that (5.24) equals (5.23) and the s-discriminant up to constants."""
    rng = random.Random(seed)
    ratios_printed, ratios_disc = set(), set()
    for _ in range(trials):
        vals = {sym: rng.randint(2, 9) * rng.choice((1, -1)) for sym in (A1, A4, A5, A6, A7, A8, CC)}
        b = {kk: v.xreplace(vals) for kk, v in bks(A1, A4, A5, A6, A7, A8, CC).items()}
        p0 = P0_printed(b)
        quintic = sum(b[kk] * S**(5 - kk) for kk in range(6))
        disc = discriminant(quintic, S)
        prod = 1
        for name, f in singlet_factors().items():
            prod *= f.xreplace(vals) ** SINGLET_POWERS[name]
        assert prod != 0
        ratios_printed.add(Rational(p0, prod))
        ratios_disc.add(Rational(disc, prod))
    return sorted(ratios_printed), sorted(ratios_disc)


def relabelings():
    """Every way of naming (i, j, k) by one coefficient per factor; s -> -s."""
    out = []
    choices = [("a1", "a2", "a3"), ("a4", "a5", "a6"), ("a7", "a8")]
    odd_in_s = {"a2", "a5", "a8"}
    for ci, cj, ck in product(*choices):
        flips = sum(x in odd_in_s for x in (ci, cj, ck))
        # p(c) in the new labels: p(c) = -i j k (old) = -(-1)^flips i' j' k'
        printed_ok = (flips % 2 == 1)
        # does Table 5 survive in the new labels?  Old labels i = (-1)^[ci odd] i', etc.
        survive = True
        for i2, j2, k2 in COLUMNS:
            i = i2 * (-1 if ci in odd_in_s else 1)
            j = j2 * (-1 if cj in odd_in_s else 1)
            k = k2 * (-1 if ck in odd_in_s else 1)
            sub = substitution(i, j, k, -i * j * k)
            for name, poly in curve_polys().items():
                if char_of(poly, sub) != PRINTED_TABLE5[name](i2, j2, k2):
                    survive = False
        out.append({"labels": [ci, cj, ck], "printed_5_22_consistent": printed_ok,
                    "table5_survives": survive})
    return out


def run():
    res = {}
    phases = phase_formula_c()
    res["phase_formula"] = phases
    res["paper_5_17_gives_minus_ijk"] = all(r["p_c_from_5_17"] == [r["minus_ijk"]] * 2 for r in phases)
    res["paper_5_11_factor_pattern"] = all(
        r["a_signs"] == [r["ijk"][0], -r["ijk"][0], r["ijk"][0], r["ijk"][1], -r["ijk"][1],
                         r["ijk"][1], r["ijk"][2], -r["ijk"][2]] for r in phases)

    eq = {}
    for i, j, k in COLUMNS:
        eq[f"{i},{j},{k}"] = {"forced_minus_ijk": cover_equivariance(i, j, k, -i * j * k),
                              "printed_ijk": cover_equivariance(i, j, k, i * j * k)}
    res["cover_equivariance"] = eq
    res["printed_fails_all_8"] = all(not v["printed_ijk"] for v in eq.values())
    res["forced_passes_all_8"] = all(v["forced_minus_ijk"] for v in eq.values())

    # Table 5 with the forced sign, and which curve polynomials fail with the printed sign
    t5_forced_ok, t5_printed_noneigen = True, set()
    for i, j, k in COLUMNS:
        for name, poly in curve_polys().items():
            if char_of(poly, substitution(i, j, k, -i * j * k)) != PRINTED_TABLE5[name](i, j, k):
                t5_forced_ok = False
            if char_of(poly, substitution(i, j, k, i * j * k)) == 0:
                t5_printed_noneigen.add(name)
    res["table5_matches_forced_sign"] = t5_forced_ok
    res["curves_not_eigen_with_printed_sign"] = sorted(t5_printed_noneigen)

    # Table 7 singlet factors
    t7_mismatch_forced, t7_noneigen_printed = set(), set()
    forced_singlet = {}
    for i, j, k in COLUMNS:
        for name, f in singlet_factors().items():
            chf = char_of(f, substitution(i, j, k, -i * j * k))
            forced_singlet.setdefault(name, []).append(chf)
            if chf != PRINTED_TABLE7[name](i, j, k):
                t7_mismatch_forced.add(name)
            if char_of(f, substitution(i, j, k, i * j * k)) == 0:
                t7_noneigen_printed.add(name)
    res["table7_rows_changed_by_repair"] = sorted(t7_mismatch_forced)
    res["singlets_not_eigen_with_printed_sign"] = sorted(t7_noneigen_printed)

    # Table 9 as printed equals the printed formulas; then the repaired Table 10 column
    t9_printed_consistent = True
    for theta, row in PRINTED_TABLE9.items():
        formula = PRINTED_TABLE7[TABLE9_SOURCE[theta]]
        signs = "".join("+" if formula(i, j, k) == 1 else "-" for i, j, k in COLUMNS)
        if signs != row:
            t9_printed_consistent = False
    res["table9_printed_follows_printed_formulas"] = t9_printed_consistent
    col = COLUMNS.index((-1, 1, -1))
    res["table10_column_index_0based"] = col
    repaired = {}
    for theta, src in TABLE9_SOURCE.items():
        repaired[theta] = forced_singlet[src][col]
    res["table10_singlet_parity_repaired"] = repaired
    res["table10_odd_singlets_repaired"] = sorted(int(t[-1]) for t, p in repaired.items() if p == -1)
    res["table10_odd_singlets_printed"] = sorted(int(t[-1]) for t in PRINTED_TABLE9
                                                if PRINTED_TABLE9[t][col] == "-")
    # matter labels of Table 10 survive
    i, j, k = (-1, 1, -1)
    res["table10_curve_labels_repaired"] = {name: char_of(poly, substitution(i, j, k, -i * j * k))
                                            for name, poly in curve_polys().items()}

    # Appendix A monomials forbidden after the repair (odd set {3, 6, 7})
    odd = set(res["table10_odd_singlets_repaired"])
    forbidden = sorted(n for n, idx in APPENDIX_A.items() if sum(t in odd for t in idx) % 2 == 1)
    forbidden_printed = sorted(n for n, idx in APPENDIX_A.items() if sum(t == 7 for t in idx) % 2 == 1)
    res["appendixA_terms"] = len(APPENDIX_A)
    res["appendixA_forbidden_after_repair"] = forbidden
    res["appendixA_forbidden_printed"] = forbidden_printed

    # alternative readings
    alt = {}
    # (a) phi = 0: s -> s.  Then p(c) = ijk is consistent, but 5_3 and a8 rows break.
    phi0 = {"cover_equivariant_with_ijk": all(cover_equivariance(i, j, k, i * j * k, rho=1)
                                              for i, j, k in COLUMNS)}
    broken = set()
    for i, j, k in COLUMNS:
        sub = substitution(i, j, k, i * j * k, rho=1)
        for name, poly in curve_polys().items():
            if char_of(poly, sub) != PRINTED_TABLE5[name](i, j, k):
                broken.add(name)
        if char_of(A8, sub) != -k:
            broken.add("a8 (Table 7)")
    phi0["table_rows_broken"] = sorted(broken)
    # Table 10 needs 5_35 even (Higgs) and 5_3 odd (d3, L3); with s -> s both have character j
    phi0["table10_higgs_and_5_3_separable"] = any(
        char_of(curve_polys()["5_35"], substitution(i, j, k, i * j * k, rho=1)) == 1
        and char_of(curve_polys()["5_3"], substitution(i, j, k, i * j * k, rho=1)) == -1
        for i, j, k in COLUMNS)
    alt["phi_zero"] = phi0
    alt["relabelings"] = relabelings()
    alt["any_relabeling_keeps_5_22_and_table5"] = any(
        r["printed_5_22_consistent"] and r["table5_survives"] for r in alt["relabelings"])
    # (c) an overall character on the cover (e^{i chi}) or a fibre rescaling multiplies every b_k
    # by one constant; p(c) is fixed by a3 = c a6 a8 alone, so it cannot change.
    alt["overall_character_changes_p_c"] = False
    res["alternative_readings"] = alt

    r1, r2 = p0_factorization_check()
    res["P0_5_23_over_5_24_ratios"] = [str(x) for x in r1]
    res["disc_s_over_5_24_ratios"] = [str(x) for x in r2]
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
