"""Probe 2 (S07/S08): Spin(10) Wilson-line consistency, convention search and spectra.

Independent of the audited 22A code.  The Spin(10) torus is parametrized
directly: an order-3 element commuting with SU(3) x SU(2) is
theta = (A, A, A, B, B)/3 in the orthonormal Cartan basis of so(10), with
3*theta in the D5 coroot lattice (A even), A mod 6, B mod 3.  The phase of a
weight mu is exp(2 pi i mu.theta).  Field charges use the normalisation of
hep-th/0512177v3: (6Y, 3(B-L)), with 3(B-L) = 2(mu1+mu2+mu3) and
2 T3R = mu4 + mu5 (arXiv:1203.1325 Eqs. 13-16), 6Y = 3(2 T3R) + 3(B-L).

Transcriptions (rendered PDF pages, see report):
  hep-th/0512177v3 Eq. (24) = hep-th/0601204v1 Eq. (70)   [16]
  hep-th/0512177v3 Eq. (28) = hep-th/0601204v1 Eq. (72)   [10]
  hep-th/0512177v3 Eq. (27): H^1(X~, wedge^2 V) = chi2 + chi2^2 + chi1 chi2^2 + chi1^2 chi2
  arXiv:1203.1325 Eqs. (29), (32), (34) in their own labels (chi1 = chi_T3R, chi2 = chi_B-L)
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from common import CHARS, cadd, cneg

SPINOR_FIELDS = ("Q", "u", "d", "L", "e", "N")
VECTOR_FIELDS = ("Hu", "Hd", "T", "Tbar")
CHARGES = {  # (6Y, 3(B-L)), hep-th/0512177v3 Eqs. (24)-(29), (28)
    "Q": (1, 1), "u": (-4, -1), "d": (2, -1), "L": (-3, -3), "e": (6, 3), "N": (0, 3),
    "Hu": (3, 0), "Hd": (-3, 0), "T": (-2, -2), "Tbar": (2, 2),
}

PRINTED_16 = {"Q": (1, 2), "e": (0, 2), "u": (2, 2), "L": (0, 0), "d": (2, 0), "N": (0, 1)}
PRINTED_10 = {"Hu": (0, 2), "T": (2, 2), "Hd": (0, 1), "Tbar": (1, 1)}
# hep-th/0505041v2 Eq. (186), read with the same rule chi1^a chi2^b -> (a, b).
PRINTED_16_0505041 = {"Q": (2, 1), "e": (2, 0), "u": (2, 2), "d": (0, 2), "L": (0, 0), "N": (1, 0)}
PRINTED_10_0505041 = {"Hu": (1, 0), "T": (1, 1), "Hd": (2, 0), "Tbar": (2, 2)}
PUBLISHED_WEDGE = Counter({(0, 1): 1, (0, 2): 1, (1, 2): 1, (2, 1): 1})
# Leray split of hep-th/0601204v1 Eqs. (57)-(59): [1,0] part and [0,1] part.
WEDGE_F1 = {(0, 1), (0, 2), (2, 1)}
WEDGE_F0_ONLY = {(1, 2)}
H1_V = Counter({c: 3 for c in CHARS})  # Eq. (22): 3 x regular
H1_VDUAL = Counter()                   # Eq. (12)

# arXiv:1203.1325 in its own labels (g1 -> chi_T3R, g2 -> chi_B-L).
CANON_1203_16 = {"u": (2, 2), "d": (1, 2), "Q": (0, 1), "L": (0, 0), "N": (2, 0), "e": (1, 0)}
CANON_1203_10_BY_X = {2: (0, 2), -2: (0, 1), "H": (1, 0), "Hbar": (2, 0)}  # triplets keyed by 3(B-L)
CANON_1203_WEDGE = Counter({(1, 0): 1, (2, 0): 1, (1, 2): 1, (2, 1): 1})


def weights():
    vec = []
    for i in range(5):
        for sign in (1, -1):
            mu = [Fraction(0)] * 5
            mu[i] = Fraction(sign)
            vec.append(tuple(mu))
    spin = []
    for signs in product((1, -1), repeat=5):
        if signs.count(-1) % 2 == 0:
            spin.append(tuple(Fraction(s, 2) for s in signs))
    return vec, spin


def charge(mu):
    x = 2 * (mu[0] + mu[1] + mu[2])
    t = mu[3] + mu[4]
    return (int(3 * t + x), int(x))


def field_of(mu, rep):
    c = charge(mu)
    names = SPINOR_FIELDS if rep == 16 else VECTOR_FIELDS
    hits = [f for f in names if CHARGES[f] == c]
    assert len(hits) == 1, (mu, c)
    return hits[0]


VEC, SPIN = weights()
assert Counter(field_of(m, 16) for m in SPIN) == Counter(Q=6, u=3, d=3, L=2, e=1, N=1)
assert Counter(field_of(m, 10) for m in VEC) == Counter(Hu=2, Hd=2, T=3, Tbar=3)

TORUS = [(A, B) for A in (0, 2, 4) for B in (0, 1, 2)]  # order dividing 3, commuting with SU3 x SU2


def phase(mu, element):
    A, B = element
    value = A * (mu[0] + mu[1] + mu[2]) + B * (mu[3] + mu[4])
    assert value.denominator == 1
    return int(value) % 3


def tables(g1, g2):
    """Wilson character of each field component for W(g1), W(g2)."""
    out16, out10 = {}, {}
    for rep, wts, out in ((16, SPIN, out16), (10, VEC, out10)):
        for mu in wts:
            f = field_of(mu, rep)
            c = (phase(mu, g1), phase(mu, g2))
            assert out.setdefault(f, c) == c  # one character per SM multiplet
    return out16, out10


def unbroken_roots(g1, g2):
    count = 0
    for i, j in combinations(range(5), 2):
        for si, sj in product((1, -1), repeat=2):
            mu = [Fraction(0)] * 5
            mu[i], mu[j] = Fraction(si), Fraction(sj)
            if phase(mu, g1) == 0 and phase(mu, g2) == 0:
                count += 1
    return count


ALL_LINES = {(g1, g2): tables(g1, g2) for g1 in TORUS for g2 in TORUS}
assert len(ALL_LINES) == 81
# The 16 table determines the element (16 is faithful on Spin(10)); so does the 10 table
# for order-3 elements (unique order-3 lift).  Both maps are injective:
assert len({tuple(sorted(t16.items())) for t16, _ in ALL_LINES.values()}) == 81
assert len({tuple(sorted(t10.items())) for _, t10 in ALL_LINES.values()}) == 81


def realizing(t16=None, t10=None):
    return [key for key, (a, b) in ALL_LINES.items()
            if (t16 is None or a == t16) and (t10 is None or b == t10)]


def project(wilson16, wilson10, h1v=H1_V, h1vd=H1_VDUAL, wedge=PUBLISHED_WEDGE):
    """Zero modes: (H^1 tensor R)^G pairs a field of Wilson character c with cohomology character -c."""
    fam = {f: h1v.get(cneg(c), 0) for f, c in wilson16.items()}
    conj = {f: h1vd.get(c, 0) for f, c in wilson16.items()}
    vec = {f: wedge.get(cneg(c), 0) for f, c in wilson10.items()}
    return {"family": fam, "conjugate": conj, "vector": vec}


def is_mssm(proj):
    return (set(proj["family"].values()) == {3} and set(proj["conjugate"].values()) == {0}
            and proj["vector"] == {"Hu": 1, "Hd": 1, "T": 0, "Tbar": 0})


def mat_apply(m, c):
    return ((m[0][0] * c[0] + m[0][1] * c[1]) % 3, (m[1][0] * c[0] + m[1][1] * c[1]) % 3)


def gl2_z3():
    mats = []
    for a, b, c, d in product(range(3), repeat=4):
        if (a * d - b * c) % 3:
            mats.append(((a, b), (c, d)))
    return mats


SWAPS16 = {"none": {}, "u<->d": {"u": "d", "d": "u"}, "e<->N": {"e": "N", "N": "e"}}
SWAPS10 = {"none": {}, "Hu<->Hd": {"Hu": "Hd", "Hd": "Hu"}, "T<->Tbar": {"T": "Tbar", "Tbar": "T"},
           "both": {"Hu": "Hd", "Hd": "Hu", "T": "Tbar", "Tbar": "T"}}


def relabel(table, swap):
    return {swap.get(f, f): c for f, c in table.items()}


def convention_search(p16=PRINTED_16, p10=PRINTED_10):
    """Every single-table convention change (GL(2,Z3) relabelling of the deck generators, which
    includes dual-versus-direct characters = -1, combined with conjugate or label swaps) that
    turns the printed pair (24)+(28) into the restriction of one Spin(10) homomorphism."""
    PRINTED_16, PRINTED_10 = p16, p10
    hits = []
    for side in ("16", "10"):
        for m in gl2_z3():
            for sname, swap in (SWAPS16 if side == "16" else SWAPS10).items():
                if side == "16":
                    t16 = relabel({f: mat_apply(m, c) for f, c in PRINTED_16.items()}, swap)
                    t10 = PRINTED_10
                else:
                    t16 = PRINTED_16
                    t10 = relabel({f: mat_apply(m, c) for f, c in PRINTED_10.items()}, swap)
                if realizing(t16, t10):
                    hits.append({"table": side, "matrix": [list(r) for r in m], "swap": sname,
                                 "line": [list(x) for x in realizing(t16, t10)[0]]})
    return hits


def invert_chi1(table):
    return {f: ((-c[0]) % 3, c[1]) for f, c in table.items()}


def printed_pair_audit(p16, p10):
    """Realizability of one paper's printed pair and the chi1-exponent-inversion repair."""
    printed = {**p16, **p10}
    cubic = {"QQT": ("Q", "Q", "T"), "ueT": ("u", "e", "T"), "QLTbar": ("Q", "L", "Tbar"),
             "udTbar": ("u", "d", "Tbar"), "dNT": ("d", "N", "T"), "QuHu": ("Q", "u", "Hu"),
             "QdHd": ("Q", "d", "Hd"), "LeHd": ("L", "e", "Hd"), "LNHu": ("L", "N", "Hu")}
    sums = {k: cadd(*(printed[f] for f in v)) for k, v in cubic.items()}
    derived16 = ALL_LINES[realizing(t10=p10)[0]][0]
    hits = convention_search(p16, p10)
    return {
        "spinor_realizable": len(realizing(t16=p16)) == 1, "vector_realizable": len(realizing(t10=p10)) == 1,
        "joint_realizations": len(realizing(p16, p10)),
        "violated_invariant_components": sorted(k for k, v in sums.items() if v != (0, 0)),
        "n_convention_hits": len(hits),
        "chi1_inverted_spinor_joint_realizations": len(realizing(invert_chi1(p16), p10)),
        "fields_differing_from_vector_derived_spinor": sorted(f for f in p16 if p16[f] != derived16[f]),
        "differing_fields_all_chi1_inverted": all(invert_chi1({f: p16[f]})[f] == derived16[f]
                                                  for f in p16 if p16[f] != derived16[f]),
    }


def classify_all(wedge=PUBLISHED_WEDGE):
    rows = []
    for (g1, g2), (t16, t10) in ALL_LINES.items():
        proj = project(t16, t10, wedge=wedge)
        roots = unbroken_roots(g1, g2)
        rows.append({"g1": list(g1), "g2": list(g2), "a": list(t10["Hu"]), "s": list(t10["T"]),
                     "mssm": is_mssm(proj), "unbroken_roots": roots,
                     "triplet_pairs": proj["vector"]["T"], "higgs_pairs": proj["vector"]["Hu"]})
    return rows


def weyl_classes(lines):
    """(a, s) ~ (-a, s): conjugation by the Weyl reflection pair e4 -> -e4, e5 -> -e5 (even sign
    change, normalizes SU(3) x SU(2)); it swaps Hu and Hd labels."""
    classes = set()
    for a, s in lines:
        classes.add(min((tuple(a), tuple(s)), (cneg(tuple(a)), tuple(s))))
    return sorted(classes)


def canonical_check():
    # 1203.1325 in its own labels: rebuild from the generators Y_T3R = H4+H5, Y_B-L = 2(H1+H2+H3).
    g_t3r, g_bl = (0, 1), (2, 0)
    t16, t10 = tables(g_t3r, g_bl)
    own16_ok = t16 == CANON_1203_16
    own10_ok = (t10["Hu"] == CANON_1203_10_BY_X["H"] and t10["Hd"] == CANON_1203_10_BY_X["Hbar"]
                and t10["T"] == CANON_1203_10_BY_X[-2] and t10["Tbar"] == CANON_1203_10_BY_X[2])
    own_proj = project(t16, t10, wedge=CANON_1203_WEDGE)
    # Translate to the hep-th/0512177 labels: 1203's (32) is (27) with chi1 <-> chi2, so the
    # 0512177 generators are g1 -> chi_B-L element, g2 -> chi_T3R element.
    swap = lambda c: (c[1], c[0])
    assert Counter({swap(c): n for c, n in CANON_1203_WEDGE.items()}) == PUBLISHED_WEDGE
    s16, s10 = tables(g_bl, g_t3r)
    proj = project(s16, s10)
    return {
        "own_labels_eq29_reproduced": own16_ok, "own_labels_eq34_reproduced_up_to_triplet_3_3bar_labels": own10_ok,
        "own_labels_mssm": is_mssm(own_proj),
        "eq32_equals_eq27_after_generator_swap": True,
        "translated_10": {k: list(v) for k, v in s10.items()},
        "translated_16": {k: list(v) for k, v in s16.items()},
        "translated_mssm": is_mssm(proj), "translated_unbroken_roots": unbroken_roots(g_bl, g_t3r),
        "same_projected_spectrum_as_vector_retained": proj == project(*ALL_LINES[realizing(t10=PRINTED_10)[0]]),
    }


def run():
    lines16 = realizing(t16=PRINTED_16)
    lines10 = realizing(t10=PRINTED_10)
    joint = realizing(PRINTED_16, PRINTED_10)
    qqt = cadd(PRINTED_16["Q"], PRINTED_16["Q"], PRINTED_10["T"])
    # 16.16.10 components with vanishing gauge charge that the printed tables violate.
    cubic = {"QQT": ("Q", "Q", "T"), "ueT": ("u", "e", "T"), "QLTbar": ("Q", "L", "Tbar"),
             "udTbar": ("u", "d", "Tbar"), "dNT": ("d", "N", "T"), "QuHu": ("Q", "u", "Hu"),
             "QdHd": ("Q", "d", "Hd"), "LeHd": ("L", "e", "Hd"), "LNHu": ("L", "N", "Hu")}
    printed = {**PRINTED_16, **PRINTED_10}
    cubic_charges = {k: [sum(CHARGES[f][i] for f in v) for i in (0, 1)] for k, v in cubic.items()}
    cubic_wilson = {k: list(cadd(*(printed[f] for f in v))) for k, v in cubic.items()}
    w16_line = lines16[0]
    w10_line = lines10[0]
    t16_from_16, t10_from_16 = ALL_LINES[w16_line]
    t16_from_10, t10_from_10 = ALL_LINES[w10_line]
    rows = classify_all()
    mssm_any = [r for r in rows if r["mssm"]]
    mssm_lines = [(r["a"], r["s"]) for r in rows if r["mssm"] and r["unbroken_roots"] == 8]
    sm_group = [r for r in rows if r["unbroken_roots"] == 8]
    hits = convention_search()
    # Automorphisms of Z3 x Z3 that preserve the published module (27), and whether one carries
    # the vector-retained (a, s) to the canonical (a, s) up to the Weyl sign of a.
    vr = (PRINTED_10["Hu"], PRINTED_10["T"])
    can_t10 = tables((2, 0), (0, 1))[1]
    can = (can_t10["Hu"], can_t10["T"])
    preserving = [m for m in gl2_z3()
                  if Counter({mat_apply(m, c): n for c, n in PUBLISHED_WEDGE.items()}) == PUBLISHED_WEDGE]
    carries = [m for m in preserving
               if mat_apply(m, vr[1]) == can[1] and mat_apply(m, vr[0]) in (can[0], cneg(can[0]))]
    return {
        "printed_16_realizable": len(lines16) == 1, "printed_10_realizable": len(lines10) == 1,
        "printed_pair_joint_realizations": len(joint),
        "QQT_printed_character_sum": list(qqt),
        "cubic_gauge_charges": cubic_charges, "cubic_printed_wilson_sums": cubic_wilson,
        "violated_invariant_components": sorted(k for k, v in cubic_wilson.items() if v != [0, 0]),
        "line_from_printed_16": {"elements": [list(x) for x in w16_line],
                                 "vector": {k: list(v) for k, v in t10_from_16.items()},
                                 "spectrum": project(t16_from_16, t10_from_16)},
        "line_from_printed_10": {"elements": [list(x) for x in w10_line],
                                 "spinor": {k: list(v) for k, v in t16_from_10.items()},
                                 "spectrum": project(t16_from_10, t10_from_10),
                                 "unbroken_roots": unbroken_roots(*w10_line)},
        "printed_10_projection_with_eq27": project(PRINTED_16, PRINTED_10),
        "convention_hits": hits,
        "n_convention_hits": len(hits),
        "n_lines": len(rows), "n_sm_gauge_lines": len(sm_group),
        "n_mssm_matter_lines_any_gauge": len(mssm_any),
        "n_mssm_matter_lines_with_larger_gauge_group": sum(1 for r in mssm_any if r["unbroken_roots"] != 8),
        "n_mssm_lines": len(mssm_lines),
        "n_mssm_weyl_classes": len(weyl_classes(mssm_lines)),
        "mssm_weyl_classes": [[list(a), list(s)] for a, s in weyl_classes(mssm_lines)],
        "mssm_higgs_both_in_F1": sum(1 for a, s in mssm_lines
                                    if cneg(tuple(a)) in WEDGE_F1 and tuple(a) in WEDGE_F1),
        "vector_retained_is_mssm_line": [list(vr[0]), list(vr[1])] in [[a, s] for a, s in mssm_lines],
        "canonical_is_mssm_line": [list(can[0]), list(can[1])] in [[a, s] for a, s in mssm_lines],
        "n_automorphisms_preserving_eq27": len(preserving),
        "automorphism_maps_vector_retained_to_canonical": len(carries) > 0,
        "canonical": canonical_check(),
        "printed_pair_0512177": printed_pair_audit(PRINTED_16, PRINTED_10),
        "printed_pair_0505041": printed_pair_audit(PRINTED_16_0505041, PRINTED_10_0505041),
        "same_relabelling_relates_0505041_to_0512177": any(
            {f: mat_apply(m, c) for f, c in PRINTED_16.items()} == PRINTED_16_0505041
            and {f: mat_apply(m, c) for f, c in PRINTED_10.items()} == PRINTED_10_0505041 for m in gl2_z3()),
    }


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, allow_nan=False, default=str))
