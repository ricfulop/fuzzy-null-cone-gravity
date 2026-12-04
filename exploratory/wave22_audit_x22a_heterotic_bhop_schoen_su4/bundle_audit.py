"""Probes 3 and 4: Chern data, index, Proposition-1 slopes, Leray dimensions, extension groups,
the S17 pushdown correction, the moduli bound, and the hidden L + L^-1 completion with its FI
witness and a lambda robustness scan.

Independent implementation from the published equations (hep-th/0602073v1 Eqs. 14, 32-36, 40-44,
46, 62-66; hep-th/0512177v3 Eq. 30; 1301.6767 Eqs. 40, 47, 48, 56a-56e, 58-61); it does not import
the audited exact.py.  Everything is exact (Fraction) except the scan, labelled numerical.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

from common import (EQ35_EXPANDED, as_list, bundle_cohomology, cadd, eq35_value, slope_corrected_eq34,
                    slope_printed_eq34, tensor, triple)

TAU1, TAU2, PHI = (1, 0, 0), (0, 1, 0), (0, 0, 1)
BASIS = (TAU1, TAU2, PHI)

# hep-th/0602073v1 Proposition 1, Eq. (32), transcribed from the rendered PDF text.
PROP1_WALLS = ((-1, -2, 2), (2, -2, -1), (2, -5, 1), (-4, 1, 2), (-1, 1, -1),
               (-2, 2, 0), (-2, -1, 2), (1, -4, 2), (1, -1, -1))
PUBLISHED_SLOPES_EQ36 = (-621, -378, -702, -1512, -1269, -594, -918, -27, -675)
OMEGA_EQ36 = (6, 9, 3)

# A curve class is a dict {(i, j): coeff} meaning sum coeff * D_i D_j on the cover.
C2_T = {(0, 0): 12, (1, 1): 12}                       # 0602073 Eq. (40)
LENGTH_W1, LENGTH_W2 = 3, 6                           # I3 and I6 Serre data, Eq. (46)


def pair(curve, divisor):
    return sum(c * triple(BASIS[i], BASIS[j], divisor) for (i, j), c in curve.items())


def square(div):
    """D^2 as a curve class (i<=j keys)."""
    out = Counter()
    for i, j in product(range(3), repeat=2):
        out[tuple(sorted((i, j)))] += div[i] * div[j]
    return dict(out)


def add_curves(*curves, signs=None):
    out = Counter()
    for k, cv in enumerate(curves):
        s = 1 if signs is None else signs[k]
        for key, val in cv.items():
            out[key] += s * val
    return {k: v for k, v in out.items() if v}


def numerically_reduce(curve):
    """Use phi^2 = 0 and tau_i phi = 3 tau_i^2 (numerical equivalence on the cover)."""
    out = Counter()
    for (i, j), c in curve.items():
        if (i, j) == (2, 2):
            continue
        if j == 2:
            out[(i, i)] += 3 * c
        else:
            out[(i, j)] += c
    return {k: v for k, v in out.items() if v}


def chern_data():
    D = (-1, 1, 0)                                    # V1 = O(D) x pi1^* W1, V2 = O(-D) x pi2^* W2
    # ch2(O(D) x W) = rank D^2/2 + c1(W) D + ch2(W); c1(W_i) = 0, ch2(W_i) = -c2(W_i) pt_i,
    # and pt_1 = tau1^2, pt_2 = tau2^2 (tau_i = pi_i^* t with t^2 = 1 on B_i).
    ch2_V1 = add_curves(square(D), {(0, 0): -LENGTH_W1})
    ch2_V2 = add_curves(square(D), {(1, 1): -LENGTH_W2})
    c2_V = add_curves(ch2_V1, ch2_V2, signs=(-1, -1))
    # ch3(O(D) x W) = rank D^3/6 + D ch2(W) (c1(W) = 0).
    ch3_V1 = Fraction(2 * triple(D, D, D), 6) + pair({(0, 0): -LENGTH_W1}, D)
    nD = tuple(-d for d in D)
    ch3_V2 = Fraction(2 * triple(nD, nD, nD), 6) + pair({(1, 1): -LENGTH_W2}, nD)
    remainder = add_curves(C2_T, c2_V, signs=(1, -1))
    return {
        "c2_V": c2_V, "ch3_V1": ch3_V1, "ch3_V2": ch3_V2, "index_cover": ch3_V1 + ch3_V2,
        "c3_cover": 2 * (ch3_V1 + ch3_V2), "generations_quotient": -(ch3_V1 + ch3_V2) / 9,
        "remainder": remainder,
        "remainder_pairings_cover": [pair(remainder, d) for d in BASIS],
        "remainder_pairing_111": pair(remainder, (1, 1, 1)),
        "c2_V_dot_omega36": pair(c2_V, OMEGA_EQ36),
        "remainder_dot_omega36": pair(remainder, OMEGA_EQ36),
        "c2_V_quotient_pairings": [Fraction(pair(c2_V, d), 9) for d in BASIS],
        "c2_T_quotient_half_pairings": [Fraction(pair(C2_T, d), 18) for d in BASIS],
        "determinant_characters": {
            # 0602073 Eq. (46): W1 = [chi1 O(-f) -> . -> chi1^2 O(f) I3], W2 = [chi2^2 O(-f) -> . -> chi2 O(f) I6]
            "W1": cadd((1, 0), (2, 0)), "W2": cadd((0, 2), (0, 1))},
    }


def slope_checks():
    xs = list(product(range(1, 4), repeat=3))
    corrected_ok = all(triple(a, x, x) == slope_corrected_eq34(a, x)
                       for a in product(range(-2, 3), repeat=3) for x in xs)
    printed_ok = all(triple(a, x, x) == slope_printed_eq34(a, x)
                     for a in product(range(-2, 3), repeat=3) for x in xs)
    eq35_ok = all(triple(w, x, x) == eq35_value(w, x) for w in EQ35_EXPANDED for x in xs)
    slopes = tuple(triple(w, OMEGA_EQ36, OMEGA_EQ36) for w in PROP1_WALLS)
    return {"triple_numbers_reproduce_eq35_expanded": eq35_ok,
            "printed_eq34_is_a_slope": printed_ok,
            "corrected_eq34_x1_plus_x2_reproduces_triples": corrected_ok,
            "prop1_list_matches_eq35_walls": set(PROP1_WALLS) == set(EQ35_EXPANDED),
            "slopes_at_eq36": list(slopes),
            "slopes_match_published": slopes == PUBLISHED_SLOPES_EQ36,
            "all_negative": all(v < 0 for v in slopes)}


# ---------------------------------------------------------------- Leray dimensions
def leray_dimensions():
    """Plain dimensions from the published pushdowns, 0602073 Eqs. (62)-(66), with relative duality
    R^1 beta_* W = (beta_*(W) x O(1))^dual on dP9 (omega_rel = beta^* O(1))."""
    dual = lambda summands, shift=1: [(-(d + shift), cneg_(c)) for d, c in summands]
    # +h pushdowns (h = t): beta_* O(h) = 3 O; beta_* W1(h) = 3O(-1) + 3O; beta_* W2(h) = 6 O(-1).
    O_h = [(0, (0, 0))] * 3
    W1_h = [(-1, (0, 0))] * 3 + [(0, (0, 0))] * 3
    W2_h = [(-1, (0, 0))] * 6
    # V1 = W1(-h) [x] O(h): only R^1 beta1 * beta2_* contributes (R^0 = R^2 = 0).
    R1_V1 = tensor(dual(W1_h), O_h)
    R1_V2 = tensor(O_h, dual(W2_h))
    h1_V = sum(bundle_dims(R1_V1)[0:1]) + sum(bundle_dims(R1_V2)[0:1])
    h2_V = bundle_dims(R1_V1)[1] + bundle_dims(R1_V2)[1]
    # Wedge^2 of the split bundle: the pure squares O(+-2D) need beta_* O(2h) = 6 O (all equal
    # degrees, rank 6 with 6 sections), so R^1 O(-2h) (x) O(2h) = 36 O(-1): acyclic.
    pure = tensor(dual([(0, (0, 0))] * 6), [(0, (0, 0))] * 6)
    pure_acyclic = bundle_dims(pure) == (0, 0)
    # Mixed: pi1^* W1 (x) pi2^* W2 with beta1_* W1 = chi1 O(-1), R^1 = O (dual), and
    # beta2_* W2 = chi2^2 O(-1) + chi2 O(-2), R^1 = chi2^2 O(1) + chi2 O (relative duality, the
    # characters as in the 22A Leray module and hep-th/0601204 Eqs. 57-59).
    P1, R1 = [(-1, (1, 0))], [(0, (0, 0))]
    P2, R2 = [(-1, (0, 2)), (-2, (0, 1))], [(1, (0, 2)), (0, (0, 1))]
    R0_mixed = tensor(P1, P2)
    R1_mixed = tensor(P1, R2) + tensor(R1, P2)
    R2_mixed = tensor(R1, R2)
    base_h1 = bundle_cohomology(R0_mixed)[1]
    fibre_h0 = bundle_cohomology(R1_mixed)[0]
    h1_wedge = sum(base_h1.values()) + sum(fibre_h0.values())
    h2_wedge = bundle_dims(R1_mixed)[1] + bundle_dims(R2_mixed)[0]
    module = base_h1 + fibre_h0
    return {"h1_V": h1_V, "h2_V": h2_V, "h1_V_dual": h2_V, "pure_squares_acyclic": pure_acyclic,
            "h1_wedge2": h1_wedge, "h2_wedge2": h2_wedge, "serre_self_dual_wedge": h1_wedge == h2_wedge,
            "wedge_base_chars": sorted(base_h1), "wedge_fibre_chars": sorted(fibre_h0),
            "wedge_module": as_list(module)}


def cneg_(c):
    return ((-c[0]) % 3, (-c[1]) % 3)


def bundle_dims(summands):
    h0 = sum(d + 1 for d, _ in summands if d >= 0)
    h1 = sum(-d - 1 for d, _ in summands if d <= -2)
    return h0, h1


# ---------------------------------------------------------------- S17 and Ext groups
PUSH_W1_2H_PUBLISHED = [-1] * 6 + [0] * 3 + [1] * 3     # 0602073 Eq. (65)
PUSH_W1_2H_CORRECTED = [-1] * 3 + [0] * 9               # 22A S17 / this audit
PUSH_W2_2H = [-1] * 6 + [0] * 6                         # Eq. (66), unaffected


def ext_groups(push_w1):
    """Ext^i(V2, V1) = H^i(W1(-2h) [x] W2(2h)).  R^1 beta1 W1(-2h) = dual(beta1 W1(2h) x O(1));
    beta1_* W1(-2h) = 0 and R^1 beta2 W2(2h) = 0, so Ext^1 = H^0(P1, .), Ext^2 = H^1(P1, .)."""
    ext1 = ext2 = 0
    for d1, d2 in product(push_w1, PUSH_W2_2H):
        h0, h1 = bundle_dims([(-(d1 + 1) + d2, None)])
        ext1, ext2 = ext1 + h0, ext2 + h1
    assert ext1 % 9 == 0 and ext2 % 9 == 0
    return ext1 // 9, ext2 // 9


def s17_numbers():
    # dP9: h^2 = 1, h.f = 3, f^2 = 0, K = -f, e_i.f = 1, e_i^2 = -1, e_i.h = 0.
    D_sq = 4 * 1 - 2 * 2 * 1 * 3 + 0                     # (2h - f)^2 = -8
    c2_twist = LENGTH_W1 + D_sq                          # c2(W1 (x) O(2h - f)), c1(W1) = 0
    sub_sq = 4 - 2 * 2 * 2 * 3                           # sub-line O(2h - 2f): (2h - 2f)^2 = -20
    sub_dot_f = 2 * 3                                    # (2h - 2f).f = 6
    chi_sub = 1 + Fraction(sub_sq + sub_dot_f, 2)        # chi(O(D)) = 1 + D(D-K)/2, K = -f
    conics_through_nodes = 6 - 3
    # Subtracting S exceptional sections (e_i.(2h-f) = -1): c2 = |S| - 5.
    c2_minus_sections = {k: LENGTH_W1 + (D_sq + k) for k in range(0, 7)}
    pub = ext_groups(PUSH_W1_2H_PUBLISHED)
    cor = ext_groups(PUSH_W1_2H_CORRECTED)
    h0_twisted = lambda push: sum(max(0, d) for d in push)  # h0(P1, beta_* W1(2h) (x) O(-1))
    return {
        "c2_W1_twist_2h_minus_f": c2_twist, "h1_sub_line_2h_minus_2f": -chi_sub,
        "h0_I3_2h": conics_through_nodes, "c2_after_removing_S_sections": c2_minus_sections,
        "min_sections_for_nonneg_c2": min(k for k, v in c2_minus_sections.items() if v >= 0),
        "h0_W1_2h_minus_f_published": h0_twisted(PUSH_W1_2H_PUBLISHED),
        "h0_W1_2h_minus_f_corrected": h0_twisted(PUSH_W1_2H_CORRECTED),
        "ranks_and_degrees": {"published_rank": len(PUSH_W1_2H_PUBLISHED),
                              "corrected_rank": len(PUSH_W1_2H_CORRECTED),
                              "published_degree": sum(PUSH_W1_2H_PUBLISHED),
                              "corrected_degree": sum(PUSH_W1_2H_CORRECTED)},
        "ext_published": {"Ext1_V2_V1": pub[0], "Ext2_V2_V1": pub[1]},
        "ext_corrected": {"Ext1_V2_V1": cor[0], "Ext2_V2_V1": cor[1]},
        # Moduli bound: (Ext1(V2,V1)^G - 1) + h1(End V1)^G + h1(End V2)^G + Ext1(V1,V2)^G, with
        # Ext1(V1,V2) = Ext2(V2,V1)^* by Serre duality (K trivial).
        "moduli_bound_published_data": (pub[0] - 1) + 1 + 1 + pub[1],
        "moduli_bound_corrected": (cor[0] - 1) + 1 + 1 + cor[1],
        "published_eq30_moduli": 13,
    }


# ---------------------------------------------------------------- hidden sector, FI, scan
L_HID = (1, 2, 3)


def d3(a, b, c):
    return Fraction(triple(a, b, c), 9)                  # quotient d_ijk = cover / 9


def hidden_sector():
    rem = chern_data()["remainder"]
    ell2 = square(L_HID)
    fivebrane = add_curves(rem, ell2)                    # W = c2(T) - c2(V) + c1(L)^2
    fivebrane_red = numerically_reduce(fivebrane)
    W = [Fraction(pair(fivebrane, d), 9) for d in BASIS]
    c2T_L = Fraction(pair(C2_T, L_HID), 9)
    chi = [Fraction(n**3) * d3(L_HID, L_HID, L_HID) / 6 + n * c2T_L / 12 for n in (1, 2)]
    # 1301.6767 Eq. (56a): W_i = (4/3, 7/3, -4)_i + d_ijk l^j l^k.
    W56a = [Fraction(4, 3) + d3(TAU1, L_HID, L_HID), Fraction(7, 3) + d3(TAU2, L_HID, L_HID),
            -4 + d3(PHI, L_HID, L_HID)]
    return {"fivebrane_cover_class": fivebrane_red, "W_quotient": W, "W_eq56a": W56a,
            "d_lll": d3(L_HID, L_HID, L_HID), "l_dot_220": sum(l * c for l, c in zip(L_HID, (2, 2, 0))),
            "l_dot_W": sum(l * w for l, w in zip(L_HID, W)), "chi_L": chi[0], "chi_L2": chi[1]}


def fi_a3(a1, a2, lam):
    """1301.6767 Eq. (61)."""
    return (-2 * a1**2 - a2**2 - 24 * a1 * a2 - 108 * lam**2 - 108 * lam + 117) / (6 * (2 * a1 + a2))


def constraints(a1, a2, lam, W):
    """Exact (Fraction) evaluation of a3 (Eq. 61), the margins (56c), (56d) and the largest
    Proposition-1 slope."""
    a3 = fi_a3(a1, a2, lam)
    k = (a1, a2, a3)
    vol = d3(k, k, k)
    aW = sum(x * w for x, w in zip(k, W))
    vis = vol - 3 * (-(Fraction(8, 3) * a1 + Fraction(5, 3) * a2 + 4 * a3) + 2 * (a1 + a2)
                     - (Fraction(1, 2) - lam) ** 2 * aW)
    hid = vol - 3 * (d3(k, L_HID, L_HID) + 2 * (a1 + a2) - (Fraction(1, 2) + lam) ** 2 * aW)
    return a3, vis, hid, max(triple(wl, k, k) for wl in PROP1_WALLS)


def fi_residual(a1, a2, lam, W):
    a3 = fi_a3(a1, a2, lam)
    k = (a1, a2, a3)
    lhs = d3(L_HID, k, k)
    rhs = d3(L_HID, L_HID, L_HID) + 6 - (Fraction(1, 2) + lam) ** 2 * sum(l * w for l, w in zip(L_HID, W))
    return lhs - rhs


def fi_witness():
    W = hidden_sector()["W_quotient"]
    a1, a2, lam = Fraction(109, 100), Fraction(28, 25), Fraction(62, 125)
    a3, vis, hid, smax = constraints(a1, a2, lam, W)
    return {"a3": a3, "residual": fi_residual(a1, a2, lam, W), "visible_margin": vis,
            "hidden_margin": hid, "max_prop1_slope": smax, "a3_positive": a3 > 0,
            "feasible": a3 > 0 and vis > 0 and hid > 0 and smax < 0,
            "distance_to_hidden_wall": Fraction(1, 2) - lam}


def best_hidden_margin(lam, n=600, lo=0.5, hi=3.0):
    """NUMERICAL: max over a uniform n x n grid of (a1, a2) in [lo, hi]^2 of the hidden margin (56d)
    subject to a3 > 0 (Eq. 61), the visible margin (56c) and all nine Proposition-1 walls."""
    import numpy as np
    W = [float(w) for w in hidden_sector()["W_quotient"]]
    axis = np.linspace(lo, hi, n)
    a1, a2 = np.meshgrid(axis, axis, indexing="ij")
    a3, vis, hid, smax = constraints_float(a1, a2, lam, W)
    masked = np.where((a3 > 0) & (vis > 0) & (smax < 0), hid, -np.inf)
    idx = np.unravel_index(int(np.argmax(masked)), masked.shape)
    return float(masked[idx]), [float(a1[idx]), float(a2[idx]), float(a3[idx])], float(smax[idx])


def lambda_scan(samples=(-0.4, 0.0, 0.3, 0.45, 0.49, 0.495, 0.496, 0.499), steps=24):
    """NUMERICAL (float64, grid-limited): hidden-margin maximum at sample lambdas, plus a bisection
    for the smallest lambda at which a feasible point exists on the grid.  A coarse whole-box check
    (a1, a2 up to 20) confirmed the optimum lies near a1 ~ a2 ~ 1.1, inside [0.5, 3]^2."""
    table = {str(l): best_hidden_margin(l) for l in samples}
    lo, hi = 0.49, 0.4965
    assert best_hidden_margin(lo)[0] < 0 < best_hidden_margin(hi)[0]
    for _ in range(steps):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if best_hidden_margin(mid)[0] > 0 else (mid, hi)
    return {"samples": table, "threshold_bracket": [lo, hi],
            "window_width_to_hidden_wall": 0.5 - hi}


def constraints_float(a1, a2, lam, W):
    a3 = (-2 * a1**2 - a2**2 - 24 * a1 * a2 - 108 * lam**2 - 108 * lam + 117) / (6 * (2 * a1 + a2))
    k = (a1, a2, a3)
    vol = triple(k, k, k) / 9
    aW = a1 * W[0] + a2 * W[1] + a3 * W[2]
    vis = vol - 3 * (-(8 / 3 * a1 + 5 / 3 * a2 + 4 * a3) + 2 * (a1 + a2) - (0.5 - lam) ** 2 * aW)
    hid = vol - 3 * (triple(k, L_HID, L_HID) / 9 + 2 * (a1 + a2) - (0.5 + lam) ** 2 * aW)
    import numpy as np
    smax = np.maximum.reduce([triple(wl, k, k) for wl in PROP1_WALLS])
    return a3, vis, hid, smax


def run(scan=True):
    out = {"chern": chern_data(), "slopes": slope_checks(), "leray": leray_dimensions(),
           "s17": s17_numbers(), "hidden": hidden_sector(), "fi_witness": fi_witness()}
    if scan:
        out["lambda_scan"] = lambda_scan()
    return out


if __name__ == "__main__":
    import json

    def enc(o):
        if isinstance(o, Fraction):
            return str(o)
        if isinstance(o, dict):
            return {str(k): enc(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [enc(v) for v in o]
        return o
    res = run()
    print(json.dumps(enc(res), indent=1))
