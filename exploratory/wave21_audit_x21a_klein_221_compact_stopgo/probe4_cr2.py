"""Probe 4 (CR2): lifts of holomorphic involutions, equivariant Lefschetz bounds on the
ten-curves, fixed-point loci, escapes, selection rules and a general-row screen.

Everything here is exact (sympy over QQ and integer or rational arithmetic).
Conventions are those of x21a_core.  The central object is the holomorphic Lefschetz
number of an involution on a smooth invariant curve C with isolated fixed points,
    Tr(sigma | H^0) - Tr(sigma | H^1) = sum_{p in C^sigma} eps_p / 2,
where eps_p = +-1 is the action on the fibre of the matter line bundle at p (Atiyah-Bott;
the tangent action at an isolated fixed point of an involution on a curve is -1).  It does
not depend on the degree of the bundle, so it is independent of the flux.
"""

from fractions import Fraction
from itertools import product

from sympy import Poly, QQ, Rational, diff, expand, factor_list, groebner, symbols, sqf_list

from x21a_core import (ETA, FY, GENS, bundle_classes, cover_data, dot,
                       eigen_dim, natural_char, random_eigen_section, rng_for, u0, u1, v0, v1)
from x21a_members import BIDEG, ordered, random_member, witness_21a
from probe3_geometry import all_effective_rows, klein_certificate

TYPE_OF = {("flip_first", 1): "A", ("flip_first", -1): "B", ("flip_both", -1): "C",
           ("flip_both", 1): "D"}
BASE_ACTIONS = {"identity": (1, 1), "flip_first": (-1, 1), "flip_second": (1, -1),
                "flip_both": (-1, -1)}
BK = (0, 2, 3, 4, 5)          # b1 = 0 identically
REQUIRED_TRACE_SUM = 6        # |sum Tr_Q| + |sum Tr_u| = 3 + 3 for three uniform-parity families


# ---------------------------------------------------------------- 1. lift classification
def eigen_member(eu, ev, lam, mu3, seed):
    """Random member with the characters forced by a diagonal lift (a4 = 1, so mu2 = +1)."""
    pw = eu * ev
    rho = lam * pw
    mu1 = lam * mu3
    chars = {"a1": mu1, "a5": rho, "a6": 1, "a7": mu3, "a8": mu3 * rho, "c": pw}
    dims = {n: eigen_dim(*BIDEG[n], eu, ev, chars[n]) for n in chars}
    if min(dims.values()) == 0:
        return None, chars, dims
    rng = rng_for(seed)
    sec = {n: random_eigen_section(*BIDEG[n], eu, ev, chars[n], rng) for n in chars}
    sec["a4"] = 1 + 0 * u0
    return sec, chars, dims


def common_b_factor(b, a1, a7):
    """Irreducible factors of b5 = a1 a4 a7 that divide every b_k (codim-2 non-minimal curve)."""
    out = []
    for poly in (a1, a7):
        _, facs = factor_list(Poly(poly, *GENS, domain=QQ))
        for f, _m in facs:
            if f.total_degree() == 0:
                continue
            if all(Poly(b[k], *GENS, domain=QQ).rem(f).is_zero for k in BK):
                out.append(str(f.as_expr()))
    return sorted(set(out))


def classify_lifts(seed=7):
    rows = []
    for name, (eu, ev) in BASE_ACTIONS.items():
        for lam in (1, -1):
            pw, rho = eu * ev, lam * eu * ev
            for mu3 in sorted({natural_char(0, j, eu, ev) for j in (0, 1)}):
                sec, chars, dims = eigen_member(eu, ev, lam, mu3, seed)
                row = {"base": name, "eu": eu, "ev": ev, "lambda": lam, "p_w": pw, "rho": rho,
                       "mu3": mu3, "type": TYPE_OF.get((name, lam), "-"),
                       "required_natural_characters": chars, "eigen_dims": dims}
                if name == "identity" and lam == 1:
                    row["status"] = "trivial"
                    row["reason"] = "identity on base and fibre: every mode has the same parity"
                elif sec is None:
                    zero = sorted(n for n, d in dims.items() if d == 0)
                    row["status"] = "degenerate"
                    conseq = {"c": "c = 0 forces a2 = a3 = 0, so b0 = 0 and the cover drops two sheets",
                              "a1": "a1 = 0 forces b5 = 0 (no SU(5) ten-curve structure)",
                              "a7": "a7 = 0 forces b5 = 0", "a5": "a5 = 0 puts S inside the 5_3 curve",
                              "a8": "a8 = 0 forces b0 = 0", "a6": "a6 = 0 forces b0 = 0"}
                    row["reason"] = "; ".join(f"{z} has no eigen-section ({conseq[z]})" for z in zero)
                else:
                    a1, a4, a5, a6, a7, a8, c = ordered(sec)
                    b, _, _, _ = cover_data(a1, a4, a5, a6, a7, a8, c)
                    common = common_b_factor(b, a1, a7)
                    row["common_factor_of_all_bk"] = common
                    if common:
                        row["status"] = "degenerate"
                        row["reason"] = ("every b_k vanishes along the curve(s) " + ", ".join(common)
                                         + ": codimension-two (4,6,12) locus")
                    else:
                        kc = klein_certificate(sec)
                        row["klein_V4"] = kc["klein_V4"]
                        row["b0_nonzero"] = b[0] != 0
                        row["P5_nonzero"] = kc["P5_nonzero"]
                        ok = kc["klein_V4"] and b[0] != 0 and kc["P5_nonzero"]
                        row["status"] = "admissible" if ok else "degenerate"
                        row["reason"] = ("Klein V4 monodromy, b0 and P5 nonzero, no common factor"
                                         if ok else "fails Klein or nondegeneracy")
                rows.append(row)
    adm = [r for r in rows if r["status"] == "admissible"]
    summary = {
        "admissible_types": sorted({r["type"] for r in adm}),
        "non_R_with_s_to_minus_s": sorted({r["base"] for r in adm if r["lambda"] == 1 and r["rho"] == -1}),
        "R_with_s_to_minus_s": sorted({r["base"] for r in adm if r["lambda"] == -1 and r["rho"] == -1}),
        "non_R_with_trivial_s": sorted({r["base"] for r in adm if r["lambda"] == 1 and r["rho"] == 1}),
        "c_character_equals_p_w_in_every_row": all(r["required_natural_characters"]["c"] == r["p_w"]
                                                    for r in rows),
    }
    # ruling exchange reverses the flux and moves the bundle classes
    swap = lambda t: (t[1], t[0])
    B = bundle_classes((8, 7), (4, 4))
    summary["ruling_swap_maps_FY_to_minus_FY"] = swap(FY) == (-FY[0], -FY[1])
    summary["ruling_swap_preserves_target_classes"] = all(swap(B[n]) == B[n] for n in B)
    return rows, summary


# ---------------------------------------------------------------- 2. inner versus outer lifts
def lift_inner_outer():
    x, y, A1, A2, A3, A4, A6 = symbols("x y A1 A2 A3 A4 A6")
    tate = y**2 + A1 * x * y + A3 * y - (x**3 + A2 * x**2 + A4 * x + A6)
    den = 2 * y + A1 * x + A3                 # omega = dx / den is the holomorphic differential
    out = {}
    for L in (1, -1):
        sub = {x: L**2 * x, y: L**3 * y, A1: L * A1, A2: L**2 * A2, A3: L**3 * A3,
               A4: L**4 * A4, A6: L**6 * A6}
        inv = expand(tate.subs(sub, simultaneous=True) - L**6 * tate) == 0
        den_ok = expand(den.subs(sub, simultaneous=True) - L**3 * den) == 0
        # branches of the node of the w = 0 fibre: y (y + A1 x) = 0 with A2, A3, A4, A6 -> 0
        br1 = expand(y.subs(sub, simultaneous=True))
        br2 = expand((y + A1 * x).subs(sub, simultaneous=True))
        keeps = expand(br1 - L**3 * y) == 0 and expand(br2 - L**3 * (y + A1 * x)) == 0
        out[f"diagonal_lambda_{L}"] = {"tate_invariant": inv and den_ok,
                                       "omega_factor": int(Rational(L**2, L**3)),
                                       "node_branches_preserved": keeps}
    iota = {y: -y - A1 * x - A3}
    inv = expand(tate.subs(iota, simultaneous=True) - tate) == 0
    den_img = expand(den.subs(iota, simultaneous=True))
    b1 = expand(y.subs(iota, simultaneous=True).subs(A3, 0))
    b2 = expand((y + A1 * x).subs(iota, simultaneous=True).subs(A3, 0))
    out["elliptic_inversion"] = {
        "tate_invariant": inv, "omega_factor": -1 if expand(den_img + den) == 0 else 0,
        "node_branches_swapped": expand(b1 + (y + A1 * x)) == 0 and expand(b2 + y) == 0,
    }
    out["conclusion"] = ("For a model whose A_n have characters lambda^n the zero-section-preserving "
                         "lifts are the diagonal lift (inner: keeps the two node branches, so the I5 "
                         "chain and SU(5); omega -> lambda omega) and its composite with the elliptic "
                         "inversion (outer: swaps the branches, reverses the I5 chain, acts on su(5) by "
                         "the diagram flip; omega -> -lambda omega). f|_S and g|_S are nonzero, so j is "
                         "not identically 0 or 1728 and the generic fibre has no other automorphism "
                         "fixing the zero section.")
    return out


# ---------------------------------------------------------------- 3. Lefschetz on P1 and curves
def sgn(d):
    """(-1)^d as an int for any integer d."""
    return -1 if d % 2 else 1


def p1_chars(d, eps, e=-1):
    """Characters on H^0 and H^1 of O(d) on P1 for [x0:x1] -> [x0: e x1], linearization eps * natural.
    H^1 uses the Cech basis x0^-a x1^-b with a, b >= 1 and a + b = -d."""
    h0 = [eps * e**j for j in range(d + 1)] if d >= 0 else []
    h1 = [eps * e**bb for bb in range(1, -d)] if d <= -2 else []
    return h0, h1


def p1_lefschetz_check(dmin=-4, dmax=6):
    rows, ok = [], True
    for d in range(dmin, dmax + 1):
        for eps in (1, -1):
            h0, h1 = p1_chars(d, eps)
            tr = sum(h0) - sum(h1)
            fixed = Fraction(eps + eps * sgn(d), 2)
            ok &= Fraction(tr) == fixed
            rows.append({"d": d, "eps": eps, "h0_even": h0.count(1), "h0_odd": h0.count(-1),
                         "h1_even": h1.count(1), "h1_odd": h1.count(-1), "trace": tr,
                         "fixed_point_sum": str(fixed)})
    index2 = [r for r in rows if r["d"] + 1 == 2]
    return {"rows": rows, "lefschetz_holds": ok,
            "index_2_forces_degree": sorted({r["d"] for r in index2}),
            "index_2_splits": sorted({(r["h0_even"], r["h0_odd"]) for r in index2}),
            "index_2_h1_zero": all(r["h1_even"] + r["h1_odd"] == 0 for r in index2),
            "max_abs_trace": max(abs(r["trace"]) for r in rows)}


def p1_trace(d, e):
    h0, h1 = p1_chars(d, 1, e)
    return sum(h0) - sum(h1)


def curve_trace(m, n, cls, mu, eu, ev):
    """Equivariant Euler characteristic of O_C(m, n), C = V(f), f of class cls and natural character mu,
    from 0 -> O(m - a, n - b) (x) chi_mu -> O(m, n) -> O_C(m, n) -> 0 and Kunneth."""
    return (p1_trace(m, eu) * p1_trace(n, ev)
            - mu * p1_trace(m - cls[0], eu) * p1_trace(n - cls[1], ev))


def fibre_char(m, n, iu, iv, eu, ev):
    """Natural fibre character of O(m, n) at u = [1:0] (iu = 0) or [0:1] (iu = 1), likewise v."""
    return (eu ** ((m * iu) % 2)) * (ev ** ((n * iv) % 2))


# ---------------------------------------------------------------- 4. fixed points on S
POINT = {0: {"u": {u0: 1, u1: 0}, "v": {v0: 1, v1: 0}}, 1: {"u": {u0: 0, u1: 1}, "v": {v0: 0, v1: 1}}}


def binary_roots(F, a, b):
    """Number of roots of a binary form, squarefreeness, multiplicities at [1:0] and [0:1]."""
    if expand(F) == 0:
        return {"zero": True}
    P = Poly(F, a, b)
    deg = P.total_degree()
    _, facs = sqf_list(P)
    sqfree = all(m == 1 for _, m in facs)
    at0 = 0   # multiplicity of the root [1:0] (b = 0) = power of b dividing F
    while Poly(F, a, b).rem(Poly(b ** (at0 + 1), a, b)).is_zero:
        at0 += 1
    atinf = 0
    while Poly(F, a, b).rem(Poly(a ** (atinf + 1), a, b)).is_zero:
        atinf += 1
    return {"zero": False, "degree": deg, "squarefree": sqfree, "root_at_10": at0, "root_at_01": atinf,
            "free_roots": deg - at0 - atinf}


def smooth_curve(F):
    """Smoothness of V(F) in P1 x P1 by Groebner bases in the four affine charts."""
    x, y = symbols("x y")
    for cu, cv in product((0, 1), repeat=2):
        sub = {}
        sub.update({u0: 1, u1: x} if cu == 0 else {u0: x, u1: 1})
        sub.update({v0: 1, v1: y} if cv == 0 else {v0: y, v1: 1})
        f = expand(F.subs(sub, simultaneous=True))
        G = groebner([f, diff(f, x), diff(f, y)], x, y, order="grevlex", domain=QQ)
        if not (len(G.exprs) == 1 and G.exprs[0] == 1):
            return False
    return True


def b_status(vanish):
    v = set(vanish)
    if v >= set(BK):
        return "all b_k vanish: (4,6,12)"
    if 5 in v and 3 in v:
        return "b5 = b3 = 0: SO(12) or worse"
    if 5 in v and 4 in v:
        return "b5 = b4 = 0: E6 or worse"
    if 5 in v:
        return "b5 = 0 only: SO(10)"
    return "b5 != 0"


def ten_curve_restriction(F, a7):
    """Restrict F to the v-line 10_5 = V(a7) (a7 linear in v); returns a binary form in u."""
    P = Poly(a7, v0, v1)
    alpha = P.coeff_monomial(v0)
    beta = P.coeff_monomial(v1)
    return expand(F.subs({v0: beta, v1: -alpha}, simultaneous=True))


def fixed_point_data(sec, eu, ev, lam):
    a1, a4, a5, a6, a7, a8, c = ordered(sec)
    b, curves, _, _ = cover_data(a1, a4, a5, a6, a7, a8, c)
    cls = {"10_1": BIDEG["a1"], "10_5": BIDEG["a7"]}
    polys = {"10_1": a1, "10_5": a7}
    out = {"curves": {}}
    fixed_points = []          # (curve, chi_Y) per isolated fixed point on a ten-curve
    if (eu, ev) == (-1, 1):
        out["fixed_locus_on_S"] = "two lines u1 = 0 (L0) and u0 = 0 (L1)"
        for name, F in polys.items():
            per = []
            for iu in (0, 1):
                R = expand(F.subs(POINT[iu]["u"], simultaneous=True))
                rr = binary_roots(R, v0, v1)
                vanish = [k for k in BK
                          if Poly(expand(b[k].subs(POINT[iu]["u"], simultaneous=True)), v0, v1)
                          .rem(Poly(R, v0, v1)).is_zero]
                chiY = fibre_char(-1, 1, iu, 0, eu, ev)
                per.append({"line": f"L{iu}", "points": rr["degree"], "squarefree": rr["squarefree"],
                            "chi_Y": chiY, "b_vanishing": vanish, "type": b_status(vanish)})
                fixed_points += [(name, chiY)] * rr["degree"]
            out["curves"][name] = per
    else:
        out["fixed_locus_on_S"] = "four points u, v in {[1:0], [0:1]}"
        for name, F in polys.items():
            per = []
            for iu, iv in product((0, 1), repeat=2):
                sub = {**POINT[iu]["u"], **POINT[iv]["v"]}
                if expand(F.subs(sub, simultaneous=True)) != 0:
                    continue
                grad = [expand(diff(F, g).subs(sub, simultaneous=True)) for g in GENS]
                vanish = [k for k in BK if expand(b[k].subs(sub, simultaneous=True)) == 0]
                chiY = fibre_char(-1, 1, iu, iv, eu, ev)
                per.append({"point": [iu, iv], "smooth_there": any(gv != 0 for gv in grad),
                            "chi_Y": chiY, "b_vanishing": vanish, "type": b_status(vanish)})
                fixed_points.append((name, chiY))
            out["curves"][name] = per
    # smoothness of the ten-curves (10_5 is a line in every type)
    out["10_1_smooth"] = smooth_curve(a1)
    out["10_5_is_v_line"] = Poly(a7, *GENS).total_degree() == 1 and Poly(a7, u0, u1).total_degree() == 0
    # per-curve and total Lefschetz bounds
    bounds = {}
    for name in polys:
        fp = [cy for cn, cy in fixed_points if cn == name]
        bounds[name] = max(fp.count(1), fp.count(-1)) if fp else 0
    out["fixed_points_per_curve"] = {n: sum(1 for cn, _ in fixed_points if cn == n) for n in polys}
    out["per_curve_bound_max_Fplus_Fminus"] = bounds
    out["total_bound"] = sum(bounds.values())
    # brute force over every assignment of fibre signs eps_p (any linearization, any flux)
    best, reach = Fraction(0), False
    for eps in product((1, -1), repeat=len(fixed_points)):
        trq = sum(Fraction(e, 2) for e in eps)
        tru = sum(Fraction(e * cy, 2) for e, (_, cy) in zip(eps, fixed_points))
        best = max(best, abs(trq) + abs(tru))
        if abs(trq) == 3 and abs(tru) == 3:
            reach = True
    out["brute_force_max_abs_TrQ_plus_abs_Tru"] = str(best)
    out["three_uniform_parity_families_reachable"] = reach
    out["sign_assignments_checked"] = 2 ** len(fixed_points)
    # exact check of the fixed-point data: equivariant Euler characteristics of O_C(m, n)
    mus = {"10_1": None, "10_5": None}
    for name, F in polys.items():
        Pm = Poly(F, *GENS)
        e0 = Pm.terms()[0][0]
        mus[name] = (eu ** e0[1]) * (ev ** e0[3])
    lef_ok = True
    for name in polys:
        for m, n in product(range(-3, 6), repeat=2):
            lhs = Fraction(curve_trace(m, n, cls[name], mus[name], eu, ev))
            if (eu, ev) == (-1, 1):
                rhs = sum(Fraction(row["points"] * fibre_char(m, n, int(row["line"][1]), 0, eu, ev), 2)
                          for row in out["curves"][name])
            else:
                rhs = sum(Fraction(fibre_char(m, n, *row["point"], eu, ev), 2)
                          for row in out["curves"][name])
            lef_ok &= lhs == rhs
    out["equivariant_euler_matches_fixed_points_m_n_in_-3..5"] = lef_ok
    # orbits of the special point sets
    out["orbits"] = special_orbits(sec, eu, ev)
    return out


def special_orbits(sec, eu, ev):
    """Fixed versus free points of V(a1, c), V(a7, a8) and V(a1, a7)."""
    a1, a4, a5, a6, a7, a8, c = ordered(sec)
    res = {}
    rc = binary_roots(expand(c), u0, u1)
    n1c = dot(BIDEG["a1"], BIDEG["c"])
    if rc["root_at_10"] + rc["root_at_01"] == 2:
        res["V(a1,c)"] = {"c_lines": "u0 u1: the two fixed lines", "points": n1c, "fixed": n1c,
                          "free_pairs": 0}
    else:
        res["V(a1,c)"] = {"c_lines": "two lines exchanged by u1 -> -u1", "points": n1c, "fixed": 0,
                          "free_pairs": n1c // 2, "c_roots": rc}
    r78 = binary_roots(ten_curve_restriction(a8, a7), u0, u1)
    res["V(a7,a8)"] = {"points": r78["degree"], "fixed": r78["root_at_10"] + r78["root_at_01"],
                       "free_pairs": r78["free_roots"] // 2, "squarefree": r78["squarefree"]}
    r17 = binary_roots(ten_curve_restriction(a1, a7), u0, u1)
    res["V(a1,a7) = 10_1 meet 10_5"] = {"points": r17["degree"], "fixed": r17["root_at_10"] + r17["root_at_01"],
                                        "free_pairs": r17["free_roots"] // 2, "squarefree": r17["squarefree"]}
    return res


# ---------------------------------------------------------------- 5. selection rules
T = {"t1": (1, 0), "t3": (0, 1), "t5": (-2, -2)}


def vadd(*xs):
    return tuple(sum(t) for t in zip(*xs))


def vneg(x):
    return tuple(-t for t in x)


def selection_rules():
    from probe2_cr1 import char_of, singlet_factors, substitution
    i, j, k = -1, 1, -1
    sub = substitution(i, j, k, -i * j * k)
    sf = singlet_factors()
    par = {name: char_of(f, sub) for name, f in sf.items()}
    t1, t3, t5 = T["t1"], T["t3"], T["t5"]
    singlet_charge = {"theta1 (a6)": ("t1-t3", par["theta_a6"]), "theta2 (a8)": ("t1-t5", par["theta_a8"]),
                      "theta3 (c)": ("0", par["theta3_c"]), "theta4": ("0", par["theta4"]),
                      "theta5": ("t3-t5", par["theta5"]), "theta6": ("0", par["theta6"]),
                      "theta7": ("t1-t5", par["theta7"]), "theta8": ("t1-t3", par["theta_last"])}
    q_theta2 = vadd(t1, vneg(t5))
    # 10_i carries t_i; 5_ij carries -t_i - t_j, so a 5bar_ij carries t_i + t_j
    q_uc_105 = t5
    q_dc_515 = vadd(t1, t5)
    q_dc_53 = vadd(t3, t3)
    udd = vadd(q_uc_105, q_dc_515, q_dc_53)
    hu_513 = vneg(vadd(t1, t3))
    hd_535 = vadd(t3, t5)
    mu = vadd(hu_513, hd_535)
    even_t1t5 = [n for n, (q, p) in singlet_charge.items() if q == "t1-t5" and p == 1]
    odd_t1t5 = [n for n, (q, p) in singlet_charge.items() if q == "t1-t5" and p == -1]
    return {
        "relation_2t1_2t3_t5_zero": vadd(t1, t1, t3, t3, t5) == (0, 0),
        "singlets_repaired": {n: {"charge": q, "parity": p} for n, (q, p) in singlet_charge.items()},
        "UDD_charge": list(udd), "UDD_charge_equals_t5_minus_t1": udd == vadd(t5, vneg(t1)),
        "UDD_theta2_neutral": vadd(udd, q_theta2) == (0, 0),
        "UDD_theta2_parity_with_even_uc": 1 * (-1) * (-1) * singlet_charge["theta2 (a8)"][1],
        "UDD_theta2_parity_with_odd_uc": (-1) * (-1) * (-1) * singlet_charge["theta2 (a8)"][1],
        "Higgs_mass_charge_needs": list(vneg(mu)), "Higgs_mass_uses_t1_minus_t5": vneg(mu) == q_theta2,
        "Higgs_mass_parity_with_theta2": 1 * 1 * singlet_charge["theta2 (a8)"][1],
        "even_singlets_with_charge_t1_minus_t5": even_t1t5, "odd_singlets_with_charge_t1_minus_t5": odd_t1t5,
    }


# ---------------------------------------------------------------- 6. general screen
def corner_forced_zero(lam, eu, ev):
    """Isolated fixed points (flip_both): b_k(p) is forced to vanish when the only monomial of O(d, d)
    nonvanishing at p has a natural character different from n(b_k) = lambda rho^(5-k)."""
    pw = eu * ev
    rho = lam * pw
    out = {}
    for iu, iv in product((0, 1), repeat=2):
        forced = []
        for kk in BK:
            d = ETA[0] - 2 * kk
            if fibre_char(d, d, iu, iv, eu, ev) != lam * rho ** (5 - kk):
                forced.append(kk)
        out[f"{iu}{iv}"] = forced
    return out


def general_screen():
    rows = []
    for chi1, chi2 in all_effective_rows():
        B = bundle_classes(chi1, chi2)
        nnm = dot(B["a1"], B["c"]) + dot(B["a7"], B["a8"])
        rows.append({"chi1": list(chi1), "chi2": list(chi2), "N": [dot(FY, chi1), dot(FY, chi2)],
                     "a1.c": dot(B["a1"], B["c"]), "a7.a8": dot(B["a7"], B["a8"]), "N_nonminimal": nnm})
    lemma = {"type_C_lambda_-1": corner_forced_zero(-1, -1, -1),
             "type_D_lambda_+1": corner_forced_zero(1, -1, -1)}
    return {
        "nonminimal_point_formula": "N_nm = [a1].[c] + [a7].[a8] = (chi1-2c1).(2chi1-eta) + (eta-c1-chi1-chi2).(eta-chi1-chi2)",
        "quadric_rows": rows,
        "rows_with_N_nonzero_all_have_nonminimal_points": all(r["N_nonminimal"] > 0 for r in rows
                                                              if r["N"] != [0, 0]),
        "isolated_fixed_point_lemma_on_quadric": lemma,
        "riemann_hurwitz": "an involution with isolated fixed points on a smooth genus-g curve has F <= 2g + 2 "
                           "fixed points, so a rational ten-curve contributes at most 1 to sum(|Tr_Q| + |Tr_u|)",
    }


# ---------------------------------------------------------------- 7. driver
def run():
    res = {}
    rows, summary = classify_lifts()
    res["lift_classification"] = rows
    res["lift_summary"] = summary
    res["inner_outer"] = lift_inner_outer()
    res["p1_lefschetz"] = p1_lefschetz_check()
    members = {"A_21A_witness": (witness_21a(), (-1, 1, 1))}
    for kind, sd in (("A", 101), ("C", 404), ("D", 505)):
        sec, meta = random_member(kind, sd)
        members[f"{kind}_seed{sd}"] = (sec, (meta["eu"], meta["ev"], meta["lam"]))
    for kind, lam in (("C", -1), ("D", 1)):
        sec, _, _ = eigen_member(-1, -1, lam, -1, 606)
        members[f"{kind}_mu3_minus_seed606"] = (sec, (-1, -1, lam))
    fpd = {}
    for name, (sec, (eu, ev, lam)) in members.items():
        fpd[name] = fixed_point_data(sec, eu, ev, lam)
    res["fixed_point_data"] = fpd
    res["required_trace_sum"] = REQUIRED_TRACE_SUM
    res["max_total_bound_by_type"] = {
        t: max(fpd[n]["total_bound"] for n in fpd if n.startswith(t)) for t in ("A", "C", "D")}
    res["every_member_obstructed"] = all(fpd[n]["total_bound"] < REQUIRED_TRACE_SUM
                                         and not fpd[n]["three_uniform_parity_families_reachable"]
                                         for n in fpd)
    res["selection_rules"] = selection_rules()
    res["general_screen"] = general_screen()
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
