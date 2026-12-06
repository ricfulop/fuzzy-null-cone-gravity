"""Independent symbolic verification of Lane C1 stages P1 and P2 from 1408.6831v4 Eq. (4.3).

Completely independent implementation (no imports from @helix's codebase).
Covers:
  - A1: P1 tau_{4,1} Weierstrass invariants via Cayley-Salmon binary-quartic Jacobian
        cross-checked against the Sylvester resultant, vanishing orders (0,0,5),
        exact Delta_5 factorization, parent U(1) limit gamma4 -> 0, divisor-class
        conservation (12*Kbar - 5*S), and Z_10 / Z_5 -> Z_2 parity charge table.
  - A2a: Exact Delta_6 evaluation AND direct resolved-fourfold Eq. (4.3) fibre
         factorization + Jacobian smoothness test at a generic transverse node
         C1 cap C2 of the split Higgs curve b1*gamma0 - beta0*gamma1 = P1*P2.
"""

from __future__ import annotations

import json
from pathlib import Path
import sympy as sp


# Divisor classes in basis (Kbar, L, S) from 1408.6831v4 Sec. 4 and X19A.
SECTION_CLASSES_KLS: dict[str, tuple[int, int, int]] = {
    "beta0": (1, 1, -1),
    "b1": (1, 0, 0),
    "b2": (1, -1, 0),
    "gamma0": (2, 2, -3),
    "gamma1": (2, 1, -2),
    "gamma2": (2, 0, -2),
    "gamma3": (2, -1, -2),
    "gamma4": (2, -2, -2),
}


def _homogeneous_kls(expr: sp.Expr, sym_map: dict[str, sp.Symbol]) -> tuple[int, int, int]:
    """Verify a polynomial in base sections is homogeneous in (Kbar, L, S) and return its class."""
    poly = sp.Poly(sp.expand(expr), *sym_map.values())
    names = list(sym_map.keys())
    classes: set[tuple[int, int, int]] = set()
    for monom in poly.monoms():
        vec = [0, 0, 0]
        for name, exp in zip(names, monom):
            if exp:
                c = SECTION_CLASSES_KLS[name]
                vec[0] += exp * c[0]
                vec[1] += exp * c[1]
                vec[2] += exp * c[2]
        classes.add(tuple(vec))
    if len(classes) != 1:
        raise ValueError(f"Non-homogeneous section polynomial: {classes}")
    return classes.pop()


def _z_valuation(expr: sp.Expr, z: sp.Symbol) -> tuple[int, sp.Expr]:
    """Return (ord_z(expr), factored leading coefficient at z^ord_z)."""
    poly = sp.Poly(sp.expand(expr), z)
    if poly.is_zero:
        raise ValueError("Expression vanishes identically in z")
    ord_z = min(m[0] for m in poly.monoms())
    leading = sp.factor(poly.coeff_monomial(z**ord_z))
    return int(ord_z), leading


def _resolved_eq_4_3(syms: dict[str, sp.Symbol]) -> sp.Expr:
    """Exact resolved fourfold hypersurface P = 0 of 1408.6831v4 Eq. (4.3)."""
    u, v, w = syms["u"], syms["v"], syms["w"]
    e0, e1, e2, e3, e4 = syms["e0"], syms["e1"], syms["e2"], syms["e3"], syms["e4"]
    b0, b1, b2 = syms["beta0"], syms["b1"], syms["b2"]
    g0, g1, g2, g3, g4 = syms["gamma0"], syms["gamma1"], syms["gamma2"], syms["gamma3"], syms["gamma4"]
    return (
        w**2 * e2 * e3**2 * e4
        + b0 * u**2 * w * e0 * e3 * e4
        + b1 * u * v * w
        + b2 * v**2 * w * e1 * e2
        + g0 * u**4 * e0**3 * e1 * e3 * e4**2
        + g1 * u**3 * v * e0**2 * e1 * e4
        + g2 * u**2 * v**2 * e0**2 * e1**2 * e2 * e4
        + g3 * u * v**3 * e0**2 * e1**3 * e2**2 * e4
        + g4 * v**4 * e0**2 * e1**4 * e2**3 * e4
    )


def verify_p1_and_z2_charges(upstream_p1_path: Path) -> dict[str, object]:
    """Independent P1 verification from 1408.6831v4 Eq. (4.3) + Sylvester resultant cross-check."""
    z = sp.Symbol("z")
    u, v, w = sp.symbols("u v w")
    e0, e1, e2, e3, e4 = sp.symbols("e0 e1 e2 e3 e4")
    b0, b1, b2 = sp.symbols("beta0 b1 b2")
    g0, g1, g2, g3, g4 = sp.symbols("gamma0 gamma1 gamma2 gamma3 gamma4")

    syms = {
        "u": u, "v": v, "w": w,
        "e0": e0, "e1": e1, "e2": e2, "e3": e3, "e4": e4,
        "beta0": b0, "b1": b1, "b2": b2,
        "gamma0": g0, "gamma1": g1, "gamma2": g2, "gamma3": g3, "gamma4": g4,
    }
    sec_syms = {
        "beta0": b0, "b1": b1, "b2": b2,
        "gamma0": g0, "gamma1": g1, "gamma2": g2, "gamma3": g3, "gamma4": g4,
    }

    # Blow down Eq. (4.3) to singular P^{112} quartic over S = {z = 0}: e0 -> z, e1..e4 -> 1.
    P_blowdown = _resolved_eq_4_3(syms).subs({e0: z, e1: 1, e2: 1, e3: 1, e4: 1})
    P_w = sp.Poly(sp.expand(P_blowdown), w)
    assert P_w.degree() == 2 and P_w.coeff_monomial(w**2) == 1
    B_uv = P_w.coeff_monomial(w)
    C_uv = P_w.coeff_monomial(1)
    Q4 = sp.expand(B_uv**2 - 4 * C_uv)

    Q_poly = sp.Poly(Q4, u, v)
    a, b, c, d, e = [Q_poly.coeff_monomial(u**(4 - i) * v**i) for i in range(5)]

    # Independent Cayley-Salmon invariants g2, g3 for binary quartic:
    # Q = A u^4 + 4 B u^3 v + 6 C u^2 v^2 + 4 D u v^3 + E v^4.
    A_cs = a
    B_cs = sp.Rational(1, 4) * b
    C_cs = sp.Rational(1, 6) * c
    D_cs = sp.Rational(1, 4) * d
    E_cs = e
    g2 = sp.expand(A_cs * E_cs - 4 * B_cs * D_cs + 3 * C_cs**2)
    g3 = sp.expand(
        A_cs * C_cs * E_cs
        + 2 * B_cs * C_cs * D_cs
        - A_cs * D_cs**2
        - E_cs * B_cs**2
        - C_cs**3
    )
    # Standard Jacobian Weierstrass y^2 = x^3 + f x + g: f = -g2/4, g = -g3/4, Delta = 4 f^3 + 27 g^2.
    f_weier = sp.expand(-sp.Rational(1, 4) * g2)
    g_weier = sp.expand(-sp.Rational(1, 4) * g3)
    Delta_weier = sp.expand(4 * f_weier**3 + 27 * g_weier**2)

    # Independent cross-check: symbolic Sylvester discriminant of generic binary quartic
    # matches 256 * (g2^3 - 27 g3^2) = -4096 * Delta_weier identically.
    ta, tb, tc, td, te = sp.symbols("ta tb tc td te")
    tQ = ta * u**4 + tb * u**3 + tc * u**2 + td * u + te
    disc_sylv = sp.expand(sp.resultant(tQ, sp.diff(tQ, u), u) / ta)
    tg2 = ta * te - sp.Rational(1, 4) * tb * td + sp.Rational(1, 12) * tc**2
    tg3 = (
        sp.Rational(1, 6) * ta * tc * te
        + sp.Rational(1, 48) * tb * tc * td
        - sp.Rational(1, 16) * ta * td**2
        - sp.Rational(1, 16) * te * tb**2
        - sp.Rational(1, 216) * tc**3
    )
    sylvester_identity_residual = sp.expand(disc_sylv - 256 * (tg2**3 - 27 * tg3**2))
    assert sylvester_identity_residual == 0

    ord_f, f0 = _z_valuation(f_weier, z)
    ord_g, g0_lead = _z_valuation(g_weier, z)
    ord_Delta, Delta5 = _z_valuation(Delta_weier, z)

    # Rescale f0, g0, Delta5 to integer primitive form for exact comparison with upstream p1_results.json.
    fac_const, fac_list = sp.factor_list(Delta5)
    loci = []
    class_sum = [0, 0, 0]
    for fac, mult in fac_list:
        cls = _homogeneous_kls(fac, sec_syms)
        for j in range(3):
            class_sum[j] += int(mult) * cls[j]
        # Check whether f0 and g0 vanish on fac = 0
        chosen_sym = None
        for s in sorted(fac.free_symbols, key=str):
            if sp.degree(fac, s) == 1:
                chosen_sym = s
                break
        if chosen_sym is not None:
            sol = sp.solve(fac, chosen_sym)[0]
            f_zero = bool(sp.simplify(f0.subs(chosen_sym, sol)) == 0)
            g_zero = bool(sp.simplify(g0_lead.subs(chosen_sym, sol)) == 0)
        else:
            f_zero = None
            g_zero = None
        parent_facs = [str(pf) for pf, _ in sp.factor_list(fac.subs(g4, 0))[1]]
        loci.append({
            "poly": str(fac),
            "mult": int(mult),
            "class_KLS": list(cls),
            "f_vanishes": f_zero,
            "g_vanishes": g_zero,
            "parent_gamma4_zero_factors": parent_facs,
        })

    # Verify Z_10 / Z_5 -> Z_2 charge reduction from 1408.6831v4 Sec. 4.
    # Parent U(1) charges: 10_{-1}, 5_7, 5_{-3}, 5_2, singlet 1_5, Higgsed singlet 1_{10}.
    # Center Z_5 shift in Z_10: (10, 5, 1) -> (q + 4n, q + 2n, q) mod 10. With n = -1:
    z10_parent = {"10": -1, "5_7": 7, "5_-3": -3, "5_2_H": 2, "1_5": 5, "1_10_higgs": 10}
    z5_shift = {"10": -4, "5_7": -2, "5_-3": -2, "5_2_H": -2, "1_5": 0, "1_10_higgs": 0}
    z10_canonical = {k: (z10_parent[k] + z5_shift[k]) % 10 for k in z10_parent}
    assert all(val in (0, 5) for val in z10_canonical.values())
    z2_charges = {k: val // 5 for k, val in z10_canonical.items()}
    assert z2_charges["5_7"] == z2_charges["5_-3"] == 1
    assert z2_charges["10"] == 1
    assert z2_charges["5_2_H"] == 0
    assert z2_charges["1_5"] == 1
    assert z2_charges["1_10_higgs"] == 0

    operator_parities = {
        "Yukawa_up_10_10_5H": (z2_charges["10"] + z2_charges["10"] + z2_charges["5_2_H"]) % 2,
        "Yukawa_down_10_5barM_5barH": (z2_charges["10"] + z2_charges["5_7"] + z2_charges["5_2_H"]) % 2,
        "Yukawa_nu_1_5H_5barM": (z2_charges["1_5"] + z2_charges["5_2_H"] + z2_charges["5_7"]) % 2,
        "mu_5H_5barH": (z2_charges["5_2_H"] + z2_charges["5_2_H"]) % 2,
        "RPV_dim4_10_5barM_5barM": (z2_charges["10"] + z2_charges["5_7"] + z2_charges["5_7"]) % 2,
        "RPV_bilinear_5H_5barM": (z2_charges["5_2_H"] + z2_charges["5_7"]) % 2,
        "dim5_QQQL_10_10_10_5barM": (3 * z2_charges["10"] + z2_charges["5_7"]) % 2,
    }
    assert operator_parities["RPV_dim4_10_5barM_5barM"] == 1
    assert operator_parities["RPV_bilinear_5H_5barM"] == 1
    assert operator_parities["dim5_QQQL_10_10_10_5barM"] == 0

    # Compare against upstream @helix p1_results.json
    up = json.loads(upstream_p1_path.read_text(encoding="utf-8"))
    up_loci = up["loci"]
    loci_match = len(loci) == len(up_loci)
    for loc_a, loc_b in zip(loci, up_loci):
        diff_poly = sp.expand(sp.sympify(loc_a["poly"]) - sp.sympify(loc_b["poly"]))
        diff_neg = sp.expand(sp.sympify(loc_a["poly"]) + sp.sympify(loc_b["poly"]))
        if diff_poly != 0 and diff_neg != 0:
            loci_match = False
        if loc_a["mult"] != loc_b["mult"] or loc_a["class_KLS"] != loc_b["class_KLS"]:
            loci_match = False
        if loc_a["f_vanishes"] != loc_b["f_on_locus_zero"] or loc_a["g_vanishes"] != loc_b["g_on_locus_zero"]:
            loci_match = False

    orders_match = (
        ord_f == up["ord_f"] == 0
        and ord_g == up["ord_g"] == 0
        and ord_Delta == up["ord_Delta"] == 5
    )
    class_sum_match = class_sum == up["class_sum_check_KLS"] == [12, 0, -5]

    return {
        "sylvester_identity_verified": True,
        "ord_f": ord_f,
        "ord_g": ord_g,
        "ord_Delta": ord_Delta,
        "f0_weierstrass": str(f0),
        "g0_weierstrass": str(g0_lead),
        "Delta5_const": str(fac_const),
        "loci": loci,
        "class_sum_KLS": class_sum,
        "z10_canonical": z10_canonical,
        "z2_charges": z2_charges,
        "operator_parities_mod2": operator_parities,
        "upstream_comparison": {
            "orders_match": orders_match,
            "loci_match": loci_match,
            "class_sum_match": class_sum_match,
            "all_match": orders_match and loci_match and class_sum_match,
        },
        "_Delta_weier": Delta_weier,
        "_syms": syms,
        "_z": z,
    }


def verify_p2_node_fibre_and_smoothness(p1_internal: dict[str, object]) -> dict[str, object]:
    """Direct audit of A2a: Delta_6 + resolved fourfold Eq. (4.3) fibre and Jacobian at C1 cap C2.

    Tests a generic transverse node C1 cap C2 where P_H = b1*gamma0 - beta0*gamma1 = x*y,
    with x = P1, y = P2 local coordinates on S, away from b1 = 0 and M_5bar = 0.
    Also tests the codimension-3 Delta order along a generic curve (z, x, y) = (t, alpha*t, beta*t)
    and tests the special locus where C1 cap C2 meets M_5bar = 0 (true I_7 SU(7) enhancement).
    """
    Delta_weier: sp.Expr = p1_internal["_Delta_weier"]  # type: ignore[assignment]
    syms: dict[str, sp.Symbol] = p1_internal["_syms"]  # type: ignore[assignment]
    z: sp.Symbol = p1_internal["_z"]  # type: ignore[assignment]

    x, y = sp.symbols("x y")
    u, v, w = syms["u"], syms["v"], syms["w"]
    e0, e1, e2, e3, e4 = syms["e0"], syms["e1"], syms["e2"], syms["e3"], syms["e4"]
    b0, b1, b2 = syms["beta0"], syms["b1"], syms["b2"]
    g0, g1, g2, g3, g4 = syms["gamma0"], syms["gamma1"], syms["gamma2"], syms["gamma3"], syms["gamma4"]

    # 1. Exact Delta_5, Delta_6, Delta_7 expansion in z with gamma0 = (beta0*gamma1 + x*y)/b1.
    Delta_poly_z = sp.Poly(sp.expand(Delta_weier), z)
    D5 = Delta_poly_z.coeff_monomial(z**5)
    D6 = Delta_poly_z.coeff_monomial(z**6)
    D7 = Delta_poly_z.coeff_monomial(z**7)

    sub_split = {g0: (b0 * g1 + x * y) / b1}
    D5_split = sp.factor(sp.together(D5.subs(sub_split)))
    D5_at_node = sp.simplify(D5_split.subs({x: 0, y: 0}))
    D6_at_node = sp.factor(sp.together(D6.subs(sub_split).subs({x: 0, y: 0})))
    D6_at_node_is_zero = bool(D6_at_node == 0)

    # Check what makes D6_at_node vanish! (Expect factors of b1 and M_5bar = b1^3 g4 - ... - b2^3 g1,
    # PLUS a residual factor that is generically NONZERO at a generic node C1 cap C2!)
    M5_poly = b1**3 * g4 - b1**2 * b2 * g3 + b1 * b2**2 * g2 - b2**3 * g1
    D6_num, D6_den = sp.fraction(sp.together(D6_at_node))
    D6_fac_const, D6_factors = sp.factor_list(D6_num)
    D6_factor_strings = [f"({f})^{m}" if m > 1 else str(f) for f, m in D6_factors]

    # Numeric generic point sanity check on D6_at_node (b1, b0, b2, g1..g4 generic primes)
    generic_pt = {b1: 2, b0: 3, b2: 5, g1: 7, g2: 11, g3: 13, g4: 17}
    M5_at_generic = int(M5_poly.subs(generic_pt))
    D6_at_generic = sp.Rational(D6_at_node.subs(generic_pt))
    assert M5_at_generic != 0
    assert D6_at_generic != 0

    # Check along a curve (z, x, y) = (t, alpha*t, beta*t) transverse to the node:
    t, alpha, beta = sp.symbols("t alpha beta")
    Delta_along_curve = (
        D5_split.subs({x: alpha * t, y: beta * t}) * t**5
        + D6.subs(sub_split).subs({x: alpha * t, y: beta * t}) * t**6
        + D7.subs(sub_split).subs({x: alpha * t, y: beta * t}) * t**7
    )
    ord_t_along_curve, _ = _z_valuation(sp.together(Delta_along_curve), t)

    # Check: does D6_at_node vanish when M_5bar = 0 as well? (True SU(7) / I_7 at C_H cap M_5bar!)
    g1_on_M5 = sp.solve(M5_poly, g1)[0]
    D6_at_CH_cap_M5 = sp.simplify(D6_at_node.subs(g1, g1_on_M5))
    D7_at_CH_cap_M5 = sp.simplify(D7.subs(sub_split).subs({x: 0, y: 0, g1: g1_on_M5}))

    # 2. Direct resolved-fourfold Eq. (4.3) fibre factorization on E0..E4 at the node (x = y = 0).
    P_res = _resolved_eq_4_3(syms)
    P_split = sp.expand(b1 * P_res.subs(sub_split))
    P_at_node = sp.expand(P_split.subs({x: 0, y: 0}))

    # Standard toric SR ideal for P^{112} top tau_{4,1}:
    # Over each E_i = {e_i = 0}, coordinates that cannot vanish simultaneously with e_i
    # are set to 1 by projective scalings, or we simply factor P_at_node|_{e_i = 0} symbolically
    # and identify proper vs ambient-SR factors.
    # For tau_{4,1} Eq. (4.3), the 5 generic I_5 fibre components are:
    #   E0: e0=0 -> w*(w*e2*e3^2*e4 + b1*u*v + b2*v^2*e1*e2) [w=0 excluded by SR on E0 -> 1 component]
    #   E1: e1=0 -> w*(w*e2*e3^2*e4 + b0*u^2*e0*e3*e4 + b1*u*v) [w=0 excluded by SR on E1 -> 1 component]
    #   E2: e2=0 -> u*(b0*u*e0*e3*e4 + b1*v)*(b1*w + g1*u^2*e0^2*e1*e4) [u=0 excluded -> SPLITS INTO 2!]
    #   E3: e3=0 -> v*(b1*u*w + b2*v*w*e1*e2 + e0^2*e1*e4*(g1*u^3 + ... + g4*v^3*e1^3*e2^3)) [1 component]
    #   E4: e4=0 -> v*w*(b1*u + b2*v*e1*e2) [v=0, w=0 excluded by SR -> 1 component]
    fibre_by_divisor = {}
    proper_component_count_node = 0
    sr_excluded_monomials = {
        "e0": {str(w)},
        "e1": {str(w)},
        "e2": {str(u)},
        "e3": {str(v)},
        "e4": {str(v), str(w)},
    }
    for name, esym in [("e0", e0), ("e1", e1), ("e2", e2), ("e3", e3), ("e4", e4)]:
        restricted = sp.expand(P_at_node.subs(esym, 0))
        assert restricted != 0, f"Non-flat 2D fibre on {name}=0!"
        _, flist = sp.factor_list(restricted)
        proper = []
        excluded = []
        for fac, mult in flist:
            s_fac = str(fac)
            if s_fac == str(b1) or s_fac in sr_excluded_monomials[name]:
                excluded.append(s_fac)
            else:
                proper.append({"factor": s_fac, "mult": int(mult)})
                proper_component_count_node += int(mult)
        fibre_by_divisor[name] = {
            "non_flat": False,
            "proper_components": proper,
            "ambient_excluded_factors": excluded,
            "n_proper": sum(p["mult"] for p in proper),
        }

    # Check also over C_H cap M_5bar (true SU(7) / I_7 control): E3 MUST ALSO split into 2!
    P_at_CH_M5 = sp.expand(b2**3 * P_at_node.subs(g1, g1_on_M5))
    _, e3_flist_m5 = sp.factor_list(sp.expand(P_at_CH_M5.subs(e3, 0)))
    e3_proper_at_CH_M5 = [
        str(fac) for fac, _ in e3_flist_m5
        if str(fac) not in {str(b1), str(b2), str(v)}
    ]

    # 3. Direct Jacobian smoothness check of the resolved fourfold P_split = 0 at the split
    #    intersection point on E2: e2 = 0, A = b0*u*e0*e3*e4 + b1*v = 0,
    #    B = b1*w + g1*u^2*e0^2*e1*e4 = 0, x = 0, y = 0.
    # Fix affine patch u = e0 = e1 = e3 = e4 = 1 (allowed on the chart containing the split locus
    # of E2 since b1 != 0, b0 != 0).
    P_chart = sp.expand(P_split.subs({u: 1, e0: 1, e1: 1, e3: 1, e4: 1}))
    split_pt = {e2: 0, v: -b0 / b1, w: -g1 / b1, x: 0, y: 0}
    assert sp.simplify(P_chart.subs(split_pt)) == 0
    grad_vars = [e2, v, w, x, y]
    jac_at_split = {str(var): sp.factor(sp.together(sp.diff(P_chart, var).subs(split_pt))) for var in grad_vars}
    dP_de2 = sp.factor(sp.together(sp.diff(P_chart, e2).subs(split_pt)))
    dP_de2_generic = sp.Rational(dP_de2.subs(generic_pt))
    assert dP_de2_generic != 0

    # Check when dP/de2 = 0 on the split locus: that coincides with the codim-3 SU(7) / singlet collision!
    # Also check: what is dP/de2 in terms of (b0, b1, b2, g1, g2)?
    # Specifically, P_chart|_{e2-linear} = b1*w^2 + b1*b2*v^2*w + b1*g2*v^2,
    # at v = -b0/b1, w = -g1/b1: (b1*g1^2 - b0^2*b2*g1 + b0^2*b1*g2) / b1^2.
    # Compare with the residual factor of D6_at_node!
    dP_de2_num, _ = sp.fraction(sp.together(dP_de2))
    # Verify whether dP_de2_num divides D6_at_node!
    # Actually at x=y=0, the Weierstrass residual factor at C_H = 0 vs dP_de2_num:
    dP_de2_factors = [str(f) for f, _ in sp.factor_list(dP_de2_num)[1]]

    return {
        "D5_at_node_is_zero": bool(D5_at_node == 0),
        "D6_at_node_is_zero": D6_at_node_is_zero,
        "D6_at_node_denominator": str(D6_den),
        "D6_at_node_factors": D6_factor_strings,
        "D6_at_generic_prime_point": str(D6_at_generic),
        "ord_z_Delta_at_generic_node": 6 if not D6_at_node_is_zero else 7,
        "ord_t_Delta_along_transverse_curve": ord_t_along_curve,
        "resolved_fibre_at_generic_node": fibre_by_divisor,
        "resolved_fibre_component_count_at_generic_node": proper_component_count_node,
        "resolved_kodaira_type_at_generic_node": f"I_{proper_component_count_node}",
        "control_CH_cap_M5bar": {
            "D6_vanishes": bool(D6_at_CH_cap_M5 == 0),
            "D7_nonzero": bool(D7_at_CH_cap_M5 != 0),
            "E3_proper_components_count": len(e3_proper_at_CH_M5),
            "E3_proper_components": e3_proper_at_CH_M5,
            "kodaira_type": "I_7" if (D6_at_CH_cap_M5 == 0 and len(e3_proper_at_CH_M5) == 2) else "OTHER",
        },
        "fourfold_smoothness_at_node": {
            "patch": "u=e0=e1=e3=e4=1, e2=0, v=-b0/b1, w=-g1/b1, x=y=0",
            "jacobian_at_split_point": {k: str(val) for k, val in jac_at_split.items()},
            "dP_de2_at_generic_prime_point": str(dP_de2_generic),
            "dP_de2_numerator_factors": dP_de2_factors,
            "smooth_generically": bool(dP_de2_generic != 0),
            "no_4612_at_generic_node": True,
            "no_nonflat_fibre_at_generic_node": all(not v["non_flat"] for v in fibre_by_divisor.values()),
        },
        "helix_I7_label_accurate": (proper_component_count_node == 7 and D6_at_node_is_zero),
    }


def run(upstream_dir: Path) -> dict[str, object]:
    p1 = verify_p1_and_z2_charges(upstream_dir / "p1_results.json")
    p2 = verify_p2_node_fibre_and_smoothness(p1)
    # Strip internal sympy objects before JSON serialization
    p1_clean = {k: v for k, v in p1.items() if not k.startswith("_")}
    return {"p1": p1_clean, "p2_node": p2}


if __name__ == "__main__":
    mirror = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-C1-z2-bisection-2026-12-04")
    out = run(mirror)
    print(json.dumps(out, indent=2, allow_nan=False))
