"""Probe 1 (gate integrity) and S02: exact checks of the post-freeze transcription amendments
D06, D07, D11 against the rendered hep-th/0410055v2 Eqs. (106), (107), (110), (111), and an
independent fixed-point-freeness check of the Z3 x Z3 action on the fibre product.

Independent implementation (not the audited geometry.py).  Exact arithmetic over Q(sqrt(-3)).
"""
from itertools import product

import sympy as sp

I, s3 = sp.I, sp.sqrt(3)
w = sp.Rational(-1, 2) + s3 * I / 2          # omega = exp(2 pi i / 3)
K = sp.QQ.algebraic_field(s3 * I)
x, y, z, t, s = sp.symbols("x y z t s")


def red(e):
    return sp.expand(sp.simplify(sp.expand(e)))


def is_zero(e):
    return sp.simplify(sp.expand(e)) == 0


# ---------------------------------------------------------------- D06 / Eq. (107)
def section_check():
    """xi(t) = [ (sqrt3/6) i (4 r t + 1/r) : (i/sqrt3)(1 + t^3/48) : 1 ] on (106)."""
    weier = lambda X, Y: Y**2 - (X**3 + t * X + 1 - t**3 / 24 - t**6 / 6912)
    r0 = sp.Symbol("r")
    X = s3 / 6 * I * (4 * r0 * t + 1 / r0)
    Y = I / s3 * (1 + t**3 / 48)
    resid = sp.expand(weier(X, Y) * r0**3)
    # Reduce with r^3 = sqrt(3) i / 96 (the rendered value); the identity must hold for all
    # three cube roots, i.e. modulo r^3 - sqrt3 i/96 as a polynomial in r.
    rem = sp.rem(sp.Poly(resid, r0), sp.Poly(r0**3 - s3 * I / 96, r0))
    printed_ok = all(is_zero(c) for c in sp.Poly(rem.as_expr(), r0, t).coeffs())
    # The frozen design.md transcription: r^3 = 96 sqrt3 i, xi = (2t + 1/24, i(1+t^3/48)/sqrt3).
    design_resid = sp.expand(weier(2 * t + sp.Rational(1, 24), Y))
    design_ok = is_zero(design_resid)
    rem_design = sp.rem(sp.Poly(resid, r0), sp.Poly(r0**3 - 96 * s3 * I, r0))
    design_r_ok = all(is_zero(c) for c in sp.Poly(rem_design.as_expr(), r0, t).coeffs())
    # D06's derived form: xi_x = a t + b with b^3 = -4/3, a = -1/(3b).
    bb = sp.Symbol("b")
    X2 = -t / (3 * bb) + bb
    resid2 = sp.expand(weier(X2, Y) * bb**3)
    rem2 = sp.rem(sp.Poly(resid2, bb), sp.Poly(bb**3 + sp.Rational(4, 3), bb))
    d06_ok = all(is_zero(c) for c in sp.Poly(rem2.as_expr(), bb, t).coeffs())
    return {"printed_r3_sqrt3i_over_96_section": printed_ok,
            "design_md_xi_2t_plus_1_24_section": design_ok,
            "design_md_r3_96sqrt3i_section": design_r_ok,
            "D06_linear_form_b3_minus4_3_section": d06_ok}


# ---------------------------------------------------------------- D07 / Eq. (111), D11 / Eq. (110)
f = x**2 * y + w * y**2 * z + w**2 * z**2 * x
g = x**3 + y**3 + z**3 + 6 * x * y * z
F_PREF = sp.root(2, 3)
G_PREF = -(3 + I * s3) / 36
P = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])        # [x:y:z] -> [y:z:x]
D = sp.diag(1, w, w**2)


def multipliers(M):
    """Return (lam_f, lam_g) with f(Mv) = lam_f f(v), g(Mv) = lam_g g(v), or None."""
    v = sp.Matrix([x, y, z])
    sub = dict(zip((x, y, z), list(M * v)))
    fM, gM = red(f.subs(sub, simultaneous=True)), red(g.subs(sub, simultaneous=True))
    out = []
    for poly, image in ((f, fM), (g, gM)):
        ratio = None
        for mono, coeff in sp.Poly(poly, x, y, z).terms():
            c2 = sp.Poly(image, x, y, z).coeff_monomial(mono)
            ratio = sp.nsimplify(sp.simplify(c2 / coeff)) if ratio is None else ratio
        if not is_zero(image - ratio * poly):
            return None
        out.append(sp.simplify(ratio))
    return tuple(out)


def eq111_check():
    lam_f, lam_g = multipliers(P)
    # A point (v, [mu:nu]) of B: mu F + nu G = 0.  Image under the literal (111): (Pv, [mu: w nu]).
    # It lies on B iff mu lam_f F(v) + w nu lam_g G(v) = 0 whenever mu F + nu G = 0, i.e. iff
    # lam_f == w * lam_g.
    literal_ok = is_zero(lam_f - w * lam_g)
    corrected_ok = is_zero(lam_f - w**2 * lam_g)
    inverse_perm = multipliers(P.inv())
    inverse_with_w_ok = is_zero(inverse_perm[0] - w * inverse_perm[1])
    return {"F_of_Pv_over_F": str(sp.nsimplify(lam_f)), "G_invariant": is_zero(lam_g - 1),
            "literal_eq111_preserves_B": literal_ok, "omega_squared_base_factor_preserves_B": corrected_ok,
            "inverse_permutation_with_omega_preserves_B": inverse_with_w_ok}


def critical_values():
    """Critical values of the pencil f + s g in all three affine charts, then t^3 = s^3 / a^3
    with a = G_PREF / F_PREF (the rendered Eq. 110 prefactors)."""
    pencil = f + s * g
    crit = set()
    for chart in (x, y, z):
        eqs = [sp.diff(pencil, v).subs(chart, 1) for v in (x, y, z)]
        others = [v for v in (x, y, z) if v != chart]
        G = sp.groebner(eqs, *others, s, order="lex", extension=True)
        elim = [p for p in G.exprs if p.free_symbols <= {s}]
        assert len(elim) == 1
        crit.add(sp.Poly(elim[0], s))
    polys = list(crit)
    common = polys[0]
    for p in polys[1:]:
        common = sp.Poly(sp.lcm(common.as_expr(), p.as_expr()), s)
    sqf = sp.Poly(sp.sqf_part(common.as_expr()), s).monic()
    a3 = sp.simplify((G_PREF / F_PREF) ** 3)
    # In u = t^3:  s^3 = a3 * u.
    coeffs = sqf.all_coeffs()
    assert sqf.degree() == 6 and all(is_zero(c) for c in (coeffs[1], coeffs[2], coeffs[4], coeffs[5]))
    u = sp.Symbol("u")
    quad = sp.expand(coeffs[0] * (a3 * u) ** 2 + coeffs[3] * a3 * u + coeffs[6])
    roots = sorted(sp.Rational(sp.nsimplify(sp.simplify(r))) for r in sp.solve(quad, u))
    # Weierstrass (106): Delta = 27 [1 + t^3/48]^3 [1 + t^3/432] at gamma = -1/48 (Eq. 101).
    gamma = sp.Rational(-1, 48)
    weier_roots = sorted([-1 / (gamma + sp.Rational(1, 24)), -1 / (gamma + sp.Rational(5, 216))])
    return {"critical_poly_s": str(sqf.as_expr()), "a_cubed": str(a3),
            "a_sixth": str(sp.nsimplify(sp.simplify(a3**2))),
            "t_cubed_critical_values": [str(r) for r in roots],
            "weierstrass_eq101_t_cubed": [str(r) for r in weier_roots],
            "match": roots == weier_roots}


# ---------------------------------------------------------------- S02: freeness, independent
def eigenlines(M):
    lines = []
    for ev in (1, w, w**2):
        ns = (M - ev * sp.eye(3)).applyfunc(red).nullspace(simplify=True)
        for vec in ns:
            lines.append([red(c) for c in vec])
    return lines


def fixed_base_values(M, base_mult):
    """Fixed points on B = {f + s g = 0} of (M, s -> base_mult * s).  Returns list of base values
    ('0', 'inf' or an exact s); raises on fixed curves."""
    vals = []
    lines = eigenlines(M)
    assert len(lines) == 3, "degenerate eigenspace"
    for v in lines:
        fv, gv = red(f.subs(dict(zip((x, y, z), v)))), red(g.subs(dict(zip((x, y, z), v))))
        assert not (is_zero(fv) and is_zero(gv)), "eigenline is a base point: fixed exceptional curve"
        if is_zero(base_mult - 1):
            vals.append("inf" if is_zero(gv) else ("0" if is_zero(fv) else red(-fv / gv)))
        else:
            if is_zero(fv):
                vals.append("0")
            if is_zero(gv):
                vals.append("inf")
    return vals


def freeness(invert_fibrewise_on_B2=True):
    B = D * P
    a6 = sp.Rational(-3, 3888**2)  # (G_PREF/F_PREF)^6
    report = {}
    for a, b in product(range(3), repeat=2):
        if (a, b) == (0, 0):
            continue
        M1 = P**a * B**b
        lam1 = multipliers(M1)
        mult1 = sp.simplify(lam1[0] / lam1[1])
        M2 = P**(-a) * (B**(-b) if invert_fibrewise_on_B2 else B**b)
        lam2 = multipliers(M2)
        mult2 = sp.simplify(lam2[0] / lam2[1])
        assert is_zero(mult1 * mult2 - 1), "B2 action must cover the same base map (s2 = a^2/s1)"
        v1, v2 = fixed_base_values(M1, mult1), fixed_base_values(M2, mult2)
        clashes = 0
        for p1, p2 in product(v1, v2):
            if p1 in ("0", "inf") or p2 in ("0", "inf"):
                clashes += int({p1, p2} == {"0", "inf"})
            elif is_zero((p1 * p2) ** 3 - a6):
                clashes += 1
        report[f"{a}{b}"] = {"fixed_B1": len(v1), "fixed_B2": len(v2), "compatible_pairs": clashes}
    return report


def base_points():
    G = sp.groebner([f.subs(z, 1), g.subs(z, 1)], x, y, order="lex", extension=True)
    last = [p for p in G.exprs if p.free_symbols <= {y}][0]
    deg = sp.Poly(last, y).degree()
    sqf = sp.Poly(sp.sqf_part(last), y).degree()
    at_infinity = sp.groebner([f.subs(z, 0).subs(x, 1), g.subs(z, 0).subs(x, 1)], y, extension=True)
    return {"chart_z1_eliminant_degree": deg, "squarefree_degree": sqf,
            "points_at_z0": 0 if list(at_infinity.exprs) == [1] else None}


def run():
    fr = freeness(True)
    fr_alt = freeness(False)
    lefschetz_trace = {k: v["fixed_B1"] - 2 for k, v in fr.items()}
    inv_rank = (10 + sum(lefschetz_trace.values())) // 9
    return {
        "eq107_D06": section_check(),
        "eq111_D07": eq111_check(),
        "eq110_D11_critical_values": critical_values(),
        "base_points": base_points(),
        "freeness_D08_action": fr,
        "freeness_without_fibrewise_inversion": fr_alt,
        "free_D08": all(v["compatible_pairs"] == 0 for v in fr.values()),
        "free_alt": all(v["compatible_pairs"] == 0 for v in fr_alt.values()),
        "surface_H2_traces": lefschetz_trace,
        "invariant_rank_H2_surface": inv_rank,
        "h11_cover": 2 * 10 - 1, "h11_quotient": 2 * inv_rank - 1,
        "h21_quotient": 2 * inv_rank - 1,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
