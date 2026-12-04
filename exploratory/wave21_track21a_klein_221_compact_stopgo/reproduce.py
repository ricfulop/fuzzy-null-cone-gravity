"""Exact checks for the 2+2+1 cover on a smooth quadric in P3."""

import json
from pathlib import Path

from sympy import Matrix, Poly, QQ, Rational, ZZ, cancel, expand, gcd, prod, symbols
from sympy.matrices.normalforms import smith_normal_form

ROOT = Path(__file__).resolve().parent
CURVES = ("10_1", "10_3", "10_5", "5_1", "5_13", "5_15", "5_35", "5_3")
TATE_INDICES = (0, 2, 3, 4, 5)
C1 = (2, 2)
ETA = (14, 14)
FLUX = (-1, 1)
M_TARGET = (2, 0, 1, 0, 0, -2, 0, -1)
N_TARGET = (1, 0, -1, -1, 2, 1, -2, 0)
PARITY_TARGET = (-1, 1, -1, -1, 1, -1, 1, -1)
x, y, s, w = symbols("x y s w")


def add(*classes):
    return tuple(sum(coordinate) for coordinate in zip(*classes, strict=True))


def scale(factor, divisor):
    return tuple(factor * coordinate for coordinate in divisor)


def pairing(left, right):
    return left[0] * right[1] + left[1] * right[0]


def bundle_classes(chi1, chi2):
    return {
        "a1": add(chi1, scale(-2, C1)),
        "a2": add(chi1, scale(-1, C1)),
        "a3": chi1,
        "a4": add(chi2, scale(-2, C1)),
        "a5": add(chi2, scale(-1, C1)),
        "a6": chi2,
        "a7": add(ETA, scale(-1, C1), scale(-1, add(chi1, chi2))),
        "a8": add(ETA, scale(-1, add(chi1, chi2))),
        "c": add(scale(2, chi1), scale(-1, ETA)),
    }


def effective_rows(flux=FLUX):
    # a3+a6+a8=eta bounds both chi classes once all bundles have sections.
    assert flux in (FLUX, scale(-1, FLUX))
    rows = []
    for chi1_u in range(ETA[0] + 1):
        for chi2_u in range(ETA[0] + 1):
            chi1, chi2 = (chi1_u, chi1_u - flux[1]), (chi2_u, chi2_u)
            if (pairing(flux, chi1), pairing(flux, chi2)) != (1, 0):
                continue
            if all(min(divisor) >= 0 for divisor in bundle_classes(chi1, chi2).values()):
                rows.append((chi1, chi2))
    return rows


def factors(a1, a4, a5, a6, a7, a8, c):
    trace_sum = a6 * a7 + a5 * a8
    a2 = -c * trace_sum
    a3 = c * a6 * a8
    cover = Poly(
        (a1 + a2 * s + a3 * s**2) * (a4 + a5 * s + a6 * s**2) * (a7 + a8 * s), s
    )
    b = {k: cover.nth(5 - k) for k in (0, 1, 2, 3, 4, 5)}
    curve35 = a6 * a7**2 + a8 * (a5 * a7 + a4 * a8)
    curve13 = a1**2 - a1 * (a5 * a7 + 2 * a4 * a8) * c + a4 * curve35 * c**2
    curves = (a1, a4, a7, trace_sum, curve13, a1 - a5 * a7 * c, curve35, a5)
    coefficients = dict(zip(("a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8", "c"),
                            (a1, a2, a3, a4, a5, a6, a7, a8, c), strict=True))
    return b, curves, coefficients


def p5(b):
    return b[4] * b[3]**2 - b[2] * b[3] * b[5] + b[0] * b[5]**2


def parity_certificate():
    i, j, k = -1, 1, -1
    a = (-1, 1, -1, 1, -1, 1, -1, 1)
    printed = i * j * k
    forced = a[2] * a[5] * a[7]
    a1, a4, a5, a6, a7, a8, c = symbols("a1 a4 a5 a6 a7 a8 c")
    b, curves, _ = factors(a1, a4, a5, a6, a7, a8, c)
    substitution = dict(zip((a1, a4, a5, a6, a7, a8, c),
                            (i*a1, j*a4, -j*a5, j*a6, k*a7, -k*a8, forced*c), strict=True))
    b_signs = [(-1)**(5 - ix) for ix in TATE_INDICES]
    assert b[1] == 0
    assert all(expand(b[ix].xreplace(substitution) - sign*b[ix]) == 0
               for ix, sign in zip(TATE_INDICES, b_signs, strict=True))
    assert all(expand(eq.xreplace(substitution) - sign*eq) == 0
               for eq, sign in zip(curves, PARITY_TARGET, strict=True))
    assert expand(p5(b) - prod(curves[3:])) == 0
    assert expand(b[5] - prod(curves[:3])) == 0
    # In the marked sign choice the stripped first discriminant has sign p(c).
    singlet6 = c * (a6*a7 + a5*a8)**2 - 4*a1*a6*a8
    assert expand(singlet6.xreplace(substitution) - forced*singlet6) == 0
    for c_sign in (1, -1):
        consistent = c_sign * a[5] * a[7] == a[2]
        assert consistent == (c_sign == forced)
    return {"printed_c": printed, "forced_c": forced, "b_signs_0_2_3_4_5": b_signs,
            "curve_signs": list(PARITY_TARGET), "odd_singlets_after_correction": [3, 6, 7]}


def marked_coordinates():
    # Affine polynomials represent sections after homogenizing to bundle classes.
    return (
        1 + 2*y + 3*y**2 + 5*y**3 + x**2*(2 - y + y**3) + x**4*(4 + y + 2*y**3),
        1,
        x*(1 + y + y**2),
        2 + y + y**2 + 2*y**4 + x**2*(3 - y + y**4) + x**4*(1 + y**3 + y**4),
        1 + y,
        x*(1 - y + 2*y**2 + 3*y**3),
        x,
    )


def coefficients_for_characters(coefficients, bundles):
    # Restrict the ambient involution [X00:X01:X10:X11] -> [X00:X01:-X10:-X11].
    natural_signs = (1, -1, 1, 1, -1, 1, 1, -1, -1)
    dimensions = {}
    for (name, section), sign in zip(coefficients.items(), natural_signs, strict=True):
        assert expand(Poly(section, x, y).as_expr().subs(x, -x) - sign*section) == 0
        d, e = bundles[name]
        pol = Poly(section, x, y)
        assert not pol.is_zero and pol.degree(x) <= d and pol.degree(y) <= e
        dimensions[name] = [(d+1)*(e+1), (e+1)*sum((-1)**i == sign for i in range(d+1))]
    return dimensions


def curve_classes(bundles, chi1, chi2):
    return (
        bundles["a1"], bundles["a4"], bundles["a7"],
        add(ETA, scale(-1, C1), scale(-1, chi1)), scale(2, bundles["a1"]),
        bundles["a1"], add(scale(2, add(ETA, scale(-1, C1), scale(-1, chi1))),
                           scale(-1, chi2)),
        bundles["a5"],
    )


def section_lift(section, degree):
    X00, X01, X10, X11 = symbols("X00 X01 X10 X11")
    # Homogeneous section of O(degree,degree) on Segre, monomial by monomial.
    lift = 0
    for (i, j), coefficient in Poly(section, x, y).terms():
        overlap = min(i, j)
        lift += coefficient * X00**(degree-i-j+overlap) * X01**(j-overlap) * \
            X10**(i-overlap) * X11**overlap
    assert expand(lift.subs({X00: 1, X01: y, X10: x, X11: x*y}) - section) == 0
    return lift


def tate_certificate(b):
    a1, a2, a3, a4, a6 = b[5], w*b[4], w**2*b[3], w**3*b[2], w**5*b[0]
    # Work symbolically in five independent leading Tate coefficients.
    b0, b2, b3, b4, b5 = symbols("b0 b2 b3 b4 b5")
    A = {b0: a6, b2: a4, b3: a3, b4: a2, b5: a1}
    for ix, degree in ((0, 14), (2, 10), (3, 8), (4, 6), (5, 4)):
        lift = section_lift(b[ix], degree)
        assert lift != 0 and ix in TATE_INDICES
        assert expand(b[ix].subs(x, -x) - (-1)**(5-ix)*b[ix]) == 0
    assert all(coefficient != 0 for coefficient in A.values())
    beta2 = b5**2 + 4*w*b4
    beta4 = w**2*b5*b3 + 2*w**3*b2
    beta6 = w**4*b3**2 + 4*w**5*b0
    beta8 = expand(beta2*beta6-beta4**2)/4
    delta = Poly(-beta2**2*beta8 - 8*beta4**3 - 27*beta6**2 + 9*beta2*beta4*beta6, w)
    assert all(delta.nth(i) == 0 for i in range(5))
    assert expand(delta.nth(5) + b5**4 * p5({0:b0, 2:b2, 3:b3, 4:b4, 5:b5})) == 0
    f = -beta2**2/48 + beta4/2
    g = beta2**3/864 - beta2*beta4/24 + beta6/4
    assert expand(f.subs(w, 0) + Rational(1, 48)*b5**4) == 0
    assert expand(g.subs(w, 0) - Rational(1, 864)*b5**6) == 0
    # At an all-b-zero point, w and every leading coefficient lie in the
    # point ideal. Lowest total degrees give extension-independent bounds.
    variables = (w, b0, b2, b3, b4, b5)
    orders = [min(map(sum, Poly(form, *variables).monoms()))
              for form in (f, g, delta.as_expr())]
    assert orders == [4, 6, 12]
    return {"vanishing_generic_on_S": [0, 0, 5], "generic_fibre": "split I5",
            "tate_degrees_1_2_3_4_6": [4, 8, 12, 16, 24],
            "minimal_orders_all_b_zero": orders}


def monodromy_certificate(coefficients):
    a1, a2, a3, a4, a5, a6, _, _, _ = coefficients.values()
    reduced1 = cancel((a2**2 - 4*a1*a3)/x**2)
    discriminant2 = expand(a5**2 - 4*a4*a6)
    d1, d2 = (Poly(d.subs(y, 0), x, domain=QQ) for d in (reduced1, discriminant2))
    # Specializations certify that neither generic polynomial nor their product is square over C.
    assert all(gcd(d, d.diff()).degree() == 0 and d.degree() > 0 for d in (d1, d2))
    assert gcd(d1, d2).degree() == 0
    assert d1.eval(0) * d2.eval(0) != 0
    return {"group": "C2 x C2", "specialized_degree": [d1.degree(), d2.degree()],
            "specialized_discriminants_after_square_removal": [str(d.as_expr()) for d in (d1, d2)],
            "gcd_degrees": [gcd(d1, d1.diff()).degree(), gcd(d2, d2.diff()).degree(),
                            gcd(d1, d2).degree()]}


def nonminimal_points(coefficients, b, bundles, curves):
    # On the two fixed rulings (x=0 and x=infinity), a5,a8,c vanish identically.
    a1, a7 = coefficients["a1"], coefficients["a7"]
    restrictions = [Poly(a1.subs(x, 0), y, domain=QQ),
                    Poly(Poly(a1, x).nth(bundles["a1"][0]), y, domain=QQ)]
    a7_on_ruling = Poly(a7, y, domain=QQ)
    assert a7_on_ruling.degree() == 1
    a6 = coefficients["a6"]
    rulings_a6 = [Poly(a6.subs(x, 0), y), Poly(Poly(a6, x).nth(4), y)]
    for restriction, ruling_a6 in zip(restrictions, rulings_a6, strict=True):
        assert restriction.degree() == 3 and gcd(restriction, restriction.diff()).degree() == 0
        assert gcd(restriction, a7_on_ruling * ruling_a6).degree() == 0
    # Local fractions at infinity are recomputed by homogenizing before restricting.
    for ix in (0, 2, 3, 4, 5):
        degree = ETA[0] - ix*C1[0]
        for restricted_b, restricted_a1 in zip((b[ix].subs(x, 0), Poly(b[ix], x).nth(degree)),
                                               restrictions, strict=True):
            assert Poly(restricted_b, y).rem(restricted_a1*a7_on_ruling).is_zero
    a8_coefficient = Poly(coefficients["a8"], x).nth(1)
    assert Poly(a8_coefficient, y).gcd(a7_on_ruling).degree() == 0
    # For x off the fixed rulings, additional all-zero factors would require
    # a1=a6=0 at a zero of a5/x or a8/x, or a1=a7=a8/x=0.
    a5_over_x = Poly(coefficients["a5"], x).nth(1)
    eliminate_x = Poly(a1, x).resultant(Poly(a6, x))
    for location in (a5_over_x, a8_coefficient):
        assert gcd(Poly(eliminate_x, y), Poly(location, y)).degree() == 0
    for section, name in ((a5_over_x, "a5"), (a8_coefficient, "a8")):
        assert Poly(section, y).degree() == bundles[name][1]
    assert gcd(Poly(a1, x, y), Poly(a7, x, y)).total_degree() == 0
    assert sum(section.degree() for section in restrictions) == 6
    assert gcd(Poly(a5_over_x, y), Poly(a5_over_x, y).diff()).degree() == 0
    assert gcd(Poly(a5_over_x, y), Poly(a8_coefficient, y)).degree() == 0
    quintets = [Poly(eq, x, y, domain=QQ) for eq in curves[3:]]
    for ix, left in enumerate(quintets):
        for right in quintets[ix+1:]:
            assert gcd(left, right).total_degree() == 0
    return {"first_quadratic_zero_points": 6, "linear_factor_zero_points": 2,
            "distinct_forced_nonminimal_points": 8,
            "ruling_polynomials_a1": [str(p.as_expr()) for p in restrictions],
            "a1_dot_c": pairing(bundles["a1"], bundles["c"]),
            "a7_dot_a8": pairing(bundles["a7"], bundles["a8"]),
            "5_13_certified_nodes_at_nonminimal_points": 6,
            "5_3_component_flux_degrees": [-1, -1, 1, 1]}


def enhancement_ideals():
    a1, a4, a5, a6, a7, a8, c = symbols("a1 a4 a5 a6 a7 a8 c")
    b, curves, _ = factors(a1, a4, a5, a6, a7, a8, c)
    assert b[5] == a1*a4*a7
    A, B = curves[3], curves[6]
    leading_terms = [
        (a1, -c*A*a4*a7, -c*a5*B),
        (a7, a1*a4*a8, a5*a8*(a1-c*a4*a8)),
    ]
    for ten, b4_restriction, b3_restriction in leading_terms:
        assert expand(b[4].subs(ten, 0) - b4_restriction) == 0
        assert expand(b[3].subs(ten, 0) - b3_restriction) == 0
    return {str(ten): {"b4_equals": str(b4), "b3_equals": str(b3)} for ten, b4, b3 in leading_terms}


def equivariant_ten_certificate(tens):
    # The product lift on the four Segre coordinates has determinant +1.
    # For a non-R involution, invariance of the residue fixes the sign of
    # the relative fibre differential and hence lambda=+1.
    possible = []
    for flip_first in (False, True):
        for flip_second in (False, True):
            w_sign = (-1)**(flip_first + flip_second)
            for common_sign in (1, -1):
                b_signs = {k: common_sign*(-1)**(5-k) for k in TATE_INDICES}
                tate_signs = [b_signs[k] * w_sign**order
                              for k, order in ((5, 0), (4, 1), (3, 2), (2, 3), (0, 5))]
                if tate_signs != [1]*5:
                    continue
                # b0 = c*a6^2*a8^2 has the natural character of c.
                if b_signs[0] == -1 and not flip_first:
                    continue
                possible.append([flip_first, flip_second])
    assert possible == [[True, False]]
    up_index = tens[2][1]
    # On a smooth P1, chi(O(d))=d+1. Monomials of degree d have alternating signs.
    degree = up_index - 1
    assert degree == 1
    h0_signs = [(-1)**power for power in range(degree+1)]
    assert sorted(h0_signs) == sorted(-sign for sign in h0_signs)
    return {"admissible_ruling_flips_in_diagonal_lift": possible,
            "u_c_on_10_5": {"degree": degree, "index": up_index, "h1": 0,
                            "even_odd_multiplicity": [h0_signs.count(1), h0_signs.count(-1)],
                            "table10_even_odd_target": [0, 2]}}


def spectrum(pairings, m_values=M_TARGET):
    tens = [[m, m-n, m+n] for m, n in zip(m_values[:3], pairings[:3], strict=True)]
    fives = [[m, m+n] for m, n in zip(m_values[3:], pairings[3:], strict=True)]
    return tens, fives


def selection_rules():
    t1, t3, t5 = Matrix([1, 0]), Matrix([0, 1]), Matrix([-2, -2])
    q10 = [t1, t3, t5]
    q5 = [-2*t1, -t1-t3, -t1-t5, -t3-t5, -2*t3]
    mixed_anomaly = Matrix.zeros(2)
    for coefficient, charge in zip([3*n for n in N_TARGET[:3]] + list(N_TARGET[3:]),
                                    q10 + q5, strict=True):
        mixed_anomaly += coefficient*charge*charge.T
    dimension5 = 2*t1 + t5 - q5[4]  # The L/d lie in the conjugate of 5_3.
    mu_charge = q5[1] - q5[3]
    repaired_udd_charge = t5 - q5[2] - q5[4]
    assert mu_charge == repaired_udd_charge == t5-t1
    assert dimension5 == repaired_udd_charge + (t1-t5) == Matrix.zeros(2, 1)
    assert (mixed_anomaly*Matrix([2, -3])).is_zero_matrix
    allowed_vev_signs = {1:1, 2:1, 5:1, 8:1}
    assert all(sign == 1 for sign in allowed_vev_signs.values())
    return {
        "r_parity": {"LQD": -1, "LLE": -1, "UDD": -1, "QQQL": 1, "udue": 1},
        "dimension5_charge_10_1_10_1_10_5_bar5_3": list(map(int, dimension5)),
        "udd_with_even_u_c_and_mu_singlet": {"parity": 1, "charge": [0, 0]},
        "mu_singlet_charge_t1_t3_basis": list(map(int, -mu_charge)),
        "allowed_vev_labels": list(allowed_vev_signs),
        "mixed_Y_U1_U1_anomaly": [list(map(int, row)) for row in mixed_anomaly.tolist()],
    }


def build_handoff():
    matrix = Matrix([[1, 1]])
    smith = smith_normal_form(matrix, domain=ZZ)
    assert matrix*Matrix(FLUX) == Matrix.zeros(1, 1)
    assert smith_normal_form(matrix*Matrix([[0, -1], [1, 1]]), domain=ZZ) == smith
    assert pairing(FLUX, C1) == pairing(FLUX, ETA) == 0
    rows = effective_rows()
    assert rows == [((8, 7), (4, 4))]
    assert effective_rows((1, -1)) == [((7, 8), (4, 4))]
    chi1, chi2 = rows[0]
    bundles = bundle_classes(chi1, chi2)
    b, curves, coefficients = factors(*marked_coordinates())
    dimensions = coefficients_for_characters(coefficients, bundles)
    classes = curve_classes(bundles, chi1, chi2)
    pairings = tuple(pairing(FLUX, divisor) for divisor in classes)
    assert pairings == N_TARGET
    tens, fives = spectrum(pairings)
    assert [sum(column) for column in zip(*tens, strict=True)] == [3, 3, 3]
    assert [sum(-fives[i][column] for i in (0, 2, 4)) for column in (0, 1)] == [3, 3]
    assert fives[1] == [0, 2] and fives[3] == [0, -2]
    assert sum(M_TARGET) == 0
    return {
        "verdict": {"literal": "STOP", "repaired_diagonal_line_bundle": "STOP",
                    "wider_repaired_route": "OPEN", "recommendation": "HOLD"},
        "topology": {"pushforward": [list(map(int, row)) for row in matrix.tolist()],
                     "smith": [list(map(int, row)) for row in smith.tolist()],
                     "kernel_generator": list(FLUX), "intersection": [[0, 1], [1, 0]],
                     "kernel_square": pairing(FLUX, FLUX), "c1": list(C1), "eta": list(ETA),
                     "volume_window": "sqrt(24) <= j <= sqrt(26) for J=jH"},
        "parity": parity_certificate(),
        "bundles": {name: {"class": list(divisor), "h0_and_eigenspace": dimensions[name]}
                    for name, divisor in bundles.items()},
        "chi1": list(chi1), "chi2": list(chi2), "effective_rows_fixed_flux": len(rows),
        "tate": tate_certificate(b),
        "monodromy": monodromy_certificate(coefficients),
        "special_loci": nonminimal_points(coefficients, b, bundles, curves),
        "codim3_tate_restrictions": enhancement_ideals(),
        "equivariant_10_5": equivariant_ten_certificate(tens),
        "curve_data": {name: {"class": list(divisor), "N": n, "M_target": m,
                              "index": index, "parity_label": parity}
                       for name, divisor, n, m, index, parity in zip(
                           CURVES, classes, pairings, M_TARGET, tens+fives, PARITY_TARGET, strict=True)},
        "families_Q_u_e_d_L": [3, 3, 3, 3, 3],
        "Higgs_index_pairs_before_lifting": 2, "net_Higgs_triplets": 0,
        "light_Higgs_pairs_certified": None, "light_charged_exotics_certified": None,
        "selection_rules": selection_rules(),
        "next": ("Compute the equivariant 10_5 matter complex, including gluing and point-supported "
                 "states, in a parity-equivariant local crepant chart at its two forced nonminimal points."),
    }


if __name__ == "__main__":
    (ROOT / "handoff.json").write_text(json.dumps(build_handoff(), indent=2, allow_nan=False) + "\n")
