"""Reconstruct vertical intersection data of the two genus-one tops."""

from itertools import combinations, combinations_with_replacement
from math import lcm

from sympy import Matrix, Poly, Rational, factorint, symbols
from sympy.matrices.normalforms import hermite_normal_form

# 1807.01320, Tables 3.2 and 4.3. Last column is a comparison target.
PUBLISHED = {
    31: [
        ((1, 3, 7, 3), "0 7/4 -3/4 -2 3/4 -3/2", 33),
        ((3, 1, 5, 1), "0 -5/12 -1/12 -2/3 1/12 -1/2", 43),
        ((1, 2, 5, 3), "7/48 1/6 -1/48 -5/6 1/48 5/24", 38),
        ((2, 1, 5, 2), "1/12 7/24 -1/48 -5/6 1/48 5/24", 44),
        ((3, 1, 5, 2), "7/96 7/16 -1/32 -5/6 1/32 5/16", 39),
    ],
    32: [
        ((1, 3, 7, 4), "0 -7/4 3/4 2 3/4 -3/2", 33),
        ((3, 1, 5, 4), "0 -5/12 1/12 2/3 1/12 -1/2", 43),
        ((1, 2, 5, 4), "7/48 -1/6 1/48 -11/16 1/48 -1/12", 38),
        ((2, 1, 5, 4), "1/12 -7/24 1/48 3/4 1/48 -1/8", 44),
        ((3, 1, 5, 3), "7/96 -7/16 1/32 -73/96 1/32 -1/8", 39),
    ],
}
H, x, y, E, F, T = GENERATORS = symbols("H x y E1 F1 F2")
K = 4 * H


def monomials(degree):
    return tuple(
        tuple(index.count(k) for k in range(len(GENERATORS)))
        for index in combinations_with_replacement(range(len(GENERATORS)), degree)
    )


def poly(expression):
    return Poly(expression, *GENERATORS, domain="QQ")


def ambient(top, classes):
    """Degree-five functional, with normalization inherited from P1 × P1."""
    W, U, S, V = [k * H for k in classes]
    e, f = W - E, U - F - T
    t = x - E + (T if top == 32 else -T) + K - V
    s = y + F + T + K - S
    if top == 31:
        forbidden = (x*t, x*E, x*T, y*s, y*f, t*e, e*T, t*F, s*F, s*T)
    else:
        forbidden = (x*t, x*E, x*F, y*s, y*f, t*e, t*T, s*T, E*T, s*F)
    rays = (x, y, t, s, e, E, f, F, T)
    pairs = [poly(product) for product in forbidden]
    basis = monomials(5)
    relations = []
    for expression, degree in [(p, 2) for p in forbidden] + [(H**4, 4)]:
        for exponents in monomials(5 - degree):
            polynomial = poly(expression).mul(Poly.from_dict({exponents: 1}, GENERATORS))
            coefficients = polynomial.as_dict()
            relations.append([coefficients.get(m, 0) for m in basis])
    rhs = [0] * len(relations)
    # Every maximal cone over a base stratum is unimodular. A squarefree
    # product on that cone maps with local degree one to the stratum.
    for degree in range(2, 5):
        for indices in combinations(range(9), degree):
            has_w2 = any(i in (4, 5) for i in indices)
            has_w3 = any(i in (6, 7, 8) for i in indices)
            if degree != 2 + has_w2 + has_w3:
                continue
            if any(poly(rays[i]*rays[j]) in pairs for i, j in combinations(indices, 2)):
                continue
            polynomial = poly(H ** (5-degree))
            for i in indices:
                polynomial *= poly(rays[i])
            coefficients = polynomial.as_dict()
            relations.append([coefficients.get(m, 0) for m in basis])
            rhs.append((classes[0] if has_w2 else 1) * (classes[1] if has_w3 else 1))
    solution, parameters = Matrix(relations).gauss_jordan_solve(Matrix(rhs))
    if parameters.rows:
        raise ValueError(f"Unfixed ambient intersections: {parameters.rows}")
    weights = dict(zip(basis, solution, strict=True))

    def integrate(polynomial):
        return sum(coefficient * weights[term] for term, coefficient in polynomial.as_dict().items())

    divisors = (x, y, t, s, e, E, f, F, T)
    hypersurface = K + x + y + t + s
    return integrate, divisors, hypersurface


def matter(top, classes):
    """Appendix A, with flux corrections (3.18) and (4.1)."""
    W, U, S, V = [k * H for k in classes]
    if top == 31:
        surfaces = [
            -E*F-E*K+E*S-E*V+F*W+K*W-S*W+V*W-2*W*x-2*E*y+2*W*y,
            3*E*K-E*S-E*V+T*W-K*W+V*W-W*x+2*E*y,
            T*T-T*K+T*V+T*W-E*U-T*U+K*U-V*U+U*x,
            -E*F+T*T+F*K+T*K-T*S+U*y,
            -2*F*T-T*T+T*S,
            E*F+2*F*T+T*T-2*F*K-T*K-T*V+F*U+2*K*U-S*U+V*U-U*x+U*y,
            E*(U-F-T),
            0,
            0,
        ]
        corrections = [
            E*(W+U-3*K+V),
            (-F+T)*(S+V-U)/3-U*(S+V-U)/3,
            (F+2*T)*(3*K-S+V)/3-2*U*(3*K-S+V)/3,
            (F+2*T)*W/3-E*U/2-W*U/6,
        ]
    else:
        surfaces = [
            -E*K-E*S-E*V+K*W+S*W+V*W+2*E*U-2*W*U+W*x+2*E*y-2*W*y,
            -E*F+3*E*K+E*S-E*V-2*E*W+T*W+K*W-V*W-E*U+W*x-2*E*y,
            T*T+T*K-T*V+U*x,
            -E*F-T*T+F*K-T*K+F*S+T*S-F*V-F*U-U*y,
            2*F*T+T*T+T*K+T*V-2*T*U,
            E*F-2*F*T-T*T-3*F*K-2*T*K+F*S+T*S+F*V-E*U-F*U+T*U+2*K*U-V*U+U*x-U*y,
            -E*F+F*W,
            0,
            0,
        ]
        g32 = 2*K-W-U+S-V
        g34 = -W+5*K-S-V
        corrections = [
            -E*(-2*W-U+6*K-2*V)/2,
            -(2*F+T)*g32/3+U*g32/3,
            (2*F+T)*g34/3-U*g34/3,
            (-F+T)*W/3+E*U/2-W*U/3,
        ]
    common_11 = 2*K*K-E*S-F*S-3*K*S+S*S+E*V+F*V+2*K*V-S*V-K*W+S*W-V*W-4*K*x+2*S*x+W*x+2*E*y+2*K*y+2*V*y-2*W*y-2*U*y-4*x*y
    if top == 31:
        surfaces[7] = common_11 - 2*F*T-T*T+E*K+3*F*K+T*K-2*F*V+T*V-F*W
        first_12 = -E*F-2*F*T-T*T+F*K-3*T*K+F*V+F*W+2*E*U+F*U+2*T*U-3*K*U+2*V*U
    else:
        surfaces[7] = common_11 + 2*F*T+3*T*T+E*K+F*K+3*T*K-2*T*S-T*V
        first_12 = E*F+2*F*T+3*T*T-F*K+5*T*K-F*V-T*W+V*W+E*U+F*U-T*U-2*K*U+V*U
    surfaces[8] = first_12 - 2*E*K+2*K*K-E*S-F*S+2*K*S+E*V-3*K*V-S*V+V*V+E*W-K*W+2*K*x+2*S*x-W*x-3*U*x+2*E*y-4*K*y+2*V*y+U*y-4*x*y
    hypercharge = x-y-E/2-(F+2*T)/3-U/3+(K+S-V)/2
    flux_basis = [surfaces[i] + correction for i, correction in zip([1, 3, 5, 6], corrections, strict=True)]
    return surfaces, flux_basis + [surfaces[8], hypercharge*H], hypercharge


def chern_classes(divisors, hypersurface, classes):
    """Relative Euler class with two normal factors defining the top."""
    W, U, _, _ = [k * H for k in classes]
    chern = [poly(1)] + [poly(0)] * 4
    for divisor in [H] * 4 + list(divisors):
        chern = [chern[0]] + [chern[k] + chern[k-1]*poly(divisor) for k in range(1, 5)]
    for divisor in [W, U, hypersurface]:
        for k in range(1, 5):
            chern[k] -= chern[k-1] * poly(divisor)
    return chern


def solve_flux(basis, surfaces, hypercharge, target, pair, project):
    """Find a transverse class imposing all nine indices and the D-term."""
    transverse = [project([a], "1", pair) for a in basis]
    probes = [poly(a) for a in surfaces + [hypercharge*H]]
    matrix = Matrix([[pair(a, b) for a in transverse] for b in probes])
    solution, parameters = matrix.gauss_jordan_solve(Matrix(target + [0]))
    solution = solution.subs(dict.fromkeys(parameters, 0))
    return solution, sum(a*c for a, c in zip(transverse, solution, strict=True))


def run_row(top, classes, coeff, expected):
    integrate, divisors, hypersurface = ambient(top, classes)
    chern = chern_classes(divisors, hypersurface, classes)
    surfaces, flux_basis, hypercharge = matter(top, classes)
    cy_class = poly(hypersurface)

    def pair(left, right):
        return integrate(left * right * cy_class)

    # Use the defining transverse projection. In particular the appendix
    # divisor representative for the charged singlet needs a correction.
    def projected_flux(basis, weights, pair_on_top):
        constraints = [poly(d*H) for d in (H, x, E, F, T)]
        matrix = Matrix([[pair_on_top(a, b) for b in constraints] for a in constraints])
        bare = poly(sum(c*f for c, f in zip(map(Rational, weights.split()), basis, strict=True)))
        correction = matrix.inv() * Matrix([pair_on_top(bare, c) for c in constraints])
        return bare - sum(c*p for c, p in zip(correction, constraints, strict=True))

    target = (
        [-3, 0, 3, 0, 3, 0, -3, 3, 0] if top == 31
        else [0, 3, 3, 0, -3, 0, 3, 3, 0]
    )
    literal = poly(sum(c*f for c, f in zip(map(Rational, coeff.split()), flux_basis, strict=True)))
    if top == 32:
        # x ↔ t and E1 ↔ E0 transport the first top's hypercharge,
        # in the charge orientation of the second top.
        hypercharge = -hypercharge-T
    projected_table_flux = projected_flux(flux_basis, coeff, pair)
    solution, flux = solve_flux(
        flux_basis, surfaces, hypercharge, target, pair, projected_flux
    )
    chi = integrate(chern[4] * cy_class)
    flux_norm = pair(flux, flux)
    shifted = flux + chern[2]/2
    shifted = poly(shifted)
    products = [
        Poly.from_dict({m: 1}, GENERATORS, domain="QQ")
        for m in monomials(2)
    ]
    gram = Matrix([[pair(a, b) for b in products] for a in products])
    pairings = Matrix([pair(shifted, b) for b in products])
    hnf = hermite_normal_form(gram)
    pivots = gram.T.rref()[1]
    embedding = hnf[list(pivots), :]
    coordinates = embedding.inv() * pairings[list(pivots), :]
    # Express a basis of column-lattice images in the rational spanning basis.
    basis_change = gram[list(pivots), list(pivots)].inv() * embedding
    lattice_gram = basis_change.T * embedding
    discriminant = abs(int(lattice_gram.det()))
    index_bound = 1
    for p, power in factorint(discriminant).items():
        index_bound *= p ** (power // 2)
    curve_indices = [pair(flux, poly(s)) for s in surfaces]
    order = lcm(*(int(v.q) for v in coordinates))
    pairing_integral = all(v.q == 1 for v in pairings)
    d3 = chi/24-flux_norm/2
    c2_pairings = Matrix([pair(chern[2], p) for p in products])
    wu_on_products = all((a-b) % 2 == 0 for a, b in zip(gram.diagonal(), c2_pairings))
    wu_on_shift = (pair(shifted, shifted)-pair(shifted, chern[2])) % 2 == 0
    # The second top is the same set of curves after d1↔d8, d2↔d9,
    # d3↔d10, with the parity assignment shifted by a gauge charge.
    n2, n3, s7, s9 = classes
    common_s9 = s9 if top == 31 else 8-n2-s9
    degrees = {
        "Higgs": (n2, 24-2*common_s9-2*n2-2*n3),
        "exotic_triplet_2": (n3, s7+common_s9-n3),
        "exotic_triplet_4": (n3, 12-s7+common_s9),
    }
    curve_bounds = {}
    for name, (a, b) in degrees.items():
        genus = 1+a*b*(a+b-4)//2
        curve_bounds[name] = {"degrees": [a, b], "genus": genus, "pair_bound": [0, (genus+1)//2]}
    return {
        "id": f"Y{top}-" + "-".join(map(str, classes)),
        "top": top, "classes": classes, "printed_flux": coeff,
        "solved_transverse_basis_coefficients": [str(v) for v in solution],
        "literal_table_flux_d3_in_printed_polynomials": str(chi/24-pair(literal, literal)/2),
        "projected_table_flux_same_as_solution": all(
            pair(projected_table_flux-flux, p) == 0 for p in products
        ),
        "smooth_curve_conditional_vectorlike_bounds": curve_bounds,
        "chi_euler": int(chi), "flux_self_pairing": str(flux_norm),
        "d3": str(d3), "published_d3": expected,
        "chern_1_zero": chern[1].is_zero,
        "hrr_chi_o": str((3*pair(chern[2], chern[2])-chi)/720),
        "chirality": [str(v) for v in curve_indices],
        "linear_flux_constraints": [str(pair(flux, poly(d*H))) for d in (H, x, E, F, T, hypercharge)],
        "vertical_product_rank": len(pivots),
        "vertical_product_discriminant": discriminant,
        "saturation_index_divides": index_bound,
        "shifted_pairs_integrally_with_products": pairing_integral,
        "shifted_order_in_discriminant_group": order,
        "required_index_multiple_compatible": index_bound % order == 0,
        "discriminant_if_shift_adjoined": str(Rational(discriminant, order**2)),
        "wu_products_and_shift": wu_on_products and wu_on_shift and pairing_integral,
        "shifted_pairs_integrally_with_matter_surfaces": all(
            pair(shifted, poly(a)).q == 1 for a in surfaces
        ),
    }


def run():
    return [run_row(top, *row) for top, rows in PUBLISHED.items() for row in rows]
