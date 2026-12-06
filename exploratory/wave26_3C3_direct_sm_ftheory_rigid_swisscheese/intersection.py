"""Rational biquadric top intersections adapted from W26-3C2 at 2455c1b2."""
from itertools import combinations, combinations_with_replacement
from math import lcm

from sympy import Matrix, Poly, Rational
from sympy import symbols
from sympy.matrices.normalforms import hermite_normal_form

from geometry import chern_product, monomials as monomials_for

H, x, y, E, F, T = FIBER_BLOCK = symbols("H x y Ec F1 F2")
K = 4 * H


def monomials(degree):
    return tuple(
        tuple(index.count(k) for k in range(len(FIBER_BLOCK)))
        for index in combinations_with_replacement(range(len(FIBER_BLOCK)), degree)
    )


def poly(expression):
    return Poly(expression, *FIBER_BLOCK, domain="QQ")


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
            polynomial = poly(expression).mul(Poly.from_dict({exponents: 1}, FIBER_BLOCK))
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


def matter(top, K, classes):
    """Appendix A, with flux corrections (3.18) and (4.1)."""
    W, U, S, V = classes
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
    return surfaces, flux_basis + [surfaces[8], hypercharge], hypercharge



def tensor_integrator(base, top, classes):
    """Split the base cubic along H and E on the one-point blowup."""
    h = base.basis[0]
    assert h == H
    h_degrees = [int(base.poly(D).coeff_monomial(h)) for D in classes]
    ambient_h, rays_h, cy_h = ambient(top, h_degrees)
    W, U, S, V = classes
    k = base.k
    e, f = W-E, U-F-T
    t = x-E+(T if top == 32 else -T)+k-V
    s = y+F+T+k-S
    rays = (x, y, t, s, e, E, f, F, T)
    cy = k+x+y+t+s
    if len(base.basis) == 1:
        return lambda expression: ambient_h(poly(expression)), rays, cy

    b = base.basis[1]
    assert base.cubic[(3, 0)] == base.cubic[(0, 3)] == 1
    assert base.cubic[(2, 1)] == base.cubic[(1, 2)] == 0
    assert W.subs(H, 0) == U.subs(H, 0) == 0
    assert (cy.subs(b, 0)-cy_h).expand() == 0
    assert all((p.subs(b, 0)-q).expand() == 0 for p, q in zip(rays, rays_h, strict=True))
    # Over E the visible sections are nowhere zero. The ambient is
    # the product of the two projective-line bundles, with x*t=y*s=0.
    # The substitution is applied in the base cup product functional,
    # and retains the sign E^3=+1 for the exceptional contribution.
    local_t = (k-V).subs(H, 0)
    local_s = (k-S).subs(H, 0)

    def integrate(expression):
        first = ambient_h(poly(expression.subs(b, 0)))
        local = Poly(expression.subs({H: 0, E: 0, F: 0, T: 0}), x, y, b, domain="QQ")
        second = sum(coefficient * (-local_t.coeff(b))**(i-1) * (-local_s.coeff(b))**(j-1)
                     for (i, j, _), coefficient in local.terms() if i >= 1 and j >= 1)
        return first + second

    return integrate, rays, cy


def affine_flux_space(gram, products, surfaces, target, constraint_probes, bare_basis, generators):
    """Solve all chirality, transversality and masslessness equations over QQ."""
    def column(expression):
        terms = Poly(expression, *generators, domain="QQ").as_dict()
        return Matrix([terms.get(p.monoms()[0], 0) for p in products])

    def columns(expressions):
        return Matrix.hstack(*(column(expression) for expression in expressions))

    constraints = columns(constraint_probes)
    constraint_gram = constraints.T * gram * constraints
    pivots = constraint_gram.rref()[1]
    independent = constraints[:, list(pivots)]
    inverse = (independent.T * gram * independent).inv()
    bare = columns(bare_basis)
    flux_basis = bare - independent * inverse * independent.T * gram * bare
    probes = columns(surfaces + constraint_probes)
    rhs = Matrix(target + [0] * len(constraint_probes))
    equations = probes.T * gram * flux_basis
    coefficients, parameters = equations.gauss_jordan_solve(rhs)
    if parameters.rows:
        directions = flux_basis * coefficients.jacobian(parameters)
        if gram * directions != Matrix.zeros(gram.rows, parameters.rows):
            raise ValueError("Undetermined physical flux direction")
        coefficients = coefficients.subs(dict.fromkeys(parameters, 0))
    return flux_basis * coefficients, coefficients, column, equations.rank()


def parity_row(base, top, classes):
    integrate, rays, cy = tensor_integrator(base, top, classes)
    W, U, S, V = classes
    chern = [entry.expand() if hasattr(entry, "expand") else entry
             for entry in chern_product(base.boundary + list(rays), 4)]
    for divisor in [W, U, cy]:
        for k in range(1, 5):
            chern[k] = (chern[k] - chern[k-1]*divisor).expand()

    generators = (*base.basis, x, y, E, F, T)
    products = [Poly.from_dict({term: 1}, generators, domain="QQ")
                for term in monomials_for(generators, 2)]
    product_terms = [entry.as_expr() for entry in products]
    gram = Matrix.zeros(len(products))
    for i, j in combinations_with_replacement(range(len(products)), 2):
        gram[i, j] = gram[j, i] = integrate(product_terms[i] * product_terms[j] * cy)
    surfaces, bare, hypercharge = matter(top, base.k, classes)
    if top == 32:
        hypercharge = -hypercharge-T
    nonabelian = [cartan*H for cartan in (E, F, T)]
    lifts = list(base.basis)
    transversality = [a*b for a, b in combinations_with_replacement(lifts, 2)]
    transversality += [x*a for a in lifts] + nonabelian
    target = ([-3, 0, 3, 0, 3, 0, -3, 3, 0] if top == 31
              else [0, 3, 3, 0, -3, 0, 3, 3, 0])
    flux, coeff, column, constraint_rank = affine_flux_space(
        gram, products, surfaces, target,
        transversality + [hypercharge*D for D in lifts],
        bare[:-1] + [hypercharge*D for D in lifts], generators
    )

    def pair(a, b):
        return (a.T * gram * b)[0, 0]

    euler = integrate(chern[4]*cy)
    c2 = column(chern[2])
    shift = flux + c2/2
    flux_square = pair(flux, flux)
    d3 = euler/24-flux_square/2
    shifted_pairings = gram * shift
    probe_pairings = [pair(shift, column(p)) for p in surfaces]
    product_wu = all((gram[i, i] - pair(c2, column(m))) % 2 == 0 for i, m in enumerate(product_terms))
    shift_wu = (pair(shift, shift) - pair(shift, c2)) % 2 == 0
    pivots = list(gram.rref()[1])
    image = hermite_normal_form(gram)[pivots, :]
    coordinates = image.inv() * shifted_pairings[pivots, :]
    image_change = gram[pivots, pivots].inv() * image
    discriminant = abs((image_change.T * image).det())
    m5 = {}
    for D in base.exceptional():
        probes = {str(P): str(pair(flux, column(P*D))) for P in generators}
        m5[str(D)] = {
            "gauge_disjoint": W == int(W.coeff(H))*H and U == int(U.coeff(H))*H,
            "restriction_inherited_pairings": probes,
            "restriction_rational_vertical_vanishes": all(Rational(v) == 0 for v in probes.values()),
        }
    return {
        "top": top,
        "classes": list(map(str, classes)),
        "indices": [int(pair(flux, column(p))) for p in surfaces],
        "flux_equation_rank": constraint_rank,
        "flux_basis_coefficients": list(map(str, coeff)),
        "chirality_and_fi_equations_verified": all(pair(flux, column(p)) == 0
                                                  for p in transversality + [hypercharge*D for D in lifts]),
        "c1_zero": chern[1] == 0,
        "euler_fourfold": int(euler),
        "chi_o_fourfold": str((3*pair(c2,c2)-euler)/720),
        "flux_norm": str(flux_square),
        "d3": str(d3),
        "integral_necessary": all(v.q == 1 for v in [*shifted_pairings, *probe_pairings]),
        "nonintegral_product_pairings": {
            str(m): str(v) for m, v in zip(product_terms, shifted_pairings, strict=True) if v.q != 1
        },
        "nonintegral_matter_surface_pairings": {
            str(i+1): str(v) for i,v in enumerate(probe_pairings) if v.q != 1
        },
        "wu_products": bool(product_wu),
        "wu_shift": bool(shift_wu),
        "wu_difference": str(pair(shift, shift)-pair(shift, c2)),
        "shift_order_square_divides_discriminant": bool(discriminant % lcm(*(int(v.q) for v in coordinates))**2 == 0),
        "shift_order_divides_discriminant": bool(discriminant % lcm(*(int(v.q) for v in coordinates)) == 0),
        "vertical_product_rank": len(pivots),
        "vertical_product_discriminant": int(discriminant),
        "shift_denominator_in_product_lattice": lcm(*(int(v.q) for v in coordinates)),
        "m5": m5,
    }
