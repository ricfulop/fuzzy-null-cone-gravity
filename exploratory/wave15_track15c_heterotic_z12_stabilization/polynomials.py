"""Finite-field minors for the toric polynomial maps and curve transversality."""

from functools import lru_cache
from itertools import combinations

import numpy as np
import sympy as sp

from geometry import CYCLE, EULER, SIGMA, exponents, monomial_orbits


PRIME = 97
ROOT = pow(int(sp.primitive_root(PRIME)), (PRIME-1)//12, PRIME)
INVERSE = {target: source for source, target in SIGMA.items()}
F_COEFFICIENTS = (2, 3, 5, 7, 11)


def shifted(index, value):
    return tuple(value if j == index else 0 for j in range(12))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def push(monomial, power=1):
    for _ in range(power % 12):
        monomial = tuple(monomial[INVERSE[i]] for i in range(12))
    return monomial


@lru_cache
def sections(degree, shifts=(0,)*12):
    return tuple(exponents(degree, shifts))


def hypersurface(coefficients=F_COEFFICIENTS):
    return {power: coefficient
            for orbit, coefficient in zip(monomial_orbits(), coefficients)
            for power in orbit}


def reduced(matrix, pivot_limit=None):
    matrix = np.asarray(matrix, dtype=np.int64).copy() % PRIME
    pivots = []
    for j in range(matrix.shape[1] if pivot_limit is None else pivot_limit):
        offset = np.flatnonzero(matrix[len(pivots):, j])
        if not len(offset):
            continue
        i = len(pivots)
        found = i+offset[0]
        matrix[[i, found], j:] = matrix[[found, i], j:]
        matrix[i, j:] = matrix[i, j:]*pow(int(matrix[i, j]), -1, PRIME) % PRIME
        multipliers = matrix[:, j].copy()
        multipliers[i] = 0
        matrix[:, j:] = (matrix[:, j:]-multipliers[:, None]*matrix[i, j:]) % PRIME
        pivots.append(j)
        if len(pivots) == matrix.shape[0]:
            break
    return matrix, pivots


def witness_map(coefficients=F_COEFFICIENTS):
    """q_i = z_i Phi_i. Solve Euler equations orbit by orbit.

    The free entries are fixed integers for the rank test. The same systems
    and free entries define a lift over Q(zeta) via their nonzero pivot minors.
    """
    q1, free_data = {}, []
    for orbit_id, orbit in enumerate(monomial_orbits()):
        generator = orbit[0]
        powers = [push(generator, j) for j in range(len(orbit))]
        active = [(j, monomial) for j, monomial in enumerate(powers) if monomial[0] > 0]
        step = 12//len(orbit)
        characters = [n for n in EULER if n % step == 0]
        equations = [[pow(ROOT, n*j % 12, PRIME)*step for j, _ in active]
                     for n in characters]
        target = [coefficients[orbit_id] if n == 0 else 0 for n in characters]
        ncols = len(active)
        _, pivots = reduced(equations, ncols)
        rows = [row + [rhs] for row, rhs in zip(equations, target)]
        free = [j for j in range(ncols) if j not in pivots]
        values = [(j*j+7*orbit_id+3*j*orbit_id+11) % PRIME for j in range(ncols)]
        for j in free:
            rows.append([int(i == j) for i in range(ncols)] + [values[j]])
        solved, all_pivots = reduced(rows, ncols)
        assert len(all_pivots) == ncols and not np.any(solved[ncols:, -1])
        q1.update({m: int(solved[i, -1]) for i, (_, m) in enumerate(active)})
        free_data.append({"orbit": orbit_id, "free_positions": [active[j][0] for j in free],
                          "free_values": [values[j] for j in free]})
    components = [{push(m, j): c for m, c in q1.items()} for j in range(12)]
    f = hypersurface(coefficients)
    for n in EULER:
        combination = {m: sum(pow(ROOT, -n*j % 12, PRIME)*q.get(m, 0)
                              for j, q in enumerate(components)) % PRIME for m in f}
        assert combination == (f if n == 0 else dict.fromkeys(f, 0))
    return components, free_data


def multiply_columns(columns, target):
    index = {monomial: i for i, monomial in enumerate(target)}
    matrix = np.zeros((len(target), len(columns)), dtype=np.int64)
    for j, (polynomial, monomial) in enumerate(columns):
        for power, coefficient in polynomial.items():
            matrix[index[add(power, monomial)], j] += coefficient
    return matrix % PRIME


def polynomial_checks():
    f = hypersurface()
    q, params = witness_map()
    degree_one = sections(1)
    unit = (0,)*12
    base = multiply_columns([(f, unit)]+[(component, unit) for component in q], degree_one)
    _, pivots = reduced(base)
    # The f column is included since Phi(E_0) equals f before restriction.
    assert len(pivots) == 7
    degree_two = sections(2)
    cols = [(f, monomial) for monomial in degree_one]
    for ray, component in zip(CYCLE, q):
        phi = {add(powers, shifted(ray, -1)): c for powers, c in component.items()}
        assert all(min(exps) >= 0 for exps in phi)
        cols.extend((phi, monomial) for monomial in sections(1, shifted(ray, 1)))
    _, pivots_two = reduced(multiply_columns(cols, degree_two))
    assert len(pivots_two) == len(degree_two)
    representatives = {}
    for name, n in {"Q": 7, "u": 3, "e": 11}.items():
        Fourier = [{push(orbit[0], j): pow(ROOT, -n*j % 12, PRIME)
                    for j in range(12)} for orbit in monomial_orbits() if len(orbit) == 12]
        eigen_q = {m: sum(pow(ROOT, -n*j % 12, PRIME)*q[j].get(m, 0)
                          for j in range(12)) % PRIME for m in degree_one}
        _, complement = reduced(multiply_columns([(p, unit) for p in [eigen_q]+Fourier], degree_one))
        assert len(complement) == 4 and complement[0] == 0
        representatives[name] = {"raw_character": n,
                                 "orbit_section_indices": [j-1 for j in complement[1:]]}
    return {
        "prime": PRIME, "primitive_twelfth_root": ROOT, "invariant_f_coefficients": F_COEFFICIENTS,
        "orbit_representative_monomial_exponents": [orbit[0] for orbit in monomial_orbits()],
        "witness_free_parameters": params, "h1_v_witness_basis": representatives,
        "rank_of_phi_in_degree_one_on_hypersurface": len(pivots)-1,
        "ambient_degree_two_minor_columns_zero_indexed": pivots_two,
        "rank_of_twisted_phi_on_hypersurface": len(pivots_two)-len(degree_one),
    }


def degree_one_curve_transversality():
    """For D1, test the two coefficient sections on all six opposite charts."""
    x, y = sp.symbols("x y")
    f = hypersurface()
    chart_sizes = []
    for j in range(6):
        i1, i2 = 6+j, 6+(j+1) % 6
        p0, p1 = (sum(c*x**m[i1]*y**m[i2] for m, c in f.items()
                      if m[0] == 0 and m[1] == power) for power in (0, 1))
        jac = sp.diff(p0, x)*sp.diff(p1, y)-sp.diff(p0, y)*sp.diff(p1, x)
        bad = sp.groebner([p0, p1, jac], x, y, modulus=PRIME)
        boundary = [sp.groebner([p0.subs(axis, 0), p1.subs(axis, 0)], other, modulus=PRIME)
                    for axis, other in ((x, y), (y, x))]
        assert list(bad) == [1] and all(list(ideal) == [1] for ideal in boundary), j
        chart_sizes.append([len(sp.Poly(p, x, y).terms()) for p in (p0, p1)])
    return {"checked_opposite_surface_charts": 6, "witness_term_counts": chart_sizes,
            "all_six_singularity_ideals_unit": True, "all_opposite_surface_boundary_ideals_unit": True}


def conic_transversality(coefficients=(31, 26, 19, 8, 24)):
    """Three fiber equations of bidegrees (1,H), (2,H), (1,H)."""
    x, y, z = sp.symbols("x y z")
    f = hypersurface(coefficients)
    components, _ = witness_map(coefficients)
    phi = {ray: {add(m, shifted(ray, -1)): c for m, c in component.items()}
           for ray, component in zip(CYCLE, components)}
    charts = 0
    nonzero_pfaffian_charts = 0
    for reverse in (False, True):
        for j in range(6):
            i1, i2 = 6+j, 6+(j+1) % 6
            equations = []
            for v, (offset, degree) in zip((-1, 0, 1), ((0, 1), (1, 2), (1, 1))):
                polynomial = 0
                for m, coefficient in f.items():
                    if m[2]-1 != v:
                        continue
                    exponent = m[0]-1+offset
                    if reverse:
                        exponent = degree-exponent
                    polynomial += coefficient*z**exponent*x**m[i1]*y**m[i2]
                equations.append(polynomial)
            jac = sp.Matrix(equations).jacobian((x, y, z)).det(method="domain-ge")
            singular = sp.groebner(equations+[jac], x, y, z, modulus=PRIME, order="grevlex")
            boundary = sp.groebner([g.subs(z, 0) for g in equations], x, y, modulus=PRIME)
            assert list(singular) == [1] and list(boundary) == [1], (
                reverse, j, list(singular), list(boundary))
            charts += 1
            if not reverse:
                rows = [[sum(c*z**m[0]*x**m[i1]*y**m[i2] for m, c in phi[ray].items()
                             if m[2] == power) for power in (0, 1)] for ray in (2, 5)]
                determinant = sp.Matrix(rows).det()
                vanishing = sp.groebner(equations+[determinant], x, y, z, modulus=PRIME, order="grevlex")
                nonzero_pfaffian_charts += int(list(vanishing) == [1])
    return {"checked_product_charts": charts, "all_singular_and_reducible_fiber_ideals_unit": True,
            "invariant_f_coefficients": coefficients,
            "count_per_conic_class": 6*(1+2+1), "conic_classes_on_cover": 6,
            "eligible_degree_two_curves_on_quotient": 6*6*(1+2+1)//12,
            "pfaffian_nonvanishing_witness_charts": nonzero_pfaffian_charts}


def ordinary_orbits(items, action):
    pending = set(items)
    while pending:
        first = min(pending)
        orbit = [first]
        following = action(first)
        while following != first:
            orbit.append(following)
            following = action(following)
        pending.difference_update(orbit)
        yield orbit


def coefficient_orbit(representative, coefficient, action, character):
    current = representative
    for step in range(12):
        yield current, coefficient*pow(ROOT, -character*step % 12, PRIME)
        current = action(current)


def syzygy_block(character, degree):
    """Test H1(wedge^2 V ⊗ L^(degree-2)) via the twisted exterior sequence.

    The rows compress one Fourier block of H0(B ⊗ L^(degree-1)).
    The columns are hypersurface relations, Euler relations, and the skew
    contractions by Phi. The latter come from H0(wedge^2 B ⊗ L^(degree-2)).
    """
    def b_terms(k):
        return [(ray, m) for ray in range(12) for m in sections(k, shifted(ray, 1))]

    def b_action(term):
        ray, m = term
        return SIGMA[ray], push(m)

    def pair_action(term):
        i, j, m = term
        return SIGMA[i], SIGMA[j], push(m)

    def pair_items():
        for i, j in combinations(range(12), 2):
            shifts = add(shifted(i, 1), shifted(j, 1))
            yield from ((i, j, m) for m in sections(degree-2, shifts))

    def canon_pair(term):
        i, j, m = pair_action(term)
        return min(i, j), max(i, j), m

    reps = {orbit[0]: i for i, orbit in enumerate(ordinary_orbits(b_terms(degree-1), b_action))}
    f = hypersurface()
    q, _ = witness_map()
    phi = {ray: {add(m, shifted(ray, -1)): c for m, c in component.items()}
           for ray, component in zip(CYCLE, q)}
    columns = []
    for orbit in ordinary_orbits(b_terms(degree-2), b_action):
        column = np.zeros(len(reps), dtype=np.int64)
        for (ray, m), coeff in coefficient_orbit(orbit[0], 1, b_action, character):
            for fm, fc in f.items():
                row = reps.get((ray, add(m, fm)))
                if row is not None:
                    column[row] += coeff*fc
        columns.append(column)
    for euler_char in EULER:
        phase = (character-euler_char) % 12
        for orbit in ordinary_orbits(sections(degree-1), push):
            if phase*len(orbit) % 12:
                continue
            column = np.zeros(len(reps), dtype=np.int64)
            projector = coefficient_orbit(orbit[0], 1, push, phase)
            for m, coeff in projector:
                for pos, ray in enumerate(CYCLE):
                    row = reps.get((ray, add(m, shifted(ray, 1))))
                    if row is not None:
                        column[row] += coeff*pow(ROOT, -euler_char*pos % 12, PRIME)
            columns.append(column)
    for orbit in ordinary_orbits(pair_items(), canon_pair):
        column = np.zeros(len(reps), dtype=np.int64)
        for (i, j, m), coeff in coefficient_orbit(orbit[0], 1, pair_action, character):
            for source, target, signed in ((i, j, coeff), (j, i, -coeff)):
                for power, c in phi[source].items():
                    row = reps.get((target, add(m, power)))
                    if row is not None:
                        column[row] += c*signed
        columns.append(column)
    relations = np.asarray(columns).T
    _, pivots = reduced(relations)
    def section_character_dimension(order):
        return sum(character*len(orbit) % 12 == 0
                   for orbit in ordinary_orbits(sections(order), push))
    map_target_dim = section_character_dimension(degree)-section_character_dimension(degree-1)
    results = {"raw_character": character, "degree": degree, "ambient_rows": len(reps),
               "rank_relations_and_exterior_image": len(pivots),
               "dimension_polynomial_quotient": len(reps)-len(pivots)-map_target_dim,
               "pivot_columns": pivots}
    if degree != 2:
        return results
    b_generators = list(reps)
    target = [orbit[0] for orbit in ordinary_orbits(sections(degree), push)
              if character*len(orbit) % 12 == 0]
    ambient_f_multipliers = [orbit[0] for orbit in ordinary_orbits(sections(degree-1), push)
                             if character*len(orbit) % 12 == 0]
    target_indices = {m:i for i,m in enumerate(target)}
    map_matrix = np.zeros((len(target), len(b_generators)+len(ambient_f_multipliers)), dtype=np.int64)
    for j, g in enumerate(b_generators):
        for (ray, m), coefficient in coefficient_orbit(g, 1, b_action, character):
            for power, c in phi[ray].items():
                row = target_indices.get(add(power, m))
                if row is not None:
                    map_matrix[row, j] += c*coefficient
    for j, m in enumerate(ambient_f_multipliers, start=len(b_generators)):
        for m_shifted, coefficient in coefficient_orbit(m, 1, push, character):
            for power, c in f.items():
                row = target_indices.get(add(power, m_shifted))
                if row is not None:
                    map_matrix[row, j] += c*coefficient
    echelon, map_pivots = reduced(map_matrix)
    assert len(map_pivots) == len(target)
    free = [j for j in range(map_matrix.shape[1]) if j not in map_pivots]
    kernel = np.eye(map_matrix.shape[1], dtype=np.int64)[:, free]
    kernel[map_pivots, :] = -echelon[:, free]
    assert not np.any(map_matrix @ kernel % PRIME)
    _, coords = reduced(np.column_stack([relations[:, pivots], kernel[:len(reps), :]]))
    picked = [free[j-len(pivots)] for j in coords[len(pivots):]]
    assert len(picked) == results["dimension_polynomial_quotient"]
    results.update({
        "b_orbit_generators": b_generators, "target_monomials": target,
        "f_multipliers": ambient_f_multipliers, "map_pivots": map_pivots,
        "section_reconstruction_free_coordinates": picked,
        "section_vectors_mod_97": [(kernel[:, free.index(j)] % PRIME).tolist() for j in picked],
    })
    return results
