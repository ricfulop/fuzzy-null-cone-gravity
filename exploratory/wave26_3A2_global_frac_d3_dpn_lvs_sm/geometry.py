"""Exact toric and charge-ring arithmetic for Table 3 of arXiv:2106.11964v2."""

from itertools import combinations, combinations_with_replacement, product
from math import lcm, prod

import sympy as sp


Q = sp.Matrix([
    [1, 0, 0, 0, 2, 2, 1, 1, 1],
    [0, 1, 0, 0, 1, 1, 0, 0, 1],
    [0, 0, 1, 0, 1, 1, 0, 1, 0],
    [0, 0, 0, 1, 1, 1, 1, 0, 0],
])
SR = [(2, 3), (2, 4), (2, 9), (3, 4), (4, 7), (1, 7, 9),
      (3, 5, 6, 8), (1, 5, 6, 7, 8), (1, 5, 6, 8, 9)]
DEGREE = (4, 2, 2, 2)
BASIS = ("Db", "D2", "D3", "D4")
basis = sp.symbols("Db D2 D3 D4")
ambient_basis = sp.symbols("D1 D2 D3 D4")
change = dict(zip(ambient_basis, (basis[0] - sum(basis[1:]), *basis[1:])))
divisors = list((sp.Matrix(1, 4, ambient_basis) * Q))
H = 2 * divisors[4]


def maximal_cones():
    return [
        cone for cone in combinations(range(1, 10), 5)
        if all(not set(nonface) <= set(cone) for nonface in SR)
    ]


def ray_geometry():
    rays = (-Q[:, 4:]).col_join(sp.eye(5))
    facets = set()
    for indices in combinations(range(9), 5):
        rows = rays[list(indices), :]
        if not rows.det():
            continue
        normal = rows.inv() * sp.ones(5, 1)
        if max(rays * normal) <= 1:
            facets.add(tuple(normal))
    vertices = sorted(facets)
    assert all(value.q == 1 for normal in vertices for value in normal)
    weights = sp.ones(1, 4) * Q
    assert min(weights) > 0 and weights * rays == sp.zeros(1, 5)
    assert sp.Matrix(vertices).rank() == 5
    return rays, vertices


def integration():
    """Normalize top intersection by the multiplicity of an ambient toric point."""
    monomials = [prod(term) for term in combinations_with_replacement(
        ambient_basis, 5
    )]
    values = sp.symbols(f"v:{len(monomials)}")

    variables = {
        sp.Poly(monomial, *ambient_basis).monoms()[0]: value
        for monomial, value in zip(monomials, values)
    }

    def linearize(expression):
        return sum(coefficient * variables[degrees] for degrees, coefficient
                   in sp.Poly(expression, *ambient_basis).terms() if coefficient)

    relations = []
    for nonface in SR:
        relation = prod(divisors[i - 1] for i in nonface)
        for term in combinations_with_replacement(
            ambient_basis, 5 - len(nonface)
        ):
            relations.append(linearize(relation * prod(term)))
    cones = maximal_cones()
    rays, _ = ray_geometry()
    for cone in cones:
        mult = abs(rays[[i - 1 for i in cone], :].det())
        relations.append(linearize(prod(divisors[i - 1] for i in cone)) - 1 / mult)
    solution, = sp.linsolve(relations, values)
    normalized = dict(zip(values, solution))
    assert all(value.is_Rational for value in solution)

    def integrate(expression):
        return linearize(expression.subs(basis[0], sum(ambient_basis)) * H**2).subs(normalized)

    return integrate


def curve_cone():
    """Dual of the six published CY chamber inequalities, in the displayed basis."""
    return [(0, -1, 0, 0), (0, 0, -1, 0), (0, 0, 0, -1),
            (1, 1, 1, 0), (1, 1, 0, 1), (1, 0, 1, 1)]


def ambient_wall_classes(rays):
    classes = set()
    for left, right in combinations(maximal_cones(), 2):
        if len(set(left) & set(right)) != 4:
            continue
        indices = sorted(set(left) | set(right))
        relation, = rays[[i - 1 for i in indices], :].T.nullspace()
        scale = lcm(*(int(x.q) for x in relation))
        if relation[indices.index(next(iter(set(left) - set(right))))] < 0:
            scale *= -1
        ambient_pairings = dict(zip(indices, (int(x * scale) for x in relation)))
        classes.add((sum(ambient_pairings.get(i, 0) for i in range(1, 5)),
                     *(ambient_pairings.get(i, 0) for i in (2, 3, 4))))
    return sorted(classes)


def monomial_support():
    bounds = [
        min(DEGREE[row] // Q[row, col] for row in range(4) if Q[row, col])
        for col in range(9)
    ]
    return [
        exponents for exponents in product(*(range(int(bound) + 1) for bound in bounds))
        if all(sum(Q[row, col] * exponents[col] for col in range(9)) == DEGREE[row]
               for row in range(4))
    ]


def special_jacobians():
    """Use the invariant polynomial support and the prescribed D2 restriction."""
    # Surviving tangent variables are x1, x5, x6, and x8 or x7.
    support = [m for m in monomial_support() if m[4] % 2 == 0]
    result = {}
    for label, axis, off_axis in [("P7", 7, 8), ("P8", 8, 7)]:
        zero = {1, 2, 5, 6, off_axis}
        normal_terms = [
            m for m in support if m[1] == 1 and all(m[j - 1] == 0 for j in zero - {2})
        ]
        # C=0 and Z=W=0. F1=C^2-XY, F2=C^2-x6^2+x5^2.
        assert normal_terms == []
        jacobian = [[0, 0, 0, 0, -1], [0, 0, 0, 0, 0]]
        result[label] = {
            "nonzero_coordinates_set_to_one": [3, 4, axis, 9],
            "derivatives_in": [1, 2, 5, 6, off_axis],
            "normal_monomials": normal_terms,
            "jacobian": jacobian,
            "rank": int(sp.Matrix(jacobian).rank()),
            "o7_jacobian_rank": int(sp.Matrix([row[:2] + row[3:] for row in jacobian]).rank()),
        }
    return result


def orientifold_charts(rays):
    """Check regular ambient charts and possible extra fixed coordinate strata."""
    extras = []
    support = [m for m in monomial_support() if m[4] % 2 == 0]
    for cone in maximal_cones():
        complement = sorted(set(range(1, 10)) - set(cone))
        assert abs(rays[[i - 1 for i in cone], :].det()) == 1
        fixed_phase = Q[:, [i - 1 for i in complement]].T.inv() * sp.Matrix(
            [int(i == 5) for i in complement]
        )
        signs = tuple(i for i in cone
                      if (int(i == 5) - (Q[:, i - 1].T * fixed_phase)[0]) % 2)
        if signs == (5,):
            continue
        allowed = [m for m in support if all(m[i - 1] == 0 for i in signs)]
        assert allowed == [(0, 0, 0, 0, 2, 0, 0, 0, 0)]
        extras.append({"chart": complement, "reversed": signs, "only_monomial": "x5^2"})
    return extras


def nef_partition():
    partition = [(1, 2, 3, 5, 7), (4, 6, 8, 9)]
    assert sorted(partition[0] + partition[1]) == list(range(1, 10))
    for part in partition:
        assert tuple(Q[:, [i - 1 for i in part]] * sp.ones(len(part), 1)) == DEGREE
    support = monomial_support()
    for cone in maximal_cones():
        assert any(all(m[i - 1] == 0 for i in cone) for m in support)
    return partition


def report_geometry():
    rays, polar = ray_geometry()
    integrate = integration()
    kappa = {}
    for i, j, k in combinations(range(6), 3):
        indices = (i, j - 1, k - 2)
        key = "*".join(BASIS[n] for n in indices)
        kappa[key] = int(integrate(prod(basis[n] for n in indices)))
    c2 = sp.expand((2 * H**2 - sum(d**2 for d in divisors)) / 2)
    c3 = sp.expand((sum(d**3 for d in divisors) - 2 * H**3) / 3)
    o7 = divisors[4]
    flux = (basis[0] - basis[1]) / 2  # n_b=1, n_2=0, n_3=n_4=0
    b_field = (basis[0] - basis[2] - basis[3]) / 2
    flux_quantization = sp.expand((flux + b_field - o7 / 2).subs(change, simultaneous=True))
    euler_o7 = integrate(o7 * (c2 + o7**2))
    euler_dp = [int(integrate(d * (c2 + d**2))) for d in basis[1:]]
    q_curv = -euler_o7 / 2
    q_flux = -4 * integrate(o7 * flux**2)
    local_d3 = 8
    polar_data = [[int(x) for x in v] for v in polar]
    return {
        "charge_matrix": [[int(x) for x in row] for row in Q.tolist()],
        "sr_nonfaces": SR,
        "ambient_rays": [[int(x) for x in row] for row in rays.tolist()],
        "polar_vertices": polar_data,
        "ambient_maximal_cones": len(maximal_cones()),
        "ambient_nef_partition": nef_partition(),
        "orientifold_extra_ambient_strata_excluded_by_x5_squared": orientifold_charts(rays),
        "ambient_wall_classes": ambient_wall_classes(rays),
        "generic_euler": int(integrate(c3)),
        "generic_hodge_h11_h21": [4, 52],
        "generic_orientifold_h11_plus_minus": [4, 0],
        "generic_orientifold_h21_plus_minus": [int((52 + (12-euler_o7)/2)/2),
                                              int((52 - (12-euler_o7)/2)/2)],
        "kappa": kappa,
        "c2_pairings": [int(integrate(d * c2)) for d in basis],
        "mori_rays_dual_to_published_cy_chamber": curve_cone(),
        "dp_euler": euler_dp,
        "dp_holomorphic_euler": [(c + 4) // 12 for c in euler_dp],
        "o7_cube": int(integrate(o7**3)),
        "o7_euler": int(euler_o7),
        "d7_total_class_in_o7_units": 8,
        "d7_integral_fw_shift": str(flux_quantization),
        "e3_d7_chiral_indices": [int(integrate(o7 * e3 * flux)) for e3 in basis[2:]],
        "d3_cover_curvature": int(q_curv),
        "d3_cover_d7_flux": int(q_flux),
        "d3_cover_local_model_reported": local_d3,
        "d3_cover_capacity_after_local": int(-q_curv - q_flux - local_d3),
        "specialization": special_jacobians(),
    }
