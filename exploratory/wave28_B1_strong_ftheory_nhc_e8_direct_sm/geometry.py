"""Exact toric linear systems, rigidity ranks, and Kodaira degree bounds."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, floor


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def det(rows):
    a, b, c = rows
    return dot(a, (b[1] * c[2] - b[2] * c[1],
                   b[2] * c[0] - b[0] * c[2],
                   b[0] * c[1] - b[1] * c[0]))


def rank(rows):
    reduced = {}
    for row in rows:
        vector = list(map(Q, row))
        for i in range(len(vector)):
            entry = vector[i]
            if not entry:
                continue
            if i not in reduced:
                reduced[i] = [value / entry for value in vector]
                break
            vector = [a - entry * b for a, b in zip(vector, reduced[i], strict=True)]
    return len(reduced)


def vertices(rays, coefficients):
    """Vertices of the bounded polytope m.v_i >= -a_i via Cramer's rule."""
    result = set()
    for indices in combinations(range(len(rays)), 3):
        rows = [rays[i] for i in indices]
        denominator = det(rows)
        if denominator == 0:
            continue
        rhs = [-coefficients[i] for i in indices]
        point = tuple(Q(det([tuple(rhs[i] if j == col else value
                             for j, value in enumerate(row))
                             for i, row in enumerate(rows)]), denominator)
                      for col in range(3))
        if all(dot(point, ray) >= -a for ray, a in zip(rays, coefficients, strict=True)):
            result.add(point)
    return result


def lattice_points(rays, coefficients):
    corners = vertices(rays, coefficients)
    ranges = [range(ceil(min(axis)), floor(max(axis)) + 1)
              for axis in zip(*corners, strict=True)]
    return [point for point in product(*ranges)
            if all(dot(point, ray) >= -a for ray, a in zip(rays, coefficients, strict=True))]


def toric_control(name, rays, cones, neutral_m5=()):
    """Compute rank modulo principal divisors and anticanonical cube."""
    divisors = list(range(len(rays)))
    units = [[int(i == j) for j in divisors] for i in divisors]
    relation_rows = list(zip(*rays, strict=True))
    assert rank(relation_rows) == 3
    assert all(abs(det([rays[i] for i in cone])) == 1 for cone in cones)
    anticanonical_vertices = vertices(rays, [1] * len(rays))
    assert all(a.denominator == 1 for vertex in anticanonical_vertices for a in vertex)
    # On every smooth affine chart a toric section trivializes -K.
    for cone in cones:
        assert any(all(dot(vertex, rays[i]) == -1 for i in cone)
                   for vertex in anticanonical_vertices)
    counts = [len(lattice_points(rays, [k] * len(rays))) for k in range(4)]
    cube = sum((-1)**(3-k) * comb(3, k) * count for k, count in enumerate(counts))
    h0 = [len(lattice_points(rays, unit)) for unit in units]
    rigid = [i for i in divisors if h0[i] == 1]
    rigid_rank = rank(relation_rows + [units[i] for i in rigid]) - 3
    m5_rank = rank(relation_rows + [units[i - 1] for i in neutral_m5]) - 3
    return {
        "id": name,
        "rays": rays,
        "cones_one_based": [[i + 1 for i in cone] for cone in cones],
        "picard_rank": len(rays) - 3,
        "Kbar_cubed": cube,
        "ehrhart_counts_k0_to_k3": counts,
        "h0_each_toric_divisor": h0,
        "rigid_toric_divisors": [i + 1 for i in rigid],
        "rigid_toric_rank": rigid_rank,
        "generic_nhc_rank": 0,
        "prior_neutral_index_one_m5_divisors": list(neutral_m5),
        "prior_neutral_index_one_m5_rank": m5_rank if neutral_m5 else None,
        "flat_axions_lower_bound_rigid_toric_only": len(rays) - 3 - rigid_rank,
    }


def product_fan(polygon):
    rays = [(x, y, 0) for x, y in polygon] + [(0, 0, -1), (0, 0, 1)]
    size = len(polygon)
    cones = [(i, (i + 1) % size, j) for i in range(size) for j in (size, size + 1)]
    return rays, cones


def bundle_degree(n, m, order):
    return 3 * m - (m - order) * n


def generic_bundle(n):
    # S is the negative section. H is the pullback of a line.
    # Kbar = 2S + (n+3)H, with S^2 = -n SH and SH^2 = 1.
    orders = [next(k for k in range(2*m + 1) if bundle_degree(n, m, k) >= 0)
              for m in (1, 4, 6)]
    anticanonical_order, f, g = orders
    d_f, d_g = bundle_degree(n, 4, f), bundle_degree(n, 6, g)
    delta = min(3*f, 2*g)
    algebra, nc = {
        (1, 2): ("SU(2)", 2),
        (2, 3): ("SO(8)", 6) if n == 6 else ("G2", 4),
        (3, 4): ("E6", 12) if d_g == 0 else ("F4", 9),
        (3, 5): ("E7", 18),
        (4, 5): ("E8", 30),
    }.get((f, g), (None, None))
    curve_degree = d_g if (f, g) == (4, 5) else 0
    isolated_points = d_f * d_g if (f, g) == (3, 5) else 0
    # For n>=7 the generic lower orders prevent any I_N or I*_m on S.
    # For smaller n, the residual discriminant has nonnegative S degree.
    return {
        "n": n, "picard_rank": 2, "Kbar_cubed": 54 + 2*n*n,
        "weak_fano": n <= 3, "rigid_prime_rank": int(n > 0),
        "generic_nhc_rank": int(algebra is not None),
        "flat_axions_lower_bound_rigid_only": 2 - int(n > 0),
        "ord_Kbar_f_g": orders,
        "ord_delta": delta, "leading_degrees_f_g": [d_f, d_g],
        "generic_algebra_on_negative_section": algebra, "dual_coxeter": nc,
        "generic_nonminimal_divisor": f >= 4 and g >= 6,
        "generic_nonminimal_curve_degree_on_S": curve_degree,
        "generic_nonminimal_isolated_points_on_S": isolated_points,
        "anticanonical_f11_common_factor_orders_lower_bound": [
            anticanonical_order * k for k in (4, 6, 12)
        ],
    }


def rigid_divisor_tuning_ceiling():
    per_fiber_delta_degree = 24
    return {
        "delta_degree_on_fiber": per_fiber_delta_degree,
        "split_I_N_Nc_upper": per_fiber_delta_degree,
        "split_I_m_star_m_upper": per_fiber_delta_degree - 6,
        "split_I_m_star_Nc_upper": 2 * (per_fiber_delta_degree - 6) + 6,
        "N70_minimum_delta_orders": {"SU(70)": 70, "SO(72)": 38},
        "family_legal_high_rank_candidate_count_on_rigid_prime": 0,
        "high_rank_model_tadpole": None,
    }


def repaired_b17():
    """Star subdivision at the forced E8 curve, a line on the negative section."""
    n = 17
    rays = [(1, 0, 0), (0, 1, 0), (-1, -1, n), (0, 0, 1), (0, 0, -1),
            (1, 0, 1)]
    cones = []
    for left, right in ((0, 1), (1, 2), (2, 0)):
        for section in (3, 4):
            cone = (left, right, section)
            if 0 in cone and 3 in cone:
                cones.extend(tuple(5 if i == removed else i for i in cone)
                             for removed in (0, 3))
            else:
                cones.append(cone)
    assert all(abs(det([rays[i] for i in cone])) == 1 for cone in cones)
    units = [[int(i == j) for j in range(6)] for i in range(6)]
    h0 = [len(lattice_points(rays, unit)) for unit in units]
    rigid = [i for i, count in enumerate(h0) if count == 1]
    rigid_rank = rank([*zip(*rays, strict=True), *(units[i] for i in rigid)]) - 3
    center_kbar_degree = 3 - n
    exceptional_cube = n - 1
    kbar_E_squared = -center_kbar_degree - exceptional_cube
    fiber_kbar_degree = 2
    center_H_degree = 1
    kbar_strict_H_squared = kbar_E_squared + fiber_kbar_degree - 2*center_H_degree
    return {
        "id": "B17_line_blowup",
        "rays": rays,
        "cones_one_based": [[i + 1 for i in cone] for cone in cones],
        "picard_rank": 3,
        "h0_each_toric_divisor": h0,
        "rigid_toric_divisors": [i + 1 for i in rigid],
        "rigid_toric_rank": rigid_rank,
        "rigid_class_coordinates_S_H_E": [[1, 0, -1], [0, 0, 1], [0, 1, -1]],
        "Kbar_cubed": 54 + 2*n*n - 3*center_kbar_degree - exceptional_cube,
        "generic_nhc_rank": 1,
        "generic_algebra_on_strict_section": "E8",
        "generic_ord_f_g_delta_on_strict_section": [4, 5, 10],
        "strict_section_normal_degree": -18,
        "generic_forced_nonminimal_curve_after_blowup": False,
        "vertical_m5_index_necessary_only_E_and_H_minus_E": [
            -kbar_E_squared // 2, -kbar_strict_H_squared // 2,
        ],
        "strict_section_E8_intersects_exceptional": True,
        "strict_section_E8_intersects_H_minus_E": False,
        "physical_nonperturbative_charge_rank": None,
        "delta_order_upper_on_exceptional": 0,
        "delta_order_upper_on_any_vertical_nonexceptional_prime": 2,
        "delta_order_upper_on_any_horizontal_prime": 24,
        "anticanonical_f11_common_factor_orders_lower_bound": [4, 6, 12],
    }
