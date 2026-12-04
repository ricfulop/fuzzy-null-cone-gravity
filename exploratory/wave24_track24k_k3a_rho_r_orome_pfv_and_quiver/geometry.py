# Provenance: dc2a493068a5a5fa620db628c0fcafae6b7e4d27:exploratory/wave24_track24g_k3a_collapse_restriction_pilot/geometry.py
"""Exact intersection and contraction certificates in the marked toric phase."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm


def dot(first, second):
    return sum(a * b for a, b in zip(first, second, strict=True))


def rank(rows):
    """Sparse rational elimination, returning the input indices of pivot rows."""
    pivots = {}
    selected = []
    for index, row in enumerate(rows):
        active = {j: Fraction(x) for j, x in enumerate(row) if x}
        while active:
            column = min(active)
            if column not in pivots:
                pivots[column] = active
                selected.append(index)
                break
            previous = pivots[column]
            factor = active[column] / previous[column]
            for j, x in previous.items():
                value = active.get(j, 0) - factor * x
                if value:
                    active[j] = value
                else:
                    active.pop(j, None)
    return selected


def det(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * x * det([r[:j] + r[j+1:] for r in matrix[1:]])
               for j, x in enumerate(matrix[0]) if x)


def primitive(vector):
    vector = tuple(vector)
    content = gcd(*vector)
    if not content:
        raise ValueError("zero vector")
    return tuple(x // content for x in vector)


def parse_points(points):
    return [tuple(int(x) for x in row) for row in points]


def dual_support(points, dual):
    return [{j for j, m in enumerate(dual) if dot(v, m) == -1} for v in points]


def face_dimension(support, dual):
    if not support:
        return 4
    first = dual[min(support)]
    return 3 - len(rank([[x-y for x, y in zip(dual[j], first)] for j in sorted(support)]))


def lattice_invariants(points, dual):
    support = dual_support(points, dual)
    dims = [face_dimension(item, dual) for item in support]
    split = {i: len(support[i])-1 for i, d in enumerate(dims) if d == 2 and len(support[i]) > 2}
    active = [i for i, d in enumerate(dims) if d <= 2]
    return support, active, split, len(active)-4+sum(n-1 for n in split.values())


def adjugate_columns(basis):
    """Cofactor rows for replacing one ray at a time."""
    return [[(-1)**(i+j) * det([r[:j] + r[j+1:] for k, r in enumerate(basis) if k != i])
             for j in range(4)] for i in range(4)]


def cone_wall_data(points, dual, heights, keep_facet_points=False):
    """Find lower facets, then certify their exact supports and wall pairing."""
    import numpy as np
    from scipy.spatial import ConvexHull

    support, active, split, h11 = lattice_invariants(points, dual)
    origin = points.index((0, 0, 0, 0))
    indices = [origin, *(i for i in range(len(points)) if support[i]
                         and (keep_facet_points or i in active))]
    values = {i: Fraction(str(heights[i])) - Fraction(str(heights[origin])) for i in indices}
    denominator = lcm(*(x.denominator for x in values.values()))
    scaled = {i: int(x * denominator) for i, x in values.items()}
    height_scale = max(abs(x) for x in values.values())
    lifted = np.array([(*points[i], float(values[i]/height_scale)) for i in indices])
    hull = ConvexHull(lifted, qhull_options="Qx")
    cones = sorted({tuple(sorted(indices[j] for j in row if j))
                    for row, equation in zip(hull.simplices, hull.equations)
                    if 0 in row and equation[-2] < -1e-10})
    walls = defaultdict(list)
    used = set()
    for cone in cones:
        if not set.intersection(*(support[i] for i in cone)):
            raise ValueError(f"Proposed cone is not in a facet: {cone}")
        basis = [points[i] for i in cone]
        determinant = det(basis)
        cofactors = adjugate_columns(basis)
        numerator = [sum(scaled[i] * c[j] for i, c in zip(cone, cofactors))
                     for j in range(4)]
        if not determinant:
            raise ValueError("singular cone")
        if determinant < 0:
            numerator = [-x for x in numerator]
        if any(abs(determinant) * scaled[i] <= dot(numerator, points[i])
               for i in indices[1:] if i not in cone):
            raise ValueError(f"Lift fails strict rational support: {cone}")
        used.update(cone)
        for removed in cone:
            wall = tuple(i for i in cone if i != removed)
            walls[wall].append(removed)
    if used != set(indices[1:]) or any(len(adjacent) != 2 for adjacent in walls.values()):
        raise ValueError("Lift is not fine or has unpaired walls")
    return cones, walls, values, support, active, split, h11


def triple_intersections(points, support, walls, active):
    """Use lattice lengths of dual edges and integral principal relations."""
    tensor = {}
    principal = defaultdict(lambda: [0] * 4)
    for wall in walls:
        # A fine triangle in a height-one 2-face is unimodular in the
        # saturated rank-three lattice. A dual vertex has degree zero.
        length = len(set.intersection(*(support[i] for i in wall))) - 1
        if length < 1:
            continue
        minors = [det([tuple(v for j, v in enumerate(points[i]) if j != k)
                       for i in wall]) for k in range(4)]
        if gcd(*minors) != 1:
            raise ValueError(f"CY-active 3-cone is not saturated: {wall}")
        tensor[wall] = length
        for index, ray in enumerate(wall):
            pair = wall[:index] + wall[index+1:]
            principal[pair] = [x - length*y for x, y in zip(principal[pair], points[ray])]
    for (i, j), rhs in principal.items():
        v, w = points[i], points[j]
        a, b = next((a, b) for a, b in combinations(range(4), 2) if v[a]*w[b] != w[a]*v[b])
        denominator = v[a]*w[b] - w[a]*v[b]
        x = Fraction(rhs[a]*w[b] - w[a]*rhs[b], denominator)
        y = Fraction(v[a]*rhs[b] - rhs[a]*v[b], denominator)
        if x.denominator != 1 or y.denominator != 1 or [x*a+y*b for a, b in zip(v, w)] != rhs:
            raise ValueError("pairwise principal relation failed")
        if x:
            tensor[i, i, j] = int(x)
        if y:
            tensor[i, j, j] = int(y)
    for i in active:
        v = points[i]
        rhs = [-sum(tensor.get(tuple(sorted((i, i, j))), 0)*points[j][k]
                    for j in active if j != i) for k in range(4)]
        k = next(k for k, x in enumerate(v) if x)
        x = Fraction(rhs[k], v[k])
        if x.denominator != 1 or [x*y for y in v] != rhs:
            raise ValueError("self principal relation failed")
        if x:
            tensor[i, i, i] = int(x)
    return tensor


def verify_wall_degrees(points, walls, tensor):
    """Cross-check dual-edge degrees in the ambient toric Chow ring."""
    for wall, adjacent in walls.items():
        if len(adjacent) != 2:
            raise ValueError(f"Expected exactly two cones at {wall}")
        i, j = adjacent
        left = [points[k] for k in (*wall, i)]
        det_left = det(left)
        coords = [Fraction(det(left[:r] + [points[j]] + left[r+1:]), det_left)
                  for r in range(4)]
        det_right = abs(det([points[k] for k in (*wall, j)]))
        degree = (1-sum(coords))/det_right
        if coords[-1] >= 0 or degree != tensor.get(wall, 0):
            raise ValueError(f"Chow wall cross-check failed at {wall}: {degree}")
    return len(walls)


def restriction_forms(tensor):
    """Record each pairing D_i|S · D_j|S as an integral sparse triple."""
    forms = defaultdict(dict)
    for triple, value in tensor.items():
        for ray in set(triple):
            pair = list(triple)
            pair.remove(ray)
            forms[ray][tuple(pair)] = value
    return forms


def restriction(form):
    rays = sorted({i for pair in form for i in pair})
    matrix = [[form.get(tuple(sorted((i, j))), 0) for j in rays] for i in rays]
    row_ids = rank(matrix)
    col_ids = rank(zip(*(matrix[i] for i in row_ids)))
    witness = [[matrix[i][j] for j in col_ids] for i in row_ids]
    answer = {"rows": [rays[i] for i in row_ids],
              "columns": [rays[i] for i in col_ids], "determinant": det_fast(witness)}
    if len(row_ids) >= 2:
        i, j = row_ids[:2]
        a, b = rank(zip(matrix[i], matrix[j], strict=True))
        entries = [matrix[i][a], matrix[i][b], matrix[j][a], matrix[j][b]]
        answer["rank_two_minor"] = {"rows": [rays[i], rays[j]], "columns": [rays[a], rays[b]],
                                    "entries": entries, "determinant": entries[0]*entries[3]-entries[1]*entries[2]}
    return len(row_ids), answer


def det_fast(matrix):
    """Bareiss determinant for the square restriction witness."""
    matrix = [list(row) for row in matrix]
    scale, sign = 1, 1
    for i in range(len(matrix)-1):
        j = next((j for j in range(i, len(matrix)) if matrix[j][i]), None)
        if j is None:
            return 0
        if j != i:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            sign = -sign
        pivot = matrix[i][i]
        for row in matrix[i+1:]:
            for k in range(i+1, len(matrix)):
                row[k] = (pivot*row[k] - row[i]*matrix[i][k]) // scale
            row[i] = 0
        scale = pivot
    return sign * matrix[-1][-1] if matrix else 1


def contraction(form, ray, ample):
    """For rank one, H+tS is nef and contracts exactly S if t>0."""
    norm = sum((1 if i == j else 2)*value*ample[i]*ample[j]
               for (i, j), value in form.items())
    pairing = sum(value*ample[j if i == ray else i] for (i, j), value in form.items()
                  if ray in (i, j))
    if norm <= 0 or pairing >= 0:
        return None
    step = -norm / pairing
    return {"H_sq_S": str(norm), "H_S_sq": str(pairing), "step_on_S": str(step),
            "witness": "J=H+step*S. J|S=0 by rank one and Hodge index. J.C>=H.C>0 outside S."}


def charge_rank(points, active, divisors):
    """Rank of the images after the four toric principal relations."""
    subset = set(divisors)
    return len(subset) - 4 + len(rank(points[i] for i in active if i not in subset))


def nonsplit_map(form, ray):
    """Coefficients of D_i|S in Q*K_S for a rank-one restriction with K_S^2 != 0."""
    cube = form.get((ray, ray), 0)
    if not cube:
        return None
    return {str(j if i == ray else i): str(Fraction(value, cube))
            for (i, j), value in sorted(form.items()) if ray in (i, j)}
