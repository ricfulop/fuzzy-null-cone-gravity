# Provenance: dc2a493068a5a5fa620db628c0fcafae6b7e4d27:exploratory/wave24_track24g_k3a_collapse_restriction_pilot/mirror_cone.py
"""Find a rational ample certificate on equivalent ambient presentations."""

from fractions import Fraction
from itertools import combinations
from math import lcm
import warnings

from geometry import adjugate_columns, cone_wall_data, det, dot, primitive


def inequalities(points, cones, active, basis):
    """Primitive normals of the inequalities of ambient strict convexity."""
    normals = set()
    for cone in cones:
        rays = [points[i] for i in cone]
        cofactor = dict(zip(cone, adjugate_columns(rays)))
        determinant = det(rays)
        for i in set(active) - set(cone):
            coefficients = [int(i == j) - Fraction(dot(cofactor.get(j, [0]*4), points[i]), determinant)
                            for j in basis]
            scale = lcm(*(x.denominator for x in coefficients))
            normals.add(primitive(int(c*scale) for c in coefficients))
    return sorted(normals)


def rational(vector):
    return [Fraction(float(x)).limit_denominator(10**7) for x in vector]


def feasibility(**kwargs):
    from scipy.optimize import OptimizeWarning, linprog

    # SciPy forwards this backend option to HiGHS, which keeps one worker.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected",
                                category=OptimizeWarning)
        return linprog(**kwargs, options={"threads": 1})


def adjacent_fans(points, dual, active, basis, normals):
    """Numerically propose crossings and certify resulting fans over Q."""
    bounds = [(None, None)]*len(basis)
    for normal in normals:
        others = [n for n in normals if n != normal]
        solution = feasibility(c=[0]*len(basis), A_ub=[[-x for x in n] for n in others],
                               b_ub=[-1]*len(others), A_eq=[normal], b_eq=[0], bounds=bounds)
        if not solution.success:
            continue
        wall = rational(solution.x)
        k = next(i for i, x in enumerate(normal) if x)
        wall[k] -= dot(wall, normal)/normal[k]
        epsilon = min((dot(wall, n)/(2*abs(dot(n, normal)))
                       for n in others if dot(n, normal)), default=Fraction(1, 10))
        trial = [x-epsilon*y for x, y in zip(wall, normal)]
        lift = [Fraction()] * len(points)
        for i, x in zip(basis, trial):
            lift[i] = x
        try:
            cones, *_ = cone_wall_data(points, dual, lift)
        except ValueError:
            continue
        yield cones


def positive_sum(target, fans):
    """Find and exactly replay a sum of strict ample classes."""
    width = len(target)
    variable_count = len(fans)*width
    a_ub = []
    for index, (_, normals) in enumerate(fans):
        for normal in normals:
            a_ub.append([0]*(index*width) + [-x for x in normal]
                        + [0]*((len(fans)-index-1)*width))
    target = [Fraction(x) for x in target]
    a_eq = [[int(k % width == i) for k in range(variable_count)] for i in range(width)]
    solution = feasibility(c=[0]*variable_count, A_ub=a_ub, b_ub=[-1e-5]*len(a_ub),
                           A_eq=a_eq, b_eq=[float(x) for x in target],
                           bounds=[(None, None)]*variable_count)
    if not solution.success:
        return None
    classes = [rational(solution.x[i:i+width]) for i in range(0, variable_count-width, width)]
    classes.append([x-sum(row[i] for row in classes) for i, x in enumerate(target)])
    margins = [min(dot(v, normal) for normal in normals) for v, (_, normals) in zip(classes, fans)]
    if min(margins) <= 0:
        return None
    return [{"cones": cones, "class": [str(x) for x in vector], "minimum_primitive_gap": str(gap)}
            for (cones, _), vector, gap in zip(fans, classes, margins)]


def multiple_ambient_certificate(points, dual, cones, active, basis, supports, target, cap=24):
    def cy_subfan(chamber):
        return {face for cone in chamber for face in combinations(cone, 3)
                if len(set.intersection(*(supports[i] for i in face))) > 1}

    initial_subfan = cy_subfan(cones)
    known = {tuple(cones)}
    queue = [(cones, inequalities(points, cones, active, basis))]
    for _, normals in queue:
        for neighbor in adjacent_fans(points, dual, active, basis, normals):
            if tuple(neighbor) in known or cy_subfan(neighbor) != initial_subfan:
                continue
            known.add(tuple(neighbor))
            queue.append((neighbor, inequalities(points, neighbor, active, basis)))
            certificate = positive_sum(target, queue)
            if certificate is not None:
                return {"certified": certificate, "equivalent_fans_visited": len(known)}
            if len(queue) >= cap:
                return {"certified": None, "equivalent_fans_visited": len(known)}
    return {"certified": None, "equivalent_fans_visited": len(known)}
