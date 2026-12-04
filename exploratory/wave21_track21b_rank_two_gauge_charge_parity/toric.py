"""Exact fan arithmetic from X19A, commit 2ae6e50.
Source: exploratory/wave19_audit_x19a_z2_parity_fibration_screen/toric.py.
"""
from itertools import combinations, product
from random import Random

import sympy as sp


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def det(a, b, c):
    x, y, z = a
    p, q, r = b
    u, v, w = c
    return x*(q*w-r*v)-y*(p*w-r*u)+z*(p*v-q*u)


def relation(rays, wall, left, right):
    """Wall intersection vector in a smooth three-dimensional fan."""
    matrix = sp.Matrix([rays[i] for i in (*wall, left)]).T
    coords = matrix.inv() * sp.Matrix(rays[right])
    assert coords[2] == -1
    values = [0]*len(rays)
    for i, c in zip(wall, coords):
        values[i] = -int(c)
    values[left] = values[right] = 1
    return tuple(values)


class Fan:
    def __init__(self, rays, cones):
        self.rays = tuple(map(tuple, rays))
        self.cones = tuple(map(tuple, cones))
        self.walls = {}
        self.stars = [set() for _ in self.rays]
        for cone in self.cones:
            assert abs(det(*(self.rays[i] for i in cone))) == 1
            for j in cone:
                self.stars[j].update(set(cone)-{j})
            for wall in combinations(sorted(cone), 2):
                self.walls.setdefault(wall, []).append(next(i for i in cone if i not in wall))
        assert all(len(v) == 2 for v in self.walls.values())
        self.degrees = {w: relation(self.rays, w, *neighbors) for w, neighbors in self.walls.items()}
        self.torus = self.localization_weights()

    def surface_matrix(self, node):
        """Intersection matrix of the boundary classes in the star quotient."""
        boundary = sorted(self.stars[node])
        cols = [self.degrees[tuple(sorted((node, a)))] for a in boundary]
        return boundary, sp.Matrix([[col[b] for col in cols] for b in boundary])

    def localization_weights(self):
        inverse = [sp.Matrix([self.rays[i] for i in cone]).T.inv() for cone in self.cones]
        for n in range(2, 50):
            weights = [tuple(m * sp.Matrix((1, n, n*n))) for m in inverse]
            if all(all(w) for w in weights):
                return weights
        raise ValueError("No generic evaluation cocharacter")

    def triple(self, left, middle, right):
        return sum(dot(w, [left[i] for i in cone]) *
                   dot(w, [middle[i] for i in cone]) *
                   dot(w, [right[i] for i in cone]) / sp.prod(w)
                   for w, cone in zip(self.torus, self.cones))


FIBER = ((1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0))
Y31 = (((-1, 0), (0, 0)), ((-1, 1), (0, 0), (0, 1)))
Y32 = (Y31[0], ((0, 0), (0, 1), (1, 1)))
LABELS = dict(zip((1, 2, 3, 5, 6, 7, 8, 9, 10),
                  product((1, 0, -1), repeat=2)))


def compact_fan(top, removed=None, fiber_rays=FIBER):
    """Ray hull over a transverse P1. Refine its faces by rational lifting."""
    fiber = list(fiber_rays)
    if removed is not None:
        x, y = LABELS[removed]
        fiber.append((-x, -y, 0))
    rays = (*fiber, *((x, y, 1) for x, y in top), (0, 0, -1))
    points = range(len(rays))
    candidates = []
    for cone in combinations(points, 3):
        matrix = sp.Matrix([rays[i] for i in cone])
        if matrix.det() == 0:
            continue
        coeffs = [tuple(sp.Matrix(r).T * matrix.inv()) for r in rays]
        if all(sum(c) <= 1 for c in coeffs):
            candidates.append((cone, [(i, c) for i, c in enumerate(coeffs)
                                       if sum(c) == 1 and i not in cone]))
    rng = Random(1320)
    for _ in range(100):
        lifts = [sum(x*x for x in r)*100 + rng.randrange(100) for r in rays]
        cones = [cone for cone, tied in candidates
                 if all(dot(c, [lifts[j] for j in cone]) < lifts[i] for i, c in tied)]
        if set().union(*map(set, cones)) != set(points):
            continue
        if any(abs(det(*(rays[i] for i in c))) != 1 for c in cones):
            continue
        fan = Fan(rays, cones)
        return fan, tuple(range(len(fiber), len(rays)-1))
    raise ValueError(f"No smooth coherent phase: {top}, {removed}")


def generic_cartan(fan, nodes, seed):
    """Project the divisor to the orthogonal complement of the simple roots."""
    unit = [tuple(int(j == i) for j in range(len(fan.rays))) for i in range(len(fan.rays))]
    antican = (1,)*len(fan.rays)
    simple = [i for i in nodes if fan.rays[i][:2] != (0, 0)]
    matrix = sp.Matrix([[fan.triple(unit[i], unit[j], antican) for j in simple] for i in simple])
    root_charge = sp.Matrix([fan.triple(unit[i], seed, antican) for i in simple])
    cartan = -matrix.inv()*root_charge
    corrected = list(seed)
    for i, c in zip(simple, cartan):
        corrected[i] += c
    return corrected, matrix, root_charge


def height(top, removed=None):
    fan, nodes = compact_fan(top, removed)
    seed = [1, -1, *(0 for _ in fan.rays[2:])]
    if removed == 8:
        seed[4] = 1
    elif removed == 3:
        seed[4] = -1
    y, matrix, root = generic_cartan(fan, nodes, seed)
    value = -fan.triple(y, y, (1,)*len(fan.rays))
    return {"test_height": value, "stack_coefficient": value-4, "cartan_matrix": matrix.tolist(),
            "uncorrected_root_charge": list(root), "generator": y}
