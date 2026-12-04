"""Enumerate minimal height-one tops and solve the exact coefficient LP."""
from itertools import combinations, product

import sympy as sp
from toric import LABELS, Y31, Y32, compact_fan, dot, generic_cartan, height
from parent import components, node_support


def cross(a, b):
    return a[0]*b[1]-a[1]*b[0]


def shift(poly, offset):
    return tuple(sorted((a-offset[0], b-offset[1]) for a, b in poly))


def canonical(poly):
    return min(shift(poly, q) for q in poly)


def moves(poly):
    for sx, sy, swap in product((-1, 1), (-1, 1), (False, True)):
        yield canonical([(sx*y, sy*x) if swap else (sx*x, sy*y) for x, y in poly])


def minimal_tops():
    edges = set(product((-1, 0, 1), repeat=2))-{(0, 0)}
    segments = sorted({canonical([(0, 0), e]) for e in edges})
    triangles = sorted({canonical([(0, 0), a, b]) for a, b in combinations(edges, 2)
                        if abs(cross(a, b)) == 1 and (a[0]-b[0], a[1]-b[1]) in edges})
    return segments, triangles


def rows(q2, q3):
    """d_j volume coefficients in (vK, v7, v9, constant), at vW2=vW3=1."""
    return {j: (1+x+y, -y, -x, min(x*a+y*b for a,b in q2)+min(x*a+y*b for a,b in q3))
            for j,(x,y) in LABELS.items()}


def vertices(ineqs, fixed=()):
    out = set()
    for selected in combinations(ineqs, 3-len(fixed)):
        matrix = sp.Matrix([r[:3] for r in (*selected, *fixed)])
        if matrix.det():
            v = tuple(matrix.inv()*sp.Matrix([-r[3] for r in (*selected, *fixed)]))
            if all(dot(r, (*v, 1)) >= 0 for r in ineqs):
                out.add(v)
    return sorted(out)


def solve(q2, q3, removed=None, fixed=()):
    inequalities = rows(q2, q3)
    if removed:
        del inequalities[removed]
    ins = list(inequalities.values())
    return vertices(ins, fixed)


def generic_triplets():
    """A canonical SU(3) slice. All four are related by square symmetries."""
    top = Y31[1]
    fan, nodes = compact_fan(top)
    q = height(top)["generator"]
    zero = [0]*len(q)
    data = [
        (nodes[0], (0, 1)),
        (nodes[1], (1, 0)),
        (nodes[2], (0, 1)),
    ]
    charges = set()
    for node, factor in data:
        support = node_support(fan, nodes, node, removed=None)
        for spec in [{"factor": ((0, 0), factor)}, *[{"dropped": [i]} for i in support]]:
            y, _, weights = components(fan, node, support, q, zero, **spec)
            if any(weights):
                charges.add(abs(y))
    return sorted(charges)


def run():
    q2s, q3s = minimal_tops()
    all_combos = set(product(q2s, q3s))
    orbits = []
    while all_combos:
        q2, q3 = min(all_combos)
        orbit = set(zip(moves(q2), moves(q3)))
        all_combos -= orbit
        orbits.append(orbit)
    combos = []
    for orbit in orbits:
        for q2, q3 in sorted(orbit):
            c = rows(q2, q3)
            pairs = [(i, j, tuple(a+b for a, b in zip(c[i], c[j])))
                     for i, j in combinations(c, 2)]
            certs = [p for p in pairs if p[2] == (2, 0, 0, -3)]
            optimal = solve(q2, q3)[0]
            combos.append({"q2": q2, "q3": q3, "minimum": optimal,
                           "certificates_2vK_minus_3": certs, "orbit_size": len(orbit)})
    reps = {"Y31": Y31, "Y32": Y32, "rotated_W2": (((0, -1), (0, 0)), Y31[1])}
    heights = {name: [height(q) for q in pair] for name, pair in reps.items()}
    diagonal_heights = [height(q) for q in q2s if all(a != b for a, b in zip(*q))]
    return {"top_counts": [len(q2s), len(q3s)], "orbit_sizes": sorted(map(len, orbits)),
            "combinations": combos, "height_representatives": heights,
            "diagonal_heights": diagonal_heights, "su3_pure_triplet_abs": generic_triplets(),
            "y31_vertices": solve(*Y31), "y31_slice": solve(*Y31, fixed=((1,-1,0,0),(1,0,-1,0))),
            "d3_off_vertices": solve(*Y31, removed=3),
            "d8_off_vertices": solve(*Y31, removed=8),
            "d8_equal_couplings": solve(*Y31, removed=8, fixed=((1,0,0,-1),)),
            "d3_off_height": [height(q,3) for q in Y31],
            "d8_off_height": [height(q,8) for q in Y31]}


def lin_weigand_ia():
    """S1 spot check for 1406.6071's I × A, Y=omega_1, Table D.1 option 5."""
    fiber = ((-1,1,0),(0,-1,0),(1,0,0),(-1,0,0),(0,1,0))
    tops = (((0,0),(1,0)), ((0,0),(0,1),(1,0)))
    heights = []
    for top in tops:
        fan, nodes = compact_fan(top, fiber_rays=fiber)
        seed = [0, 0, 0, -1, 1] + [0]*(len(fan.rays)-5)
        generator, _, _ = generic_cartan(fan, nodes, seed)
        heights.append(-fan.triple(generator, generator, (1,)*len(fan.rays))-4)
    # Table 2.1 and Eq. (5.5): columns Kbar, alpha, beta, ord W2, ord W3.
    coefficients = {
        "b0": (1,1,-1,1,1), "b1": (1,0,0,0,0), "b2": (1,-1,1,0,0),
        "c1": (1,-1,0,0,0), "c2": (1,0,-1,0,1),
        "d0": (1,1,0,1,1), "d1": (1,0,1,0,0), "d2": (1,1,1,1,1),
    }
    ineqs = [(k, a, b, -w2-w3) for k, a, b, w2, w3 in coefficients.values()]
    vK = (sp.Rational(5,6)-sum(heights))/2
    points = vertices(ineqs, fixed=((1,0,0,-vK),))
    return {"stack_height_coefficients": heights, "coefficient_classes": coefficients,
            "equal_coupling_points": points,
            "trivial_and_generically_unit": [name for name, row in zip(coefficients, ineqs)
                                             if points and dot(row, (*points[0], 1)) == 0],
            "Hd_locus_option_5": "W2 intersect {c2;0,1=0}"}
