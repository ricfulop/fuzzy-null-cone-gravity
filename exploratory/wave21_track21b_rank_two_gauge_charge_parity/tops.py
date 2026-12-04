"""Published anticanonical supports, exact heights and equality-face certificates."""

from itertools import combinations
from functools import lru_cache
from math import gcd

import sympy as sp

from toric import compact_fan, dot, generic_cartan, height, LABELS, Y31

NAMES = ("b0", "b1", "b2", "c1", "c2", "d0", "d1", "d2")
# (v exponent - 1, w exponent - 1) in Eq. (2.1), and the corresponding fibre rays.
MONOMIALS = dict(zip(NAMES, ((1,-1), (0,0), (-1,1), (0,1), (1,0),
                            (0,-1), (-1,0), (-1,-1))))
FIBRE = ((-1,-1,0), (1,0,0), (0,1,0), (0,-1,0), (-1,0,0))  # u,v,w,s0,s1
SEEDS = ((0,0,0,-1,1), (1,0,0,-1,0))
TWIST = dict(zip(NAMES, ((1,-1), (0,0), (-1,1), (-1,0), (0,-1),
                         (1,0), (0,1), (1,1))))
# Entries are exponents of the affine and simple nodes, in that order.
# Lin–Weigand (3.3), (B.8), (4.1), (C.1), (C.5).
EXPONENTS = {
    "I": ("10","00","01","01","00","10","00","10"),
    "III": ("00","00","00","10","10","01","01","02"),
    "A": ("100","000","011","001","101","110","010","120"),
    "B": ("210","000","012","001","100","110","011","010"),
    "C": ("101","000","010","110","100","001","011","012"),
}
MODELS = ("IA", "IB", "IC", "IIIA", "IIIB")
Q = dict(zip(MODELS, ((1,-2), (-1,-2), (-1,0), (-2,-2), (-4,-2))))
DOUBLETS = {"I": ((3,-6), (3,6), (3,0)), "III": ((6,0), (6,6), (0,6))}
TRIPLETS = {
    "A": ((4,-2), (-2,-8), (-2,4), (4,4), (-2,-2)),
    "B": ((-4,-8), (-4,4), (-4,-2), (2,4), (2,-2)),
    "C": ((-4,-6), (2,-6), (2,6), (-4,0), (2,0)),
}
SINGLETS = ((6,-6), (6,0), (6,12), (6,6), (0,12), (0,6))


@lru_cache(None)
def top(name):
    """Recover lattice rays from exponent differences, with the affine ray at (0,0)."""
    exponents = dict(zip(NAMES, [tuple(map(int, e)) for e in EXPONENTS[name]]))
    rays = [(0,0)]
    for i in range(1, len(exponents["b1"])):
        # The c2 and c1 dual points are the standard basis.
        rays.append(tuple(exponents[c][i] - exponents[c][0] for c in ("c2","c1")))
    for coefficient, m in MONOMIALS.items():
        values = [dot(m, ray) for ray in rays]
        assert tuple(v - min(values) for v in values) == exponents[coefficient]
    return tuple(rays), {c: e[0] for c, e in exponents.items()}


@lru_cache(None)
def stack_height(name):
    fan, nodes = compact_fan(top(name)[0], fiber_rays=FIBRE)
    generators = [generic_cartan(fan, nodes, list(seed) + [0]*(len(nodes)+1))[0]
                  for seed in SEEDS]
    return tuple(-fan.triple(generators[i], generators[j], [1]*len(fan.rays))-base
                 for i, j, base in ((0,0,4), (0,1,2), (1,1,8)))


def heights(model):
    weak, color = model[:-1], model[-1]
    untuned = ((2,0,0), (1,-1,1), (4,-2,0))
    return [(*v, a+b) for v,a,b in zip(untuned, stack_height(weak), stack_height(color))]


def coefficient_rows(model):
    weak, color = model[:-1], model[-1]
    return {coefficient: (1,*TWIST[coefficient],-top(weak)[1][coefficient]-top(color)[1][coefficient])
            for coefficient in NAMES}


def primitive_kernel(y):
    integral = [int(v*sp.ilcm(*(x.q for x in y))) for v in y]
    divisor = gcd(*integral)
    return (-integral[1]//divisor, integral[0]//divisor)


def hypercharges(model):
    """An independent doublet is necessary for exact LH_u exclusion."""
    doubles = DOUBLETS[model[:-1]]
    choices = set()
    parallel = []
    for i, character in enumerate(doubles, 1):
        matrix = sp.Matrix([Q[model], character])
        if matrix.det() == 0:
            parallel.append(i)
            continue
        for sign in (-1, 1):
            choices.add(tuple(matrix.inv()*sp.Matrix((1,3*sign))))
    return sorted(choices), parallel


def polyhedron(rows, equality):
    """All vertices and normalized recession rays of a pointed affine slice."""
    vertices = set()
    rays = set()
    for a,b in combinations(rows.values(), 2):
        selected = (equality,a,b)
        matrix = sp.Matrix([row[:3] for row in selected])
        if matrix.det():
            point = tuple(matrix.inv()*sp.Matrix([-row[3] for row in selected]))
            if all(dot(row, (*point,1)) >= 0 for row in rows.values()):
                vertices.add(point)
    # On the homogeneous 2-plane any extreme ray saturates an inequality.
    for row in rows.values():
        ray = tuple(sp.Matrix(equality[:3]).cross(sp.Matrix(row[:3])))
        for sign in (-1,1):
            direction = tuple(sign*v for v in ray)
            if direction[0] > 0 and all(dot(r[:3],direction) >= 0 for r in rows.values()):
                rays.add(tuple(v/direction[0] for v in direction))
    units = [name for name, row in rows.items() if vertices
             and all(dot(row, (*point,1)) == 0 for point in vertices)
             and all(dot(row[:3], direction) == 0 for direction in rays)]
    return {"vertices": sorted(vertices), "rays": sorted(rays), "units": units}


def classify():
    models = {}
    for model in MODELS:
        rows = coefficient_rows(model)
        h11,h12,h22 = heights(model)
        choices, parallel = hypercharges(model)
        data = []
        for a,b in choices:
            eq = tuple(a*a*x+2*a*b*y+b*b*z for x,y,z in zip(h11,h12,h22))
            eq = (*eq[:3], eq[3]-sp.Rational(5,6))
            data.append({"Y": (a,b), "equality": eq, **polyhedron(rows, eq)})
        models[model] = {"weights": Q[model], "height": (h11,h12,h22), "coefficient_rows": rows,
                         "parallel_doublets": parallel, "embeddings": data}
    return models


def complementary_parent():
    """Inherited C05, X19A F4 identity independently checked on coefficient supports."""
    rows = {j: (1+x+y, -y, -x, sum(min(dot((x,y),r) for r in t) for t in Y31))
            for j,(x,y) in LABELS.items() if j != 3}
    h2,h3 = (height(t,3)["stack_coefficient"] for t in Y31)
    identity = tuple(2*a+b+c for a,b,c in zip(rows[2],rows[8],rows[10]))
    assert identity == (4,0,0,-5)
    equality = (2,0,0,h2+h3-sp.Rational(5,6))
    return {"height": (2,h2,h3), "bound_coefficient_identity": identity,
            "minimum_alpha1_over_alpha2": sp.Rational(6,5)*(sp.Rational(5,2)+h2+h3),
            **polyhedron(rows, equality)}


def parent_aliases():
    """Match the previously named parents to the five-orbit support class."""
    from itertools import permutations, product
    found = {}
    for deleted in (3,8):
        original = {key:m for key,m in LABELS.items() if key != deleted}
        inverse = {m:key for key,m in original.items()}
        for a,b,c,d in product(range(-2,3), repeat=4):
            if abs(a*d-b*c) != 1:
                continue
            image = {key:(a*x+b*y,c*x+d*y) for key,(x,y) in MONOMIALS.items()}
            if set(image.values()) != set(inverse):
                continue
            matched = {key:inverse[m] for key,m in image.items()}
            for model in MODELS:
                permutations_for_stack = []
                for stack, name in zip(Y31,(model[:-1],model[-1])):
                    powers = {key:tuple(dot(m,r)-min(dot(m,t) for t in stack) for r in stack)
                              for key,m in original.items()}
                    permutations_for_stack.append([
                        perm for perm in permutations(range(len(stack)))
                        if all(tuple(powers[matched[key]][i] for i in perm) == tuple(map(int,exp))
                               for key,exp in zip(NAMES,EXPONENTS[name]))])
                if all(permutations_for_stack):
                    assert deleted not in found
                    found[deleted] = {"model":model, "dual_GL2": ((a,b),(c,d)),
                                      "weak_and_color_permutations": [p[0] for p in permutations_for_stack],
                                      "coefficient_mapping": matched}
    return {"C04":found[8],"C05":found[3]}
