"""Build the compact ambient from projective bundles and star subdivisions."""
from itertools import combinations, product
from math import prod

ROW43 = (3, 1, 5, 1)
ROW33 = (1, 3, 7, 3)
FIBRE_TERMS = dict(zip((1, 2, 3, 5, 6, 7, 8, 9, 10), (
    "x x y y e0 f1", "x x y s e0 f0 f1", "x x s s e0 f0 f0 f1",
    "x t y y f1 f2", "x t y s", "x t s s f0",
    "t t y y e1 f1 f2 f2", "t t y s e1 f2", "t t s s e1 f0 f2",
)))


def fan(row, double_lift=False):
    n2, n3, s7, s9 = row
    dim = 7 if double_lift else 6
    units = [tuple(int(i == j) for j in range(dim)) for i in range(dim)]
    base = ("a", "b", "c", "d") if double_lift else ("f0", "a", "b", "c")
    rays = dict(zip(base[:3], units))
    rays[base[3]] = (-1, -1, -1, -n2, *((-n3,) if double_lift else ()), 4-s9, 4-s7)
    fibres = [("e0", "z"), *((("f0", "v"),) if double_lift else ()), ("x", "t"), ("y", "s")]
    for (positive, negative), unit in zip(fibres, units[3:]):
        rays[positive] = unit
        rays[negative] = tuple(-i for i in unit)
    cones = [
        frozenset((*base_cone, *relative_cone))
        for base_cone in combinations(base, 3) for relative_cone in product(*fibres)
    ]
    for left, right, new in (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2")):
        rays[new] = tuple(a+b for a, b in zip(rays[left], rays[right]))
        refined = []
        for cone in cones:
            if {left, right} <= cone:
                refined.extend((cone - {left} | {new}, cone - {right} | {new}))
            else:
                refined.append(cone)
        cones = refined
    return rays, sorted(tuple(sorted(cone)) for cone in cones)


def sr_ideal(rays, cones):
    faces = {frozenset(face) for cone in cones for i in range(len(cone)+1)
             for face in combinations(cone, i)}
    return [candidate for i in range(2, len(cones[0])+2)
            for candidate in combinations(sorted(rays), i)
            if frozenset(candidate) not in faces
            and all(frozenset(face) in faces for face in combinations(candidate, i-1))]


def cox_terms(double_lift):
    for i, term in FIBRE_TERMS.items():
        names = term.split()
        if "e0" not in names:
            names.append("z")
        if double_lift:
            # In (3.7), relative W3 powers in the d_i degrees are 0,1,2,...
            # Lift each W3 to f0*f1*f2/v. Start from the common class with v^2.
            names += ["v"] * (2 - {2: 1, 3: 2, 7: 1, 10: 1}.get(i, 0))
        yield i, names


def evaluate_terms(terms, coordinates):
    return sum(coefficient * prod(value**power for value, power in zip(coordinates, powers))
               for *powers, coefficient in terms)
