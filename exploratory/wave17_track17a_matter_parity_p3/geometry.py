"""Toric projective-bundle lift of a non-toric quadric gauge stack."""
from itertools import combinations, product

from sympy import Matrix

BASE = ("w", "a", "b", "c")
PLANE = (1, 1, 1, 1)
GRAPH = (0, 1, 2, 3)
M = (2, 1, 3, 5)
L9 = (7, 11, 13, 17)
L10 = (19, 23, 29, 31)
DEGREES = {1: 3, 2: 3, 3: 3, 5: 3, 6: 4, 7: 4, 8: 1, 9: 2, 10: 2}
FIBRE = ("x", "t", "y", "s", "e0", "e1", "f0", "f1", "f2")
MONOMIALS = {
    1: "x x y y e0 f1", 2: "x x s y e0 f0 f1", 3: "x x s s e0 f0 f0 f1",
    5: "x t y y f1 f2", 6: "x t s y", 7: "x t s s f0",
    8: "t t y y e1 f1 f2 f2", 9: "t t s y e1 f2", 10: "t t s s e1 f0 f2",
}
EXPECTED_SR = {frozenset(pair.split()) for pair in
               ("x t", "x e1", "x f2", "y s", "y f0", "t e0",
                "e0 f2", "t f1", "s f1", "s f2")}


def fan():
    rays = dict(zip(("w", "a", "b", "c", "e0", "z", "x", "t", "y", "s"), [
        (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0),
        (-1, -1, -1, -2, 2, -1), (0, 0, 0, 1, 0, 0), (0, 0, 0, -1, 0, 0),
        (0, 0, 0, 0, 1, 0), (0, 0, 0, 0, -1, 0),
        (0, 0, 0, 0, 0, 1), (0, 0, 0, 0, 0, -1),
    ], strict=True))
    rays["f0"] = rays.pop("w")
    cones = [set((*b, v, u, s)) for b, v, u, s in
             product(combinations(("f0", "a", "b", "c"), 3), ("e0", "z"), ("x", "t"), ("y", "s"))]
    for i, j, new in (("e0", "t", "e1"), ("f0", "y", "f1"), ("f1", "t", "f2")):
        rays[new] = tuple(a+b for a, b in zip(rays[i], rays[j], strict=True))
        cones = [c for cone in cones for c in
                 ((cone-{i}|{new}, cone-{j}|{new}) if {i, j} <= cone else (cone,))]
    return rays, tuple(sorted(tuple(sorted(c)) for c in cones))


RAYS, CONES = fan()
NAMES = tuple(RAYS)
BASIS = ("a", "t", "y", "e1", "f1", "f2", "z")


def stanley_reisner():
    nonfaces = []
    for k in range(2, 8):
        for m in map(frozenset, combinations(NAMES, k)):
            if not any(n <= m for n in nonfaces) and not any(m <= set(c) for c in CONES):
                nonfaces.append(m)
    return sorted(tuple(sorted(m)) for m in nonfaces)


def cox_degrees():
    relations = Matrix(list(RAYS.values())).T
    others = [i for i, n in enumerate(NAMES) if n not in BASIS]
    pivots = [NAMES.index(n) for n in BASIS]
    substitutions = -relations[:, others].inv() * relations[:, pivots]
    out = dict(zip((NAMES[i] for i in others), (tuple(map(int, row)) for row in substitutions.tolist()), strict=True))
    out.update({n: tuple(int(i == j) for j in range(len(BASIS))) for i, n in enumerate(BASIS)})
    return out


def section_terms():
    """Explicit sparse integer coefficients, reproducible with SHA-256."""
    from hashlib import sha256

    result = {}
    for index, degree in DEGREES.items():
        terms = {}
        for i in range(4):
            powers = tuple(degree if i == j else 0 for j in range(4))
            terms[powers] = 1 + sha256(f"17A:{index}:{powers}".encode()).digest()[0] % 19
        for a, b in combinations(range(4), 2):
            powers = tuple(degree-1 if i == a else 1 if i == b else 0 for i in range(4))
            terms[powers] = 1 + sha256(f"17A:{index}:{powers}".encode()).digest()[0] % 19
        result[index] = terms
    def quadratics(*summands):
        result = {}
        for left, right, sign in summands:
            for i, a in enumerate(left):
                for j, b in enumerate(right):
                    exps = tuple(int(k == i)+int(k == j) for k in range(4))
                    result[exps] = result.get(exps, 0) + sign*a*b
        return {exp: coeff for exp, coeff in result.items() if coeff}

    d8 = tuple(result[8][tuple(int(i == j) for i in range(4))] for j in range(4))
    result[9] = quadratics((d8, GRAPH, -1), ((1, 0, 0, 0), M, -1), (PLANE, L9, 1))
    result[10] = quadratics((GRAPH, M, 1), (PLANE, L10, 1))
    return result
