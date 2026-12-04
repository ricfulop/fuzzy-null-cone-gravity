"""Generate a row-33 trial over a plane and a cubic containing two skew lines."""
import json
import random
from itertools import combinations_with_replacement
from math import gcd, lcm, prod
from pathlib import Path

from sympy import Matrix, Poly, symbols

from fan import ROW33
from paper_classes import coefficient_degrees

VARS = symbols("a b c d")
PLANE = (1, 1, 1, 1)
LINES = {
    "e1": (PLANE, (1, 2, 0, 0)),
    "e0": (PLANE, (1, 3, 5, 7)),
    "f1": ((0, 0, 1, 0), (0, 0, 0, 1)),
    "f2": ((1, 0, 0, 0), (0, 1, 0, 0)),
}
NEEDS = {"e1": (3, 7), "e0": (7, 10), "f1": (7, 10), "f2": (3, 7)}


def exponents(degree):
    return [tuple(indices.count(i) for i in range(4))
            for indices in combinations_with_replacement(range(4), degree)]


def restricted_polynomial(degree, lines, rng):
    monomials = exponents(degree)
    alpha, beta = symbols("alpha beta")
    conditions = []
    for line in lines:
        v, w = Matrix(line).nullspace()
        coordinates = v*alpha+w*beta
        images = [Poly(prod(u**e for u, e in zip(coordinates, powers)), alpha, beta)
                  for powers in monomials]
        conditions += [[p.coeff_monomial(alpha**k * beta**(degree-k)) for p in images]
                       for k in range(degree+1)]
    basis = Matrix(conditions).nullspace() if conditions else Matrix.eye(len(monomials)).columnspace()
    if not basis:
        raise ValueError("Tuning forces the whole polynomial to vanish")
    v = sum((rng.randint(1, 29)*vec for vec in basis), Matrix.zeros(len(monomials), 1))
    scale = lcm(*(int(x.q) for x in v))
    coefficients = [int(scale*x) for x in v]
    common = gcd(*coefficients)
    return [[*power, c//common] for power, c in zip(monomials, coefficients) if c]


def member(seed=331, sections=tuple(LINES)):
    rng = random.Random(seed)
    degrees = coefficient_degrees(*ROW33)
    ds = {str(i): restricted_polynomial(deg, [LINES[k] for k in sections if i in NEEDS[k]], rng)
          for i, deg in degrees.items()}
    return {"seed": seed, "sections": list(sections),
            "W2": [[*(int(i == j) for j in range(4)), c] for i, c in enumerate(PLANE)],
            "W3": restricted_polynomial(3, [LINES["f1"], LINES["f2"]], rng),
            "coefficients": ds, "lines": {k: LINES[k] for k in sections}}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=331)
    parser.add_argument("--sections", nargs="*", choices=list(LINES), default=list(LINES))
    args = parser.parse_args()
    print(json.dumps(member(args.seed, args.sections), indent=2, allow_nan=False))
