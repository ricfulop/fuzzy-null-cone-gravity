"""Exact equivariant Koszul cohomology on the frozen tetraquadric.

Use Laurent Čech representatives for negative degrees, as in the earlier
tetraquadric calculation. Restrict the polynomial multiplication map to each
character using the two commuting signed permutations.
"""

from fractions import Fraction
from functools import cache
from itertools import product


CHARACTERS = tuple(product((0, 1), repeat=2))


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def rank(columns):
    """Column rank over Q, storing one normalized column per pivot."""
    pivots = {}
    for column in columns:
        vec = list(map(Fraction, column))
        for i in range(len(vec)):
            if not vec[i]:
                continue
            if i not in pivots:
                pivots[i] = [x / vec[i] for x in vec]
                break
            vec = [x - vec[i] * y for x, y in zip(vec, pivots[i], strict=True)]
    return len(pivots)


@cache
def ambient(degrees):
    factors = []
    for d in degrees:
        exponents = range(d + 1) if d >= 0 else range(d + 1, 0)
        factors.append(tuple((d - j, j) for j in exponents))
    return sum(d <= -2 for d in degrees), tuple(product(*factors))


def swap(monomial):
    return tuple((b, a) for a, b in monomial)


def isotypic(q, monomials, character):
    """Basis of signed swap-orbit vectors in the requested eigenspace."""
    p, r = character
    swap_sign = (-1) ** ((q + r) % 2)
    for mono in monomials:
        if sum(b for _, b in mono) % 2 != p:
            continue
        image = swap(mono)
        if mono < image:
            yield ((mono, 1), (image, swap_sign))
        elif mono == image and swap_sign == 1:
            yield ((mono, 1),)


def multiply(basis, polynomial, target):
    out = [0] * len(target)
    for mono, sign in basis:
        for term, coefficient in polynomial.items():
            image = tuple(add(a, b) for a, b in zip(mono, term, strict=True))
            index = target.get(image)
            if index is not None:
                out[index] += sign * coefficient
    return out


def line_cohomology(degrees, polynomial):
    if sum(degrees) % 2:
        raise ValueError("The line bundle cannot be linearized for this action")
    source_q, source = ambient(add(degrees, (-2,) * 4))
    target_q, target = ambient(degrees)
    indices = {mono: i for i, mono in enumerate(target)}
    table = {}
    for character in CHARACTERS:
        src = tuple(isotypic(source_q, source, character))
        tgt_dim = sum(1 for _ in isotypic(target_q, target, character))
        r = 0
        if source_q == target_q:
            r = rank(multiply(vec, polynomial, indices) for vec in src)
        h = [0] * 5
        h[source_q - 1] += len(src) - r
        h[target_q] += tgt_dim - r
        if h[-1] != 0 or any(x < 0 for x in h):
            raise ArithmeticError("Inconsistent Koszul dimensions")
        table["".join(map(str, character))] = h[:4]
    return table
