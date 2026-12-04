"""Exact fixed-point integration and toric fan operations."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod

from sympy import Matrix


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add_ray(rays, cones, a, b, exceptional):
    """Star subdivision of an edge, including its containing maximal cones."""
    return subdivide(rays, cones, (a, b), exceptional)


def subdivide(rays, cones, center, exceptional):
    rays[exceptional] = tuple(map(sum, zip(*(rays[i] for i in center), strict=True)))
    return [
        next_cone
        for cone in cones
        for next_cone in (
            [tuple(exceptional if c == target else c for c in cone) for target in center]
            if set(center) <= set(cone) else [cone]
        )
    ]


def localization(rays, cones, parameter):
    """At a maximal cone, a Cox divisor evaluates to its dual tangent weight."""
    for cone in cones:
        mat = Matrix([rays[i] for i in cone])
        assert abs(mat.det()) == 1
        tangent = tuple(map(int, mat.T.inv() * Matrix(parameter)))
        if 0 in tangent:
            raise ValueError("Choose a parameter off every tangent hyperplane")
        weights = dict.fromkeys(rays, 0) | dict(zip(cone, tangent, strict=True))
        yield weights, prod(tangent)


def elementary(values, degree):
    return sum(map(prod, combinations(values, degree)))


def series_factor(series, linear, inverse=False):
    """Multiply by 1 + linear*t or its inverse in a truncated Chern series."""
    result = list(series)
    for i in range(1, len(series)):
        if inverse:
            result[i] -= linear * result[i - 1]
        else:
            result[i] += linear * series[i - 1]
    return result


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y*w-z*v, z*u-x*w, x*v-y*u)


def det(rows):
    a, b, c = rows
    return dot(a, cross(b, c))


def solve3(rows, target):
    a, b, c = rows
    denominator = det(rows)
    if denominator == 0:
        return None
    numerators = [cross(b, c), cross(c, a), cross(a, b)]
    return tuple(Q(sum(u * v[i] for u, v in zip(target, numerators, strict=True)), denominator)
                 for i in range(3))
