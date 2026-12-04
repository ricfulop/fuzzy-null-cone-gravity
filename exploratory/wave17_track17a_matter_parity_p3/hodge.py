"""Toric line-bundle cohomology for the conormal and Euler sequences.

Uses full subcomplexes of the fan on rays of negative weight. The lattice
enumeration sums the three equivalent base rays by the stars-and-bars formula.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import comb

import numpy as np
from sympy import Matrix

from geometry import CONES, NAMES, RAYS
from intersections import PCLASS, QCLASS, add, divisor, elementary, scale

BASE_TRIPLE = ("a", "b", "c")
OTHER = tuple(n for n in NAMES if n not in BASE_TRIPLE)
POS = {n: i for i, n in enumerate(NAMES)}
BASE_MASK = sum(1 << POS[n] for n in BASE_TRIPLE)
WEIGHTS = [tuple(RAYS[n][i] for i in (0, 3, 4, 5)) for n in (*OTHER, "c")]


@cache
def face_masks():
    return [sorted({sum(1 << POS[n] for n in s) for c in CONES
                    for s in combinations(c, k)}) for k in range(7)]


@cache
def topology(mask):
    if mask == 0:
        return {0: 1}
    simplex = [[f for f in faces if f & mask == f] for faces in face_masks()]
    ranks = [0, 1]
    for k in range(2, 7):
        if not simplex[k]:
            ranks.append(0)
            continue
        row_index = {f: i for i, f in enumerate(simplex[k-1])}
        entries = {}
        for j, f in enumerate(simplex[k]):
            bits = [1 << i for i in range(len(NAMES)) if f & (1 << i)]
            for t, bit in enumerate(bits):
                entries[row_index[f ^ bit], j] = (-1)**t
        from sympy.polys.matrices import DomainMatrix
        from sympy import ZZ
        dm = DomainMatrix.from_dok(entries, (len(row_index), len(simplex[k])), ZZ)
        ranks.append(dm.rank())
    ranks.append(0)
    return {k: len(simplex[k])-ranks[k]-ranks[k+1] for k in range(1, 7)
            if len(simplex[k])-ranks[k]-ranks[k+1]}


@cache
def vertex_maps():
    vertices = []
    for inds in combinations(range(len(WEIGHTS)), 4):
        m = Matrix([WEIGHTS[i] for i in inds])
        if m.det():
            vertices.append((list(inds), m.inv()))
    return vertices


@cache
def dimensions(coeffs):
    d = dict(zip(NAMES, coeffs, strict=True))
    shifts = np.array([d[n] for n in OTHER]+[sum(d[n] for n in BASE_TRIPLE)], dtype=np.int64)
    bound = [0]*4
    for inds, inverse in vertex_maps():
        v = inverse * Matrix([int(shifts[i]) for i in inds])
        bound = [max(b, abs(x)) for b, x in zip(bound, v, strict=True)]
    axes = [range(-int(b)-1, int(b)+2) for b in bound]
    points = np.array(list(product(*axes)), dtype=np.int64)
    values = points @ np.array(WEIGHTS, dtype=np.int64).T + shifts
    flags = (values[:, :-1] < 0) @ np.array([1 << POS[n] for n in OTHER], dtype=np.int64)
    counts = defaultdict(int)
    for mask, t in zip(flags.tolist(), values[:, -1].tolist(), strict=True):
        # Mixed signs on a,b,c force an unbounded region in their two free weights.
        if t >= 0:
            counts[mask] += comb(t+2, 2)
        if t <= -3:
            counts[mask | BASE_MASK] += comb(-t-1, 2)
    out = [0]*7
    for mask, count in counts.items():
        for k, n in topology(mask).items():
            out[k] += n*count
    return tuple(out)


def bundle(d):
    return dimensions(tuple(int(d.get((n,), 0)) for n in NAMES))


def koszul_columns(d):
    return [bundle(add(d, scale(elementary(1), -1))),
            bundle(add(d, scale(QCLASS, -1))),
            bundle(add(d, scale(PCLASS, -1))), bundle(d)]


def diagnostics(quiet=False):
    bundles = {"0": {}, "Q": QCLASS, "P": PCLASS}
    bundles.update({n: divisor(n) for n in NAMES})
    data = {}
    for name, d in bundles.items():
        columns = koszul_columns(d)
        data[name] = columns
        if not quiet:
            print(name, columns, flush=True)
    return data


def numbers(chi):
    data = diagnostics(quiet=True)
    # On X, P and Q have only H0. The Koszul resolution gives
    # Y: H0(O)=H4(O)=1 and H1,H2,H3=0.
    assert data["0"] == [(0, 0, 0, 0, 0, 0, 1), (0,)*7, (0,)*7, (1, 0, 0, 0, 0, 0, 0)]
    for label, columns in data.items():
        if label in ("0", "z"):
            continue
        assert all(all(value == 0 for value in column[1:]) for column in columns)
    # Koszul sections restrict surjectively in degree zero. For P,Q,
    # the only relations come from their two equations.
    assert data["P"][0] == data["Q"][0] == (0,)*7
    assert [data[n][-1][0]-sum(c[0] for c in data[n][1:3]) for n in ("P","Q")] == [173, 10]
    # Serre duality on Y: negative conormal and Euler bundles have no
    # cohomology in degrees 1,2,3. Only -z is trivial and supplies H0.
    h11 = len(NAMES)-6-1
    h21 = 0
    assert chi % 6 == 0
    h31 = chi//6-8-h11+h21
    return [h11, h21, h31, 44+4*h11-2*h21+4*h31]


if __name__ == "__main__":
    print(numbers(1086))
