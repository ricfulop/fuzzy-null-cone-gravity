"""3D reflexive polytopes: parsing, lattice points, polar duals and lattice equivalence.

Data source: the Kreuzer-Skarke list of the 4319 reflexive 3-polytopes as shipped
in the Sage optional package polytopes_db-20170220 (file reflexive_polytopes_3d,
PALP vertex format, one polytope per block "nverts 3" followed by vertex rows).
The file is untrusted data: it is parsed as integers only and every polytope is
re-checked here (reflexivity of the polytope and of its polar).

Index convention: index n (0-based) is the n-th block of that file, which is the
order of Sage's ReflexivePolytope(3, n).  Which side of the duality the QSM
numbering refers to is decided in p39_identify() by matching the explicit P39
fan of arXiv:2102.10115 (B.46)-(B.47).
"""
from __future__ import annotations

import hashlib
import os
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_FILE = os.path.join(HERE, "data", "reflexive_polytopes_3d")
DATA_SHA256 = "1d590ab17bb166084d87467123c7c9ff189dd15b42e4bf4d5df6790ffd10fed3"


def load_list(path=DATA_FILE):
    with open(path, "rb") as fh:
        raw = fh.read()
    assert hashlib.sha256(raw).hexdigest() == DATA_SHA256, "polytope list digest mismatch"
    toks = raw.decode("ascii").split()
    out, k = [], 0
    while k < len(toks):
        nv, dim = int(toks[k]), int(toks[k + 1])
        k += 2
        assert dim == 3 and 3 < nv < 40
        verts = []
        for _ in range(nv):
            verts.append(tuple(int(toks[k + j]) for j in range(3)))
            k += 3
        out.append(tuple(verts))
    return out


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def det3(a, b, c):
    return dot(a, cross(b, c))


def facet_normals(verts):
    """Facet normals m with <m, v> >= -1 on the polytope (reflexive: integral m).

    Returns the list of (m, set of vertex indices on the facet)."""
    facets = {}
    for i, j, k in combinations(range(len(verts)), 3):
        n = cross(sub(verts[j], verts[i]), sub(verts[k], verts[i]))
        if n == (0, 0, 0):
            continue
        h = dot(n, verts[i])
        if h == 0:
            continue
        if h > 0:
            n = tuple(-x for x in n)
            h = -h
        vals = [dot(n, v) for v in verts]
        if all(x >= h for x in vals):
            on = frozenset(t for t, x in enumerate(vals) if x == h)
            m = tuple(Fr(x, -h) for x in n)
            facets[on] = m
    return [(m, on) for on, m in facets.items()]


def is_reflexive(verts):
    fs = facet_normals(verts)
    return all(x.denominator == 1 for m, _ in fs for x in m) and len(fs) >= 4


def polar_vertices(verts):
    fs = facet_normals(verts)
    return [tuple(int(x) for x in m) for m, _ in fs]


def lattice_points(verts):
    """All lattice points of a reflexive polytope (bounding box scan)."""
    ms = polar_vertices(verts)
    lo = [min(v[t] for v in verts) for t in range(3)]
    hi = [max(v[t] for v in verts) for t in range(3)]
    pts = []
    for p in product(*[range(lo[t], hi[t] + 1) for t in range(3)]):
        if all(dot(m, p) >= -1 for m in ms):
            pts.append(p)
    return pts


def boundary_points(verts):
    return [p for p in lattice_points(verts) if p != (0, 0, 0)]


def unimodular_map(src, dst):
    """Integer matrix A (rows) with A.s_i = d_i for the first three independent pairs."""
    # choose three independent source vectors
    for idx in combinations(range(len(src)), 3):
        a, b, c = (src[i] for i in idx)
        d = det3(a, b, c)
        if d != 0:
            break
    else:
        return None
    # A = D S^{-1} with S columns a,b,c and D columns images
    S = [[a[r], b[r], c[r]] for r in range(3)]
    Dm = [[dst[idx[0]][r], dst[idx[1]][r], dst[idx[2]][r]] for r in range(3)]
    Sinv = inverse3(S)
    A = [[sum(Dm[r][k] * Sinv[k][c2] for k in range(3)) for c2 in range(3)] for r in range(3)]
    if any(x.denominator != 1 for row in A for x in row):
        return None
    A = [[int(x) for x in row] for row in A]
    if abs(det3(*A)) != 1:
        return None
    for s, t in zip(src, dst):
        if tuple(dot(row, s) for row in A) != tuple(t):
            return None
    return A


def inverse3(S):
    d = Fr(det3(*S))
    cof = [[0] * 3 for _ in range(3)]
    for r in range(3):
        for c in range(3):
            minor = [[S[i][j] for j in range(3) if j != c] for i in range(3) if i != r]
            cof[r][c] = (-1) ** (r + c) * (minor[0][0] * minor[1][1] - minor[0][1] * minor[1][0])
    # inverse = adj / det, adj = cof^T
    return [[Fr(cof[c][r]) / d for c in range(3)] for r in range(3)]


def equivalent(verts_a, verts_b):
    """GL(3,Z) equivalence of two polytopes given by vertex lists (exhaustive)."""
    if len(verts_a) != len(verts_b):
        return None
    va, vb = list(verts_a), list(verts_b)
    for perm in permutations(range(len(vb))):
        A = unimodular_map(va, [vb[p] for p in perm])
        if A is not None:
            return A
    return None
