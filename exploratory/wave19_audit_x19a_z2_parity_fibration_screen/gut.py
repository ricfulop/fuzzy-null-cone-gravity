"""Toric divisor kernels and an exhaustive nef-cone screen from fan rays and cones."""
from itertools import combinations
import json
from math import gcd
from pathlib import Path

import sympy as sp
from toric import Fan, dot


def primitive(v):
    values = [int(x) for x in v]
    divisor = gcd(*values)
    return tuple(x//divisor for x in values)


def cone_rays(normals):
    """Exact double description. Two rays are adjacent on a rank d-2 common face."""
    dim = len(normals[0])
    indices = list(sp.Matrix(normals).T.rref()[1])
    assert len(indices) == dim
    active = [normals[i] for i in indices]
    inverse = sp.Matrix(active).inv()
    rays = {primitive(c*sp.ilcm(*[x.q for x in c])) for c in (inverse[:, j] for j in range(dim))}
    for i, normal in enumerate(normals):
        if i in indices:
            continue
        partition = {-1: [], 0: [], 1: []}
        for r in rays:
            value = dot(r, normal)
            partition[(value > 0)-(value < 0)].append((r, value))
        new_rays = {r for r, _ in partition[0]+partition[1]}
        if partition[-1]:
            tight = {r: {i for i, row in enumerate(active) if dot(r, row) == 0}
                     for r in rays}
            for (left, pos) in partition[1]:
                for (right, neg) in partition[-1]:
                    face = tight[left] & tight[right]
                    if len(face) < dim-2:
                        continue
                    if any(face <= tight[third] for third in rays-{left, right}):
                        continue
                    new_rays.add(primitive([pos*r-neg*l for l, r in zip(left, right)]))
        active.append(normal)
        rays = new_rays
    assert all(dot(r, n) >= 0 for r in rays for n in normals)
    assert all(sp.Matrix([n for n in normals if dot(r, n) == 0]).rank() == dim-1 for r in rays)
    return sorted(rays)


def scan(data):
    fan = Fan(data["points"], data["cones"])
    dim = len(fan.rays)
    K = (1,)*dim
    toric = []
    for node in range(dim):
        boundary, gram = fan.surface_matrix(node)
        rank = gram.rank()
        toric.append({"index": node, "ray": fan.rays[node], "neighbors": boundary,
                      "gram_rank": rank, "picard_rank": len(boundary)-2,
                      "kernel_rank": len(boundary)-2-rank})
    basis = sorted(set(range(dim))-set(fan.cones[0]))
    normals = sorted({tuple(w[b] for b in basis) for w in fan.degrees.values()})
    rays = [tuple(dict(zip(basis, r)).get(i, 0) for i in range(dim)) for r in cone_rays(normals)]
    k2s = [fan.triple(K, K, r) for r in rays]
    ks2 = [fan.triple(K, r, r) for r in rays]
    isotropic = [r for r, square in zip(rays, ks2) if square == 0]
    # Nef rays are generators, and the mixed K intersection is nonnegative on every pair.
    mixed = [fan.triple(K, l, r) for l, r in combinations(rays, 2)]
    isotropic_mixed = [fan.triple(K, l, r) for l, r in combinations(isotropic, 2)]
    fibers = []
    for r in isotropic:
        s2 = [fan.triple(r, r, tuple(int(j == i) for j in range(dim))) for i in range(dim)]
        assert all(x == 0 for x in s2)
        # The nef polytope is a segment. Its lattice endpoints determine the toric map.
        vertices = sorted({tuple(-sp.Matrix([fan.rays[i] for i in c]).inv() *
                                 sp.Matrix([r[i] for i in c])) for c in fan.cones})
        assert len(vertices) == 2
        direction = primitive([y-x for x, y in zip(*vertices)])
        heights = [dot(direction, ray) for ray in fan.rays]
        assert all(len({heights[i] > 0 for i in c if heights[i]}) <= 1 for c in fan.cones)
        # The complete generic-fibre fan is the height-zero subfan, with every ray
        # a base ray. Restricting the corresponding toric divisors gives generators.
        fiber_rays = [i for i, h in enumerate(heights) if h == 0]
        assert all(fan.stars[i] & set(fiber_rays) for i in fiber_rays)
        fibers.append({"class": r, "map": direction, "polytope_endpoints": vertices,
                       "fiber_ray_indices": fiber_rays})
    return {"name": data["name"], "toric": toric, "nef_wall_rows": len(normals),
            "nef_rays": rays, "K_cube": fan.triple(K, K, K), "K_nef": min(map(sum, fan.degrees.values())) == 0,
            "K2S_on_rays": k2s, "KS2_on_rays": ks2, "min_mixed_K": min(mixed),
            "isotropic_mixed_K": isotropic_mixed, "fiber_classes": fibers}


def run():
    path = Path(__file__).parent / "inputs/hit_bases.json"
    return [scan(base) for base in json.loads(path.read_text())]
