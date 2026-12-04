"""Reconstruct hypersurface intersections from the public FRST heights."""

import itertools as it
import json
import math
import sys
import tarfile
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh
from scipy.spatial import ConvexHull


def face_dimensions(points, dual):
    pair = points @ dual.T
    dimensions = []
    for row in pair:
        supporting = dual[row == -1]
        if not len(supporting):
            dimensions.append(4)
            continue
        differences = supporting - supporting[0]
        gram = differences.T @ differences
        rank = next(k for k in range(4, -1, -1)
                    if k == 0 or any(det(tuple(tuple(int(gram[i, j]) for j in S) for i in S))
                                     for S in it.combinations(range(4), k)))
        dimensions.append(3 - rank)
    return dimensions


def hodge(p, q):
    dim = face_dimensions(p, q)
    correction = sum(len(dual_face(row, p, q))-2
                     for row, d in zip(p, dim) if d == 2)
    return len(p) - 5 - dim.count(3) + correction


def dual_face(row, points, dual):
    support = dual[row @ dual.T == -1]
    primal_face = points[np.all(points @ support.T == -1, axis=1)]
    return dual[np.all(dual @ primal_face.T == -1, axis=1)]



@lru_cache(maxsize=None)
def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i * a * det(tuple(row[:i] + row[i+1:] for row in rows[1:]))
               for i, a in enumerate(rows[0]) if a)


def fan_intersections(points, heights):
    # Star lower facets of the lifted boundary points. Validate their support
    # exactly on the unlifted reflexive hull before using local wall relations.
    lifted = np.column_stack((points, heights))
    hull = ConvexHull(lifted, qhull_options="Qx")
    cones = {tuple(sorted(int(i) for i in s if i)) for s, eq in
             zip(hull.simplices, hull.equations) if 0 in s and eq[-2] < -1e-10}
    walls = defaultdict(list)
    for cone in cones:
        for wall in it.combinations(cone, 3):
            walls[wall].append(next(iter(set(cone) - set(wall))))
    assert all(len(extras) == 2 for extras in walls.values())
    pts = [tuple(map(int, p)) for p in points]
    tensor = {}
    for wall, (i, j) in walls.items():
        # The hypersurface class is the sum of all toric divisors. Work on
        # each side in rational Cartier coordinates, avoiding numerical degrees.
        left = tuple(pts[a] for a in (*wall, i))
        mult = det(left)
        rhs = pts[j]
        coeff = [Fraction(det(left[:k] + (rhs,) + left[k + 1:]), mult)
                 for k in range(4)]
        assert coeff[-1] < 0
        degree = (1 - sum(coeff)) / abs(det(tuple(pts[a] for a in (*wall, j))))
        if degree:
            assert degree.denominator == 1 and degree > 0
            tensor[wall] = int(degree)

    distinct = tensor.copy()
    rhs = defaultdict(lambda: [0, 0, 0, 0])
    for triple, value in distinct.items():
        for k in triple:
            i, j = sorted(set(triple) - {k})
            rhs[i, j] = [a - value * b for a, b in zip(rhs[i, j], pts[k])]
    for (i, j), r in rhs.items():
        pivot = next(((a, b) for a, b in it.combinations(range(4), 2)
                      if pts[i][a]*pts[j][b] != pts[i][b]*pts[j][a]), None)
        if pivot is None:
            assert not any(r)
            continue
        a, b = pivot
        denom = pts[i][a]*pts[j][b] - pts[i][b]*pts[j][a]
        x = Fraction(r[a]*pts[j][b] - r[b]*pts[j][a], denom)
        y = Fraction(pts[i][a]*r[b] - pts[i][b]*r[a], denom)
        assert list(x*np.array(pts[i], dtype=object) + y*np.array(pts[j], dtype=object)) == r
        assert x.denominator == y.denominator == 1
        if x:
            tensor[i, i, j] = int(x)
        if y:
            tensor[i, j, j] = int(y)
    for i in range(1, len(pts)):
        j = next(k for k, v in enumerate(pts[i]) if v)
        r = [-sum(pts[l][k]*tensor.get(tuple(sorted((i, i, l))), 0)
                  for l in range(1, len(pts)) if l != i) for k in range(4)]
        x = Fraction(r[j], pts[i][j])
        assert [x * a for a in pts[i]] == r and x.denominator == 1
        if x:
            tensor[i, i, i] = int(x)
    return cones, tensor


def signed_component_trials(triple, form, tau, c2, rays, gs, w0):
    """Bounded signed E51 + D_i - D_j search, with no assumption of effectivity."""
    e = 51
    tol = 1e-8
    log_inv = -math.log(w0)
    volumes = {i: tau[i]/(2 if i in (50, 51, 52) else 1) for i in rays}
    counts = {"expressions": 0, "positive_smaller_volume": 0, "rigidity_index": 0,
              "c6_commensurate": 0, "excluded_by_fixed_component": 0}
    survivors = []
    for i, j in it.permutations(rays, 2):
        counts["expressions"] += 1
        v = volumes[e] + tau[i] - tau[j]
        if not (tol < v < volumes[e] - tol):
            continue
        counts["positive_smaller_volume"] += 1
        lt = [(e, 1, True), (i, 1, False), (j, -1, False)]
        d3 = sum(Fraction(a[1]*b[1]*c[1]*triple.get(tuple(sorted((a[0], b[0], c[0]))), 0),
                          2 if a[2] or b[2] or c[2] else 1)
                 for a, b, c in it.product(lt, repeat=3))
        c2d = Fraction(int(c2[e]), 2) + int(c2[i]) - int(c2[j])
        if 2*d3+c2d != 12:
            continue
        counts["rigidity_index"] += 1
        action = 2*math.pi*(v-float(d3+c2d)/24)/(6*gs)
        if not 0 < action <= log_inv:
            continue
        counts["c6_commensurate"] += 1
        difference = form[i] - form[j]
        fixed = any(volumes[k] > v+tol and
                    (form[e, k]/2+difference[k]) < -tol for k in rays)
        # E2 stays disjoint from E1; its restrictions of toric classes
        # still equal one half of the intersection with the total D51.
        if fixed or difference[e]/2 < -tol:
            counts["excluded_by_fixed_component"] += 1
            continue
        survivors.append({"plus": i, "minus": j, "volume": float(v), "action": action})
    return {"counts": counts, "undecided_expressions": survivors}


def compute_geometry(archive, example):
    def rows(name, cast=int):
        member = f"anc/paper_data/{example}/{name}.dat"
        with archive.extractfile(member) as stream:
            return [[cast(x) for x in line.split(",")]
                    for line in stream.read().decode("ascii").splitlines()]
    p, q = np.array(rows("points")), np.array(rows("dual_points"))
    dimensions = face_dimensions(p, q)
    n = len(p) - 1 - dimensions.count(3)
    assert all(d != 3 for d in dimensions[:n+1])
    pp = p[:n + 1]
    cc, triple = fan_intersections(pp, rows("corrected_heights", float)[0][:n+1])
    assert all(np.any(np.all(pp[list(cone)] @ q.T == -1, axis=0)) for cone in cc)
    basis = rows("kklt_basis")[0]
    near = {i: set() for i in range(1, n+1)}
    for a, b, c in triple:
        for i, j in it.combinations({a, b, c}, 2):
            near[i].add(j)
            near[j].add(i)
    neighbors = [len(near[i].intersection(basis)) for i in near]
    direct = []
    # At a projective nef supporting face, D_i D_j J can vanish although
    # the intersection polynomial is nonzero globally. This inventory uses
    # a generic interior J.
    for i in range(1, n+1):
        if dimensions[i] != 2:
            continue
        edge = dual_face(p[i], p, q)
        if len(edge) > 2:
            # Under each coordinate reflection test the sign of the edge
            # Laurent parameter generating the restricted hypersurface.
            differences = edge - edge[0]
            step = min((d for d in differences if np.any(d)), key=lambda d: d @ d)
            odd = [j for j in range(1, n+1) if int(p[j] @ step) % 2]
            direct.append({"ray": i, "components": len(edge)-1,
                           "in_basis": i in basis, "odd_reflections": odd})

    heights = np.array(rows("corrected_heights", float)[0][:n+1])
    # CYTools heights are divisor coefficients up to adding a global linear
    # function. Contract exact triple numbers with their real values.
    form = np.zeros((n+1, n+1))
    for indices, value in triple.items():
        for i, j, k in set(it.permutations(indices)):
            form[i, j] += value * heights[k]
    c2 = np.zeros(n+1, dtype=int)
    for indices, value in triple.items():
        for i, j, k in set(it.permutations(indices)):
            if j < k:
                c2[i] += value
    tau = form @ heights / 2
    volume = heights @ tau / 3
    g = rows("g_s", float)[0][0]
    flux_cover = -sum(m*k for m, k in zip(rows("M_vec")[0], rows("K_vec")[0]))
    h11, h21 = hodge(p, q), hodge(q, p)
    result = {"hodge": [h11, h21], "both_favorable": n-4 == h11 and
              len(q)-5-face_dimensions(q, p).count(3) == h21, "rays": n,
              "cones": len(cc), "nonzero_triples": len(triple),
              "basis_count": len(basis), "meet_counts": neighbors,
              "cover_flux": flux_cover, "mobile": (h11+h21+2-flux_cover)//2,
              "classical_volume": float(volume), "split": direct}
    # Among nonnegative sums of toric components, superpotential actions
    # are additive at the classical point, so the one-component candidate
    # is a lower bound for charges in the D51 difference direction.
    for split in direct:
        i = split["ray"]
        factor = split["components"]
        split["component_tau"] = float(tau[i]/factor)
        chi = Fraction(int(c2[i]) + triple.get((i, i, i), 0), factor)
        split["component_euler"] = str(chi)
        split["c_in_basis"] = rows("target_volumes")[0][basis.index(i)] if i in basis else None
        if i == 51:
            action = 2*math.pi*(split["component_tau"]-float(chi)/24)/(6*g)
            split["c6_action"] = action
            split["action_to_log_inv_w0"] = action / -math.log(abs(rows("W_0", float)[0][0]))
    if any(split["ray"] == 51 for split in direct):
        result["signed_D51_trials"] = signed_component_trials(
            triple, form, tau, c2, range(1, n+1), g, abs(rows("W_0", float)[0][0]))
    if h11 == len(basis):
        # Classical Kähler metric and Hessian via the SUSY fermion mass
        # formula at the reported solution, dropping the K corrections.
        v = np.linalg.lstsq(np.column_stack((np.eye(n+1)[:, basis], pp)), heights, rcond=None)[0][:h11]
        block = form[np.ix_(basis, basis)]
        target = tau[basis]
        c = np.array(rows("target_volumes")[0])
        assert set(c) == {1, 6}
        a = 2*math.pi/(g*c)
        metric = (-np.linalg.inv(block)/volume + np.outer(v, v)/(2*volume**2))/4
        k = -v/(2*volume)
        fermion = metric - np.outer(k, k) + np.diag(a*k)
        lam = np.abs(eigh(fermion, metric, eigvals_only=True))
        result["tree_hessian_spot_l2_min"] = float(np.min(lam**2 - lam - 2))
        result["condensate_rank"] = int(np.count_nonzero(c == 6))
        result["volume_coordinate_residual"] = float(np.max(np.abs(block @ v/2-target)))
    return result


if __name__ == "__main__":
    with tarfile.open(sys.argv[1], "r:gz") as archive:
        result = {key: compute_geometry(archive, key)
                  for key in ("7-51-13590", "5-113-4627-main")}
    print(json.dumps(result, indent=2, allow_nan=False))
