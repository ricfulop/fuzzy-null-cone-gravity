"""Rebuild PFV inputs from the pinned public sources. No candidate enumeration."""

import csv
from fractions import Fraction as F
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
import sys
import tarfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from decoder import mmns_row, mmns_table
from geometry import (charge_rank, cone_wall_data, det, det_fast, dot,
                      face_dimension, lattice_invariants, primitive, rank,
                      triple_intersections, verify_wall_degrees)
from ambient import adjacent_fans, inequalities


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def pin(name, path):
    with (ROOT / "sources.tsv").open() as handle:
        sources = {row["key"]: row for row in csv.DictReader(handle, delimiter="\t")}
    if hashlib.sha256(path.read_bytes()).hexdigest() != sources[name]["sha256_or_version"]:
        raise ValueError(f"Digest mismatch for {name}")
    return path


def matrix_product(a, b):
    return [[dot(row, column) for column in zip(*b)] for row in a]


def two_face_normals(points, walls, support, basis):
    """Require convexity on the triangulated two-faces controlling the CY phase."""
    normals = set()
    for triangle in walls:
        dual_edge = set.intersection(*(support[i] for i in triangle))
        if len(dual_edge) < 2:
            continue
        plane_rows = [points[i] for i in triangle]
        for columns in combinations(range(4), 3):
            area_matrix = [[row[j] for j in columns] for row in plane_rows]
            determinant = det(area_matrix)
            if determinant:
                break
        else:
            raise ValueError("degenerate face triangle")
        for i, covectors in enumerate(support):
            if i in triangle or not dual_edge <= covectors:
                continue
            projected = [points[i][j] for j in columns]
            numerators = [det(area_matrix[:t] + [projected] + area_matrix[t+1:])
                          for t in range(3)]
            if any(dot(numerators, column) != determinant * x
                   for column, x in zip(zip(*plane_rows), points[i])):
                raise ValueError("two-face support outside affine plane")
            normal = [(determinant * (i == b)
                       - sum(v for t, v in zip(triangle, numerators) if t == b))
                      * (1 if determinant > 0 else -1) for b in basis]
            normals.add(primitive(normal))
    return sorted(normals)


def period_data(points, walls, support, active, basis, transform):
    """Cup product, c2, and rational convexity rows in the chosen integral frame."""
    triples = triple_intersections(points, support, walls, active)
    verify_wall_degrees(points, walls, triples)
    def cubic(a, b, c):
        return triples.get(tuple(sorted((a, b, c))), 0)

    native = [[[cubic(a,b,c) for c in basis] for b in basis] for a in basis]
    first = [[[dot(row, [native[i][j][k] for i in range(5)])
               for k in range(5)] for j in range(5)] for row in transform]
    second = [matrix_product(transform, values) for values in first]
    cubic_tensor = [matrix_product(values, list(zip(*transform))) for values in second]
    c2_native = [sum(cubic(a,b,c) for b,c in combinations(active, 2)) for a in basis]
    normals = [primitive([dot(row, n) for row in transform])
               for n in two_face_normals(points, walls, support, basis)]
    # D_i D_j is effective whenever its numerical class is nonzero and i != j.
    curve_rows = set()
    for i, j in combinations(active, 2):
        q = [cubic(i,j,a) for a in basis]
        if any(q):
            curve_rows.add(primitive([dot(row,q) for row in transform]))
    return (cubic_tensor, [dot(row,c2_native) for row in transform],
            sorted(set(normals)), sorted(curve_rows))


def ambient_chambers(points, polar, cones, support, active, basis, transform):
    def cy_skeleton(fan):
        return {face for cone in fan for face in combinations(cone,3)
                if len(set.intersection(*(support[i] for i in face))) > 1}

    initial = cy_skeleton(cones)
    queue = [cones]
    seen = {tuple(cones)}
    exports = []
    for fan in queue:
        native = inequalities(points, fan, active, basis)
        normals = sorted({primitive([dot(row,n) for row in transform]) for n in native})
        exports.append({"cones": fan, "normals": normals})
        if len(queue) >= 24:
            continue
        for adjacent in adjacent_fans(points, polar, active, basis, native):
            if tuple(adjacent) not in seen and cy_skeleton(adjacent) == initial:
                queue.append(adjacent)
                seen.add(tuple(adjacent))
                if len(queue) == 24:
                    break
    return exports


def flux_matrix(cubic, m):
    return [[dot(row, m) for row in block] for block in cubic]


def choose_native_basis(points, walls, support, active, transform, q0, m, k, p):
    """Recover the source's ordered prime-divisor basis using its conifold record."""
    if not walls:
        raise ValueError("no mirror walls")
    triples = triple_intersections(points, support, walls, active)
    actual = {tuple(primitive(row)) for row in two_face_normals(points, walls, support, active)}
    actual |= {tuple(-x for x in row) for row in actual}
    matches = []
    from itertools import permutations
    for nonbasis in combinations(active, 4):
        if abs(det([points[i] for i in nonbasis])) != 1:
            continue
        for basis in permutations(set(active) - set(nonbasis)):
            # Compare the known conifold ray against exact rows in the proposed basis.
            if not any(tuple(row[active.index(i)] for i in basis) == tuple(q0)
                       for row in actual):
                continue
            to_native = list(zip(*transform))
            m_native = [dot(row, m) for row in to_native]
            p_native = [dot(row, p) for row in to_native]
            native_k = [sum(triples.get(tuple(sorted((a,b,c))), 0)*mb*pc
                            for b, mb in zip(basis, m_native)
                            for c, pc in zip(basis, p_native)) for a in basis]
            if [dot(row, native_k) for row in transform][1:] == k[1:]:
                matches.append(basis)
    if not matches:
        raise ValueError("no primitive basis matches the control")
    records = [period_data(points, walls, support, active, basis, transform)
               for basis in matches]
    if any(row != records[0] for row in records):
        raise ValueError(f"source frame is ambiguous: {matches}")
    return sorted(matches), records[0]


def mmns_seed(table, name):
    r = mmns_row(table, name)
    points = [tuple(map(int, row)) for row in r["dual points"]]
    polar = [tuple(map(int, row)) for row in r["points"]]
    # Published heights cover origin and CY-active points in data order.
    heights = [int(v) for v in r["mirror heights"]]
    cones, walls, _, support, active, split, hodge = cone_wall_data(points, polar, heights)
    if split or hodge != 5:
        raise ValueError("expected a favorable five-modulus mirror")
    transform = [list(map(int, row)) for row in r["basis transformation"]]
    q0 = list(map(int, r["conifold curve"]))
    if abs(det_fast(transform)) != 1 or [dot(row, q0) for row in transform] != [1,0,0,0,0]:
        raise ValueError("invalid integral conifold frame")
    m, k = [list(map(int, r[field])) for field in ["M vector", "K vector"]]
    p = [F(float(x)).limit_denominator(10**6) for x in r["P vector"]]
    bases, (cubic, c2, normals, curves) = choose_native_basis(
        points, walls, support, active, transform, q0, m, k, p)
    ambient = ambient_chambers(points, polar, cones, support, active, bases[0], transform)
    phases = {}
    for state in ("AdS", "dS"):
        audit = json.loads((ROOT / "inputs" / f"{name}_{state}.json").read_text())
        o3_rows = [list(map(int, row)) for row in r["O3s"]]
        o7 = sorted(map(int, r["O7s"]))
        active_x = list(range(1, audit["fan"]["active_rays"]+1))
        if o7 != audit["lefschetz"]["o7_rays"]:
            raise ValueError("published orientifold differs from audit")
        o3 = sum(row[3] for row in o3_rows)
        chi_o7 = sum(entry[1] for entry in audit["o7_euler"])
        total = o3 + chi_o7
        h11, h21 = audit["h11"], audit["h21"]
        if total != 2 * (2+h11+h21) or total % 4:
            raise ValueError("orientifold tadpole mismatch")
        bits = [[x % 2 for x in polar[i]] for i in o7]
        if any(item != bits[0] for item in bits):
            raise ValueError("O7 list is inconsistent with torus sign")
        published = sorted(map(int, r[f"pure rigids {state}"]))
        forbidden = {82,86,87} if name == "orome" else set()
        retained = sorted(set(published) - forbidden)
        marks = []
        if name == "orome":
            for mark in audit["marks"]:
                disjoint = sorted(set(retained) - set(mark["gram_rays"]))
                neutral = charge_rank(polar, active_x, disjoint)
                marks.append({"ray": mark["ray"], "r": len(rank(mark["gram"])),
                              "surface_degree": mark["S3"], "neutral_rank": neutral,
                              "neutral_support": disjoint,
                              "native_neutral_rank": mark["d_pub"],
                              "contraction": mark["contraction"]["status"],
                              "fixed_O7_rays": sorted(set(o7).intersection(mark["gram_rays"]))})
        phases[state] = dict(fan=audit["fan"], h11=h11, h21=h21, torus_involution=bits[0],
                             o3_count=o3, o3_rows=o3_rows, o7_euler=audit["o7_euler"],
                             chi_o7=chi_o7, L=total//4, published_condensers=published,
                             retained_condensers=retained, marks=marks)
    return dict(phases=phases, cubic=cubic, c2=c2, cone_normals=normals, curve_normals=curves,
                ambient_chambers=ambient, basis_candidates=bases,
                mirror_cones=cones, conifold_basis_transform=transform, ncf=2,
                M=m, K=k, p=list(map(str,p)))


def dkmmr_seed():
    archive = pin("dkmmr", ROOT / "downloads" / "dkmmr" / "src.tar.gz")
    with tarfile.open(archive, "r:gz") as source:
        def table(key):
            path = f"anc/paper_data/5-113-4627-main/{key}.dat"
            with source.extractfile(path) as handle:
                return [[int(s) for s in row.split(",")] for row in handle.read().decode().splitlines()]
        points, polar = [[tuple(row) for row in table(key)] for key in ("dual_points","points")]
        support, active, split, hodge = lattice_invariants(points, polar)
        basis = [1,2,3,4,5]
        if split or hodge != 5 or abs(det([points[i] for i in active if i not in basis])) != 1:
            raise ValueError("control basis is not integral and favorable")
        walls = {}
        cones = sorted(tuple(sorted(set(row)-{0})) for row in table("dual_simplices"))
        for cone in cones:
            for wall in combinations(cone,3):
                walls.setdefault(wall,[]).append(next(i for i in cone if i not in wall))
        identity = [[int(i==j) for j in range(5)] for i in range(5)]
        cubic, c2, normals, curves = period_data(points, walls, support, active, basis, identity)
        ambient = ambient_chambers(points, polar, cones, support, active, basis, identity)
        m,k = [table(f"{x}_vec")[0] for x in ("M","K")]
    return dict(cubic=cubic, c2=c2, cone_normals=normals, curve_normals=curves,
                ambient_chambers=ambient, M=m, K=k, ncf=0, L=60)


if __name__ == "__main__":
    table = mmns_table(pin("mmns", ROOT / "downloads" / "mmns" / "data.p"))
    seeds = {name: mmns_seed(table, name) for name in ("orome","aule")}
    seeds["dkmmr"] = dkmmr_seed()
    write_json(ROOT / "inputs" / "period_geometry.json", seeds)
