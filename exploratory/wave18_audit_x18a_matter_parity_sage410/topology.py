"""Audit X18A probe 3 (fourfold): Euler number by torus fixed-point localization,
18A's closed Euler formula evaluated on the base ring (and tested against
localization on every intersecting stack assignment of Sage 410), and the
Hodge numbers from the Batyrev / Klemm-Lian-Roan-Yau polytope formulas.
Writes topology.json.  Exact arithmetic, own code.
"""
import json
from fractions import Fraction as Fr
from itertools import combinations
from pathlib import Path

from fivefold import Model
from linalg import rank, solve
from ring import Fan, load_base

HERE = Path(__file__).resolve().parent
TVEC = (7, -3, 11, 5, -13)  # generic cocharacter; checked non-degenerate below


def localize(fan, fn):
    """Sum over fixed points of fn(w) / prod(w), w = tangent weights at x_sigma.
    fn receives the dict {ray: weight} for rays of sigma (other rays restrict to 0)."""
    tot = Fr(0)
    for c in fan.cones:
        w = {n: Fr(sum(a * b for a, b in zip(fan._dual[(c, n)], TVEC))) for n in c}
        assert all(v != 0 for v in w.values())
        den = Fr(1)
        for v in w.values():
            den *= v
        tot += fn(w) / den
    return tot


def esym(vals, k):
    out = Fr(0)
    for s in combinations(vals, k):
        p = Fr(1)
        for v in s:
            p *= v
        out += p
    return out


def euler_and_c2sq(fan):
    def chi(w):
        v = list(w.values())
        K = sum(v)
        return K * (esym(v, 4) - K * esym(v, 3) + K * K * esym(v, 2))

    def c2sq(w):
        v = list(w.values())
        return sum(v) * esym(v, 2) ** 2

    return localize(fan, chi), localize(fan, c2sq)


def closed_formula(fan, a, b):
    """18A's chi/24 for S7 = S9 = Kbar with A = D_a, B = D_b (K means Kbar)."""
    n = len(fan.names)
    K = [1] * n
    A = [int(i == a) for i in range(n)]
    B = [int(i == b) for i in range(n)]

    def tri(x, y, z):
        return sum(x[i] * y[j] * z[k] * fan.intnum(tuple(sorted((f"b{i}", f"b{j}", f"b{k}"))))
                   for i in range(n) if x[i] for j in range(n) if y[j] for k in range(n) if z[k])

    Kc2 = sum(fan.intnum(tuple(sorted((f"b{i}", f"b{p}", f"b{q}"))))
              for i in range(n) for p, q in combinations(range(n), 2))
    return (tri(K, K, K) + Fr(1, 2) * Kc2 - Fr(3, 4) * tri(A, K, K) - Fr(5, 4) * tri(B, K, K)
            + Fr(1, 2) * tri(A, A, K) + tri(A, B, K) + Fr(9, 8) * tri(B, B, K)
            - Fr(1, 4) * tri(A, A, B) - Fr(1, 2) * tri(A, B, B) - Fr(1, 4) * tri(B, B, B))


def pairing(m, n):
    return sum(a * b for a, b in zip(m, n))


def batyrev(model):
    rays = model.fan.rays
    names = sorted(rays)
    delta_pts = model.anticanonical_points()
    # vertices of Delta = {m : <m, v> >= -1}: solve 5-subsets of saturated rays
    verts = set()
    for sub in combinations(names, 5):
        A = [list(rays[n]) for n in sub]
        if rank(A) < 5:
            continue
        sol, _ = solve(A, [Fr(-1)] * 5)
        if all(pairing(sol, rays[n]) >= -1 for n in names):
            verts.add(tuple(sol))
    reflexive = all(x.denominator == 1 for v in verts for x in v)
    verts = sorted(tuple(int(x) for x in v) for v in verts)
    # Delta* = conv(rays); its vertices are the rays not in the hull of the others
    # (test: a ray is a vertex iff it saturates a set of Delta vertices of rank 5)
    dverts = [n for n in names if rank([list(v) for v in verts if pairing(v, rays[n]) == -1]) == 5]
    # lattice points of Delta*
    box = range(-3, 4)
    from itertools import product
    dual_pts = [p for p in product(box, repeat=5) if all(pairing(v, p) >= -1 for v in verts)]
    assert all(max(abs(x) for x in p) < 3 for p in dual_pts)
    # faces of Delta as vertex sets: closure of facets (one facet per Delta* vertex)
    facets = {frozenset(i for i, v in enumerate(verts) if pairing(v, rays[n]) == -1) for n in dverts}
    faces = set(facets)
    frontier = set(facets)
    while frontier:
        new = set()
        for f in frontier:
            for g in facets:
                h = f & g
                if h and h not in faces:
                    new.add(h)
        faces |= new
        frontier = new

    def dim(face):
        pts = [verts[i] for i in face]
        return rank([[a - b for a, b in zip(p, pts[0])] for p in pts[1:]]) if len(pts) > 1 else 0

    def dual_set(face):  # Delta* vertices saturated by the whole face
        return frozenset(n for n in dverts if all(pairing(verts[i], rays[n]) == -1 for i in face))

    def lstar(face):
        ds = dual_set(face)
        return sum(1 for p in delta_pts if frozenset(n for n in dverts if pairing(p, rays[n]) == -1) == ds)

    def lstar_dual(face):
        return sum(1 for p in dual_pts if frozenset(i for i, v in enumerate(verts) if pairing(v, p) == -1) == face)

    info = [(dim(f), lstar(f), lstar_dual(f)) for f in faces]
    l_delta, l_dual = len(delta_pts), len(dual_pts)
    h11 = l_dual - 6 - sum(b for d, a, b in info if d == 0) + sum(a * b for d, a, b in info if d == 1)
    h31 = l_delta - 6 - sum(a for d, a, b in info if d == 4) + sum(a * b for d, a, b in info if d == 3)
    h21 = sum(a * b for d, a, b in info if d == 2)
    # crepant-resolution checks: every ray is a lattice point of Delta*, none in a
    # facet interior, and every maximal cone lies over a face of Delta*
    ray_set = {tuple(v) for v in rays.values()}
    facet_interior = [p for p in dual_pts if p != (0,) * 5 and
                      len({i for i, v in enumerate(verts) if pairing(v, p) == -1}) and
                      dim(frozenset(i for i, v in enumerate(verts) if pairing(v, p) == -1)) == 0]
    boundary_non_facet = [p for p in dual_pts if p != (0,) * 5 and p not in facet_interior]
    # -K_X nef: on every maximal cone the support function is given by a point of Delta
    cones_over_faces = all(any(all(pairing(m, rays[n]) == -1 for n in c) for m in delta_pts)
                           for c in model.fan.cones)
    same_newton = ray_set == set(boundary_non_facet)
    # Batyrev applies to the MPCP model of the same Delta; Y has the same generic Laurent
    # polynomial on the torus, so Y and that model are birational K-trivial varieties
    # with equal (stringy) Hodge numbers (Batyrev; Kontsevich).  Needs Delta reflexive.
    return {"batyrev_formulas_applicable": reflexive and same_newton,
            "minus_K_X_nef": cones_over_faces,
            "n_lattice_points_Delta": l_delta, "n_lattice_points_Delta_dual": l_dual,
            "n_vertices_Delta": len(verts), "n_vertices_Delta_dual": len(dverts), "reflexive": reflexive,
            "n_faces": len(faces), "h11": h11, "h21": h21, "h31": h31,
            "h22": 44 + 4 * h11 - 2 * h21 + 4 * h31, "chi_from_hodge": 6 * (8 + h11 + h31 - h21),
            "rays_are_lattice_points_of_Delta_dual": ray_set <= set(dual_pts),
            "rays_equal_boundary_points_not_in_facet_interiors": ray_set == set(boundary_non_facet),
            "facet_interior_points": len(facet_interior)}


def run():
    out = {}
    rays, cones, row = load_base(410)
    base = Fan({f"b{i}": r for i, r in enumerate(rays)}, [[f"b{i}" for i in c] for c in cones])
    tests = []
    for a in range(9):
        for b in range(9):
            if a == b or frozenset((f"b{a}", f"b{b}")) not in base.faces:
                continue
            mdl = Model(a, b, 410)
            chi, c2sq = euler_and_c2sq(mdl.fan)
            cf = closed_formula(base, a, b)
            tests.append({"W2": a, "W3": b, "chi_localization": str(chi), "c2sq_localization": str(c2sq),
                          "chi_closed_formula": str(24 * cf), "agree": chi == 24 * cf,
                          "c2sq_relation_3c2sq_minus_chi_1440": 3 * c2sq - chi == 1440})
    out["assignments_tested"] = len(tests)
    out["closed_formula_agrees_everywhere"] = all(t["agree"] for t in tests)
    out["euler_relation_holds_everywhere"] = all(t["c2sq_relation_3c2sq_minus_chi_1440"] for t in tests)
    out["per_assignment"] = tests
    for a, b in ((4, 6), (2, 3)):
        out[f"batyrev_{a}_{b}"] = batyrev(Model(a, b, 410))
    return out


if __name__ == "__main__":
    data = run()
    (HERE / "topology.json").write_text(json.dumps(data, indent=1, allow_nan=False, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in data.items() if k != "per_assignment"}, indent=1))
    print([(t["W2"], t["W3"], t["chi_localization"]) for t in data["per_assignment"]][:50])
