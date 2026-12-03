"""Exact geometry of the toric base P39 (Task 1, base part).

Computes: fan checks (complete, unimodular, regular), intersection ring,
c2(B), Kbar^3, Kbar^2.D_i, wall curves (Mori generators), nef/Kahler cone
generators by exact double description, a positive Kahler-cone volume point,
reflexive-polytope data used by the Batyrev Hodge formulas, and per-divisor
cohomology data chi(O_D), h^i(O_D).
"""
from __future__ import annotations

from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product

import toric_core as tc

N = 11
RAYS = tc.P39_RAYS
SR = tc.P39_SR


@lru_cache(None)
def cones():
    return tuple(tc.max_cones_from_sr(N, SR, 3))


def check_fan():
    cs = cones()
    out = {"n_max_cones": len(cs)}
    dets = [tc.det3(*[RAYS[i - 1] for i in c]) for c in cs]
    out["all_unimodular"] = all(abs(d) == 1 for d in dets)
    # completeness: every 2-face is shared by exactly two maximal cones lying on opposite sides
    faces = {}
    for c in cs:
        for f in combinations(c, 2):
            faces.setdefault(f, []).append(c)
    out["n_walls"] = len(faces)
    ok = True
    for f, cl in faces.items():
        if len(cl) != 2:
            ok = False
            continue
        a, b = [RAYS[i - 1] for i in f]
        others = [[x for x in c if x not in f][0] for c in cl]
        s = [tc.det3(a, b, RAYS[o - 1]) for o in others]
        if not (s[0] * s[1] < 0):
            ok = False
    out["every_wall_two_sided"] = ok
    # Euler characteristic of the sphere: V - E + F = 2
    out["euler_sphere"] = N - len(faces) + len(cs)
    return out


@lru_cache(None)
def intersections():
    return tc.top_intersections(RAYS, cones(), 3)


def integrate(p):
    I = intersections()
    s = Fr(0)
    for k, v in p.items():
        if sum(k) == 3:
            s += v * I[k]
    return s


def D(i, c=1):
    return tc.p_var(i - 1, N, c)


def Kbar():
    return tc.p_add(*[D(i) for i in range(1, N + 1)])


def c2():
    # c(B) = prod (1 + D_i): c2 = e2(D)
    out = {}
    for i, j in combinations(range(1, N + 1), 2):
        out = tc.p_add(out, tc.p_mul(D(i), D(j)))
    return out


def linear_relations():
    """Rows m = e_k: sum_i <e_k, v_i> D_i = 0."""
    return [[RAYS[i][k] for i in range(N)] for k in range(3)]


def wall_curves():
    """For each interior wall tau=(i,j) between cones (i,j,k),(i,j,l):
    curve class C_tau with C.D_k = C.D_l = 1 (unimodular), C.D_i, C.D_j from
    v_k + v_l + a v_i + b v_j = 0.  Returns list of (tau, vector of C.D_1..11)."""
    faces = {}
    for c in cones():
        for f in combinations(c, 2):
            faces.setdefault(f, []).append(c)
    out = []
    for f, cl in sorted(faces.items()):
        k, l = [[x for x in c if x not in f][0] for c in cl]
        vi, vj, vk, vl = [RAYS[t - 1] for t in (f[0], f[1], k, l)]
        # solve vk + vl + a vi + b vj = 0
        s = [vk[t] + vl[t] for t in range(3)]
        sol = None
        for a in range(-12, 13):
            for b in range(-12, 13):
                if all(s[t] + a * vi[t] + b * vj[t] == 0 for t in range(3)):
                    sol = (a, b)
        assert sol is not None
        vec = [0] * N
        vec[k - 1] = 1
        vec[l - 1] = 1
        vec[f[0] - 1] = sol[0]
        vec[f[1] - 1] = sol[1]
        # cross-check against intersection numbers: C_tau = D_i D_j
        for t in range(1, N + 1):
            assert integrate(tc.p_mul(tc.p_mul(D(f[0]), D(f[1])), D(t))) == vec[t - 1]
        out.append((f, vec))
    return out


# Picard basis: the grading columns give classes in Z^8 (rows of P39_GRADING).
def class_vector(i):
    return [row[i - 1] for row in tc.P39_GRADING]


def divisor_from_class(cvec):
    """A torus-invariant divisor representing a Z^8 class: D1,D5..D11 are unit vectors."""
    basis = [1, 5, 6, 7, 8, 9, 10, 11]
    a = [0] * N
    for coef, idx in zip(cvec, basis):
        a[idx - 1] = coef
    return a


def double_description(ineqs, dim):
    """Extreme rays of the pointed cone {x : a.x >= 0 for a in ineqs} (exact)."""
    ineqs = [[Fr(x) for x in a] for a in ineqs]
    # pick dim independent inequalities to start
    chosen = []
    for a in ineqs:
        if tc.rank_q(chosen + [a], dim) > len(chosen):
            chosen.append(a)
        if len(chosen) == dim:
            break
    assert len(chosen) == dim, "cone not pointed"
    # rays of simplicial cone: columns of inverse of chosen matrix
    M = [row + [Fr(int(i == j)) for j in range(dim)] for i, row in enumerate(chosen)]
    R, piv = tc.rref(M, 2 * dim)
    inv = [r[dim:] for r in R]
    rays = [[inv[i][j] for i in range(dim)] for j in range(dim)]
    processed = list(chosen)
    for a in ineqs:
        if a in processed:
            continue
        vals = [sum(x * y for x, y in zip(a, r)) for r in rays]
        pos = [r for r, v in zip(rays, vals) if v > 0]
        zer = [r for r, v in zip(rays, vals) if v == 0]
        neg = [(r, v) for r, v in zip(rays, vals) if v < 0]
        new = pos + zer
        posv = [(r, v) for r, v in zip(rays, vals) if v > 0]
        for (p, vp) in posv:
            tp = {i for i, b in enumerate(processed) if sum(x * y for x, y in zip(b, p)) == 0}
            for (n, vn) in neg:
                tn = {i for i, b in enumerate(processed) if sum(x * y for x, y in zip(b, n)) == 0}
                common = tp & tn
                if len(common) < dim - 2:
                    continue
                if tc.rank_q([processed[i] for i in common], dim) != dim - 2:
                    continue
                r = [-vn * x + vp * y for x, y in zip(p, n)]
                new.append(r)
        processed.append(a)
        # normalize to primitive integer vectors and deduplicate
        uniq = {}
        for r in new:
            den = 1
            for x in r:
                den = den * x.denominator // tc.gcd(den, x.denominator)
            iv = [int(x * den) for x in r]
            g = tc.lattice_gcd(iv)
            iv = tuple(x // g for x in iv)
            uniq[iv] = [Fr(x) for x in iv]
        rays = list(uniq.values())
    return sorted(tuple(int(x) for x in r) for r in rays)


def mori_and_kahler():
    walls = wall_curves()
    # curve classes as functionals on the Z^8 Picard basis (D1,D5..D11)
    basis = [1, 5, 6, 7, 8, 9, 10, 11]
    # C . (class vector c) = sum_b c_b (C . D_basis_b)
    curve_on_basis = []
    for f, vec in walls:
        curve_on_basis.append(tuple(vec[b - 1] for b in basis))
    uniq_curves = sorted(set(curve_on_basis))
    nef_rays = double_description([list(c) for c in uniq_curves], 8)
    # Mori cone generators = extreme rays of dual of the nef cone
    mori_rays = double_description([list(r) for r in nef_rays], 8)
    return {"walls": walls, "curves_on_basis": uniq_curves, "nef_generators": nef_rays,
            "mori_generators": mori_rays}


def kahler_point():
    """J = sum of nef generators: interior point (if nef cone full-dimensional)."""
    mk = mori_and_kahler()
    J = [sum(r[k] for r in mk["nef_generators"]) for k in range(8)]
    a = divisor_from_class(J)
    Jp = tc.p_add(*[D(i, a[i - 1]) for i in range(1, N + 1) if a[i - 1]])
    curve_vols = [sum(c * j for c, j in zip(curve, J)) for curve in mk["curves_on_basis"]]
    vol6 = integrate(tc.p_pow(Jp, 3, N))
    # divisor volumes 1/2 D_i J^2 and surface checks
    dvol = {f"D{i}": integrate(tc.p_mul(D(i), tc.p_pow(Jp, 2, N))) / 2 for i in range(1, N + 1)}
    return {"J_class_Z8": J, "J_divisor": a, "J3": vol6, "volume": vol6 / 6,
            "min_curve_volume": min(curve_vols), "divisor_volumes": dvol}


# ---------------------------------------------------------------------------
# Reflexive polytope data
# ---------------------------------------------------------------------------
def facets_of(points):
    """Facets of a 3d lattice polytope with the origin in its interior.
    Returns list of (m, set of point indices) with <m,p> = -1 normalized if possible."""
    pts = [tuple(p) for p in points]
    facets = {}
    for a, b, c in combinations(range(len(pts)), 3):
        u = [pts[b][k] - pts[a][k] for k in range(3)]
        v = [pts[c][k] - pts[a][k] for k in range(3)]
        nrm = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        if nrm == [0, 0, 0]:
            continue
        h = tc.dot(nrm, pts[a])
        if h == 0:
            continue
        if h > 0:
            nrm = [-x for x in nrm]
            h = -h
        vals = [tc.dot(nrm, p) for p in pts]
        if all(x >= h for x in vals):
            on = frozenset(i for i, x in enumerate(vals) if x == h)
            m = tuple(Fr(x, -h) for x in nrm)
            facets[on] = m
    return [(m, on) for on, m in facets.items()]


def polytope_data():
    origin = (0, 0, 0)
    fac = facets_of(RAYS)
    reflexive = all(x.denominator == 1 for m, _ in fac for x in m)
    ms = [tuple(int(x) for x in m) for m, _ in fac]
    # lattice points of Delta (N-side): in polytope iff <m_F, p> >= -1 for all facets
    box = range(-4, 5)
    pts_N = [p for p in product(box, repeat=3) if all(tc.dot(m, p) >= -1 for m in ms)]
    # dual polytope (M-side): <m, v_i> >= -1 for all rays
    boxm = range(-12, 13)
    pts_M = [m for m in product(boxm, repeat=3) if all(tc.dot(m, v) >= -1 for v in RAYS)]
    # classify rays: number of facets containing each ray
    nfac = {i + 1: sum(1 for _, on in fac if i in on) for i in range(N)}
    vertices = [i for i, k in nfac.items() if k >= 3]
    # facet-interior / edge-interior rays
    edges = set()
    for (m1, on1), (m2, on2) in combinations(fac, 2):
        common = on1 & on2
        if len(common) >= 2:
            edges.add(common)
    edge_interior = [i for i in range(1, N + 1) if nfac[i] == 2]
    facet_interior = [i for i in range(1, N + 1) if nfac[i] == 1]
    # Batyrev sums.  Facets of Delta_M <-> vertices of Delta_N, etc.
    # l*(facet of Delta_N) = number of rays interior to that facet
    lstar_facets_N = [sum(1 for i in facet_interior if (i - 1) in on) for _, on in fac]
    # edges of Delta_N with endpoints (vertices) and interior points
    edge_list = []
    for e in edges:
        vs = [i + 1 for i in e if (i + 1) in vertices]
        inner = [i + 1 for i in e if (i + 1) not in vertices]
        edge_list.append((tuple(sorted(vs)), tuple(sorted(inner)), e))
    # dual edges in Delta_M: the two facets of Delta_N containing edge e -> two vertices of Delta_M
    lstar_pairs = []
    for vs, inner, e in edge_list:
        fs = [m for m, on in fac if e <= on]
        assert len(fs) == 2
        d = [int(fs[0][k] - fs[1][k]) for k in range(3)]
        lstar_M_edge = tc.lattice_gcd(d) - 1
        lstar_pairs.append((len(inner), lstar_M_edge))
    # facets of Delta_M <-> vertices of Delta_N ; l*(facet of Delta_M) = interior lattice points
    lstar_facets_M = []
    for vtx in vertices:
        v = RAYS[vtx - 1]
        on = [m for m in pts_M if tc.dot(m, v) == -1]
        # interior to the facet: not on any other facet of Delta_M
        inner = [m for m in on if all(tc.dot(m, RAYS[w - 1]) > -1 for w in vertices if w != vtx)]
        lstar_facets_M.append(len(inner))
    return {
        "reflexive": reflexive,
        "n_facets_N": len(fac),
        "lattice_points_N": len(pts_N),
        "lattice_points_M": len(pts_M),
        "interior_points_N": [p for p in pts_N if all(tc.dot(m, p) > -1 for m in ms)],
        "vertices": vertices,
        "edge_interior_rays": edge_interior,
        "facet_interior_rays": facet_interior,
        "lstar_facets_N": lstar_facets_N,
        "lstar_facets_M": lstar_facets_M,
        "edge_pairs_lstarN_lstarM": lstar_pairs,
        "M_points": pts_M,
        "facet_normals": ms,
    }


# ---------------------------------------------------------------------------
# Toric surfaces D_i: chi(O_D), h^0(N_D) etc.
# ---------------------------------------------------------------------------
def divisor_topology(i):
    Di = D(i)
    K = Kbar()
    # chi(O_D) = int_D td(D) = (1/12) int_D (c1(D)^2 + c2(D)); c(D) = c(B)/(1+D) on D
    c1D = tc.p_add(K, tc.p_scale(Di, -1))
    c2D = tc.p_add(c2(), tc.p_scale(tc.p_mul(c1D, Di), -1))
    chi = (integrate(tc.p_mul(Di, tc.p_mul(c1D, c1D))) + integrate(tc.p_mul(Di, c2D))) / 12
    euler = integrate(tc.p_mul(Di, c2D))
    return {
        "chi_O_D": chi,
        "euler_top": euler,
        "D3": integrate(tc.p_pow(Di, 3, N)),
        "D2_Kbar": integrate(tc.p_mul(tc.p_mul(Di, Di), K)),
        "D_Kbar2": integrate(tc.p_mul(Di, tc.p_mul(K, K))),
        "D_c2": integrate(tc.p_mul(Di, c2())),
    }


def summary():
    tc.check_rays()
    fan = check_fan()
    K = Kbar()
    out = {"fan": fan}
    out["Kbar3"] = integrate(tc.p_pow(K, 3, N))
    out["c1c2"] = integrate(tc.p_mul(K, c2()))
    out["Kbar2_D"] = {f"D{i}": integrate(tc.p_mul(D(i), tc.p_mul(K, K))) for i in range(1, N + 1)}
    out["c2_D"] = {f"D{i}": integrate(tc.p_mul(D(i), c2())) for i in range(1, N + 1)}
    out["h11_B"] = N - 3
    return out


if __name__ == "__main__":
    import json
    s = summary()
    print(json.dumps({k: (str(v) if not isinstance(v, (dict, list, int)) else v) for k, v in s.items()}, default=str, indent=1))
    mk = mori_and_kahler()
    print("n distinct wall curves", len(mk["curves_on_basis"]))
    print("nef generators", len(mk["nef_generators"]), mk["nef_generators"])
    print("mori generators", len(mk["mori_generators"]))
    print(kahler_point())
    pd = polytope_data()
    print({k: v for k, v in pd.items() if k != "M_points"})
    for i in range(1, N + 1):
        print(i, divisor_topology(i))
