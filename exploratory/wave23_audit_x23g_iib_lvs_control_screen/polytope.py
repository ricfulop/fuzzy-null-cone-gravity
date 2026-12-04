"""Polytope-level checks for the (11,491) lead (auditor code, exact integers).

* facets and 2-faces of conv(rays), and the number of fine triangulations of every
  2-face (2-face triangulations fix the CY hypersurface's intersection ring);
* compatibility of the fan with the projection onto the base F_12 (so that the genus-one
  fibration is a morphism in the published phase);
* the Hirzebruch type of each rigid divisor from its restricted intersection numbers.
"""
from fractions import Fraction as F
from itertools import combinations

from toric import det


def hyperplane(points):
    """Integer normal n and offset c with <n,p> = c on four affinely independent points."""
    p0 = points[0]
    rows = [[a - b for a, b in zip(p, p0)] for p in points[1:]]
    # normal = generalized cross product of three 4-vectors
    n = []
    for k in range(4):
        minor = [[r[j] for j in range(4) if j != k] for r in rows]
        n.append(((-1) ** k) * det(minor))
    if all(x == 0 for x in n):
        return None
    from math import gcd
    g = 0
    for x in n:
        g = gcd(g, int(x))
    n = [int(x) // g for x in n]
    c = sum(a * b for a, b in zip(n, p0))
    return tuple(n), c


def facets(points):
    out = {}
    for quad in combinations(range(len(points)), 4):
        h = hyperplane([points[i] for i in quad])
        if h is None:
            continue
        n, c = h
        vals = [sum(a * b for a, b in zip(n, p)) for p in points]
        if all(v <= c for v in vals):
            key = (n, c)
        elif all(v >= c for v in vals):
            key = (tuple(-x for x in n), -c)
        else:
            continue
        nn, cc = key
        out[key] = frozenset(i for i, p in enumerate(points)
                             if sum(a * b for a, b in zip(nn, p)) == cc)
    return out


def affine_rank(pts):
    if len(pts) <= 1:
        return 0
    p0 = pts[0]
    M = [[F(a - b) for a, b in zip(p, p0)] for p in pts[1:]]
    r = 0
    cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


def two_faces(points):
    fs = list(facets(points).values())
    faces = set()
    for a, b in combinations(fs, 2):
        common = a & b
        if len(common) >= 3 and affine_rank([points[i] for i in sorted(common)]) == 2:
            faces.add(frozenset(common))
    # keep maximal ones (intersections of two facets that are genuinely 2-dimensional)
    return sorted((sorted(f) for f in faces), key=lambda x: (len(x), x))


def planar_coords(pts):
    """Integer 2D affine coordinates for coplanar 4D points (via two independent directions)."""
    p0 = pts[0]
    diffs = [[a - b for a, b in zip(p, p0)] for p in pts]
    basis = []
    for d in diffs:
        if any(d) and affine_rank([[0] * 4] + basis + [d]) > len(basis):
            basis.append(d)
        if len(basis) == 2:
            break
    # coordinates by solving d = x b1 + y b2 (exact)
    b1, b2 = basis
    out = []
    for d in diffs:
        # choose two coordinates where b1, b2 are independent
        for i, j in combinations(range(4), 2):
            D = b1[i] * b2[j] - b1[j] * b2[i]
            if D != 0:
                x = F(d[i] * b2[j] - d[j] * b2[i], D)
                y = F(b1[i] * d[j] - b1[j] * d[i], D)
                out.append((x, y))
                break
    return out


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def in_triangle_closed(p, t):
    a, b, c = t
    d1, d2, d3 = cross(a, b, p), cross(b, c, p), cross(c, a, p)
    neg = d1 < 0 or d2 < 0 or d3 < 0
    pos = d1 > 0 or d2 > 0 or d3 > 0
    return not (neg and pos)


def segments_cross(p1, p2, q1, q2):
    d1, d2 = cross(q1, q2, p1), cross(q1, q2, p2)
    d3, d4 = cross(p1, p2, q1), cross(p1, p2, q2)
    return d1 * d2 < 0 and d3 * d4 < 0


def fine_triangulations(pts2):
    """Number of fine triangulations (all points used) of a planar point configuration."""
    n = len(pts2)
    hull_area = F(0)
    # convex hull area via gift wrapping on exact points
    pts = sorted(set(pts2))
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    for i in range(len(hull)):
        a, b = hull[i], hull[(i + 1) % len(hull)]
        hull_area += a[0] * b[1] - a[1] * b[0]
    hull_area = abs(hull_area) / 2
    tris = []
    for t in combinations(range(n), 3):
        a, b, c = (pts2[i] for i in t)
        area = abs(cross(a, b, c)) / 2
        if area == 0:
            continue
        if any(in_triangle_closed(pts2[j], (a, b, c)) for j in range(n) if j not in t):
            continue
        tris.append((t, area))

    def compatible(t1, t2):
        e1 = [(t1[0], t1[1]), (t1[1], t1[2]), (t1[0], t1[2])]
        e2 = [(t2[0], t2[1]), (t2[1], t2[2]), (t2[0], t2[2])]
        for (a, b) in e1:
            for (c, d) in e2:
                if segments_cross(pts2[a], pts2[b], pts2[c], pts2[d]):
                    return False
        # identical triangles or one inside the other is excluded by emptiness + area count
        return t1 != t2

    count = 0

    def rec(start, chosen, area):
        nonlocal count
        if area == hull_area:
            used = {i for t in chosen for i in t}
            if len(used) == n:
                count += 1
            return
        for k in range(start, len(tris)):
            t, a = tris[k]
            if area + a > hull_area:
                continue
            if all(compatible(t, c) for c in chosen):
                rec(k + 1, chosen + [t], area + a)
    rec(0, [], F(0))
    return count


def fibration_compatible(T, proj_rows, base_rays):
    """Every maximal cone maps into a cone spanned by two adjacent base rays (2D)."""
    def image(v):
        return tuple(sum(r[i] * v[i] for i in range(4)) for r in proj_rows)
    base = [tuple(b) for b in base_rays]
    import math
    order = sorted(base, key=lambda b: math.atan2(b[1], b[0]))
    cones2 = [(order[i], order[(i + 1) % len(order)]) for i in range(len(order))]

    def in_cone(p, c):
        a, b = c
        if p == (0, 0):
            return True
        D = a[0] * b[1] - a[1] * b[0]
        x = F(p[0] * b[1] - p[1] * b[0], D)
        y = F(a[0] * p[1] - a[1] * p[0], D)
        return x >= 0 and y >= 0
    bad = []
    for cone in T.cones:
        imgs = [image(T.rays[i]) for i in cone]
        if not any(all(in_cone(p, c) for p in imgs) for c in cones2):
            bad.append(sorted(cone))
    return bad, cones2


def hirzebruch_type(T, s):
    """Return n with S ~ F_n from restricted curve data: max over (C^2 = -n, K.C = n-2)."""
    data = []
    for i in range(T.n):
        if i == s:
            continue
        kc = T.kappa(s, s, i)
        cc = T.kappa(s, i, i)
        if kc != 0 or cc != 0:
            data.append((i, kc, cc))
    neg = [(-cc, i) for i, kc, cc in data if cc < 0 and kc == -cc - 2]
    n = max(neg)[0] if neg else 0
    return n, data


def dual_vertices(mverts):
    """Vertices u of the polar polytope {u : <m, u> >= -1} from the facets of conv(mverts)."""
    out = []
    for (n, c) in facets([list(m) for m in mverts]):
        if c <= 0:
            raise ValueError("origin not interior")
        u = [F(-x, c) for x in n]
        out.append(tuple(u))
    return out


def gl4z_equivalent(A, B):
    """Return an integer unimodular L with {L a} = {b} (5-vertex simplices), else None."""
    from itertools import permutations
    A = [tuple(F(x) for x in a) for a in A]
    B = [tuple(F(x) for x in b) for b in B]
    if len(A) != len(B):
        return None
    idx = None
    for quad in combinations(range(len(A)), 4):
        if det([A[i] for i in quad]) != 0:
            idx = quad
            break
    Ainv_rows = [A[i] for i in idx]
    for perm in permutations(range(len(B))):
        # solve L * a_i = b_perm(i) for i in idx: L = Bm * Am^{-1}
        Am = [[Ainv_rows[k][r] for k in range(4)] for r in range(4)]  # columns a_i
        Bm = [[B[perm[i]][r] for i in idx] for r in range(4)]
        inv = _inverse(Am)
        L = [[sum(Bm[r][k] * inv[k][c] for k in range(4)) for c in range(4)] for r in range(4)]
        if any(x.denominator != 1 for row in L for x in row):
            continue
        if abs(det(L)) != 1:
            continue
        ok = all(tuple(sum(L[r][c] * A[i][c] for c in range(4)) for r in range(4)) == B[perm[i]]
                 for i in range(len(A)))
        if ok:
            return [[int(x) for x in row] for row in L]
    return None


def _inverse(M):
    n = len(M)
    A = [[F(x) for x in row] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return [row[n:] for row in A]


def lattice_points(verts):
    """All lattice points of conv(verts) in Z^4 (bounding box + facet inequalities)."""
    fs = facets([list(v) for v in verts])
    lo = [min(v[i] for v in verts) for i in range(4)]
    hi = [max(v[i] for v in verts) for i in range(4)]
    pts = []
    from itertools import product as P
    for p in P(*[range(int(lo[i]), int(hi[i]) + 1) for i in range(4)]):
        if all(sum(a * b for a, b in zip(n, p)) <= c for (n, c) in fs):
            pts.append(p)
    return pts
