"""Wave 19 Track 19A: complete codimension-two charged matter of a single top over
the F2 fiber, from fiber splittings (own code, exact rationals).

For a node a of the top (top point u, height 1) the fiber component E_a . Y over a
generic point of W is the curve {P_a = 0} in the complete toric surface S_a whose
fan is the star of a, projected along v_a: vbar(rho) = v_fib(rho) - h(rho) u.
P_a has Newton polygon F_a = {m : ord_Q(m) + <m,u> = 0} (fiber dual coordinates).
Charged matter at codimension two on W is where P_a becomes reducible:
  * toric split: the only monomial on E_a . D_rho vanishes, D_rho|S_a splits off;
  * Minkowski split: F_a = F' + F'' with |F_a| = |F'| + |F''| (codimension one in
    the coefficients), component class D_F' = sum_rho (-min_{m in F'} <m, vbar_rho>) Dbar_rho.
Intersections of a fiber curve C in S_a: D_rho . C in S_a for rho adjacent to a,
E_a . C = -sum_{other top points} E . C (the pull-back of W is sum of top points),
sigma . C = D_y . C - D_x . C + sum_i l_i E_i . C with l from f2_engine (per top).
Only fiber curves are used, so a base part of sigma never contributes.
"""
from fractions import Fraction as Fr
from itertools import combinations

import tops


def _cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _hull(points):
    pts = sorted(set(points))
    if len(pts) <= 2:
        return pts
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and _cross((lower[-1][0] - lower[-2][0], lower[-1][1] - lower[-2][1]),
                                         (p[0] - lower[-2][0], p[1] - lower[-2][1])) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and _cross((upper[-1][0] - upper[-2][0], upper[-1][1] - upper[-2][1]),
                                         (p[0] - upper[-2][0], p[1] - upper[-2][1])) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def lattice_points(points):
    """All lattice points of the convex hull of points (small polygons)."""
    pts = list(set(points))
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    hull = _hull(pts)
    out = []
    for i in range(min(xs), max(xs) + 1):
        for j in range(min(ys), max(ys) + 1):
            if _inside(hull, (i, j)):
                out.append((i, j))
    return frozenset(out)


def _inside(hull, p):
    if len(hull) == 1:
        return p == hull[0]
    if len(hull) == 2:
        a, b = hull
        if _cross((b[0] - a[0], b[1] - a[1]), (p[0] - a[0], p[1] - a[1])) != 0:
            return False
        return min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])
    n = len(hull)
    for k in range(n):
        a, b = hull[k], hull[(k + 1) % n]
        if _cross((b[0] - a[0], b[1] - a[1]), (p[0] - a[0], p[1] - a[1])) < 0:
            return False
    return True


def minkowski(A, B):
    return lattice_points([(a[0] + b[0], a[1] + b[1]) for a in A for b in B])


def surface(fan, a):
    """Cyclically ordered rays of S_a: list of (name, vbar)."""
    va = fan.ray[a]
    u = (va[0], va[1])
    adj = set()
    for c in fan.cones:
        if a in c:
            adj |= set(c) - {a}
    rays = []
    for r in adj:
        v = fan.ray[r]
        rays.append((r, (v[0] - v[2] * u[0], v[1] - v[2] * u[1])))
    import math
    rays.sort(key=lambda rv: math.atan2(rv[1][1], rv[1][0]))
    return rays


def intersection_matrix(rays):
    n = len(rays)
    M = {}
    for i in range(n):
        vp, v, vn = rays[i - 1][1], rays[i][1], rays[(i + 1) % n][1]
        assert abs(_cross(v, vn)) == 1, "S_a not smooth"
        s = (vp[0] + vn[0], vp[1] + vn[1])
        # s = a v (smooth complete surface)
        if v[0] != 0:
            aa = Fr(s[0], v[0])
        else:
            aa = Fr(s[1], v[1])
        assert (aa * v[0], aa * v[1]) == s
        for j in range(n):
            M[(rays[i][0], rays[j][0])] = 0
        M[(rays[i][0], rays[i][0])] = -aa
        M[(rays[i][0], rays[(i + 1) % n][0])] = 1
        M[(rays[i][0], rays[i - 1][0])] = 1
    return M


def divisor_of_polygon(F, rays):
    return {r: -min(m[0] * v[0] + m[1] * v[1] for m in F) for r, v in rays}


def curve_data(D, rays, M, a, fan, lvals):
    """Intersections of the fiber curve with class D (dict over rays of S_a)."""
    names = [r for r, _ in rays]
    inter = {r: sum(D[s] * M[(r, s)] for s in names) for r in names}
    top_pts = [n for n in fan.point.values()]
    ea = -sum(inter.get(n, 0) for n in top_pts if n != a)
    E = {n: (ea if n == a else inter.get(n, 0)) for n in top_pts}
    q = inter.get("y", 0) - inter.get("x", 0) + sum(lvals.get(n, 0) * E[n] for n in top_pts)
    nonaff = sorted(n for n in top_pts if not n.endswith("0"))
    return Fr(q), tuple(E[n] for n in nonaff), E


def node_polygon(fan, a):
    Q = list(fan.point)
    u = [p for p, n in fan.point.items() if n == a][0]
    return frozenset(m for m in tops.MS if tops.exc_exponent(Q, m, u) == 0)


def matter_of_top(Q, prefix, lvals):
    fan, _ = tops.blowup_sequence(Q, prefix)
    out = []
    for u, a in sorted(fan.point.items(), key=lambda kv: kv[1]):
        rays = surface(fan, a)
        M = intersection_matrix(rays)
        F = node_polygon(fan, a)
        Fh = lattice_points(F)
        assert Fh == F, "monomial set of a node is not saturated"
        # generic class sanity: the generic node curve is D_F
        Dgen = divisor_of_polygon(F, rays)
        qg, wg, _ = curve_data(Dgen, rays, M, a, fan, lvals)
        # toric splits
        for r, v in rays:
            surv = [m for m in F if m[0] * v[0] + m[1] * v[1] == min(mm[0] * v[0] + mm[1] * v[1] for mm in F)]
            if len(surv) == 1 and len(F) > 1:
                D = {s: (1 if s == r else 0) for s, _ in rays}
                q, w, _ = curve_data(D, rays, M, a, fan, lvals)
                out.append({"node": a, "type": "toric", "via": r, "locus_b_label": tops.LABEL[surv[0]],
                            "charge": q, "weights": w})
        # Minkowski splits
        pts = sorted(F)
        seen = set()
        for k in range(2, len(pts)):
            for S in combinations(pts, k):
                Fp = lattice_points(S)
                if len(Fp) < 2 or Fp != frozenset(S):
                    continue
                # F' re-based at its minimum; F'' = {c : c + F' subset F} (so c in F)
                Fp0 = frozenset((f[0] - min(Fp)[0], f[1] - min(Fp)[1]) for f in Fp)
                Fpp = frozenset(c for c in pts if all((c[0] + f[0], c[1] + f[1]) in F for f in Fp0))
                if len(Fpp) < 2 or lattice_points(Fpp) != Fpp:
                    continue
                if minkowski(Fp0, Fpp) != F:
                    continue
                key = frozenset((Fp0, frozenset((f[0] - min(Fpp)[0], f[1] - min(Fpp)[1]) for f in Fpp)))
                if key in seen:
                    continue
                seen.add(key)
                codim = len(F) - len(Fp0) - len(Fpp) + 1
                for part in (Fp0, Fpp):
                    D = divisor_of_polygon(part, rays)
                    q, w, _ = curve_data(D, rays, M, a, fan, lvals)
                    out.append({"node": a, "type": "minkowski", "codim": codim,
                                "polygon": sorted(part), "charge": q, "weights": w})
        out.append({"node": a, "type": "generic", "charge": qg, "weights": wg,
                    "polygon": sorted(F)})
    return out


def charge_spectrum(Q, prefix, lvals):
    """Charges of the codimension-two split components carrying nonzero Cartan
    weights (the charged representations' weights), codimension-one loci only."""
    ms = matter_of_top(Q, prefix, lvals)
    reps = set()
    for x in ms:
        if x["type"] == "generic":
            continue
        if x["type"] == "minkowski" and x["codim"] != 1:
            continue
        if any(w != 0 for w in x["weights"]):
            reps.add((x["charge"], x["weights"]))
    return ms, sorted(reps)


if __name__ == "__main__":
    import f2_engine
    for name, ref in (("Y31", tops.Y31), ("Y32", tops.Y32)):
        r = f2_engine.analyze(ref["Q2"], ref["Q3"])
        for Q, pre in ((ref["Q2"], "e"), (ref["Q3"], "f")):
            ms, reps = charge_spectrum(Q, pre, r["l"])
            print(name, pre, [(str(q), [str(x) for x in w]) for q, w in reps])
            for x in ms:
                if x["type"] == "generic":
                    print("    generic", x["node"], str(x["charge"]), [str(v) for v in x["weights"]])
