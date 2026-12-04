"""Integral cycles outside the ambient lattice (Task 3.2 / 3.3, exact).

(a) Cartan-over-curve surfaces T_{jk}: the fibral component j (affine label 0..7) restricted over
    the exceptional curve x_k of Sigma = dP6 (k = 1..6). These are honest integral surfaces (x_k
    avoids the matter curve C56, since C56 = 4h - 3x1 pairs to 0 with x_k for k >= 3 and is
    disjoint, and the 25 (4,6,12) points are generic). Pairings:
        G_vert . T_jk = sum_{i,a} phi_{ia} (-A_ij) (D_a . x_k)_Sigma
        G_rem  . T_jk = sum_i r_i (-A_ij) ((x3 - x4) . x_k)_Sigma
        c2(Y4) . T_jk = lambda_j . x_k,
    where lambda_j in H^2(Sigma, Q) is fixed by the ambient numbers c2 . C_j . D_b (b over the
    four restricted classes). lambda_j is a deformation invariant, so it is invariant under the
    monodromy of the four points {alpha = beta = 0} (transitive: they move in an irreducible
    family), whose invariant subspace is exactly the span of the restricted ambient classes;
    hence lambda_j lies in that span and is determined by the four ambient numbers.
(b) Point-fibre surfaces S_p over the 25 points f3 = g5 = 0 on Sigma: S_p = D_e4 restricted to the
    fibre. x . S_p = c2(Y4) . S_p / 2 (G_vert and G_rem are supported over curves avoiding p).
    Route A: int_V c2(Y4) . D_e4 . D_u1 . D_u2 . D_u6 (ambient, ring.py). Route B: the toric
    surface S_p from the star of e4 in the local fibre fan, with
    c(T Y4)|_S = (1 + N) prod_{rho in star}(1 + C_rho) / (1 + W^|_S),  W^|_S = 2 C_y + C_e6 + N,
    N = D_e4|_S (B~ restricts trivially: S lies over a point).
"""
from __future__ import annotations

from fractions import Fraction as Fr

import fluxdata as FD
import ring

H7 = [1, -1, -1, -1, -1, -1, -1]
MARK = {"u6": [2, -1, -1, -1, -1, -1, -1], "u4": [0, 1, 0, 0, 0, 0, 0],
        "u5": [0, 0, 1, 0, 0, 0, 0], "u3": [1, -1, -1, 0, 0, 0, 0]}
X = {k: [0] * 7 for k in range(1, 7)}
for _k in range(1, 7):
    X[_k][_k] = 1
CREM = [0, 0, 0, 1, -1, 0, 0]


def dot(a, b):
    return sum(Fr(x) * y * w for x, y, w in zip(a, b, H7))


def solve(A, b):
    n = len(A)
    m = [[Fr(x) for x in row] + [Fr(y)] for row, y in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [m[i][n] for i in range(n)]


def affine_cartan():
    A = [[0] * 8 for _ in range(8)]
    for i in range(8):
        A[i][i] = 2
    for p, q in FD.AFF_EDGES:
        A[p][q] = A[q][p] = -1
    return A


def lambdas(Lf):
    """lambda_j (j = 0..7) in Sigma coordinates (h, x1..x6), from ambient c2 . C_j . D_b."""
    M = [[dot(MARK[a], MARK[b]) for b in FD.BASE_A] for a in FD.BASE_A]
    inv = {v: k for k, v in Lf.labels()["labels"].items()}
    out = {}
    for j in range(8):
        comp = Lf.comp[inv[j]]
        vals = [Lf.R.int_y(ring.pmul(ring.pmul(Lf.c2, Lf.lin(comp), 3), Lf.lin(Lf.base_div(b)), 4)) for b in FD.BASE_A]
        mu = solve(M, vals)
        out[j] = {"ambient_values": vals, "mu": mu,
                  "lambda": [sum(mu[a] * MARK[n][t] for a, n in enumerate(FD.BASE_A)) for t in range(7)]}
    return out


def remainder_screen(Lf, coset):
    A = affine_cartan()
    phi = FD.flux_matrix(**FD.COSETS[coset])
    lam = lambdas(Lf)
    rows = []
    for j in range(8):
        for k in range(1, 7):
            gv = sum(phi[i - 1][a] * (-A[i][j]) * dot(MARK[n], X[k]) for i in range(1, 8) for a, n in enumerate(FD.BASE_A))
            gr = sum(FD.R_REM[i - 1] * (-A[i][j]) * dot(CREM, X[k]) for i in range(1, 8))
            c2t = dot(lam[j]["lambda"], X[k])
            tot = gv + gr + c2t / 2
            rows.append({"j": j, "k": k, "G_vert": gv, "G_rem": gr, "c2": c2t, "x_dot_T": tot})
    return rows


def remainder_half_square():
    C = FD.CARTAN
    r = FD.R_REM
    crem2 = dot(CREM, CREM)
    return -Fr(1, 2) * crem2 * sum(C[i][j] * r[i] * r[j] for i in range(7) for j in range(7))


# ------------------------------------------------------------------ point-fibre surface
FIBRE_RAYS = {"x": (1, 0, 0), "y": (0, 1, 0), "s": (0, 0, 1)}
STEPS = [(("x", "y", "s"), "e1"), (("y", "e1"), "e2"), (("x", "e2"), "e3"), (("y", "e3"), "e4"),
         (("e2", "e3"), "e5"), (("e2", "e4"), "e6"), (("e4", "e5"), "e7")]


def fibre_fan():
    rays = dict(FIBRE_RAYS)
    cones = {frozenset(("x", "y", "s"))}
    for face, new in STEPS:
        rays[new] = tuple(sum(rays[f][t] for f in face) for t in range(3))
        for c in list(cones):
            if set(face) <= c:
                cones.remove(c)
                cones.update((c - {f}) | {new} for f in face)
    return rays, cones


def point_surface(centre="e4"):
    """Route B: chi(S) and c2(Y4).S for the toric surface S = D_centre over a point."""
    rays, cones = fibre_fan()
    star = [c for c in cones if centre in c]
    nbrs = sorted({r for c in star for r in c if r != centre})
    v0 = rays[centre]
    # a lattice vector m with <m, v0> = 1 (gcd search)
    import itertools
    m = next(mm for mm in itertools.product(range(-3, 4), repeat=3) if sum(a * b for a, b in zip(mm, v0)) == 1)
    # quotient lattice Z^3 / Z v0: pick a basis (u1, u2) completing v0
    basis = None
    for u1 in itertools.product(range(-2, 3), repeat=3):
        for u2 in itertools.product(range(-2, 3), repeat=3):
            d = (v0[0] * (u1[1] * u2[2] - u1[2] * u2[1]) - v0[1] * (u1[0] * u2[2] - u1[2] * u2[0])
                 + v0[2] * (u1[0] * u2[1] - u1[1] * u2[0]))
            if abs(d) == 1:
                basis = (u1, u2)
                break
        if basis:
            break
    mat = [list(v0), list(basis[0]), list(basis[1])]
    # coordinates of each neighbour in the basis (v0, u1, u2): solve mat^T c = v
    def coords(v):
        A = [[mat[r][c] for r in range(3)] for c in range(3)]
        return solve(A, list(v))
    proj = {r: tuple(int(x) for x in coords(rays[r])[1:]) for r in nbrs}
    # 2-dim complete fan: order rays by angle via adjacency of the 3-cones
    adj = {r: set() for r in nbrs}
    for c in star:
        a, b = sorted(c - {centre})
        adj[a].add(b)
        adj[b].add(a)
    assert all(len(v) == 2 for v in adj.values())
    order = [nbrs[0]]
    prev = None
    while len(order) < len(nbrs):
        cur = order[-1]
        nxt = sorted(adj[cur] - {prev})[0] if prev else sorted(adj[cur])[0]
        prev = cur
        order.append(nxt)
    nrm = len(order)
    # self-intersections: v_{i-1} + v_{i+1} = a_i v_i, C_i^2 = -a_i
    selfint = {}
    for i, r in enumerate(order):
        p, q = proj[order[i - 1]], proj[order[(i + 1) % nrm]]
        s = (p[0] + q[0], p[1] + q[1])
        v = proj[r]
        a = s[0] // v[0] if v[0] else s[1] // v[1]
        assert (a * v[0], a * v[1]) == s
        selfint[r] = -a

    def inter(a, b):
        if a == b:
            return selfint[a]
        i, j = order.index(a), order.index(b)
        return 1 if (i - j) % nrm in (1, nrm - 1) else 0

    # N = D_centre|_S = - sum_{rho in star} <m, v_rho> C_rho
    N = {r: -sum(a * b for a, b in zip(m, rays[r])) for r in nbrs}
    lin = {r: {r: 1} for r in nbrs}

    def mul(p, q):
        return sum(p.get(a, 0) * q.get(b, 0) * inter(a, b) for a in p for b in q)

    def addc(*cs):
        out = {}
        for sgn, c in cs:
            for k, v in c.items():
                out[k] = out.get(k, 0) + sgn * v
        return out

    c1_TV = addc(*[(1, lin[r]) for r in nbrs], (1, N))
    # c2 of prod(1 + D): e2 of the divisor list (nbrs + N)
    divs = [lin[r] for r in nbrs] + [N]
    e2 = sum(mul(divs[i], divs[j]) for i in range(len(divs)) for j in range(i + 1, len(divs)))
    Wc = addc((2, lin["y"]), (1, lin.get("e6", {})), (1, N)) if "e6" in lin else None
    # c2(TY) = e2 - c1_TV . W + W^2
    c2y = e2 - mul(c1_TV, Wc) + mul(Wc, Wc)
    # chi(S) = c2(TS) = e2 of the neighbours' divisors only (toric surface: number of cones)
    e2s = sum(mul(lin[nbrs[i]], lin[nbrs[j]]) for i in range(len(nbrs)) for j in range(i + 1, len(nbrs)))
    return {"neighbours": order, "self_intersections": selfint, "N": N, "chi_S": e2s, "n_cones": len(star),
            "c2Y_dot_S": c2y, "x_dot_S": Fr(c2y, 2)}


def point_surface_ambient(Lf, centre="e4"):
    """Route A: chi(S) and c2(Y4).S by integration on V against D_centre . D_u1 . D_u2 . D_u6."""
    R = Lf.R
    cyc = ring.pmul(ring.pmul(Lf.lin(R.D(centre)), Lf.lin(R.D("u1")), 2), ring.pmul(Lf.lin(R.D("u2")), Lf.lin(R.D("u6")), 2), 4)
    c2y = R.int_v(ring.pmul(Lf.c2, cyc, 6))
    # c(TS) = prod(1 + D)/(1 + D_centre) restricted to S
    one = {(): 1}
    tot = dict(one)
    for n in R.names:
        tot = ring.pmul(tot, ring.padd(one, Lf.lin(R.D(n))), 2)
    d = Lf.lin(R.D(centre))
    inv = ring.padd(ring.padd(one, d, -1), ring.pmul(d, d, 2))
    cs = ring.pmul(tot, inv, 2)
    chi = R.int_v(ring.pmul(ring.pdeg(cs, 2), cyc, 6))
    return {"chi_S": chi, "c2Y_dot_S": c2y}


if __name__ == "__main__":
    import task3
    print(point_surface())
    Lf = task3.Lift("L1+")
    print(point_surface_ambient(Lf))
    print({j: [str(x) for x in v["lambda"]] for j, v in lambdas(Lf).items()})
    print("remainder half-square", remainder_half_square())
    for c in FD.COSETS:
        rows = remainder_screen(Lf, c)
        bad = [r for r in rows if Fr(r["x_dot_T"]).denominator != 1]
        print(c, "non-integral T_jk:", [(r["j"], r["k"], str(r["x_dot_T"])) for r in bad][:10])
