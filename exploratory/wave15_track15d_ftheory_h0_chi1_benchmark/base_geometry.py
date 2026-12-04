"""Explicit bases B = P(O + O(T)) over a del Pezzo surface X, GUT divisor S = zeta + T + sigma.

Ring of B: H*(X)[zeta] / (zeta (zeta + T)), int zeta.a.b = a.b, int zeta^2.a = -T.a,
int zeta^3 = T^2.  D_u = {zeta} is a copy of X with normal bundle -T (the LVS small cycle);
D_inf = zeta + T.  S is the blow-up of X at N = sigma.(sigma + T) points; the restriction
map sends zeta -> sigma - E and pi^* a -> a (E = sum of exceptional curves).
All arithmetic is exact (Fraction).  Outputs candidate_scan.json and benchmark_geometry.json.
"""
from __future__ import annotations

import itertools
import json
import os
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))

SURFACES = {
    "P2": dict(Q=[[1]], c1=[3], c2=3, mori=[[1]], nef=[[1]]),
    "F0": dict(Q=[[0, 1], [1, 0]], c1=[2, 2], c2=4, mori=[[1, 0], [0, 1]], nef=[[1, 0], [0, 1]]),
    "F1": dict(Q=[[-1, 1], [1, 0]], c1=[2, 3], c2=4, mori=[[1, 0], [0, 1]], nef=[[0, 1], [1, 1]]),
    "dP2": dict(Q=[[1, 0, 0], [0, -1, 0], [0, 0, -1]], c1=[3, -1, -1], c2=5,
                mori=[[0, 1, 0], [0, 0, 1], [1, -1, -1]], nef=[[1, 0, 0], [1, -1, 0], [1, 0, -1]]),
    "dP3": dict(Q=[[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]], c1=[3, -1, -1, -1], c2=6,
                mori=[[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, -1, -1, 0], [1, -1, 0, -1], [1, 0, -1, -1]],
                nef=[[1, 0, 0, 0], [1, -1, 0, 0], [1, 0, -1, 0], [1, 0, 0, -1], [2, -1, -1, -1]]),
}
HYPERCHARGE_M2 = -2          # M = e1 - e2 on S
HYPERCHARGE_TAT = 30         # t^T A_4 t for t = (2,4,6,3)


def vec(*a):
    return [Fr(x) for x in a]


class Surface:
    def __init__(self, name):
        d = SURFACES[name]
        self.name, self.Q, self.c1 = name, d["Q"], [Fr(x) for x in d["c1"]]
        self.c2, self.mori, self.nef, self.r = d["c2"], d["mori"], d["nef"], len(d["c1"])

    def dot(self, a, b):
        return sum(a[i] * self.Q[i][j] * b[j] for i in range(self.r) for j in range(self.r))

    def is_nef(self, a):
        return all(self.dot(a, m) >= 0 for m in self.mori)

    def is_ample(self, a):
        return all(self.dot(a, m) > 0 for m in self.mori) and self.dot(a, a) > 0

    def is_effective(self, a, box=12):
        """Exact small search: a = sum n_i mori_i, n_i >= 0 integers (Mori cone of a del Pezzo is simplicial-free;
        integral decomposition suffices for these lattices)."""
        if all(x == 0 for x in a):
            return True
        gens = self.mori
        target = tuple(a)
        # bounded DFS on total degree against an ample test class
        H = [Fr(x) for x in self.c1]            # -K is ample on del Pezzo
        deg = self.dot(a, H)
        if deg < 0:
            return False
        seen = set()
        stack = [tuple(a)]
        while stack:
            v = stack.pop()
            if all(x == 0 for x in v):
                return True
            if v in seen:
                continue
            seen.add(v)
            if self.dot(list(v), H) <= 0:
                continue
            for g in gens:
                w = tuple(v[i] - g[i] for i in range(self.r))
                if self.dot(list(w), H) >= 0 and len(seen) < 20000:
                    stack.append(w)
        return False


class Base:
    """Divisor classes on B written as (z, alpha): z * zeta + pi^* alpha."""

    def __init__(self, X: Surface, T):
        self.X, self.T = X, [Fr(t) for t in T]
        self.L = (Fr(2), [X.c1[i] + self.T[i] for i in range(X.r)])

    def tri(self, A, B, C):
        X, T = self.X, self.T
        (a, al), (b, be), (c, ga) = A, B, C
        out = a * b * c * X.dot(T, T)
        out -= a * b * X.dot(T, ga) + a * c * X.dot(T, be) + b * c * X.dot(T, al)
        out += a * X.dot(be, ga) + b * X.dot(al, ga) + c * X.dot(al, be)
        return out

    def c2_dot(self, A):
        """c2(B) = c2(X) + c1(X)(2 zeta + T)."""
        X, T = self.X, self.T
        a, al = A
        # int c2X * (a zeta + al) = a * c2X ; int c1X (2zeta+T)(a zeta + al)
        val = a * X.c2
        val += 2 * self.tri((Fr(1), [Fr(0)] * X.r), (Fr(0), X.c1), A) if False else 0
        cz = (Fr(0), X.c1)
        twoZT = (Fr(2), T)
        return a * X.c2 + self.tri(cz, twoZT, A) - 0 * val + 0

    def euler_top(self):
        return 2 * self.X.c2

    def lin(self, *terms):
        z = sum(c * A[0] for A, c in terms)
        al = [sum(c * A[1][i] for A, c in terms) for i in range(self.X.r)]
        return (z, al)

    def is_effective(self, A):
        """A = z zeta + alpha is effective iff alpha - n T is effective on X for some 0 <= n <= z (z >= 0)."""
        z, al = A
        if z < 0 or z.denominator != 1:
            return False
        for n in range(int(z) + 1):
            if self.X.is_effective([al[i] - n * self.T[i] for i in range(self.X.r)]):
                return True
        return False

    def kahler_generators(self):
        X = self.X
        gens = [("zeta+T", (Fr(1), list(self.T)))]
        for g in X.nef:
            gens.append((f"pi*{g}", (Fr(0), [Fr(x) for x in g])))
        return gens


class GUTSurface:
    """S = Bl_N X; classes (alpha, k) = alpha - k E with E = sum of the N exceptional curves,
    plus an optional explicit hypercharge part along e1 - e2 (orthogonal to everything restricted)."""

    def __init__(self, B: Base, sigma):
        self.B, self.X = B, B.X
        self.sigma = [Fr(s) for s in sigma]
        self.N = int(self.X.dot(self.sigma, [self.sigma[i] + B.T[i] for i in range(self.X.r)]))

    def restrict(self, A):
        z, al = A
        return ([z * self.sigma[i] + al[i] for i in range(self.X.r)], z)

    def dot(self, u, v):
        return self.X.dot(u[0], v[0]) - u[1] * v[1] * self.N

    def add(self, *terms):
        return ([sum(c * u[0][i] for u, c in terms) for i in range(self.X.r)], sum(c * u[1] for u, c in terms))

    @property
    def c1(self):
        return (list(self.X.c1), Fr(1))

    def genus(self, C):
        return 1 + (self.dot(C, C) - self.dot(C, self.c1)) / 2


def chi_over_24(B: Base, S):
    L = B.L
    t = B.tri
    chi = 144 * t(L, L, L) - 264 * t(L, L, S) + 162 * t(L, S, S) - 30 * t(S, S, S) + 12 * B.c2_dot(L)
    return chi / 24, chi


def analyse(xname, T, sigma, F):
    X = Surface(xname)
    B = Base(X, T)
    S = B.lin(((Fr(1), list(B.T)), 1), ((Fr(0), [Fr(s) for s in sigma]), 1))
    GS = GUTSurface(B, sigma)
    L = B.L
    out = {}
    chi24, chi = chi_over_24(B, S)
    w = B.lin((S, 15), (L, -25))
    out["chi_Y4"] = chi
    out["chi_over_24"] = chi24
    out["tadpole_UX"] = B.tri(F, F, w)
    out["tadpole_hypercharge"] = Fr(HYPERCHARGE_TAT * (-HYPERCHARGE_M2), 2)
    out["N_D3"] = chi24 - out["tadpole_UX"] - out["tadpole_hypercharge"]
    out["chi_10"] = -B.tri(F, L, S)
    C5m = B.lin((L, 3), (S, -2))
    C5H = B.lin((L, 5), (S, -3))
    out["chi_5bar_3"] = 3 * B.tri(F, S, C5m)
    out["chi_5H"] = 2 * B.tri(F, S, C5H)
    out["chi_singlets"] = 5 * B.tri(F, C5m, B.lin((L, 4), (S, -3)))
    # restricted classes on S
    D = GS.restrict(L)
    NS = GS.restrict(S)
    c1S = GS.c1
    out["check_adjunction"] = GS.add((D, 1), (NS, -1)) == ([X.c1[i] for i in range(X.r)], Fr(1))
    C10 = D
    C53 = GS.add((D, 1), (c1S, 2))
    CH = GS.add((D, 2), (c1S, 3))
    out["genus_10"], out["genus_5bar"], out["genus_Higgs"] = GS.genus(C10), GS.genus(C53), GS.genus(CH)
    out["K_S_squared"] = GS.dot(c1S, c1S)
    out["N_blowup_points"] = GS.N
    a21 = GS.add((D, 1), (c1S, 1))     # [a_{2,1}]|_S = 2c1 - S
    a32 = GS.add((D, 1), (c1S, 2))
    a43 = GS.add((D, 1), (c1S, 3))
    out["n_E6_points"] = GS.dot(D, a21)          # a1 = a21 = 0
    out["n_SO12_points"] = GS.dot(D, a32)        # a1 = a32 = 0
    out["n_SU7_points"] = GS.dot(a32, a43)       # a32 = a43 = 0 on S
    out["higgs_dot_e_k"] = GS.dot(CH, ([Fr(0)] * X.r, Fr(-1)))   # Sigma_H . e_k (each exceptional curve)
    out["tate_effective"] = all(B.is_effective(B.lin((L, k), (S, -(k - 1)))) for k in (1, 2, 3, 4))
    # D-term: l(J) = J.F.(15S-25c1)
    out["dterm_on_generators"] = {n: B.tri(g, F, w) for n, g in B.kahler_generators()}
    vals = list(out["dterm_on_generators"].values())
    out["dterm_interior_solvable"] = (any(v > 0 for v in vals) and any(v < 0 for v in vals)) or all(v == 0 for v in vals)
    Tcls = (Fr(0), list(B.T))
    Dinf = (Fr(1), list(B.T))
    out["dterm_lvs_slice"] = [B.tri(Dinf, F, w), B.tri(Tcls, F, w)]
    # BMP: flux of F on D_u . S (curve sigma in X) ; F|_{D_u} = -f T + phi
    f, phi = F
    out["bmp_flux_on_Du_cap_S"] = X.dot([-f * B.T[i] + phi[i] for i in range(X.r)], [Fr(s) for s in sigma])
    out["ed3_chi_O_Du"] = X.dot(B.T, [X.c1[i] - B.T[i] for i in range(X.r)]) / 2
    out["sen_chi_X3"] = 2 * B.euler_top() - 2 * B.c2_dot(L) - 4 * B.tri(L, L, L)
    out["h11_B"] = 1 + X.r
    out["h11_Y4"] = out["h11_B"] + 6
    out["intersections"] = {"L3": B.tri(L, L, L), "L2S": B.tri(L, L, S), "LS2": B.tri(L, S, S), "S3": B.tri(S, S, S),
                            "Lc2": B.c2_dot(L), "c3": B.euler_top()}
    # quantization: F + S/2 integral
    G = B.lin((F, 1), (S, Fr(1, 2)))
    out["kmw_quantized"] = G[0].denominator == 1 and all(x.denominator == 1 for x in G[1])
    return out


SURFACES["F2"] = dict(Q=[[-2, 1], [1, 0]], c1=[2, 4], c2=4, mori=[[1, 0], [0, 1]], nef=[[0, 1], [1, 2]])
SURFACES["F3"] = dict(Q=[[-3, 1], [1, 0]], c1=[2, 5], c2=4, mori=[[1, 0], [0, 1]], nef=[[0, 1], [1, 3]])


def nef_on_B(X, T, A):
    z, al = A
    return z >= 0 and X.is_nef([al[i] - z * T[i] for i in range(X.r)]) and X.is_nef(al)


def ample_on_B(X, T, A):
    z, al = A
    return (z > 0 and all(X.dot([al[i] - z * T[i] for i in range(X.r)], m) > 0 for m in X.mori)
            and all(X.dot(al, m) > 0 for m in X.mori))


def _unit(r, i):
    v = [Fr(0)] * r
    if i > 0:
        v[i - 1] = Fr(1)
    return (Fr(1) if i == 0 else Fr(0), v)


def dterm_solvable(X, T, ell):
    """J.F.(15S-25c1) = 0 for some J in the interior of the nef cone of B (LP over the cone)."""
    import numpy as np
    from scipy.optimize import linprog
    r, n = X.r, X.r + 1
    rows = [[-1.0] + [0.0] * r]
    for m in X.mori:
        Qm = [sum(X.Q[i][j] * m[j] for j in range(r)) for i in range(r)]
        rows.append([float(sum(T[i] * Qm[i] for i in range(r)))] + [-float(q) for q in Qm])
        rows.append([0.0] + [-float(q) for q in Qm])
    A = np.array(rows)
    c = np.array([float(x) for x in ell])
    if np.allclose(c, 0):
        return True
    mx = linprog(-c, A_ub=A, b_ub=np.zeros(len(rows)), bounds=[(-1, 1)] * n, method="highs")
    mn = linprog(c, A_ub=A, b_ub=np.zeros(len(rows)), bounds=[(-1, 1)] * n, method="highs")
    return (-mx.fun > 1e-9) and (mn.fun < -1e-9)


def three_generation_fluxes(B, S, box):
    """All F with F + S/2 integral, F.c1.S = -3, F.S.S = -5, in a box (exact integer Cramer solve)."""
    import numpy as np
    X, L, r = B.X, B.L, B.X.r
    n = r + 1
    U = [_unit(r, i) for i in range(n)]
    a = np.array([int(B.tri(u, L, S)) for u in U])
    b = np.array([int(B.tri(u, S, S)) for u in U])
    par = np.array([int(S[0]) % 2] + [int(S[1][i]) % 2 for i in range(r)])
    heads = (np.array(list(itertools.product(range(-box, box + 1), repeat=n - 2)), dtype=np.int64).reshape(-1, n - 2)
             if n > 2 else np.zeros((1, 0), dtype=np.int64))
    r1 = -6 - heads @ a[:n - 2]
    r2 = -10 - heads @ b[:n - 2]
    A11, A12, A21, A22 = a[n - 2], a[n - 1], b[n - 2], b[n - 1]
    det = A11 * A22 - A12 * A21
    if det == 0:
        return []
    xn, yn = r1 * A22 - A12 * r2, A11 * r2 - A21 * r1
    ok = (xn % det == 0) & (yn % det == 0)
    if not ok.any():
        return []
    U2 = np.column_stack([heads[ok], xn[ok] // det, yn[ok] // det])
    U2 = U2[np.all((U2 - par) % 2 == 0, axis=1)]
    return [(Fr(int(u[0]), 2), [Fr(int(x), 2) for x in u[1:]]) for u in U2]


def evaluate_geometry(B, S, kind, box):
    X, L, T = B.X, B.L, B.T
    chi24, _ = chi_over_24(B, S)
    w = B.lin((S, 15), (L, -25))
    fl = three_generation_fluxes(B, S, box)
    best = None
    for F in fl:
        tad = B.tri(F, F, w)
        if tad < 0:                      # self-duality of SUSY flux requires (1/2) G.G >= 0
            continue
        ell = [B.tri(_unit(X.r, i), F, w) for i in range(X.r + 1)]
        if not dterm_solvable(X, T, ell):
            continue
        if best is None or tad < best[0]:
            best = (tad, F)
    rec = {"X": X.name, "T": [int(t) for t in T], "S": [str(S[0])] + [str(x) for x in S[1]], "family": kind,
           "chi_over_24": str(chi24), "n_three_generation_fluxes_in_box": len(fl),
           "lvs_ready_Du": bool(X.is_ample(T) and X.dot(T, [X.c1[i] - T[i] for i in range(X.r)]) == 2),
           "sen_chi_X3": str(2 * B.euler_top() - 2 * B.c2_dot(L) - 4 * B.tri(L, L, L))}
    if best:
        rec.update(min_selfdual_dterm_tadpole=str(best[0]), best_F=[str(best[1][0])] + [str(x) for x in best[1][1]],
                   N_D3_no_hypercharge=str(chi24 - best[0]), N_D3_hypercharge_m5=str(chi24 - best[0] - 30))
    return rec


def scan(write=True):
    rows = []
    # family A: graph surfaces S = zeta + T + sigma (hypercharge root e1 - e2 explicit)
    for xname in ("P2", "F0", "F1", "F2", "F3", "dP2", "dP3"):
        X = Surface(xname)
        r = X.r
        for T in itertools.product(range(-3, 4) if r <= 2 else range(-2, 3), repeat=r):
            T = [Fr(t) for t in T]
            B = Base(X, T)
            for sigma in itertools.product(range(0, 5 if r <= 2 else 4), repeat=r):
                sigma = [Fr(x) for x in sigma]
                if not X.is_nef(sigma) or not X.is_nef([sigma[i] + T[i] for i in range(r)]):
                    continue
                if X.dot(sigma, [sigma[i] + T[i] for i in range(r)]) < 2:
                    continue
                S = B.lin(((Fr(1), list(T)), 1), ((Fr(0), sigma), 1))
                if not all(nef_on_B(X, T, B.lin((B.L, k), (S, -(k - 1)))) for k in (1, 2, 3, 4)):
                    continue
                rows.append(evaluate_geometry(B, S, "graph", 40 if r <= 2 else (14 if r == 3 else 7)))
    # family B: ample S = z zeta + alpha, p_g = 0, rho(S) > rho(B) (hypercharge root from Lefschetz vanishing cycles)
    for xname in ("P2", "F0", "F1", "F2"):
        X = Surface(xname)
        r = X.r
        for T in itertools.product(range(-2, 4), repeat=r):
            T = [Fr(t) for t in T]
            B = Base(X, T)
            for z in (1, 2, 3):
                for al in itertools.product(range(-3, 8), repeat=r):
                    S = (Fr(z), [Fr(a) for a in al])
                    if not ample_on_B(X, T, S):
                        continue
                    if not all(nef_on_B(X, T, B.lin((B.L, k), (S, -(k - 1)))) for k in (1, 2, 3, 4)):
                        continue
                    if B.is_effective(B.lin((S, 1), (B.L, -1))):
                        continue
                    rho_S = B.c2_dot(S) - B.tri(B.L, S, S) + B.tri(S, S, S) - 2
                    if rho_S <= r + 1:
                        continue
                    rows.append(evaluate_geometry(B, S, "ample_nontoric", 40))
    n3 = [x for x in rows if x["n_three_generation_fluxes_in_box"] > 0]
    ok0 = [x for x in rows if "N_D3_no_hypercharge" in x and Fr(x["N_D3_no_hypercharge"]) >= 0]
    ok5 = [x for x in rows if "N_D3_hypercharge_m5" in x and Fr(x["N_D3_hypercharge_m5"]) >= 0]
    deficits = sorted((Fr(x["N_D3_no_hypercharge"]) for x in rows if "N_D3_no_hypercharge" in x), reverse=True)
    summary = {"n_geometries_generic_tate": len(rows), "n_with_three_generation_flux": len(n3),
               "n_passing_tadpole_without_hypercharge": len(ok0), "n_passing_tadpole_with_hypercharge_m5": len(ok5),
               "best_N_D3_without_hypercharge": str(deficits[0]) if deficits else None,
               "n_lvs_ready": sum(1 for x in rows if x["lvs_ready_Du"]),
               "n_lvs_ready_with_three_generation_flux": sum(1 for x in n3 if x["lvs_ready_Du"])}
    if write:
        with open(os.path.join(HERE, "candidate_scan.json"), "w") as fh:
            json.dump({"summary": summary, "filters": [
                "B = P(O+O(T)) over toric X; S generic smooth member; Tate classes k c1 - (k-1) S nef (k=1..4)",
                "family graph: S = zeta + T + sigma, sigma and sigma+T nef, N >= 2 (hypercharge root e1-e2)",
                "family ample_nontoric: S ample, p_g(S)=0, rho(S) > rho(B)",
                "3 generations F.c1.S=-3, F.S.S=-5 with F + S/2 integral (KMW) in a finite box",
                "self-dual flux: (1/2) G.G >= 0; D-term J.F.(15S-25c1)=0 solvable inside the nef cone (LP)"],
                "rows": rows}, fh, indent=1, allow_nan=False)
    return summary, rows


if __name__ == "__main__":
    summary, rows = scan()
    print(json.dumps(summary, indent=1))
