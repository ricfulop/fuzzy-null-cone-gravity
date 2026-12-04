"""Discriminant-group, glue and obstruction analysis for the x-integrality question (pure Python).

Inputs: geometry43.json (row 43, six-dimensional ambient, member-certified
surfaces) and rows7.json (rows 33 and 43 in the seven-dimensional engine).
Output: analysis43.json.

Logic (exact rationals throughout).  Lambda = H^4(Y, Z)/torsion is unimodular;
L = Z-span of the 21 divisor products; L_sat = Lambda cap (L (x) Q); the
glue group Hg = L_sat/L is an isotropic subgroup of A_L = L*/L.
  * An integral class S projects to pi(S) in L_sat* (Lambda unimodular), so
    every surface class lies in Hg^perp; the known glue K = <pi(S)> satisfies
    K subset Hg^perp, i.e. Hg subset K^perp.
  * x = G + c2/2 lies in Lambda  iff  [x] in Hg.  One surface with x.S not in Z
    proves [x] not in K^perp, hence OBSTRUCTED.
  * Hodge index: for an integral (2,2) class S, the orthogonal part S_perp is
    a primitive real (2,2) class, so S_perp^2 = S^2 - pi(S)^2 >= 0 with
    equality iff S_perp = 0 (then S lies in L_sat).
"""
import json
from fractions import Fraction as Fr
from itertools import product
from math import gcd, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------- linear algebra
def hermite_with_transform(rows):
    """Integer row reduction of rows (lists of ints).  Returns [(pivot_col, row, coeffs)]
    with row = sum_j coeffs[j] * rows[j] (exact), rows in echelon form."""
    n, m = len(rows[0]), len(rows)
    work = [(list(map(int, r)), [int(i == j) for j in range(m)]) for i, r in enumerate(rows)]
    work = [w for w in work if any(w[0])]
    out = []
    col = 0
    while work and col < n:
        while len([w for w in work if w[0][col]]) > 1:
            nz = sorted((w for w in work if w[0][col]), key=lambda w: abs(w[0][col]))
            piv = nz[0]
            for w in nz[1:]:
                q = w[0][col] // piv[0][col]
                w[0][:] = [a - q * b for a, b in zip(w[0], piv[0])]
                w[1][:] = [a - q * b for a, b in zip(w[1], piv[1])]
            work = [w for w in work if any(w[0])]
        piv = next((w for w in work if w[0][col]), None)
        if piv is not None:
            if piv[0][col] < 0:
                piv = ([-a for a in piv[0]], [-a for a in piv[1]])
                work = [w for w in work if w[0][col] == 0]
            else:
                work = [w for w in work if w is not piv]
            out.append((col, piv[0], piv[1]))
        col += 1
    return out


def mat_mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def transpose(a):
    return [list(r) for r in zip(*a)]


def inverse_q(a):
    n = len(a)
    aug = [[Fr(x) for x in r] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(a)]
    for c in range(n):
        p = next(i for i in range(c, n) if aug[i][c])
        aug[c], aug[p] = aug[p], aug[c]
        aug[c] = [x / aug[c][c] for x in aug[c]]
        for i in range(n):
            if i != c and aug[i][c]:
                f = aug[i][c]
                aug[i] = [x - f * y for x, y in zip(aug[i], aug[c])]
    return [r[n:] for r in aug]


def inertia(a):
    """(n_plus, n_minus) of a symmetric rational matrix by symmetric elimination."""
    m = [[Fr(x) for x in r] for r in a]
    n = len(m)
    pos = neg = 0
    idx = list(range(n))
    while idx:
        p = next((i for i in idx if m[i][i]), None)
        if p is None:
            pair = next(((i, j) for i in idx for j in idx if i < j and m[i][j]), None)
            if pair is None:
                break
            i, j = pair
            for k in range(n):      # row/column operation e_i += e_j
                m[i][k] += m[j][k]
            for k in range(n):
                m[k][i] += m[k][j]
            continue
        d = m[p][p]
        if d > 0:
            pos += 1
        else:
            neg += 1
        idx.remove(p)
        for i in idx:
            f = m[i][p] / d
            if f:
                for k in range(n):
                    m[i][k] -= f * m[p][k]
                for k in range(n):
                    m[k][i] -= f * m[k][p]
    return pos, neg


def smith_with_transform(mat):
    """U M V = D with U, V unimodular, D diagonal (|d_i| dividing |d_{i+1}|)."""
    a = [list(map(int, r)) for r in mat]
    n = len(a)
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]

    def rowop(i, j, q):
        a[i] = [x - q * y for x, y in zip(a[i], a[j])]
        U[i] = [x - q * y for x, y in zip(U[i], U[j])]

    def colop(i, j, q):
        for r in a:
            r[i] -= q * r[j]
        for r in V:
            r[i] -= q * r[j]

    def rowswap(i, j):
        a[i], a[j] = a[j], a[i]
        U[i], U[j] = U[j], U[i]

    def colswap(i, j):
        for r in a:
            r[i], r[j] = r[j], r[i]
        for r in V:
            r[i], r[j] = r[j], r[i]

    for t in range(n):
        while True:
            cand = [(abs(a[i][j]), i, j) for i in range(t, n) for j in range(t, n) if a[i][j]]
            if not cand:
                break
            _, i, j = min(cand)
            rowswap(t, i)
            colswap(t, j)
            p = a[t][t]
            done = True
            for i in range(t + 1, n):
                q = a[i][t] // p
                if q:
                    rowop(i, t, q)
                done = done and a[i][t] == 0
            for j in range(t + 1, n):
                q = a[t][j] // p
                if q:
                    colop(j, t, q)
                done = done and a[t][j] == 0
            if not done:
                continue
            bad = next(((i, j) for i in range(t + 1, n) for j in range(t + 1, n) if a[i][j] % p), None)
            if bad is None:
                break
            a[t] = [x + y for x, y in zip(a[t], a[bad[0]])]
            U[t] = [x + y for x, y in zip(U[t], U[bad[0]])]
    for t in range(n):
        if a[t][t] < 0:
            a[t] = [-x for x in a[t]]
            U[t] = [-x for x in U[t]]
    return U, a, V


# ---------------------------------------------------------------- discriminant group
class DiscriminantGroup:
    def __init__(self, gram21):
        self.gram21 = [[int(x) for x in r] for r in gram21]
        herm = hermite_with_transform(self.gram21)
        self.pivots = [c for c, _, _ in herm]
        self.R = [r for _, r, _ in herm]                  # pairing vectors of a Z-basis of L
        self.C = [c for _, _, c in herm]                  # basis element = sum C_ij p_j
        self.rank = len(self.R)
        self.M = [[sum(ci * rk for ci, rk in zip(self.C[i], self.R[k])) for k in range(self.rank)]
                  for i in range(self.rank)]
        assert self.M == transpose(self.M)
        self.U, self.D, self.V = smith_with_transform(self.M)
        assert mat_mul(mat_mul(self.U, self.M), self.V) == self.D
        self.d = [self.D[i][i] for i in range(self.rank)]
        self.nontriv = [i for i in range(self.rank) if self.d[i] > 1]
        self.moduli = [self.d[i] for i in self.nontriv]
        self.Vinv = inverse_q(self.V)
        self.Minv = inverse_q(self.M)
        self.gens = [[Fr(self.V[r][i], self.d[i]) for r in range(self.rank)] for i in self.nontriv]
        self.b = [[self.form(g, h) % 1 for h in self.gens] for g in self.gens]
        self.q = [self.form(g, g) % 2 for g in self.gens]
        self.signature = inertia(self.M)

    def coeffs(self, pv):
        """Coefficients a (basis of L) of the element of L (x) Q with pairing vector pv."""
        pv = [Fr(v) for v in pv]
        # pairing of basis element i (= sum_j C_ij p_j) with u equals sum_j C_ij pv_j
        pair = [sum(Fr(c) * p for c, p in zip(self.C[i], pv)) for i in range(self.rank)]
        a = [sum(self.Minv[i][k] * pair[k] for k in range(self.rank)) for i in range(self.rank)]
        recon = [sum(a[i] * self.R[i][j] for i in range(self.rank)) for j in range(len(pv))]
        assert recon == pv, "pairing vector outside L (x) Q"
        return a

    def form(self, a, b):
        return sum(a[i] * self.M[i][j] * b[j] for i in range(self.rank) for j in range(self.rank))

    def pair_pv(self, pv1, pv2):
        return self.form(self.coeffs(pv1), self.coeffs(pv2))

    def in_dual(self, pv):
        return all(Fr(v).denominator == 1 for v in pv)

    def coords(self, pv):
        a = self.coeffs(pv)
        c = [sum(Fr(self.D[i][i]) * self.Vinv[i][k] * a[k] for k in range(self.rank))
             for i in range(self.rank)]
        assert all(x.denominator == 1 for x in c), "element not in L*"
        return tuple(int(c[i]) % self.d[i] for i in self.nontriv)

    def bc(self, c1, c2):
        return sum(c1[i] * c2[j] * self.b[i][j] for i in range(len(c1)) for j in range(len(c2))) % 1

    def qc(self, c):
        return sum(c[i] * c[j] * (self.form(self.gens[i], self.gens[j]))
                   for i in range(len(c)) for j in range(len(c))) % 2

    def order(self, c):
        o = 1
        for ci, m in zip(c, self.moduli):
            o = lcm(o, m // gcd(ci, m))
        return o

    def add(self, c1, c2, k=1):
        return tuple((a + k * b) % m for a, b, m in zip(c1, c2, self.moduli))

    def span(self, gens):
        elems = {tuple(0 for _ in self.moduli)}
        for g in gens:
            new = set(elems)
            frontier = set(elems)
            while frontier:
                nxt = set()
                for e in frontier:
                    f = self.add(e, g)
                    if f not in new:
                        new.add(f)
                        nxt.add(f)
                frontier = nxt
            elems = new
        return elems

    def perp(self, gens):
        """All c in A_L with b(c, g) = 0 for every g (integer arithmetic mod N)."""
        N = 1
        for r in self.b:
            for v in r:
                N = lcm(N, v.denominator)
        bint = [[int(v * N) for v in r] for r in self.b]
        funcs = {tuple(sum(bint[i][j] * g[j] for j in range(len(g))) % N for i in range(len(g)))
                 for g in gens}
        funcs = [f for f in funcs if any(f)]
        return [c for c in product(*[range(m) for m in self.moduli])
                if all(sum(ci * fi for ci, fi in zip(c, f)) % N == 0 for f in funcs)]

    def primary(self, c, p):
        """p-primary component of c."""
        o = self.order(c)
        pp = 1
        while o % (pp * p) == 0:
            pp *= p
        rest = o // pp
        k = next(k for k in range(o) if k % pp == 1 % pp and k % rest == 0) if rest > 1 else 1
        return tuple((k * ci) % m for ci, m in zip(c, self.moduli))


# ---------------------------------------------------------------- analysis
def analyse(name, data, certified):
    dg = DiscriminantGroup(data["gram"])
    x = data["x_pairings"]
    G = data["G_pairings"]
    c2h = [str(Fr(v) / 2) for v in data["c2_pairings"]]
    cx, cG, cc2 = dg.coords(x), dg.coords(G), dg.coords(c2h)
    out = {"row": name, "rank": dg.rank, "signature": list(dg.signature), "smith_diag": dg.d,
           "moduli": dg.moduli, "disc_order": int(abs(prod_(dg.d))),
           "b_matrix": [[str(v) for v in r] for r in dg.b], "q_diag": [str(v) for v in dg.q],
           "x_coords": list(cx), "G_coords": list(cG), "c2_half_coords": list(cc2),
           "x_order": dg.order(cx), "G_order": dg.order(cG), "c2_half_order": dg.order(cc2),
           "x_squared": str(dg.pair_pv(x, x)), "x_q_mod2": str(dg.qc(cx)),
           "certified_surfaces": certified}
    surf = {}
    glue = []
    for s, rec in data["surfaces"].items():
        pv = rec["pairings"]
        assert dg.in_dual(pv)
        c = dg.coords(pv)
        pi2 = dg.pair_pv(pv, pv)
        S2 = Fr(rec["S_S"]) if "S_S" in rec else None
        xS = dg.pair_pv(x, pv)
        assert xS == Fr(rec["x_S"]), (s, xS, rec["x_S"])
        entry = {"coords": list(c), "order_mod_L": dg.order(c), "x_S": str(xS),
                 "x_S_integral": xS.denominator == 1, "b_x_S": str(dg.bc(cx, c)),
                 "c2_S": rec["c2_S"], "pi_squared": str(pi2)}
        if S2 is not None:
            perp2 = S2 - pi2
            entry.update(S_S=str(S2), perp_squared=str(perp2), hodge_index_ok=perp2 >= 0,
                         vertical=perp2 == 0,
                         wu_ok=(int(Fr(rec["c2_S"])) - int(S2)) % 2 == 0)
            if perp2 == 0:
                entry["vertical_in_L"] = dg.order(c) == 1
            if "chi_top" in rec:
                entry["noether_ok"] = (int(Fr(rec["chi_top"])) + int(Fr(rec["K_S_squared"]))) % 12 == 0
                entry["adjunction_ok"] = (int(Fr(rec["chi_top"])) - int(Fr(rec["K_S_squared"]))
                                          + int(S2)) == int(Fr(rec["c2_S"]))
        surf[s] = entry
        glue.append(c)
    K = dg.span(glue)
    Kperp = dg.perp(glue)
    kgens = sorted({c for c in glue if dg.order(c) > 1})
    out["surfaces"] = surf
    out["glue_K_order"] = len(K)
    out["glue_K_generators"] = [list(c) for c in kgens]
    out["K_perp_order"] = len(Kperp)
    out["x_in_K"] = cx in K
    out["x_in_K_perp"] = cx in set(Kperp)
    out["all_x_S_integral"] = all(e["x_S_integral"] for e in surf.values())
    out["obstructing_surfaces"] = sorted(k for k, e in surf.items() if not e["x_S_integral"])
    out["obstructing_certified"] = sorted(k for k in out["obstructing_surfaces"] if k in certified)
    # both glue scenarios Hg = 0 and Hg = <x> are consistent with every constraint
    xs = dg.span([cx])
    out["x_span_isotropic"] = all(dg.bc(a, b) == 0 for a in xs for b in xs)
    out["x_span_q_isotropic"] = all(dg.qc(a) == 0 for a in xs)
    out["scenario_Hg_x_consistent"] = out["x_span_isotropic"] and all(
        dg.bc(a, g) == 0 for a in xs for g in glue)
    out["scenario_Hg_0_consistent"] = True
    # primary decomposition of x and the exact gap
    prim = {}
    o = dg.order(cx)
    for p in (2, 3):
        if o % p == 0:
            cp = dg.primary(cx, p)
            match = sorted(s for s, e in surf.items() if tuple(e["coords"]) == cp)
            prim[str(p)] = {"coords": list(cp), "order": dg.order(cp), "equals_pi_of": match}
    out["x_primary"] = prim
    out["c2_half_equals_multiple_of_x"] = [k for k in range(o) if dg.add(tuple(0 for _ in cx), cx, k) == cc2]
    # family line x_n = (n/3) G + c2/2
    fam = {}
    for n, rec in data.get("family_line", {}).items():
        cn = dg.coords(rec["pairings"])
        bad = sorted(k for k, e in data["surfaces"].items()
                     if dg.pair_pv(rec["pairings"], e["pairings"]).denominator != 1)
        fam[n] = {"order": dg.order(cn), "N_D3": rec["N_D3"],
                  "obstructed_by": bad, "pairs_integrally_with_all_surfaces": not bad}
    out["family_line"] = fam
    return out, dg


def prod_(xs):
    out = 1
    for v in xs:
        out *= v
    return out


def family_from_geometry(geo):
    """x_n = (n/3) G + c2/2 pairings from geometry43.json (six-dimensional, row 43)."""
    chi = geo["chi"]
    G2 = Fr(geo["G_squared"])
    fam = {}
    for n in range(19):
        pv = [str(Fr(n, 3) * Fr(g) + Fr(c) / 2) for g, c in zip(geo["G_pairings"], geo["c2_pairings"])]
        fam[str(n)] = {"pairings": pv, "N_D3": str(Fr(chi, 24) - Fr(n * n, 9) * G2 / 2)}
    return fam


def main():
    geo = json.loads((HERE / "geometry43.json").read_text())
    rows7 = json.loads((HERE / "rows7.json").read_text())
    surf_cert = json.loads((HERE / "surfaces43.json").read_text())
    geo = dict(geo)
    geo["family_line"] = family_from_geometry(geo)
    cert = sorted(k for k, v in surf_cert["surfaces"].items() if v["certified"])
    out = {}
    r43, dg43 = analyse("3,1,5,1", geo, cert)
    out["row43_six_dim"] = r43
    r43b, _ = analyse("3,1,5,1", rows7["3,1,5,1"], [])
    out["row43_seven_dim"] = {k: r43b[k] for k in ("moduli", "x_order", "glue_K_order", "K_perp_order",
                                                    "x_in_K", "x_in_K_perp", "all_x_S_integral")}
    common = [s for s in geo["surfaces"] if s in rows7["3,1,5,1"]["surfaces"]]
    out["row43_cross_engine_agreement"] = {
        s: all(geo["surfaces"][s][k] == rows7["3,1,5,1"]["surfaces"][s][k]
               for k in ("c2_S", "G_S", "x_S", "S_S", "chi_top", "K_S_squared")) for s in common}
    r33, _ = analyse("1,3,7,3", rows7["1,3,7,3"], [])
    out["row33_seven_dim"] = r33
    (HERE / "analysis43.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    for key in ("row43_six_dim", "row33_seven_dim"):
        r = out[key]
        print(key, {k: r[k] for k in ("moduli", "signature", "x_coords", "x_order", "c2_half_coords",
                                      "glue_K_order", "glue_K_generators", "K_perp_order", "x_in_K",
                                      "x_in_K_perp", "all_x_S_integral", "x_primary",
                                      "c2_half_equals_multiple_of_x", "scenario_Hg_x_consistent",
                                      "obstructing_surfaces", "obstructing_certified")})
        for s, e in r["surfaces"].items():
            print("  ", s, e["coords"], e["order_mod_L"], e["x_S"], e.get("perp_squared"), e.get("vertical"))
        print("  family:", {n: (f["order"], f["N_D3"], len(f["obstructed_by"])) for n, f in r["family_line"].items()})
    print("row43 seven-dim:", out["row43_seven_dim"])
    print("cross-engine:", out["row43_cross_engine_agreement"])


if __name__ == "__main__":
    main()
