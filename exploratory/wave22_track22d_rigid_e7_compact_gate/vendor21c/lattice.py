# Provenance: verbatim copy of f82aad1:exploratory/wave21_track21c_rigid_e7_proton_safety/lattice.py (Wave 21 Track 21C, read with git show; this line added).
"""Exact charge lattice, Smith normal form and tier A classes (Python ints only).

L = Z-span of the Stuckelberg/instanton charge vectors (Theta_{4,5,6;D}) over the divisor
basis of B. An SM-singlet operator O with Dynkin charges a(O) = (a4,a5,a6) is exactly allowed
iff a(O) is in L. Classes live in Z^3/L = (+) Z_{d_i} (Smith invariants d_i).
"""
from __future__ import annotations

from fractions import Fraction as Fr

import flux as fx

H = Fr(1, 2)


# ---------------------------------------------------------------- integer linear algebra
def smith(A):
    """Smith normal form of an integer m x n matrix: returns (U, D, V) with U A V = D.

    U (m x m) and V (n x n) unimodular, D diagonal with d1 | d2 | ... (non-negative).
    """
    m, n = len(A), len(A[0])
    D = [list(map(int, r)) for r in A]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]

    def swap_rows(M, i, j):
        M[i], M[j] = M[j], M[i]

    def swap_cols(M, i, j):
        for r in M:
            r[i], r[j] = r[j], r[i]

    def add_row(M, src, dst, k):   # row dst += k row src
        M[dst] = [x + k * y for x, y in zip(M[dst], M[src])]

    def add_col(M, src, dst, k):   # col dst += k col src
        for r in M:
            r[dst] += k * r[src]

    t = 0
    while t < min(m, n):
        # pivot: smallest nonzero |entry| in the remaining block
        cands = [(abs(D[i][j]), i, j) for i in range(t, m) for j in range(t, n) if D[i][j] != 0]
        if not cands:
            break
        _, pi, pj = min(cands)
        swap_rows(D, t, pi)
        swap_rows(U, t, pi)
        swap_cols(D, t, pj)
        swap_cols(V, t, pj)
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                q = D[i][t] // D[t][t]
                if q:
                    add_row(D, t, i, -q)
                    add_row(U, t, i, -q)
                if D[i][t] != 0:
                    swap_rows(D, t, i)
                    swap_rows(U, t, i)
                    done = False
            for j in range(t + 1, n):
                q = D[t][j] // D[t][t]
                if q:
                    add_col(D, t, j, -q)
                    add_col(V, t, j, -q)
                if D[t][j] != 0:
                    swap_cols(D, t, j)
                    swap_cols(V, t, j)
                    done = False
            if done:
                # divisibility: if some entry of the block is not divisible, fold its row in
                bad = next(((i, j) for i in range(t + 1, m) for j in range(t + 1, n)
                            if D[i][j] % D[t][t] != 0), None)
                if bad is not None:
                    add_row(D, bad[0], t, 1)
                    add_row(U, bad[0], t, 1)
                    done = False
        if D[t][t] < 0:
            D[t] = [-x for x in D[t]]
            U[t] = [-x for x in U[t]]
        t += 1
    return U, D, V


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def det_int(A):
    from geometry import det
    return det(A)


def lattice_generators(phi):
    """Charge vectors (rows 4,5,6) for the basis divisors of B: sigma, E1, E2, F, sigma_A."""
    th = fx.theta(phi)
    cols = [[th[i][a] for i in (3, 4, 5)] for a in range(4)]
    cols.append(fx.theta_sigma_a(phi)[3:6])
    for c in cols:
        assert all(Fr(x).denominator == 1 for x in c), "Theta must be integral"
    return [[int(x) for x in c] for c in cols]


class ChargeLattice:
    def __init__(self, gens):
        self.gens = [list(g) for g in gens]
        A = [[g[i] for g in self.gens] for i in range(3)]          # 3 x k, columns = generators
        self.A = A
        U, D, V = smith(A)
        assert matmul(matmul(U, A), V) == D
        self.U, self.D, self.V = U, D, V
        self.invariants = [D[i][i] if i < len(D[0]) else 0 for i in range(3)]
        assert all(d >= 0 for d in self.invariants)
        self.rank = sum(1 for d in self.invariants if d != 0)

    @property
    def group(self):
        """Nontrivial cyclic factors of Z^3/L (0 means a free Z factor)."""
        return [d for d in self.invariants if d != 1]

    @property
    def order(self):
        if any(d == 0 for d in self.invariants):
            return 0
        o = 1
        for d in self.invariants:
            o *= d
        return o

    def cls(self, v):
        """Class of an integer vector in Z^3/L as a tuple over the invariants (mod d_i)."""
        w = [sum(self.U[i][k] * int(v[k]) for k in range(3)) for i in range(3)]
        return tuple((w[i] % d) if d else w[i] for i, d in enumerate(self.invariants))

    def contains(self, v):
        return all(x == 0 for x in self.cls(v))

    def witness(self, v):
        """Integer coefficients x with sum x_k gens_k = v (None if v not in L)."""
        if not self.contains(v):
            return None
        w = [sum(self.U[i][k] * int(v[k]) for k in range(3)) for i in range(3)]
        y = [0] * len(self.gens)
        for i, d in enumerate(self.invariants):
            if d:
                y[i] = w[i] // d
        x = [sum(self.V[j][i] * y[i] for i in range(len(self.gens))) for j in range(len(self.gens))]
        chk = [sum(x[k] * self.gens[k][i] for k in range(len(self.gens))) for i in range(3)]
        assert chk == [int(t) for t in v]
        return x

    def subgroup_generated(self, c):
        """All multiples of class c (finite group only)."""
        out = []
        cur = tuple(0 for _ in c)
        while True:
            out.append(cur)
            cur = tuple((x + y) % d if d else x + y for x, y, d in zip(cur, c, self.invariants))
            if cur == out[0] or len(out) > 10 ** 6:
                break
        return set(out)


# ---------------------------------------------------------------- operator charges
def dynkin456(b_total):
    """(a4,a5,a6) of an SM-singlet operator from its total (b4,b5,b6); b3 = 6 b4/5 (Y = 0)."""
    b4, b5, b6 = (Fr(x) for x in b_total)
    a = (-Fr(4, 5) * b4 + b5, b4 - 2 * b5 + b6, b5 - 2 * b6)
    assert all(x.denominator == 1 for x in a), (b_total, a)
    return tuple(int(x) for x in a)


def bsum(*fields):
    return tuple(sum(Fr(f[k]) for f in fields) for k in range(3))


def neg(b):
    return tuple(-Fr(x) for x in b)


def operators(copy):
    """Total (b4,b5,b6) of every operator in the tier A test, for d^c/L in `copy`."""
    Q, U_, E = fx.Q_B, fx.UC_B, fx.EC_B
    D_ = L_ = fx.COPIES[copy]
    Hu = fx.HU_B
    Hd = fx.hd_b(copy)
    S1, S2, N = fx.SINGLETS_56["S1"], fx.SINGLETS_56["S2"], fx.SINGLETS_56["nuc"]
    Tu, Td = Hu, Hd                                  # triplet partners carry the Higgs charges
    Tdp, Tup = neg(Hu), neg(Hd)                      # inert partners T_d', T_u'
    return {
        "QLd": bsum(Q, L_, D_), "LLe": bsum(L_, L_, E), "udd": bsum(U_, D_, D_), "LHu": bsum(L_, Hu),
        "mu_HuHd": bsum(Hu, Hd),
        "Y_QuHu": bsum(Q, U_, Hu), "Y_QdHd": bsum(Q, D_, Hd), "Y_LeHd": bsum(L_, E, Hd),
        "Y_LHunu": bsum(L_, Hu, N),
        "QQQL": bsum(Q, Q, Q, L_), "uude": bsum(U_, U_, D_, E),
        "TuTd": bsum(Tu, Td), "TuTdp": bsum(Tu, Tdp), "TupTd": bsum(Tup, Td), "TupTdp": bsum(Tup, Tdp),
        "TuQQ": bsum(Tu, Q, Q), "TdQL": bsum(Td, Q, L_),
        "S1": S1, "S2": S2, "nuc": N, "S1S2": bsum(S1, S2), "nucnuc": bsum(N, N),
    }


# the 56 singlets have half-integral b4 and are not SM-singlet operators by themselves in the
# Dynkin-456 projection unless paired; their Dynkin charges are still integral (Y = 0 fields).
FORBIDDEN = ("QLd", "LLe", "udd", "LHu")
YUKAWAS = ("Y_QuHu", "Y_QdHd", "Y_LeHd")


def tier_a(phi, copy):
    lat = ChargeLattice(lattice_generators(phi))
    ops = operators(copy)
    a = {k: dynkin456(v) for k, v in ops.items()}
    cls = {k: lat.cls(v) for k, v in a.items()}
    zero = tuple(0 for _ in lat.invariants)
    forb = {k: cls[k] != zero for k in FORBIDDEN}
    yuk = {k: cls[k] == zero for k in YUKAWAS}
    mu_cls = cls["mu_HuHd"]
    if lat.order == 0:
        G = None
    else:
        G = lat.subgroup_generated(mu_cls)
    coinc = {k: (cls[k] in G) if G is not None else None for k in FORBIDDEN}
    passes = (all(forb.values()) and all(yuk.values()) and G is not None
              and not any(coinc[k] for k in FORBIDDEN))
    return {
        "invariants": lat.invariants, "group": lat.group, "order": lat.order,
        "charges": a, "classes": cls, "forbidden": forb, "yukawas_allowed": yuk,
        "mu_class": mu_cls, "mu_direct_allowed": mu_cls == zero,
        "coincident_with_mu_subgroup": coinc, "tier_a_pass": passes,
        "rpv_minus_mu": tuple(x - y for x, y in zip(a["QLd"], a["mu_HuHd"])),
        "rpv_minus_mu_in_L": lat.contains(tuple(x - y for x, y in zip(a["QLd"], a["mu_HuHd"]))),
        "e4_in_L": lat.contains((1, 0, 0)),
        "lattice": lat,
    }


if __name__ == "__main__":
    import sympy
    from sympy.matrices.normalforms import smith_normal_form
    phi = fx.flux_matrix(**fx.P0)
    gens = lattice_generators(phi)
    print("generators", gens)
    lat = ChargeLattice(gens)
    print("own SNF invariants", lat.invariants)
    print("sympy SNF", smith_normal_form(sympy.Matrix(lat.A), domain=sympy.ZZ))
    r = tier_a(phi, "A")
    for k in ("invariants", "charges", "classes", "forbidden", "yukawas_allowed", "mu_class",
              "coincident_with_mu_subgroup", "tier_a_pass", "rpv_minus_mu", "rpv_minus_mu_in_L", "e4_in_L"):
        print(k, r[k])
