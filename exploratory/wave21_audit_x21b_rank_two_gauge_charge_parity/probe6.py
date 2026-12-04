"""Probe 6: three-family flux in the integral matter-surface plus divisor-product lattice.

Setting (I x A, survivor Y = -omega_2/2, U(1)' generator 6 omega_1, Lin-Weigand chamber):
  M  = Z-span of all products D_i D_j restricted to the resolved fourfold Y (12 or 7 divisors);
  V  = M (x) Q with its nondegenerate intersection form (h^{1,1}(Y) is spanned by the divisors);
  phi = the functional  S -> (G4 - c2/2) . S  on V, written in an M basis.
For every integral G4 - c2/2 the vertical projection lies in Sat(M)^dual, a subset of M^dual, so
  * no phi integral on M (phi in Z^r)          -> EXCLUDED-ON-LATTICE (certified, all G4);
  * some phi with lambda = GM^{-1} phi in Z^r   -> GO-WITNESS on M (a vertical integral flux);
  * otherwise                                   -> saturation / Hodge-conditional gap.
Rows: transversality (base . base, base . S0), unbroken SU(3) x SU(2) (base . E1, F1, F2),
massless hypercharge (base . 3 omega_2), and either a massless U(1)' (base . 6 omega_1) or the
massive branch, where only the four Green-Schwarz combinations with vanishing spectrum anomaly
are imposed (6 omega_1 . {W2, W3, 6 b_YY, 3 b_12}).  Chiral indices: Q = 3, L = D1 (3),
u^c = T2 (-3), e^c = S5 (3), d^c = T4 (3), S3 = 0 and the vectorlike Higgs pair D2 = 0.  The
anomaly matrix on the remaining loci (D3, T1, T3, T5, S1, S2, S4, S6) has rank 8 (rank 7 with
kernel S2 = nu^c in the massive branch), so these chiral indices are then fixed by anomaly
cancellation for vertical flux (Cvetic-Grimm-Klevers 1210.6034; Bies-Mayrhofer-Weigand
1706.08528): exotics vanish and nu^c = 3 (massless) or is set by Theta (massive).
"""
import pathlib
import sys
from fractions import Fraction as Fr
from itertools import combinations_with_replacement

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices.normalforms import smith_normal_decomp

from chow import IxA
from lattice import shioda, surface_Q

sys.set_int_max_str_digits(0)

TARGETS = {"Q": 3, "D1": 3, "T2": -3, "S5": 3, "S3": 0, "T4": 3, "D2": 0}


# ------------------------------------------------------------------ exact linear algebra helpers
def rref_pivots(rows):
    """Indices of a maximal independent subset of rows (Fractions)."""
    basis, piv, idx = [], [], []
    for i, r in enumerate(rows):
        v = list(r)
        for b, p in zip(basis, piv):
            if v[p]:
                f = v[p] / b[p]
                v = [x - f * y for x, y in zip(v, b)]
        nz = next((j for j, x in enumerate(v) if x), None)
        if nz is not None:
            basis.append(v)
            piv.append(nz)
            idx.append(i)
    return idx


def solve_rational(A, b):
    """Solve the square nonsingular system A x = b over Q (Fractions)."""
    n = len(A)
    M = [list(map(Fr, A[i])) + [Fr(b[i])] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c]:
                f = M[i][c] / M[c][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def lcm_den(vals):
    out = 1
    for v in vals:
        out = sp.ilcm(out, Fr(v).denominator)
    return int(out)


def smith(Mat):
    D, L, R = (x.to_Matrix() for x in smith_normal_decomp(DomainMatrix.from_Matrix(sp.Matrix(Mat)).convert_to(sp.ZZ)))
    return D, L, R


def int_affine_solutions(A, b):
    """All integer x with A x = b (A, b rational): (particular x0, kernel basis) or None."""
    A = [[Fr(v) for v in r] for r in A]
    rows, rhs = [], []
    for r, bi in zip(A, b):
        d = lcm_den(list(r) + [bi])
        rows.append([int(v * d) for v in r])
        rhs.append(int(Fr(bi) * d))
    D, L, R = smith(rows)
    c = L * sp.Matrix(rhs)
    nr, n = D.rows, D.cols
    y = [0] * n
    free = []
    for i in range(n):
        d = D[i, i] if i < nr else 0
        if d == 0:
            free.append(i)
            if i < nr and c[i] != 0:
                return None
            continue
        if c[i] % d:
            return None
        y[i] = c[i] // d
    if any(c[i] != 0 for i in range(n, nr)):
        return None
    x0 = R * sp.Matrix(y)
    ker = [list(R[:, i]) for i in free]
    assert sp.Matrix(rows) * x0 == sp.Matrix(rhs)
    return [int(v) for v in x0], [[int(v) for v in k] for k in ker]


# ------------------------------------------------------------------ the model and its lattice
class FluxLattice:
    def __init__(self, base, W2, W3, alpha, beta):
        self.m = m = IxA(base, W2, W3, alpha, beta)
        R = self.R = m.R
        self.D = m.divisors()
        self.prods = m.products()
        self.names = list(self.prods)
        G = [[m.on_Y(R.mul(self.prods[a], self.prods[b])) for b in self.names] for a in self.names]
        assert all(v.denominator == 1 for r in G for v in r)
        self.G = G
        self.idx = rref_pivots(G)
        self.r = len(self.idx)
        GII = [[G[i][j] for j in self.idx] for i in self.idx]
        self.GII = GII
        # coordinates of every product in the V basis {prod_i : i in idx}
        C = []
        for a in range(len(self.names)):
            C.append(solve_rational(GII, [G[a][j] for j in self.idx]))
        den = lcm_den([v for r in C for v in r])
        Cint = sp.Matrix([[int(v * den) for v in r] for r in C])
        H = hermite_normal_form(Cint.T)              # columns: a Z-basis of the span of the products
        rowsH = [list(H.col(i)) for i in range(H.cols) if any(H.col(i))]
        assert len(rowsH) == self.r
        self.Bm = [[Fr(int(v), den) for v in r] for r in rowsH]      # M basis in V coords
        self.GM = [[sum(self.Bm[i][k] * GII[k][l] * self.Bm[j][l] for k in range(self.r) for l in range(self.r))
                    for j in range(self.r)] for i in range(self.r)]
        assert all(v.denominator == 1 for r in self.GM for v in r)
        self.GM = [[int(v) for v in r] for r in self.GM]
        self.Bm_inv = sp.Matrix(self.Bm).inv()
        cY = m.chern_Y()
        self.c2 = cY[2]
        self.chi = m.on_Y(cY[4])
        self.c2X = R.degree_part(m.chern_X5(), 2)

    # pairings and coordinates
    def pair_products(self, poly, ambient):
        m, R = self.m, self.R
        f = (lambda x: m.integrate(R.mul(poly, x))) if ambient else (lambda x: m.on_Y(R.mul(poly, x)))
        return [f(self.prods[self.names[i]]) for i in self.idx]

    def mcoords(self, poly, ambient=False):
        v = solve_rational(self.GII, self.pair_products(poly, ambient))
        a = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in v]]) * self.Bm_inv
        return [Fr(int(x.p), int(x.q)) for x in a]

    def c2_dot(self, poly, ambient=False):
        m, R = self.m, self.R
        return m.integrate(R.mul(poly, self.c2X)) if ambient else m.on_Y(R.mul(poly, self.c2))

    # named classes
    def classes(self):
        m, R = self.m, self.R
        neg = lambda p: R.scale(-1, p)
        E0 = R.add(m.W2, neg(m.E1))
        F0 = R.add(m.W3, neg(m.F1), neg(m.F2))
        S1p = R.add(m.S1, neg(m.F1))
        K, al, be = m.Kbar, m.alpha, m.beta
        C1 = R.add(K, neg(al))
        C2r = R.add(K, neg(be), neg(m.W3))
        B2 = R.add(K, neg(al), be)
        V = R.add(m.U, m.S1, be)
        Dbin = R.add(C1, V)
        surf = {"Q": (surface_Q(m), False),
                "D1": (R.prod(E0, S1p, C2r), True),
                "T2": (R.prod(F0, m.U, C1), True),
                "S5": (R.prod(m.U, C1, C2r), True),
                "S3": (R.prod(m.S0, B2, C1), True),
                "T4": (R.add(R.prod(F0, R.add(K, B2), Dbin), neg(R.prod(F0, C1, B2))), True),
                "D2": (R.add(R.prod(E0, Dbin, m.Y), neg(R.prod(E0, m.S0, Dbin))), True)}
        w1, w2 = shioda(m)
        return surf, w1, w2

    def constraint_rows(self, branch):
        """List of (label, M-coords, target for phi)."""
        m, R = self.m, self.R
        surf, w1, w2 = self.classes()
        base = [self.D[g] for g in m.base.gens]
        out = []

        def add(label, poly, tgt, ambient=False):
            a = self.mcoords(poly, ambient)
            out.append((label, a, Fr(tgt) - self.c2_dot(poly, ambient) / 2))

        gens = m.base.gens
        for (i, a), (j, b) in combinations_with_replacement(list(enumerate(base)), 2):
            add(f"{gens[i]}*{gens[j]}", R.mul(a, b), 0)
        six1, three2 = R.scale(6, w1), R.scale(3, w2)
        for i, a in enumerate(base):
            add(f"{gens[i]}*S0", R.mul(a, m.S0), 0)
            for nm in ("E1", "F1", "F2"):
                add(f"{gens[i]}*{nm}", R.mul(a, self.D[nm]), 0)
            add(f"{gens[i]}*3w2", R.mul(a, three2), 0)
            if branch == "massless":
                add(f"{gens[i]}*6w1", R.mul(a, six1), 0)
        if branch == "massive":
            bYY6 = R.add(R.scale(6, m.Kbar), R.scale(-3, m.alpha), R.scale(-1, m.W3))
            b12_3 = R.add(R.scale(3, m.Kbar), R.scale(-3, m.alpha), R.scale(3, m.beta), m.W3)
            for lab, X in (("W2", m.W2), ("W3", m.W3), ("6bYY", bYY6), ("3b12", b12_3)):
                add(f"6w1*{lab}", R.mul(six1, X), 0)
        for name, (S, amb) in surf.items():
            add(name, S, TARGETS[name], amb)
        return out

    def theta_rows(self):
        """M-coords and c2/2 offsets of the gauging functionals Theta_a = G4 . 6w1 . D_a."""
        m, R = self.m, self.R
        _, w1, _ = self.classes()
        six1 = R.scale(6, w1)
        out = []
        for g in m.base.gens:
            S = R.mul(self.D[g], six1)
            out.append((g, self.mcoords(S), self.c2_dot(S) / 2))
        return out

    def analyse(self, branch):
        rows = self.constraint_rows(branch)
        A = [r[1] for r in rows]
        g = [r[2] for r in rows]
        As = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in A])
        gs = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in g])
        rank, arank = As.rank(), As.row_join(gs).rank()
        res = {"branch": branch, "n_rows": len(rows), "rank_M": self.r, "rank_rows": int(rank),
               "rational_consistent": bool(rank == arank),
               "rows_integral_in_M": all(x.denominator == 1 for r in A for x in r)}
        if rank != arank:
            res["verdict"] = "EXCLUDED-RATIONALLY"
            return res
        dual = int_affine_solutions(A, g)                      # phi in Z^r
        res["phi_integral_on_M_exists"] = dual is not None
        AG = [[sum(Fr(a[k]) * self.GM[k][j] for k in range(self.r)) for j in range(self.r)] for a in A]
        prim = int_affine_solutions(AG, g)                     # lambda in Z^r
        res["lambda_in_M_exists"] = prim is not None
        if dual is not None:
            res["dual_kernel_rank"] = len(dual[1])
        if prim is not None:
            res["M_kernel_rank"] = len(prim[1])
        res["verdict"] = ("GO-WITNESS-ON-M" if prim is not None else
                          "SATURATION-CONDITIONAL" if dual is not None else "EXCLUDED-ON-LATTICE")
        self._last = (A, g, dual, prim)
        return res

    # flux data for a lambda in M coords
    def flux_data(self, lam):
        r = self.r
        c2m = self.mcoords(self.c2)
        G4 = [Fr(lam[i]) + c2m[i] / 2 for i in range(r)]
        G4sq = sum(G4[i] * self.GM[i][j] * G4[j] for i in range(r) for j in range(r))
        return {"G4_squared": G4sq, "chi_over_24": self.chi / 24, "N_D3": self.chi / 24 - G4sq / 2}

    def theta_of_lambda(self, lam):
        out = {}
        for g, a, off in self.theta_rows():
            phi = sum(Fr(a[i]) * sum(self.GM[i][j] * lam[j] for j in range(self.r)) for i in range(self.r))
            out[g] = phi + off
        return out


def toric_row(row):
    from toric import ks410
    t = ks410()
    b = t.chow_base()
    as_d = lambda v: {g: c for g, c in zip(b.gens, v) if c}
    return b, as_d(row["W2"]), as_d(row["W3"]), as_d(row["alpha"]), as_d(row["beta"])


def ks410_analysis(row_index=0, path="ks410_rows.json"):
    import json
    import time
    rows = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
    good = [r for r in rows if r["survivor_loci_nonempty"]]
    good.sort(key=lambda r: (sum(len(v) for v in r["fixed"].values()), len(r["nonnef"]), sum(abs(x) for x in r["beta"])))
    row = good[row_index]
    t0 = time.time()
    L = FluxLattice(*toric_row(row))
    out = {"row": {k: row[k] for k in ("W2", "W3", "alpha", "beta", "fixed", "nonnef", "h0")},
           "rank_M": L.r, "chi": str(L.chi), "setup_seconds": round(time.time() - t0, 1)}
    for br in ("massless", "massive"):
        out[br] = L.analyse(br)
        out[br]["_sol"] = L._last
    return L, out


def quadratic_has_root_mod_p(p, a0, a1, a2):
    """Exact existence of t in F_p^k with a0 + a1.t + t^T a2 t = 0 (p odd), by diagonalizing the
    symmetric part over F_p: a free variable with a linear term always gives a root; otherwise
    complete squares to c + sum a_i v_i^2 with rank r: r = 0 needs c = 0, r = 1 needs -c/a_1 a
    square (Euler's criterion), r >= 2 always has a root."""
    k = len(a1)
    inv2 = pow(2, -1, p)
    A = [[((a2[i][j] + a2[j][i]) * inv2) % p for j in range(k)] for i in range(k)]
    b = [x % p for x in a1]
    c = a0 % p
    # symmetric Gaussian elimination with congruence transforms, tracking the linear term
    n = k
    S = [[int(i == j) for j in range(n)] for i in range(n)]       # t = S u
    diag = []
    used = 0
    M = [row[:] for row in A]
    for col in range(n):
        piv = next((i for i in range(used, n) if M[i][i] % p), None)
        if piv is None:
            # make a nonzero diagonal from an off-diagonal entry: u_i -> u_i + u_j
            pair = next(((i, j) for i in range(used, n) for j in range(used, n) if i != j and M[i][j] % p), None)
            if pair is None:
                break
            i, j = pair
            for r in range(n):
                M[r][i] = (M[r][i] + M[r][j]) % p
            for r in range(n):
                M[i][r] = (M[i][r] + M[j][r]) % p
            for r in range(n):
                S[r][i] = (S[r][i] + S[r][j]) % p
            piv = i
        # swap piv to position `used`
        for X in (M,):
            X[used], X[piv] = X[piv], X[used]
            for r in range(n):
                X[r][used], X[r][piv] = X[r][piv], X[r][used]
        for r in range(n):
            S[r][used], S[r][piv] = S[r][piv], S[r][used]
        d = M[used][used] % p
        dinv = pow(d, -1, p)
        for i in range(used + 1, n):
            f = (M[i][used] * dinv) % p
            if f:
                for r in range(n):
                    M[i][r] = (M[i][r] - f * M[used][r]) % p
                for r in range(n):
                    M[r][i] = (M[r][i] - f * M[r][used]) % p
                for r in range(n):
                    S[r][i] = (S[r][i] - f * S[r][used]) % p
        diag.append(d)
        used += 1
    # linear term in u coordinates: beta = S^T b
    beta = [sum(S[r][i] * b[r] for r in range(n)) % p for i in range(n)]
    r = len(diag)
    if any(beta[i] for i in range(r, n)):
        return True
    for i in range(r):
        c = (c - beta[i] * beta[i] * pow(4 * diag[i], -1, p)) % p
    if r == 0:
        return c == 0
    if r == 1:
        x = (-c * pow(diag[0], -1, p)) % p
        return x == 0 or pow(x, (p - 1) // 2, p) == 1
    return True


def lifting_exists(p, k, q0, lin, quad, c0, cl, max_nodes=20_000_000):
    """Exact search for t in Z^k with lambda(t).lambda(t) p-integral (and, at p = 2, the Wu
    condition), by lifting t one p-adic digit at a time.  Each condition is F(t) = 0 mod p^e for
    an integer polynomial F, which depends only on t mod p^e, so a residue failing at precision
    p^j fails for every lift.  Returns (True, sample residue, nodes), (False, None, nodes) or
    (None, None, nodes) if the node budget is exhausted."""
    import itertools
    import sympy as sp

    def integer_poly(c_const, c_lin, c_quad):
        coeffs = [sp.Rational(c_const)] + [sp.Rational(x) for x in c_lin] + \
                 [sp.Rational(x) for row in c_quad for x in row]
        D = int(sp.ilcm(*[c.q for c in coeffs], 1))
        a0 = int(sp.Rational(c_const) * D)
        a1 = [int(sp.Rational(x) * D) for x in c_lin]
        a2 = [[int(sp.Rational(x) * D) for x in row] for row in c_quad]
        return D, (a0, a1, a2)

    def vp(n):
        v = 0
        while n % p == 0:
            n //= p
            v += 1
        return v

    def ev(F, t):
        a0, a1, a2 = F
        return a0 + sum(a1[i] * t[i] for i in range(k)) + sum(a2[i][j] * t[i] * t[j] for i in range(k) for j in range(k))

    conds = []
    D1, F1 = integer_poly(q0, lin, quad)
    if vp(D1):
        conds.append((F1, vp(D1)))
    if p == 2:
        D2, F2 = integer_poly(sp.Rational(q0) + sp.Rational(c0), [sp.Rational(a) + sp.Rational(b) for a, b in zip(lin, cl)], quad)
        conds.append((F2, vp(D2) + 1))
    if not conds:
        return True, [0] * k, 0
    fp_decided = None
    if p != 2 and len(conds) == 1 and conds[0][1] == 1 and k > 0:
        a0, a1, a2 = conds[0][0]
        fp_decided = quadratic_has_root_mod_p(p, a0, a1, a2)
        if not fp_decided:
            return False, None, 0
    E = max(e for _, e in conds)
    budget = {"nodes": 0}

    class Budget(Exception):
        pass

    def dfs(j, t):
        """Depth-first: descend as soon as a digit passes at precision p^(j+1)."""
        pj = p ** j
        for digits in itertools.product(range(p), repeat=k):
            budget["nodes"] += 1
            if budget["nodes"] > max_nodes:
                raise Budget
            t2 = [t[i] + digits[i] * pj for i in range(k)]
            if all(ev(F, t2) % (p ** min(j + 1, e)) == 0 for F, e in conds):
                if j + 1 == E:
                    return t2
                r = dfs(j + 1, t2)
                if r is not None:
                    return r
        return None

    try:
        r = dfs(0, [0] * k)
    except Budget:
        # existence already decided exactly over F_p: report it, without a sample residue
        return (True if fp_decided else None), None, budget["nodes"]
    return (True, r, budget["nodes"]) if r is not None else (False, None, budget["nodes"])


def vertical_screen(L, sol, box=None, enum_limit=3_000_000):
    """Necessary conditions for a purely vertical integral flux on the dual solution family
    phi = phi0 + sum t_i k_i (t integral): lambda = GM^{-1} phi must be an integral class, so
    lambda.lambda in Z and Wu: lambda.lambda + lambda.c2 in 2Z (equivalently N_D3 in Z).
    Both are periodic in t modulo P = 2 * lcm(denominators); the full period box is scanned.
    Returns the number of residues passing and a sample."""
    A, g, dual, prim = sol
    if dual is None:
        return {"family": None}
    phi0, ker = dual
    r = L.r
    GMs = sp.Matrix(L.GM)
    GMi = GMs.inv()
    c2m = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in L.mcoords(L.c2)]])
    lam0 = GMi * sp.Matrix(phi0)
    lams = [GMi * sp.Matrix(k) for k in ker]
    c2c2 = (c2m * GMs * c2m.T)[0]
    q0 = (lam0.T * GMs * lam0)[0]
    lin = [2 * (lam0.T * GMs * l)[0] for l in lams]
    quad = [[(a.T * GMs * b)[0] for b in lams] for a in lams]
    c0 = (c2m * GMs * lam0)[0]
    cl = [(c2m * GMs * l)[0] for l in lams]
    dens = [q0, c0] + lin + cl + [x for row in quad for x in row]
    P = 2 * int(sp.ilcm(*[sp.Rational(d).q for d in dens], 1))
    k = len(lams)
    import itertools
    from sympy import factorint

    def val(x, p):
        x = sp.Rational(x)
        if x == 0:
            return 10 ** 9
        v, n, d = 0, x.p, x.q
        while n % p == 0:
            n //= p
            v += 1
        while d % p == 0:
            d //= p
            v -= 1
        return v

    def Qt(t):
        return q0 + sum(lin[i] * t[i] for i in range(k)) + sum(quad[i][j] * t[i] * t[j] for i in range(k) for j in range(k))

    def Ct(t):
        return c0 + sum(cl[i] * t[i] for i in range(k))

    # Local conditions: lambda.lambda is p-integral for every p, and at p = 2 also
    # v_2(lambda.lambda + lambda.c2) >= 1.  Each depends on t mod p^{v_p(P)} (P = 2 lcm), so the
    # global condition is satisfiable iff every local one is (Chinese remainder theorem).
    local = {}
    for p, e in factorint(P).items():
        mod = p ** e
        if mod ** k > enum_limit:
            # Box too large to enumerate: exact digit-by-digit lifting search for one residue.
            found, smp, nodes = lifting_exists(p, k, q0, lin, quad, c0, cl)
            local[p] = {"modulus": mod, "residues": mod ** k, "method": "lifting", "nodes": nodes,
                        "passing": None if found is None else (0 if not found else None),
                        "exists": found, "sample": smp, "skipped": found is None}
            continue
        npass, smp = 0, None
        for t in itertools.product(range(mod), repeat=k):
            ll = Qt(t)
            ok = val(ll, p) >= 0 and (p != 2 or val(ll + Ct(t), 2) >= 1)
            if ok:
                npass += 1
                if smp is None:
                    smp = list(t)
        local[p] = {"modulus": mod, "residues": mod ** k, "passing": npass, "sample": smp}
    if any(v["passing"] == 0 or v.get("exists") is False for v in local.values()):
        exists = False
    elif any(v.get("skipped") for v in local.values()):
        exists = None
    else:
        exists = True
    sample = None
    if exists and k and all(v.get("sample") is not None for v in local.values()):
        # assemble one global residue by CRT
        t = []
        for i in range(k):
            res, mods = [], []
            for p, v in local.items():
                res.append(v["sample"][i]); mods.append(v["modulus"])
            from sympy.ntheory.modular import crt
            t.append(int(crt(mods, res)[0]))
        ll, lc = Qt(t), Ct(t)
        assert ll.q == 1 and (ll + lc) % 2 == 0
        sample = (t, str(ll), str(lc))
    return {"family_rank": k, "period": P, "local": {str(p): v for p, v in local.items()},
            "vertical_integral_candidate_exists": exists, "sample": sample,
            "lambda0_sq": str(q0), "lambda0_c2": str(c0), "c2_sq": str(c2c2),
            "c2_sq_expected_480_plus_chi_over_3": str(480 + sp.Rational(L.chi.numerator, L.chi.denominator) / 3)}
