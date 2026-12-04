"""Independent reconstruction of the P39 base and the F11 fourfold (Audit X16B).

Written from scratch for the audit. It shares no code with Track 16B.
Inputs are parsed from the verbatim excerpt of arXiv:2102.10115
(source_excerpt_2102_10115.tex): the Cox grading (B.46), the SR ideal (B.47)
and the F11 fiber data of Section 2.2.

Routes that differ from 16B:
  * rays come from a Hermite-style integer kernel of the grading matrix;
  * triple intersections come from one exact linear solve of the
    "distinct-cone" values plus all linear-equivalence relations;
  * the Mori cone comes from LP and exact checks, and the Kähler cone
    from exact enumeration of its extremal rays;
  * line-bundle cohomology uses the Cox-Little-Schenck chamber formula
    (Thm 9.1.3), with reduced simplicial cohomology;
  * chi(Y4) and pi_* c_k(Y4) come from a symbolic Chern-class expansion
    on B x P_F11;
  * the Hodge numbers use Batyrev's formulas specialised to the product
    polytope Delta_B x Delta_F, so that everything reduces to 3D/2D face data.
Every number is an exact integer or Fraction.
"""
from __future__ import annotations

import itertools
import re
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
EXCERPT = HERE / "source_excerpt_2102_10115.tex"


# ----------------------------------------------------------------------------
# 1. Parse the source excerpt
# ----------------------------------------------------------------------------
def parse_excerpt(path: Path = EXCERPT):
    text = path.read_text()
    # Base grading rows: lines with 11 '&'-separated integers ending in '\\'
    rows = []
    for line in text.splitlines():
        parts = [p.strip() for p in line.replace("\\\\", "").split("&")]
        if len(parts) == 11 and all(re.fullmatch(r"-?\d+", p) for p in parts):
            rows.append([int(p) for p in parts])
    assert len(rows) == 8, rows
    # SR ideal: everything between "I_{\text{SR}} &= \langle" and "\rangle" of the base
    start = text.index("I_{\\text{SR}} &= \\langle")
    stop = text.index("\\rangle", start)
    pairs = re.findall(r"x_\{?(\d+)\}?\s*x_\{?(\d+)\}?", text[start:stop])
    sr = [tuple(sorted((int(a), int(b)))) for a, b in pairs]
    assert len(sr) == 28, sr
    # Fiber grading: rows of the F11 table
    fiber_cols = ["u", "v", "w", "e1", "e2", "e3", "e4"]
    fib = {}
    for line in text.splitlines():
        m = re.match(r"\s*(H|\$E_(\d)\$)\s*&(.*)\\\\", line)
        if m:
            cells = [c.strip() for c in m.group(3).replace("|", "&").split("&")]
            cells = (cells + [""] * 7)[:7]
            fib[m.group(1)] = [int(c) if c else 0 for c in cells]
    assert len(fib) == 5, fib
    fiber_q = [fib[k] for k in ("H", "$E_1$", "$E_2$", "$E_3$", "$E_4$")]
    fstart = text.index("I_{\\text{SR}} \\left( \\bbP_{F_{11}} \\right) = \\langle")
    fstop = text.index("\\rangle", fstart)
    fpairs = re.findall(r"(e_\d|u|v|w)\s+(e_\d|u|v|w)", text[fstart:fstop])
    norm = lambda s: s.replace("_", "")
    fsr = [tuple(sorted((fiber_cols.index(norm(a)), fiber_cols.index(norm(b))))) for a, b in fpairs]
    assert len(fsr) == 14, fsr
    return rows, sr, fiber_q, fiber_cols, fsr


# ----------------------------------------------------------------------------
# 2. Integer linear algebra
# ----------------------------------------------------------------------------
def integer_kernel(A):
    """Z-basis of {x in Z^n : A x = 0} by unimodular column reduction of [A; I]."""
    m, n = len(A), len(A[0])
    M = [list(map(int, A[i])) for i in range(m)] + [[int(i == j) for j in range(n)] for i in range(n)]
    cols = [[M[r][c] for r in range(m + n)] for c in range(n)]
    pivot_col = 0
    for r in range(m):
        # Euclid on row r over columns pivot_col..n-1
        while True:
            nz = [c for c in range(pivot_col, n) if cols[c][r] != 0]
            if len(nz) <= 1:
                break
            c0 = min(nz, key=lambda c: abs(cols[c][r]))
            for c in nz:
                if c != c0:
                    q = cols[c][r] // cols[c0][r]
                    cols[c] = [a - q * b for a, b in zip(cols[c], cols[c0])]
        nz = [c for c in range(pivot_col, n) if cols[c][r] != 0]
        if nz:
            c0 = nz[0]
            cols[pivot_col], cols[c0] = cols[c0], cols[pivot_col]
            pivot_col += 1
    kernel = [col[m:] for col in cols[pivot_col:]]
    for v in kernel:
        assert all(sum(A[i][j] * v[j] for j in range(n)) == 0 for i in range(m))
    return kernel


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def frac_solve(A, b):
    """Exact solution of A x = b (consistent, full column rank) by sympy."""
    M = sp.Matrix(A)
    sol = (M.T * M).inv() * (M.T * sp.Matrix(b))
    assert M * sol == sp.Matrix(b)
    return [Fr(int(x.p), int(x.q)) for x in sol]


def frac_rank(rows):
    return sp.Matrix(rows).rank() if rows else 0


# ----------------------------------------------------------------------------
# 3. Base fan
# ----------------------------------------------------------------------------
def build_base():
    Q, SR, fiber_q, fiber_cols, fsr = parse_excerpt()
    n = len(Q[0])
    K = integer_kernel(Q)  # 3 vectors in Z^11, rows of the ray matrix (in some N-basis)
    assert len(K) == 3
    rays = {rho + 1: tuple(K[k][rho] for k in range(3)) for rho in range(n)}
    for v in rays.values():
        assert gcd(gcd(abs(v[0]), abs(v[1])), abs(v[2])) == 1
    srset = {tuple(sorted(p)) for p in SR}
    cones = [c for c in itertools.combinations(range(1, n + 1), 3)
             if not any(tuple(sorted(p)) in srset for p in itertools.combinations(c, 2))]
    dets = {c: det3(*(rays[i] for i in c)) for c in cones}
    assert all(abs(d) == 1 for d in dets.values()), "non-unimodular cone"
    # completeness: every 2-face lies in exactly two maximal cones, on opposite sides
    walls = {}
    for c in cones:
        for p in itertools.combinations(c, 2):
            walls.setdefault(p, []).append(next(x for x in c if x not in p))
    for p, opp in walls.items():
        assert len(opp) == 2, (p, opp)
        s = [det3(rays[p[0]], rays[p[1]], rays[o]) for o in opp]
        assert s[0] * s[1] < 0, ("same side", p)
    # all rays used, Euler characteristic of the sphere
    assert set(itertools.chain(*cones)) == set(rays)
    assert len(rays) - len(walls) + len(cones) == 2
    # exhaustive covering test on a grid of integer directions
    covered = covering_test(rays, cones)
    return dict(Q=Q, SR=sorted(srset), rays=rays, cones=cones, walls=walls,
                fiber_q=fiber_q, fiber_cols=fiber_cols, fiber_sr=fsr, covering=covered)


def covering_test(rays, cones, R=7):
    """Each generic integer direction in a box lies in exactly one maximal cone."""
    inverses = []
    for c in cones:
        M = sp.Matrix([rays[i] for i in c]).T
        inv = M.inv()
        assert all(x.q == 1 for x in inv)  # unimodular
        inverses.append([[int(inv[r, k]) for k in range(3)] for r in range(3)])
    count = 0
    for v in itertools.product(range(-R, R + 1), repeat=3):
        if v == (0, 0, 0):
            continue
        w = (10**9 * v[0] + 104729, 10**9 * v[1] + 102929, 10**9 * v[2] + 15485863)  # generic perturbation
        hits = sum(1 for inv in inverses
                   if all(sum(inv[r][k] * w[k] for k in range(3)) > 0 for r in range(3)))
        assert hits == 1, (v, hits)
        count += 1
    return count


# ----------------------------------------------------------------------------
# 4. Intersection ring by one exact linear solve
# ----------------------------------------------------------------------------
def triple_intersections(rays, cones):
    n = len(rays)
    idx = {}
    for t in itertools.combinations_with_replacement(range(1, n + 1), 3):
        idx[t] = len(idx)
    rows, rhs = [], []
    coneset = {tuple(sorted(c)) for c in cones}
    for t in itertools.combinations(range(1, n + 1), 3):
        r = [0] * len(idx)
        r[idx[t]] = 1
        rows.append(r)
        rhs.append(1 if t in coneset else 0)
    # Stanley-Reisner: D_i D_j = 0 for every pair not spanning a 2-cone, hence D_i D_j D_k = 0 for all k
    faces2 = {tuple(sorted(p)) for c in cones for p in itertools.combinations(c, 2)}
    for i, j in itertools.combinations(range(1, n + 1), 2):
        if (i, j) in faces2:
            continue
        for k in range(1, n + 1):
            r = [0] * len(idx)
            r[idx[tuple(sorted((i, j, k)))]] = 1
            rows.append(r)
            rhs.append(0)
    for j, k in itertools.combinations_with_replacement(range(1, n + 1), 2):
        for axis in range(3):
            r = [0] * len(idx)
            for rho in range(1, n + 1):
                coef = rays[rho][axis]
                if coef:
                    r[idx[tuple(sorted((rho, j, k)))]] += coef
            rows.append(r)
            rhs.append(0)
    M = sp.Matrix(rows)
    assert M.rank() == len(idx), "intersection numbers not determined"
    # exact solve via a full-rank square subsystem
    sol = M.gauss_jordan_solve(sp.Matrix(rhs))[0]
    kappa = {t: int(sol[i]) for t, i in idx.items()}
    assert all(sp.Integer(kappa[t]) == sol[i] for t, i in idx.items())
    return kappa


def kap(kappa, i, j, k):
    return kappa[tuple(sorted((i, j, k)))]


def integrate(kappa, a, b, c):
    n = len(a)
    return sum(a[i] * b[j] * c[k] * kap(kappa, i + 1, j + 1, k + 1)
               for i in range(n) if a[i] for j in range(n) if b[j] for k in range(n) if c[k])


# ----------------------------------------------------------------------------
# 5. Picard group, Mori and Kähler cones
# ----------------------------------------------------------------------------
def picard_and_cones(base, kappa):
    Q, rays, walls = base["Q"], base["rays"], base["walls"]
    n = len(rays)
    classes = [[Q[a][rho] for a in range(8)] for rho in range(n)]  # class(D_rho) in Z^8
    curves = {}
    for (i, j) in walls:
        dots = [kap(kappa, rho, i, j) for rho in range(1, n + 1)]
        c = frac_solve(classes, dots)
        assert all(x.denominator == 1 for x in c)
        curves[(i, j)] = tuple(int(x) for x in c)
    distinct = sorted(set(curves.values()))
    # extremal rays of the Mori cone by LP + exact verification
    from scipy.optimize import linprog
    extremal, combos = [], {}
    for v in distinct:
        others = [w for w in distinct if w != v]
        res = linprog([1] * len(others), A_eq=list(map(list, zip(*others))), b_eq=list(v),
                      bounds=[(0, None)] * len(others), method="highs")
        if res.status == 0:
            support = [k for k, x in enumerate(res.x) if x > 1e-9]
            # exact nonnegative rational combination on the support
            A = [[others[k][r] for k in support] for r in range(8)]
            M = sp.Matrix(A)
            sol, params = M.gauss_jordan_solve(sp.Matrix(v))
            sol = sol.subs({p: 0 for p in params})
            assert all(x >= 0 for x in sol) and M * sol == sp.Matrix(v)
            combos[v] = {others[k]: str(sol[t]) for t, k in enumerate(support)}
        else:
            extremal.append(v)
    # Kähler cone generators: exact enumeration over 7-subsets of extremal Mori rays
    kahler = set()
    for sub in itertools.combinations(extremal, 7):
        M = sp.Matrix(sub)
        if M.rank() != 7:
            continue
        ker = M.nullspace()[0]
        ker = ker * sp.ilcm(*[x.q for x in ker])
        g = sp.igcd(*[int(x) for x in ker])
        ker = [int(x) // g for x in ker]
        dots = [sum(a * b for a, b in zip(ker, c)) for c in distinct]
        if all(d >= 0 for d in dots):
            kahler.add(tuple(ker))
        elif all(d <= 0 for d in dots):
            kahler.add(tuple(-x for x in ker))
    kahler = sorted(kahler)
    # facet check: each extremal Mori ray is orthogonal to a rank-7 set of Kähler rays
    for c in extremal:
        zeros = [k for k in kahler if sum(a * b for a, b in zip(k, c)) == 0]
        assert frac_rank([list(z) for z in zeros]) == 7
    Kbar = [sum(Q[a][rho] for rho in range(n)) for a in range(8)]
    return dict(classes=classes, curves=curves, distinct=distinct, extremal=extremal,
                nonextremal_combinations=combos, kahler=kahler, Kbar_class=Kbar)


def class_to_rep(x):
    """A divisor class in the charge basis -> a torus-invariant representative (coefficients on D_1..D_11).
    Charge columns 3,5,6,...,11 are the unit vectors e_1..e_8."""
    unit_cols = [3, 5, 6, 7, 8, 9, 10, 11]
    rep = [0] * 11
    for a, col in enumerate(unit_cols):
        rep[col - 1] = x[a]
    return rep


# ----------------------------------------------------------------------------
# 6. Toric line-bundle cohomology (Cox-Little-Schenck Thm 9.1.3)
# ----------------------------------------------------------------------------
def reduced_betti(vertices, faces_by_dim):
    """Reduced Betti numbers (over Q) of a simplicial complex given by its faces."""
    if not vertices:
        return {-1: 1}
    dims = sorted(faces_by_dim)
    ranks = {}
    for d in dims:
        if d == 0:
            continue
        rows = faces_by_dim[d - 1]
        index = {f: i for i, f in enumerate(rows)}
        B = sp.zeros(len(rows), len(faces_by_dim[d]))
        for j, f in enumerate(faces_by_dim[d]):
            for k in range(len(f)):
                g = f[:k] + f[k + 1:]
                B[index[g], j] = (-1) ** k
        ranks[d] = B.rank()
    betti = {}
    for d in dims:
        nd = len(faces_by_dim[d])
        rk_out = ranks.get(d, 0)  # rank of boundary from dim d to d-1 (0 for d=0, reduced uses augmentation)
        rk_in = ranks.get(d + 1, 0)
        if d == 0:
            rk_out = 1  # augmentation map to Q
        betti[d] = nd - rk_out - rk_in
    return betti


_BETTI_CACHE = {}


def line_bundle_cohomology(rays, cones, a, box=12):
    """h^i(X, O(sum a_rho D_rho)) for i = 0..3."""
    n = len(rays)
    max_cones = [tuple(sorted(c)) for c in cones]
    h = [0, 0, 0, 0]
    for m in itertools.product(range(-box, box + 1), repeat=3):
        neg = tuple(r for r in range(1, n + 1)
                    if sum(m[k] * rays[r][k] for k in range(3)) < -a[r - 1])
        if len(neg) == 0:
            h[0] += 1
            continue
        if len(neg) == n:
            # V = whole sphere: H~^2 = 1 -> contributes to H^3
            h[3] += 1
            continue
        if neg in _BETTI_CACHE:
            for d, val in _BETTI_CACHE[neg].items():
                h[d + 1] += val
            continue
        negset = set(neg)
        faces = {0: [(v,) for v in neg]}
        for d in (1, 2):
            fs = set()
            for c in max_cones:
                inter = tuple(x for x in c if x in negset)
                for f in itertools.combinations(inter, d + 1):
                    fs.add(f)
            if fs:
                faces[d] = sorted(fs)
        b = {d: val for d, val in reduced_betti(neg, faces).items() if val and d >= 0}
        _BETTI_CACHE[neg] = b
        for d, val in b.items():
            h[d + 1] += val
    return h


# ----------------------------------------------------------------------------
# 7. Lattice polytopes and Batyrev counts via the product decomposition
# ----------------------------------------------------------------------------
def dual_points(vecs, dim, box=8):
    return [m for m in itertools.product(range(-box, box + 1), repeat=dim)
            if all(sum(x * y for x, y in zip(m, v)) >= -1 for v in vecs)]


def polytope_faces(vecs, dim):
    """Data of a reflexive pair: P0 = conv(vecs) (the ray polytope), P = its polar (anticanonical)."""
    P = dual_points(vecs, dim)
    dot = lambda x, y: sum(a * b for a, b in zip(x, y))
    # vertices of P: lattice points whose saturated ray set has full rank
    sat = {m: [v for v in vecs if dot(m, v) == -1] for m in P}
    vertsP = [m for m in P if sat[m] and frac_rank([list(v) for v in sat[m]]) == dim]
    # vertices of P0: rays whose saturated vertex set (of P) has full rank
    sat0 = {v: [m for m in vertsP if dot(m, v) == -1] for v in vecs}
    verts0 = [v for v in vecs if frac_rank([list(m) for m in sat0[v]]) == dim]
    # lattice points of P in facet interiors: exactly one vertex of P0 saturated
    facet_interior_P = [m for m in P if len([v for v in verts0 if dot(m, v) == -1]) == 1]
    # rays in facet interiors of P0: exactly one vertex of P saturated
    facet_interior_P0 = [v for v in vecs if len(sat0[v]) == 1]
    # edges of P with dual edges of P0 (only meaningful for dim 3)
    edges = []
    if dim == 3:
        for m1, m2 in itertools.combinations(vertsP, 2):
            common = [v for v in vecs if dot(m1, v) == -1 and dot(m2, v) == -1]
            if common and frac_rank([list(v) for v in common]) == 2:
                d = [a - b for a, b in zip(m1, m2)]
                g = 0
                for x in d:
                    g = gcd(g, abs(x))
                edges.append({"m1": m1, "m2": m2, "l_int": g - 1, "dual_points": common,
                              "dual_l_int": len(common) - 2})
    # dim 2: edges of P0 (dual to vertices of P) with interior lattice points
    vertex_dual_edges = []
    if dim == 2:
        for m in vertsP:
            common = [v for v in vecs if dot(m, v) == -1]
            vertex_dual_edges.append({"vertex": m, "dual_points": common, "dual_l_int": len(common) - 2})
    return dict(points=P, vertices=vertsP, ray_vertices=verts0,
                facet_interior_points=facet_interior_P, facet_interior_rays=facet_interior_P0,
                edges=edges, vertex_dual_edges=vertex_dual_edges)


# ----------------------------------------------------------------------------
# 8. Chern classes of Y4 subset B x P_F11 (symbolic)
# ----------------------------------------------------------------------------
def fourfold_chern(K3, Kc2, c3B, f2, eF):
    """Expand c(Y) = c(B) c(F) / (1 + Kbar + c1(F)) on X = B x F.

    Base generators k (=c1 B, deg 1), c2 (deg 2), c3 (deg 3); fiber f (=c1 F) and the point class p.
    Base numbers: int k^3 = K3, int k c2 = Kc2, int c3 = c3B.  Fiber: int f^2 = f2, int c2(F) = eF.
    Returns chi(Y), int_Y c2^2, and the pushforwards pi_* c_j(Y) as base polynomials.
    """
    k, c2, c3, f, p, t = sp.symbols("k c2 c3 f p t")
    cB = 1 + t * k + t**2 * c2 + t**3 * c3
    cF = 1 + t * f + t**2 * eF * p
    Y = t * (k + f)
    inv = sum((-Y) ** j for j in range(6))
    cY = sp.expand(cB * cF * inv)
    poly = sp.Poly(cY, t)
    comp = {j: sp.expand(poly.coeff_monomial(t**j)) for j in range(5)}

    def fiber_integral(expr):
        """Coefficient of the fiber point class (pushforward to B)."""
        expr = sp.expand(expr)
        res = 0
        for term in sp.Add.make_args(expr):
            df = sp.degree(term, f)
            dp = sp.degree(term, p)
            coeff = sp.expand(term / (f**df * p**dp))
            if df == 2 and dp == 0:
                res += coeff * f2
            elif df == 0 and dp == 1:
                res += coeff
        return sp.expand(res)

    def base_integral(expr):
        expr = sp.expand(expr)
        val = 0
        for term in sp.Add.make_args(expr):
            dk, d2, d3 = sp.degree(term, k), sp.degree(term, c2), sp.degree(term, c3)
            coeff = term / (k**dk * c2**d2 * c3**d3)
            if dk + 2 * d2 + 3 * d3 != 3:
                continue
            if (dk, d2, d3) == (3, 0, 0):
                val += coeff * K3
            elif (dk, d2, d3) == (1, 1, 0):
                val += coeff * Kc2
            elif (dk, d2, d3) == (0, 0, 1):
                val += coeff * c3B
        return val

    Ycls = k + f
    push = {j: fiber_integral(comp[j] * Ycls) for j in range(1, 5)}
    chi = base_integral(push[4])
    c2sq = base_integral(fiber_integral(comp[2] * comp[2] * Ycls))
    c1_zero = sp.expand(comp[1]) == 0
    return dict(chi=int(chi), c2sq=int(c2sq), c1_vanishes=bool(c1_zero),
                push={j: str(push[j]) for j in push}, symbols=(k, c2, c3))


# ----------------------------------------------------------------------------
# 9. Assemble
# ----------------------------------------------------------------------------
def build():
    base = build_base()
    rays, cones = base["rays"], base["cones"]
    kappa = triple_intersections(rays, cones)
    n = len(rays)
    ones = [1] * n
    K3 = integrate(kappa, ones, ones, ones)
    c2_poly_degrees = [sum(kap(kappa, i, j, d) for i, j in itertools.combinations(range(1, n + 1), 2))
                       for d in range(1, n + 1)]
    Kc2 = sum(c2_poly_degrees)
    c3B = len(cones)
    pic = picard_and_cones(base, kappa)
    # nefness of Kbar on all curves
    Kbar = pic["Kbar_class"]
    K_dot_curves = {str(c): sum(a * b for a, b in zip(Kbar, c)) for c in pic["distinct"]}
    assert all(v >= 0 for v in K_dot_curves.values())
    # divisor data
    divisors = []
    for rho in range(1, n + 1):
        e = [int(r == rho) for r in range(1, n + 1)]
        hB = line_bundle_cohomology(rays, cones, e)
        hB_neg = line_bundle_cohomology(rays, cones, [-x for x in e])
        assert hB_neg == [0, 0, 0, 0]  # O(-D) has no cohomology for prime toric D (sanity of the engine)
        KD2 = integrate(kappa, ones, e, e)
        K2D = integrate(kappa, ones, ones, e)
        # vertical divisor: h^{0,q} = (1, h^2(O_B(D)), h^1(O_B(D)), h^0(O_B(D)) - 1)
        vert = [1, hB[2], hB[1], hB[0] - 1]
        chi_vert = vert[0] - vert[1] + vert[2] - vert[3]
        assert chi_vert == Fr(-KD2, 2), (rho, vert, KD2)
        divisors.append(dict(divisor=rho, h_OB_D=hB, KbarD2=KD2, Kbar2D=K2D, D3=kap(kappa, rho, rho, rho),
                             vertical_h0q=vert, vertical_chi=chi_vert))
    # h^0(m Kbar) by lattice points vs Riemann-Roch
    h0mK = {}
    for m in range(1, 8):
        h = line_bundle_cohomology(rays, cones, [m] * n, box=8 * m + 2) if m <= 2 else None
        rr = Fr(m * (m + 1) * (2 * m + 1) * K3, 12) + Fr((2 * m + 1) * Kc2, 24)
        h0mK[m] = {"riemann_roch": str(rr), "cohomology": h}
    # fiber polygon
    fiber_cols = base["fiber_cols"]
    fiber_rays_given = {"u": (-1, 1), "v": (0, -1), "w": (1, 0), "e1": (0, 1),
                        "e2": (-1, 0), "e3": (-1, -1), "e4": (-1, 2)}  # toric diagram of (2.13)
    fq = base["fiber_q"]
    for row in fq:
        assert all(sum(row[c] * fiber_rays_given[name][ax] for c, name in enumerate(fiber_cols)) == 0
                   for ax in range(2))
    assert len(integer_kernel(fq)) == 2
    # fiber fan from SR: 2-cones = non-SR pairs; check it is the cyclic fan
    fsr = set(base["fiber_sr"])
    fcones = [p for p in itertools.combinations(range(7), 2) if p not in fsr]
    assert len(fcones) == 7
    fr = [fiber_rays_given[c] for c in fiber_cols]
    assert all(abs(fr[a][0] * fr[b][1] - fr[a][1] * fr[b][0]) == 1 for a, b in fcones)
    fiber_euler = len(fcones)
    # c1(F)^2 = 12 - e(F) for a smooth complete toric surface (Noether)
    f2 = 12 - fiber_euler
    ch = fourfold_chern(K3, Kc2, c3B, f2, fiber_euler)
    # Batyrev via product decomposition
    base_poly = polytope_faces(list(rays.values()), 3)
    fib_poly = polytope_faces(fr, 2)
    lB, lF = len(base_poly["points"]), len(fib_poly["points"])
    rB, rF = len(base_poly["facet_interior_points"]), len(fib_poly["facet_interior_points"])
    sum_edges_B = sum(e["l_int"] * e["dual_l_int"] for e in base_poly["edges"])
    sum_vertex_F = sum(v["dual_l_int"] for v in fib_poly["vertex_dual_edges"])
    h21 = len(base_poly["facet_interior_rays"])
    h31 = lB * lF - 6 - (rB + rF) + sum_vertex_F + sum_edges_B
    n_polar = n + 7 + 1
    h11_batyrev = n_polar - 6
    h11_stw = (n - 3) + 1 + 3 + 1  # base + zero section fiber class + rank SU3xSU2 + rank MW
    h22 = 44 + 4 * h11_stw + 4 * h31 - 2 * h21
    chi_hodge = 6 * (8 + h11_stw + h31 - h21)
    return dict(base=base, kappa=kappa, K3=K3, c2_degrees=c2_poly_degrees, Kc2=Kc2, c3B=c3B,
                pic=pic, K_dot_curves=K_dot_curves, divisors=divisors, h0mK=h0mK,
                fiber_euler=fiber_euler, fiber_c1sq=f2, chern=ch,
                batyrev=dict(l_DeltaB=lB, l_DeltaF=lF, l_Delta=lB * lF, roots_B=rB, roots_F=rF,
                             sum_edges_B=sum_edges_B, sum_vertex_dual_edges_F=sum_vertex_F,
                             facet_interior_rays_B=sorted(base_poly["facet_interior_rays"]),
                             n_polar_points=n_polar),
                hodge=dict(h11=h11_stw, h11_batyrev=h11_batyrev, h21=h21, h31=h31, h22=h22,
                           chi_from_hodge=chi_hodge))


if __name__ == "__main__":
    g = build()
    print("K3", g["K3"], "Kc2", g["Kc2"], "c3B", g["c3B"], "chi", g["chern"]["chi"], g["chern"]["push"])
    print("hodge", g["hodge"], g["batyrev"])
    print("extremal", len(g["pic"]["extremal"]), "kahler", len(g["pic"]["kahler"]))
    for d in g["divisors"]:
        print(d)
