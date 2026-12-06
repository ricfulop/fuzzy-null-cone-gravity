"""Exact geometry of the Iwasawa nilmanifold Gamma\\N (twist k) and its factorisable D6 cycles.

Indices 0..5 stand for E1..E6. Forms are dicts {sorted index tuple: coefficient}; coefficients are
Python ints, Fractions or sympy expressions. Conventions are those frozen in design_gate.json.
"""
from fractions import Fraction
from itertools import combinations, product
import common  # noqa: F401  (thread caps)
import sympy as sp

EPS = (1, 1, -1, -1)                     # pattern signs of (e456, e236, e134, e125)
ALPHA = [(0, 1, 2), (0, 3, 4), (1, 4, 5), (2, 3, 5)]   # e123, e145, e256, e346 (O6 species 0..3)
BETA = [(3, 4, 5), (1, 2, 5), (0, 2, 3), (0, 1, 4)]    # e456, e236, e134, e125 (odd partners)
TORI = [(0, 5), (1, 3), (2, 4)]          # (E1,E6), (E2,E4), (E3,E5)
SIGMA = (1, 1, 1, -1, -1, -1)
THETA = (-1, -1, 1, -1, 1, -1)
THETAP = (1, -1, -1, -1, -1, 1)
SPECIES_INVOLUTIONS = {0: SIGMA,
                       1: tuple(a * b for a, b in zip(SIGMA, THETAP)),
                       2: tuple(a * b * c for a, b, c in zip(SIGMA, THETA, THETAP)),
                       3: tuple(a * b for a, b in zip(SIGMA, THETA))}


# ------------------------------------------------------------------ algebra
def structure_constants(k):
    """c[P][M][N] with [E_M, E_N] = c^P_MN E_P."""
    c = [[[0] * 6 for _ in range(6)] for _ in range(6)]
    for P, M, N in ((0, 1, 2), (0, 3, 4), (5, 2, 3), (5, 1, 4)):
        c[P][M][N] = k
        c[P][N][M] = -k
    return c


def bracket(c, X, Y):
    return [sum(c[P][M][N] * X[M] * Y[N] for M in range(6) for N in range(6)) for P in range(6)]


def jacobi_ok(c):
    E = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    for a, b, d in combinations(range(6), 3):
        s = [0] * 6
        for X, Y, Z in ((E[a], E[b], E[d]), (E[b], E[d], E[a]), (E[d], E[a], E[b])):
            s = [u + v for u, v in zip(s, bracket(c, bracket(c, X, Y), Z))]
        if any(x != 0 for x in s):
            return False
    return True


def center(c):
    M = sp.Matrix([[c[P][M][N] for M in range(6)] for P in range(6) for N in range(6)])
    return [list(v) for v in M.nullspace()]


# ------------------------------------------------------------------ forms
def _sort_sign(idx):
    idx = list(idx)
    if len(set(idx)) < len(idx):
        return 0, None
    sign = 1
    for i in range(len(idx)):
        for j in range(len(idx) - 1 - i):
            if idx[j] > idx[j + 1]:
                idx[j], idx[j + 1] = idx[j + 1], idx[j]
                sign = -sign
    return sign, tuple(idx)


def clean(f):
    out = {}
    for key, v in f.items():
        v = sp.simplify(v) if isinstance(v, sp.Basic) else v
        if v != 0:
            out[key] = v
    return out


def add(*forms, scale=None):
    out = {}
    for i, f in enumerate(forms):
        s = 1 if scale is None else scale[i]
        for key, v in f.items():
            out[key] = out.get(key, 0) + s * v
    return clean(out)


def smul(a, f):
    return clean({key: a * v for key, v in f.items()})


def wedge(f, g):
    out = {}
    for I, a in f.items():
        for J, b in g.items():
            s, K = _sort_sign(I + J)
            if s:
                out[K] = out.get(K, 0) + s * a * b
    return clean(out)


def mono(coef, *idx):
    s, K = _sort_sign(idx)
    return {K: s * coef}


def d_basis(c, P):
    """de^P = -sum_{M<N} c^P_MN e^MN."""
    return {(M, N): -c[P][M][N] for M in range(6) for N in range(M + 1, 6) if c[P][M][N] != 0}


def d(c, f):
    out = {}
    for I, a in f.items():
        for r, P in enumerate(I):
            dP = d_basis(c, P)
            left, right = {I[:r]: 1} if r else {(): 1}, {I[r + 1:]: 1} if r + 1 < len(I) else {(): 1}
            term = wedge(wedge(left, dP), right)
            for K, v in term.items():
                out[K] = out.get(K, 0) + (-1) ** r * a * v
    return clean(out)


def top(f):
    """Coefficient of e123456."""
    return f.get((0, 1, 2, 3, 4, 5), 0)


# ------------------------------------------------------------------ cycles
def legs(w):
    """Leg vectors of the factorisable cycle w = ((n1,m1),(n2,m2),(n3,m3))."""
    out = []
    for (a, b), (n, m) in zip(TORI, w):
        v = [0] * 6
        v[a], v[b] = n, m
        out.append(v)
    return out


def period(f, vecs):
    """Integral of the invariant 3-form f over the cycle spanned (with orientation) by vecs."""
    tot = 0
    for I, a in f.items():
        M = sp.Matrix([[vecs[col][row] for col in range(3)] for row in I])
        tot += a * M.det()
    return sp.simplify(tot) if isinstance(tot, sp.Basic) else tot


def q_charges(w):
    return [int(period({I: 1}, legs(w))) for I in ALPHA]


def odd_periods(w):
    return [int(period({I: 1}, legs(w))) for I in BETA]


def sigma_image(w):
    return [[n, -m] for n, m in w]


def is_subalgebra(c, vecs):
    """Exact closure: every bracket of legs lies in their span."""
    A = sp.Matrix(vecs).T
    r = A.rank()
    for X, Y in combinations(vecs, 2):
        if sp.Matrix.hstack(A, sp.Matrix(bracket(c, X, Y))).rank() != r:
            return False
    return True


def smeared_pd(vecs):
    """Left-invariant PD: int_Pi omega = int_M omega ^ pd for every invariant 3-form (orientation e123456)."""
    out = {}
    for I in combinations(range(6), 3):
        Ic = tuple(x for x in range(6) if x not in I)
        p = period({I: 1}, vecs)
        if p != 0:
            s, _ = _sort_sign(I + Ic)
            out[Ic] = s * p
    return clean(out)


def intersection(pd_a, pd_b):
    return top(wedge(pd_a, pd_b))


def torus_orientation_sign():
    """Sign of e16 ^ e24 ^ e35 (the product orientation of the three 2-tori, in which the torus
    formula is stated) relative to e123456 (the dvol6 orientation of 2107.00019)."""
    s, _ = _sort_sign(TORI[0] + TORI[1] + TORI[2])
    return s


def torus_reorder_sign(n=3):
    """Sign of the permutation taking the frame (a_1..a_n, b_1..b_n) of two transverse factorisable cycles to
    the interleaved frame (a_1, b_1, ..., a_n, b_n). The torus formula prod_i (n_a m_b - m_a n_b) is the
    orientation of the interleaved frame in the product orientation, while the intersection number is the
    orientation of (a, b); the two differ by this sign, (-1)^(n(n-1)/2) = -1 for n = 3."""
    perm = tuple(x for i in range(n) for x in (i, n + i))
    s, _ = _sort_sign(perm)
    return s


def cohomological_index(pd_a, pd_b):
    """Torus-formula convention for the cohomological index: reorder sign x product-orientation sign x the
    smeared PD pairing in the dvol6 = e123456 orientation. No sign is fitted: both factors are computed."""
    return torus_reorder_sign() * torus_orientation_sign() * intersection(pd_a, pd_b)


def pullback_2form_zero(f, vecs):
    """The 2-form f restricted to the plane spanned by vecs vanishes (all leg pairs)."""
    return all(period2(f, X, Y) == 0 for X, Y in combinations(vecs, 2))


def period2(f, X, Y):
    tot = 0
    for (i, j), a in f.items():
        tot += a * (X[i] * Y[j] - X[j] * Y[i])
    return sp.simplify(tot) if isinstance(tot, sp.Basic) else tot


def torus_index(wa, wb):
    r = 1
    for (na, ma), (nb, mb) in zip(wa, wb):
        r *= na * mb - ma * nb
    return r


def chi_vector(w):
    """C3-axion direction gauged by the stack's U(1): chi_K = eps_K odd_K."""
    return [e * o for e, o in zip(EPS, odd_periods(w))]


# ------------------------------------------------------------------ SU(3) structure and fluxes
LT, L2, L3, K, GS = sp.symbols("L_T L_2 L_3 k g_s", positive=True)


def su3_forms(k=K, lt=LT, l2=L2, l3=L3):
    mt = k * lt / (2 * l2 * l3)
    J = add(mono(-lt ** 2, 0, 5), mono(-l2 ** 2, 1, 3), mono(l3 ** 2, 2, 4))
    V = lt * l2 * l3
    ReO = add(mono(V, 3, 4, 5), mono(V, 1, 2, 5), mono(-V, 0, 2, 3), mono(-V, 0, 1, 4))
    ImO = add(mono(V, 0, 1, 2), mono(V, 0, 3, 4), mono(V, 1, 4, 5), mono(V, 2, 3, 5))
    W2 = smul(sp.Rational(8, 3) * mt * sp.I, add(mono(-2 * lt ** 2, 0, 5), mono(l2 ** 2, 1, 3), mono(-l3 ** 2, 2, 4)))
    return {"mt": mt, "J": J, "ReO": ReO, "ImO": ImO, "W2": W2}


OMEGA_BASIS = [mono(-1, 0, 5), mono(-1, 1, 3), mono(1, 2, 4)]   # omega_1, omega_2, omega_3


def F2_form(f1, f2, f3):
    return add(mono(f1, 0, 5), mono(f2, 1, 3), mono(f3, 2, 4))


# ------------------------------------------------------------------ fixed loci (exact counting)
def act(k, a, y):
    """Left action of the lattice element a on the point y (y-coordinates)."""
    y1 = y[0] + a[0] + k * a[1] * y[2] + k * a[3] * y[4]
    y6 = y[5] + a[5] - k * a[4] * y[1] + k * a[2] * y[3]
    return [y1, y[1] + a[1], y[2] + a[2], y[3] + a[3], y[4] + a[4], y6]


def involution_is_automorphism(k, inv):
    """inv(a * y) == inv(a) * inv(y) as polynomials in symbolic a and y (one exact identity; the
    lattice Z^6 is preserved because inv is a sign vector). Replaces the earlier box loop."""
    ys = sp.symbols("y1:7")
    a = sp.symbols("a1:7")
    lhs = [s * v for s, v in zip(inv, act(k, list(a), list(ys)))]
    rhs = act(k, [s * v for s, v in zip(inv, a)], [s * v for s, v in zip(inv, ys)])
    return all(sp.expand(u - v) == 0 for u, v in zip(lhs, rhs))


def preserves_structure_constants(c, inv):
    """inv is a Lie algebra automorphism: c^P_MN inv_P = inv_M inv_N c^P_MN."""
    return all(c[P][M][N] * inv[P] == inv[M] * inv[N] * c[P][M][N]
               for P in range(6) for M in range(6) for N in range(6))


def pull(inv, f):
    """Pullback of the invariant form f by the sign involution inv."""
    out = {}
    for I, v in f.items():
        s = 1
        for i in I:
            s *= inv[i]
        out[I] = s * v
    return clean(out)


GENERIC = [Fraction(1, 7), Fraction(2, 11), Fraction(3, 13), Fraction(5, 17), Fraction(7, 19), Fraction(11, 23)]


GENERIC_2 = [Fraction(3, 29), Fraction(5, 31), Fraction(8, 37), Fraction(13, 41), Fraction(17, 43), Fraction(19, 47)]


def _fixed_full(k, inv, box, gen):
    """All (a, y) with a * y = inv(y), y in [0,1)^6 over the generic values gen of the inv-parallel
    coordinates (exact Fractions). The equations are triangular: base rows give a_i = 0 (parallel) or
    y_i = -a_i/2 (transverse); the fibre rows y1, y6 then give an integrality constraint (parallel) or
    y = -(a + rest)/2 (transverse). Each solution is re-checked against act()."""
    base = (1, 2, 3, 4)
    sols = []
    for ab in product(*[(0,) if inv[i] == 1 else (0, -1) for i in base]):
        a = [0] * 6
        y = [None] * 6
        for i, ai in zip(base, ab):
            a[i] = ai
            y[i] = gen[i] if inv[i] == 1 else Fraction(-ai, 2)
        fibre_opts = []
        for i in (0, 5):
            rest = (k * a[1] * y[2] + k * a[3] * y[4]) if i == 0 else (-k * a[4] * y[1] + k * a[2] * y[3])
            opts = []
            if inv[i] == 1:
                if rest.denominator == 1 and abs(rest) <= box:
                    opts.append((-int(rest), gen[i]))
            else:
                for ai in range(-box, box + 1):
                    v = -(ai + rest) / 2
                    if 0 <= v < 1:
                        opts.append((ai, v))
            fibre_opts.append(opts)
        for (a0, y0), (a5, y5) in product(*fibre_opts):
            a[0], a[5], y[0], y[5] = a0, a5, y0, y5
            img = act(k, a, y)
            assert all(img[i] == inv[i] * y[i] for i in range(6))
            sols.append((list(a), list(y)))
    return sols


def fixed_points_over_generic(k, inv, box=6, generic=None):
    """Sorted transverse tuples of the fixed points over a generic point of the parallel coordinates."""
    gen = GENERIC if generic is None else generic
    return sorted({tuple(y[i] for i in range(6) if inv[i] == -1) for _, y in _fixed_full(k, inv, box, gen)})


def fixed_components(k, inv, box=6, generic=None):
    """Connected components of the fixed locus = orbits of the monodromy of the fixed points over the
    generic point when a parallel base coordinate y_i runs once around its circle. The branch with
    lattice element a is continued to y_i + 1 with the same base data, mapped back by the lattice element
    -e_i, and its transverse fibre coordinates are reduced mod 1. Returns (n_points, n_components,
    monodromy permutations)."""
    gen = list(GENERIC if generic is None else generic)
    full = _fixed_full(k, inv, box, gen)
    trans = [i for i in range(6) if inv[i] == -1]
    pts = sorted({tuple(y[i] for i in trans) for _, y in full})
    index = {p: n for n, p in enumerate(pts)}
    perms = []
    for i in (1, 2, 3, 4):
        if inv[i] != 1:
            continue
        perm = [None] * len(pts)
        for a, y in full:
            yc = list(y)
            yc[i] = y[i] + 1
            for f in (0, 5):
                if inv[f] == -1:
                    rest = (k * a[1] * yc[2] + k * a[3] * yc[4]) if f == 0 else (-k * a[4] * yc[1] + k * a[2] * yc[3])
                    yc[f] = -(a[f] + rest) / 2
            e = [0] * 6
            e[i] = -1
            yb = act(k, e, yc)
            assert yb[i] == gen[i]
            for f in (0, 5):
                if inv[f] == -1:
                    yb[f] = yb[f] - (yb[f].numerator // yb[f].denominator)
            src = index[tuple(y[j] for j in trans)]
            dst = index[tuple(yb[j] for j in trans)]
            perm[src] = dst
        perms.append(perm)
    parent = list(range(len(pts)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for perm in perms:
        for s, t in enumerate(perm):
            parent[find(s)] = find(t)
    return len(pts), len({find(x) for x in range(len(pts))}), perms


def o6_count(k, species):
    return len(fixed_points_over_generic(k, SPECIES_INVOLUTIONS[species]))


# ------------------------------------------------------------------ open-string moduli
def b1_subalgebra(c, vecs):
    """dim H^1(h) = dim h - dim [h, h] for the subalgebra spanned by vecs."""
    br = [bracket(c, X, Y) for X, Y in combinations(vecs, 2)]
    dh = sp.Matrix(br).rank() if any(any(x != 0 for x in b) for b in br) else 0
    return len(vecs) - dh


def central_translations(c, vecs):
    """dim z - dim (z cap h): central (isometric) translations that move the leaf."""
    z = center(c)
    Z = sp.Matrix(z).T
    H = sp.Matrix(vecs).T
    inter = Z.rank() + H.rank() - sp.Matrix.hstack(Z, H).rank()
    return Z.rank() - inter


def ad_zero_on_center(c):
    return all(all(x == 0 for x in bracket(c, z, [1 if i == j else 0 for i in range(6)]))
               for z in center(c) for j in range(6))
