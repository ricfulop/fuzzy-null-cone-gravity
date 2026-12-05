"""Exact flux algebra of the CFI section 6.2 model (hep-th/0506066v3).

Indices 0..5 stand for eta^1..eta^6. Everything here uses Python ints or
fractions.Fraction (or sympy expressions where symbols are passed in), so the
results are exact.
"""
from fractions import Fraction
from itertools import combinations, permutations
import common  # noqa: F401  (thread caps)

# ---------------------------------------------------------------- fluxes

def cfi_fluxes(h, q_shift=-2, b12_override=None):
    """CFI eq. canflux: q_i = h - 2, a_i = 16, m = b_ij = -b_ii = 4, h0 = -12 h, e0 = e_i = 0.

    q_shift and b12_override exist only for the negative controls."""
    b = [[-4, 4, 4], [4, -4, 4], [4, 4, -4]]
    if b12_override is not None:
        b[0][1] = b12_override
    return {"m": 4, "a": [16, 16, 16], "b": b, "h0": -12 * h, "h": [h, h, h],
            "q": [h + q_shift] * 3, "e0": 0, "e": [0, 0, 0]}


STACKS = {
    "a": (4, ((1, 0), (3, 1), (3, -1))),
    "b": (1, ((0, 1), (1, 0), (0, -1))),
    "c": (1, ((0, 1), (0, -1), (1, 0))),
    "h1": (3, ((2, 1), (1, 0), (2, -1))),
    "h2": (3, ((2, 1), (2, -1), (1, 0))),
    "o": (4, ((1, 0), (1, 0), (1, 0))),
}


def mirror(wr):
    return tuple((n, -m) for (n, m) in wr)

# ------------------------------------------------- structure constants

def structure_constants(a, b):
    """omega[P][M][N] from CFI eq. abmatrix (antisymmetric in M, N)."""
    w = [[[0] * 6 for _ in range(6)] for _ in range(6)]

    def setw(P, M, N, val):
        w[P][M][N] = val
        w[P][N][M] = -val
    setw(0, 4, 5, a[0]); setw(1, 5, 3, a[1]); setw(2, 3, 4, a[2])
    setw(0, 1, 2, -b[0][0]); setw(3, 4, 2, b[0][1]); setw(3, 1, 5, b[0][2])
    setw(4, 2, 3, b[1][0]); setw(1, 2, 0, -b[1][1]); setw(4, 5, 0, b[1][2])
    setw(5, 3, 1, b[2][0]); setw(5, 0, 4, b[2][1]); setw(2, 0, 1, -b[2][2])
    return w


def jacobi_cfi(a, b):
    """The twelve CFI constraints (eq. jacb)."""
    out = []
    for i in range(3):
        for j in range(3):
            if i != j:
                out.append(b[i][j] * a[j] + b[j][j] * a[i])
    for i in range(3):
        for j in range(3):
            for k in range(3):
                if len({i, j, k}) == 3:
                    out.append(b[i][k] * b[k][j] + b[k][k] * b[i][j])
    return out


def jacobi_full(w):
    """Max |Jacobiator| over all (M,N,R,S): sum_P w^P_NR w^S_MP + cyclic(M,N,R)."""
    worst = 0
    viol = []
    for M, N, R in combinations(range(6), 3):
        for S in range(6):
            tot = 0
            for (x, y, z) in ((M, N, R), (N, R, M), (R, M, N)):
                tot += sum(w[P][y][z] * w[S][x][P] for P in range(6))
            if tot != 0:
                viol.append((M, N, R, S, tot))
            worst = max(worst, abs(tot))
    return worst, viol


def unimodular(w):
    return [sum(w[P][P][N] for P in range(6)) for N in range(6)]


def killing_form(w):
    return [[sum(w[P][M][R] * w[R][N][P] for P in range(6) for R in range(6)) for N in range(6)]
            for M in range(6)]


def bracket(w, X, Y):
    """[X, Y] for vectors in the Z basis."""
    return [sum(w[P][M][N] * X[M] * Y[N] for M in range(6) for N in range(6)) for P in range(6)]

# ------------------------------------------------------------- forms

def perm_sign(seq):
    seq = list(seq)
    sgn = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                sgn = -sgn
            elif seq[i] == seq[j]:
                return 0
    return sgn


def mono(coef, idx):
    s = perm_sign(idx)
    if s == 0 or coef == 0:
        return {}
    return {tuple(sorted(idx)): s * coef}


def add(*forms, scale=None):
    out = {}
    scale = scale or [1] * len(forms)
    for f, c in zip(forms, scale):
        for k, v in f.items():
            out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v != 0}


def wedge(f, g):
    out = {}
    for k1, v1 in f.items():
        for k2, v2 in g.items():
            s = perm_sign(k1 + k2)
            if s:
                key = tuple(sorted(k1 + k2))
                out[key] = out.get(key, 0) + s * v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def d_eta(w, P):
    """d eta^P = -(1/2) w^P_MN eta^M eta^N = -sum_{M<N} w^P_MN eta^MN."""
    return {(M, N): -w[P][M][N] for M, N in combinations(range(6), 2) if w[P][M][N] != 0}


def d(w, form):
    out = {}
    for key, c in form.items():
        for j, P in enumerate(key):
            pre = {key[:j]: 1} if j else {(): 1}
            post = {key[j + 1:]: 1} if j + 1 < len(key) else {(): 1}
            term = wedge(wedge(pre, d_eta(w, P)), post)
            for k, v in term.items():
                out[k] = out.get(k, 0) + ((-1) ** j) * c * v
    return {k: v for k, v in out.items() if v != 0}


ALPHA = [mono(1, [0, 1, 2]), mono(1, [0, 4, 5]), mono(1, [3, 1, 5]), mono(1, [3, 4, 2])]
BETA = [mono(1, [3, 4, 5]), mono(1, [3, 1, 2]), mono(1, [0, 4, 2]), mono(1, [0, 1, 5])]
OMEGA2 = [mono(-1, [i, i + 3]) for i in range(3)]  # CFI odd 2-form basis


def coords_in(form, basis):
    """Express a form in a basis of monomial forms; returns (coefficients, remainder)."""
    rem = dict(form)
    coeffs = []
    for bf in basis:
        (k, s), = bf.items()
        c = rem.pop(k, 0)
        coeffs.append(Fraction(c) / s if not hasattr(c, "free_symbols") else c / s)
    return coeffs, rem


def eval_form(form, vecs):
    """Evaluate a k-form on k vectors (Z-basis components)."""
    tot = 0
    k = len(vecs)
    for key, c in form.items():
        mat = [[vecs[col][row] for col in range(k)] for row in key]
        tot += c * det(mat)
    return tot


def det(mat):
    n = len(mat)
    if n == 0:
        return 1
    if n == 1:
        return mat[0][0]
    tot = 0
    for p in permutations(range(n)):
        s = perm_sign(p)
        prod = 1
        for i in range(n):
            prod *= mat[i][p[i]]
        tot += s * prod
    return tot

# -------------------------------------------------- fluxes as forms

def h_form(fl):
    return add(*BETA, scale=[fl["h0"]] + list(fl["h"]))


def rr_bianchi_flux(w, fl):
    """dF2 - F0 H with F2 = sum q_i omega_i and F0 = -m (CFI eq. ffluxes)."""
    F2 = add(*OMEGA2, scale=list(fl["q"]))
    return add(d(w, F2), h_form(fl), scale=[1, fl["m"]])


def plane(wr):
    return [[(wr[i][0] if M == i else (wr[i][1] if M == i + 3 else 0)) for M in range(6)]
            for i in range(3)]


def c_vector(wr):
    (n1, m1), (n2, m2), (n3, m3) = wr
    return [m1 * m2 * m3, m1 * n2 * n3, n1 * m2 * n3, n1 * n2 * m3]


def tadpoles(fl, stacks=STACKS):
    """CFI eq. tadodhhh: returns four residuals (0 means cancelled)."""
    br = [0, 0, 0, 0]
    for N, wr in stacks.values():
        (n1, m1), (n2, m2), (n3, m3) = wr
        br[0] += N * n1 * n2 * n3
        br[1] += N * n1 * m2 * m3
        br[2] += N * m1 * n2 * m3
        br[3] += N * m1 * m2 * n3
    a, b, q, m = fl["a"], fl["b"], fl["q"], fl["m"]
    res = [br[0] + Fraction(fl["h0"] * m + sum(a[i] * q[i] for i in range(3)), 2) - 16]
    for i in range(3):
        res.append(br[i + 1] + Fraction(fl["h"][i] * m - sum(q[j] * b[j][i] for j in range(3)), 2))
    return {"brane_sums": br, "residuals": [str(r) for r in res], "zero": all(r == 0 for r in res)}


def a_matrix(fl):
    rows = [[-fl["h0"]] + list(fl["h"])]
    for i in range(3):
        rows.append([fl["a"][i]] + list(fl["b"][i]))
    return rows


def matvec(A, x):
    return [sum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


def stack_checks(w, fl, wr):
    """Closure (all 15 two-forms), VZ off-shell FW (A c' = 0), CFI on-shell FW."""
    V = plane(wr)
    closure = {}
    for M, N in combinations(range(6), 2):
        val = eval_form(d(w, {(M, N): 1}), V)
        if val != 0:
            closure["eta%d%d" % (M + 1, N + 1)] = val
    c = c_vector(wr)
    cp = [c[0], -c[1], -c[2], -c[3]]
    Ac = matvec(a_matrix(fl), cp)
    int_dw = [eval_form(d(w, OMEGA2[i]), V) for i in range(3)]
    int_H = eval_form(h_form(fl), V)
    # CFI on-shell: int (H + d J_c) at T_i = T common: imaginary/real parts separately
    onshell = {"int_H": int_H, "sum_int_dw": sum(int_dw)}
    return {"wrapping": [list(x) for x in wr], "c": c, "c_shift": cp, "A_c_shift": Ac,
            "int_d_omega": int_dw, "int_H": int_H,
            "closed": len(closure) == 0, "closure_violations": closure,
            "vz_offshell_ok": all(x == 0 for x in Ac),
            "cfi_onshell_ok": int_H == 0 and sum(int_dw) == 0,
            "onshell_terms": onshell}


def intersection(w1, w2):
    p = 1
    for (n1, m1), (n2, m2) in zip(w1, w2):
        p *= (n1 * m2 - m1 * n2)
    return p
