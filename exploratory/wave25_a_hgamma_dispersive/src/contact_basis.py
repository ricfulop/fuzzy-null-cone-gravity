"""Unit A3b G0c: independent local gamma gamma h h contact amplitudes at mass dimension 8 (R^2 F^2 class).

Exact arithmetic throughout (Gaussian rationals). Two independent constructions:
  (1) little-group + Bose enumeration: for each helicity configuration (all outgoing; photons 1, 2, gravitons 3, 4)
      every product of six spinor brackets with the right little-group weights is listed, symmetrized under
      1 <-> 2 and 3 <-> 4 where the helicities agree, and the rank of its values on random rational on-shell
      kinematics is computed;
  (2) operators: linearized R_abcd (gravitons) and F_ab (photons) built from vector polarizations, contracted into
      dimension-8 Lorentz scalars (with and without Levi-Civita duals), Bose-summed, and evaluated on the same points.
G0c passes when every operator amplitude lies in the span of (1) in every helicity sector and the operators span
all of (1). Minimal spinor counting fixes the sectors: 6 brackets = 12 spinors = sum 2|h_i|, so a negative-helicity
leg carries only lambdas and a positive one only lambda-tildes.
"""
from __future__ import annotations

import itertools
import random
from fractions import Fraction as Fr


class Q:
    """Gaussian rational a + b i."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        o = _q(o)
        return Q(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = _q(o)
        return Q(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return _q(o) - self

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __mul__(self, o):
        o = _q(o)
        return Q(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = _q(o)
        d = o.a * o.a + o.b * o.b
        return Q((self.a * o.a + self.b * o.b) / d, (self.b * o.a - self.a * o.b) / d)

    def __pow__(self, n):
        r = Q(1)
        for _ in range(n):
            r = r * self
        return r

    def iszero(self):
        return self.a == 0 and self.b == 0

    def __eq__(self, o):
        o = _q(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))


def _q(x):
    return x if isinstance(x, Q) else Q(x)


I = Q(0, 1)
ETA = (1, -1, -1, -1)


# ---------------- kinematics ----------------
def ang(x, y):
    return x[0] * y[1] - x[1] * y[0]


def kinematics(rng):
    """Rational on-shell 4-point kinematics: sum_i lambda_i lambdat_i = 0 (all outgoing)."""
    while True:
        lam = [[Q(rng.randint(-9, 9)), Q(rng.randint(-9, 9))] for _ in range(4)]
        lt = [[Q(rng.randint(-9, 9)), Q(rng.randint(-9, 9))] for _ in range(2)]
        a43, a34 = ang(lam[3], lam[2]), ang(lam[2], lam[3])
        if a43.iszero():
            continue
        l3 = [-(ang(lam[3], lam[0]) * lt[0][k] + ang(lam[3], lam[1]) * lt[1][k]) / a43 for k in range(2)]
        l4 = [-(ang(lam[2], lam[0]) * lt[0][k] + ang(lam[2], lam[1]) * lt[1][k]) / a34 for k in range(2)]
        lt = lt + [l3, l4]
        brs = [ang(lam[i], lam[j]) for i, j in itertools.combinations(range(4), 2)]
        brs += [ang(lt[i], lt[j]) for i, j in itertools.combinations(range(4), 2)]
        if any(b.iszero() for b in brs):
            continue
        return lam, lt


def to_vec(P):
    """2x2 bispinor -> contravariant 4-vector, inverse of P = [[v0+v3, v1-i v2], [v1+i v2, v0-v3]]."""
    half = Fr(1, 2)
    return [(P[0][0] + P[1][1]) * half, (P[0][1] + P[1][0]) * half,
            (P[1][0] - P[0][1]) / (I * 2), (P[0][0] - P[1][1]) * half]


def outer(x, y):
    return [[x[i] * y[j] for j in range(2)] for i in range(2)]


def momentum(lam, lt):
    return to_vec(outer(lam, lt))


def polarization(lam, lt, hel, ref):
    """Helicity +-1 polarization (vector index up) with reference spinor pair ref = (mu, mut)."""
    mu, mut = ref
    while ang(lt, mut).iszero() or ang(mu, lam).iszero():  # degenerate reference: shift deterministically
        mu, mut = [mu[0] + 1, mu[1] + 2], [mut[0] + 2, mut[1] + 1]
    if hel < 0:
        return [c / ang(lt, mut) for c in to_vec(outer(lam, mut))]
    return [c / ang(mu, lam) for c in to_vec(outer(mu, lt))]


def lower(v):
    return [v[i] * ETA[i] for i in range(4)]


# ---------------- construction (1): little group + Bose ----------------
def _weights(hel):
    return [2 * abs(h) for h in hel]


def monomials(hel):
    """Exponent maps {pair: n} of angle (negative legs) and square (positive legs) brackets."""
    out = []
    w = _weights(hel)
    neg = [i for i in range(4) if hel[i] < 0]
    pos = [i for i in range(4) if hel[i] > 0]

    def pairs_for(group):
        prs = list(itertools.combinations(group, 2))
        sols = []
        maxn = max([w[i] for i in group], default=0)
        for ex in itertools.product(range(maxn + 1), repeat=len(prs)):
            deg = {i: 0 for i in group}
            for (i, j), n in zip(prs, ex):
                deg[i] += n
                deg[j] += n
            if all(deg[i] == w[i] for i in group):
                sols.append(dict(zip(prs, ex)))
        return sols

    for an in pairs_for(neg):
        for sq in pairs_for(pos):
            out.append((an, sq))
    return out


def eval_mono(mono, lam, lt, perm=(0, 1, 2, 3)):
    an, sq = mono
    v = Q(1)
    for (i, j), n in an.items():
        v = v * ang(lam[perm[i]], lam[perm[j]]) ** n
    for (i, j), n in sq.items():
        v = v * ang(lt[perm[i]], lt[perm[j]]) ** n
    return v


def bose_perms(hel):
    perms = [(0, 1, 2, 3)]
    if hel[0] == hel[1]:
        perms += [(1, 0, 2, 3)]
    if hel[2] == hel[3]:
        perms = perms + [(p[0], p[1], p[3], p[2]) for p in perms]
    return perms


def basis_values(hel, points):
    """Rows: Bose-symmetrized monomials evaluated at points."""
    rows = []
    for m in monomials(hel):
        rows.append([sum((eval_mono(m, lam, lt, p) for p in bose_perms(hel)), Q(0)) for lam, lt in points])
    return rows


def rank(rows):
    m = [list(r) for r in rows]
    rk, col = 0, 0
    ncol = len(m[0]) if m else 0
    while rk < len(m) and col < ncol:
        piv = next((r for r in range(rk, len(m)) if not m[r][col].iszero()), None)
        if piv is None:
            col += 1
            continue
        m[rk], m[piv] = m[piv], m[rk]
        for r in range(len(m)):
            if r != rk and not m[r][col].iszero():
                f = m[r][col] / m[rk][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        rk += 1
        col += 1
    return rk


# ---------------- construction (2): operators ----------------
def _levi():
    eps = {}
    for p in itertools.permutations(range(4)):
        sgn = 1
        q = list(p)
        for i in range(4):
            while q[i] != i:
                j = q[i]
                q[i], q[j] = q[j], q[i]
                sgn = -sgn
        eps[p] = sgn
    return eps


LEVI = _levi()


def field_strength(k, e):
    kl, el = lower(k), lower(e)
    return [[kl[a] * el[b] - kl[b] * el[a] for b in range(4)] for a in range(4)]


def dual(F):
    """F~_ab = 1/2 eps_abcd F^cd (lower indices in, lower out)."""
    Fu = [[F[c][d] * ETA[c] * ETA[d] for d in range(4)] for c in range(4)]
    out = [[Q(0)] * 4 for _ in range(4)]
    for (a, b, c, d), s in LEVI.items():
        out[a][b] = out[a][b] + Fu[c][d] * Fr(s, 2)
    return out


def up2(F):
    return [[F[a][b] * ETA[a] * ETA[b] for b in range(4)] for a in range(4)]


def contract2(A, B):
    """A_ab B^ab with both given lower."""
    Bu = up2(B)
    return sum((A[a][b] * Bu[a][b] for a in range(4) for b in range(4)), Q(0))


def chain4(A, B, C, D):
    """A_ab B^bc C_cd D^da (all given lower)."""
    Bu, Du = up2(B), up2(D)
    tot = Q(0)
    for a, b, c, d in itertools.product(range(4), repeat=4):
        tot = tot + A[a][b] * Bu[b][c] * C[c][d] * Du[d][a]
    return tot


def operators(fields):
    """Bose-summed dimension-8 operators. On shell the linearized Riemann tensor of a graviton is G_ab G_cd with
    G = k ^ e, so every full contraction of R3 R4 F1 F2 is a contraction of the six 2-forms G3, G3, G4, G4, F1, F2
    in which each 2-form appears exactly once (G.G of one graviton vanishes on shell)."""
    F1, F2, G3, G4 = fields
    D = dual

    def pair(X, Y):
        return contract2(X, Y)

    ops = {}

    def sym(f):
        return f(F1, F2, G3, G4) + f(F2, F1, G3, G4) + f(F1, F2, G4, G3) + f(F2, F1, G4, G3)

    # R3_abcd R4^abcd F1_ef F2^ef and duals
    ops["RR.FF"] = sym(lambda a, b, c, d: pair(c, d) ** 2 * pair(a, b))
    ops["RR.FFd"] = sym(lambda a, b, c, d: pair(c, d) ** 2 * pair(a, D(b)))
    ops["RRd.FF"] = sym(lambda a, b, c, d: pair(c, d) * pair(c, D(d)) * pair(a, b))
    ops["RRd.FFd"] = sym(lambda a, b, c, d: pair(c, d) * pair(c, D(d)) * pair(a, D(b)))
    # R3_abcd R4^cd_ef F1^ab F2^ef: (G3.F1)(G3.G4)(G4.F2), and with duals
    ops["RFRF"] = sym(lambda a, b, c, d: pair(c, a) * pair(c, d) * pair(d, b))
    ops["RFRF_d"] = sym(lambda a, b, c, d: pair(c, a) * pair(c, d) * pair(d, D(b)))
    ops["RdFRF"] = sym(lambda a, b, c, d: pair(c, a) * pair(c, D(d)) * pair(d, b))
    # R3_abcd R4^cdef F1_e^g F2_g^a type chains
    ops["chain"] = sym(lambda a, b, c, d: pair(c, d) * chain4(c, a, d, b))
    ops["chain_d"] = sym(lambda a, b, c, d: pair(c, D(d)) * chain4(c, a, d, b))
    return ops


def operator_values(hel, points, refs):
    rows = None
    for (lam, lt), ref in zip(points, refs):
        fs = []
        for i in range(4):
            k = momentum(lam[i], lt[i])
            h = hel[i] if i < 2 else hel[i] // 2
            e = polarization(lam[i], lt[i], h, ref[i])
            fs.append(field_strength(k, e))
        ops = operators(fs)
        if rows is None:
            rows = {n: [] for n in ops}
        for n, v in ops.items():
            rows[n].append(v)
    return rows


def helicities():
    return [h for h in itertools.product((1, -1), (1, -1), (2, -2), (2, -2))]


def build(n_points=10, seed=20261204):
    rng = random.Random(seed)
    points = [kinematics(rng) for _ in range(n_points)]

    def refs(r):
        return [[([Q(r.randint(-9, 9)), Q(r.randint(1, 9))], [Q(r.randint(1, 9)), Q(r.randint(-9, 9))])
                 for _ in range(4)] for _ in range(n_points)]

    r1, r2 = refs(random.Random(seed + 1)), refs(random.Random(seed + 2))
    sectors, total_basis, ops_in_span, gauge_ok = {}, 0, True, True
    op_rows_all = None
    for hel in helicities():
        B = basis_values(hel, points)
        rb = rank(B) if B else 0
        ov = operator_values(hel, points, r1)
        ov2 = operator_values(hel, points, r2)
        gauge_ok &= all(ov[n] == ov2[n] for n in ov)
        orows = list(ov.values())
        ro = rank(orows)
        joint = rank(B + orows) if B else ro
        ops_in_span &= joint == rb
        sectors["%+d%+d%+d%+d" % hel] = {"n_monomials": len(B), "basis_rank": rb, "operator_rank": ro,
                                         "operators_in_span": joint == rb}
        total_basis += rb
        if op_rows_all is None:
            op_rows_all = {n: [] for n in ov}
        for n in ov:
            op_rows_all[n] += ov[n]
    total_op_rank = rank(list(op_rows_all.values()))
    # controls in the all-minus sector
    hm = (-1, -1, -2, -2)
    Bm = basis_values(hm, points)
    unsym = rank([[eval_mono(m, lam, lt) for lam, lt in points] for m in monomials(hm)])

    def basalt(lam, lt):  # @basalt #1369 / #1566: O(beta^2) all-minus gamma gamma h h structure
        a = lambda i, j: ang(lam[i], lam[j])
        return a(2, 3) ** 2 * (a(0, 2) ** 2 * a(1, 3) ** 2 + a(0, 3) ** 2 * a(1, 2) ** 2)
    basalt_in_span = rank(Bm + [[basalt(lam, lt) for lam, lt in points]]) == rank(Bm)
    nonzero = sorted(k for k, v in sectors.items() if v["basis_rank"])
    return {
        "unit": "A3b G0c: dimension-8 gamma gamma h h local contact basis (exact Gaussian-rational arithmetic)",
        "n_points": n_points,
        "sectors": sectors,
        "nonzero_sectors": nonzero,
        "total_basis_dimension": total_basis,
        "operators": sorted(op_rows_all),
        "operator_span_rank": total_op_rank,
        "operators_in_basis_span_all_sectors": ops_in_span,
        "operators_reference_spinor_independent": gauge_ok,
        "control_allminus_rank_without_bose": unsym,
        "control_basalt_beta2_allminus_in_span": basalt_in_span,
        "G0c_grade": "PASS" if (ops_in_span and gauge_ok and total_op_rank == total_basis and total_basis > 0)
        else "FAIL",
    }
