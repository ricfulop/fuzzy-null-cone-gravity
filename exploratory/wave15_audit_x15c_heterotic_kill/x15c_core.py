"""Independent core for the X15C audit (no imports from Track 15C or Gate 4).

One explicit convention, fixed end to end
=========================================
C1  Generator action.  The Z12 generator g acts on the Cox ring of
    Z = dP6 x dP6 by push-forward, g_*(z_i) = z_{pi(i)}, where pi is the
    12-cycle induced by the lattice map A_N (A_N v_i = v_{pi(i)}).  This is
    the paper's permutation D1->D9->D2->D10->D3->D11->D4->D12->D5->D7->D6->D8.
C2  Characters.  A section or cohomology class s has character n when
    g.s = zeta^n s with zeta = exp(2 pi i / 12) and g.s = Psi o s o g^{-1}.
    The dual of a representation of character n has character -n.
C3  Linearizations.  E = (+)_i O(D_i) with g.(s e_i) = sigma(s) e_{pi(i)};
    L = O(sum D_i) with g.s = sigma(s) (the defining polynomial f is
    invariant); the eight Euler vectors span a sub-representation of
    H^0(E) with characters S8 = {0,2,3,4,6,8,9,10}; the chosen trivial
    sub-bundle 6O has the characters A = S8 minus {n1, n2}.
    G = E / 6O, V_raw = ker(G|_X -> L).  Duals use the contragredient
    action (dual pairing invariant), wedge powers the induced action.
C4  Twist.  chi_t is the trivial line bundle whose constant section has
    character t; V = V_raw (x) chi_t.  Hence V* = V_raw* (x) chi_{-t},
    wedge^2 V = wedge^2 V_raw (x) chi_{2t}, wedge^2 V* = wedge^2 V_raw* (x) chi_{-2t}.
C5  Wilson line.  g maps to exp(i pi k / 6) in U(1)_Y, acting on the 5 of
    SU(5)_GUT as diag(zeta^{-2k} x3, zeta^{3k} x2), treated as one more
    linearization in convention C2.  A 4d zero mode is a Z12 invariant of
    H^1(X~, B) (x) R, so a class of character c pairs with a component of
    Wilson character w iff c + w = 0 mod 12, separately for each of
      R = 10  (B = V):           Q w=k,  u^c w=8k, e^c w=6k
      R = 5bar (B = wedge^2 V):  d^c w=2k, L/H_d w=-3k
      R = 5   (B = wedge^2 V*):  T w=-2k, H_u w=3k
      R = 10bar (B = V*):        conjugates of the 10.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, combinations_with_replacement

N12 = 12

# ---------------------------------------------------------------------------
# Exact arithmetic in Q(zeta_12): basis 1, z, z^2, z^3 with z^4 = z^2 - 1.
# ---------------------------------------------------------------------------


class Cyc:
    """Element of Q(zeta_12) stored as four Fractions (coefficients of z^0..z^3)."""

    __slots__ = ("c",)

    def __init__(self, coeffs=(0, 0, 0, 0)):
        c = [Fraction(x) for x in coeffs]
        if len(c) != 4:
            raise ValueError("Cyc needs four coefficients")
        self.c = tuple(c)

    @staticmethod
    def zeta_pow(n: int) -> "Cyc":
        """Return zeta^n using a reduced power table."""
        return _ZPOW[n % N12]

    @staticmethod
    def from_int(n) -> "Cyc":
        return Cyc((n, 0, 0, 0))

    def is_zero(self) -> bool:
        return all(x == 0 for x in self.c)

    def __add__(self, other: "Cyc") -> "Cyc":
        return Cyc(tuple(a + b for a, b in zip(self.c, other.c)))

    def __sub__(self, other: "Cyc") -> "Cyc":
        return Cyc(tuple(a - b for a, b in zip(self.c, other.c)))

    def __neg__(self) -> "Cyc":
        return Cyc(tuple(-a for a in self.c))

    def __mul__(self, other: "Cyc") -> "Cyc":
        prod = [Fraction(0)] * 7
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, b in enumerate(other.c):
                if b:
                    prod[i + j] += a * b
        # reduce with z^4 = z^2 - 1, from the top degree down
        for d in range(6, 3, -1):
            co = prod[d]
            if co:
                prod[d] = Fraction(0)
                prod[d - 2] += co
                prod[d - 4] -= co
        return Cyc(prod[:4])

    def _mult_matrix(self):
        cols = []
        for j in range(4):
            basis = [0, 0, 0, 0]
            basis[j] = 1
            cols.append((self * Cyc(basis)).c)
        return [[cols[j][i] for j in range(4)] for i in range(4)]

    def inverse(self) -> "Cyc":
        if self.is_zero():
            raise ZeroDivisionError("inverse of zero in Q(zeta_12)")
        mat = self._mult_matrix()
        aug = [row[:] + [Fraction(1 if i == 0 else 0)] for i, row in enumerate(mat)]
        n = 4
        for col in range(n):
            piv = next(r for r in range(col, n) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(n):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [x - fac * y for x, y in zip(aug[r], aug[col])]
        return Cyc([aug[i][n] for i in range(n)])

    def __eq__(self, other) -> bool:
        return isinstance(other, Cyc) and self.c == other.c

    def __hash__(self):
        return hash(self.c)

    def __repr__(self) -> str:
        return "Cyc(" + ", ".join(str(x) for x in self.c) + ")"


def _build_zpow():
    table = []
    cur = Cyc((1, 0, 0, 0))
    z = Cyc((0, 1, 0, 0))
    for _ in range(N12):
        table.append(cur)
        cur = cur * z
    if cur != Cyc((1, 0, 0, 0)):
        raise AssertionError("zeta^12 != 1")
    return table


_ZPOW = _build_zpow()
ZERO = Cyc()
ONE = Cyc((1, 0, 0, 0))


def cyc_rank(rows):
    """Exact rank of a matrix (list of lists of Cyc) by Gaussian elimination."""
    mat = [list(r) for r in rows]
    if not mat:
        return 0
    nrows, ncols = len(mat), len(mat[0])
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if not mat[r][col].is_zero():
                piv = r
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = mat[rank][col].inverse()
        mat[rank] = [x * inv for x in mat[rank]]
        for r in range(nrows):
            if r != rank and not mat[r][col].is_zero():
                fac = mat[r][col]
                mat[r] = [x - fac * y for x, y in zip(mat[r], mat[rank])]
        rank += 1
        if rank == nrows:
            break
    return rank


# ---------------------------------------------------------------------------
# Toric data of Z = dP6 x dP6 (paper Eqs. (2.1), (2.3)).
# ---------------------------------------------------------------------------

HEX_RAYS = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]
A_N = [[0, 0, 0, 1], [0, 0, -1, 1], [0, -1, 0, 0], [1, -1, 0, 0]]
PAPER_CYCLE = [1, 9, 2, 10, 3, 11, 4, 12, 5, 7, 6, 8]  # D1 -> D9 -> ... -> D8 -> D1


def rays4():
    """v_1..v_12 as 4-vectors (index 0..11 <-> divisors D_1..D_12)."""
    out = []
    for a in range(6):
        out.append((HEX_RAYS[a][0], HEX_RAYS[a][1], 0, 0))
    for a in range(6):
        out.append((0, 0, HEX_RAYS[a][0], HEX_RAYS[a][1]))
    return out


def matvec(m, v):
    return tuple(sum(m[i][j] * v[j] for j in range(len(v))) for i in range(len(m)))


def det4(m):
    from itertools import permutations

    total = 0
    for perm in permutations(range(4)):
        sign = 1
        p = list(perm)
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    sign = -sign
        prod = 1
        for i in range(4):
            prod *= m[i][perm[i]]
        total += sign * prod
    return total


def permutation_from_AN():
    """pi as a 0-based list: A_N v_i = v_{pi[i]}."""
    vs = rays4()
    pi = []
    for v in vs:
        w = matvec(A_N, v)
        pi.append(vs.index(w))
    return pi


def cycle_positions(pi):
    """Order divisors along the 12-cycle starting at D_1: c[k+1] = pi(c[k])."""
    c = [0]
    for _ in range(11):
        c.append(pi[c[-1]])
    if pi[c[-1]] != 0 or len(set(c)) != 12:
        raise AssertionError("pi is not a single 12-cycle")
    pos = [None] * 12
    for k, i in enumerate(c):
        pos[i] = k
    return c, pos


def perm_sign(pi):
    seen = [False] * len(pi)
    sign = 1
    for i in range(len(pi)):
        if seen[i]:
            continue
        j, length = i, 0
        while not seen[j]:
            seen[j] = True
            j = pi[j]
            length += 1
        if length % 2 == 0:
            sign = -sign
    return sign


def hexagon_adjacent(a, b):
    """Rays a, b (0..5) of one hexagon span a 2-cone iff they are cyclic neighbours."""
    return (a - b) % 6 in (1, 5)


def disjoint_same_factor_pairs():
    """Unordered pairs {i, j} (0-based divisor indices) with D_i, D_j disjoint in one factor."""
    out = []
    for i, j in combinations(range(12), 2):
        if (i < 6) != (j < 6):
            continue
        a, b = i % 6, j % 6
        if not hexagon_adjacent(a, b):
            out.append((i, j))
    return out


# ---------------------------------------------------------------------------
# Euler vectors and characters
# ---------------------------------------------------------------------------

S8_EXPECTED = [0, 2, 3, 4, 6, 8, 9, 10]


def eigvec(n, pos):
    """Character-n eigenvector of the permutation action q -> P q, (Pq)_{pi(i)} = q_i.

    (u_n)_i = zeta^{-n pos(i)}; then (P u_n)_{c_{k+1}} = zeta^{-n k} = zeta^n (u_n)_{c_{k+1}}.
    """
    return [Cyc.zeta_pow(-n * pos[i]) for i in range(12)]


def euler_characters(pos):
    """Exact list of n with u_n in the Euler span = ker(V: C^12 -> N_C)."""
    vs = rays4()
    chars = []
    for n in range(12):
        u = eigvec(n, pos)
        ok = True
        for coord in range(4):
            acc = ZERO
            for i in range(12):
                if vs[i][coord]:
                    acc = acc + Cyc.from_int(vs[i][coord]) * u[i]
            if not acc.is_zero():
                ok = False
                break
        if ok:
            chars.append(n)
    return chars


def det_character_raw(A, pi):
    """Character of det V_raw: det E = L (x) sgn(pi), det(6O) = sum A, det L^{-1} cancels L."""
    sgn_char = 0 if perm_sign(pi) == 1 else 6
    return (sgn_char - sum(A)) % N12


def twist_solutions(det_raw):
    """All t in Z12 with det(V_raw (x) chi_t) = chi_{det_raw + 5 t} trivial."""
    return [t for t in range(N12) if (det_raw + 5 * t) % N12 == 0]


# ---------------------------------------------------------------------------
# H^1(Z, wedge^2 G*) as the kernel of C^18 -> S^2(W_A*)
# ---------------------------------------------------------------------------


def g_on_pairs(pairs, pi):
    """g X_{ij} = X_{pi(i) pi(j)} (sign +1; established by the Cech check)."""
    idx = {p: k for k, p in enumerate(pairs)}
    image = []
    for i, j in pairs:
        a, b = pi[i], pi[j]
        key = (a, b) if a < b else (b, a)
        image.append(idx[key])
    return image


def quadric_matrix(A, pairs, pos):
    """Rows (n <= m in A), columns pairs: B_{ij}(u_n, u_m) = u_n[i]u_m[j] + u_n[j]u_m[i]."""
    us = {n: eigvec(n, pos) for n in A}
    rows, labels = [], []
    for n, m in combinations_with_replacement(sorted(A), 2):
        row = []
        for i, j in pairs:
            row.append(us[n][i] * us[m][j] + us[n][j] * us[m][i])
        rows.append(row)
        labels.append((n, m))
    return rows, labels


def isotypic_basis(pairs, gimg, chi):
    """Basis of the character-chi subspace of C^18 under g X_p = X_{gimg[p]}."""
    seen = set()
    basis = []
    for start in range(len(pairs)):
        if start in seen:
            continue
        orbit = [start]
        cur = gimg[start]
        while cur != start:
            orbit.append(cur)
            cur = gimg[cur]
        seen.update(orbit)
        length = len(orbit)
        if (chi * length) % N12 != 0:
            continue  # zeta^{-chi L} != 1: no invariant line of this character
        vec = [ZERO] * len(pairs)
        # x = sum_k zeta^{-chi k} X_{g^k p0} satisfies g x = zeta^{chi} x
        for k, p in enumerate(orbit):
            vec[p] = Cyc.zeta_pow(-chi * k)
        basis.append(vec)
    return basis


def raw_kernel_characters(A, pi, pos):
    """Exact character multiplicities of ker(C^18 -> S^2 W_A*) = H^1(Z, wedge^2 G*)."""
    pairs = disjoint_same_factor_pairs()
    gimg = g_on_pairs(pairs, pi)
    rows, _ = quadric_matrix(A, pairs, pos)
    per_char = {}
    ranks = {}
    for chi in range(N12):
        basis = isotypic_basis(pairs, gimg, chi)
        if not basis:
            per_char[chi] = 0
            ranks[chi] = 0
            continue
        # image vectors M b for each basis vector b
        images = []
        for b in basis:
            img = []
            for row in rows:
                acc = ZERO
                for x, y in zip(row, b):
                    if not y.is_zero():
                        acc = acc + x * y
                img.append(acc)
            images.append(img)
        r = cyc_rank(images)
        ranks[chi] = r
        per_char[chi] = len(basis) - r
    total_rank = cyc_rank([list(col) for col in zip(*rows)])  # rank of M (as columns)
    return per_char, ranks, total_rank, len(pairs)


def s2_dual_characters(A):
    """Character multiplicities of S^2(W_A*) (W_A* has characters -A)."""
    mult = [0] * N12
    for n, m in combinations_with_replacement(sorted(A), 2):
        mult[(-(n + m)) % N12] += 1
    return mult


def c18_characters(pi):
    pairs = disjoint_same_factor_pairs()
    gimg = g_on_pairs(pairs, pi)
    return [len(isotypic_basis(pairs, gimg, chi)) for chi in range(N12)]


def multiset_from_counts(counts):
    out = []
    for chi, m in enumerate(counts) if isinstance(counts, list) else sorted(counts.items()):
        out.extend([chi] * m)
    return out


def shift(chars, t):
    return sorted((c + t) % N12 for c in chars)


def conj(chars):
    return sorted((-c) % N12 for c in chars)


# ---------------------------------------------------------------------------
# Spectrum bookkeeping
# ---------------------------------------------------------------------------


def wilson_characters(k):
    return {
        "Q": (k) % N12,
        "u^c": (8 * k) % N12,
        "e^c": (6 * k) % N12,
        "d^c": (2 * k) % N12,
        "L/H_d": (-3 * k) % N12,
        "T(5)": (-2 * k) % N12,
        "H_u(5)": (3 * k) % N12,
    }


def count_invariants(extra_chars, w, reg_copies=0):
    """Number of classes of character c with c + w = 0, from reg_copies*Reg plus extras."""
    return reg_copies + sum(1 for c in extra_chars if (c + w) % N12 == 0)


def spectrum(n1, n2, k, rule, raw_cache=None, pi=None, pos=None):
    """Full SM-rep counts for the (n1, n2) branch, Wilson class k and twist rule.

    rule = "consistent": wedge^2 V* = wedge^2 V_raw* (x) chi_{-2t}  (convention C4)
    rule = "paper_plus2": the paper's Eq. (4.16) step, tensoring by chi_{+2t}.
    """
    if pi is None:
        pi = permutation_from_AN()
    if pos is None:
        pos = cycle_positions(pi)[1]
    A = sorted(set(S8_EXPECTED) - {n1, n2})
    det_raw = det_character_raw(A, pi)
    ts = twist_solutions(det_raw)
    if len(ts) != 1:
        raise AssertionError("twist not unique")
    t = ts[0]
    if raw_cache is not None and tuple(A) in raw_cache:
        raw = raw_cache[tuple(A)]
    else:
        per_char, _, _, _ = raw_kernel_characters(A, pi, pos)
        raw = multiset_from_counts(per_char)
        if raw_cache is not None:
            raw_cache[tuple(A)] = raw
    h1v_extra = shift(A, t)
    if rule == "consistent":
        h1w2vd = shift(raw, -2 * t)
    elif rule == "paper_plus2":
        h1w2vd = shift(raw, 2 * t)
    else:
        raise ValueError(rule)
    h1w2v_extra = conj(h1w2vd)  # index theorem + Serre duality
    h1vd_extra = conj(h1v_extra)
    w = wilson_characters(k)
    counts = {
        "Q": count_invariants(h1v_extra, w["Q"], 3),
        "u^c": count_invariants(h1v_extra, w["u^c"], 3),
        "e^c": count_invariants(h1v_extra, w["e^c"], 3),
        "Qbar": count_invariants(h1vd_extra, (-w["Q"]) % N12),
        "u^c_bar": count_invariants(h1vd_extra, (-w["u^c"]) % N12),
        "e^c_bar": count_invariants(h1vd_extra, (-w["e^c"]) % N12),
        "d^c": count_invariants(h1w2v_extra, w["d^c"], 3),
        "L+H_d": count_invariants(h1w2v_extra, w["L/H_d"], 3),
        "T": count_invariants(h1w2vd, w["T(5)"]),
        "H_u": count_invariants(h1w2vd, w["H_u(5)"]),
    }
    exotic10 = counts["Q"] - 3 + counts["u^c"] - 3 + counts["e^c"] - 3
    mssm = exotic10 == 0 and counts["H_u"] == 1 and counts["T"] == 0
    return {
        "n1": n1,
        "n2": n2,
        "k": k,
        "rule": rule,
        "A": A,
        "det_raw_char": det_raw,
        "twist_t": t,
        "h1V_extra_chars": h1v_extra,
        "raw_h1_w2Vd_chars": raw,
        "h1_w2Vd_chars": h1w2vd,
        "h1_w2V_extra_chars": h1w2v_extra,
        "counts": counts,
        "exotic_10_pairs": exotic10,
        "N_Higgs_pairs": counts["H_u"],
        "N_triplet_pairs": counts["T"],
        "mssm": mssm,
    }


def hypercharge_anomaly_sums(counts):
    """Net chiral content per SM rep (5bar/10 minus conjugates) and the 4d anomaly sums.

    Hypercharge in the paper's normalization (Y_paper = 6 Y_conventional / 1, see table):
    Q (3,2)_1, u^c (3b,1)_-4, e^c (1,1)_6, d^c (3b,1)_2, L (1,2)_-3,
    T (3,1)_-2, H_u (1,2)_3.  Vectorlike pairs drop out; returns integer sums.
    """
    net = {
        "Q": counts["Q"] - counts["Qbar"],
        "u^c": counts["u^c"] - counts["u^c_bar"],
        "e^c": counts["e^c"] - counts["e^c_bar"],
        "d^c": counts["d^c"] - counts["T"],
        "L": counts["L+H_d"] - counts["H_u"],
    }
    # (multiplicity, dim3, dim2, Y) per chiral field type, net numbers
    fields = [
        (net["Q"], 3, 2, 1),
        (net["u^c"], 3, 1, -4),
        (net["e^c"], 1, 1, 6),
        (net["d^c"], 3, 1, 2),
        (net["L"], 1, 2, -3),
    ]
    y_grav = sum(m * d3 * d2 * y for m, d3, d2, y in fields)
    y_cubed = sum(m * d3 * d2 * y ** 3 for m, d3, d2, y in fields)
    # SU(3)^2 U(1): sum over colour (anti)triplets of dim2 * Y
    su3_y = sum(m * d2 * y for m, d3, d2, y in fields if d3 == 3)
    # SU(2)^2 U(1): sum over doublets of dim3 * Y
    su2_y = sum(m * d3 * y for m, d3, d2, y in fields if d2 == 2)
    # SU(3)^3: triplet minus antitriplet count (Q is a triplet, u^c and d^c antitriplets)
    su3_cubed = net["Q"] * 2 - net["u^c"] - net["d^c"]
    return {
        "net": net,
        "grav_grav_Y": y_grav,
        "Y_cubed": y_cubed,
        "SU3_SU3_Y": su3_y,
        "SU2_SU2_Y": su2_y,
        "SU3_cubed": su3_cubed,
    }
