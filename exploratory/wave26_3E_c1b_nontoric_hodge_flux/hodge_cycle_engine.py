"""Clean-room exact-Fraction cohomology and geometric (2,2) Hodge cycle engine for W26-3E.

Implements:
  1. Exact Atiyah-Bott torus localization over the 16 unimodular cones of tau_{4,1}
     (arXiv:1408.6831v4 eq. 4.3), including c2(Y4) localization on arbitrary X5 3-fold
     intersections F1 . F2 . F3 (needed for exact Wu parity checks on BCV surfaces).
  2. Exact base geometry for B0, B5, B6, B7 pinned in Wave 25 C1b (4c4cf0f3).
  3. Exact integer Smith Normal Form (SNF), discriminant group, and saturation diagnostics
     for the vertical divisor-product lattice Lambda_prod subset H^{2,2}_vert(Y4, Z).
  4. Exact BCV complete-intersection surface calculator:
       Sigma = F1 cap F2 cap F3 subset Y4 subset X5,
     computing exact vertical pairings, exact c2(TY4) pairing, exact adjunction
     self-intersection Sigma^2 = int_Sigma c2(N_{Sigma/Y4}), exact Wu parity check,
     and exact orthogonal horizontal norm Sigma_perp^2 = Sigma^2 - (Pi_V(Sigma))^2.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Fr
import itertools
import math
import random
from typing import Any

# Exact 10 toric rays of the resolved SU(5) x Z_2 bisection top tau_{4,1}
RAYS: dict[str, tuple[int, int, int]] = {
    "u": (1, 0, 0),
    "v": (-1, -2, 0),
    "w": (0, 1, 0),
    "s": (0, -1, 0),
    "e0": (0, 0, 1),
    "e1": (-1, -1, 1),
    "e2": (-1, 0, 1),
    "e3": (0, 2, 1),
    "e4": (0, 1, 1),
    "inf": (0, 0, -1),
}

ALL_RAY_NAMES: tuple[str, ...] = ("e0", "e1", "e2", "e3", "e4", "inf", "s", "u", "v", "w")
FIB_NAMES: tuple[str, ...] = ("e0", "e1", "e2", "e3", "e4", "s", "u", "v", "w")

CONES: tuple[tuple[str, str, str], ...] = (
    ("e0", "e1", "e2"),
    ("e0", "e1", "s"),
    ("e0", "e2", "e4"),
    ("e0", "e4", "u"),
    ("e0", "s", "u"),
    ("e1", "e2", "v"),
    ("e1", "s", "v"),
    ("e2", "e3", "e4"),
    ("e2", "e3", "w"),
    ("e2", "v", "w"),
    ("e3", "e4", "u"),
    ("e3", "u", "w"),
    ("inf", "s", "u"),
    ("inf", "s", "v"),
    ("inf", "u", "w"),
    ("inf", "v", "w"),
)

MONO_B1: tuple[int, int, int] = (0, 0, -1)
A_P_COEFF: dict[str, int] = {
    r: sum(MONO_B1[i] * RAYS[r][i] for i in range(3)) + 1 for r in ALL_RAY_NAMES
}
EQUIV_DIR: tuple[Fr, Fr, Fr] = (Fr(1), Fr(3), Fr(7))

CINV_SU5: tuple[tuple[Fr, ...], ...] = tuple(
    tuple(Fr(min(i, j) * (5 - max(i, j)), 5) for j in range(1, 5)) for i in range(1, 5)
)
E_WEIGHT_HA: tuple[int, int, int, int] = (1, -1, 0, 0)
E_WEIGHT_10B: tuple[int, int, int, int] = (1, -1, 0, 1)
E_WEIGHT_MA: tuple[int, int, int, int] = (0, 0, -1, 1)

# Exact section divisor classes (aK, aL, aS) of the 8 base sections in tau_{4,1} eq. (4.3)
# Derived from the bundle twist (-L, K - L, S) and hypersurface class P = K + u + v + w + s + 2*inf:
#   w^2 e2 e3^2 e4 : class 2w + e2 + 2e3 + e4 = P (verified below)
#   b0 u^2 w e0 e3 e4 : [b0] = K + L - S   (Wait: verified directly by linear equivalence!)
SECTION_MONOMIAL_EXPS: dict[str, dict[str, int]] = {
    "w2": {"w": 2, "e2": 1, "e3": 2, "e4": 1},
    "b0": {"u": 2, "w": 1, "e0": 1, "e3": 1, "e4": 1},
    "b1": {"u": 1, "v": 1, "w": 1},
    "b2": {"v": 2, "w": 1, "e1": 1, "e2": 1},
    "c0": {"u": 4, "e0": 3, "e1": 1, "e3": 1, "e4": 2},
    "c1": {"u": 3, "v": 1, "e0": 2, "e1": 1, "e4": 1},
    "c2": {"u": 2, "v": 2, "e0": 2, "e1": 2, "e2": 1, "e4": 1},
    "c3": {"u": 1, "v": 3, "e0": 2, "e1": 3, "e2": 2, "e4": 1},
    "c4": {"v": 4, "e0": 2, "e1": 4, "e2": 3, "e4": 1},
}


def _det3(a: tuple[int, int, int], b: tuple[int, int, int], c: tuple[int, int, int]) -> int:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _inv3_int(
    cols: tuple[tuple[int, int, int], tuple[int, int, int], tuple[int, int, int]]
) -> tuple[tuple[Fr, ...], ...]:
    m = [[cols[j][i] for j in range(3)] for i in range(3)]
    d = _det3(cols[0], cols[1], cols[2])
    if abs(d) != 1:
        raise ValueError(f"Non-unimodular cone det={d}")
    inv = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            rows = [r for r in range(3) if r != i]
            cs = [c for c in range(3) if c != j]
            cof = (
                m[rows[0]][cs[0]] * m[rows[1]][cs[1]] - m[rows[0]][cs[1]] * m[rows[1]][cs[0]]
            ) * ((-1) ** (i + j))
            inv[j][i] = Fr(cof, d)
    return tuple(tuple(row) for row in inv)


CONE_INVERSES: dict[tuple[str, str, str], tuple[tuple[Fr, ...], ...]] = {
    c: _inv3_int((RAYS[c[0]], RAYS[c[1]], RAYS[c[2]])) for c in CONES
}


def derive_section_classes_kls() -> dict[str, tuple[int, int, int]]:
    """Derive exact (aK, aL, aS) base divisor classes of b0..b2, c0..c4 from ray linear equivalences."""
    # Linear equivalences on X5:
    #   R_x: sum_r v_x(r) D_r = -L
    #   R_y: sum_r v_y(r) D_r = K - L
    #   R_z: sum_r v_z(r) D_r = S
    # A monomial M = [sec] + sum_r e_r D_r has class P = K + sum_r a_P(r) D_r.
    # Therefore [sec] + sum_r (e_r - a_P(r)) D_r = K  (mod R_x, R_y, R_z, with s=0? No, keep inf too!)
    # Wait: every monomial has exponent 0 on s and inf unless implied by toric grading:
    # Actually e_r - a_P(r) = m . v_r for the lattice point m = (mx, my, mz) of the monomial!
    # Check using the 3 independent rays u=(1,0,0), w=(0,1,0), e0=(0,0,1):
    #   mx = e_u - a_P(u), my = e_w - a_P(w), mz = e_e0 - a_P(e0)
    # Wait: check a_P(r) = (0,0,-1).v_r + 1 -> a_P(u)=1, a_P(v)=1, a_P(w)=1, a_P(s)=1, a_P(e0..e4)=0, a_P(inf)=2!
    # So for monomial with lattice point m = (mx, my, mz) relative to m_b1=(0,0,-1):
    #   exp(r) = (m_b1 + delta_m) . v_r + 1 = a_P(r) + delta_m . v_r
    #   => sum_r exp(r) D_r = sum_r a_P(r) D_r + delta_m_x (-L) + delta_m_y (K - L) + delta_m_z (S)
    #   Therefore P - sum_r exp(r) D_r = K - (delta_m_y K - (delta_m_x + delta_m_y) L + delta_m_z S)
    #                                  = (1 - delta_m_y) K + (delta_m_x + delta_m_y) L - delta_m_z S!
    out: dict[str, tuple[int, int, int]] = {}
    for name, exps in SECTION_MONOMIAL_EXPS.items():
        dx = exps.get("u", 0) - A_P_COEFF["u"]
        dy = exps.get("w", 0) - A_P_COEFF["w"]
        dz = exps.get("e0", 0) - A_P_COEFF["e0"]
        # Verify ALL fiber rays (excluding s, inf which are eliminated on Y4 or fixed by m)
        for r in ("u", "v", "w", "e0", "e1", "e2", "e3", "e4"):
            pred = A_P_COEFF[r] + dx * RAYS[r][0] + dy * RAYS[r][1] + dz * RAYS[r][2]
            if pred != exps.get(r, 0):
                raise AssertionError(f"Monomial {name} mismatch on ray {r}: pred={pred}, got={exps.get(r,0)}")
        out[name] = (1 - dy, dx + dy, -dz)
    return out


SECTION_CLASSES_KLS: dict[str, tuple[int, int, int]] = derive_section_classes_kls()


def monomials_3(deg: int) -> list[tuple[int, int, int]]:
    if deg < 0:
        return []
    return [(a, b, deg - a - b) for a in range(deg + 1) for b in range(deg + 1 - a)]


def solve_linear_exact(A: list[list[Fr]], b: list[Fr]) -> list[Fr]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular matrix in exact linear solve")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def rref_exact(mat: list[list[Fr]]) -> tuple[list[list[Fr]], list[int]]:
    if not mat:
        return [], []
    m = len(mat)
    n = len(mat[0])
    M = [row[:] for row in mat]
    pivots: list[int] = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if M[i][c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [M[i][j] - fac * M[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return M, pivots


def nullspace_exact(mat: list[list[Fr]], ncols: int) -> list[list[Fr]]:
    if not mat:
        return [[Fr(1 if i == j else 0) for j in range(ncols)] for i in range(ncols)]
    R, pivs = rref_exact(mat)
    piv_set = set(pivs)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis: list[list[Fr]] = []
    for fc in free_cols:
        vec = [Fr(0)] * ncols
        vec[fc] = Fr(1)
        for row_idx, pc in enumerate(pivs):
            vec[pc] = -R[row_idx][fc]
        basis.append(vec)
    return basis


def smith_normal_form_int(mat: list[list[int]]) -> tuple[list[int], list[list[int]], list[list[int]]]:
    """Exact arbitrary-precision integer Smith Normal Form U * mat * V = diag(d_1, ..., d_r, 0...).

    Returns (nonzero_invariant_factors, U, V) with |det U| = |det V| = 1.
    """
    m = len(mat)
    n = len(mat[0]) if m else 0
    A = [[int(x) for x in row] for row in mat]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def swap_rows(r1: int, r2: int) -> None:
        if r1 != r2:
            A[r1], A[r2] = A[r2], A[r1]
            U[r1], U[r2] = U[r2], U[r1]

    def swap_cols(c1: int, c2: int) -> None:
        if c1 != c2:
            for row in A:
                row[c1], row[c2] = row[c2], row[c1]
            for row in V:
                row[c1], row[c2] = row[c2], row[c1]

    def add_row(dst: int, src: int, q: int) -> None:
        if q == 0:
            return
        for j in range(n):
            A[dst][j] += q * A[src][j]
        for j in range(m):
            U[dst][j] += q * U[src][j]

    def add_col(dst: int, src: int, q: int) -> None:
        if q == 0:
            return
        for i in range(m):
            A[i][dst] += q * A[i][src]
        for i in range(n):
            V[i][dst] += q * V[i][src]

    k = 0
    while k < m and k < n:
        # Find smallest nonzero absolute entry in submatrix A[k:, k:]
        best: tuple[int, int, int] | None = None
        for i in range(k, m):
            for j in range(k, n):
                val = abs(A[i][j])
                if val > 0 and (best is None or val < best[0]):
                    best = (val, i, j)
        if best is None:
            break
        _, bi, bj = best
        swap_rows(k, bi)
        swap_cols(k, bj)
        if A[k][k] < 0:
            for j in range(n):
                A[k][j] = -A[k][j]
            for j in range(m):
                U[k][j] = -U[k][j]

        changed = True
        while changed:
            changed = False
            # Eliminate row and column entries using pivot A[k][k]
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // A[k][k]
                    add_row(i, k, -q)
                    if A[i][k] != 0:
                        swap_rows(k, i)
                        if A[k][k] < 0:
                            for j in range(n):
                                A[k][j] = -A[k][j]
                            for j in range(m):
                                U[k][j] = -U[k][j]
                        changed = True
                        break
            if changed:
                continue
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // A[k][k]
                    add_col(j, k, -q)
                    if A[k][j] != 0:
                        swap_cols(k, j)
                        if A[k][k] < 0:
                            for jj in range(n):
                                A[k][jj] = -A[k][jj]
                            for jj in range(m):
                                U[k][jj] = -U[k][jj]
                        changed = True
                        break
            if changed:
                continue
            # Ensure A[k][k] divides every remaining entry in A[k+1:, k+1:]
            bad: tuple[int, int] | None = None
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % A[k][k] != 0:
                        bad = (i, j)
                        break
                if bad is not None:
                    break
            if bad is not None:
                add_row(k, bad[0], 1)
                changed = True
        k += 1

    factors = [A[i][i] for i in range(min(m, n)) if A[i][i] != 0]
    return factors, U, V


def prime_factorization(n: int) -> dict[int, int]:
    n = abs(int(n))
    out: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def _restrict_kls(cone: tuple[str, str, str], K: Fr, L: Fr, S: Fr, tau: Fr) -> dict[str, Fr]:
    rhs = (-L + tau * EQUIV_DIR[0], (K - L) + tau * EQUIV_DIR[1], S + tau * EQUIV_DIR[2])
    inv = CONE_INVERSES[cone]
    sol = (
        inv[0][0] * rhs[0] + inv[0][1] * rhs[1] + inv[0][2] * rhs[2],
        inv[1][0] * rhs[0] + inv[1][1] * rhs[1] + inv[1][2] * rhs[2],
        inv[2][0] * rhs[0] + inv[2][1] * rhs[1] + inv[2][2] * rhs[2],
    )
    out = {r: Fr(0) for r in ALL_RAY_NAMES}
    out[cone[0]] = sol[0]
    out[cone[1]] = sol[1]
    out[cone[2]] = sol[2]
    return out


def _zp_kls(R: dict[str, Fr], K: Fr, tau: Fr) -> tuple[Fr, Fr]:
    Z = R["e0"] + R["e1"] + R["e2"] + R["e3"] + R["e4"]
    P = K + sum(A_P_COEFF[r] * R[r] for r in ALL_RAY_NAMES) - sum(
        MONO_B1[i] * tau * EQUIV_DIR[i] for i in range(3)
    )
    return Z, P


def _chern_fibre_series(R: dict[str, Fr], Z: Fr, P: Fr, max_deg: int = 4) -> list[Fr]:
    poly = [Fr(1)] + [Fr(0)] * max_deg
    for r in ALL_RAY_NAMES:
        d = R[r]
        if d != 0:
            for k in range(max_deg, 0, -1):
                poly[k] += d * poly[k - 1]
    for y in (Z, P):
        if y != 0:
            inv_y = [(-y) ** k for k in range(max_deg + 1)]
            poly = [
                sum(poly[j] * inv_y[k - j] for j in range(k + 1))
                for k in range(max_deg + 1)
            ]
    return poly


def _lagrange_zero_weights(taus: list[Fr]) -> list[Fr]:
    wts: list[Fr] = []
    for i, ti in enumerate(taus):
        w = Fr(1)
        for j, tj in enumerate(taus):
            if i != j:
                w *= -tj / (ti - tj)
        wts.append(w)
    return wts


@dataclass(frozen=True)
class UniversalTau41Polys:
    chern_push_zp: dict[int, dict[tuple[int, int, int], Fr]]
    c2_fib_pair_push_zp: dict[tuple[str, str], dict[tuple[int, int, int], Fr]]
    c2_fib_single_push_zp: dict[str, dict[tuple[int, int, int], Fr]]
    # Also c2(Y4) * D_f1 * D_f2 * D_f3 * Z on X5 (for exact Wu checks on BCV surfaces F1 cap F2 cap F3!)
    a2_x5_push_z: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]]
    x5_push_z: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]]
    y4_push_zp: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]]
    y4_vs_x5_mismatches: int
    held_out_checks_passed: int


def compute_universal_tau41_polys() -> UniversalTau41Polys:
    """Compute exact universal (K, L, S) pushforward polynomials for tau_{4,1} on X5 and Y4."""
    for c in CONES:
        assert abs(_det3(RAYS[c[0]], RAYS[c[1]], RAYS[c[2]])) == 1

    taus5 = [Fr(j + 1, 11) for j in range(5)]
    wts5 = _lagrange_zero_weights(taus5)
    cone_sets = [set(c) for c in CONES]

    rng = random.Random(20261206)
    pts_kls: list[tuple[Fr, Fr, Fr]] = []
    while len(pts_kls) < 15:
        pt = (
            Fr(rng.randint(-37, 37), rng.randint(1, 7)),
            Fr(rng.randint(-37, 37), rng.randint(1, 7)),
            Fr(rng.randint(-37, 37), rng.randint(1, 7)),
        )
        # Ensure non-zero cone denominators at all taus5
        ok = True
        for tval in taus5:
            for c in CONES:
                R = _restrict_kls(c, pt[0], pt[1], pt[2], tval)
                if R[c[0]] * R[c[1]] * R[c[2]] == 0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            pts_kls.append(pt)

    # Precompute inverse Vandermonde matrices for degrees 0..3
    vand_invs: dict[int, tuple[list[tuple[int, int, int]], list[list[Fr]]]] = {}
    for deg in range(4):
        mons = monomials_3(deg)
        m_n = len(mons)
        Amat = [
            [pts_kls[i][0] ** a * pts_kls[i][1] ** b * pts_kls[i][2] ** c for (a, b, c) in mons]
            for i in range(m_n)
        ]
        aug = [Amat[i][:] + [Fr(1 if i == j else 0) for j in range(m_n)] for i in range(m_n)]
        for col in range(m_n):
            piv = next(r for r in range(col, m_n) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(m_n):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][j] - fac * aug[col][j] for j in range(2 * m_n)]
        vand_invs[deg] = (mons, [row[m_n:] for row in aug])

    held_out = 0

    def _fast_interp(deg: int, vals_list: list[Fr]) -> dict[tuple[int, int, int], Fr]:
        nonlocal held_out
        mons, inv_m = vand_invs[deg]
        m_n = len(mons)
        coefs = [sum(inv_m[i][j] * vals_list[j] for j in range(m_n)) for i in range(m_n)]
        for i in range(m_n, len(pts_kls)):
            pred = sum(
                cf * (pts_kls[i][0] ** a) * (pts_kls[i][1] ** b) * (pts_kls[i][2] ** c)
                for cf, (a, b, c) in zip(coefs, mons)
            )
            if pred != vals_list[i]:
                raise AssertionError(f"Held-out interpolation failed deg={deg}, pt={i}")
            held_out += 1
        return {mn: cf for mn, cf in zip(mons, coefs) if cf != 0}

    fib_pairs = list(itertools.combinations_with_replacement(FIB_NAMES, 2))
    x5_prods = [p for k in range(2, 6) for p in itertools.combinations_with_replacement(FIB_NAMES, k)]
    y4_prods = [p for k in range(1, 5) for p in itertools.combinations_with_replacement(FIB_NAMES, k)]
    a2_x5_prods = [p for k in range(0, 4) for p in itertools.combinations_with_replacement(FIB_NAMES, k)]

    x5_prod_cones = [(p, [i for i, cs in enumerate(cone_sets) if all(r in cs for r in p)]) for p in x5_prods]
    y4_prod_cones = [(p, [i for i, cs in enumerate(cone_sets) if all(r in cs for r in p)]) for p in y4_prods]
    a2_x5_cones = [(p, [i for i, cs in enumerate(cone_sets) if all(r in cs for r in p)]) for p in a2_x5_prods]

    chern_vals: list[list[Fr]] = []
    c2_single_vals: list[dict[str, Fr]] = []
    c2_pair_vals: list[dict[tuple[str, str], Fr]] = []
    x5_vals: list[dict[tuple[str, ...], Fr]] = []
    y4_vals: list[dict[tuple[str, ...], Fr]] = []
    a2_x5_vals: list[dict[tuple[str, ...], Fr]] = []

    for pt in pts_kls:
        c_acc = [Fr(0)] * 5
        s_acc = {r: Fr(0) for r in FIB_NAMES}
        p_acc = {pr: Fr(0) for pr in fib_pairs}
        acc_x5 = {p: Fr(0) for p in x5_prods}
        acc_y4 = {p: Fr(0) for p in y4_prods}
        acc_a2x5 = {p: Fr(0) for p in a2_x5_prods}

        for tval, wt in zip(taus5, wts5):
            R_list = [_restrict_kls(c, pt[0], pt[1], pt[2], tval) for c in CONES]
            ZP_list = [_zp_kls(R, pt[0], tval) for R in R_list]
            A_list = [_chern_fibre_series(R_list[i], ZP_list[i][0], ZP_list[i][1], 4) for i in range(len(CONES))]
            wz_list = [
                ZP_list[i][0] / (R_list[i][c[0]] * R_list[i][c[1]] * R_list[i][c[2]])
                for i, c in enumerate(CONES)
            ]
            wzp_list = [wz_list[i] * ZP_list[i][1] for i in range(len(CONES))]
            a2wz_list = [A_list[i][2] * wz_list[i] for i in range(len(CONES))]
            a2wzp_list = [A_list[i][2] * wzp_list[i] for i in range(len(CONES))]

            for k in range(1, 5):
                c_acc[k] += wt * sum(A_list[i][k] * wzp_list[i] for i in range(len(CONES)))
            for r in FIB_NAMES:
                s_acc[r] += wt * sum(a2wzp_list[i] * R_list[i][r] for i in range(len(CONES)) if r in cone_sets[i])
            for pr in fib_pairs:
                p_acc[pr] += wt * sum(
                    a2wzp_list[i] * R_list[i][pr[0]] * R_list[i][pr[1]]
                    for i in range(len(CONES))
                    if pr[0] in cone_sets[i] and pr[1] in cone_sets[i]
                )
            for p, c_idxs in x5_prod_cones:
                if not c_idxs:
                    continue
                s_val = Fr(0)
                for idx in c_idxs:
                    v = wz_list[idx]
                    R = R_list[idx]
                    for r in p:
                        v *= R[r]
                    s_val += v
                acc_x5[p] += wt * s_val
            for p, c_idxs in y4_prod_cones:
                if not c_idxs:
                    continue
                s_val = Fr(0)
                for idx in c_idxs:
                    v = wzp_list[idx]
                    R = R_list[idx]
                    for r in p:
                        v *= R[r]
                    s_val += v
                acc_y4[p] += wt * s_val
            for p, c_idxs in a2_x5_cones:
                if not c_idxs:
                    continue
                s_val = Fr(0)
                for idx in c_idxs:
                    v = a2wz_list[idx]
                    R = R_list[idx]
                    for r in p:
                        v *= R[r]
                    s_val += v
                acc_a2x5[p] += wt * s_val

        chern_vals.append(c_acc)
        c2_single_vals.append(s_acc)
        c2_pair_vals.append(p_acc)
        x5_vals.append(acc_x5)
        y4_vals.append(acc_y4)
        a2_x5_vals.append(acc_a2x5)

    chern_push_zp = {k: _fast_interp(k - 1, [chern_vals[i][k] for i in range(len(pts_kls))]) for k in range(1, 5)}
    c2_fib_single = {r: _fast_interp(2, [c2_single_vals[i][r] for i in range(len(pts_kls))]) for r in FIB_NAMES}
    c2_fib_pair = {pr: _fast_interp(3, [c2_pair_vals[i][pr] for i in range(len(pts_kls))]) for pr in fib_pairs}
    x5_push_z = {p: _fast_interp(len(p) - 2, [x5_vals[i][p] for i in range(len(pts_kls))]) for p in x5_prods}
    y4_push_zp = {p: _fast_interp(len(p) - 1, [y4_vals[i][p] for i in range(len(pts_kls))]) for p in y4_prods}
    a2_x5_push_z = {p: _fast_interp(len(p), [a2_x5_vals[i][p] for i in range(len(pts_kls))]) for p in a2_x5_prods}

    mismatches = 0
    for p in y4_prods:
        derived: dict[tuple[int, int, int], Fr] = {}
        if len(p) >= 2:
            for (a, b, c), cf in x5_push_z[p].items():
                derived[(a + 1, b, c)] = derived.get((a + 1, b, c), Fr(0)) + cf
        for r in FIB_NAMES:
            ar = A_P_COEFF[r]
            if ar == 0:
                continue
            pr = tuple(sorted(p + (r,)))
            for mn, cf in x5_push_z[pr].items():
                derived[mn] = derived.get(mn, Fr(0)) + Fr(ar) * cf
        if {k: v for k, v in derived.items() if v != 0} != y4_push_zp[p]:
            mismatches += 1

    return UniversalTau41Polys(
        chern_push_zp=chern_push_zp,
        c2_fib_pair_push_zp=c2_fib_pair,
        c2_fib_single_push_zp=c2_fib_single,
        a2_x5_push_z=a2_x5_push_z,
        x5_push_z=x5_push_z,
        y4_push_zp=y4_push_zp,
        y4_vs_x5_mismatches=mismatches,
        held_out_checks_passed=held_out,
    )


@dataclass(frozen=True)
class SmoothThreefoldBase:
    base_id: str
    short_id: str
    description: str
    basis: tuple[str, ...]
    triple: dict[tuple[str, str, str], int]
    c2_dot: dict[str, int]
    chi_B: int
    Kbar: tuple[int, ...]
    L: tuple[int, ...]
    S: tuple[int, ...]
    dp_n: int
    restrict_matrix: tuple[tuple[int, ...], ...]
    C1_S: tuple[int, ...]
    C2_S: tuple[int, ...]
    c_hyper: tuple[int, ...]
    n_E6_C1: int
    n_SU7_C1: int
    fixed_base_component_count: int
    fixed_base_component_note: str
    b2_meets_S: bool

    def triple_eval(self, v1: tuple[Fr, ...], v2: tuple[Fr, ...], v3: tuple[Fr, ...]) -> Fr:
        h = len(self.basis)
        tot = Fr(0)
        for i in range(h):
            if v1[i] == 0:
                continue
            bi = self.basis[i]
            for j in range(h):
                if v2[j] == 0:
                    continue
                bj = self.basis[j]
                vij = v1[i] * v2[j]
                for k in range(h):
                    if v3[k] == 0:
                        continue
                    tval = self.triple.get(tuple(sorted((bi, bj, self.basis[k]))), 0)
                    if tval:
                        tot += vij * v3[k] * tval
        return tot

    def c2_eval(self, v: tuple[Fr, ...]) -> Fr:
        return sum(v[i] * self.c2_dot[self.basis[i]] for i in range(len(self.basis)))

    def restrict_to_S(self, v: tuple[Fr, ...]) -> tuple[Fr, ...]:
        m = self.dp_n + 1
        return tuple(
            sum(v[i] * self.restrict_matrix[i][j] for i in range(len(self.basis)))
            for j in range(m)
        )

    def dp_dot(self, a: tuple[Fr, ...], b: tuple[Fr, ...]) -> Fr:
        return a[0] * b[0] - sum(a[j] * b[j] for j in range(1, self.dp_n + 1))

    def section_class_vec(self, name: str) -> tuple[int, ...]:
        aK, aL, aS = SECTION_CLASSES_KLS[name]
        return tuple(
            aK * self.Kbar[i] + aL * self.L[i] + aS * self.S[i]
            for i in range(len(self.basis))
        )


def build_target_bases_B0_B5_B6_B7() -> list[SmoothThreefoldBase]:
    """Exact smooth non-toric target bases B0, B5, B6, B7 pinned in Wave 25 C1b (4c4cf0f3)."""
    b0 = SmoothThreefoldBase(
        base_id="B0_BlGamma_Blp_P3_dP2",
        short_id="B0",
        description="Bl_{nodal cubic Gamma~} Bl_p P^3, S=dP2, Option A (L=Kbar-H)",
        basis=("H", "S", "G"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G", "G", "G"): -6,
            ("G", "G", "S"): -2,
            ("G", "G", "H"): -3,
        },
        c2_dot={"H": 9, "S": 2, "G": 8},
        chi_B=8,
        Kbar=(4, -2, -1),
        L=(3, -2, -1),
        S=(0, 1, 0),
        dp_n=2,
        restrict_matrix=((0, 0, 0), (-1, 0, 0), (0, -1, -1)),
        C1_S=(0, -1, 0),
        C2_S=(13, 6, 5),
        c_hyper=(0, -1, 1),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="P = H - S - G is a fixed component of |gamma0|",
        b2_meets_S=False,
    )
    b5 = SmoothThreefoldBase(
        base_id="B5_BlL3_B0_dP3",
        short_id="B5",
        description="Bl_{L3} B0, S=dP3, h11=4, img_rk=3, Option A (L=Kbar-H)",
        basis=("H", "S", "G1", "G2"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G1", "G1", "G1"): -6,
            ("G1", "G1", "S"): -2,
            ("G1", "G1", "H"): -3,
            ("G2", "G2", "H"): -1,
            ("G2", "G2", "S"): -1,
        },
        c2_dot={"H": 10, "S": 3, "G1": 8, "G2": 2},
        chi_B=10,
        Kbar=(4, -2, -1, -1),
        L=(3, -2, -1, -1),
        S=(0, 1, 0, 0),
        dp_n=3,
        restrict_matrix=((0, 0, 0, 0), (-1, 0, 0, 0), (0, -1, -1, 0), (0, 0, 0, -1)),
        C1_S=(0, -1, 0, 0),
        C2_S=(13, 6, 5, 5),
        c_hyper=(0, -1, 1, 0),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="P = H - S - G1 remains fixed in |gamma0|",
        b2_meets_S=False,
    )
    b6 = SmoothThreefoldBase(
        base_id="B6_BlL4_BlL3_B0_dP4",
        short_id="B6",
        description="Bl_{L4} Bl_{L3} B0, S=dP4, h11=5, img_rk=4, Option A (L=Kbar-H)",
        basis=("H", "S", "G1", "G2", "G3"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G1", "G1", "G1"): -6,
            ("G1", "G1", "S"): -2,
            ("G1", "G1", "H"): -3,
            ("G2", "G2", "H"): -1,
            ("G2", "G2", "S"): -1,
            ("G3", "G3", "H"): -1,
            ("G3", "G3", "S"): -1,
        },
        c2_dot={"H": 11, "S": 4, "G1": 8, "G2": 2, "G3": 2},
        chi_B=12,
        Kbar=(4, -2, -1, -1, -1),
        L=(3, -2, -1, -1, -1),
        S=(0, 1, 0, 0, 0),
        dp_n=4,
        restrict_matrix=(
            (0, 0, 0, 0, 0),
            (-1, 0, 0, 0, 0),
            (0, -1, -1, 0, 0),
            (0, 0, 0, -1, 0),
            (0, 0, 0, 0, -1),
        ),
        C1_S=(0, -1, 0, 0, 0),
        C2_S=(13, 6, 5, 5, 5),
        c_hyper=(0, -1, 1, 0, 0),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="P = H - S - G1 remains fixed in |gamma0|",
        b2_meets_S=False,
    )
    b7 = SmoothThreefoldBase(
        base_id="B7_BlL4_BlL3_B0_dP4_FlatOptB",
        short_id="B7",
        description="Flat Option B on Bl_{L3,L4} B0 with b2=2H-S-G2-G3, S=dP4, h11=5, img_rk=4",
        basis=("H", "S", "G1", "G2", "G3"),
        triple={
            ("H", "H", "H"): 1,
            ("S", "S", "S"): 1,
            ("G1", "G1", "G1"): -6,
            ("G1", "G1", "S"): -2,
            ("G1", "G1", "H"): -3,
            ("G2", "G2", "H"): -1,
            ("G2", "G2", "S"): -1,
            ("G3", "G3", "H"): -1,
            ("G3", "G3", "S"): -1,
        },
        c2_dot={"H": 11, "S": 4, "G1": 8, "G2": 2, "G3": 2},
        chi_B=12,
        Kbar=(4, -2, -1, -1, -1),
        L=(2, -1, -1, 0, 0),
        S=(0, 1, 0, 0, 0),
        dp_n=4,
        restrict_matrix=(
            (0, 0, 0, 0, 0),
            (-1, 0, 0, 0, 0),
            (0, -1, -1, 0, 0),
            (0, 0, 0, -1, 0),
            (0, 0, 0, 0, -1),
        ),
        C1_S=(0, -1, 0, 0, 0),
        C2_S=(11, 6, 5, 3, 3),
        c_hyper=(0, -1, 1, 0, 0),
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="Flat Option B (b2|_S = h-E3-E4, chi(Y4)/24 = 91 exact integer)",
        b2_meets_S=True,
    )
    return [b0, b5, b6, b7]


class FourfoldIntersectionContext:
    """Exact intersection calculator on X5 and Y4 for a specific smooth base B."""

    def __init__(self, base: SmoothThreefoldBase, univ: UniversalTau41Polys) -> None:
        self.base = base
        self.univ = univ
        self.h = len(base.basis)
        self.basis_vecs = [tuple(Fr(1 if i == j else 0) for j in range(self.h)) for i in range(self.h)]
        self.base_idx = {name: i for i, name in enumerate(base.basis)}
        self.fib_set = set(FIB_NAMES)
        self.K = tuple(Fr(x) for x in base.Kbar)
        self.L = tuple(Fr(x) for x in base.L)
        self.S = tuple(Fr(x) for x in base.S)
        self.K_div = self.vec_to_div(self.K)
        self.L_div = self.vec_to_div(self.L)
        self.S_div = self.vec_to_div(self.S)
        self.P_div: dict[str, Fr] = dict(self.K_div)
        for r in FIB_NAMES:
            if A_P_COEFF[r] != 0:
                self.P_div[r] = self.P_div.get(r, Fr(0)) + Fr(A_P_COEFF[r])

        self.all_divs = list(base.basis) + list(FIB_NAMES)
        self.div_pairs = list(itertools.combinations_with_replacement(self.all_divs, 2))
        self.pair_to_idx = {pr: idx for idx, pr in enumerate(self.div_pairs)}
        self.n_pairs = len(self.div_pairs)

        # Compute chi(Y4)
        self.chi_Y4 = (
            self.eval_kls_poly(univ.chern_push_zp[4], [], "D3")
            + self.eval_kls_poly(univ.chern_push_zp[3], [self.K], "D3")
            + self.eval_kls_poly(univ.chern_push_zp[2], [], "C2D")
            + self.eval_kls_poly(univ.chern_push_zp[1], [], "C3")
        )
        self.c2_sq_hrr = self.chi_Y4 / 3 + 480

        # Full vertical Gram matrix and independent basis gram_pivs
        self.gram_full: list[list[Fr]] = [[Fr(0)] * self.n_pairs for _ in range(self.n_pairs)]
        for i in range(self.n_pairs):
            a1, a2 = self.div_pairs[i]
            for j in range(i, self.n_pairs):
                b1, b2 = self.div_pairs[j]
                val = self.int_Y4([{a1: Fr(1)}, {a2: Fr(1)}, {b1: Fr(1)}, {b2: Fr(1)}])
                self.gram_full[i][j] = val
                self.gram_full[j][i] = val

        _, self.gram_pivs = rref_exact(self.gram_full)
        self.h22_vert_rank = len(self.gram_pivs)
        self.vert_gram_int = [[int(self.gram_full[i][j]) for j in self.gram_pivs] for i in self.gram_pivs]
        self.vert_c2_int = [int(self.c2_Y4_pair(*self.div_pairs[i])) for i in self.gram_pivs]
        self.vert_c2_coords = solve_linear_exact(
            [[Fr(x) for x in row] for row in self.vert_gram_int],
            [Fr(x) for x in self.vert_c2_int],
        )
        self.c2_sq_vert_proj = sum(
            self.vert_c2_coords[i] * Fr(self.vert_c2_int[i]) for i in range(self.h22_vert_rank)
        )

    def vec_to_div(self, vec: tuple[Fr | int, ...]) -> dict[str, Fr]:
        return {self.base.basis[i]: Fr(vec[i]) for i in range(self.h) if vec[i] != 0}

    @staticmethod
    def add_divs(*terms: tuple[Fr | int, dict[str, Fr]]) -> dict[str, Fr]:
        out: dict[str, Fr] = {}
        for cf, d in terms:
            c = Fr(cf)
            if c == 0:
                continue
            for k, v in d.items():
                out[k] = out.get(k, Fr(0)) + c * v
        return {k: v for k, v in out.items() if v != 0}

    def eval_kls_poly(
        self,
        poly: dict[tuple[int, int, int], Fr],
        extra_base_vecs: list[tuple[Fr, ...]],
        mode: str = "D3",
    ) -> Fr:
        tot = Fr(0)
        for (aK, aL, aS), cf in poly.items():
            vecs = [self.K] * aK + [self.L] * aL + [self.S] * aS + extra_base_vecs
            if mode == "D3":
                assert len(vecs) == 3
                tot += cf * self.base.triple_eval(vecs[0], vecs[1], vecs[2])
            elif mode == "C2D":
                assert len(vecs) == 1
                tot += cf * self.base.c2_eval(vecs[0])
            elif mode == "C3":
                assert len(vecs) == 0
                tot += cf * self.base.chi_B
            else:
                raise ValueError(f"Unknown mode {mode}")
        return tot

    def _expand_terms(self, divs: list[dict[str, Fr]]) -> list[tuple[Fr, list[str], list[str]]]:
        items = [[(k, v) for k, v in d.items() if v != 0] for d in divs]
        out: list[tuple[Fr, list[str], list[str]]] = []
        for combo in itertools.product(*items):
            cf = Fr(1)
            b_names: list[str] = []
            f_names: list[str] = []
            for k, v in combo:
                cf *= v
                if k in self.fib_set:
                    f_names.append(k)
                else:
                    b_names.append(k)
            if cf != 0:
                out.append((cf, b_names, f_names))
        return out

    def int_Y4(self, divs: list[dict[str, Fr]]) -> Fr:
        assert len(divs) == 4
        tot = Fr(0)
        for cf, b_names, f_names in self._expand_terms(divs):
            if not f_names:
                continue
            poly = self.univ.y4_push_zp.get(tuple(sorted(f_names)))
            if not poly:
                continue
            b_vecs = [self.basis_vecs[self.base_idx[bn]] for bn in b_names]
            tot += cf * self.eval_kls_poly(poly, b_vecs, "D3")
        return tot

    def int_X5(self, divs: list[dict[str, Fr]]) -> Fr:
        assert len(divs) == 5
        tot = Fr(0)
        for cf, b_names, f_names in self._expand_terms(divs):
            if len(f_names) < 2:
                continue
            poly = self.univ.x5_push_z.get(tuple(sorted(f_names)))
            if not poly:
                continue
            b_vecs = [self.basis_vecs[self.base_idx[bn]] for bn in b_names]
            tot += cf * self.eval_kls_poly(poly, b_vecs, "D3")
        return tot

    def int_X5_c2_Y4(self, three_divs: list[dict[str, Fr]]) -> Fr:
        """Exact integral int_{X5} c2(TY4) . F1 . F2 . F3 . Z = int_{Sigma} c2(TY4) for Sigma = F1 cap F2 cap F3."""
        assert len(three_divs) == 3
        tot = Fr(0)
        # c2(TY4) = (c2(B) - K^2) + A_2  (pullback from B + fibre class A_2)
        for cf, b_names, f_names in self._expand_terms(three_divs):
            b_vecs = [self.basis_vecs[self.base_idx[bn]] for bn in b_names]
            f_key = tuple(sorted(f_names))
            # Term 1: (c2(B) - K^2) * pi_*(prod_f * Z) * prod_b
            # Note prod_f has deg(f_names) - 2 in (K,L,S); need total base deg = 3 with (c2(B)-K^2) deg 2 -> need deg(prod_f)-2 + len(b_names) = 1
            # Since len(f_names) + len(b_names) = 3, len(f_names) - 2 + len(b_names) = 1 ALWAYS when len(f_names) >= 2!
            if len(f_names) >= 2:
                p_x5 = self.univ.x5_push_z.get(f_key, {})
                if p_x5:
                    if len(b_names) == 0:
                        # p_x5 is deg 1 in (K, L, S)
                        tot += cf * (
                            self.eval_kls_poly(p_x5, [], "C2D")
                            - self.eval_kls_poly(p_x5, [self.K, self.K], "D3")
                        )
                    elif len(b_names) == 1:
                        # p_x5 is deg 0 constant
                        c0 = p_x5.get((0, 0, 0), Fr(0))
                        if c0 != 0:
                            tot += cf * c0 * (
                                self.base.c2_eval(b_vecs[0])
                                - self.base.triple_eval(self.K, self.K, b_vecs[0])
                            )
            # Term 2: pi_*(A_2 * prod_f * Z) * prod_b  (a2_x5_push_z[f_key] has deg = len(f_names) in K,L,S)
            p_a2 = self.univ.a2_x5_push_z.get(f_key, {})
            if p_a2:
                tot += cf * self.eval_kls_poly(p_a2, b_vecs, "D3")
        return tot

    def c2_Y4_pair(self, d1_name: str, d2_name: str) -> Fr:
        b_names = [x for x in (d1_name, d2_name) if x not in self.fib_set]
        f_names = sorted(x for x in (d1_name, d2_name) if x in self.fib_set)
        tot = Fr(0)
        if len(f_names) == 0:
            bv1, bv2 = self.basis_vecs[self.base_idx[b_names[0]]], self.basis_vecs[self.base_idx[b_names[1]]]
            tot += self.eval_kls_poly(self.univ.chern_push_zp[2], [bv1, bv2], "D3")
        elif len(f_names) == 1:
            bv1 = self.basis_vecs[self.base_idx[b_names[0]]]
            f1 = f_names[0]
            c0 = self.univ.y4_push_zp.get((f1,), {}).get((0, 0, 0), Fr(0))
            if c0 != 0:
                tot += c0 * (self.base.c2_eval(bv1) - self.base.triple_eval(self.K, self.K, bv1))
            tot += self.eval_kls_poly(self.univ.c2_fib_single_push_zp[f1], [bv1], "D3")
        else:
            f_key = (f_names[0], f_names[1])
            p_y4 = self.univ.y4_push_zp.get(f_key, {})
            if p_y4:
                tot += self.eval_kls_poly(p_y4, [], "C2D")
                tot -= self.eval_kls_poly(p_y4, [self.K, self.K], "D3")
            tot += self.eval_kls_poly(self.univ.c2_fib_pair_push_zp[f_key], [], "D3")
        return tot

    def evaluate_bcv_surface(
        self,
        F1: dict[str, Fr],
        F2: dict[str, Fr],
        F3: dict[str, Fr],
    ) -> dict[str, Any]:
        """Exact intersection geometry of a smooth complete intersection surface Sigma = F1 cap F2 cap F3 subset Y4 subset X5.

        Computes:
          - Vertical pairings p_V[k] = int_{X5} F1 F2 F3 D_a D_b
          - Exact c2 pairing int_Sigma c2(TY4)
          - Exact adjunction self-intersection Sigma^2_{Y4} = int_{X5} F1 F2 F3 [(F1 F2 + F1 F3 + F2 F3) - P(F1+F2+F3) + P^2]
          - Exact Wu parity check (Sigma^2 - c2 . Sigma) % 2 == 0
          - Exact vertical projection Pi_V(Sigma) and horizontal orthogonal norm Sigma_perp^2 = Sigma^2 - (Pi_V(Sigma))^2
          - Exact constraint pairings (D_a D_b, U D_a, E_i D_a)
        """
        P = self.P_div
        F_sum = self.add_divs((1, F1), (1, F2), (1, F3))
        # Normal bundle c2(N_{Sigma/Y4}) = F1 F2 + F1 F3 + F2 F3 - P (F1 + F2 + F3) + P^2
        self_int = (
            self.int_X5([F1, F2, F3, F1, F2])
            + self.int_X5([F1, F2, F3, F1, F3])
            + self.int_X5([F1, F2, F3, F2, F3])
            - self.int_X5([F1, F2, F3, P, F_sum])
            + self.int_X5([F1, F2, F3, P, P])
        )
        c2_pair = self.int_X5_c2_Y4([F1, F2, F3])
        assert self_int.denominator == 1 and c2_pair.denominator == 1, (
            f"Non-integer self_int={self_int} or c2_pair={c2_pair}"
        )
        wu_ok = (int(self_int) - int(c2_pair)) % 2 == 0

        # Vertical pairings on pivot basis
        p_vert = [
            self.int_X5([F1, F2, F3, {self.div_pairs[i][0]: Fr(1)}, {self.div_pairs[i][1]: Fr(1)}])
            for i in self.gram_pivs
        ]
        # Solve A_prod * pi_V = p_vert
        pi_v = solve_linear_exact([[Fr(x) for x in row] for row in self.vert_gram_int], p_vert)
        pi_v_sq = sum(pi_v[i] * p_vert[i] for i in range(self.h22_vert_rank))
        sigma_perp_sq = self_int - pi_v_sq

        # Also check c2_vert . pi_v vs direct c2_pair (MUST agree since c2 in H^{2,2}_vert!)
        c2_via_vert = sum(pi_v[i] * Fr(self.vert_c2_int[i]) for i in range(self.h22_vert_rank))
        assert c2_via_vert == c2_pair, f"c2 projection mismatch: {c2_via_vert} != {c2_pair}"

        # Constraint pairings (transversality & SU(5) Cartan)
        cartan_pairings = {
            f"e{k}.{bn}": self.int_X5([F1, F2, F3, {f"e{k}": Fr(1)}, {bn: Fr(1)}])
            for k in range(1, 5)
            for bn in self.base.basis
        }
        u_base_pairings = {
            f"u.{bn}": self.int_X5([F1, F2, F3, {"u": Fr(1)}, {bn: Fr(1)}])
            for bn in self.base.basis
        }
        base_base_pairings = {
            f"{self.base.basis[i]}.{self.base.basis[j]}": self.int_X5(
                [F1, F2, F3, {self.base.basis[i]: Fr(1)}, {self.base.basis[j]: Fr(1)}]
            )
            for i in range(self.h)
            for j in range(i, self.h)
        }

        return {
            "self_intersection": int(self_int),
            "c2_pairing": int(c2_pair),
            "wu_parity_ok": wu_ok,
            "p_vert": [int(x) for x in p_vert],
            "pi_v_coords": pi_v,
            "pi_v_sq": pi_v_sq,
            "sigma_perp_sq": sigma_perp_sq,
            "is_strictly_nonvertical": (sigma_perp_sq != 0),
            "cartan_pairings": cartan_pairings,
            "u_base_pairings": u_base_pairings,
            "base_base_pairings": base_base_pairings,
        }


if __name__ == "__main__":
    print("Section classes (aK, aL, aS):", SECTION_CLASSES_KLS)
    univ = compute_universal_tau41_polys()
    print(f"Universal tau41 polys: mismatches={univ.y4_vs_x5_mismatches}, held_out={univ.held_out_checks_passed}")
    for base in build_target_bases_B0_B5_B6_B7():
        ctx = FourfoldIntersectionContext(base, univ)
        factors, _, _ = smith_normal_form_int(ctx.vert_gram_int)
        det_val = math.prod(factors)
        print(f"\n=== {base.base_id} ===")
        print(f"  chi_Y4={ctx.chi_Y4}, chi/24={ctx.chi_Y4/24}, c2_sq_hrr={ctx.c2_sq_hrr}, c2_sq_vert={ctx.c2_sq_vert_proj}")
        print(f"  h22_vert_rank={ctx.h22_vert_rank}, SNF factors={factors}")
        print(f"  |det(A_prod)|={det_val} = {prime_factorization(det_val)}")
        print("  Section classes in Pic(B):")
        for nm in ("b0", "b1", "b2", "c0", "c1", "c2", "c3", "c4"):
            print(f"    [{nm}] = {base.section_class_vec(nm)}")
