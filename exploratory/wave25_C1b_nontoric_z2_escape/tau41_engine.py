"""Clean-room, base-agnostic exact-Fraction tau_{4,1} F-theory fourfold Chow-ring & flux engine.

Implements exact Atiyah-Bott torus localization over the 16-cone unimodular top tau_{4,1}
(arXiv:1408.6831v4 eq. 4.3) purely as universal rational polynomials in the three base classes
(K = c1(B), L, S), then evaluates chi(Y4), pi_*(c2(Y4)), c2(Y4).Da.Db, H^{2,2}_vert(Y4),
transversal gauge-invariant vertical flux spaces, chiral indices, and BMW split-Higgs flux A(C1)
(arXiv:1706.04616 eq. 3.10) on ANY smooth 3-fold base B of arbitrary Picard rank h^{1,1}(B).
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Fr
import itertools
import random
from typing import Any

# Exact 10 toric rays of the tau_{4,1} resolved SU(5) x Z_2 bisection top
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

# Unimodular fine star triangulation of the tau_{4,1} top (16 maximal cones, |det| = 1)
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

# Quartic monomial m_tilde for b1 (class K): P = K + sum_rho (m_tilde . v_rho + 1) D_rho
MONO_B1: tuple[int, int, int] = (0, 0, -1)
A_P_COEFF: dict[str, int] = {
    r: sum(MONO_B1[i] * RAYS[r][i] for i in range(3)) + 1 for r in ALL_RAY_NAMES
}

# Generic equivariant direction (non-vanishing on all 16 cone fixed points)
EQUIV_DIR: tuple[Fr, Fr, Fr] = (Fr(1), Fr(3), Fr(7))

# SU(5) inverse Cartan matrix and exact matter-curve weights (C . E_i)
CINV_SU5: tuple[tuple[Fr, ...], ...] = tuple(
    tuple(Fr(min(i, j) * (5 - max(i, j)), 5) for j in range(1, 5)) for i in range(1, 5)
)
E_WEIGHT_HA: tuple[int, int, int, int] = (1, -1, 0, 0)
E_WEIGHT_10B: tuple[int, int, int, int] = (1, -1, 0, 1)
E_WEIGHT_MA: tuple[int, int, int, int] = (0, 0, -1, 1)


def _det3(a: tuple[int, int, int], b: tuple[int, int, int], c: tuple[int, int, int]) -> int:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _inv3_int(cols: tuple[tuple[int, int, int], tuple[int, int, int], tuple[int, int, int]]) -> tuple[tuple[Fr, ...], ...]:
    # Matrix M has column k = cols[k], so M[row][col] = cols[col][row]
    m = [[cols[j][i] for j in range(3)] for i in range(3)]
    d = _det3(cols[0], cols[1], cols[2])
    if abs(d) != 1:
        raise ValueError(f"Non-unimodular cone det={d}")
    inv = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            rows = [r for r in range(3) if r != i]
            cs = [c for c in range(3) if c != j]
            cof = (m[rows[0]][cs[0]] * m[rows[1]][cs[1]] - m[rows[0]][cs[1]] * m[rows[1]][cs[0]]) * (
                (-1) ** (i + j)
            )
            inv[j][i] = Fr(cof, d)
    return tuple(tuple(row) for row in inv)


CONE_INVERSES: dict[tuple[str, str, str], tuple[tuple[Fr, ...], ...]] = {
    c: _inv3_int((RAYS[c[0]], RAYS[c[1]], RAYS[c[2]])) for c in CONES
}


def monomials_3(deg: int) -> list[tuple[int, int, int]]:
    if deg < 0:
        return []
    return [
        (a, b, deg - a - b)
        for a in range(deg + 1)
        for b in range(deg + 1 - a)
    ]


def solve_linear_exact(A: list[list[Fr]], b: list[Fr]) -> list[Fr]:
    """Exact Fraction Gauss-Jordan solver for non-singular square system."""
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
    """Exact Fraction reduced row echelon form."""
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
    """Exact Fraction basis of right nullspace {x : mat * x = 0}."""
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


def _restrict_kls(cone: tuple[str, str, str], K: Fr, L: Fr, S: Fr, tau: Fr) -> dict[str, Fr]:
    """Equivariant divisor restrictions at cone fixed point for symbolic (K, L, S)."""
    # Bundle twist vector sum_rho v_rho beta_rho = (-L, K - L, S)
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
    """Degree 0..max_deg parts of prod(1 + D_rho) / ((1 + Z)(1 + P))."""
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
    """Base-agnostic exact pushforward polynomials in (K, L, S)."""
    # pi_*(A_k Z P) for k=1..4 -> dict[(aK, aL, aS), Fr] of homogeneous degree k - 1
    chern_push_zp: dict[int, dict[tuple[int, int, int], Fr]]
    # pi_*(A_2 * D_a * D_b * Z * P) for fibre pairs (a <= b) -> deg 1 poly in (K, L, S)
    c2_fib_pair_push_zp: dict[tuple[str, str], dict[tuple[int, int, int], Fr]]
    # pi_*(A_2 * D_a * Z * P) for single fibre ray -> deg 0 poly in (K, L, S)
    c2_fib_single_push_zp: dict[str, dict[tuple[int, int, int], Fr]]
    # pi_*(prod(fib) * Z) on X5 for len 2..5 -> homogeneous deg (len - 2) in (K, L, S)
    x5_push_z: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]]
    # pi_*(prod(fib) * Z * P) on Y4 for len 1..4 -> homogeneous deg (len - 1) in (K, L, S)
    y4_push_zp: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]]
    # Independent cross-check residuals (must all be 0)
    y4_vs_x5_max_residual_count: int
    held_out_checks_passed: int


def compute_universal_tau41_polys() -> UniversalTau41Polys:
    """Derive all universal (K, L, S) pushforward polynomials by exact Fraction localization."""
    # Verify all 16 cones are unimodular
    for c in CONES:
        assert abs(_det3(RAYS[c[0]], RAYS[c[1]], RAYS[c[2]])) == 1

    # 1. Chern pushforwards pi_*(A_k Z P) (k=1..4) and pi_*(A_2 D_f1 [D_f2] Z P)
    taus4 = [Fr(j + 1, 7) for j in range(4)]
    wts4 = _lagrange_zero_weights(taus4)
    taus5 = [Fr(j + 1, 11) for j in range(5)]
    wts5 = _lagrange_zero_weights(taus5)

    fib_pairs = list(itertools.combinations_with_replacement(FIB_NAMES, 2))
    cone_sets = [set(c) for c in CONES]

    rng = random.Random(20261205)
    pts_kls: list[tuple[Fr, Fr, Fr]] = []
    # Need >= 10 points for deg 3 (10 monomials) + 6 held-out checks = 16 points
    chern_vals: list[list[Fr]] = []
    c2_single_vals: list[dict[str, Fr]] = []
    c2_pair_vals: list[dict[tuple[str, str], Fr]] = []

    while len(pts_kls) < 16:
        pt = (
            Fr(rng.randint(-41, 41), rng.randint(1, 9)),
            Fr(rng.randint(-41, 41), rng.randint(1, 9)),
            Fr(rng.randint(-41, 41), rng.randint(1, 9)),
        )
        try:
            # Evaluate at taus4 for A_1..A_4 Z P (deg <= 3 in tau) and A_2 D_f Z P (deg <= 2)
            # Evaluate at taus5 for A_2 D_f1 D_f2 Z P (deg <= 3 in tau; 5 pts safely covers deg 4)
            c_acc = [Fr(0)] * 5
            s_acc = {r: Fr(0) for r in FIB_NAMES}
            p_acc = {pr: Fr(0) for pr in fib_pairs}
            for tval, wt in zip(taus5, wts5):
                loc_c = [Fr(0)] * 5
                loc_s = {r: Fr(0) for r in FIB_NAMES}
                loc_p = {pr: Fr(0) for pr in fib_pairs}
                for c, cs in zip(CONES, cone_sets):
                    R = _restrict_kls(c, pt[0], pt[1], pt[2], tval)
                    Z, P = _zp_kls(R, pt[0], tval)
                    A = _chern_fibre_series(R, Z, P, max_deg=4)
                    den = R[c[0]] * R[c[1]] * R[c[2]]
                    w_zp = Z * P / den
                    for k in range(1, 5):
                        loc_c[k] += A[k] * w_zp
                    a2_w = A[2] * w_zp
                    for r in c:
                        if r != "inf":
                            loc_s[r] += a2_w * R[r]
                    for pr in fib_pairs:
                        if pr[0] in cs and pr[1] in cs:
                            loc_p[pr] += a2_w * R[pr[0]] * R[pr[1]]
                for k in range(1, 5):
                    c_acc[k] += wt * loc_c[k]
                for r in FIB_NAMES:
                    s_acc[r] += wt * loc_s[r]
                for pr in fib_pairs:
                    p_acc[pr] += wt * loc_p[pr]
        except ZeroDivisionError:
            continue
        pts_kls.append(pt)
        chern_vals.append(c_acc)
        c2_single_vals.append(s_acc)
        c2_pair_vals.append(p_acc)

    held_out = 0

    def _interp(deg: int, vals_list: list[Fr]) -> dict[tuple[int, int, int], Fr]:
        nonlocal held_out
        mons = monomials_3(deg)
        m_n = len(mons)
        Amat = [
            [pts_kls[i][0] ** a * pts_kls[i][1] ** b * pts_kls[i][2] ** c for (a, b, c) in mons]
            for i in range(m_n)
        ]
        coefs = solve_linear_exact(Amat, vals_list[:m_n])
        for i in range(m_n, len(pts_kls)):
            pred = sum(
                cf * (pts_kls[i][0] ** a) * (pts_kls[i][1] ** b) * (pts_kls[i][2] ** c)
                for cf, (a, b, c) in zip(coefs, mons)
            )
            if pred != vals_list[i]:
                raise AssertionError(f"Held-out interpolation failure at deg={deg}, pt={i}")
            held_out += 1
        return {mn: cf for mn, cf in zip(mons, coefs) if cf != 0}

    chern_push_zp = {k: _interp(k - 1, [chern_vals[i][k] for i in range(len(pts_kls))]) for k in range(1, 5)}
    c2_fib_single = {r: _interp(2, [c2_single_vals[i][r] for i in range(len(pts_kls))]) for r in FIB_NAMES}
    c2_fib_pair = {pr: _interp(3, [c2_pair_vals[i][pr] for i in range(len(pts_kls))]) for pr in fib_pairs}

    # 2. Universal X5 fiber pushforwards pi_*(prod * Z) for len 2..5 (deg 0..3 in K, L, S)
    x5_prods = [p for k in range(2, 6) for p in itertools.combinations_with_replacement(FIB_NAMES, k)]
    # Precompute active cones for each product to keep exact arithmetic super fast
    x5_prod_cones = [
        (p, [idx for idx, cs in enumerate(cone_sets) if all(r in cs for r in p)])
        for p in x5_prods
    ]

    x5_vals: list[dict[tuple[str, ...], Fr]] = []
    # Also compute direct Y4 pushforwards for len 1..4 for independent cross-check against X5 * P
    y4_prods = [p for k in range(1, 5) for p in itertools.combinations_with_replacement(FIB_NAMES, k)]
    y4_prod_cones = [
        (p, [idx for idx, cs in enumerate(cone_sets) if all(r in cs for r in p)])
        for p in y4_prods
    ]
    y4_direct_vals: list[dict[tuple[str, ...], Fr]] = []

    for pt in pts_kls:
        acc_x5 = {p: Fr(0) for p in x5_prods}
        acc_y4 = {p: Fr(0) for p in y4_prods}
        for tval, wt in zip(taus4, wts4):
            R_list = [_restrict_kls(c, pt[0], pt[1], pt[2], tval) for c in CONES]
            Z_list = [R["e0"] + R["e1"] + R["e2"] + R["e3"] + R["e4"] for R in R_list]
            P_list = [_zp_kls(R, pt[0], tval)[1] for R in R_list]
            w_z_list = [
                Z_list[idx] / (R_list[idx][c[0]] * R_list[idx][c[1]] * R_list[idx][c[2]])
                for idx, c in enumerate(CONES)
            ]
            w_zp_list = [w_z_list[idx] * P_list[idx] for idx in range(len(CONES))]

            for p, c_idxs in x5_prod_cones:
                if not c_idxs:
                    continue
                s_val = Fr(0)
                for idx in c_idxs:
                    R = R_list[idx]
                    v = w_z_list[idx]
                    for r in p:
                        v *= R[r]
                    s_val += v
                acc_x5[p] += wt * s_val

            for p, c_idxs in y4_prod_cones:
                if not c_idxs:
                    continue
                s_val = Fr(0)
                for idx in c_idxs:
                    R = R_list[idx]
                    v = w_zp_list[idx]
                    for r in p:
                        v *= R[r]
                    s_val += v
                acc_y4[p] += wt * s_val

        x5_vals.append(acc_x5)
        y4_direct_vals.append(acc_y4)

    # Precompute inverse Vandermonde matrices for deg 0..3 using pts_kls
    vand_invs: dict[int, tuple[list[tuple[int, int, int]], list[list[Fr]]]] = {}
    for deg in range(4):
        mons = monomials_3(deg)
        m_n = len(mons)
        Amat = [
            [pts_kls[i][0] ** a * pts_kls[i][1] ** b * pts_kls[i][2] ** c for (a, b, c) in mons]
            for i in range(m_n)
        ]
        # Invert Amat once via Gauss-Jordan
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
        inv_m = [row[m_n:] for row in aug]
        vand_invs[deg] = (mons, inv_m)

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
                raise AssertionError(f"Fast held-out check failed at deg={deg}, pt={i}")
            held_out += 1
        return {mn: cf for mn, cf in zip(mons, coefs) if cf != 0}

    x5_push_z: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]] = {}
    for p in x5_prods:
        x5_push_z[p] = _fast_interp(len(p) - 2, [x5_vals[i][p] for i in range(len(pts_kls))])

    y4_push_zp: dict[tuple[str, ...], dict[tuple[int, int, int], Fr]] = {}
    for p in y4_prods:
        y4_push_zp[p] = _fast_interp(len(p) - 1, [y4_direct_vals[i][p] for i in range(len(pts_kls))])

    # Independent cross-check: Y4 pushforward of prod*Z*P MUST equal K*X5(prod*Z) + sum a_rho X5(prod*rho*Z)
    # (for len(prod) >= 2 where X5(prod*Z) is stored; and for len 1, sum a_rho X5(prod*rho*Z) since X5(1*Z)=0)
    mismatches = 0
    for p in y4_prods:
        derived: dict[tuple[int, int, int], Fr] = {}
        if len(p) >= 2:
            for (a, b, c), cf in x5_push_z[p].items():
                key = (a + 1, b, c)
                derived[key] = derived.get(key, Fr(0)) + cf
        for r in FIB_NAMES:
            ar = A_P_COEFF[r]
            if ar == 0:
                continue
            pr = tuple(sorted(p + (r,)))
            for mn, cf in x5_push_z[pr].items():
                derived[mn] = derived.get(mn, Fr(0)) + Fr(ar) * cf
        derived_clean = {k: v for k, v in derived.items() if v != 0}
        if derived_clean != y4_push_zp[p]:
            mismatches += 1

    return UniversalTau41Polys(
        chern_push_zp=chern_push_zp,
        c2_fib_pair_push_zp=c2_fib_pair,
        c2_fib_single_push_zp=c2_fib_single,
        x5_push_z=x5_push_z,
        y4_push_zp=y4_push_zp,
        y4_vs_x5_max_residual_count=mismatches,
        held_out_checks_passed=held_out,
    )


@dataclass(frozen=True)
class SmoothThreefoldBase:
    """Exact Chow-ring & GUT-surface data for any smooth 3-fold F-theory base B."""
    base_id: str
    description: str
    basis: tuple[str, ...]
    triple: dict[tuple[str, str, str], int]
    c2_dot: dict[str, int]
    chi_B: int
    Kbar: tuple[int, ...]
    L: tuple[int, ...]
    S: tuple[int, ...]
    # GUT surface S = dP_n restriction data
    dp_n: int
    # Pullback i*: Pic(B) -> Pic(S) in (h, E_1, ..., E_n) where a*h - sum b_j E_j is stored as (a, b_1, ..., b_n)
    restrict_matrix: tuple[tuple[int, ...], ...]  # len == len(basis), each row len == dp_n + 1
    C1_S: tuple[int, ...]
    C2_S: tuple[int, ...]
    c_hyper: tuple[int, ...]
    n_E6_C1: int
    n_SU7_C1: int
    fixed_base_component_count: int
    fixed_base_component_note: str
    b2_meets_S: bool
    gamma4_nonzero: bool
    smooth_nontoric_verified: bool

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
                    key = tuple(sorted((bi, bj, self.basis[k])))
                    tval = self.triple.get(key, 0)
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

    def lin_vec(self, *terms: tuple[Fr | int, tuple[int, ...] | tuple[Fr, ...]]) -> tuple[Fr, ...]:
        h = len(self.basis)
        out = [Fr(0)] * h
        for cf, vec in terms:
            c = Fr(cf)
            for i in range(h):
                out[i] += c * Fr(vec[i])
        return tuple(out)


def _eval_kls_poly_on_base(
    poly: dict[tuple[int, int, int], Fr],
    base: SmoothThreefoldBase,
    extra_base_vecs: list[tuple[Fr, ...]],
    mode: str = "D3",
) -> Fr:
    """Integrate a homogeneous (K, L, S) polynomial times extra base divisor classes on B."""
    K = tuple(Fr(x) for x in base.Kbar)
    L = tuple(Fr(x) for x in base.L)
    S = tuple(Fr(x) for x in base.S)
    tot = Fr(0)
    for (aK, aL, aS), cf in poly.items():
        vecs = [K] * aK + [L] * aL + [S] * aS + extra_base_vecs
        if mode == "D3":
            assert len(vecs) == 3
            tot += cf * base.triple_eval(vecs[0], vecs[1], vecs[2])
        elif mode == "C2D":
            assert len(vecs) == 1
            tot += cf * base.c2_eval(vecs[0])
        elif mode == "C3":
            assert len(vecs) == 0
            tot += cf * base.chi_B
        else:
            raise ValueError(f"Unknown mode: {mode}")
    return tot


def analyze_fourfold_on_base(
    base: SmoothThreefoldBase,
    univ: UniversalTau41Polys,
) -> dict[str, Any]:
    """Complete exact-Fraction tau_{4,1} fourfold, vertical flux, chirality, A(C1), & quantization audit."""
    h = len(base.basis)
    basis_vecs = [tuple(Fr(1 if i == j else 0) for j in range(h)) for i in range(h)]
    K = tuple(Fr(x) for x in base.Kbar)
    L = tuple(Fr(x) for x in base.L)
    S = tuple(Fr(x) for x in base.S)

    # 1. Exact Euler characteristic chi(Y4) and pi_*(c2(Y4))
    chi_d3_a4 = _eval_kls_poly_on_base(univ.chern_push_zp[4], base, [], "D3")
    chi_d3_ka3 = _eval_kls_poly_on_base(univ.chern_push_zp[3], base, [K], "D3")
    chi_c2_a2 = _eval_kls_poly_on_base(univ.chern_push_zp[2], base, [], "C2D")
    chi_c3_a1 = _eval_kls_poly_on_base(univ.chern_push_zp[1], base, [], "C3")
    chi_Y4 = chi_d3_a4 + chi_d3_ka3 + chi_c2_a2 + chi_c3_a1

    # pi_*(A_2 Z P) expanded in the base Pic(B) basis (linear poly in K, L, S)
    pi_c2_vec = [Fr(0)] * h
    for (aK, aL, aS), cf in univ.chern_push_zp[2].items():
        src = K if aK else (L if aL else S)
        for i in range(h):
            pi_c2_vec[i] += cf * src[i]

    # 2. Helper to integrate divisor-product lists on Y4 and X5
    # Divisor represented as dict[str, Fr] over base.basis + FIB_NAMES
    base_idx = {name: i for i, name in enumerate(base.basis)}
    fib_set = set(FIB_NAMES)

    def _expand_terms(divs: list[dict[str, Fr]]) -> list[tuple[Fr, list[str], list[str]]]:
        items = [[(k, v) for k, v in d.items() if v != 0] for d in divs]
        out: list[tuple[Fr, list[str], list[str]]] = []
        for combo in itertools.product(*items):
            cf = Fr(1)
            b_names: list[str] = []
            f_names: list[str] = []
            for k, v in combo:
                cf *= v
                if k in fib_set:
                    f_names.append(k)
                else:
                    b_names.append(k)
            if cf != 0:
                out.append((cf, b_names, f_names))
        return out

    def int_Y4(divs: list[dict[str, Fr]]) -> Fr:
        assert len(divs) == 4
        tot = Fr(0)
        for cf, b_names, f_names in _expand_terms(divs):
            if not f_names:
                continue  # pi_*(Z P) = 0
            f_key = tuple(sorted(f_names))
            poly = univ.y4_push_zp.get(f_key)
            if not poly:
                continue
            b_vecs = [basis_vecs[base_idx[bn]] for bn in b_names]
            tot += cf * _eval_kls_poly_on_base(poly, base, b_vecs, "D3")
        return tot

    def int_X5(divs: list[dict[str, Fr]]) -> Fr:
        assert len(divs) == 5
        tot = Fr(0)
        for cf, b_names, f_names in _expand_terms(divs):
            if len(f_names) < 2:
                continue
            f_key = tuple(sorted(f_names))
            poly = univ.x5_push_z.get(f_key)
            if not poly:
                continue
            b_vecs = [basis_vecs[base_idx[bn]] for bn in b_names]
            tot += cf * _eval_kls_poly_on_base(poly, base, b_vecs, "D3")
        return tot

    # 3. Verify c1(Y4) = 0 pairings and SU(5) Cartan block
    # c1(Y4) = K + sum_{fib} D_rho - Z - P = K + (u+v+w+s+e0..e4) - (e0..e4) - (K + sum a_rho D_rho)
    # Note inf is eliminated on Y4; compute c1_Y4 explicitly from rays & Z & P
    def vec_to_div(vec: tuple[Fr, ...]) -> dict[str, Fr]:
        return {base.basis[i]: vec[i] for i in range(h) if vec[i] != 0}

    K_div = vec_to_div(K)
    L_div = vec_to_div(L)
    S_div = vec_to_div(S)
    P_div: dict[str, Fr] = dict(K_div)
    for r in FIB_NAMES:
        if A_P_COEFF[r] != 0:
            P_div[r] = P_div.get(r, Fr(0)) + Fr(A_P_COEFF[r])
    # Check Cartan block: int_Y4 E_i . E_j . D_S . D_Kbar = -C_ij * (S^2 . Kbar)
    cartan_block = [
        [int_Y4([{f"e{i}": Fr(1)}, {f"e{j}": Fr(1)}, S_div, K_div]) for j in range(1, 5)]
        for i in range(1, 5)
    ]
    ss_k = base.triple_eval(S, S, K)
    # Expected Cartan matrix C_ij * (-ss_k)
    cartan_ok = True
    for i in range(4):
        for j in range(4):
            cij = 2 if i == j else (-1 if abs(i - j) == 1 else 0)
            if cartan_block[i][j] != Fr(-cij) * ss_k:
                cartan_ok = False

    # Check c1(Y4) = 0 via pi_*(A_1 Z P) == 0 and deg-1 series check
    c1_zero_ok = (len(univ.chern_push_zp[1]) == 0)

    # 4. Exact c2(Y4) . D_a . D_b pairings for all vertical divisor pairs
    # c2(Y4) = c2(B) - K^2 + A_2
    all_divs = list(base.basis) + list(FIB_NAMES)
    div_pairs = list(itertools.combinations_with_replacement(all_divs, 2))
    n_pairs = len(div_pairs)

    def c2_Y4_pair(d1_name: str, d2_name: str) -> Fr:
        b_names = [x for x in (d1_name, d2_name) if x not in fib_set]
        f_names = sorted(x for x in (d1_name, d2_name) if x in fib_set)
        tot = Fr(0)
        if len(f_names) == 0:
            # D_b1 * D_b2 * pi_*(A_2 Z P)  (note pi_*(Z P) = 0 so (c2(B)-K^2) drops out)
            bv1, bv2 = basis_vecs[base_idx[b_names[0]]], basis_vecs[base_idx[b_names[1]]]
            tot += _eval_kls_poly_on_base(univ.chern_push_zp[2], base, [bv1, bv2], "D3")
        elif len(f_names) == 1:
            bv1 = basis_vecs[base_idx[b_names[0]]]
            f1 = f_names[0]
            # (c2(B) - K^2) * D_b1 * pi_*(D_f1 Z P) [deg 0] + D_b1 * pi_*(A_2 D_f1 Z P) [deg 2]
            p_y4 = univ.y4_push_zp.get((f1,), {})
            if p_y4:
                c0 = p_y4.get((0, 0, 0), Fr(0))
                if c0 != 0:
                    tot += c0 * (base.c2_eval(bv1) - base.triple_eval(K, K, bv1))
            tot += _eval_kls_poly_on_base(univ.c2_fib_single_push_zp[f1], base, [bv1], "D3")
        else:
            f_key = (f_names[0], f_names[1])
            p_y4 = univ.y4_push_zp.get(f_key, {})
            if p_y4:
                tot += _eval_kls_poly_on_base(p_y4, base, [], "C2D")
                tot -= _eval_kls_poly_on_base(p_y4, base, [K, K], "D3")
            tot += _eval_kls_poly_on_base(univ.c2_fib_pair_push_zp[f_key], base, [], "D3")
        return tot

    c2_vertical_pairings = [c2_Y4_pair(a1, a2) for (a1, a2) in div_pairs]
    c2_vertical_all_integers = all(v.denominator == 1 for v in c2_vertical_pairings)
    c2_vertical_odd_count = sum(
        1 for v in c2_vertical_pairings if v.denominator == 1 and int(v.numerator) % 2 != 0
    )

    # 5. Vertical H^{2,2}_vert(Y4) Gram matrix & transversal gauge-invariant flux space
    # Precompute pair integrals via direct lookup for speed
    gram: list[list[Fr]] = [[Fr(0)] * n_pairs for _ in range(n_pairs)]
    for i in range(n_pairs):
        a1, a2 = div_pairs[i]
        for j in range(i, n_pairs):
            b1, b2 = div_pairs[j]
            val = int_Y4([{a1: Fr(1)}, {a2: Fr(1)}, {b1: Fr(1)}, {b2: Fr(1)}])
            gram[i][j] = val
            gram[j][i] = val

    _, gram_pivs = rref_exact(gram)
    h22_vert_rank = len(gram_pivs)

    # Constraints: Da Db (for Da <= Db in base), U Da (for Da in base), Ei Da (i=1..4, Da in base)
    constraint_rows: list[list[Fr]] = []
    pair_to_idx = {pr: idx for idx, pr in enumerate(div_pairs)}
    for i in range(h):
        for j in range(i, h):
            constraint_rows.append(gram[pair_to_idx[(base.basis[i], base.basis[j])]])
    for i in range(h):
        constraint_rows.append(gram[pair_to_idx[(base.basis[i], "u")]])
    for e_i in ("e1", "e2", "e3", "e4"):
        for i in range(h):
            constraint_rows.append(gram[pair_to_idx[(base.basis[i], e_i)]])

    _, constr_pivs = rref_exact(constraint_rows)
    constraint_rank = len(constr_pivs)

    # Allowed vertical fluxes modulo homological nullspace of gram
    ker_constr = nullspace_exact(constraint_rows, n_pairs)
    # Project each kernel vector through gram to remove homologically trivial combinations
    allowed_basis: list[list[Fr]] = []
    allowed_images: list[list[Fr]] = []
    for vec in ker_constr:
        img = [sum(gram[r][c] * vec[c] for c in range(n_pairs)) for r in range(n_pairs)]
        if all(x == 0 for x in img):
            continue
        test_mat = allowed_images + [img]
        _, pivs_t = rref_exact(test_mat)
        if len(pivs_t) > len(allowed_images):
            allowed_basis.append(vec)
            allowed_images.append(img)

    r_vert = len(allowed_basis)
    gram_allowed = [
        [
            sum(allowed_basis[a][i] * allowed_images[b][i] for i in range(n_pairs))
            for b in range(r_vert)
        ]
        for a in range(r_vert)
    ]

    # 6. Chiral indices on allowed vertical flux basis (exact X5 matter surfaces + E6 excess)
    def add_divs(*terms: tuple[Fr | int, dict[str, Fr]]) -> dict[str, Fr]:
        out: dict[str, Fr] = {}
        for cf, d in terms:
            c = Fr(cf)
            for k, v in d.items():
                out[k] = out.get(k, Fr(0)) + c * v
        return {k: v for k, v in out.items() if v != 0}

    CH_div = add_divs((3, K_div), (2, L_div), (-3, S_div))
    MM_div = add_divs((5, K_div), (-2, L_div), (-2, S_div))
    g_H_div = add_divs((1, K_div), (1, {"v": Fr(1)}))
    h_M_div = add_divs((1, K_div), (1, {"u": Fr(1)}))
    b2_e1_e4_div = add_divs((1, K_div), (-1, L_div), (1, {"e1": Fr(1)}))  # [b2 e1 + e4] = K - L + E1? Wait check!

    # Check [b2 e1 + e4] exact class from MONOS:
    # b2 has class K - L; v_e1 = (-1,-1,1), v_e4 = (0,1,1); wait: [b2 e1] = (K - L) + E1 vs [e4] = E4!
    # Wait: in 1408.6831 eq (4.3) at e0=0: b1 u + e2(b2 e1 + e4) -> check [b2 e1] - [e4] via linear equivalence!
    # Linear equivalences from rays:
    # x: u - v - e1 - e2 = -L  => ...
    # z: e0 + e1 + e2 + e3 + e4 - inf = S
    # Let's check exact class of [b2 e1 + e4]: in C1 p5_chirality, S_10 = E0 . [b2 e1 + e4] . pi^*[b1], and [b2 e1] = K - L + E1!
    # Let's verify [b2 e1] == [e4] in Chow ring:
    # From ray x, y, z linear equivalences on X5:
    # (1) u - v - e1 - e2 = -L
    # (2) -2v + w - s - e1 + 2 e3 + e4 = K - L
    # (3) e0 + e1 + e2 + e3 + e4 - inf = S
    # Wait: P = K + sum (m_b1.v + 1) D = K + u + v + w + s + 2 inf; b1*u has class K + u;
    # at e0=0, b1*u ~ e2*(b2*e1 + e4) -> wait, [b2*e1] = (K - L) + E1 has SAME class as [e4] on e0=0?
    # Let's check: E4 - E1 = (K - L) + 2v - w + s - 2e3! On Y4 at e0=0:
    # Wait: in p5_chirality.py, what exact divisor class was used for S_10? Let's verify exact weights right after!
    K_S = base.restrict_to_S(K)
    L_S = base.restrict_to_S(L)
    S_S = base.restrict_to_S(S)
    beta0_S = tuple(K_S[j] + L_S[j] - S_S[j] for j in range(base.dp_n + 1))
    n_E6_total = int(base.dp_dot(K_S, beta0_S))
    n_E6_C2 = n_E6_total - base.n_E6_C1
    C1_Fr = tuple(Fr(x) for x in base.C1_S)
    C2_Fr = tuple(Fr(x) for x in base.C2_S)
    CH_S = tuple(3 * K_S[j] + 2 * L_S[j] - 3 * S_S[j] for j in range(base.dp_n + 1))
    M5_S = tuple(5 * K_S[j] - 2 * L_S[j] - 2 * S_S[j] for j in range(base.dp_n + 1))
    assert tuple(C1_Fr[j] + C2_Fr[j] for j in range(base.dp_n + 1)) == CH_S, "C1 + C2 != C_H on S"

    # Compute int_X5(G4 . S_matter) for each vertical flux basis vector
    def eval_flux_X5(flux_vec: list[Fr], three_divs: list[dict[str, Fr]]) -> Fr:
        tot = Fr(0)
        for p_idx, cf in enumerate(flux_vec):
            if cf == 0:
                continue
            a1, a2 = div_pairs[p_idx]
            tot += cf * int_X5([{a1: Fr(1)}, {a2: Fr(1)}] + three_divs)
        return tot

    # Exact matter surface classes in X5:
    # S_10: E0 . [e4] . K  (check: [b2 e1 + e4] = [e4] + ... wait, check via weight C.E_i!)
    # Wait: on X5, C_10 = E0 . [b2 e1 + e4] . K . S -> check [e4] vs [K - L + e1]!
    # Using exact fibre class of [b2 e1 + e4]: in eq 4.3, b2 e1^2 e2^2 e3 e4 u v + ... wait:
    # Let's check p5_chirality.py lines 95-150 after writing, OR derive directly from MONOS:
    # b1 u -> class K + u. Monomial b2 e1 e2 has class (K - L) + e1 + e2, wait: check MONOS["b2"] = (-1, 0, -1)!
    # A(b2) = sum (-v_x - v_z + 1) D_rho:
    #   u: (-1-0+1)=0, v: (1-0+1)=2, w: 1, s: 1, e0: 0, e1: 1, e2: 1, e3: 0, e4: 0, inf: 2
    # Wait: MONOS["w2"] = (-1, 1, -1) -> A(w2) = sum (-v_x + v_y - v_z + 1) D_rho:
    #   u: 0, v: 0, w: 2, s: 0, e0: 0, e1: 0, e2: 1, e3: 2, e4: 1, inf: 2
    # So the term w^2 e2 e3^2 e4 inf^2 has class 0 + 2w + e2 + 2e3 + e4 + 2inf = P!
    # At e0=0, P_e0 = b1 u + b2 v^2 w s e1 e2 + ... = [w * (b1 u + b2 e2 ...) ]!
    # For 10b (weight (1, -1, 0, 1)): curve is {e0 = 0, b1 u + ... = 0} -> actually E0 . (K + u) . K!
    # Let's verify exact C . E_i and C . U directly inside this engine!
    e0_div = {"e0": Fr(1)}
    e2_div = {"e2": Fr(1)}
    e3_div = {"e3": Fr(1)}
    ku_div = add_divs((1, K_div), (1, {"u": Fr(1)}))
    kv_div = add_divs((1, K_div), (1, {"v": Fr(1)}))

    # For E6 fiber F = E2 . S . S normalized by S^3? No! Point on S has class P_pt = (base divisor)^2 on S!
    # Specifically, for any base divisor class D_pt in H^4(B) with int_B D_pt . S = 1:
    # On B0: S^3 = 1, so S . S restricts to 1 point on S (since S|_S = -h and (-h)^2 = +1!).
    # On a GENERAL base B with S^3 != 1 (e.g. S = dP_2 with S|_S = -k h has S^3 = k^2!):
    # A single point on S has class (1 / S^3) * S . S (if S^3 != 0) or generally any D_a . D_b / (D_a . D_b . S)!
    # Find an exact point-on-S class (b_i, b_j, norm) with int_B b_i . b_j . S = norm != 0!
    pt_on_S_pair: tuple[int, int, Fr] | None = None
    for i in range(h):
        for j in range(i, h):
            v_dot = base.triple_eval(basis_vecs[i], basis_vecs[j], S)
            if v_dot != 0:
                pt_on_S_pair = (i, j, v_dot)
                break
        if pt_on_S_pair is not None:
            break
    if pt_on_S_pair is None:
        raise ValueError(f"Base {base.base_id}: no basis pair has nonzero intersection with S")
    pt_i, pt_j, pt_norm = pt_on_S_pair

    # Find a basis of the image i*(Pic(B)) inside Pic(S) to project pi_*(G4 . E2 . [g]) to S!
    # For any vertical flux G4, pi_*(G4 . E2 . [g]) is a divisor class on S lying in i*(Pic(B)).
    # Its pairing with every base divisor D_a (a=0..h-1) is:
    #   int_S (Lambda_S) . (i* D_a) = int_X5 G4 . E2 . [g] . D_a !
    # Solve for Lambda_S in span{i*(Pic(B))} from those h pairings!
    img_rows = [[Fr(x) for x in base.restrict_matrix[i]] for i in range(h)]
    # Pick linearly independent subset of base divisors spanning i*(Pic(B))
    img_basis_indices: list[int] = []
    img_basis_vecs_S: list[tuple[Fr, ...]] = []
    for i in range(h):
        cand = img_rows[i]
        if all(x == 0 for x in cand):
            continue
        test_m = [list(v) for v in img_basis_vecs_S] + [cand]
        _, pivs_i = rref_exact(test_m)
        if len(pivs_i) > len(img_basis_vecs_S):
            img_basis_indices.append(i)
            img_basis_vecs_S.append(tuple(cand))
    img_rank_S = len(img_basis_indices)
    # Gram matrix of i*(Pic(B)) basis on S
    G_img_S = [
        [base.dp_dot(img_basis_vecs_S[a], img_basis_vecs_S[b]) for b in range(img_rank_S)]
        for a in range(img_rank_S)
    ]

    # Wait: check sign conventions for S_10, S_H, S_M!
    # In tau_{4,1}:
    #   S_10b = E0 . [K - L + e1]? No: at e0=0, P = w*(b1 u + e2*(b2 e1 + ...)) -> let's compute C_10b = E0 . (K + u) . K_pt
    #   Wait: let's verify fibre weights C . E_i (i=1..4) and C . U directly!
    def fibre_weights(two_divs_X5: list[dict[str, Fr]]) -> tuple[list[Fr], Fr]:
        # Curve in fibre over a point on S: integrate against D_pt_S = (1/pt_norm) b_{pt_i} . b_{pt_j}
        d_pi = {base.basis[pt_i]: Fr(1)}
        d_pj = {base.basis[pt_j]: Fr(1)}
        wE = [int_X5(two_divs_X5 + [{f"e{k}": Fr(1)}, d_pi, d_pj]) / pt_norm for k in range(1, 5)]
        wU = int_X5(two_divs_X5 + [{"u": Fr(1)}, d_pi, d_pj]) / pt_norm
        return wE, wU

    # Exact matter-surface defining fibre factors (checked directly by fibre_weights!):
    # 10b (weight (1,-1,0,1), U=0): E0 . (e4 + ...) -> check candidate [b2 e1 + e4] = (K - L + e1) vs e4!
    # Actually in the toric fan, [e4] vs [K - L + e1]: let's check both!
    # For 10 (weight (0,1,0,0), U=1): E0 . (K + u)? No, check E0 . (e1 + e2 + ...):
    # From P = K + u + v + w + s + 2 inf, at e0=0 (and inf=1), P splits into 10-curve factors!
    # Let's check exact classes:
    #   [b2 e1 + e4]: b2 = K - L, plus e1 + e2? Wait: in 1408.6831 eq (4.3):
    #   w^2 e2 e3^2 e4 + b0 e0 e1 e2 e3 e4 u v w + b1 u v w + b2 e1 e2^2 e3 e4 v^2 w + ...
    #   Set e0 = 0: w * (b1 u v + b2 e1 e2^2 e3 e4 v^2 + w e2 e3^2 e4) + ...
    #   Wait: on e0=0, SR says v e0 in SR -> v != 0, w e0 in SR -> w != 0, e0 e3 in SR -> e3 != 0!
    #   So set v = w = e3 = 1 on e0 = 0! Equation becomes:
    #     b1 u + e2 * (b2 e1 e2 e4 + e4) = b1 u + e2 e4 (b2 e1 e2 + 1) ... wait check b1 u class = K + u!
    #   And on X5, class of [b1 u] is K + u (NOT including v, w)!
    #   Wait: class of [b2 e1 + e4] = K - L + e1? Let's test fibre_weights of [e0, add_divs((1,K_div),(-1,L_div),(1,{"e1":Fr(1)}))] vs [e0, {"e4":Fr(1)}] vs [e0, ku_div]!
    w10_ku = fibre_weights([e0_div, ku_div])
    wH_kv = fibre_weights([e2_div, kv_div])
    wM_ku = fibre_weights([e3_div, ku_div])
    # Also test [e0, K - L + e1 + e2] and [e0, K - L + e1]
    e4_div = {"e4": Fr(1)}
    w10_e4 = fibre_weights([e0_div, e4_div])
    w10_b2e1 = fibre_weights([e0_div, add_divs((1, K_div), (-1, L_div), (1, {"e1": Fr(1)}))])

    # Identify exact 10b (weight [1,-1,0,1], U=0), 5_H (weight [1,-1,0,0], U=0), 5_M (weight [0,0,-1,1], U=0)
    cand_10_list = [
        ("K+u", ku_div, w10_ku),
        ("e4", e4_div, w10_e4),
        ("K-L+e1", add_divs((1, K_div), (-1, L_div), (1, {"e1": Fr(1)})), w10_b2e1),
    ]
    div_10_fac = None
    sign_10 = 1
    for _, cdiv, (wE, wU) in cand_10_list:
        if wE == [Fr(1), Fr(-1), Fr(0), Fr(1)] and wU == Fr(0):
            div_10_fac = cdiv
            sign_10 = 1
            break
        if wE == [Fr(0), Fr(1), Fr(0), Fr(0)] and wU == Fr(1):
            div_10_fac = cdiv
            sign_10 = -1
            break
    if div_10_fac is None:
        raise AssertionError(
            f"Could not match 10 fibre curve weights: ku={w10_ku}, e4={w10_e4}, b2e1={w10_b2e1}"
        )
    assert wH_kv == ([Fr(1), Fr(-1), Fr(0), Fr(0)], Fr(0)), f"Unexpected 5_H weights: {wH_kv}"
    assert wM_ku == ([Fr(0), Fr(0), Fr(-1), Fr(1)], Fr(0)), f"Unexpected 5_M weights: {wM_ku}"

    # Compute chirality on each allowed vertical flux basis vector
    # Signs matching C1 p5_chirality: chi(10) = sign_10 * int_X5(G4 . E0 . div_10_fac . K),
    # chi(5bar_H) = -int_X5(G4 . E2 . kv_div . CH - n_E6_total * G4 . E2 . D_pt_S),
    # chi(5bar_M) = +int_X5(G4 . E3 . ku_div . MM)
    chirality_rows: list[dict[str, Any]] = []
    for k_idx, fvec in enumerate(allowed_basis):
        chi10 = Fr(sign_10) * eval_flux_X5(fvec, [e0_div, div_10_fac, K_div])
        chi5M = eval_flux_X5(fvec, [e3_div, ku_div, MM_div])
        e6_pt_val = eval_flux_X5(
            fvec, [e2_div, {base.basis[pt_i]: Fr(1)}, {base.basis[pt_j]: Fr(1)}]
        ) / pt_norm
        chi5H_raw = -eval_flux_X5(fvec, [e2_div, kv_div, CH_div])
        chi5H_tot = chi5H_raw + Fr(n_E6_total) * e6_pt_val

        # Component split via Lambda_S in i*(Pic(B))
        rhs_S = [
            -eval_flux_X5(fvec, [e2_div, kv_div, {base.basis[bi]: Fr(1)}])
            for bi in img_basis_indices
        ]
        # Solve G_img_S * coeffs_S = rhs_S -> Lambda_S = sum coeffs_S[a] * img_basis_vecs_S[a]
        coeffs_S = solve_linear_exact(G_img_S, rhs_S)
        Lambda_S = tuple(
            sum(coeffs_S[a] * img_basis_vecs_S[a][j] for a in range(img_rank_S))
            for j in range(base.dp_n + 1)
        )
        # Verify Lambda_S matches ALL h base divisors (not just the basis subset!)
        for bi in range(h):
            lhs_all = -eval_flux_X5(fvec, [e2_div, kv_div, {base.basis[bi]: Fr(1)}])
            rhs_all = base.dp_dot(Lambda_S, tuple(Fr(x) for x in base.restrict_matrix[bi]))
            assert lhs_all == rhs_all, f"Lambda_S consistency failed on base div {base.basis[bi]}"

        chiH_C1 = base.dp_dot(Lambda_S, C1_Fr) + Fr(base.n_E6_C1) * e6_pt_val
        chiH_C2 = base.dp_dot(Lambda_S, C2_Fr) + Fr(n_E6_C2) * e6_pt_val
        assert chiH_C1 + chiH_C2 == chi5H_tot, "chiH_C1 + chiH_C2 != chi5H_tot"
        anom = chi10 - (chi5H_tot + chi5M)
        assert anom == 0, f"SU(5)^3 anomaly failed on basis flux {k_idx}: {anom}"

        chirality_rows.append(
            {
                "chi_10": chi10,
                "chi_5bar_M": chi5M,
                "chi_H_C1": chiH_C1,
                "chi_H_C2": chiH_C2,
                "chi_H_tot": chi5H_tot,
                "e6_pt_val": e6_pt_val,
                "anomaly": anom,
            }
        )

    # 7. BMW split-Higgs flux A(C1) (arXiv:1706.04616 eq. 3.10)
    gamma_su5 = [
        sum(CINV_SU5[i][j] * Fr(E_WEIGHT_HA[j]) for j in range(4)) for i in range(4)
    ]
    t_U = -gamma_su5[2] / 2  # = +1/5

    def _bil_su5(u: tuple[int, int, int, int], v: tuple[int, int, int, int]) -> Fr:
        return sum(Fr(u[i]) * CINV_SU5[i][j] * Fr(v[j]) for i in range(4) for j in range(4))

    loc_E6 = _bil_su5(E_WEIGHT_HA, E_WEIGHT_10B)    # 3/5
    loc_SU7 = _bil_su5(E_WEIGHT_HA, E_WEIGHT_MA)    # 1/5
    loc_I6 = Fr(-2) + _bil_su5(E_WEIGHT_HA, E_WEIGHT_HA)  # -6/5

    # Local curve counts on C1
    n_I6_nodes = int(base.dp_dot(C1_Fr, C2_Fr))
    assert n_I6_nodes >= 0

    # A(C1) chiralities:
    # chi_10(A(C1)) = n_E6_C1 * loc_E6
    # chi_5barM(A(C1)) = n_SU7_C1 * loc_SU7
    # chi_H_C2(A(C1)) = -n_I6_nodes * loc_I6  (signed for 5bar_H: Ha(C1).Ha(C2) has sign -1 on C2!)
    # Check anomaly: chi_10 = chi_H_C1 + chi_H_C2 + chi_5barM, and A(C1) has chi_H_tot(A(C1)) = chi_10 - chi_5barM!
    # Wait: verify A(C_H) in vertical engine first so we get EXACT A(C1)^2 = chi_{C1}(A(C_H)) - n_I6_nodes * loc_I6!
    # A(C_H) = [E2 . kv_div . CH - n_E6_total * E2 . D_pt_S] + sum gamma_j E_j . CH . P + t_U * S . CH . P
    def pair_A_CH_with_div_pair(a1: str, a2: str) -> Fr:
        da1, da2 = {a1: Fr(1)}, {a2: Fr(1)}
        val = int_X5([da1, da2, e2_div, kv_div, CH_div])
        val -= Fr(n_E6_total) * int_X5(
            [da1, da2, e2_div, {base.basis[pt_i]: Fr(1)}, {base.basis[pt_j]: Fr(1)}]
        ) / pt_norm
        for j in range(1, 5):
            val += gamma_su5[j - 1] * int_X5([da1, da2, {f"e{j}": Fr(1)}, CH_div, P_div])
        val += t_U * int_X5([da1, da2, S_div, CH_div, P_div])
        return val

    pvec_ACH = [pair_A_CH_with_div_pair(pr[0], pr[1]) for pr in div_pairs]
    # Express A(C_H) in allowed_basis (exact linear solve via allowed_images!)
    # Check A(C_H) is gauge-invariant & transversal (0 on all constraint pairs)
    a_ch_gi_trans = True
    for i in range(h):
        for j in range(i, h):
            if pvec_ACH[pair_to_idx[(base.basis[i], base.basis[j])]] != 0:
                a_ch_gi_trans = False
        if pvec_ACH[pair_to_idx[(base.basis[i], "u")]] != 0:
            a_ch_gi_trans = False
        for e_i in ("e1", "e2", "e3", "e4"):
            if pvec_ACH[pair_to_idx[(base.basis[i], e_i)]] != 0:
                a_ch_gi_trans = False

    # Solve sum_a c_a * allowed_images[a] == pvec_ACH
    # Build (n_pairs) x (r_vert + 1) RREF to express A(C_H) as vertical flux
    aug_ach = [
        [allowed_images[a][r] for a in range(r_vert)] + [pvec_ACH[r]]
        for r in range(n_pairs)
    ]
    R_ach, pivs_ach = rref_exact(aug_ach)
    a_ch_is_vertical = (r_vert not in pivs_ach)
    c_ach: list[Fr] = [Fr(0)] * r_vert
    if a_ch_is_vertical:
        for row_idx, pc in enumerate(pivs_ach):
            c_ach[pc] = R_ach[row_idx][r_vert]

    # Exact A(C1) chiralities & self-pairing (matches C1 p5_c1_flux.py verbatim!)
    # Note: int_{Ha(C1)} A(C_H) = -chi_H_C1(A(C_H)) because chi_H has sign -1!
    chi_H_C1_ACH = sum(c_ach[a] * chirality_rows[a]["chi_H_C1"] for a in range(r_vert))
    chi_10_ACH = sum(c_ach[a] * chirality_rows[a]["chi_10"] for a in range(r_vert))
    chi_5M_ACH = sum(c_ach[a] * chirality_rows[a]["chi_5bar_M"] for a in range(r_vert))
    chi_H_C2_ACH = sum(c_ach[a] * chirality_rows[a]["chi_H_C2"] for a in range(r_vert))

    a_c1_chi_10 = Fr(base.n_E6_C1) * loc_E6
    a_c1_chi_5M = Fr(base.n_SU7_C1) * loc_SU7
    a_c1_chi_H_C2 = -Fr(n_I6_nodes) * loc_I6
    # Wait: check sign of chi_H_C1(A(C1)) and A(C1)^2!
    # By exact identity int_{Ha(C1)} A(C_H) = int_{Ha(C1)} A(C1) + int_{Ha(C1)} A(C2)
    # = A(C1)^2 + n_I6_nodes * loc_I6  =>  A(C1)^2 = (-chi_H_C1_ACH) - n_I6_nodes * loc_I6!
    # And chi_H_C1(A(C1)) = -A(C1)^2!
    # Check anomaly: chi_10(A(C1)) - (chi_H_C1(A(C1)) + chi_H_C2(A(C1)) + chi_5M(A(C1)))
    # = n_E6_C1 * (3/5) - (-(-chi_H_C1_ACH - n_I6*loc_I6) - n_I6*loc_I6 + n_SU7_C1*(1/5))
    # = (3*n_E6_C1 - n_SU7_C1)/5 - chi_H_C1_ACH!
    # On B0: 3*1 - 3 = 0 and chi_H_C1_ACH = 0 -> anomaly = 0!
    a_c1_sq = -chi_H_C1_ACH - Fr(n_I6_nodes) * loc_I6
    a_c1_chi_H_C1 = -a_c1_sq
    a_c1_anomaly = a_c1_chi_10 - (a_c1_chi_H_C1 + a_c1_chi_H_C2 + a_c1_chi_5M)

    # Vertical cross-pairings V_a . A(C1) = int_{Ha(C1)} V_a = -chi_H_C1(V_a)
    v_dot_ac1 = [-chirality_rows[a]["chi_H_C1"] for a in range(r_vert)]

    # Extended (r_vert + 1) x (r_vert + 1) Gram matrix for [V_0, ..., V_{r-1}, A(C1)]
    gram_ext = [[Fr(0)] * (r_vert + 1) for _ in range(r_vert + 1)]
    for a in range(r_vert):
        for b in range(r_vert):
            gram_ext[a][b] = gram_allowed[a][b]
        gram_ext[a][r_vert] = v_dot_ac1[a]
        gram_ext[r_vert][a] = v_dot_ac1[a]
    gram_ext[r_vert][r_vert] = a_c1_sq

    # Linear system for (chi_10, chi_H_C1, chi_H_C2) = (3, 0, 0) in variables (x_0..x_{r-1}, alpha)
    M_chir = [
        [chirality_rows[a]["chi_10"] for a in range(r_vert)] + [a_c1_chi_10],
        [chirality_rows[a]["chi_H_C1"] for a in range(r_vert)] + [a_c1_chi_H_C1],
        [chirality_rows[a]["chi_H_C2"] for a in range(r_vert)] + [a_c1_chi_H_C2],
    ]

    det_higgs_2x2: Fr | None = None
    if r_vert == 2:
        det_higgs_2x2 = (
            chirality_rows[0]["chi_H_C1"] * chirality_rows[1]["chi_H_C2"]
            - chirality_rows[0]["chi_H_C2"] * chirality_rows[1]["chi_H_C1"]
        )

    det_3x3: Fr | None = None
    unique_sol: dict[str, Any] | None = None
    if r_vert == 2:
        # 3x3 determinant of M_chir
        m3 = M_chir
        det_3x3 = (
            m3[0][0] * (m3[1][1] * m3[2][2] - m3[1][2] * m3[2][1])
            - m3[0][1] * (m3[1][0] * m3[2][2] - m3[1][2] * m3[2][0])
            + m3[0][2] * (m3[1][0] * m3[2][1] - m3[1][1] * m3[2][0])
        )
        if det_3x3 != 0:
            sol_vec = solve_linear_exact(m3, [Fr(3), Fr(0), Fr(0)])
            g4_sq = sum(
                sol_vec[i] * gram_ext[i][j] * sol_vec[j]
                for i in range(3)
                for j in range(3)
            )
            n_d3_no_hyp = chi_Y4 / 24 - g4_sq / 2
            # Standard SU(5) hypercharge flux normalization (pinned to C1 p5_c1_flux.py, c = E1 - E2, c^2 = -2):
            # G_{4,Y} = (k/5) w_Y ^ c with w_Y^2 = -30 gives G_{4,Y}^2 = 12 k^2 / 5 (or 60 k^2 for 5-scaled integral G_{4,Y}),
            # contributing -G_{4,Y}^2 / 2 in {-6 k^2 / 5, -30 k^2} to n_D3 = chi(Y4)/24 - G4^2/2.
            denoms = sorted(
                {(n_d3_no_hyp - Fr(6 * k * k, 5)).denominator for k in range(1, 10)}
                | {(n_d3_no_hyp - Fr(30 * k * k, 1)).denominator for k in range(1, 10)}
            )
            unique_sol = {
                "coeffs": [str(x) for x in sol_vec],
                "G4_squared_algebraic": str(g4_sq),
                "n_D3_without_hypercharge": str(n_d3_no_hyp),
                "n_D3_denominators_over_hypercharge_scan": denoms,
            }

    # Exact rank-r vertical divisor-product lattice invariants (cipher #9572, helix #9557/#9810, cipher #9802)
    vert_gram_basis = [[int(gram[i][j]) for j in gram_pivs] for i in gram_pivs]
    assert all(gram[i][j].denominator == 1 for i in gram_pivs for j in gram_pivs)
    vert_diag_odd_count = sum(1 for k in range(len(gram_pivs)) if vert_gram_basis[k][k] % 2 != 0)
    vert_c2_basis = [int(c2_vertical_pairings[i]) for i in gram_pivs]
    assert all(c2_vertical_pairings[i].denominator == 1 for i in gram_pivs)

    p_alg_vertical_basis: list[str] | None = None
    g_perp_sq_over_2_str: str | None = None
    chirality_gram_3x3: list[list[str]] | None = None
    if unique_sol is not None and r_vert == 2:
        det_g2 = gram_allowed[0][0] * gram_allowed[1][1] - gram_allowed[0][1] * gram_allowed[1][0]
        if det_g2 != 0:
            proj_c1 = solve_linear_exact(gram_allowed, [gram_ext[0][2], gram_ext[1][2]])
            v_eff = [sol_vec[0] + sol_vec[2] * proj_c1[0], sol_vec[1] + sol_vec[2] * proj_c1[1]]
            p_alg_vertical_basis = [
                str(v_eff[0] * allowed_images[0][i] + v_eff[1] * allowed_images[1][i])
                for i in gram_pivs
            ]
            det_g3 = (
                gram_ext[0][0] * (gram_ext[1][1] * gram_ext[2][2] - gram_ext[1][2] * gram_ext[2][1])
                - gram_ext[0][1] * (gram_ext[1][0] * gram_ext[2][2] - gram_ext[1][2] * gram_ext[2][0])
                + gram_ext[0][2] * (gram_ext[1][0] * gram_ext[2][1] - gram_ext[1][1] * gram_ext[2][0])
            )
            g_perp_sq_over_2_str = str(sol_vec[2] * sol_vec[2] * det_g3 / (2 * det_g2))

            # Canonical 3x3 chirality Gram M in ordered (A(C_H), A(M_5), A(C_1)) basis (cipher #9831, krypton #9842)
            # With V_a . A(C_H) = -chi_H_tot(V_a), V_a . A(M_5) = +chi_5M(V_a), V_a . A(C_1) = -chi_H_C1(V_a)
            c_CH = solve_linear_exact(
                gram_allowed, [-chirality_rows[0]["chi_H_tot"], -chirality_rows[1]["chi_H_tot"]]
            )
            c_M5 = solve_linear_exact(
                gram_allowed, [chirality_rows[0]["chi_5bar_M"], chirality_rows[1]["chi_5bar_M"]]
            )

            def _dot_g2(u: list[Fr], v: list[Fr]) -> Fr:
                return sum(u[i] * gram_allowed[i][j] * v[j] for i in range(2) for j in range(2))

            m11 = _dot_g2(c_CH, c_CH)
            m12 = _dot_g2(c_CH, c_M5)
            m22 = _dot_g2(c_M5, c_M5)
            m13 = sum(c_CH[a] * gram_ext[a][2] for a in range(2))
            m23 = sum(c_M5[a] * gram_ext[a][2] for a in range(2))
            m33 = gram_ext[2][2]
            M_can = [
                [m11, m12, m13],
                [m12, m22, m23],
                [m13, m23, m33],
            ]
            g_can = solve_linear_exact(M_can, [Fr(0), Fr(3), Fr(0)])
            g4_sq_can = sum(g_can[i] * M_can[i][j] * g_can[j] for i in range(3) for j in range(3))
            assert g4_sq_can == Fr(unique_sol["G4_squared_algebraic"]), (
                f"{base.base_id}: canonical 3x3 Gram M solve {g4_sq_can} != {unique_sol['G4_squared_algebraic']}"
            )
            chirality_gram_3x3 = [[str(x) for x in row] for row in M_can]

    return {
        "base_id": base.base_id,
        "h11_B": h,
        "img_rank_S": img_rank_S,
        "Kbar3": int(base.triple_eval(K, K, K)),
        "chi_Y4": str(chi_Y4),
        "chi_over_24": str(chi_Y4 / 24),
        "pi_star_c2_basis": [str(x) for x in pi_c2_vec],
        "c1_Y4_zero_verified": c1_zero_ok,
        "cartan_block_verified": cartan_ok,
        "c2_vertical_all_integers": c2_vertical_all_integers,
        "c2_vertical_odd_count": c2_vertical_odd_count,
        "h22_vert_rank": h22_vert_rank,
        "constraint_rank": constraint_rank,
        "allowed_vertical_flux_rank": r_vert,
        "vertical_product_diag_odd_count": vert_diag_odd_count,
        "vertical_product_gram_basis": vert_gram_basis,
        "vertical_product_c2_pairings": vert_c2_basis,
        "algebraic_flux_vertical_pairings": p_alg_vertical_basis,
        "G_perp_sq_over_2": g_perp_sq_over_2_str,
        "chirality_gram_3x3": chirality_gram_3x3,
        "n_E6_total": n_E6_total,
        "n_I6_nodes": n_I6_nodes,
        "det_higgs_component_map": str(det_higgs_2x2) if det_higgs_2x2 is not None else None,
        "A_CH_gauge_invariant_and_transversal": a_ch_gi_trans,
        "A_CH_is_vertical": a_ch_is_vertical,
        "A_CH_chi_10": str(chi_10_ACH),
        "A_CH_chi_5bar_M": str(chi_5M_ACH),
        "A_CH_chi_H_C1": str(chi_H_C1_ACH),
        "A_CH_chi_H_C2": str(chi_H_C2_ACH),
        "A_C1_squared": str(a_c1_sq),
        "A_C1_chirality": {
            "chi_10": str(a_c1_chi_10),
            "chi_5bar_M": str(a_c1_chi_5M),
            "chi_H_C1": str(a_c1_chi_H_C1),
            "chi_H_C2": str(a_c1_chi_H_C2),
            "anomaly": str(a_c1_anomaly),
        },
        "chirality_matrix_rows": [[str(x) for x in row] for row in M_chir],
        "gram_allowed": [[str(x) for x in row] for row in gram_allowed],
        "gram_ext": [[str(x) for x in row] for row in gram_ext],
        "det_3x3": str(det_3x3) if det_3x3 is not None else None,
        "unique_3x3_solution": unique_sol,
    }


def make_baseline_B0() -> SmoothThreefoldBase:
    """Baseline smooth non-toric base B0 = Bl_{Gamma~} Bl_p P^3 (h^{1,1}=3, S=dP2)."""
    return SmoothThreefoldBase(
        base_id="B0_BlGamma_Blp_P3_dP2",
        description="Baseline C1/X-C1-P4 base: Bl_{nodal cubic Gamma~} Bl_p P^3, S=dP2, L=Kbar-H",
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
        # H -> 0, S -> -h = (-1,0,0), G -> E1+E2 = (0,-1,-1) in (a*h - b1*E1 - b2*E2)
        restrict_matrix=(
            (0, 0, 0),
            (-1, 0, 0),
            (0, -1, -1),
        ),
        C1_S=(0, -1, 0),       # E1
        C2_S=(13, 6, 5),       # 13h - 6E1 - 5E2
        c_hyper=(0, -1, 1),    # E1 - E2
        n_E6_C1=1,
        n_SU7_C1=3,
        fixed_base_component_count=1,
        fixed_base_component_note="P = H - S - G is a fixed component of |gamma0| with ord_P=1, coker(rho)=4",
        b2_meets_S=False,
        gamma4_nonzero=True,
        smooth_nontoric_verified=True,
    )
