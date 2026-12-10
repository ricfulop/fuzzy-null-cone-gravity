"""Pillar B5a: Exact rational R1 <-> R2 Gaunt truncation dictionary through L = 16."""
from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
import math
from pathlib import Path

import mpmath as mp
from sympy.physics.wigner import wigner_3j

from verdict import GATE, HERE, canonical, digest, parse, require

RESULTS = HERE / "results"
OUT = RESULTS / "pillar_b5a.json"


# ---------------------------------------------------------------------------
# Exact rational polynomial engine over Q[x] with sphere average <f> = (1/2) int_{-1}^1 f dx
# ---------------------------------------------------------------------------

def poly(coeffs) -> tuple[Fraction, ...]:
    vals = [Fraction(c) for c in coeffs]
    while len(vals) > 1 and vals[-1] == 0:
        vals.pop()
    return tuple(vals) or (Fraction(0),)


ZERO = poly([0])
ONE = poly([1])
X = poly([0, 1])
ONE_MINUS_X2 = poly([1, 0, -1])


def poly_add(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    n = max(len(a), len(b))
    return poly((a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n))


def poly_scale(a: tuple[Fraction, ...], c: Fraction) -> tuple[Fraction, ...]:
    if c == 0:
        return ZERO
    return poly(c * v for v in a)


def poly_sub(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return poly_add(a, poly_scale(b, Fraction(-1)))


@lru_cache(maxsize=None)
def poly_mul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if a == ZERO or b == ZERO:
        return ZERO
    vals = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x_i in enumerate(a):
        if x_i == 0:
            continue
        for j, y_j in enumerate(b):
            if y_j != 0:
                vals[i + j] += x_i * y_j
    return poly(vals)


@lru_cache(maxsize=None)
def poly_pow(a: tuple[Fraction, ...], n: int) -> tuple[Fraction, ...]:
    if n == 0:
        return ONE
    if n == 1:
        return a
    half = poly_pow(a, n // 2)
    sq = poly_mul(half, half)
    return sq if n % 2 == 0 else poly_mul(sq, a)


def poly_deriv(a: tuple[Fraction, ...], order: int = 1) -> tuple[Fraction, ...]:
    cur = a
    for _ in range(order):
        if len(cur) <= 1:
            return ZERO
        cur = poly(i * cur[i] for i in range(1, len(cur)))
    return cur


def sphere_avg(a: tuple[Fraction, ...]) -> Fraction:
    return sum((c / (i + 1) for i, c in enumerate(a) if i % 2 == 0), Fraction(0))


def inner(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> Fraction:
    return sphere_avg(poly_mul(a, b))


@lru_cache(maxsize=None)
def legendre(j: int) -> tuple[Fraction, ...]:
    if j == 0:
        return ONE
    if j == 1:
        return X
    return poly_scale(
        poly_sub(
            poly_scale(poly_mul(X, legendre(j - 1)), Fraction(2 * j - 1)),
            poly_scale(legendre(j - 2), Fraction(j - 1)),
        ),
        Fraction(1, j),
    )


@lru_cache(maxsize=None)
def assoc_legendre_even(j: int, s: int) -> tuple[Fraction, ...]:
    """Exact polynomial P_j^s(x) = (1 - x^2)^(s/2) d^s/dx^s P_j(x) for even spin s >= 0."""
    require(s >= 0 and s % 2 == 0, f"even spin required, got {s}")
    if j < s:
        return ZERO
    if s == 0:
        return legendre(j)
    return poly_mul(poly_pow(ONE_MINUS_X2, s // 2), poly_deriv(legendre(j), s))


@lru_cache(maxsize=None)
def spin_basis_norm_sq(j: int, s: int) -> Fraction:
    """Exact <P_j^s, P_j^s> = (j+s)! / ((j-s)! (2j+1))."""
    require(j >= s >= 0, f"invalid (j, s)={(j, s)}")
    return Fraction(math.factorial(j + s), math.factorial(j - s) * (2 * j + 1))


def project_spin(f: tuple[Fraction, ...], L: int, s: int = 0) -> tuple[Fraction, ...]:
    """Orthogonal L^2(S^2) projection onto spin-s harmonics of degree s <= j <= L."""
    res = ZERO
    for j in range(s, L + 1):
        bj = assoc_legendre_even(j, s)
        coeff = inner(f, bj) / spin_basis_norm_sq(j, s)
        if coeff != 0:
            res = poly_add(res, poly_scale(bj, coeff))
    return res


def spin_projected_norm_sq(f: tuple[Fraction, ...], L: int, s: int = 0, norm_scale_sq: Fraction = Fraction(1)) -> Fraction:
    """Exact ||P_L^(s)(f)||^2 * norm_scale_sq via Parseval sum over s <= j <= L."""
    total = Fraction(0)
    for j in range(s, L + 1):
        bj = assoc_legendre_even(j, s)
        ip = inner(f, bj)
        if ip != 0:
            total += (ip * ip) / spin_basis_norm_sq(j, s)
    return total * norm_scale_sq


def projected_power_scalar(u: tuple[Fraction, ...], n: int, L: int) -> tuple[Fraction, ...]:
    cur = ONE
    for _ in range(n):
        cur = project_spin(poly_mul(cur, u), L, s=0)
    return cur


def exact_sqrt_str(q: Fraction, dps: int = 50) -> tuple[float, str]:
    with mp.workdps(dps):
        val = mp.sqrt(mp.mpf(q.numerator) / mp.mpf(q.denominator))
        return float(val), mp.nstr(val, 30)


def pythagorean_record(full: Fraction, projected: Fraction) -> dict:
    missing = full - projected
    require(full > 0 and projected >= 0 and missing >= 0, f"invalid pythagorean values: {full}, {projected}")
    rel_sq = missing / full
    rel_norm_f, rel_norm_s = exact_sqrt_str(rel_sq)
    return {
        "full": str(full),
        "projected": str(projected),
        "missing": str(missing),
        "relative_missing_sq": str(rel_sq),
        "relative_missing_norm": rel_norm_f,
        "relative_missing_norm_digits": rel_norm_s,
    }


# ---------------------------------------------------------------------------
# Exact rational linear solver over Q (for R2 matrix inverse and Stieltjes Pade)
# ---------------------------------------------------------------------------

def solve_rational(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    n = len(b)
    M = [list(row) + [rhs] for row, rhs in zip(A, b, strict=True)]
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if M[r][col] != 0:
                pivot = r
                break
        require(pivot is not None, "singular rational matrix")
        if pivot != col:
            M[col], M[pivot] = M[pivot], M[col]
        piv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= piv
        for r in range(n):
            if r != col and M[r][col] != 0:
                factor = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= factor * M[col][j]
    return [M[i][n] for i in range(n)]


def pade_eval_stieltjes(m_num: int, m_den: int, z: Fraction) -> Fraction:
    """Exact [m_num / m_den] Pade approximant to F(z) = sum_{k>=0} (-1)^k mu_k z^k
    with Stieltjes moments mu_k = 4 / ((2k+3)(2k+5)).
    """
    deg = m_num + m_den
    c = [Fraction((-1) ** k * 4, (2 * k + 3) * (2 * k + 5)) for k in range(deg + 1)]
    # Solve sum_{j=1}^{m_den} q_j c_{m_num + i - j} = -c_{m_num + i} for i=1..m_den
    A = [[c[m_num + i - j] if (m_num + i - j) >= 0 else Fraction(0) for j in range(1, m_den + 1)] for i in range(1, m_den + 1)]
    rhs = [-c[m_num + i] for i in range(1, m_den + 1)]
    q_coeffs = [Fraction(1)] + solve_rational(A, rhs)
    p_coeffs = [
        sum(q_coeffs[j] * c[k - j] for j in range(min(k, m_den) + 1))
        for k in range(m_num + 1)
    ]
    num = sum(p_coeffs[k] * (z ** k) for k in range(m_num + 1))
    den = sum(q_coeffs[k] * (z ** k) for k in range(m_den + 1))
    return num / den


def einstein_r1_exact_mp(eps_frac: Fraction, dps: int = 60) -> mp.mpf:
    """Exact closed-form Paper I angular density (3/2) < |grad(1+eps P_2)|^2 / (1+eps P_2) >."""
    with mp.workdps(dps):
        e = mp.mpf(eps_frac.numerator) / mp.mpf(eps_frac.denominator)
        a = 1 - e / 2
        b = 3 * e / 2
        val = -1 / (3 * b) + (a + b) / (b ** 2) - a * (a + b) / (b ** 2 * mp.sqrt(a * b)) * mp.atan(mp.sqrt(b / a))
        return mp.mpf("1.5") * 9 * (e ** 2) * val


def einstein_r2_exact_rational(L: int, eps_frac: Fraction) -> Fraction:
    """Exact rational R2 comparator (3/2) eps^2 <P_L(|grad u|^2), (I + eps P_L M_u P_L)^{-1} 1>."""
    u = legendre(2)
    grad_sq = poly_mul(ONE_MINUS_X2, poly_pow(poly_deriv(u), 2))
    evens = list(range(0, L + 1, 2))
    n = len(evens)
    A = [[Fraction(1) if i == k else Fraction(0) for k in range(n)] for i in range(n)]
    g_vec = [inner(legendre(ji), grad_sq) for ji in evens]
    for i, ji in enumerate(evens):
        for k, jk in enumerate(evens):
            if abs(ji - jk) <= 2:
                m_ik = (2 * ji + 1) * inner(legendre(ji), poly_mul(u, legendre(jk)))
                A[i][k] += eps_frac * m_ik
    rhs = [Fraction(1)] + [Fraction(0)] * (n - 1)
    v = solve_rational(A, rhs)
    return Fraction(3, 2) * (eps_frac ** 2) * sum(v[i] * g_vec[i] for i in range(n))


def verify_wigner3j_spin2_quartic(ell: int, L: int, s0_row: dict, s4_row: dict) -> None:
    """Independent SymPy Wigner-3j cross-check of exact spin-2 quartic Gaunt channels."""
    s0_proj = Fraction(0)
    s0_full = Fraction(0)
    s4_proj = Fraction(0)
    s4_full = Fraction(0)
    pref = (2 * ell + 1) ** 2
    for J in range(0, 2 * ell + 1, 2):
        w000 = wigner_3j(ell, ell, J, 0, 0, 0)
        w000_sq = Fraction(int((w000 ** 2).p), int((w000 ** 2).q))
        w2m2 = wigner_3j(ell, ell, J, 2, -2, 0)
        w2m2_sq = Fraction(int((w2m2 ** 2).p), int((w2m2 ** 2).q))
        term0 = (2 * J + 1) * pref * w000_sq * w2m2_sq
        s0_full += term0
        if J <= L:
            s0_proj += term0
        if J >= 4:
            w22m4 = wigner_3j(ell, ell, J, 2, 2, -4)
            w22m4_sq = Fraction(int((w22m4 ** 2).p), int((w22m4 ** 2).q))
            term4 = (2 * J + 1) * pref * w000_sq * w22m4_sq
            s4_full += term4
            if J <= L:
                s4_proj += term4
    require(s0_full == s4_full == Fraction(s0_row["full"]), f"Wigner-3j full mismatch at ell={ell}")
    require(s0_proj == Fraction(s0_row["projected"]), f"Wigner-3j s0 proj mismatch at ell={ell}, L={L}")
    require(s4_proj == Fraction(s4_row["projected"]), f"Wigner-3j s4 proj mismatch at ell={ell}, L={L}")


def compute_b5a() -> dict:
    Ls = GATE["bandlimits"]

    # Sanity check orthogonality of scalar and spin-2/spin-4 bases through L=16
    for s in (0, 2, 4):
        for i in range(s, 17):
            for j in range(i, 17):
                ip = inner(assoc_legendre_even(i, s), assoc_legendre_even(j, s))
                expected = spin_basis_norm_sq(i, s) if i == j else Fraction(0)
                require(ip == expected, f"orthogonality failed for s={s}, i={i}, j={j}")

    # 1. Exact band-limit equivalence window across L in {2, 3, 4, 6, 8, 12, 16}
    window_rows = []
    for L in Ls:
        # Cubic exactness: <P_k, P_L(P_i P_j)> == <P_k, P_i P_j> for all 0 <= i,j,k <= L
        cubic_checked = 0
        cubic_mismatches = 0
        for i in range(L + 1):
            for j in range(i, L + 1):
                ij = poly_mul(legendre(i), legendre(j))
                p_ij = project_spin(ij, L, s=0)
                for k in range(L + 1):
                    cubic_checked += 1
                    if inner(p_ij, legendre(k)) != inner(ij, legendre(k)):
                        cubic_mismatches += 1
        require(cubic_mismatches == 0, f"cubic mismatch at L={L}")

        row: dict = {
            "L": L,
            "N": L + 1,
            "cubic_all_exact": True,
            "cubic_pairs_checked": cubic_checked,
            "cubic_mismatches": cubic_mismatches,
        }
        for order_key, half_p in (("quartic", 2), ("sextic", 3), ("octic", 4)):
            d_max = L // half_p
            # Verify Q_L(P_{i1} ... P_{i_{half_p}}) == 0 for ALL 0 <= i_a <= d_max
            # (sufficient and necessary for R1 == R2 on ALL half_p-products in span{0..d_max})
            checked = 0
            for idx_tuple in product(range(d_max + 1), repeat=half_p):
                if list(idx_tuple) != sorted(idx_tuple):
                    continue
                prod_poly = ONE
                for idx in idx_tuple:
                    prod_poly = poly_mul(prod_poly, legendre(idx))
                q_part = poly_sub(prod_poly, project_spin(prod_poly, L, s=0))
                require(q_part == ZERO, f"window exactness failed L={L} {order_key} {idx_tuple}")
                checked += 1
            entry: dict = {
                "max_exact_degree": d_max,
                "half_order": half_p,
                "basis_monomials_verified": checked,
                "window_exact_all": True,
            }
            if d_max + 1 <= L:
                d_fail = d_max + 1
                u_fail = legendre(d_fail)
                u_pow = poly_pow(u_fail, half_p)
                full_v = inner(u_pow, u_pow)
                proj_v = spin_projected_norm_sq(u_pow, L, s=0)
                miss_v = full_v - proj_v
                require(miss_v > 0, f"sharpness failed L={L} {order_key} d={d_fail}")
                entry["sharpness_first_failing_degree"] = d_fail
                entry["sharpness_missing_sq"] = str(miss_v)
                entry["sharpness_relative_missing_sq"] = str(miss_v / full_v)
            row[order_key] = entry
        window_rows.append(row)

    # 2. Exact rational counterexamples (L=2 quartic, L=4 sextic, L=6 octic for u = P_2)
    u2_mode = legendre(2)
    u2_sq = poly_pow(u2_mode, 2)
    u2_cu = poly_pow(u2_mode, 3)
    u2_qu = poly_pow(u2_mode, 4)

    # L=2 quartic
    l2_q_full = inner(u2_sq, u2_sq)
    l2_q_proj = spin_projected_norm_sq(u2_sq, 2, s=0)
    ce_l2_quartic = pythagorean_record(l2_q_full, l2_q_proj) | {"L": 2, "mode": "P_2"}

    # L=4 sextic (quartic agrees, sextic fails)
    require(spin_projected_norm_sq(u2_sq, 4, s=0) == l2_q_full, "L=4 quartic must agree for P_2")
    l4_s_full = inner(u2_cu, u2_cu)
    l4_s_proj = spin_projected_norm_sq(u2_cu, 4, s=0)
    l4_s_iter = sphere_avg(projected_power_scalar(u2_mode, 6, 4))
    require(l4_s_proj == l4_s_iter, "L=4 sextic balanced vs iterated must agree for P_2")
    ce_l4_sextic = pythagorean_record(l4_s_full, l4_s_proj) | {
        "L": 4,
        "mode": "P_2",
        "quartic_agrees": True,
        "iterated_binary_r2": str(l4_s_iter),
    }

    # L=6 octic (quartic and sextic agree, octic fails)
    require(spin_projected_norm_sq(u2_sq, 6, s=0) == l2_q_full, "L=6 quartic must agree for P_2")
    require(spin_projected_norm_sq(u2_cu, 6, s=0) == l4_s_full, "L=6 sextic must agree for P_2")
    l6_o_full = inner(u2_qu, u2_qu)
    l6_o_proj = spin_projected_norm_sq(u2_qu, 6, s=0)
    l6_o_iter = sphere_avg(projected_power_scalar(u2_mode, 8, 6))
    require(l6_o_proj == l6_o_iter, "L=6 octic balanced vs iterated must agree for P_2")
    ce_l6_octic = pythagorean_record(l6_o_full, l6_o_proj) | {
        "L": 6,
        "mode": "P_2",
        "quartic_agrees": True,
        "sextic_agrees": True,
        "iterated_binary_r2": str(l6_o_iter),
    }

    # 3. Scalar (s=0) boundary-mode (u = P_L) and fixed-P_2 residuals across L=2..16
    scalar_boundary = []
    scalar_fixed_p2 = []
    for L in Ls:
        u = legendre(L)
        row_b: dict = {"L": L, "N": L + 1, "mode_degree": L}
        for name, half_p in (("quartic", 2), ("sextic", 3), ("octic", 4)):
            up = poly_pow(u, half_p)
            full_v = inner(up, up)
            proj_v = spin_projected_norm_sq(up, L, s=0)
            iter_half = projected_power_scalar(u, half_p, L)
            iter_v = inner(iter_half, iter_half)
            rec = pythagorean_record(full_v, proj_v)
            rec["iterated_binary_r2"] = str(iter_v)
            rec["iterated_binary_missing"] = str(full_v - iter_v)
            rec["iterated_binary_rel_sq"] = str((full_v - iter_v) / full_v)
            row_b[name] = rec
        scalar_boundary.append(row_b)

        row_p2: dict = {"L": L, "N": L + 1, "mode_degree": 2}
        for name, half_p in (("quartic", 2), ("sextic", 3), ("octic", 4)):
            up = poly_pow(u2_mode, half_p)
            full_v = inner(up, up)
            proj_v = spin_projected_norm_sq(up, L, s=0)
            row_p2[name] = pythagorean_record(full_v, proj_v)
        scalar_fixed_p2.append(row_p2)

    # 4. Spin-2 (s=2) tensor-channel residuals across L=2..16 (boundary ell=L and fixed ell=2)
    spin2_boundary = []
    spin2_fixed_l2 = []
    for L in Ls:
        u_s2 = assoc_legendre_even(L, 2)
        c2_sq = Fraction(1) / spin_basis_norm_sq(L, 2)  # so <h_L^2> = 1
        u_s2_2 = poly_pow(u_s2, 2)
        u_s2_3 = poly_pow(u_s2, 3)
        u_s2_4 = poly_pow(u_s2, 4)

        full_q = inner(u_s2_2, u_s2_2) * (c2_sq ** 2)
        proj_q_s0 = spin_projected_norm_sq(u_s2_2, L, s=0, norm_scale_sq=c2_sq ** 2)
        proj_q_s4 = spin_projected_norm_sq(u_s2_2, L, s=4, norm_scale_sq=c2_sq ** 2)
        # Verify completeness of spin-4 expansion through 2L
        full_q_s4_check = spin_projected_norm_sq(u_s2_2, 2 * L, s=4, norm_scale_sq=c2_sq ** 2)
        require(full_q_s4_check == full_q, f"spin-4 completeness mismatch at L={L}")
        q_s0_rec = pythagorean_record(full_q, proj_q_s0)
        q_s4_rec = pythagorean_record(full_q, proj_q_s4)
        # Independent SymPy Wigner-3j cross-check for every L in {2,3,4,6,8,12,16}!
        verify_wigner3j_spin2_quartic(L, L, q_s0_rec, q_s4_rec)

        full_s = inner(u_s2_3, u_s2_3) * (c2_sq ** 3)
        proj_s_s2 = spin_projected_norm_sq(u_s2_3, L, s=2, norm_scale_sq=c2_sq ** 3)
        require(spin_projected_norm_sq(u_s2_3, 3 * L, s=2, norm_scale_sq=c2_sq ** 3) == full_s, f"spin-2 sextic completeness at L={L}")

        full_o = inner(u_s2_4, u_s2_4) * (c2_sq ** 4)
        proj_o_s0 = spin_projected_norm_sq(u_s2_4, L, s=0, norm_scale_sq=c2_sq ** 4)
        proj_o_s4 = spin_projected_norm_sq(u_s2_4, L, s=4, norm_scale_sq=c2_sq ** 4)
        proj_o_s8 = spin_projected_norm_sq(u_s2_4, L, s=8, norm_scale_sq=c2_sq ** 4)
        require(spin_projected_norm_sq(u_s2_4, 4 * L, s=8, norm_scale_sq=c2_sq ** 4) == full_o, f"spin-8 octic completeness at L={L}")

        crossing_defect_sq = Fraction(q_s4_rec["relative_missing_sq"]) - Fraction(q_s0_rec["relative_missing_sq"])
        spin2_boundary.append(
            {
                "L": L,
                "N": L + 1,
                "mode_degree": L,
                "wigner3j_verified": True,
                "quartic_s0_channel": q_s0_rec,
                "quartic_s4_channel": q_s4_rec,
                "quartic_crossing_asymmetry_s4_minus_s0": str(crossing_defect_sq),
                "sextic_s2_channel": pythagorean_record(full_s, proj_s_s2),
                "octic_s0_channel": pythagorean_record(full_o, proj_o_s0),
                "octic_s4_channel": pythagorean_record(full_o, proj_o_s4),
                "octic_s8_channel": pythagorean_record(full_o, proj_o_s8),
            }
        )

        # Fixed quadrupole spin-2 mode ell = 2 across L=2..16
        u_fix = assoc_legendre_even(2, 2)
        cf_sq = Fraction(1) / spin_basis_norm_sq(2, 2)
        uf2 = poly_pow(u_fix, 2)
        uf3 = poly_pow(u_fix, 3)
        uf4 = poly_pow(u_fix, 4)
        spin2_fixed_l2.append(
            {
                "L": L,
                "mode_degree": 2,
                "quartic_s0_channel": pythagorean_record(inner(uf2, uf2) * (cf_sq ** 2), spin_projected_norm_sq(uf2, L, s=0, norm_scale_sq=cf_sq ** 2)),
                "quartic_s4_channel": pythagorean_record(inner(uf2, uf2) * (cf_sq ** 2), spin_projected_norm_sq(uf2, L, s=4, norm_scale_sq=cf_sq ** 2)),
                "sextic_s2_channel": pythagorean_record(inner(uf3, uf3) * (cf_sq ** 3), spin_projected_norm_sq(uf3, L, s=2, norm_scale_sq=cf_sq ** 3)),
                "octic_s0_channel": pythagorean_record(inner(uf4, uf4) * (cf_sq ** 4), spin_projected_norm_sq(uf4, L, s=0, norm_scale_sq=cf_sq ** 4)),
            }
        )

    # 5. Paper I (1 + eps u) Einstein angular density: exact series + Stieltjes Pade bounds + R2(L) scan
    grad_sq = poly_mul(ONE_MINUS_X2, poly_pow(poly_deriv(u2_mode), 2))
    l2_series = []
    for n in range(2, 13):
        c_r1 = Fraction(3, 2) * ((-1) ** (n - 2)) * inner(grad_sq, poly_pow(u2_mode, n - 2))
        c_r2 = Fraction(3, 2) * ((-1) ** (n - 2)) * inner(project_spin(grad_sq, 2, s=0), projected_power_scalar(u2_mode, n - 2, 2))
        l2_series.append(
            {
                "order": n,
                "R1": str(c_r1),
                "R2": str(c_r2),
                "diff_R1_minus_R2": str(c_r1 - c_r2),
            }
        )

    eps_scan = []
    for eps_float in GATE["einstein_density_eps_grid"]:
        eps_frac = Fraction(str(eps_float))
        z = Fraction(3) * eps_frac / (Fraction(2) - eps_frac)
        prefactor = Fraction(27) * (eps_frac ** 2) / (Fraction(2) * (Fraction(2) - eps_frac))
        # Exact Stieltjes Pade [5/6](z) < F(z) < [6/6](z) -> rigorous exact rational bracket!
        pade_lo = prefactor * pade_eval_stieltjes(5, 6, z)
        pade_hi = prefactor * pade_eval_stieltjes(6, 6, z)
        exact_mp = einstein_r1_exact_mp(eps_frac, dps=60)
        with mp.workdps(60):
            lo_mp = mp.mpf(pade_lo.numerator) / mp.mpf(pade_lo.denominator)
            hi_mp = mp.mpf(pade_hi.numerator) / mp.mpf(pade_hi.denominator)
            require(lo_mp < exact_mp < hi_mp, f"Stieltjes Pade bracket failed at eps={eps_float}")
            bracket_rel = float((hi_mp - lo_mp) / exact_mp)
            r2_vals = {}
            r2_errs = {}
            r2_err_digits = {}
            for L in Ls:
                r2_q = einstein_r2_exact_rational(L, eps_frac)
                r2_mp = mp.mpf(r2_q.numerator) / mp.mpf(r2_q.denominator)
                rel_err = abs(exact_mp - r2_mp) / exact_mp
                r2_vals[str(L)] = str(r2_q)
                r2_errs[str(L)] = float(rel_err)
                r2_err_digits[str(L)] = mp.nstr(rel_err, 20)
            eps_scan.append(
                {
                    "eps": eps_float,
                    "eps_rational": str(eps_frac),
                    "stieltjes_z": str(z),
                    "R1_exact": float(exact_mp),
                    "R1_exact_digits": mp.nstr(exact_mp, 35),
                    "pade_order_lower": "[5/6]",
                    "pade_order_upper": "[6/6]",
                    "pade_lower_rational": str(pade_lo),
                    "pade_upper_rational": str(pade_hi),
                    "pade_rel_bracket_width": bracket_rel,
                    "R2_exact_rationals_by_L": r2_vals,
                    "R2_rel_errors_by_L": r2_errs,
                    "R2_rel_errors_digits_by_L": r2_err_digits,
                }
            )

    return {
        "bandlimits": Ls,
        "arithmetic": "exact fractions.Fraction + SymPy wigner_3j cross-check + 60-digit mpmath closed form",
        "bandlimit_window": window_rows,
        "counterexamples": {
            "L2_quartic_P2": ce_l2_quartic,
            "L4_sextic_P2": ce_l4_sextic,
            "L6_octic_P2": ce_l6_octic,
        },
        "scalar_boundary_residuals": scalar_boundary,
        "scalar_fixed_P2_residuals": scalar_fixed_p2,
        "spin2_tensor_residuals": spin2_boundary,
        "spin2_fixed_l2_residuals": spin2_fixed_l2,
        "einstein_angular_density": {
            "L2_series_orders": l2_series,
            "eps_scan": eps_scan,
        },
    }


def main(checking: bool = False) -> None:
    data = compute_b5a()
    blob = (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if checking:
        require(OUT.is_file(), f"missing {OUT}")
        saved = parse(OUT.read_bytes())
        require(digest(canonical(saved)) == digest(canonical(data)), "pillar_b5a.json drift")
    else:
        RESULTS.mkdir(exist_ok=True)
        OUT.write_bytes(blob)
    print(
        f"Pillar B5a exact Gaunt dictionary verified: L={data['bandlimits']}, "
        f"L=2 quartic={data['counterexamples']['L2_quartic_P2']['relative_missing_sq']}, "
        f"L=4 sextic={data['counterexamples']['L4_sextic_P2']['missing']}, "
        f"L=2 spin-2 s0/s4={data['spin2_tensor_residuals'][0]['quartic_s0_channel']['relative_missing_sq']}/"
        f"{data['spin2_tensor_residuals'][0]['quartic_s4_channel']['relative_missing_sq']}"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    main(p.parse_args().check)
