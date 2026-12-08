"""Moment-preserving IR smearing MPS(K, kappa) and its exact and uniform error bounds.

For a smearing polynomial phi(p) = sum_j a_j p^j with a_0 = 0 (graviton pole
coefficient c1 = a_1) and an IR scale eps = m_IR / M:

    phi_eps(p) = phi(p) 1[p >= eps] + sum_{k<K} eta_k g_k(p),
    g_k(p) = s^k (1 - s)^2,  s = (p - eps) / ((kappa - 1) eps)  on [eps, kappa eps],

where eta solves  int (phi_eps - phi) p^(2m) dp = 0  for m = 0..K-1 exactly.

Facts used downstream (each is checked in c2_finite_ir.py):
  * every even moment of order < 2K is unchanged, so every Wilson-coefficient
    normalisation and zero condition of the pinned functionals holds at finite eps;
  * the graviton-pole term is exact:
        int_0^1 phi_eps / p^2 dp = a_1 log(1/eps) + A(eps) + Bq(eps) log(kappa)
    with exact rationals A, Bq;
  * for a kernel k(y), y = x p^2, with Taylor coefficients majorised by those of M(t),
        |int (phi_eps - phi) k| <= ||D||_1 (y_max / t0)^K M(t0),   y_max = (kappa eps)^2 x <= t0,
    because D = phi_eps - phi is supported on [0, kappa eps] and annihilates p^(2m), m < K.
    For Jacobi P^(0,beta)_n(1 - 2y) the y^k coefficient is at most omega^(2k) / (k!)^2,
    omega = n + (beta + 1)/2 (AM-GM on (n - j)(n + beta + 1 + j)), so M(t) <= I_0(2 omega sqrt t).
"""
from __future__ import annotations

from fractions import Fraction as Q
from functools import lru_cache
from math import comb

import sympy as sp
from flint import arb, ctx, fmpq, fmpq_poly

K_PRIMARY = 3
KAPPA = 2


def fq(q: Q) -> fmpq:
    return fmpq(q.numerator, q.denominator)


def qf(x: fmpq) -> Q:
    return Q(int(x.p), int(x.q))


def aq(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


@lru_cache(maxsize=None)
def g_moment(k: int, m: int, kappa: int = KAPPA) -> Q:
    """int_0^1 s^k (1 - s)^2 (1 + (kappa - 1) s)^(2m) ds, exact."""
    tot = Q(0)
    c = kappa - 1
    for i in range(2 * m + 1):
        coef = comb(2 * m, i) * c ** i
        # int s^(k+i) (1-s)^2 = 2 / ((k+i+1)(k+i+2)(k+i+3))
        tot += Q(coef * 2, (k + i + 1) * (k + i + 2) * (k + i + 3))
    return tot


def _solve(A: list[list[Q]], b: list[Q]) -> list[Q]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [M[r][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] / M[i][i] for i in range(n)]


def eta(phi: list[Q], eps: Q, K: int = K_PRIMARY, kappa: int = KAPPA) -> list[Q]:
    """Exact smearing amplitudes eta_0..eta_{K-1}."""
    A = [[eps ** (2 * m + 1) * (kappa - 1) * g_moment(k, m, kappa) for k in range(K)] for m in range(K)]
    rhs = [sum((a * eps ** (j + 2 * m + 1) / (j + 2 * m + 1) for j, a in enumerate(phi) if a), Q(0)) for m in range(K)]
    return _solve(A, rhs)


def eta_over_eps_limit(phi: list[Q], K: int = K_PRIMARY, kappa: int = KAPPA) -> list[Q]:
    """lim_{eps -> 0} eta_k / eps (only the a_1 p term survives)."""
    A = [[(kappa - 1) * g_moment(k, m, kappa) for k in range(K)] for m in range(K)]
    rhs = [phi[1] / (2 * m + 2) for m in range(K)]
    return _solve(A, rhs)


def moment_defects(phi: list[Q], eps: Q, et: list[Q], K: int = K_PRIMARY, kappa: int = KAPPA, extra: int = 1) -> list[Q]:
    """int (phi_eps - phi) p^(2m) dp for m = 0..K-1+extra, exact (the first K must vanish)."""
    out = []
    for m in range(K + extra):
        cut = sum((a * eps ** (j + 2 * m + 1) / (j + 2 * m + 1) for j, a in enumerate(phi) if a), Q(0))
        sm = sum((e * eps ** (2 * m + 1) * (kappa - 1) * g_moment(k, m, kappa) for k, e in enumerate(et)), Q(0))
        out.append(sm - cut)
    return out


@lru_cache(maxsize=None)
def g_inv_p2(k: int, kappa: int = KAPPA) -> tuple[Q, Q]:
    """int_0^1 s^k (1 - s)^2 / (1 + (kappa - 1) s)^2 ds = r + q log(kappa), exact (r, q)."""
    sv = sp.Symbol("s")
    val = sp.integrate(sv ** k * (1 - sv) ** 2 / (1 + (kappa - 1) * sv) ** 2, (sv, 0, 1))
    val = sp.expand(val)
    q = val.coeff(sp.log(kappa))
    r = sp.nsimplify(sp.expand(val - q * sp.log(kappa)))
    assert r.is_Rational and sp.nsimplify(q).is_Rational, val
    return Q(str(r)), Q(str(sp.nsimplify(q)))


def gravity_constant(phi: list[Q], eps: Q, K: int = K_PRIMARY, kappa: int = KAPPA) -> tuple[Q, Q]:
    """(A, Bq) with int_0^1 phi_eps/p^2 dp = a_1 log(1/eps) + A + Bq log(kappa), exact."""
    assert phi[0] == 0
    et = eta(phi, eps, K, kappa)
    A = sum((a * (1 - eps ** (j - 1)) / (j - 1) for j, a in enumerate(phi) if j >= 2 and a), Q(0))
    Bq = Q(0)
    for k, e in enumerate(et):
        r, q = g_inv_p2(k, kappa)
        A += e * (kappa - 1) * r / eps
        Bq += e * (kappa - 1) * q / eps
    return A, Bq


def gravity_constant_limit(phi: list[Q], K: int = K_PRIMARY, kappa: int = KAPPA) -> tuple[Q, Q]:
    """lim_{eps->0} of (A, Bq): c0_raw plus the smearing constant."""
    A = sum((a / (j - 1) for j, a in enumerate(phi) if j >= 2 and a), Q(0))
    Bq = Q(0)
    for k, e in enumerate(eta_over_eps_limit(phi, K, kappa)):
        r, q = g_inv_p2(k, kappa)
        A += e * (kappa - 1) * r
        Bq += e * (kappa - 1) * q
    return A, Bq


def eta_poly(phi: list[Q], K: int = K_PRIMARY, kappa: int = KAPPA) -> list[list[Q]]:
    """eta_k(eps) = sum_j c[k][j] eps^j exactly: after dividing row m of the moment system by
    eps^(2m+1) the matrix is constant and the right side is a polynomial in eps."""
    A = [[(kappa - 1) * g_moment(k, m, kappa) for k in range(K)] for m in range(K)]
    cols = [_solve(A, [Q(int(r == c)) for r in range(K)]) for c in range(K)]     # cols[m][k] = (A^-1)_{k m}
    return [[a * sum((cols[m][k] / (j + 2 * m + 1) for m in range(K)), Q(0)) if a else Q(0) for j, a in enumerate(phi)]
            for k in range(K)]


def d_norm_majorant(phi: list[Q], eps: Q, K: int = K_PRIMARY, kappa: int = KAPPA) -> Q:
    """Upper bound on ||phi_eps' - phi||_1 for every eps' in (0, eps].  It is a polynomial in eps
    with non-negative coefficients (|eta_k(eps')| <= sum_j |c_kj| eps'^j), hence non-decreasing,
    so a corridor certified with it at eps holds at every smaller eps."""
    cut = sum((abs(a) * eps ** (j + 1) / (j + 1) for j, a in enumerate(phi) if a), Q(0))
    ep = eta_poly(phi, K, kappa)
    sm = Q(0)
    for k in range(K):
        ek = sum((abs(c) * eps ** j for j, c in enumerate(ep[k]) if c), Q(0))
        sm += ek * eps * (kappa - 1) * Q(2, (k + 1) * (k + 2) * (k + 3))
    return cut + sm


def d_norm_ub(phi: list[Q], eps: Q, K: int = K_PRIMARY, kappa: int = KAPPA) -> Q:
    """Exact rational upper bound on ||phi_eps - phi||_1."""
    cut = sum((abs(a) * eps ** (j + 1) / (j + 1) for j, a in enumerate(phi) if a), Q(0))
    et = eta(phi, eps, K, kappa)
    sm = sum((abs(e) * eps * (kappa - 1) * Q(2, (k + 1) * (k + 2) * (k + 3)) for k, e in enumerate(et)), Q(0))
    return cut + sm


# ---------------------------------------------------------------------------
# Uniform kernel majorants and the perturbation bound
# ---------------------------------------------------------------------------
KIND_OF = {"I2": "jac", "I3": "jac", "H0": "jac", "P3": "jac", "K2": "jac1my", "K3": "jac1my", "H4": "jac1my",
           "m11": "g1", "m22": "g2"}


def majorant(kind: str, s: arb, t0: arb) -> arb:
    """Upper bound of M(t0) = sum_k |c_k| t0^k, with omega^2 t0 = s^2."""
    i0 = (arb(2) * s).bessel_i(0).upper()
    if kind == "jac":
        return i0
    if kind == "jac1my":
        return ((arb(1) + t0) * i0).upper()
    if kind == "g1":   # (P_J(1-2y) - y) / (1 - y)
        return ((i0 + t0) / (arb(1) - t0)).upper()
    if kind == "g2":   # P^(0,4)_{J-2}(1-2y) + y/(1+y)
        return (i0 + t0 / (arb(1) - t0)).upper()
    raise ValueError(kind)


S_GRID = [arb(2) ** (arb(i) / 8 - 6) for i in range(0, 8 * 13)]   # 2^-6 .. 2^6.9
_I0_CACHE: dict[int, arb] = {}


def _i0_grid(i: int) -> arb:
    if i not in _I0_CACHE:
        _I0_CACHE[i] = (arb(2) * S_GRID[i]).bessel_i(0).upper()
    return _I0_CACHE[i]


def _majorant_from_i0(kind: str, i0: arb, t0: arb) -> arb:
    if kind == "jac":
        return i0
    if kind == "jac1my":
        return ((arb(1) + t0) * i0).upper()
    if kind == "g1":
        return ((i0 + t0) / (arb(1) - t0)).upper()
    if kind == "g2":
        return (i0 + t0 / (arb(1) - t0)).upper()
    raise ValueError(kind)


def tail_factor(kind: str, u: arb, omega_min: arb, K: int = K_PRIMARY) -> arb:
    """min over admissible s of (u/s^2)^K M(s^2/omega_min^2), where u >= omega^2 y_max.

    Admissible: s^2 >= u (so that y_max <= t0 = s^2/omega^2) and, for the rational
    majorants, t0 <= 0.95 at the smallest omega of the cell (M is increasing in t0).
    Every admissible s gives a rigorous bound; the minimum over a fixed grid plus the
    smallest admissible s is therefore rigorous."""
    u = u.upper()
    rational = kind in ("g1", "g2", "jac1my")
    best = None
    cands: list[tuple[arb, arb]] = []
    s_min = (u.sqrt() * arb("1.000000001")).upper()
    if s_min > 0:
        cands.append((s_min, (arb(2) * s_min).bessel_i(0).upper()))
    for i, s in enumerate(S_GRID):
        if (s * s).lower() >= u:
            cands.append((s, _i0_grid(i)))
    for s, i0 in cands:
        t0 = (s * s / (omega_min * omega_min)).upper()
        if rational and not t0 <= arb("0.95"):
            continue
        if not (s * s).lower() >= u:
            continue
        val = (((u / (s * s)) ** K) * _majorant_from_i0(kind, i0, t0)).upper()
        if best is None or val < best:
            best = val
    if best is None:
        return arb("1e300")
    return best


def omega_sq_ymax(name: str, J_or_none: int | None, B_hi: arb, x_hi: arb, eps: Q, kappa: int = KAPPA) -> arb:
    """Upper bound on omega^2 y_max with y_max = (kappa eps)^2 x_hi."""
    ke = aq(eps) * kappa
    if name == "P3":                   # omega = J + 2 = (B/sqrt x + 3)/2
        w_sqrt_x = B_hi / 2 + arb(3) / 2 * x_hi.sqrt()
    else:                              # omega = J + 1/2, omega sqrt(x) = B/2
        w_sqrt_x = B_hi / 2
    return ((ke * w_sqrt_x) ** 2).upper()


def omega_min_of(name: str, J_or_none: int | None) -> arb:
    jmin = 201 if J_or_none is None else J_or_none
    if name == "P3":
        return arb(jmin) + 2
    return arb(jmin) + arb("0.5")


def delta(name: str, J_or_none: int | None, B_hi: arb, x_hi: arb, eps: Q, dnorm: Q, K: int = K_PRIMARY) -> arb:
    """Rigorous bound on |int (phi_eps - phi) kernel_name| over the cell (raw scaling)."""
    u = omega_sq_ymax(name, J_or_none, B_hi, x_hi, eps)
    return (aq(dnorm) * tail_factor(KIND_OF[name], u, omega_min_of(name, J_or_none), K)).upper()


# Fast form of the same bound: for each (kind, omega_min) precompute q_i >= s_i^(-2K) M(s_i^2/omega^2)
# on the fixed grid and its suffix minima; then for any u the grid part of the minimum is
# u^K * min_{i : s_i^2 >= u} q_i.  The smallest admissible s is added exactly as in tail_factor.
_FAST: dict[tuple[str, str, int], tuple[list[arb], list[arb]]] = {}


def _fast_table(kind: str, omega_min: arb, K: int) -> tuple[list[arb], list[arb]]:
    key = (kind, omega_min.str(40, radius=False), K)
    if key not in _FAST:
        rational = kind in ("g1", "g2", "jac1my")
        s2lo: list[arb] = []
        q: list[arb] = []
        for i, s in enumerate(S_GRID):
            t0 = (s * s / (omega_min * omega_min)).upper()
            if rational and not t0 <= arb("0.95"):
                break                     # t0 increases along the grid
            s2lo.append((s * s).lower())
            q.append((_majorant_from_i0(kind, _i0_grid(i), t0) / (s * s) ** K).upper())
        suf: list[arb] = [arb(0)] * len(q)
        m = None
        for j in range(len(q) - 1, -1, -1):
            if m is None or q[j] < m:
                m = q[j]
            suf[j] = m
        _FAST[key] = (s2lo, suf)
    return _FAST[key]


def tail_factor_fast(kind: str, u: arb, omega_min: arb, K: int = K_PRIMARY) -> arb:
    u = u.upper()
    s2lo, suf = _fast_table(kind, omega_min, K)
    best = None
    lo, hi = 0, len(s2lo)
    while lo < hi:
        mid = (lo + hi) // 2
        if s2lo[mid] >= u:
            hi = mid
        else:
            lo = mid + 1
    if lo < len(s2lo):
        best = ((u ** K) * suf[lo]).upper()
    s_min = (u.sqrt() * arb("1.000000001")).upper()
    if s_min > 0 and (s_min * s_min).lower() >= u:
        t0 = (s_min * s_min / (omega_min * omega_min)).upper()
        if kind == "jac" or t0 <= arb("0.95"):
            val = (((u / (s_min * s_min)) ** K) * _majorant_from_i0(kind, (arb(2) * s_min).bessel_i(0).upper(), t0)).upper()
            if best is None or val < best:
                best = val
    return arb("1e300") if best is None else best


def delta_fast(name: str, J_or_none: int | None, B_hi: arb, x_hi: arb, eps: Q, dnorm: Q, K: int = K_PRIMARY) -> arb:
    u = omega_sq_ymax(name, J_or_none, B_hi, x_hi, eps)
    return (aq(dnorm) * tail_factor_fast(KIND_OF[name], u, omega_min_of(name, J_or_none), K)).upper()


# ---------------------------------------------------------------------------
# Exact evaluation of smeared entries at explicit (J, x, eps)
# ---------------------------------------------------------------------------
def jacobi_y_coeffs(n: int, b: int) -> list[fmpq]:
    """Coefficients of P^(0,b)_n(1 - 2y) in powers of y."""
    if n < 0:
        return []
    c = fmpq(1)
    out = []
    for k in range(n + 1):
        out.append(c)
        c = c * fmpq((k - n) * (n + b + 1 + k), (k + 1) * (k + 1))
    return out


def kernel_poly(name: str, J: int, x: Q, a_mode: str = "a_of_p") -> fmpq_poly:
    """Kernel as a polynomial in p for the universal channels and the corrected h-gamma diagonals.

    names: I2, K2, I3, K3, H0, H4, P3, d1, d3 (a_mode 'a_of_p' or 'constant')."""
    spec = {"I2": (1, 2, 0), "K2": (1, 2, 1), "I3": (3, 6, 0), "K3": (3, 6, 1), "H0": (0, 0, 0), "H4": (4, 8, 1),
            "P3": (0, 3, 0), "d1": (1, 2, None), "d3": (3, 6, None)}[name]
    joff, b, e1 = spec
    yc = jacobi_y_coeffs(J - joff, b)
    xq = fq(x)
    coeffs = [fmpq(0)] * (2 * len(yc) + 1)
    for k, c in enumerate(yc):
        coeffs[2 * k] = c * xq ** k
    P = fmpq_poly(coeffs)
    pp = fmpq_poly([0, 0, 1])           # p^2
    if e1 == 1:
        return P * (1 - xq * pp)
    if e1 == 0:
        return P
    third = fmpq(3, 4)
    if name == "d1":
        w = 1 + third * xq * (1 - pp) if a_mode == "a_of_p" else 1 + third * xq + 0 * pp
        return P * w
    # d3
    w = (1 - xq * pp) - third * xq * (1 - pp) if a_mode == "a_of_p" else (1 - xq * pp) - third * xq
    return P * w


def smeared_value(phi: fmpq_poly, kern: fmpq_poly, eps: Q, et: list[Q] | None, kappa: int = KAPPA) -> fmpq:
    """int_eps^1 phi kern dp + sum_k eta_k int_eps^{kappa eps} g_k kern dp (exact).  et=None gives the sharp cut."""
    F = (phi * kern).integral()
    e = fq(eps)
    val = F(fmpq(1)) - F(e)
    if et:
        # p = eps (1 + (kappa-1) s)
        lin = fmpq_poly([e, e * (kappa - 1)])
        ks = kern(lin)
        bump = fmpq_poly([0, 1])
        base = fmpq_poly([1, -2, 1])     # (1 - s)^2
        for k, ek in enumerate(et):
            if ek == 0:
                continue
            g = base * bump ** k
            val += fq(ek) * e * (kappa - 1) * (g * ks).integral()(fmpq(1))
    return val


def bump_poly(et: list[Q], eps: Q, kappa: int = KAPPA) -> fmpq_poly:
    """sum_k eta_k s^k (1 - s)^2 as a polynomial in p, with s = (p - eps) / ((kappa - 1) eps)."""
    e = fq(eps)
    w = e * (kappa - 1)
    s = fmpq_poly([-e / w, fmpq(1) / w])
    base = (1 - s) * (1 - s)
    tot = fmpq_poly([0])
    sk = fmpq_poly([1])
    for k, ek in enumerate(et):
        if k:
            sk = sk * s
        tot += fq(ek) * sk * base
    return tot


def smeared_value_fast(phi: fmpq_poly, kern: fmpq_poly, eps: Q, et: list[Q] | None, kappa: int = KAPPA) -> fmpq:
    """Same value as smeared_value, without composing the kernel with a linear map (O(deg) work)."""
    F = (phi * kern).integral()
    e = fq(eps)
    val = F(fmpq(1)) - F(e)
    if et:
        G = (bump_poly(et, eps, kappa) * kern).integral()
        val += G(e * kappa) - G(e)
    return val


def zero_cut_value(phi: fmpq_poly, kern: fmpq_poly) -> fmpq:
    F = (phi * kern).integral()
    return F(fmpq(1)) - F(fmpq(0))


def phi_poly(coeffs: list[Q]) -> fmpq_poly:
    return fmpq_poly([fq(c) for c in coeffs])
