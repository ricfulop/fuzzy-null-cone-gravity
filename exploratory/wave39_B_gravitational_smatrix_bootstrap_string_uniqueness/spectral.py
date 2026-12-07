"""Exact decomposition of massive residues in P_J^(D)(1) = 1 normalization."""

from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, prod


def add(a, b):
    size = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(size)]


def scale(a, k):
    return [v * k for v in a]


def mul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def divide_exact(a, b):
    a = list(a)
    while len(a) > 1 and not a[-1]:
        a.pop()
    out = [Q(0)] * (len(a) - len(b) + 1)
    for k in reversed(range(len(out))):
        out[k] = a[k + len(b) - 1] / b[-1]
        for j, v in enumerate(b):
            a[k + j] -= out[k] * v
    if any(a):
        raise ValueError("expected a polynomial residue")
    return out


@cache
def basis(dim, spin):
    if spin == 0:
        return [Q(1)]
    if spin == 1:
        return [Q(0), Q(1)]
    alpha = Q(dim - 3, 2)
    j = spin - 1
    return add(scale([Q(0)] + basis(dim, j), 2 * (j + alpha) / (j + 2 * alpha)),
               scale(basis(dim, j - 1), -Q(j) / (j + 2 * alpha)))


@cache
def jacobi_02(spin):
    out = [Q(0)]
    for m in range(spin + 1):
        a = [Q(comb(spin - m, i) * (-1)**(spin - m - i))
             for i in range(spin - m + 1)]
        b = [Q(comb(m, i)) for i in range(m + 1)]
        out = add(out, scale(mul(a, b), Q(comb(spin, m) * comb(spin + 2, spin - m), 2**spin)))
    return out


def decompose(a, dim, angular_basis=basis):
    a = list(a)
    out = [Q(0)] * len(a)
    for j in reversed(range(len(a))):
        if a[j]:
            g = angular_basis(dim, j)
            out[j] = a[j] / g[-1]
            for k, weight in enumerate(g):
                a[k] -= out[j] * weight
    return out


def string_residue(level):
    t = [Q(-level, 2), Q(level, 2)]
    polynomial = [Q(1, factorial(level))]
    for k in range(1, level):
        polynomial = mul(polynomial, add(t, [k]))
    return mul(polynomial, polynomial)


def heterotic_aux_residue(level):
    # Eq. (2.18) with dimensionless invariants in units 4/alpha'.
    tu = [Q(level**2, 4), Q(0), Q(-level**2, 4)]
    p = add(tu, [-level**2])
    q = scale(tu, level)
    numerator = add(add(scale(p, -1), scale(q, 3)), scale(mul(p, p), -1))
    denominator = scale(add(tu, [1 - level]), 1 + level)
    return divide_exact(mul(numerator, string_residue(level)), denominator)


def heterotic_graviton_residue(level):
    """Pure 4D equal-helicity channel, embedded into the 10D fixed plane."""
    correction = Q(level**2, 4*(1+level))
    return mul(string_residue(level), [1-correction, Q(0), correction])


def chr_residue(level, parameter):
    mass_sq = 1 + Q(level - 1) / parameter
    t = [-mass_sq / 2, mass_sq / 2]
    polynomial = [Q(1)]
    for k in range(level - 1):
        factor = add(scale(t, parameter), [(1 + parameter) / 2 + k])
        polynomial = mul(polynomial, scale(factor, 1 / ((1 + 3 * parameter) / 2 + k)))
    return mass_sq, mul(polynomial, polynomial)


def coon_residue(level, q):
    # The massless-external ordered scalar amplitude, Eq. (7) of 2201.12331.
    mass_sq = (1 - q**level) / (1 - q)
    t = [-mass_sq / 2, mass_sq / 2]
    tau = add(scale(t, q - 1), [1])
    polynomial = [Q(1)]
    for j in range(level):
        polynomial = mul(polynomial, scale(add(tau, [-q**(j-level)]), 1 / (1 - q**(-j-1))))
    return mass_sq, polynomial


def regge_roots(parameter):
    """Gravity normalizations that cancel the first two truncated Regge coefficients."""
    roots = []
    for k in (1, 2):
        t = -(2 * k + parameter - 1) / (2 * parameter)
        remainder = Q(0)
        for level in range(1, k + 1):
            mass_sq = 1 + Q(level - 1) / parameter
            residue = prod(((1 + parameter) / 2 + parameter * t + j)
                           / ((1 + 3 * parameter) / 2 + j) for j in range(level - 1))**2
            remainder += (2 * mass_sq + t) * residue
        roots.append(-t * remainder)
    return roots


def ist_interval(dim, order=24):
    """Enclose all reported even-spin coefficients of 8/(9-z^2)."""
    polynomial = [Q(8, 9**(j // 2 + 1)) if j % 2 == 0 else Q(0)
                  for j in range(2 * order + 1)]
    # Each z^(2k) has nonnegative normalized Gegenbauer coefficients summing to 1.
    tail = Q(1, 9**(order + 1))
    return [(j, w, w + tail) for j, w in enumerate(decompose(polynomial, dim)) if j % 2 == 0]


def residue_rows():
    for level in range(1, 13):
        yield "Virasoro-Shapiro reduced", "", level, Q(level), string_residue(level)
        yield "Heterotic gravity multiplet auxiliary", "", level, Q(level), heterotic_aux_residue(level)
        yield "Heterotic pure graviton fixed plane", "", level, Q(level), heterotic_graviton_residue(level)
        for parameter in map(Q, ("1/4", "1/2", "1", "2", "4")):
            mass, function = chr_residue(level, parameter)
            yield "CHR hypergeometric gravity", str(parameter), level, mass, function
        for parameter in map(Q, ("1/2", "3/4", "7/8")):
            mass, function = coon_residue(level, parameter)
            yield "Coon ordered scalar control", str(parameter), level, mass, function


def mixed_rows():
    """Physical D=4 helicity-diagonal waves and a labeled D=10 orbit diagnostic."""
    rows = []
    for level in range(1, 13):
        # At fixed s=level the universal positive normalization is level^4/2.
        residue = string_residue(level)
        helicity = decompose(residue, 4, lambda _, j: jacobi_02(j))
        orbit = decompose(mul(residue, [Q(1, 2), Q(1, 2)]), 10)
        rows.append(dict(level=level, d4_min_spin=1, d4_wigner=list(map(str, helicity)),
                         d10_min_degree=0, d10_fixed_plane_orbit=list(map(str, orbit))))
    return rows


def finite_product_regge(order):
    # t=-1/2, s-channel MHV, kappa^2=1. The fixed-transfer product telescopes.
    return 2 * prod(Q(2 * n - 1, 2 * n + 1) for n in range(1, order + 1))


def parity_relations(order):
    """Three low-order consequences of the supersymmetric six-point equations."""
    h = {p: sum(Q(1, n**p) for n in range(1, order + 1)) for p in (3, 5, 7)}
    g0, g2, g3 = 2*h[3], h[5], 2*h[3]**2
    g4, g5, g7 = h[7]/2, 2*h[3]*h[5], h[5]**2/2 + h[3]*h[7]
    return [g3 - g0**2/2, g5 - g0*g2, g7 - g4*g0 - g2**2/2]


def results():
    rows = [
        dict(family=name, parameter=parameter, level=level, mass_sq=str(mass), dimension=dim,
             coefficients=[str(v) for v in decompose(function, dim)])
        for name, parameter, level, mass, function in residue_rows() for dim in (4, 10)
    ]
    ist = {str(dim): [[j, str(lo), str(hi)] for j, lo, hi in ist_interval(dim)]
           for dim in (4, 10)}
    regge = {str(lam): list(map(str, regge_roots(lam)))
             for lam in map(Q, ("1/4", "1/3", "1/2", "1", "2", "4"))}
    return dict(polynomial_rows=rows, mixed_rows=mixed_rows(), ist_coefficients=ist,
                regge_cancellation_roots=regge,
                six_point_derived_wilson_residuals={str(n): list(map(str, parity_relations(n)))
                                                  for n in (1, 2, 3, 8, 32)},
                finite_product_regge_t_minus_half={str(n): str(finite_product_regge(n))
                                                    for n in (1, 2, 3, 8, 32, 128)})
