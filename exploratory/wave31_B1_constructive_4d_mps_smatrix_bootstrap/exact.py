"""Rational smearing, angular polynomials and exact Bernstein enclosures."""

from functools import cache
from math import comb, lcm

from flint import arb, ctx, fmpq as Q, fmpq_mat, fmpq_poly as Poly

ctx.prec = 384
P = Poly([0, 1])
PHI = (23 * P + 30 * P**2 + 395 * P**3) * (1 - P)**6


def unit_integral(poly):
    return poly.integral()(1)


@cache
def jacobi(n, beta):
    """Coefficients of P_n^(0,beta)(1-2y) by the terminating hypergeometric series."""
    coefficients = [Q(1)]
    for k in range(n):
        coefficients.append(coefficients[-1] * (k - n) * (n + beta + 1 + k) / (k + 1)**2)
    return Poly(coefficients)


def integrate_pole_weight(poly, lo, hi):
    """Return rational and logarithmic coefficients of integral poly(p)/p^2."""
    rational = sum((poly[k] * (hi**(k - 1) - lo**(k - 1)) / (k - 1)
                    for k in range(len(poly)) if k != 1), Q(0))
    return rational, poly[1]


class Smearing:
    """Solve the three moment constraints in the dimensionless bump coordinate."""

    def __init__(self, eps):
        self.eps = eps
        self.bumps = [P**k * (1 - P)**2 for k in range(3)]
        matrix = fmpq_mat([[unit_integral(bump * (1 + P)**(2*m))
                            for bump in self.bumps] for m in range(3)])
        rhs = fmpq_mat([[unit_integral(PHI(eps * P) * P**(2*m))] for m in range(3)])
        self.eta = tuple(matrix.solve(rhs)[k, 0] for k in range(3))
        self.bump = sum((a * b for a, b in zip(self.eta, self.bumps)), Poly())

    @cache
    def moment(self, k):
        base = (PHI * P**k).integral()
        add = unit_integral(self.bump * (1 + P)**k) * self.eps**(k + 1)
        return base(1) - base(self.eps) + add

    def pole(self):
        eps = self.eps
        rational, log_inv_eps = integrate_pole_weight(PHI, eps, Q(1))
        bump = self.bump(P / eps - 1)
        correction, log_two = integrate_pole_weight(bump, eps, 2 * eps)
        return rational + correction, log_two, log_inv_eps


def transform_polynomial(kernel, moment):
    return Poly([c * moment(2 * k) for k, c in enumerate(kernel)])


def diagonal_polynomials(spin, moment):
    """Smeared gamma-graviton diagonals and fixed angular diagonal diagnostics."""
    for name, offset, beta, y_power in (
        ("scalar", 0, 0, 0), ("hh_equal", 0, 0, 0), ("hh_opposite", 4, 8, 4),
        ("hgamma_minus1", 1, 2, 0), ("hgamma_plus3", 3, 6, 0),
    ):
        if spin < offset or (name == "hh_equal" and spin % 2):
            continue
        basis = jacobi(spin - offset, beta)
        plain = transform_polynomial(basis, moment)
        if name == "hgamma_minus1":
            yield name, plain + 3 * P * plain / 4 - 3 * transform_polynomial(P * basis, moment) / 4
        elif name == "hgamma_plus3":
            yield name, plain - 3 * P * plain / 4 - transform_polynomial(P * basis, moment) / 4
        else:
            yield name, transform_polynomial(basis * (1 - P)**y_power, moment)


def bernstein(poly):
    degree = poly.degree()
    return [sum((poly[k] * Q(comb(i, k), comb(degree, k)) for k in range(i + 1)), Q(0))
            for i in range(degree + 1)]


def bisect(coefficients):
    """Exact de Casteljau at 1/2."""
    row = coefficients
    left, right = [row[0]], [row[-1]]
    while len(row) > 1:
        row = [(a + b) / 2 for a, b in zip(row, row[1:])]
        left.append(row[0])
        right.append(row[-1])
    return left, right[::-1]


def interval_sign(coefficients):
    """Exact adaptive positivity via shared-denominator Bernstein subdivision."""
    denominator = lcm(*(int(c.q) for c in coefficients))
    numerators = [int(c.p) * (denominator // int(c.q)) for c in coefficients]

    def visit(row, scale, depth):
        floor = min(row)
        if floor > 0:
            return Q(floor, scale), 1, 0
        if max(row) <= 0 or min(row[0], row[-1]) <= 0 or depth == 8:
            return Q(floor, scale), 1, 1
        degree = len(row) - 1
        left, right = [row[0] << degree], [row[-1] << degree]
        for shift in range(degree - 1, -1, -1):
            row = [a + b for a, b in zip(row, row[1:])]
            left.append(row[0] << shift)
            right.append(row[-1] << shift)
        a, nl, ul = visit(left, scale << degree, depth + 1)
        b, nr, ur = visit(right[::-1], scale << degree, depth + 1)
        return min(a, b), nl + nr, ul + ur

    return visit(numerators, denominator, 0)


def decimal(value, digits=90):
    return arb(value).str(digits, radius=False)
