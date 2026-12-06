"""Published two-point expressions in Planck units."""
from fractions import Fraction
from math import factorial

import mpmath as mp


def exp_coefficient(poly, degree, exponent):
    return sum(
        coefficient * Fraction(exponent ** (degree - power), factorial(degree - power))
        for power, coefficient in enumerate(poly[: degree + 1])
    )


def knorr_eta_pi_over_g():
    """Constant terms of pi times A5a–e, with u = p²/k²."""
    half = Fraction(-1, 2)
    a = exp_coefficient
    return (
        a([-8544, 2706, 1936, 103], 3, -1) / 120
        - a([-960, -17568, 9144, 176, -372], 4, half) / 120,
        (a([-11904, 8640, 304, 0], 3, half)
         - a([-7152, 2946, 1868, 139], 3, -1)) / 60,
        (-a([-7296, 4200, 540, 92], 3, half)
         + a([-5328, 540, 912, 238], 3, -1)) / 60,
        (a([-1152, -288, 48, 12], 3, half)
         - a([-816, -654, -108, 59], 3, -1)) / 20,
        3 * (-a([-96, 16, 4], 2, half) + a([-90, -16, 13], 2, -1)) / 40,
    )


def hypergeometric_terms(z):
    """C7 entire functions, with Euler integrals far along the timelike cut."""
    if abs(z) <= 125:
        return (
            mp.hyper([1, 1, 1], [2, 2, 2], z),
            mp.diff(lambda a: mp.hyp1f1(a, 1, z), 0, 2),
        )

    def hyper_kernel(t):
        u = z*t
        if abs(u) < mp.mpf("1e-25"):
            return z*(1 + u/4 + u*u/18)
        return (mp.ei(u)-mp.euler-mp.log(u))/t

    def derivative_kernel(t):
        return 2*mp.expm1(z*t)*(mp.log(t)-mp.log1p(-t))/t

    split = [0, 1/abs(z), mp.mpf("0.5"), 1]
    return mp.quad(hyper_kernel, split)/z, mp.quad(derivative_kernel, split)


def knorr_log_z(x, beta, g_star):
    """C5–C9 on the principal branches, with x = G_N p² / g_*."""
    b = 2 / (3 - beta)
    pi, euler = mp.pi, mp.euler
    log = mp.log(x)
    log_half = mp.log(x / 2)
    log_minus = mp.log(-x)
    gamma = lambda z: mp.gammainc(0, z)
    hyper_full, d2_full = hypergeometric_terms(x)
    hyper_half, d2_half = hypergeometric_terms(x/2)
    f1 = (
        x * (4 * hyper_full - hyper_half)
        + (-8 * euler * mp.ei(x) - pi**2 + 2 * euler**2) / 4
        - 21 / x**4 - 4 / x**3 - 1 / x**2
        + mp.exp(x / 2) * (96 / x**4 + 16 / x**3 + 4 / x**2 + 2 / x) * gamma(x / 2)
        + mp.exp(x) * (-48 / x**5 - 12 / x**4 - 4 / x**3 - 2 / x**2 - 2 / x) * gamma(x)
        - log_half**2 / 2 - log**2 + (log - euler) * log_half + 3 * euler * log
        + log_minus * (-log_half + 2 * log - euler)
        + (-log_half - euler) * gamma(-x / 2) + 2 * log * gamma(-x)
        + d2_full - d2_half / 2
    )
    f2 = (
        2 * x * hyper_half + 4 / x**2 + 4 / x
        + mp.exp(x / 2) * (-8 / x**2 - 4 / x) * gamma(x / 2)
        + log_half**2 + (2 * euler - 2 * log) * log_half
        + log_minus * (2 * log_half + 2 * euler) - 2 * euler * log
        + (2 * log_half + 2 * euler) * gamma(-x / 2)
        - pi**2 / 2 + euler**2 + d2_half
    )
    common = (b - 1) * (3*b*(3*b*(55*b - 119) + 175) - 29)
    c1 = (
        x**5 * (3*b*b - 4*b + 1)**2 - 9*x**4 * (b - 1)**2 * (3*b - 1) * (7*b - 3)
        + x**3 * b * (b*(3*b*(255*b - 746) + 2284) - 914)
        + 135*x**3 - x*x*common
    ) / 480
    c2 = (x*x*common - x**3*(b-1)*(3*b-1)*(b*(63*b-94)+7)) / 960
    c3 = (
        b*(b*(18*(b-1)*b - 121) + 234) / 30 - mp.mpf(118)/30
        + 2*(b-1)*(51*b*b-60*b+89)/(5*x**3)
        + 3*(b*(b*(9*b*(5*b+6)-652)+1122)-625)/(40*x*x)
        + (b*(3*b*(3*b*(37*b-46)-764)+4654)-2521)/(120*x)
    )
    c4 = (
        (4*b*(b*(499-72*(b-1)*b)-1176)+2093)/480
        + 4*(89-4*b*(b*(9*b-19)+31))/(5*x**3)
        + (371-b*(3*b*(6*b*(b+2)-109)+608))/(5*x*x)
        + (4*b*(3*b*(6*(1-2*b)*b+103)-688)+1643)/(60*x) - 4/x**4
    )
    c5 = (
        -(b-1)*(3*b*(b*(33*b-85)+51)-77)/(2*x**3)
        + (b*(b*(3*b*(45*b-134)+368)-106)+3)/(2*x*x)
        + (b*(b*(3*(8-3*b)*b+2)-28)+17)/(2*x)
    )
    c6 = (
        (b*(b*(3*b*(207*b-562)+1561)-551)-5)/30
        + (366-16*b*(b*(9*b-19)+31))/(5*x**3)
        + (2*b*(b*(9*b*(53*b-170)+1771)-914)+439)/(10*x*x)
        + (b*(5006-3*b*(3*b*(457*b-1322)+4081))-803)/(30*x) - 4/x**4
    )
    c7 = (
        (8517-4*b*(b*(3*b*(2853*b-7898)+14810)+758))/5760
        - (b*(b*(3*b*(1155*b-3334)+8932)-2278)+243)/(160*x*x)
        + (3*b*(3*b*(3*b*(1481*b-4374)+15284)-24010)+15865)/(1440*x)
        + 2/x**3
    )
    terms = (f1, f2, euler + log, euler + log_half, mp.exp(x)*gamma(x),
             mp.exp(x/2)*gamma(x/2), 1)
    return g_star * sum(c*f for c, f in zip((c1,c2,c3,c4,c5,c6,c7), terms)) / pi


def knorr_continuum(omega, beta, g_star):
    # Knorr's lower boundary in the Euclidean invariant, rho = 2 Im G.
    x = mp.mpc(-omega**2 / g_star, -mp.mpf("1e-48"))
    return 2 * mp.im(mp.exp(-knorr_log_z(x, beta, g_star)) / (g_star*x))


def fehre_fit(omega):
    """Continuum of the authors' S.7 Eq. (45) fit, without the pole."""
    return 3.56 / (0.92*omega**2 + 0.82*omega + 1) + (
        8.50 * omega**1.04 / (omega**2 + 0.66*omega + 2.54)
    )


# Appendix F Tables I and II. Each structure has one N and rows (Gamma, M², delta).
BONANNO_FLUCTUATION = (
    ((.517, [(0, 2.28e-5, -.380), (1.43, .562, 1.06), (1.48, 1.30, .670)]),
     (.409, [(1.75, .546, .0133), (1.63, 1.64, .470)]),
     (.335, [(.615, .710, 1.42), (1.82, 1.50, 2.21), (.329, 1.22, 1.28)])),
    ((.408, [(.222, 1.57e-3, -1.52), (.196, .0577, 1.36), (1.29, .783, .647)]),
     (.0649, [(1.15, 1.15, 1.57), (.389, 1.17, .479), (1.37, .487, 1.18)]),
     (.00103, [(2.48, 1.16, 2.06), (1.18, 1.08, .618), (2.20, .991, 1.64)])),
    ((.552, [(1.20, .237, 2.31), (.628, 1.68, 1.25)]),
     (.410, [(1.30, .657, .632), (.298, 0, -.149)]),
     (.0292, [(1.90, 1.11, .940), (1.55, 1.08, .758)])),
    ((.411, [(1.05, .298, 1.34), (.722, 4.89e-7, -.859)]),
     (.260, [(.441, 2.60, 1.59), (1.27, 1.98, 1.47), (1.06, 1.18, 1.39)]),
     (2.38e-5, [(2.59, .641, 2.38), (1.77, 1.15, 1.31)])),
)

BONANNO_BACKGROUND = (
    ((4.25, [(.190, 2.55, 2.24)]), (2.02, [(4.01, 2.58, 1.97)])),
    ((4.32, [(.210, 2.56, 2.24)]), (2.04, [(4.45, 1.96, 1.98)])),
    ((2.81, [(2.41, 3.49, -.637), (.261, 2.49, 2.65)]),),
)


def breit_wigner_average(p, fits):
    from math import prod

    return sum(
        sum(prod((norm / ((p + width)**2 + mass_sq))**delta
                 for width, mass_sq, delta in terms) for norm, terms in fit)
        for fit in fits
    ) / len(fits)


def bonanno_continuum(omega, background=False):
    from math import exp, pi

    # A lower-half-plane limit of p and p². The pole is accounted for separately.
    p = complex(1e-24, -omega)
    logarithm = (-111/190 if background else 7/10) * exp(-omega**2)
    if background:
        denominator = 1 + (p + 2)**2
        a = -111/(380*pi)
        subtraction = -(1+a)/denominator - 4*(1+a)/denominator**1.5
        return logarithm + 2*(subtraction + breit_wigner_average(p, BONANNO_BACKGROUND)).imag
    return logarithm + 2*breit_wigner_average(p, BONANNO_FLUCTUATION).imag
