"""POSTULATED-extension wall transfers and analytic amplitude certificates."""

import cmath
import math
from fractions import Fraction as Q
from itertools import product

ZERO = Q(0)
ONE = Q(1)
GUARD = Q("5e-10")
LABEL = "POSTULATED-extension"


def alternating_atan(z, n):
    partial = sum((-1)**j * z**(2*j+1) / (2*j+1) for j in range(n))
    next_partial = partial + (-1)**n * z**(2*n+1) / (2*n+1)
    return min(partial, next_partial), max(partial, next_partial)


def rapid_log_two(n):
    # log(2) = 2 atanh(1/3). Bound the positive remainder geometrically.
    z = Q(1, 3)
    partial = sum(2 * z**(2*j+1) / (2*j+1) for j in range(n))
    return partial, partial + 2*z**(2*n+1) / ((2*n+1)*(1-z*z))


atan5 = alternating_atan(Q(1, 5), 18)
atan239 = alternating_atan(Q(1, 239), 18)
PI = (16 * atan5[0] - 4 * atan239[1], 16 * atan5[1] - 4 * atan239[0])
LOG_TWO = rapid_log_two(24)
ROOT_SCALE = 10**30


def sqrt_enclosure(y):
    assert y >= 0
    scaled_square = y * ROOT_SCALE**2
    n = math.isqrt(scaled_square.numerator // scaled_square.denominator)
    lo = Q(n, ROOT_SCALE)
    hi = lo if y == lo**2 else Q(n + 1, ROOT_SCALE)
    return lo, hi


def line_spacing(alpha):
    if alpha == "8pi":
        return ONE, ONE
    a, b = (4*LOG_TWO[0], 4*LOG_TWO[1]) if alpha == "4log2" else (Q(alpha), Q(alpha))
    return a / (8*PI[1]), b / (8*PI[0])


def enumerate_members(freeze):
    for candidate in freeze["candidates"]:
        name, free = candidate["id"], candidate["free"]
        if name == "P-B":
            for gamma in free["gamma"]:
                yield name, (gamma,)
        elif name == "P-AQ":
            for params in product(free["alpha"], free["width_to_spacing_HWHM"],
                                  free["include_n_zero"]):
                yield name, params
        elif name == "P-II":
            yield from ((name, params) for params in product(free["d"], free["sigma"]))
        else:
            yield name, ()


def wave_reflection(name, params, x):
    """Complex R at k/kappa_H=-x for positive m; x can be signed."""
    s = 1j*x
    if name == "P-M":
        return 0j
    if name == "P-D":
        return -1+0j
    if name == "P-FN":
        return 0.5+0j
    if name == "P-II":
        d, sigma = params
        z = float(d) if sigma == "infinity" else float(d)/(1+s/float(sigma))
        return (1-z)/(1+z)
    if name == "P-B":
        if not x:
            return 1+0j
        delay = -2*math.log(float(params[0]))
        integral = 32*cmath.log(1+s/32) + s*(cmath.log(32+s)-cmath.log(s))
        return cmath.exp(-2*integral-delay*s)
    if name == "P-AQ":
        alpha, w, zero_line = params
        if Q(w) == 0:
            return 1+0j
        h = {"4log2": math.log(2)/(2*math.pi), "8pi": 1.0}.get(alpha)
        if h is None:
            h = float(alpha)/(8*math.pi)
        width = float(Q(w))*h
        return math.prod((s+1j*n*h)/(s+width+1j*n*h)
                         for n in range(0 if zero_line else 1, 9))
    raise ValueError(name)


def amplitude_square(name, params, x_sq):
    """Bound the squared modulus with rational endpoints for x=|k|/kappa_H."""
    if name == "P-M":
        return ZERO, ZERO
    if name == "P-D":
        return ONE, ONE
    if name == "P-FN":
        return Q(1, 4), Q(1, 4)
    if name == "P-II":
        d, sigma = params
        d = Q(d)
        y_sq = ZERO if sigma == "infinity" else x_sq/Q(sigma)**2
        result = ((1-d)**2+y_sq) / ((1+d)**2+y_sq)
        return result, result
    x_lo, x_hi = sqrt_enclosure(x_sq)
    if name == "P-B":
        if x_sq == 0:
            return ONE, ONE
        lower_attenuation = 3*x_lo - x_sq/32
        # e^-A <= 1/(1+A) for A>=0.
        upper = ONE / (1 + max(ZERO, lower_attenuation))**2
        return ZERO, upper
    if name == "P-AQ":
        alpha, w, zero_line = params
        w = Q(w)
        if w == 0:
            return ONE, ONE
        h_lo, h_hi = line_spacing(alpha)
        # For negative k and positive m, |R_n|^2=(x/h+n)^2 /
        # ((x/h+n)^2+w^2), monotone in x/h. w here is the relative width.
        bounds = []
        for y in (x_lo/h_hi, x_hi/h_lo):
            bounds.append(math.prod((y+n)**2 / ((y+n)**2+w*w)
                                    for n in range(0 if zero_line else 1, 9)))
        return tuple(bounds)
    raise ValueError(name)


def amplitude_enclosure(square_endpoints):
    return (sqrt_enclosure(square_endpoints[0])[0],
            sqrt_enclosure(square_endpoints[1])[1])


def band_amplitude_upper(name, params, x_max_sq):
    # B increases to unity at corotation, while AQ and Drude increase with |k|.
    if name == "P-B":
        return ONE
    return amplitude_enclosure(amplitude_square(name, params, x_max_sq))[1]


def compare_sample(g, square):
    """Rational threshold decisions relative to the inherited numerical guard."""
    if (g-GUARD)**2 * square[0] > 1:
        return "fails"
    if (g+GUARD)**2 * square[1] <= 1:
        return "clears"
    return "unresolved"


def independent_modulus(name, params, x, x_sq):
    if name == "P-B":
        # Real definite integral, independent of the complex-log evaluation.
        attenuation = 32*math.log1p((x/32)**2)+2*x*math.atan2(32, x)
        return math.exp(-attenuation)
    lo, hi = amplitude_square(name, params, x_sq)
    return math.sqrt(float((lo+hi)/2))
