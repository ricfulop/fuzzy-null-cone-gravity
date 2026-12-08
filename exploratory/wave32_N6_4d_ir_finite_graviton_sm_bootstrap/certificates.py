"""Exact Wigner coefficients and Arb enclosures for the conditional cone control."""

from fractions import Fraction
from functools import cache
from math import factorial

from flint import arb, ctx, fmpq

BITS = 384
ROUNDED_DIGITS = 95

# Twice helicity differences, ordered channel convention.
CHANNELS = {
    "hh": (0, 0, 8, -8),
    "h_gamma": (2, 6, -6, -2),
    "h_phi": (4, -4),
    "h_psi": (3, 5, -5, -3),
    "gamma_gamma": (0, 4, -4),
    "phi_phi": (0,),
    "psi_psibar": (0, 2, -2),
}


def ball(value):
    number = Fraction(value)
    return arb(fmpq(number.numerator, number.denominator))


@cache
def wigner(j2, m2, n2):
    """d[m,n] for exp(-i*theta*J_y), with u=tan(theta/2).

    Return d = sqrt(radicand) * sum(c*u**k)/(1+u**2)**j.
    Indices are doubled so fermion channels use the same exact formula.
    """
    if j2 < 0 or any(abs(index) > j2 or (j2 - index) % 2 for index in (m2, n2)):
        raise ValueError("Inadmissible angular indices")
    jm, jminusm = (j2 + m2) // 2, (j2 - m2) // 2
    jn, jminusn = (j2 + n2) // 2, (j2 - n2) // 2
    diff = (m2 - n2) // 2
    prefactor = factorial(jm) * factorial(jminusm) * factorial(jn) * factorial(jminusn)
    coefficients = {}
    for k in range(max(0, -diff), min(jn, jminusm) + 1):
        denom = factorial(jn - k) * factorial(k) * factorial(diff + k) * factorial(jminusm - k)
        coefficients[diff + 2 * k] = Fraction((-1) ** ((diff + k) % 2), denom)
    return prefactor, coefficients


def reduced_at(j2, m2, n2, u):
    """Exact rational evaluation before the common positive radical."""
    radicand, coefficients = wigner(j2, m2, n2)
    numerator = sum((coefficient * u**power for power, coefficient in coefficients.items()), Fraction())
    denominator_squared = (1 + u*u)**j2
    return numerator, Fraction(radicand) / denominator_squared


def wigner_value(j2, m2, n2, u):
    coefficient, radicand = reduced_at(j2, m2, n2, u)
    return ball(coefficient) * ball(radicand).sqrt()


def wigner_square(j2, m2, n2, u):
    coefficient, radicand = reduced_at(j2, m2, n2, u)
    return coefficient**2 * radicand


def angular_rows():
    checks = [("hh", 8, 0, 0), ("hh", 8, 8, 8), ("hh", 8, 8, -8)]
    for channel in ("h_gamma", "h_phi", "h_psi"):
        helicities = CHANNELS[channel]
        checks.extend((channel, max(map(abs, helicities)), m, n)
                      for m, n in ((helicities[0], helicities[0]),
                                   (helicities[0], helicities[-1]),
                                   (helicities[0], helicities[1])))
    rows = []
    for (channel, j2, m2, n2) in dict.fromkeys(checks):
        coefficient, radicand = reduced_at(j2, m2, n2, Fraction(1, 2))
        rows.append({"channel": channel, "two_J": j2, "two_m": m2, "two_n": n2,
                     "u": "1/2", "coefficient": str(coefficient), "radicand": str(radicand)})
    return rows


def norm_squares(j, u):
    """Exact squares of a neutral-sector angular probe's two test vectors."""
    entries = {m2: wigner_square(2*j, m2, 0, u) for m2 in (0, 2, 4, 8)}
    # Two hh equal-helicity labels, one opposite-helicity label; distinct rows for matter.
    return 2*entries[0] + entries[8], entries[0] + entries[2] + entries[4]


def derivative_square(j, m2, u):
    numerator, radicand = reduced_at(2*j, m2, 0, u)
    _, polynomial = wigner(2*j, m2, 0)
    derivative = sum((k*c*u**(k-1) for k, c in polynomial.items() if k), Fraction())
    return (derivative - 2*j*u*numerator/(1+u*u))**2 * radicand


def certify_point(j, u, a2, b2):
    """Check the rank-one primal and dual using their normalized factors."""
    if not a2 or not b2:
        return arb(0)
    entries = {m: wigner_value(2*j, m, 0, u) for m in (0, 2, 4, 8)}
    a, b = (entries[0], entries[0], entries[8]), (entries[4], entries[0], entries[2])
    na, nb = ball(a2).sqrt(), ball(b2).sqrt()
    ah, bh = [v/na for v in a], [v/nb for v in b]
    alpha = na*nb
    # S is ah*bh^T. These factors certify S^T S = bh*bh^T and make
    # the loss I - bh*bh^T a projector. The dual factor is (ah,-bh).
    unit_a, unit_b = sum(v*v for v in ah), sum(v*v for v in bh)
    primal = sum(v*w for v, w in zip(a, ah, strict=True)) * sum(
        v*w for v, w in zip(b, bh, strict=True))
    dual = alpha*(unit_a+unit_b)/2
    for error in (unit_a-1, unit_b-1, primal-alpha, dual-alpha):
        if not error.contains(0) or not error.abs_upper() < ball(Fraction(1, 10**95)):
            raise ArithmeticError("Rank-one certificate identity failed")
    return alpha


def rational_ball_endpoints(value):
    """Round rigorous dyadic endpoints outward onto a decimal grid."""
    scale = 10**ROUNDED_DIGITS
    lower = int((value * scale).lower().floor().unique_fmpz())
    upper = int((value * scale).upper().ceil().unique_fmpz())
    return Fraction(lower, scale), Fraction(upper, scale)


def cone_cell(j, count, index):
    lo, hi = Fraction(index, count), Fraction(index + 1, count)
    center = (lo + hi) / 2
    a2, b2 = norm_squares(j, center)
    # For a fixed point: primal rank-one S and dual rank-one multiplier
    # have exact equal objectives, squared value a2*b2.
    support = certify_point(j, center, a2, b2)
    lower, upper = rational_ball_endpoints(support)
    # d/du = theta' d/dtheta, and |theta'| and |theta''| are both <= 2.
    # Projections have norms sqrt(2) and 1, respectively. Integrate the
    # Taylor remainder via the second derivative norm bound 4J^2 + 2J.
    slopes = {m2: derivative_square(j, m2, center) for m2 in (0, 2, 4, 8)}
    radius = ball(Fraction(1, 2*count))
    remainder = radius**2 * (2*j*j + j)
    root_two = arb(2).sqrt()
    a_radius = radius*ball(2*slopes[0]+slopes[8]).sqrt() + root_two*remainder
    b_radius = radius*ball(slopes[0]+slopes[2]+slopes[4]).sqrt() + remainder
    a_mid, b_mid = ball(a2).sqrt(), ball(b2).sqrt()
    a_lo = max(Fraction(), rational_ball_endpoints(a_mid-a_radius)[0])
    b_lo = max(Fraction(), rational_ball_endpoints(b_mid-b_radius)[0])
    a_hi = min(Fraction(3, 2), rational_ball_endpoints(a_mid+a_radius)[1])
    b_hi = min(Fraction(1), rational_ball_endpoints(b_mid+b_radius)[1])
    x_lo = 2*lo**2 / (1+lo**2)
    x_hi = 2*hi**2 / (1+hi**2)
    return {
        "index": index,
        "midpoint_support_squared": str(a2*b2),
        "point_lower": str(lower),
        "point_upper": str(upper),
        "cell_lower": str(a_lo*b_lo),
        "cell_upper": str(a_hi*b_hi),
        "delta_x": str(x_hi - x_lo),
    }


def coupled_controls(spin_caps, grids):
    ctx.prec = BITS
    rows = []
    for j in range(4, max(spin_caps) + 1, 2):
        previous = (Fraction(0), Fraction(3, 2))
        for count in grids:
            cells = [cone_cell(j, count, i) for i in range(count)]
            totals = tuple(sum((Fraction(cell[key])*Fraction(cell["delta_x"]) for cell in cells), Fraction())
                           for key in ("cell_lower", "cell_upper"))
            bounded = max(previous[0], totals[0]), min(previous[1], totals[1])
            if bounded[0] > bounded[1]:
                raise ArithmeticError("Inconsistent refined support enclosure")
            rows.append({"orbital_J": j, "energy_cells": count, "lower": str(bounded[0]),
                         "upper": str(bounded[1]), "cells": cells})
            previous = bounded
    return rows


def soft_controls():
    # Exact two-outcome compression controls. Identity energy measurement can
    # have the same deterministic data under both amplitudes on the hard space.
    return {
        "commuting_rephasing": {
            "S_elastic": ["1", "-1"],
            "Im_F": ["0", "1"],
            "same_energy_correlators": True,
            "elastic_operator_distance": "2",
            "minimax_distance_to_an_energy_only_reconstruction": "1",
        },
        "weighted_loss": [
            {"energy_floor": str(Fraction(1, 10**k)), "gram": "1",
             "soft_weighted_gram": str(Fraction(1, 10**k))}
            for k in range(1, 9)
        ],
        "sharp_slack_bound_both_contractions": [
            {"S_distance": str(delta), "loss_distance": str(delta*(2-delta))}
            for delta in (Fraction(1, 100), Fraction(1, 10), Fraction(1, 4),
                          Fraction(1, 2), Fraction(1))
        ],
    }
