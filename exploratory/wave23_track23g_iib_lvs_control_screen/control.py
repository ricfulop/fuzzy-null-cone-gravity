"""Independent arithmetic for diagonal LVS cycle sizes and certified comparisons."""
from fractions import Fraction
from math import pi, sqrt

ZETA_3 = 1.202056903159594
PI_BOUNDS = (Fraction("3.1415926"), Fraction("3.1415927"))
ZETA_BOUNDS = (Fraction("1.2020568"), Fraction("1.2020570"))


def chi_threshold(kappa, volume=2):
    """Magnitude of negative corrected Euler characteristic for equal tau."""
    return 4 * (2 * pi)**3 * volume**1.5 * sum(
        sqrt(2 / k) / 3 for k in kappa
    ) / ZETA_3


def symmetric_tau(chi, kappa):
    if chi >= 0:
        return None
    return 2 * (-chi / chi_threshold(kappa))**(2 / 3)


def cube_bounds(chi, kappa, count):
    """Bounds for tau_str cubed, identical diagonal divisors."""
    low_pi, high_pi = PI_BOUNDS
    low_zeta, high_zeta = ZETA_BOUNDS
    numerator = 9 * kappa * chi**2
    return (
        numerator * low_zeta**2 / (32 * count**2 * (2 * high_pi)**6),
        numerator * high_zeta**2 / (32 * count**2 * (2 * low_pi)**6),
    )


def stretch(chi, kappa, count):
    if chi is None:
        return "OPEN"
    if chi >= 0:
        return "FAIL"
    lower, upper = cube_bounds(chi, kappa, count)
    if lower >= 8:
        return "PASS"
    if upper < 8:
        return "FAIL"
    return "OPEN"


def family_verdict(rows, database_grade):
    if any(row["eligible"] and row["T1"] == row["T3"] == "PASS" for row in rows):
        return "REOPEN-CANDIDATE"
    if database_grade == "PASS":
        return "REOPEN-POSSIBLE"
    return "NO-REOPEN"
