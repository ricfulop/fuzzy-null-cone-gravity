"""Independent cubic benchmark and on-shell kinematics (Probe 5, V3).

Wigner 3j (all m = 0) and 6j symbols come from the Racah formulas, computed as
exact rationals times one square root; SymPy's wigner module is not used. The
probe-pair model is the 19E/X19F finite sector: one scalar of cost
f = k + j(j+1)/(2k) and one shear of cost z = k + (j-1)(j+2)/(2k), j >= 2,
k >= 1, coupled to the cost-3 probe with the signed parity-averaged angular
factor of the B = 6 bundle (spins 29/2 and 33/2), g = 0.08, energy cap
f + z <= B_ext = 26. The off-shell resolvent norm is
g^2 sum |v|^2 / (E - 3) with |v|^2 = factor^2 k_f k_z / (f z).
"""

from fractions import Fraction
from functools import lru_cache
from math import factorial

import mpmath as mp

mp.mp.dps = 50
SMALL, LARGE = Fraction(29, 2), Fraction(33, 2)
G_COUPLING = Fraction(2, 25)  # 0.08
PROBE_COST = Fraction(3)


def scalar_cost(j, k):
    return Fraction(k) + Fraction(j * (j + 1), 2 * k)


def shear_cost(j, k):
    return Fraction(k) + Fraction((j - 1) * (j + 2), 2 * k)


def _fact(x):
    """Factorial of a nonnegative integer-valued Fraction."""
    assert x.denominator == 1 and x >= 0, x
    return factorial(int(x))


def three_j_zero(j1, j2, j3):
    """(j1 j2 j3; 0 0 0) as (sign * rational_factor, rational_under_sqrt)."""
    J = j1 + j2 + j3
    if J % 2 or not abs(j1 - j2) <= j3 <= j1 + j2:
        return Fraction(0), Fraction(0)
    h = J // 2
    under = Fraction(factorial(J - 2 * j1) * factorial(J - 2 * j2) * factorial(J - 2 * j3),
                     factorial(J + 1))
    outer = Fraction((-1) ** h * factorial(h),
                     factorial(h - j1) * factorial(h - j2) * factorial(h - j3))
    return outer, under


def _triangle_sq(a, b, c):
    return Fraction(_fact(a + b - c) * _fact(a - b + c) * _fact(-a + b + c), _fact(a + b + c + 1))


def _triangle_ok(a, b, c):
    s = a + b + c
    return s.denominator == 1 and abs(a - b) <= c <= a + b


def six_j(a, b, c, d, e, f):
    """{a b c; d e f} as (rational sum, rational under sqrt) via the Racah formula."""
    a, b, c, d, e, f = (Fraction(x) for x in (a, b, c, d, e, f))
    triads = ((a, b, c), (a, e, f), (d, b, f), (d, e, c))
    if not all(_triangle_ok(*t) for t in triads):
        return Fraction(0), Fraction(0)
    under = Fraction(1)
    for t in triads:
        under *= _triangle_sq(*t)
    lo = max(a + b + c, a + e + f, d + b + f, d + e + c)
    hi = min(a + b + d + e, a + c + d + f, b + c + e + f)
    total = Fraction(0)
    t = lo
    while t <= hi:
        num = (-1) ** int(t) * _fact(t + 1)
        den = (_fact(t - a - b - c) * _fact(t - a - e - f) * _fact(t - d - b - f) * _fact(t - d - e - c)
               * _fact(a + b + d + e - t) * _fact(a + c + d + f - t) * _fact(b + c + e + f - t))
        total += Fraction(num, den)
        t += 1
    return total, under


def _value(pair):
    outer, under = pair
    return mp.mpf(outer.numerator) / outer.denominator * mp.sqrt(mp.mpf(under.numerator) / under.denominator)


def known_values():
    """Textbook spot checks of the Racah code."""
    return {
        "3j(2,2,2;000)^2 = 2/35": (lambda p: p[0] ** 2 * p[1])(three_j_zero(2, 2, 2)) == Fraction(2, 35),
        "3j(1,1,2;000)^2 = 2/15": (lambda p: p[0] ** 2 * p[1])(three_j_zero(1, 1, 2)) == Fraction(2, 15),
        "6j{1,1,1;1,1,1} = 1/6": mp.almosteq(_value(six_j(1, 1, 1, 1, 1, 1)), mp.mpf(1) / 6, 1e-40),
        "6j{1/2,1/2,1;1/2,1/2,0} = 1/2": mp.almosteq(
            _value(six_j(Fraction(1, 2), Fraction(1, 2), 1, Fraction(1, 2), Fraction(1, 2), 0)),
            mp.mpf(1) / 2, 1e-40),
        "6j{2,2,2;2,2,2} = -3/70": mp.almosteq(_value(six_j(2, 2, 2, 2, 2, 2)), mp.mpf(-3) / 70, 1e-40),
    }


@lru_cache(maxsize=None)
def angular(jf, jz):
    tj = _value(three_j_zero(jf, 2, jz))
    if tj == 0:
        return mp.mpf(0)
    s1 = _value(six_j(jf, 2, jz, LARGE, SMALL, SMALL))
    s2 = _value(six_j(jf, 2, jz, SMALL, LARGE, LARGE))
    return mp.sqrt(5 * (2 * jf + 1) * (2 * jz + 1)) * tj * (mp.sqrt(30) * s1 + mp.sqrt(34) * s2) / 2


def resolvent(j_cap, k_cap, cap=26):
    g2 = mp.mpf(G_COUPLING.numerator) ** 2 / G_COUPLING.denominator ** 2
    terms, edge, zero_pairs = [], None, 0
    for jf in range(2, j_cap + 1):
        for jz in range(2, j_cap + 1):
            fac = angular(jf, jz)
            if fac == 0:
                zero_pairs += 1
                continue
            for kf in range(1, k_cap + 1):
                f = scalar_cost(jf, kf)
                for kz in range(1, k_cap + 1):
                    z = shear_cost(jz, kz)
                    if f + z > cap:
                        continue
                    edge = f + z if edge is None else min(edge, f + z)
                    terms.append(g2 * fac ** 2 * kf * kz / (mp.mpf(f.numerator) / f.denominator
                                                            * mp.mpf(z.numerator) / z.denominator
                                                            * (mp.mpf((f + z - 3).numerator) / (f + z - 3).denominator)))
    return {"states": len(terms) + 1, "sigma_norm": float(mp.fsum(terms)), "edge": str(edge),
            "angular_zero_jpairs": zero_pairs}


def cost_floor(j_max=400, k_max=400):
    """Exhaustive minimum of single and pair costs, with the analytic floor 7/2 + 3."""
    fmin = min((scalar_cost(j, k), j, k) for j in range(2, j_max + 1) for k in range(1, k_max + 1))
    zmin = min((shear_cost(j, k), j, k) for j in range(2, j_max + 1) for k in range(1, k_max + 1))
    z_argmins = sorted((j, k) for j in range(2, 12) for k in range(1, 12) if shear_cost(j, k) == zmin[0])
    f_argmins = sorted((j, k) for j in range(2, 12) for k in range(1, 12) if scalar_cost(j, k) == fmin[0])
    # Analytic: 2k f - 7k = 2k^2 - 7k + j(j+1) >= (2k - 3)(k - 2) >= 0 and
    # 2k z - 6k = 2k^2 - 6k + (j-1)(j+2) >= 2(k - 1)(k - 2) >= 0 for integers k >= 1, j >= 2.
    analytic = all((2 * k - 3) * (k - 2) >= 0 and 2 * (k - 1) * (k - 2) >= 0 for k in range(1, 10000))
    return {"scalar_min": str(fmin[0]), "scalar_argmins": f_argmins,
            "shear_min": str(zmin[0]), "shear_argmins": z_argmins,
            "pair_min": str(fmin[0] + zmin[0]), "probe_cost": str(PROBE_COST),
            "pair_min_minus_probe": str(fmin[0] + zmin[0] - PROBE_COST),
            "scalar_alone_exceeds_probe": fmin[0] > PROBE_COST,
            "analytic_factor_nonneg_k_le_9999": analytic,
            "angular_2_2_nonzero": bool(angular(2, 2) != 0),
            "angular_2_2": float(angular(2, 2))}


@mp.workdps(50)
def run():
    b6 = resolvent(6, 19)
    natural = resolvent(31, 26)
    return {"racah_spot_checks": known_values(), "benchmark_B6": b6, "natural_caps": natural,
            "kinematics": cost_floor(),
            "benchmark_target": 0.16047711694015063, "benchmark_states_target": 2497,
            "natural_target": 0.17872644791821882, "natural_states_target": 3277,
            "benchmark_abs_diff": abs(b6["sigma_norm"] - 0.16047711694015063),
            "natural_abs_diff": abs(natural["sigma_norm"] - 0.17872644791821882)}


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1))
