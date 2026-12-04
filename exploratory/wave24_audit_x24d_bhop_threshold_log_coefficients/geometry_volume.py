"""Kaehler volume of the Schoen quotient, ray slopes of the adjoint log, and the V1 wall.

Cover intersection ring (hep-th/0602073 Sec. 2): classes tau1, tau2, phi with
phi^2 = 0, tau_i phi = 3 tau_i^2, tau1^3 = tau2^3 = 0, tau1^2 tau2 = tau1 tau2^2 = 3.
Hence tau1 tau2 phi = 9 and tau_i^2 phi = 0.  The quotient divides cover numbers by |G| = 9.
"""
from fractions import Fraction as Q
from itertools import combinations, product

BASIS = ("tau1", "tau2", "phi")


def cover_triple(i, j, k):
    """Symmetric triple intersection on the cover, from the stated relations."""
    idx = sorted((i, j, k))
    counts = [idx.count(n) for n in range(3)]
    # Reduce phi*tau_a -> 3 tau_a^2 repeatedly; phi^2 = 0.
    t1, t2, ph = counts
    if ph >= 2:
        return Q(0)
    if ph == 1:
        if t1 == 1 and t2 == 1:
            return 3 * cover_triple(0, 0, 1)      # tau1 tau2 phi = 3 tau1^2 tau2
        if t1 == 2 or t2 == 2:
            return Q(0)                           # tau_a^2 phi = 3 tau_a^3 = 0
    if (t1, t2) in ((2, 1), (1, 2)):
        return Q(3)
    return Q(0)


def volume_poly():
    """J = x1 tau1 + x2 tau2 + y phi.  Return quotient volume J^3/(6*9) as {exponents: coeff}."""
    poly = {}
    for i, j, k in product(range(3), repeat=3):
        e = [0, 0, 0]
        for n in (i, j, k):
            e[n] += 1
        key = tuple(e)
        poly[key] = poly.get(key, Q(0)) + cover_triple(i, j, k)
    return {k: v / 54 for k, v in poly.items() if v}


def slope_rays():
    """For each nonempty subset S of (x1, x2, y) scaled as R^2: d ln V / d ln R = 2 maxdeg_S.
    The adjoint log is (1/6) ln V, so its coefficient of ln R is maxdeg_S / 3."""
    poly = volume_poly()
    names = {0: "E1", 1: "E2", 2: "P1"}
    out = {}
    for r in range(1, 4):
        for S in combinations(range(3), r):
            maxdeg = max(sum(e[n] for n in S) for e in poly)
            out["+".join(names[n] for n in S)] = Q(maxdeg, 3)
    return out


def slope_of_line_bundle(a1, a2, b, x1, x2, y):
    """mu(O(a1 tau1 + a2 tau2 + b phi)) = c1 . J^2 on the cover."""
    J = (x1, x2, y)
    c1 = (a1, a2, b)
    total = Q(0)
    for i, j, k in product(range(3), repeat=3):
        total += c1[i] * J[j] * J[k] * cover_triple(i, j, k)
    return total


def wall_identity_check():
    """mu(O(-2 tau1 + 2 tau2)) = 6 (x1 - x2)(x1 + x2 + 6 y): checked on a rational grid."""
    ok = True
    for x1, x2, y in product((Q(1), Q(2), Q(7, 3)), (Q(1), Q(5, 2), Q(4)), (Q(0), Q(1, 2), Q(3))):
        ok &= slope_of_line_bundle(-2, 2, 0, x1, x2, y) == 6 * (x1 - x2) * (x1 + x2 + 6 * y)
    return ok


def rays_and_stability():
    """V (stable for x1 < x2 at the BHOP point 3(2 tau1 + 3 tau2 + phi)) versus rays that
    scale a subset of coordinates.  A ray scaling x1 but not x2 eventually crosses x1 = x2."""
    slopes = slope_rays()
    stable_point = (Q(6), Q(9), Q(3))
    assert stable_point[0] < stable_point[1]
    keeps = {}
    for ray in slopes:
        parts = ray.split("+")
        grows1, grows2 = "E1" in parts, "E2" in parts
        keeps[ray] = not (grows1 and not grows2)
    max_all = max(slopes.values())
    max_stable = max(v for k, v in slopes.items() if keeps[k])
    return {"slopes": slopes, "keeps_x1_lt_x2": keeps, "max_slope_all": max_all,
            "max_slope_stable_rays": max_stable, "wall_identity": wall_identity_check()}


if __name__ == "__main__":
    print(volume_poly())
    print(rays_and_stability())
