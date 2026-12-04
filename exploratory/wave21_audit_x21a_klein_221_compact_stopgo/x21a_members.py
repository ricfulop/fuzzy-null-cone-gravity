"""Explicit members of the 2+2+1 family on the quadric for each lift type.

The type-A "21A witness" is Track 21A's printed witness (reproduce.py, function
marked_coordinates, commit 18958160920e221f2de68a97f4c4afd126867b79), copied as
data only and homogenized here; no 21A code is imported or executed.
"""

from sympy import expand, symbols

from x21a_core import (LIFT_TYPES, lift_characters, random_eigen_section, rng_for, u0, u1, v0, v1)

CHI1, CHI2 = (8, 7), (4, 4)
BIDEG = {"a1": (4, 3), "a4": (0, 0), "a5": (2, 2), "a6": (4, 4), "a7": (0, 1), "a8": (2, 3),
         "c": (2, 0)}


def homog(expr_xy, a, b):
    x, y = symbols("x y")
    return expand(u0**a * v0**b * expr_xy.subs({x: u1 / u0, y: v1 / v0}, simultaneous=True))


def witness_21a():
    x, y = symbols("x y")
    affine = {
        "a1": 1 + 2*y + 3*y**2 + 5*y**3 + x**2*(2 - y + y**3) + x**4*(4 + y + 2*y**3),
        "a4": 1 + 0 * x,
        "a5": x*(1 + y + y**2),
        "a6": 2 + y + y**2 + 2*y**4 + x**2*(3 - y + y**4) + x**4*(1 + y**3 + y**4),
        "a7": 1 + y,
        "a8": x*(1 - y + 2*y**2 + 3*y**3),
        "c": x,
    }
    return {name: homog(expr, *BIDEG[name]) for name, expr in affine.items()}


def random_member(kind, seed):
    """Random eigen-member of the given lift type (a4 = 1, a7 = v0 for a flipped v-ruling)."""
    t = LIFT_TYPES[kind]
    eu, ev, lam = t["eu"], t["ev"], t["lam"]
    chars, pw, rho = lift_characters(eu, ev, lam)
    rng = rng_for(seed)
    sec = {}
    for name in ("a1", "a5", "a6", "a8", "c"):
        a, b = BIDEG[name]
        sec[name] = random_eigen_section(a, b, eu, ev, chars[name], rng)
    sec["a4"] = 1 + 0 * u0
    if ev == -1:
        sec["a7"] = v0 if chars["a7"] == 1 else v1
    else:
        sec["a7"] = expand(rng.randint(1, 5) * v0 + rng.randint(1, 5) * v1)
    return sec, {"eu": eu, "ev": ev, "lam": lam, "pw": pw, "rho": rho, "chars": chars}


def ordered(sec):
    return [sec[n] for n in ("a1", "a4", "a5", "a6", "a7", "a8", "c")]
