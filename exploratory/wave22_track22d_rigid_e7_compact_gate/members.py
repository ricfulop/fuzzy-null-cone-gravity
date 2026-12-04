"""Linear systems of the published model and seeded random members with integer coefficients.

The base B is a generic member of |B| on X (all Cox monomials of the class). The Weierstrass
coefficients f3, g5 are generic members of the ambient classes sigma_A + 4(F_sigma+F_E1+F_E2+F_F)
and sigma_A + 6(...). A member is fixed by an integer seed; coefficients are drawn uniformly
from [-COEFF, COEFF] minus {0}. Smoothness certificates over GF(p) for one integer member
imply smoothness of that member over Q (the singular scheme is proper over Z_(p)), hence of the
generic member of the family (smoothness is open in an irreducible parameter space).
"""
from __future__ import annotations

import random

import base

COEFF = 50


def systems(fan=None):
    fan = fan or base.fan_x()
    return {
        "B": fan.monomials(base.class_B(fan)),
        "f3": fan.monomials(base.class_f3(fan)),
        "g5": fan.monomials(base.class_g5(fan)),
    }


def random_member(seed, fan=None):
    fan = fan or base.fan_x()
    rng = random.Random(seed)
    out = {}
    for key, monos in systems(fan).items():
        coeffs = []
        for _ in monos:
            c = 0
            while c == 0:
                c = rng.randint(-COEFF, COEFF)
            coeffs.append(c)
        out[key] = list(zip(coeffs, monos))
    return out


def poly_string(terms, names):
    parts = []
    for c, e in terms:
        mon = "*".join(f"{n}^{k}" if k > 1 else n for n, k in zip(names, e) if k)
        parts.append(f"({c})" + (f"*{mon}" if mon else ""))
    return "+".join(parts) if parts else "0"


def split_B(terms, fan):
    """B = zA * P + wA * Q, returned as (P, Q) term lists on the A-coordinates (zA, wA dropped)."""
    iz, iw = fan.index("zA"), fan.index("wA")
    P, Q = [], []
    for c, e in terms:
        assert e[iz] + e[iw] == 1
        rest = tuple(x for i, x in enumerate(e) if i not in (iz, iw))
        (P if e[iz] == 1 else Q).append((c, rest))
    return P, Q


A_NAMES = ["u1", "u2", "u3", "u4", "u5", "u6", "u7"]
