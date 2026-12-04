"""Independent exact Wigner symbols for Track 18E (written from the Racah formulas).

This module does NOT import or copy Paper II's helpers. It is the second,
independent vertex implementation required by erratum 20:

* ``w3j000_sq(j1, j2, j3)``: exact (sign, square) of the 3j symbol (j1 j2 j3; 0 0 0)
  from the closed form for even J = j1 + j2 + j3.
* ``w6j_sq(two_a, ..., two_f)``: exact (sign, square) of the 6j symbol
  {a b c; d e f} from the Racah single-sum formula, with doubled arguments so
  half-integer spins are exact. All arithmetic is Python integers / Fractions.

Floats are produced with mpmath at ``DPS`` digits and only then rounded.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache

import mpmath as mp

DPS = 50


@lru_cache(maxsize=None)
def fact(n: int) -> int:
    if n < 0:
        raise ValueError("negative factorial")
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


def w3j000_sq(j1: int, j2: int, j3: int) -> tuple[int, Fraction]:
    """Return (sign, value**2) for the 3j symbol (j1 j2 j3; 0 0 0), integer j."""
    if j1 < 0 or j2 < 0 or j3 < 0:
        return 0, Fraction(0)
    if not (abs(j1 - j2) <= j3 <= j1 + j2):
        return 0, Fraction(0)
    J = j1 + j2 + j3
    if J % 2:
        return 0, Fraction(0)
    g = J // 2
    sq = Fraction(fact(J - 2 * j1) * fact(J - 2 * j2) * fact(J - 2 * j3), fact(J + 1))
    ratio = Fraction(fact(g), fact(g - j1) * fact(g - j2) * fact(g - j3))
    sign = -1 if (g % 2) else 1
    return sign, sq * ratio * ratio


def _tri_sq(ta: int, tb: int, tc: int) -> Fraction | None:
    """Delta(a b c)**2 with doubled arguments, or None if the triad is not allowed."""
    if (ta + tb + tc) % 2:
        return None
    s = (ta + tb + tc) // 2
    x, y, z = s - tc, s - tb, s - ta
    if x < 0 or y < 0 or z < 0:
        return None
    return Fraction(fact(x) * fact(y) * fact(z), fact(s + 1))


def w6j_sq(ta: int, tb: int, tc: int, td: int, te: int, tf: int) -> tuple[int, Fraction]:
    """Return (sign, value**2) of {a b c; d e f}, arguments doubled (2a, 2b, ...)."""
    tris = (
        _tri_sq(ta, tb, tc),
        _tri_sq(ta, te, tf),
        _tri_sq(td, tb, tf),
        _tri_sq(td, te, tc),
    )
    if any(t is None for t in tris):
        return 0, Fraction(0)
    pref_sq = tris[0] * tris[1] * tris[2] * tris[3]
    a1 = (ta + tb + tc) // 2
    a2 = (ta + te + tf) // 2
    a3 = (td + tb + tf) // 2
    a4 = (td + te + tc) // 2
    b1 = (ta + tb + td + te) // 2
    b2 = (tb + tc + te + tf) // 2
    b3 = (tc + ta + tf + td) // 2
    lo = max(a1, a2, a3, a4)
    hi = min(b1, b2, b3)
    total = Fraction(0)
    for t in range(lo, hi + 1):
        den = (
            fact(t - a1) * fact(t - a2) * fact(t - a3) * fact(t - a4)
            * fact(b1 - t) * fact(b2 - t) * fact(b3 - t)
        )
        term = Fraction(fact(t + 1), den)
        total += -term if (t % 2) else term
    if total == 0:
        return 0, Fraction(0)
    sign = 1 if total > 0 else -1
    return sign, total * total * pref_sq


def signed_sqrt(sign: int, sq: Fraction) -> mp.mpf:
    with mp.workdps(DPS):
        if sign == 0 or sq == 0:
            return mp.mpf(0)
        return sign * mp.sqrt(mp.mpf(sq.numerator) / mp.mpf(sq.denominator))


def w3j000(j1: int, j2: int, j3: int) -> mp.mpf:
    return signed_sqrt(*w3j000_sq(j1, j2, j3))


def w6j(ta: int, tb: int, tc: int, td: int, te: int, tf: int) -> mp.mpf:
    return signed_sqrt(*w6j_sq(ta, tb, tc, td, te, tf))


def vertex_coefficient(N: int, j1: int, j2: int) -> mp.mpf:
    """|C^(N)(j1, j2)| of Paper II Sec. 4 (scalar j1 x probe graviton j=2 -> graviton j2).

    C = (1/2) sqrt((2 j1 + 1) * 5 * (2 j2 + 1)) * (j1 2 j2; 0 0 0)
        * [ sqrt(N - 2) {j1 2 j2; jL jR jR} + sqrt(N + 2) {j1 2 j2; jR jL jL} ],
    with jL = (N + 1)/2 and jR = (N - 3)/2 (spin weight w = 2 monopole bundle),
    which is the parity-symmetrized contraction of Paper II Eq. (cubic_vertex).
    Returns 0 when the parity or triangle selection rules forbid the channel.
    """
    if (j1 + j2 + 2) % 2:
        return mp.mpf(0)
    if not (abs(j1 - j2) <= 2 <= j1 + j2):
        return mp.mpf(0)
    with mp.workdps(DPS):
        w3 = w3j000(j1, 2, j2)
        if w3 == 0:
            return mp.mpf(0)
        two_jl, two_jr = N + 1, N - 3
        s_minus = mp.sqrt(N - 2) * w6j(2 * j1, 4, 2 * j2, two_jl, two_jr, two_jr)
        s_plus = mp.sqrt(N + 2) * w6j(2 * j1, 4, 2 * j2, two_jr, two_jl, two_jl)
        pref = mp.sqrt((2 * j1 + 1) * 5 * (2 * j2 + 1)) * w3
        return abs(mp.mpf("0.5") * pref * (s_minus + s_plus))


def continuum_vertex_coefficient(j1: int, j2: int) -> mp.mpf:
    """N -> infinity limit used as a convergence target (spin-weighted Gaunt form).

    For large N, sqrt(N -/+ 2) {j1 2 j2; jL jR jR} -> (-1)^phase (j1 2 j2; 0 -2 2),
    so |C| -> sqrt((2j1+1) 5 (2j2+1)) |(j1 2 j2; 0 0 0) (j1 2 j2; 0 -2 2)|.
    Evaluated with mpmath's own 3j routine only as an external reference value.
    """
    with mp.workdps(DPS):
        from sympy.physics.wigner import wigner_3j

        w3a = wigner_3j(j1, 2, j2, 0, 0, 0)
        w3b = wigner_3j(j1, 2, j2, 0, -2, 2)
        val = mp.sqrt((2 * j1 + 1) * 5 * (2 * j2 + 1)) * mp.mpf(str(float(w3a))) * mp.mpf(str(float(w3b)))
        return abs(val)
