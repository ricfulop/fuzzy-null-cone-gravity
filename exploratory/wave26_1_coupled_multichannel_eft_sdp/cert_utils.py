"""Shared lossless dyadic, exact-rational, and Arb helpers for Wave 26 Track W26-1."""
from __future__ import annotations

import math
from fractions import Fraction as Q
from typing import Any

from flint import arb, arb_poly, ctx, fmpq, fmpq_poly


def arb_from_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def q_from_fmpq(x: fmpq) -> Q:
    return Q(int(x.p), int(x.q))


def dyadic_from_man_exp(man: int, exp: int, direction: str) -> dict[str, Any]:
    q = Q(man << exp, 1) if exp >= 0 else Q(man, 1 << (-exp))
    f = float(q)
    if direction == "lower":
        while Q(f) > q or Q(repr(f)) > q:
            f = math.nextafter(f, -math.inf)
    elif direction == "upper":
        while Q(f) < q or Q(repr(f)) < q:
            f = math.nextafter(f, math.inf)
    else:
        raise ValueError(f"bad direction: {direction}")
    return {"man": str(man), "exp": int(exp), "float_outward": f}


def arb_to_dyadic_lower(x: arb) -> dict[str, Any]:
    lo = x.lower()
    assert lo.rad() == arb(0), f"Nonzero rad on lower(): {lo}"
    man, exp = lo.man_exp()
    return dyadic_from_man_exp(int(man), int(exp), "lower")


def arb_to_dyadic_upper(x: arb) -> dict[str, Any]:
    hi = x.upper()
    assert hi.rad() == arb(0), f"Nonzero rad on upper(): {hi}"
    man, exp = hi.man_exp()
    return dyadic_from_man_exp(int(man), int(exp), "upper")


def q_to_dyadic_outward(q: Q, direction: str) -> dict[str, Any]:
    old = ctx.dps
    ctx.dps = 80
    try:
        x = arb_from_q(q)
        return arb_to_dyadic_lower(x) if direction == "lower" else arb_to_dyadic_upper(x)
    finally:
        ctx.dps = old


def dyadic_to_q(entry: dict[str, Any]) -> Q:
    man = int(entry["man"])
    exp = int(entry["exp"])
    return Q(man << exp, 1) if exp >= 0 else Q(man, 1 << (-exp))


def exact_floor_cuberoot_q(val: Q) -> int:
    assert val > 0
    fl = val.numerator // val.denominator
    if fl == 0:
        return 0
    lo, hi = 1, 1
    while hi * hi * hi <= fl:
        lo = hi
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid * mid * mid <= fl:
            lo = mid
        else:
            hi = mid
    assert Q(lo**3) <= val < Q((lo + 1) ** 3)
    return lo


def exact_strict_lt_cuberoot_q(val: Q) -> int:
    """Largest integer B such that B^3 < val <= (B+1)^3."""
    assert val > 0
    b = exact_floor_cuberoot_q(val)
    if Q(b**3) == val:
        b -= 1
    assert Q(b**3) < val <= Q((b + 1) ** 3)
    return b


def jacobi_0b_fmpq_table(n_max: int, beta: int) -> dict[int, fmpq_poly]:
    """Exact fmpq_poly table of P_n^{(0, beta)}(1 - 2y) in y for n = 0..n_max."""
    z = fmpq_poly([1, -2])
    tab: dict[int, fmpq_poly] = {0: fmpq_poly([1])}
    if n_max >= 1:
        tab[1] = fmpq_poly([fmpq(1), fmpq(-(beta + 2))])
    for k in range(1, n_max):
        c1 = 2 * (k + 1) * (k + beta + 1) * (2 * k + beta)
        c2 = (2 * k + beta + 1) * (-beta * beta)
        c3 = (2 * k + beta) * (2 * k + beta + 1) * (2 * k + beta + 2)
        c4 = 2 * k * (k + beta) * (2 * k + beta + 2)
        tab[k + 1] = ((c2 + c3 * z) * tab[k] - c4 * tab[k - 1]) / fmpq(c1)
    return tab


def arb_poly_eval_box(poly: arb_poly, xlo: Q, xhi: Q) -> arb:
    """Exact C-level FLINT Taylor-centered interval evaluation on [xlo, xhi]."""
    xm = arb_from_q((xlo + xhi) / 2)
    rad = arb_from_q((xhi - xlo) / 2)
    shifted = poly(arb_poly([xm, arb(1)]))
    return shifted(arb(0, rad))


def convex_jacobi_weights_q(beta: int, n: int) -> list[Q]:
    """Exact positive rational weights gamma_r^{(beta)}(n) satisfying
    (1 - u)^beta P_n^{(0, beta)}(1 - 2u) = sum_{r=0}^beta gamma_r P_{n+r}(1 - 2u)."""
    cur: dict[int, Q] = {0: Q(1)}
    for b_cur in range(beta, 0, -1):
        nxt: dict[int, Q] = {}
        for sh, w in cur.items():
            m = n + sh
            w_up = w * Q(m + 1, 2 * m + b_cur + 1)
            w_stay = w * Q(m + b_cur, 2 * m + b_cur + 1)
            nxt[sh + 1] = nxt.get(sh + 1, Q(0)) + w_up
            nxt[sh] = nxt.get(sh, Q(0)) + w_stay
        cur = nxt
    out = [cur[r] for r in range(beta + 1)]
    assert sum(out) == Q(1) and all(g > 0 for g in out)
    return out
