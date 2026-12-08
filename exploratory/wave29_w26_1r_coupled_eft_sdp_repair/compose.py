"""Cell composition for the repaired coupled witnesses.

Shared by the zero-cutoff engine (w2r_engine.py) and the finite-IR corridor
(c2_finite_ir.py).  A cell carries channel-level bounds in one common
coordinate B = (2J+1) sqrt(x) and one scaling (raw, or multiplied by B^3).
The composition applies the A3b Compton residue weight a(p) = (3/4)(1 - p^2):

    d1 = (1/4 + 3x/4) I2 + (3/4) K2        (lambda = -1 h-gamma diagonal)
    d3 = (1/4) K3 + (3/4)(1 - x) I3          (lambda = +3 h-gamma diagonal)

and certifies positive definiteness through Schur pivots.  For a symmetric
matrix the leading principal minors are positive exactly when every pivot of
the LDL^T factorisation is positive, so each pivot is bounded below with
outward-rounded Arb arithmetic from diagonal lower bounds and off-diagonal
magnitude upper bounds.  The 5x5 pivot uses an upper bound on the inverse of
the previous pivot, never a lower bound on a minor in a subtracted term.
"""
from __future__ import annotations

from fractions import Fraction as Q
from typing import Any

from flint import arb

ZERO = arb(0)


def a_of_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def qlo(x: arb) -> str:
    """Exact dyadic rational (as 'p/q') of the lower endpoint of x."""
    man, exp = x.lower().man_exp()
    man, exp = int(man), int(exp)
    v = Q(man << exp) if exp >= 0 else Q(man, 1 << (-exp))
    return f"{v.numerator}/{v.denominator}"


def qhi(x: arb) -> str:
    man, exp = x.upper().man_exp()
    man, exp = int(man), int(exp)
    v = Q(man << exp) if exp >= 0 else Q(man, 1 << (-exp))
    return f"{v.numerator}/{v.denominator}"


def aq(s: str | None) -> arb | None:
    return None if s is None else a_of_q(Q(s))


def _lin_lb(c_lo: arb, c_hi: arb, v_lb: arb) -> arb:
    """Lower bound of c * v over c in [c_lo, c_hi] (c_lo >= 0) when v >= v_lb."""
    return min((c_lo * v_lb).lower(), (c_hi * v_lb).lower())


def d1_lb(x_lo: arb, x_hi: arb, i2: arb, k2: arb) -> arb:
    c_lo = arb(1) / 4 + arb(3) * x_lo / 4
    c_hi = arb(1) / 4 + arb(3) * x_hi / 4
    return (_lin_lb(c_lo, c_hi, i2) + (arb(3) / 4 * k2).lower()).lower()


def d3_lb(x_lo: arb, x_hi: arb, k3: arb, i3: arb) -> arb:
    c_lo = arb(3) / 4 * (arb(1) - x_hi)
    c_hi = arb(3) / 4 * (arb(1) - x_lo)
    return ((arb(1) / 4 * k3).lower() + _lin_lb(c_lo, c_hi, i3)).lower()


def pivots(dim: int, m11: arb, m22: arb, rho: arb, m33: arb = ZERO, m44: arb = ZERO, m55: arb = ZERO,
           m13: arb = ZERO, m24: arb = ZERO, m34: arb = ZERO, m45: arb = ZERO) -> tuple[bool, list[arb]]:
    """Schur pivots of the C=+1 block with links (1,2) [via rho], (1,3), (2,4), (3,4), (4,5).

    Inputs: diagonal lower bounds, off-diagonal magnitude upper bounds and an
    upper bound rho on |m12| / sqrt(m11 m22).  Returns (all pivots > 0, pivots).
    """
    if not (m11 > 0 and m22 > 0) or not (rho.upper() < 1):
        return False, [m11.lower(), m22.lower()]
    om = (arb(1) - rho.upper() * rho.upper()).lower()
    piv = [m11.lower(), (m22 * om).lower()]
    if dim == 2:
        return bool(piv[0] > 0 and piv[1] > 0), piv
    s33 = (m33 - m13.upper() * m13.upper() / (m11 * om)).lower()
    s44 = (m44 - m24.upper() * m24.upper() / (m22 * om)).lower()
    s34 = (m34.upper() + m13.upper() * m24.upper() * rho.upper() / ((m11 * m22).sqrt() * om)).upper()
    piv.append(s33)
    if not s33 > 0:
        return False, piv
    sig = (s44 - s34 * s34 / s33).lower()
    piv.append(sig)
    if dim == 4:
        return bool(all(p > 0 for p in piv)), piv
    if not sig > 0:
        return False, piv
    tau = (m55 - m45.upper() * m45.upper() / sig).lower()
    piv.append(tau)
    return bool(all(p > 0 for p in piv)), piv


def two_by_two(h11: arb, h22: arb, h12: arb) -> tuple[bool, list[arb]]:
    if not h11 > 0:
        return False, [h11.lower()]
    p2 = (h22 - h12.upper() * h12.upper() / h11).lower()
    return bool(p2 > 0), [h11.lower(), p2]


def compose_cell(cell: dict[str, Any], weights: dict[str, Q], dim: int,
                 pert: dict[str, arb] | None = None) -> dict[str, Any]:
    """Compose one cell.  ``pert`` maps ingredient names to perturbation magnitudes in the
    cell's own scaling; they are subtracted from diagonal ingredients (finite-IR corridor)."""
    pert = pert or {}
    w = {k: a_of_q(weights.get(k, Q(0))) for k in ("w_hg", "w_hh", "w_psipsi", "w_hpsi", "d_flip", "d_13", "d_24", "d_34", "d_45")}
    ing = cell["ing"]
    J = cell.get("J")
    x_lo, x_hi = aq(cell["x_lo"]), aq(cell["x_hi"])

    def lb(name: str) -> arb | None:
        v = aq(ing.get(name))
        if v is None:
            return None
        return (v - pert.get(name, ZERO)).lower()

    def ub(name: str) -> arb:
        v = aq(ing.get(name))
        return ZERO if v is None else v

    out: dict[str, Any] = {"ok": True, "pivots": {}}
    fails: list[str] = []

    # C = -1 h-gamma block (J >= 1 for lambda=-1, J >= 3 for lambda=+3).
    i2, k2 = lb("I2"), lb("K2")
    if i2 is not None and k2 is not None:
        h11 = (w["w_hg"] * d1_lb(x_lo, x_hi, i2, k2) - w["d_24"] * ub("u24_hg")).lower()
        k3, i3 = lb("K3"), lb("I3")
        if k3 is not None and i3 is not None:
            h22 = (w["w_hg"] * d3_lb(x_lo, x_hi, k3, i3) - w["d_13"] * ub("u13_hg")).lower()
            h12 = (w["d_flip"] * ub("H12_flip")).upper()
            ok, pv = two_by_two(h11, h22, h12)
        else:
            ok, pv = bool(h11 > 0), [h11]
        out["pivots"]["hgamma"] = pv
        if not ok:
            fails.append("hgamma")

    # Half-integer h-psi sector absorbing the (4,5) u-cut.
    if dim == 5 and ing.get("P3") is not None:
        fh = (w["w_hpsi"] * lb("P3") - w["d_45"] * ub("u45_hpsi")).lower()
        out["pivots"]["hpsi"] = [fh]
        if not fh > 0:
            fails.append("hpsi")

    # C = +1 block (even J, or the zone-level tail cells).
    if cell.get("plus_block", False):
        m11 = (aq(ing["m11"]) - pert.get("m11", ZERO)).lower()
        m22v = ing.get("m22")
        if J == 0:
            piv = [m11]
            ok = bool(m11 > 0)
            if dim >= 4:
                m33 = (w["w_hh"] * lb("H0")).lower()
                m13 = (w["d_13"] * ub("M13_s")).upper()
                p2 = (m33 - m13 * m13 / m11).lower() if m11 > 0 else arb(-1)
                piv.append(p2)
                ok = ok and bool(p2 > 0)
            out["pivots"]["plus"] = piv
            if not ok:
                fails.append("plus")
        else:
            m22 = (aq(m22v) - pert.get("m22", ZERO)).lower()
            rho = aq(ing["rho"])
            if rho is not None and rho > 0:
                d11 = pert.get("m11", ZERO)
                d22 = pert.get("m22", ZERO)
                if d11 != ZERO or d22 != ZERO:
                    r1 = (arb(1) - d11 / aq(ing["m11"])).lower()
                    r2 = (arb(1) - d22 / aq(m22v)).lower()
                    rho = (rho / (r1 * r2).sqrt()).upper() if (r1 > 0 and r2 > 0) else arb(2)
            if J == 2 and dim >= 4:
                m33 = (w["w_hh"] * lb("H0")).lower()
                m13 = (w["d_13"] * ub("M13_s")).upper()
                ok, pv = pivots(4, m11, m22, rho, m33, arb(1), ZERO, m13, ZERO, ZERO, ZERO)
                pv = pv[:3]
                ok = bool(len(pv) == 3 and all(p > 0 for p in pv))
                if dim == 5:
                    m55 = (w["w_psipsi"] * lb("I2")).lower()
                    pv.append(m55)
                    ok = ok and bool(m55 > 0)
            elif dim == 2:
                ok, pv = pivots(2, m11, m22, rho)
            else:
                m33 = (w["w_hh"] * lb("H0")).lower()
                m44 = (w["w_hh"] * lb("H4")).lower()
                m55 = (w["w_psipsi"] * lb("I2")).lower() if dim == 5 else ZERO
                ok, pv = pivots(dim, m11, m22, rho, m33, m44, m55,
                                (w["d_13"] * ub("M13_s")).upper(), (w["d_24"] * ub("M24_s")).upper(),
                                (w["d_34"] * ub("M34_s")).upper(), (w["d_45"] * ub("M45_s")).upper() if dim == 5 else ZERO)
            out["pivots"]["plus"] = pv
            if not ok:
                fails.append("plus")

    out["ok"] = not fails
    out["fails"] = fails
    allp = [p for v in out["pivots"].values() for p in v]
    out["min_pivot"] = min(allp) if allp else None
    return out
