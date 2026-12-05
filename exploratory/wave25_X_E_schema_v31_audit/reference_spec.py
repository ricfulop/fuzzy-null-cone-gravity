"""Independent exact-rational (Fraction) specification for Wave 25 E-Schema v3.1.0.

Zero imports from the audited target (`exploratory/wave25_E_survival_schema`).
"""
from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
from typing import Any

LEE_ALPHA_MIN = Fraction(1, 1)
LEE_LAMBDA_MIN_OPEN = Fraction(386, 10)  # 38.6 um (strict lower bound)
LEE_LAMBDA_MAX_CLOSED = Fraction(100, 1)  # 100 um (inclusive upper bound)


def to_exact_fraction(value: Any) -> Fraction:
    """Convert strict int/Decimal/str (never bool or float) to exact Fraction."""
    if isinstance(value, bool):
        raise TypeError("bool is not a valid numeric value")
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"Non-finite Decimal rejected: {value}")
        return Fraction(value)
    if isinstance(value, str):
        d = Decimal(value)
        if not d.is_finite():
            raise ValueError(f"Non-finite numeric string rejected: {value}")
        return Fraction(d)
    raise TypeError(f"Unsupported non-exact type for exact spec: {type(value).__name__}")


def classify_lee_box_exact(
    alpha_lo: Fraction | None,
    alpha_hi: Fraction | None,
    lambda_lo: Fraction | None,
    lambda_hi: Fraction | None,
) -> tuple[str, str]:
    """Exact 2D box trichotomy against R = [1, +inf) x (38.6, 100].

    Returns (relation, schema_status):
      - ('invalid_domain', 'unresolved') if alpha_lo is None or <= 0 or lambda_lo is None or <= 0
      - ('invalid_interval', 'unresolved') if lo > hi on either axis
      - ('contained', 'incompatible') iff B subseteq R
      - ('disjoint', 'open_not_excluded_by_bounded_window') iff B cap R = empty
      - ('partial_overlap', 'unresolved') otherwise
    """
    if alpha_lo is not None and alpha_hi is not None and alpha_lo > alpha_hi:
        return ("invalid_interval", "unresolved")
    if lambda_lo is not None and lambda_hi is not None and lambda_lo > lambda_hi:
        return ("invalid_interval", "unresolved")
    if lambda_lo is None or lambda_lo <= 0:
        return ("invalid_domain", "unresolved")
    if alpha_lo is None or alpha_lo <= 0:
        return ("invalid_domain", "unresolved")

    # Box B = [alpha_lo, alpha_hi] x [lambda_lo, lambda_hi] (hi=None means +inf)
    # R = [1, +inf) x (38.6, 100]
    alpha_disjoint = alpha_hi is not None and alpha_hi < LEE_ALPHA_MIN
    lambda_disjoint = (
        (lambda_hi is not None and lambda_hi <= LEE_LAMBDA_MIN_OPEN)
        or (lambda_lo > LEE_LAMBDA_MAX_CLOSED)
    )
    if alpha_disjoint or lambda_disjoint:
        return ("disjoint", "open_not_excluded_by_bounded_window")

    alpha_contained = alpha_lo >= LEE_ALPHA_MIN
    lambda_contained = (
        lambda_hi is not None
        and lambda_lo > LEE_LAMBDA_MIN_OPEN
        and lambda_hi <= LEE_LAMBDA_MAX_CLOSED
    )
    if alpha_contained and lambda_contained:
        return ("contained", "incompatible")

    return ("partial_overlap", "unresolved")


def exact_comparison_outcome(
    lhs_lo: Fraction | None,
    lhs_hi: Fraction | None,
    operator: str,
    rhs: Fraction | tuple[Fraction, Fraction],
    *,
    lhs_is_null: bool = False,
) -> str:
    """Exact rational comparison semantics with D2-01 strict-bound contact -> unresolved."""
    if lhs_is_null:
        return "unresolved"
    if lhs_lo is None and lhs_hi is None:
        raise ValueError("Interval must have at least one finite endpoint")
    if lhs_lo is not None and lhs_hi is not None and lhs_lo > lhs_hi:
        raise ValueError("Inverted interval")

    if operator in {"in", "not_in"}:
        assert isinstance(rhs, tuple) and len(rhs) == 2
        r0, r1 = rhs
        if r0 > r1:
            raise ValueError("Inverted rhs range")
        if operator == "in":
            if lhs_lo is not None and lhs_hi is not None and lhs_lo >= r0 and lhs_hi <= r1:
                return "satisfied"
            if (lhs_hi is not None and lhs_hi < r0) or (lhs_lo is not None and lhs_lo > r1):
                return "violated"
            return "unresolved"
        else:
            if (lhs_hi is not None and lhs_hi < r0) or (lhs_lo is not None and lhs_lo > r1):
                return "satisfied"
            if lhs_lo is not None and lhs_hi is not None and lhs_lo >= r0 and lhs_hi <= r1:
                return "violated"
            return "unresolved"

    assert isinstance(rhs, Fraction)
    if operator == "<":
        if lhs_hi is not None and lhs_hi < rhs:
            return "satisfied"
        if lhs_lo is not None and lhs_lo > rhs:
            return "violated"
        return "unresolved"
    if operator == "<=":
        if lhs_hi is not None and lhs_hi <= rhs:
            return "satisfied"
        if lhs_lo is not None and lhs_lo > rhs:
            return "violated"
        return "unresolved"
    if operator == ">":
        if lhs_lo is not None and lhs_lo > rhs:
            return "satisfied"
        if lhs_hi is not None and lhs_hi < rhs:
            return "violated"
        return "unresolved"
    if operator == ">=":
        if lhs_lo is not None and lhs_lo >= rhs:
            return "satisfied"
        if lhs_hi is not None and lhs_hi < rhs:
            return "violated"
        return "unresolved"
    if operator == "=":
        if lhs_lo is not None and lhs_hi is not None and lhs_lo == lhs_hi and lhs_lo == rhs:
            return "satisfied"
        if (lhs_hi is not None and lhs_hi < rhs) or (lhs_lo is not None and lhs_lo > rhs):
            return "violated"
        return "unresolved"
    raise ValueError(f"Unsupported operator: {operator}")
