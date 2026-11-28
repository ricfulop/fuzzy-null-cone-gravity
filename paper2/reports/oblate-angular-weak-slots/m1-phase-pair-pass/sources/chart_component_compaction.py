"""Strict component compaction on QQ(I)(x, sqrt(1-x**2)).

This module is for diagnostic component arithmetic only.  It allows removable
or coordinate poles in tensor components, but it does not certify final scalar
regularity on the integration chart; assembled densities still go through the
exporter's post-cancellation endpoint/interior pole guard.
"""

from __future__ import annotations

import sympy as sp


class UnsupportedChartComponent(ValueError):
    """Raised when a component leaves QQ(I)(x, sqrt(1-x**2))."""


def canonicalize_half_pow_bases(expression: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """Normalize polynomial bases of half-integer powers before d matching."""
    return sp.sympify(expression).replace(
        lambda term: (
            term.is_Pow
            and term.exp.is_Rational
            and term.exp.q == 2
            and term.base.is_polynomial(x)
        ),
        lambda term: sp.Pow(sp.expand(term.base), term.exp),
    )


def _reject_unsupported(expression: sp.Expr, x: sp.Symbol, root: sp.Symbol) -> None:
    if expression.has(sp.Float, sp.nan, sp.zoo, sp.oo, -sp.oo):
        raise UnsupportedChartComponent("nonexact or nonfinite chart component")
    if expression.has(sp.Abs):
        raise UnsupportedChartComponent("unsupported Abs in chart component")
    if expression.free_symbols - {x, root}:
        raise UnsupportedChartComponent(
            "unsupported chart symbols: "
            f"{sorted(str(s) for s in expression.free_symbols - {x, root})}"
        )
    for term in sp.preorder_traversal(expression):
        if isinstance(term, sp.Function):
            raise UnsupportedChartComponent(f"unsupported chart function: {term}")
        if term.is_Pow and term.exp.is_Rational and not term.exp.is_Integer:
            raise UnsupportedChartComponent(f"unsupported chart radical: {term}")


def _linear_mod_root(
    expression: sp.Expr,
    root: sp.Symbol,
    d: sp.Expr,
) -> tuple[sp.Expr, sp.Expr]:
    try:
        poly = sp.Poly(sp.expand(expression), root)
    except Exception as exc:
        raise UnsupportedChartComponent(
            f"expression is not polynomial in the chart root: {expression}"
        ) from exc
    even = sp.S.Zero
    odd = sp.S.Zero
    for (power,), coefficient in poly.terms():
        reduced = coefficient * d ** (power // 2)
        if power % 2:
            odd += reduced
        else:
            even += reduced
    return sp.expand(even), sp.expand(odd)


def _validate_qq_i_rational(value: sp.Expr, x: sp.Symbol) -> None:
    if value.has(sp.Float, sp.nan, sp.zoo, sp.oo, -sp.oo):
        raise UnsupportedChartComponent(f"nonexact or nonfinite coefficient: {value}")
    if value.has(sp.Abs):
        raise UnsupportedChartComponent(f"unsupported Abs in coefficient: {value}")
    if value.free_symbols - {x}:
        raise UnsupportedChartComponent(
            "unsupported coefficient symbols: "
            f"{sorted(str(s) for s in value.free_symbols - {x})}"
        )
    for term in sp.preorder_traversal(value):
        if isinstance(term, sp.Function):
            raise UnsupportedChartComponent(f"unsupported coefficient function: {term}")
        if term.is_Pow and term.exp.is_Rational and not term.exp.is_Integer:
            raise UnsupportedChartComponent(f"unsupported coefficient radical: {term}")
    numerator, denominator = sp.fraction(sp.together(value))
    field = sp.QQ.algebraic_field(sp.I)
    try:
        sp.Poly(numerator, x, domain=field)
        denominator_poly = sp.Poly(denominator, x, domain=field)
    except Exception as exc:
        raise UnsupportedChartComponent(
            f"coefficient is not rational over QQ(I)(x): {value}"
        ) from exc
    if denominator_poly.is_zero:
        raise UnsupportedChartComponent(f"zero reduced denominator: {value}")


def split_half_root_coefficients(
    expression: sp.Expr,
    x: sp.Symbol,
) -> tuple[sp.Expr, sp.Expr]:
    """Return A,B with expression = A + sqrt(1-x**2) B on -1 < x < 1."""
    d = 1 - x**2
    root = sp.Dummy("sqrt_one_minus_x2")

    def replace_root_power(term: sp.Pow) -> sp.Expr:
        return root * d ** sp.floor(term.exp)

    expression = canonicalize_half_pow_bases(expression, x).replace(
        lambda term: (
            term.is_Pow
            and term.exp.is_Rational
            and term.exp.q == 2
            and sp.expand(term.base - d) == 0
        ),
        replace_root_power,
    )
    _reject_unsupported(expression, x, root)

    try:
        numerator, denominator = sp.fraction(sp.together(expression))
    except Exception as exc:
        raise UnsupportedChartComponent(
            f"could not collect chart component over the half-root field: {expression}"
        ) from exc

    numerator_even, numerator_odd = _linear_mod_root(numerator, root, d)
    denominator_even, denominator_odd = _linear_mod_root(denominator, root, d)
    denominator_even = sp.cancel(denominator_even)
    denominator_odd = sp.cancel(denominator_odd)

    if denominator_even == 0 and denominator_odd == 0:
        raise UnsupportedChartComponent("zero reduced denominator")
    if denominator_odd == 0:
        rational = sp.cancel(numerator_even / denominator_even)
        half_root = sp.cancel(numerator_odd / denominator_even)
    elif denominator_even == 0:
        rational = sp.cancel(numerator_odd / denominator_odd)
        half_root = sp.cancel(numerator_even / (d * denominator_odd))
    else:
        raise UnsupportedChartComponent(
            f"mixed sqrt(1-x**2) denominator: {denominator_even} + S*{denominator_odd}"
        )

    _validate_qq_i_rational(rational, x)
    _validate_qq_i_rational(half_root, x)
    return rational, half_root


def normalize_component(value: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """Return A + sqrt(1-x**2) B with A,B canceled in QQ(I)(x)."""
    rational, half_root = split_half_root_coefficients(value, x)
    return rational + sp.sqrt(1 - x**2) * half_root


def exact_equal(left: sp.Expr, right: sp.Expr, x: sp.Symbol) -> bool:
    rational, half_root = split_half_root_coefficients(left - right, x)
    return rational == 0 and half_root == 0


def verify_half_root_component_controls(x: sp.Symbol) -> dict[str, object]:
    d = 1 - x**2
    positives = {
        "pure_half_root": (sp.sqrt(d) * (1 + sp.I * x) / (x**2 + 2),
                           0, (1 + sp.I * x) / (x**2 + 2)),
        "inverse_half_root": ((sp.I + x) / sp.sqrt(d), 0, (sp.I + x) / d),
        "expanded_negative_base": (sp.sqrt(-(x - 1) * (x + 1)) * x, 0, x),
        "endpoint_pole_allowed": (sp.sqrt(d) / (1 - x), 0, 1 / (1 - x)),
        "higher_half_power": (sp.Mul(sp.Pow(d, sp.Rational(3, 2), evaluate=False),
                                    sp.Pow(d, -1, evaluate=False), evaluate=False), 0, 1),
        "rational_plus_imaginary_half_root": (
            x / (x + 2) + sp.I * sp.sqrt(d) / (x**2 + 2),
            x / (x + 2), sp.I / (x**2 + 2)),
    }
    for label, (value, expected_rational, expected_half_root) in positives.items():
        rational, half_root = split_half_root_coefficients(value, x)
        if (sp.cancel(rational - expected_rational) != 0
                or sp.cancel(half_root - expected_half_root) != 0):
            raise AssertionError(f"half-root compaction changed known coefficients: {label}")
        normalized = normalize_component(value, x)
        if not exact_equal(value, normalized, x):
            raise AssertionError(f"half-root compaction changed {label}")

    exact_nonzero = {
        "tiny_offset": sp.sqrt(d) + sp.Rational(1, 10**30) - sp.sqrt(d),
        "wrong_radical_sign": sp.sqrt(d) + sp.sqrt(d),
    }
    for label, value in exact_nonzero.items():
        if exact_equal(value, 0, x):
            raise AssertionError(f"half-root compaction hid nonzero control {label}")

    rejects = {
        "unsupported_sqrt_x2": sp.sqrt(x**2),
        "unsupported_sqrt_1_minus_x": sp.sqrt(1 - x),
        "mixed_denominator": 1 / (1 + sp.sqrt(d)),
        "zero_reduced_denominator": sp.Mul(
            1,
            sp.Pow(sp.sqrt(d) - sp.sqrt(d), -1, evaluate=False),
            evaluate=False,
        ),
        "unsupported_function": sp.sin(x),
        "unsupported_float": sp.Float("0.1") * sp.sqrt(d),
        "unsupported_coefficient": sp.pi * x,
        "extra_symbol": sp.Symbol("unrelated_component_symbol") * sp.sqrt(d),
        "unsupported_abs": sp.Abs(x),
        "nonfinite_nan": sp.nan,
        "nonfinite_infinity": sp.oo,
    }
    for label, value in rejects.items():
        try:
            normalize_component(value, x)
        except UnsupportedChartComponent:
            continue
        raise AssertionError(f"half-root compaction accepted negative control {label}")

    return {
        "positive_controls": list(positives),
        "exact_nonzero_controls": list(exact_nonzero),
        "rejected_controls": list(rejects),
        "field": "QQ(I)(x, sqrt(1-x**2)); only purely rational or purely half-root reduced denominators",
        "positive_expected_coefficients_checked": True,
        "component_endpoint_poles_allowed": True,
        "global_radical_cancel_after_recombine": False,
    }
