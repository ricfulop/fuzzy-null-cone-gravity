"""Five inline exact-fixture controls for partial third-response diagnostics.

Import is inert. run_diagnostic_controls constructs only small exact stubs;
there are no Gaussian providers, inverse solves, or numerical quadratures.
Targets use explicit Cartesian polynomials and direct monomial derivatives.
Returned bounds must be the least binary64 number >= the rational target;
there is no numerical acceptance tolerance. These checks do not establish
total FD, interpolation, source, or H6 accuracy.

Groups emit diagnostic_control_completed/control_result. Detailed rows emit
diagnostic_control_level_completed/level_result. Unexpected exceptions emit
diagnostic_control_exception/control_result, including completed rows/work,
before rethrowing. Exactly five completed groups are required for success.
"""

from collections.abc import Mapping
from fractions import Fraction as F
from itertools import product
from math import factorial, inf, isfinite, nextafter

from third_response_diagnostics import (
    DiagnosticWork, combine_york_correction_bounds, full_inside_exterior_transfer,
    regular_bounds_to_cartesian, scalar_correction_bounds,
)


def _settings(config):
    if not isinstance(config, Mapping):
        raise TypeError("diagnostic control config must be a mapping")
    maximum = config.get("diagnostic_control_max_operations", 1_000_000)
    if type(maximum) is not int or not 1 <= maximum <= 1_000_000:
        raise ValueError("diagnostic_control_max_operations must be an integer in1..1000000")
    return {"diagnostic_control_max_operations": maximum}


def _exact_float(value):
    value = F(value)
    out = float(value)
    if not isfinite(out) or F.from_float(out) != value:
        raise ArithmeticError("Fixture input is not exactly representable in binary64")
    return out


def _entry(tree, axes):
    for axis in axes:
        tree = tree[axis]
    return tree


def _bound_comparison(value, expected):
    """Check an outward result without reusing the implementation's _up."""
    expected, value = F(expected), float(value)
    if expected < 0 or not isfinite(value) or value < 0:
        raise ArithmeticError("Control expected a finite nonnegative bound")
    actual = F.from_float(value)
    covers = actual >= expected
    minimal = value == 0 if not expected else F.from_float(nextafter(value, -inf)) < expected
    return {"passed": covers and minimal, "value": value, "expected_exact": str(expected),
            "returned_exact": str(actual), "upward_gap_exact": str(actual-expected),
            "covers_target": covers, "least_binary64_upper_bound": minimal}


def _monomial_derivative_value(poly, axes, point, work):
    """Direct falling-factor formula; no differentiated polynomial builder."""
    counts = tuple(axes.count(i) for i in range(3))
    total = F(0)
    for powers, coefficient in poly.items():
        work.charge(4+len(axes))
        if any(p < d for p, d in zip(powers, counts)):
            continue
        value = F(coefficient)
        for p, d, x in zip(powers, counts, point):
            value *= (factorial(p)//factorial(p-d))*x**(p-d)
        total += value
    return total


def _compose_radial(harmonic, coefficients, work):
    """Expand H(x) G(x^2+y^2+z^2) by the multinomial theorem."""
    out = {}
    for powers, h in harmonic.items():
        for k, coefficient in enumerate(coefficients):
            for a in range(k+1):
                for b in range(k-a+1):
                    c = k-a-b
                    work.charge()
                    key = (powers[0]+2*a, powers[1]+2*b, powers[2]+2*c)
                    factor = factorial(k)//(factorial(a)*factorial(b)*factorial(c))
                    out[key] = out.get(key, F(0))+h*coefficient*factor
    return {key: value for key, value in out.items() if value}


def _regular_jets(coefficients, point, work):
    s = sum((x*x for x in point), F(0))
    result = []
    for j in range(4):
        value = F(0)
        for k in range(j, len(coefficients)):
            work.charge()
            value += coefficients[k]*(factorial(k)//factorial(k-j))*s**(k-j)
        result.append(value)
    return tuple(result)


class _MomentProvider:
    """Exact error-record stub, independent of every Green implementation."""
    def __init__(self, radius, mode, nominal, inherited):
        self.radius_exact, self.mode_keys = F(radius), (mode,)
        self.nominal, self.inherited = dict(nominal), None if inherited is None else dict(inherited)
        self.calls = []

    def _check(self, ell, m, radius):
        if (ell, m) != self.mode_keys[0] or F(radius) != self.radius_exact:
            raise ValueError("Stub moment query differs from its exact declared mode/anchor")

    def moment_records(self, ell, m, radius):
        self._check(ell, m, radius)
        self.calls.append({"method": "moment_records", "mode": [ell, m], "radius_exact": str(F(radius))})
        return {"moments": {key: {"absolute_error_bound": _exact_float(value)}
                            for key, value in self.nominal.items()}, "exact_fixture": True}

    def coefficient_error_records(self, ell, m, radius, alpha=1, order=3, side=None):
        self._check(ell, m, radius)
        if alpha != 1 or order != 0 or side != "left":
            raise ValueError("Full transfer must request unscaled inherited boundary moments")
        self.calls.append({"method": "coefficient_error_records", "mode": [ell, m],
                           "alpha": 1, "order": 0, "side": side})
        return {"available": False} if self.inherited is None else {
            "available": True, "moment_absolute_bounds": {
                key: _exact_float(value) for key, value in self.inherited.items()},
            "nominal_quadrature_error_included": False, "core_fd_error_included": False}


class _JetProvider:
    def __init__(self, unscaled, radius, available=True):
        self.mode_keys, self.unscaled = tuple(unscaled), dict(unscaled)
        self.radius, self.available, self.calls = radius, available, []

    def coefficient_error_records(self, ell, m, radius, alpha=1, order=3, side=None):
        if radius != self.radius or order != 3 or side is not None or alpha != .125:
            raise ValueError("Unexpected public inherited jet query")
        self.calls.append({"mode": [ell, m], "radius": radius, "alpha": alpha, "order": order})
        return {"available": False} if not self.available else {
            "available": True, "response_absolute_bounds": [
                _exact_float(F.from_float(alpha)*value) for value in self.unscaled[ell, m]],
            "nominal_quadrature_error_included": False, "core_fd_error_included": False}


class _JetField:
    def __init__(self, nominal, provider):
        self.mode_keys, self.nominal = tuple(nominal), dict(nominal)
        self.provider, self.alpha, self.calls = provider, .125, []

    def correction_error_bounds(self, ell, m, radius, order=3, side=None):
        if radius != self.provider.radius or order != 3 or side is not None:
            raise ValueError("Unexpected public nominal jet query")
        self.calls.append({"mode": [ell, m], "radius": radius, "order": order})
        return tuple(_exact_float(F(1, 8)*value) for value in self.nominal[ell, m])


class _Harness:
    def __init__(self, settings, progress):
        self.settings, self.progress = settings, progress
        self.work = DiagnosticWork(settings["diagnostic_control_max_operations"])
        self.rows, self.levels, self.providers = [], [], []
        self.current, self.exception_emitted = None, False

    def state(self):
        return {"work": self.work.snapshot(), "stub_providers": len(self.providers),
                "stub_calls": [list(provider.calls) for provider in self.providers]}

    def record(self, rows, row):
        rows.append(row)
        self.levels.append(row)
        if self.progress is not None:
            self.progress({"stage": "diagnostic_control_level_completed", "control": self.current,
                           "level_result": row})

    def run(self, name, function):
        self.current, self.levels = name, []
        try:
            row = {"name": name, **function(), **self.state()}
            if type(row.get("passed")) is not bool:
                raise TypeError("Diagnostic control must declare boolean passed")
        except Exception as exc:
            row = {"name": name, "passed": False, "exception": type(exc).__name__,
                   "message": str(exc), "completed_levels": list(self.levels), **self.state()}
            self.rows.append(row)
            self.exception_emitted = True
            if self.progress is not None:
                self.progress({"stage": "diagnostic_control_exception", "control_result": row})
            raise
        self.rows.append(row)
        if self.progress is not None:
            self.progress({"stage": "diagnostic_control_completed", "control_result": row})

    def provider(self, mode=(0, 0), nominal=(0, 0), inherited=(0, 0), radius=2):
        result = _MomentProvider(radius, mode, dict(zip(("B", "C"), nominal)),
                                 None if inherited is None else dict(zip(("B", "C"), inherited)))
        self.providers.append(result)
        return result

    def zero_families(self):
        return {name: self.provider() for name in ("F3", "r0", "r1", "r2")}


def _compare_transfer(result, scalar, vectors, point, work):
    comparisons = []
    for kind in ("nominal", "inherited"):
        for rank, name in enumerate(("value", "gradient", "hessian")):
            for axes in product(range(3), repeat=rank):
                target = abs(_monomial_derivative_value(scalar[kind], axes, point, work))
                comparisons.append({"kind": kind, "field": "u3", "axes": list(axes),
                    **_bound_comparison(_entry(result[kind]["u3"][name], axes), target)})
                for component in range(3):
                    target = sum((abs(_monomial_derivative_value(poly, axes, point, work))
                                  for poly in vectors[kind][component]), F(0))
                    index = axes+(component,)
                    comparisons.append({"kind": kind, "field": "W2", "axes_then_component": list(index),
                        **_bound_comparison(_entry(result[kind]["W2"][name], index), target)})
    return comparisons


def _monopoles(h):
    providers = {
        "F3": h.provider(nominal=(F(3, 2), F(5, 4)), inherited=(F(7, 4), F(9, 8))),
        "r0": h.provider(nominal=(F(1, 2), 2), inherited=(F(3, 4), F(5, 2))),
        "r1": h.provider(nominal=(F(5, 4), 3), inherited=(F(7, 8), F(7, 2))),
        "r2": h.provider(nominal=(F(3, 8), 4), inherited=(F(9, 16), F(9, 2)))}
    scalar, vectors = {}, {}
    for kind in ("nominal", "inherited"):
        scalar[kind] = {(0, 0, 0): getattr(providers["F3"], kind)["B"]/8}
        vectors[kind] = tuple(({(0, 0, 0): -F(11, 12)*getattr(providers["r"+str(i)], kind)["B"]},)
                              for i in range(3))
    rows = []
    for point in ((F(0),)*3, (F(1, 4), F(-1, 2), F(3, 4))):
        result = full_inside_exterior_transfer(providers, tuple(map(_exact_float, point)), F(2), h.work)
        comparisons = _compare_transfer(result, scalar, vectors, point, h.work)
        h.record(rows, {"point_exact": list(map(str, point)), "comparisons": comparisons,
            "positive_C_bounds_do_not_contribute": True, "result": result,
            "passed": all(row["passed"] for row in comparisons)})
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "signed_exact_targets": {"scalar": "B/8", "vector_component_j": "-11*B/12"}}


def _quadrupole(h):
    providers = h.zero_families()
    providers["r2"] = h.provider((2, 1), (F(3, 2), F(5, 4)), (F(7, 4), F(9, 8)))
    # Independent explicit response polynomials for H21=-3xz, source e_z.
    b_polys = ({(2, 0, 0): -F(9, 280), (0, 2, 0): -F(3, 280), (0, 0, 2): -F(9, 280)},
               {(1, 1, 0): -F(3, 140)}, {(1, 0, 1): F(15, 28)})
    c_polys = ({(0, 0, 0): F(1, 40)}, {}, {})
    scalar, vectors = {}, {}
    for kind in ("nominal", "inherited"):
        scalar[kind] = {}
        errors = getattr(providers["r2"], kind)
        vectors[kind] = tuple(({p: errors["B"]*c for p, c in b.items()},
                               {p: errors["C"]*c for p, c in cc.items()})
                              for b, cc in zip(b_polys, c_polys))
    rows = []
    for point in ((F(0),)*3, (F(1, 4), F(1, 2), F(-3, 4))):
        result = full_inside_exterior_transfer(providers, tuple(map(_exact_float, point)), F(2), h.work)
        comparisons = _compare_transfer(result, scalar, vectors, point, h.work)
        h.record(rows, {"point_exact": list(map(str, point)), "comparisons": comparisons,
                       "result": result, "passed": all(row["passed"] for row in comparisons)})
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "signed_exact_origin_target": "H21=-3xz, source e_z: W_x(0)=+C/40",
            "limitation": "An absolute bound alone does not test an overall signed-response flip"}


def _polynomial_fixtures():
    # No call to solid_harmonic or another projection/derivative implementation.
    return {(0, 0): ({(0, 0, 0): F(1)}, (F(1), F(2), F(3), F(4))),
            (1, -1): ({(0, 1, 0): F(-1)}, (F(2), F(1), F(2), F(3))),
            (2, 1): ({(1, 0, 1): F(-3)}, (F(3), F(2), F(1), F(2)))}


def _compare_cartesian(result, polynomials, point, work, scale=F(1)):
    rows = []
    for rank, name in enumerate(("value", "gradient", "hessian", "third")):
        for axes in product(range(3), repeat=rank):
            expected = scale*sum((abs(_monomial_derivative_value(poly, axes, point, work))
                                  for poly in polynomials), F(0))
            rows.append({"axes": list(axes), **_bound_comparison(_entry(result[name], axes), expected)})
    return rows


def _cartesian_polynomials(h):
    fixtures = _polynomial_fixtures()
    polynomials = {mode: _compose_radial(poly, coefficients, h.work)
                   for mode, (poly, coefficients) in fixtures.items()}
    rows = []
    for point in ((F(0),)*3, (F(1, 4), F(1, 2), F(3, 4)), (F(-1, 4), F(1, 2), F(-3, 4))):
        for modes in (((0, 0),), ((1, -1),), ((2, 1),), tuple(fixtures)):
            errors = {mode: tuple(_exact_float(value) for value in _regular_jets(fixtures[mode][1], point, h.work))
                      for mode in modes}
            result = regular_bounds_to_cartesian(errors, tuple(map(_exact_float, point)), 3, h.work)
            comparisons = _compare_cartesian(result, [polynomials[mode] for mode in modes], point, h.work)
            h.record(rows, {"point_exact": list(map(str, point)), "modes": list(modes),
                           "regular_errors": [{"mode": mode, "values": errors[mode]} for mode in modes],
                           "comparisons": comparisons, "passed": all(row["passed"] for row in comparisons)})
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "target_method": "Explicit H monomials, multinomial expansion, direct falling-factor derivatives",
            "entries_per_row": 40, "mode_bounds_summed_without_cancellation": True}


def _scalar_public_api(h):
    fixtures = _polynomial_fixtures()
    polynomials = [_compose_radial(poly, coefficients, h.work) for poly, coefficients in fixtures.values()]
    rows = []
    for point, radius in (((F(0),)*3, 0.0), ((F(3, 8), F(1, 2), F(0)), .625)):
        jets = {mode: _regular_jets(coefficients, point, h.work) for mode, (_, coefficients) in fixtures.items()}
        provider = _JetProvider({mode: tuple(3*x for x in values) for mode, values in jets.items()}, radius)
        h.providers.append(provider)
        field = _JetField(jets, provider)
        result = scalar_correction_bounds(field, tuple(map(_exact_float, point)), radius, None, 3, h.work)
        comparisons = {"nominal": _compare_cartesian(result["nominal"], polynomials, point, h.work, F(1, 8)),
                       "inherited": _compare_cartesian(result["inherited"], polynomials, point, h.work, F(3, 8))}
        coverage = len(field.calls) == len(jets) and len(provider.calls) == len(jets)
        h.record(rows, {"point_exact": list(map(str, point)), "comparisons": comparisons,
                       "field_calls": field.calls, "provider_calls": list(provider.calls), "result": result,
                       "complete_public_API_coverage": coverage,
                       "passed": coverage and all(row["passed"] for group in comparisons.values() for row in group)})
    _combined_york_fixture(h, rows)
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "nominal_and_inherited_remain_separate": True, "alpha": "1/8"}


def _combined_york_fixture(h, rows):
    """Distinct dyadic tensor entries test axis order and both rounding stages.

    Every first-stage sum is exactly representable. Its gradient trace is
    33*scale/16, so the factor2/3 is exact too. Thus the explicit targets below
    match the specified two-stage outward calculation, without assuming this
    identity for general non-dyadic data. Asymmetric bounds are intentional:
    bounds on equal mixed derivatives need not be numerically identical.
    """
    for kind, scale in (("nominal", F(1)), ("inherited", F(3))):
        h.work.charge(39+39+48)
        vector = tuple({
            "value": _exact_float(scale*F(i+1, 8)),
            "gradient": tuple(_exact_float(scale*F(3*a+i+1, 16)) for a in range(3)),
            "hessian": tuple(tuple(_exact_float(scale*F(9*a+3*b+i+1, 32))
                                     for b in range(3)) for a in range(3))}
            for i in range(3))
        chi = {
            "gradient": tuple(_exact_float(scale*F(i+4, 4)) for i in range(3)),
            "hessian": tuple(tuple(_exact_float(scale*F(3*a+i+2, 4))
                                    for i in range(3)) for a in range(3)),
            "third": tuple(tuple(tuple(_exact_float(scale*F(9*a+3*b+i+2, 8))
                                        for i in range(3)) for b in range(3)) for a in range(3))}
        measured = combine_york_correction_bounds(vector, chi, h.work)
        first, strain = [], []
        exact_first = True
        for rank, name in enumerate(("value", "gradient", "hessian")):
            for axes in product(range(3), repeat=rank):
                for i in range(3):
                    if rank == 0:
                        target = scale*F(3*i+6, 16)
                    elif rank == 1:
                        target = scale*F(6*axes[0]+2*i+3, 16)
                    else:
                        target = scale*F(18*axes[0]+6*axes[1]+2*i+3, 32)
                    index = axes+(i,)
                    value = _entry(measured[name], index)
                    exact_first = exact_first and F.from_float(value) == target
                    first.append({"field": name, "axes_then_component": list(index),
                                  **_bound_comparison(value, target)})
        rounded_trace = sum((F.from_float(measured["gradient"][i][i]) for i in range(3)), F(0))
        trace_exact = rounded_trace == scale*F(33, 16)
        trace_thirds_exact = F.from_float(_exact_float(F(2, 3)*rounded_trace)) == scale*F(11, 8)
        for i, j in product(range(3), repeat=2):
            # Closed coefficients of the declared positive trace bound,
            # after the checked exact first-stage sums above.
            target = scale*(F(i)+F(7, 4)) if i == j else scale*F(4*(i+j)+3, 8)
            rounded_stage_target = (F.from_float(measured["gradient"][i][j])
                                    +F.from_float(measured["gradient"][j][i])
                                    +(F(2, 3)*rounded_trace if i == j else 0))
            strain.append({"axes": [i, j], "rounded_gradient_target_exact": str(rounded_stage_target),
                           "two_stage_target_matches_closed_fixture": rounded_stage_target == target,
                           **_bound_comparison(measured["L0W"][i][j], target)})
        passed = (exact_first and trace_exact and trace_thirds_exact
                  and all(row["passed"] for row in first)
                  and all(row["passed"] and row["two_stage_target_matches_closed_fixture"] for row in strain))
        h.record(rows, {"kind": "combined_york_and_L0W", "error_ledger": kind,
            "vector_inputs": vector, "chi_input": chi, "result": measured,
            "first_stage_comparisons": first, "strain_comparisons": strain,
            "first_stage_is_exact_dyadic": exact_first, "rounded_trace_exact": str(rounded_trace),
            "trace_matches_33_scale_over_16": trace_exact, "two_thirds_trace_is_exact_dyadic": trace_thirds_exact,
            "rounding_policy": "Strain target uses the already upward-rounded gradient entries",
            "partial_error_only": True, "passed": passed})


def _guards(h):
    rows = []
    def reject(name, function, exception_type, substring):
        try:
            function()
        except exception_type as exc:
            if substring not in str(exc):
                raise AssertionError(name+" rejected for an unexpected reason: "+str(exc)) from exc
            h.record(rows, {"name": name, "passed": True, "expected_rejection": True,
                           "exception": type(exc).__name__, "message": str(exc)})
        else:
            raise AssertionError(name+" did not reject")
    families = h.zero_families()
    point = (0.0, 0.0, 0.0)
    for missing in ("F3", "r0", "r1", "r2"):
        incomplete = {name: value for name, value in families.items() if name != missing}
        reject("missing_"+missing, lambda p=incomplete: full_inside_exterior_transfer(p, point, F(2), h.work),
               ValueError, "all three vector components")
    extra = {**families, "r3": families["r2"]}
    reject("extra_family", lambda: full_inside_exterior_transfer(extra, point, F(2), h.work), ValueError, "all three vector components")
    # A different rational anchor that rounds to the same displayed binary64.
    shifted = {**families, "r2": h.provider(radius=F(2)+F(1, 2**55))}
    reject("same_float_different_exact_anchor", lambda: full_inside_exterior_transfer(shifted, point, F(2), h.work),
           ValueError, "common exact anchor")
    reject("outside_interior_domain", lambda: full_inside_exterior_transfer(families, (3.0, 0.0, 0.0), F(2), h.work),
           ValueError, "outside R")
    unavailable = {**families, "r0": h.provider(inherited=None)}
    reject("missing_inherited_moments", lambda: full_inside_exterior_transfer(unavailable, point, F(2), h.work),
           ValueError, "Missing inherited")
    reject("negative_regular_bound", lambda: regular_bounds_to_cartesian({(0, 0): (-1.0, 0.0, 0.0, 0.0)}, point, 3, h.work),
           ArithmeticError, "negative error bound")
    reject("short_regular_jet", lambda: regular_bounds_to_cartesian({(0, 0): (1.0,)}, point, 3, h.work),
           ValueError, "Insufficient regular")
    provider = _JetProvider({(0, 0): (F(1),)*4}, 0.0)
    h.providers.append(provider)
    field = _JetField({(0, 0): (F(1),)*4}, provider)
    reject("point_radius_mismatch", lambda: scalar_correction_bounds(field, point, 1.0, None, 3, h.work),
           ValueError, "radius and Cartesian point")
    provider.available = False
    reject("missing_inherited_jets", lambda: scalar_correction_bounds(field, point, 0.0, None, 3, h.work),
           ValueError, "envelope unavailable")
    tiny = DiagnosticWork(1)
    h.work.charge()
    reject("tiny_diagnostic_work_cap", lambda: regular_bounds_to_cartesian({(0, 0): (1.0,)*4}, point, 3, tiny),
           RuntimeError, "work cap exceeded")
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "tiny_cap_work": tiny.snapshot(), "expected_rejections_are_controls": True}


def run_diagnostic_controls(config, progress=None):
    """Return five complete JSON-compatible groups; scientific work is inline."""
    h = None
    try:
        if progress is not None and not callable(progress):
            raise TypeError("diagnostic progress callback must be callable")
        h = _Harness(_settings(config), progress)
        h.run("monopole_scalar_and_vector_transfer", lambda: _monopoles(h))
        h.run("nonaxial_quadrupole_transfer", lambda: _quadrupole(h))
        h.run("cartesian_polynomials_through_third", lambda: _cartesian_polynomials(h))
        h.run("scalar_public_API_and_error_separation", lambda: _scalar_public_api(h))
        h.run("complete_family_anchor_domain_and_cap_guards", lambda: _guards(h))
        return {"passed": len(h.rows) == 5 and all(row["passed"] for row in h.rows),
                "controls": h.rows, "required_groups": 5, "settings": h.settings, **h.state(),
                "inverse_solves_performed": 0, "quadratures_performed": 0,
                "total_FD_error_certified": False,
                "scope": "Exact fixture checks of partial continuum exterior/source error diagnostics only"}
    except Exception as exc:
        if h is None or not h.exception_emitted:
            row = {"name": "settings_or_preparation", "passed": False,
                   "exception": type(exc).__name__, "message": str(exc)}
            if callable(progress):
                progress({"stage": "diagnostic_control_exception", "control_result": row})
        raise
