"""Inline bounded controls for localized exterior companions; import is inert.

run_localized_exterior_controls(config, progress=None) returns JSON records.
No FD solve is performed. Expected moments and correction jets use the
previously audited PG companion, never the new midpoint integrator. Callback
values use a separate directed-Decimal implementation at the exact Fraction
radius. Declared fixture tolerances test enclosures, NOT production H6 accuracy.

Completed subrows emit localized_control_level_completed/level_result.
Complete groups emit localized_control_completed/control_result. Exceptions
emit localized_control_exception/control_result, including completed subrows,
before rethrowing. Provider moment_result/failure_result events are forwarded.
"""

from collections.abc import Mapping
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
from math import isfinite, nextafter, inf

from gaussian_radial_reference import GaussianRadialSource
from localized_exterior_reference import GaussianEnvelope, LocalizedExteriorTail
from spherical_green_reference import ExteriorSource, OriginSeries
from spherical_york_reference import ScalarSourceSpec


MODES = ((0, 0), (1, -1), (2, 1))
NAMES = ("B", "C", "T", "T1")


def _settings(config):
    if not isinstance(config, Mapping):
        raise TypeError("config must be a mapping")
    defaults = {"precision": 64, "callback_precision": 96, "radius": 4,
                "absolute_tolerance": "1e-6", "relative_tolerance": "1e-4",
                "initial_panels": 16, "max_panels": 1024, "max_tail_steps": 32,
                "max_evaluation_points": 20_000, "max_cached_radii": 16,
                "max_envelope_terms": 2000, "max_envelope_work": 1_000_000,
                "max_angular_products": 100_000, "max_channels": 1000,
                "max_total_callback_points": 50_000, "max_provider_objects": 32}
    result = {key: config.get("localized_control_"+key, value) for key, value in defaults.items()}
    for key in defaults:
        if key not in ("absolute_tolerance", "relative_tolerance", "radius"):
            if type(result[key]) is not int or result[key] <= 0:
                raise ValueError("localized_control_"+key+" must be a positive integer")
    if not 32 <= result["precision"] <= 128 or not 96 <= result["callback_precision"] <= 128:
        raise ValueError("Provider precision must be32..128; callback/reference precision96..128")
    radius = result["radius"]
    if isinstance(radius, bool) or not isfinite(float(radius)) or float(radius) <= 0:
        raise ValueError("Fixture radius must be finite and positive")
    result["radius"] = float(radius)
    for key in ("absolute_tolerance", "relative_tolerance"):
        value = D(str(result[key]))
        if not value.is_finite() or value < 0 or (key == "absolute_tolerance" and not value):
            raise ValueError("Fixture tolerances must be finite, positive absolute/nonnegative relative")
        if value and (len(value.as_tuple().digits) > 4096 or abs(value.as_tuple().exponent) > 4096):
            raise ValueError("Fixture tolerance exceeds Decimal input range")
        result[key] = str(value)
    if result["initial_panels"] > result["max_panels"]:
        raise ValueError("initial_panels exceeds max_panels")
    return result


class _DecimalReference:
    """Separate endpoint-pair arithmetic; no new provider arithmetic reused."""
    def __init__(self, precision):
        self.precision = precision

    def enclose(self, lower, upper):
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_FLOOR
            lo = lower()
            context.rounding = ROUND_CEILING
            hi = upper()
        if not lo.is_finite() or not hi.is_finite() or lo > hi:
            raise ArithmeticError("Invalid independent Decimal enclosure")
        return lo, hi

    def number(self, value):
        value = F(value)
        return self.enclose(lambda: D(value.numerator)/D(value.denominator),
                            lambda: D(value.numerator)/D(value.denominator))

    def add(self, a, b):
        return self.enclose(lambda: a[0]+b[0], lambda: a[1]+b[1])

    def multiply(self, a, b):
        return self.enclose(lambda: min(x*y for x in a for y in b),
                            lambda: max(x*y for x in a for y in b))

    def scale(self, a, value):
        return self.multiply(a, self.number(value))

    def exp(self, a):
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_HALF_EVEN
            return max(D(0), a[0].exp().next_minus()), a[1].exp().next_plus()

    def polynomial(self, coefficients, x):
        value = self.number(0)
        for coefficient in reversed(coefficients):
            value = self.add(self.multiply(value, x), self.number(coefficient))
        return value

    def center(self, interval):
        with localcontext() as context:
            context.prec = self.precision
            return (interval[0]+interval[1])/2

    def upper_float(self, value):
        result = float(value)
        if not isfinite(result) or value < 0:
            raise ArithmeticError("Independent error bound exceeds binary64 range")
        if D.from_float(result) < value:
            result = nextafter(result, inf)
        if not isfinite(result):
            raise ArithmeticError("Upward independent bound exceeds binary64 range")
        return result

    def display(self, interval):
        value = float(self.center(interval))
        if not isfinite(value):
            raise ArithmeticError("Independent callback value exceeds binary64 range")
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_CEILING
            error = max(D.from_float(value)-interval[0], interval[1]-D.from_float(value), D(0))
        return value, self.upper_float(error)


def _derivative_polynomial(coefficients, beta):
    result = [-beta*coefficient for coefficient in coefficients]
    for k in range(1, len(coefficients)):
        result[k-1] += k*coefficients[k]
    return tuple(result)


class _Fixture:
    def __init__(self, harness):
        self.harness, self.ref = harness, harness.ref
        # Keep the cancelling zero terms SEPARATE when forming envelopes.
        self.terms = {(0, 0): ((F(1, 2), (F(1),)), (F(1, 2), (F(-1),))),
                      (1, -1): ((F(1, 2), (F(1),)), (F(3, 2), (F(-2), F(1, 2)))),
                      (2, 1): ((F(3, 2), (F(1), F(1, 5))),)}
        derivatives, envelopes = {}, {}
        for mode, terms in self.terms.items():
            derivative_terms = []
            envelope_rows = [dict(), dict(), dict()]
            for beta, coefficients in terms:
                rows = [coefficients]
                for _ in range(2):
                    rows.append(_derivative_polynomial(rows[-1], beta))
                derivative_terms.append((beta, tuple(rows)))
                for j, polynomial in enumerate(rows):
                    for k, coefficient in enumerate(polynomial):
                        key = beta, 2*k
                        envelope_rows[j][key] = envelope_rows[j].get(key, F(0))+abs(coefficient)
            derivatives[mode] = tuple(derivative_terms)
            envelopes[mode] = tuple(GaussianEnvelope(row) for row in envelope_rows)
        self.derivatives, self.envelopes = derivatives, envelopes

    def __call__(self, radius, order=2):
        if not isinstance(radius, F) or order != 2:
            raise TypeError("Fixture callback requires exact Fraction radius and order2")
        self.harness.callback_count += 1
        if self.harness.callback_count > self.harness.settings["max_total_callback_points"]:
            raise ValueError("Controls exceed max_total_callback_points")
        square = self.ref.number(radius*radius)
        result = {}
        for mode in MODES:
            sums = [self.ref.number(0) for _ in range(3)]
            for beta, polynomials in self.derivatives[mode]:
                envelope = self.ref.exp(self.ref.number(-beta*radius*radius))
                for j, polynomial in enumerate(polynomials):
                    sums[j] = self.ref.add(sums[j], self.ref.multiply(envelope, self.ref.polynomial(polynomial, square)))
            displayed = tuple(self.ref.display(row) for row in sums)
            result[mode] = {"values": tuple(row[0] for row in displayed),
                            "absolute_errors": tuple(row[1] for row in displayed)}
        return result


class _Harness:
    def __init__(self, settings, progress):
        self.settings, self.progress = settings, progress
        self.ref = _DecimalReference(settings["callback_precision"])
        self.radius = F.from_float(settings["radius"])
        self.callback_count, self.provider_count = 0, 0
        self.rows, self.levels, self.providers = [], [], []
        self.current, self.exception_emitted = None, False
        self.expected_rejection = None
        self.fixture = _Fixture(self)
        self.options = {key: settings[key] for key in (
            "precision", "absolute_tolerance", "relative_tolerance", "initial_panels", "max_panels",
            "max_tail_steps", "max_evaluation_points", "max_cached_radii", "max_envelope_terms",
            "max_envelope_work", "max_angular_products", "max_channels")}
        # These Cartesian polynomials are independently written in raw H
        # convention: H_1,-1=-y; H_2,1=-3xz.
        half = {(0, 1, 0): F(-1)}
        three_half = {(0, 1, 0): F(2), (2, 1, 0): F(-1, 2), (0, 3, 0): F(-1, 2),
                      (0, 1, 2): F(-1, 2), (1, 0, 1): F(-3), (3, 0, 1): F(-3, 5),
                      (1, 2, 1): F(-3, 5), (1, 0, 3): F(-3, 5)}
        self.pg_sources = tuple(GaussianRadialSource(poly, beta, ell_max=2,
            precision=settings["callback_precision"], max_products=100_000,
            max_moment_steps=100_000, max_point_evaluations=10_000)
            for beta, poly in ((F(1, 2), half), (F(3, 2), three_half)))
        self.pg_tails = tuple(source.exterior(self.radius) for source in self.pg_sources)
        expected = ({(1, -1, 0): F(1)}, {(1, -1, 0): F(-2), (1, -1, 1): F(1, 2),
                    (2, 1, 0): F(1), (2, 1, 1): F(1, 5)})
        self.reference_source_identity = all(dict(source.coefficients) == row
                                             for source, row in zip(self.pg_sources, expected))
        self.parent = self.provider()

    def provider(self, *, radius=None, callback=None, envelopes=None, mode_keys=MODES, **overrides):
        if self.provider_count >= self.settings["max_provider_objects"]:
            raise ValueError("Controls exceed max_provider_objects")
        self.provider_count += 1
        options = dict(self.options)
        options.update(overrides)
        result = LocalizedExteriorTail(self.radius if radius is None else radius, mode_keys,
            self.fixture if callback is None else callback,
            self.fixture.envelopes if envelopes is None else envelopes,
            source_provenance={"kind": "signed_unequal_rate_control_fixture", "computed_fd_field": False},
            progress=self.provider_progress, **options)
        self.providers.append(result)
        return result

    def provider_progress(self, row):
        if self.progress is not None:
            self.progress({"control": self.current,
                           "expected_rejection": self.expected_rejection is not None,
                           "expected_rejection_name": self.expected_rejection, **row})

    def record(self, collection, row):
        collection.append(row)
        self.levels.append(row)
        if self.progress is not None:
            self.progress({"stage": "localized_control_level_completed", "control": self.current, "level_result": row})

    def run(self, name, function):
        self.current, self.levels = name, []
        try:
            with localcontext() as context:
                context.prec = self.settings["callback_precision"]
                row = {"name": name, **function()}
            if type(row.get("passed")) is not bool:
                raise TypeError("Control result must declare boolean passed")
        except Exception as exc:
            row = {"name": name, "passed": False, "exception": type(exc).__name__, "message": str(exc),
                   "completed_levels": self.levels, "callback_points": self.callback_count,
                   "provider_objects": self.provider_count,
                   "provider_work": [provider.statistics() for provider in self.providers],
                   "completed_moment_records": [provider.completed_moment_records() for provider in self.providers],
                   "reference_source_statistics": [source.statistics() for source in self.pg_sources]}
            self.rows.append(row)
            self.exception_emitted = True
            if self.progress is not None:
                self.progress({"stage": "localized_control_exception", "control_result": row})
            raise
        self.rows.append(row)
        if self.progress is not None:
            self.progress({"stage": "localized_control_completed", "control_result": row})
        return row

    def reference_moments(self, mode, radius):
        ell, m = mode
        result = {name: self.ref.number(0) for name in NAMES}
        for source in self.pg_sources:
            terms = [(k, c) for (l, magnetic, k), c in source.coefficients.items() if (l, magnetic) == mode]
            if not terms:
                continue
            powers = sorted({base+2*k for k, _ in terms for base in (1, 3, 2*ell+2, 2*ell+4)})
            rows = source.moment_enclosures(radius, powers)["moments"]
            moments = {row["power"]: (D(row["lower_decimal"]), D(row["upper_decimal"])) for row in rows}
            for name, base in zip(NAMES, (1, 3, 2*ell+2, 2*ell+4)):
                for k, coefficient in terms:
                    result[name] = self.ref.add(result[name], self.ref.scale(moments[base+2*k], coefficient))
        return result

    def reference_response(self, providers, mode, radius, alpha, side=None):
        rows = [self.ref.number(0) for _ in range(4)]
        for provider in providers:
            result = provider.response_enclosures(*mode, radius, alpha, order=3, side=side)
            for j, row in enumerate(result["regular_s_jets"]):
                rows[j] = self.ref.add(rows[j], (D(row["lower_decimal"]), D(row["upper_decimal"])))
        return rows


def _comparison(record, target, ref):
    lo, hi = D(record["lower_decimal"]), D(record["upper_decimal"])
    center = D.from_float(record["value"])
    declared = D.from_float(record["absolute_error_bound"])
    midpoint = ref.center(target)
    target_error = max(midpoint-target[0], target[1]-midpoint)
    difference = abs(center-midpoint)
    interval_compatible = lo <= target[1] and hi >= target[0]
    bound_covers = declared >= max(center-lo, hi-center, D(0))
    combined = declared+target_error
    # The independent Decimal comparison arithmetic is at >=96 digits.
    arithmetic_margin = D("1e-80")*max(D(1), abs(midpoint), abs(center))
    passed = interval_compatible and bound_covers and difference <= combined+arithmetic_margin
    return {"passed": passed, "provider": record,
            "reference_lower_decimal": str(target[0]), "reference_upper_decimal": str(target[1]),
            "physical_absolute_difference_decimal": str(difference),
            "propagated_provider_error_decimal": str(declared), "reference_error_decimal": str(target_error),
            "combined_error_decimal": str(combined), "intervals_compatible": interval_compatible,
            "returned_bound_covers_enclosure": bound_covers,
            "difference_over_combined_bound": None if not combined else str(difference/combined),
            "production_accuracy_certified": False}


def _public_response_check(provider, mode, radius, alpha, side, enclosures):
    """Check the exact public methods consumed by the FD attachment wrapper."""
    before = provider.statistics()
    values = provider.outside_response_regular_jet(*mode, radius, alpha, order=3, side=side)
    errors = provider.response_error_bounds(*mode, radius, alpha, order=3, side=side)
    after = provider.statistics()
    same_values = values == tuple(row["value"] for row in enclosures["regular_s_jets"])
    same_errors = errors == tuple(row["absolute_error_bound"] for row in enclosures["regular_s_jets"])
    reused = (before["evaluation_points"] == after["evaluation_points"]
              and before["quadrature_nodes"] == after["quadrature_nodes"])
    return {"passed": same_values and same_errors and reused, "public_values": list(values),
            "public_error_bounds": list(errors), "values_match_enclosures": same_values,
            "bounds_match_enclosures": same_errors, "no_new_callback_or_quadrature": reused}


def _moment_controls(h):
    rows = []
    before = h.parent.statistics()
    for radius in (h.radius, h.radius+1):
        for mode in MODES:
            record = h.parent.moment_records(*mode, radius)
            references = h.reference_moments(mode, radius)
            comparisons = {name: _comparison(record["moments"][name], references[name], h.ref) for name in NAMES}
            allowance = all(row["accepted"] and D(row["absolute_error_decimal"]) <= D(row["allowance_lower_decimal"])
                            for row in record["moments"].values())
            exact_zero = mode != (0, 0) or all(row["value"] == 0 for row in record["moments"].values())
            positive_zero_bound = mode != (0, 0) or all(D(row["absolute_error_decimal"]) > 0
                                                       for row in record["moments"].values())
            h.record(rows, {"mode": list(mode), "radius_exact": str(radius), "comparisons": comparisons,
                           "within_declared_allowance": allowance, "exact_zero_center": exact_zero,
                           "zero_keeps_positive_error_bound": positive_zero_bound,
                           "passed": allowance and exact_zero and positive_zero_bound and all(row["passed"] for row in comparisons.values())})
    after = h.parent.statistics()
    replay = [h.parent.moment_records(*mode, radius) for radius in (h.radius, h.radius+1) for mode in MODES]
    cached = h.parent.statistics()
    reused = after["evaluation_points"] == cached["evaluation_points"] and after["quadrature_nodes"] == cached["quadrature_nodes"]
    return {"passed": h.reference_source_identity and reused and all(row["passed"] for row in rows),
            "exact_reference_Fischer_identity": h.reference_source_identity, "rows": rows,
            "query_reuse": {"repeated_queries": len(replay), "no_new_callback_or_quadrature": reused,
                            "before": before, "after_first_queries": after, "after_replay": cached},
            "zero_envelopes": [row.to_json() for row in h.fixture.envelopes[0, 0]],
            "reference_source_provenance": [source.provenance() for source in h.pg_sources]}


def _response_controls(h):
    rows = []
    points = ((F(0), None), (h.radius/2, None), (h.radius, "left"), (h.radius, "right"), (h.radius+1, None))
    for alpha in (F(1), F(1, 8)):
        for mode in MODES:
            for radius, side in points:
                measured = h.parent.response_enclosures(*mode, radius, alpha, order=3, side=side)
                target = h.reference_response(h.pg_tails, mode, radius, alpha, side)
                comparisons = [_comparison(row, expected, h.ref) for row, expected in zip(measured["regular_s_jets"], target)]
                public = _public_response_check(h.parent, mode, radius, alpha, side, measured)
                h.record(rows, {"mode": list(mode), "radius_exact": str(radius), "side": side, "alpha": str(alpha),
                               "jets": comparisons, "public_API": public,
                               "passed": public["passed"] and all(row["passed"] for row in comparisons)})
    for mode in MODES:
        for radius in (h.radius, h.radius+1):
            values = h.parent.source_regular_jet(*mode, radius, order=2)
            errors = h.parent.source_error_bounds(*mode, radius, order=2)
            targets = [h.ref.number(0) for _ in range(3)]
            for tail in h.pg_tails:
                reference_values = tail.source_regular_jet(*mode, radius, order=2)
                reference_errors = tail.source_error_bounds(*mode, radius, order=2)
                for j, (value, error) in enumerate(zip(reference_values, reference_errors)):
                    upper_error = h.ref.number(error)[1]
                    interval = h.ref.add(h.ref.number(value), (upper_error.copy_negate(), upper_error))
                    targets[j] = h.ref.add(targets[j], interval)
            comparisons = []
            for value, error, target in zip(values, errors, targets):
                middle = h.ref.center(target)
                ref_error = max(middle-target[0], target[1]-middle)
                difference = abs(D.from_float(value)-middle)
                allowance = D.from_float(error)+ref_error
                comparisons.append({"value": value, "absolute_error_bound": error,
                    "reference_lower_decimal": str(target[0]), "reference_upper_decimal": str(target[1]),
                    "physical_absolute_difference_decimal": str(difference), "combined_error_decimal": str(allowance),
                    "passed": difference <= allowance+D("1e-80")*max(D(1), abs(middle))})
            h.record(rows, {"kind": "source_regular_jets_F_Fs_Fss", "mode": list(mode),
                           "radius_exact": str(radius), "jets": comparisons,
                           "passed": all(row["passed"] for row in comparisons)})
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "scope": "regular s-jets, including full outside-source shift and both boundary sides"}


def _derivative_controls(h):
    rows = []
    for parent_alpha in (F(1), F(1, 8)):
        provider = h.parent.response_remainder_derivative(1, alpha=parent_alpha)
        references = tuple(tail.response_remainder_derivative(1, alpha=parent_alpha) for tail in h.pg_tails)
        expected_modes = {mode for reference in references for mode in reference.mode_keys}
        # The declared cancelling H00 source retains its y derivative mode.
        complete = set(provider.mode_keys) == expected_modes|{(1, -1)}
        for mode in provider.mode_keys:
            for next_alpha in (F(1), F(1, 8)):
                for radius, side in ((F(0), None), (h.radius, "left"), (h.radius, "right"), (h.radius+1, None)):
                    record = provider.response_enclosures(*mode, radius, next_alpha, order=3, side=side)
                    target = h.reference_response(references, mode, radius, next_alpha, side)
                    comparisons = [_comparison(row, expected, h.ref) for row, expected in zip(record["regular_s_jets"], target)]
                    public = _public_response_check(provider, mode, radius, next_alpha, side, record)
                    h.record(rows, {"parent_alpha": str(parent_alpha), "next_alpha": str(next_alpha),
                        "mode": list(mode), "radius_exact": str(radius), "side": side,
                        "complete_modes": complete, "jets": comparisons, "public_API": public,
                        "passed": complete and public["passed"] and all(row["passed"] for row in comparisons)})
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "bound_policy": "Every derivative jet is compared with its propagated bound plus independent reference bound",
            "parent_moment_acceptance_used_as_response_bound": False}


def _inheritance_controls(h):
    epsilon = F(1, 1000)
    inherited = {mode: tuple(envelope.scale(epsilon) for envelope in rows)
                 for mode, rows in h.fixture.envelopes.items()}
    provider = h.provider(coefficient_error_envelopes=inherited)
    rows = []
    for mode in MODES:
        old = h.parent.moment_records(*mode, h.radius)["moments"]
        new = provider.moment_records(*mode, h.radius)["moments"]
        same = old == new
        h.record(rows, {"kind": "unchanged_nominal_moments", "mode": list(mode),
                       "passed": same, "bitwise_equal_serialized_moment_rows": same})
        for radius, side in ((F(0), None), (h.radius, "right"), (h.radius+1, None)):
            old_jet = h.parent.response_enclosures(*mode, radius, 1, order=3, side=side)
            new_jet = provider.response_enclosures(*mode, radius, 1, order=3, side=side)
            same_jet = old_jet == new_jet
            error = provider.coefficient_error_records(*mode, radius, 1, order=3, side=side)
            targets = h.reference_response(h.pg_tails, mode, radius, 1, side)
            comparisons = []
            for bound, target in zip(error["response_absolute_bounds"], targets):
                scaled = h.ref.scale(target, epsilon)
                target_bound = max(scaled[0].copy_abs(), scaled[1].copy_abs())
                margin = D("1e-80")*max(D(1), target_bound)
                comparisons.append({"bound": bound, "reference_absolute_upper_decimal": str(target_bound),
                                    "passed": D.from_float(bound)+margin >= target_bound})
            h.record(rows, {"kind": "separate_inherited_response", "mode": list(mode),
                "radius_exact": str(radius), "side": side, "epsilon": str(epsilon),
                "nominal_response_unchanged": same_jet, "inherited_record": error,
                "comparisons": comparisons,
                "passed": same_jet and error["available"] and not error["nominal_quadrature_error_included"]
                          and not error["core_fd_error_included"] and all(row["passed"] for row in comparisons)})
    absent = h.parent.coefficient_error_records(0, 0, 0)
    zero = {mode: (GaussianEnvelope({}),)*3 for mode in MODES}
    zero_provider = h.provider(coefficient_error_envelopes=zero)
    zero_record = zero_provider.coefficient_error_records(1, -1, 0)
    distinction = absent["available"] is False and zero_record["available"] is True and not any(zero_record["response_absolute_bounds"])
    h.record(rows, {"kind": "missing_is_not_zero", "missing": absent, "explicit_zero": zero_record,
                   "passed": distinction})
    return {"passed": all(row["passed"] for row in rows), "rows": rows,
            "source_coefficient_error_is_separate_from_core_fd": True}


def _negative_power_control(h):
    envelope = GaussianEnvelope({(F(1, 2), -2): F(1)})
    zero = GaussianEnvelope({})
    def callback(radius, order=2):
        if not isinstance(radius, F) or order != 2:
            raise TypeError("Negative-power control requires exact Fraction callback points")
        h.callback_count += 1
        if h.callback_count > h.settings["max_total_callback_points"]:
            raise ValueError("Controls exceed max_total_callback_points")
        return {(0, 0): {"values": (0.0, 0.0, 0.0), "absolute_errors": (0.0, 0.0, 0.0)}}
    provider = h.provider(mode_keys=((0, 0),), callback=callback,
                          envelopes={(0, 0): (envelope, zero, zero)})
    bound = provider.weighted_outer_bounds()[0, 0]
    # int_R∞r^-1 exp(-r²/2)dr <= exp(-R²/2)/R².
    target = h.ref.scale(h.ref.exp(h.ref.number(-h.radius*h.radius/2)), 1/(h.radius*h.radius))
    lower, upper = target
    displayed = D.from_float(bound)
    difference = max(abs(displayed-lower), abs(displayed-upper))
    close = difference <= D("2e-15")*max(upper, D("1e-300"))
    source = provider.source_regular_jet(0, 0, h.radius, order=2)
    row = {"passed": bound > 0 and displayed >= lower and close and source == (0.0, 0.0, 0.0),
           "negative_power": -2, "weighted_outer_bound": bound,
           "closed_bound_lower_decimal": str(lower), "closed_bound_upper_decimal": str(upper),
           "bound_comparison_error_decimal": str(difference), "source_is_exact_zero": source == (0.0, 0.0, 0.0),
           "nonzero_positive_envelope_retained": bound > 0, "work": provider.statistics()}
    return row


def _reject(function, fragments):
    try:
        function()
    except (ValueError, TypeError, ArithmeticError, RuntimeError, OverflowError) as exc:
        return {"passed": any(fragment in str(exc) for fragment in fragments),
                "expected_rejection": True, "exception": type(exc).__name__, "message": str(exc)}
    return {"passed": False, "expected_rejection": True, "message": "Expected rejection did not occur"}


def _guards(h):
    rows = []
    def check(name, operation, fragments):
        h.expected_rejection = name
        try:
            rejection = _reject(operation, fragments)
        finally:
            h.expected_rejection = None
        h.record(rows, {"name": name, **rejection})

    def incomplete(radius, order=2):
        data = h.fixture(radius, order)
        data.pop((0, 0))
        return data
    missing = h.provider(callback=incomplete)
    check("incomplete_callback_modes", lambda: missing.source_regular_jet(1, -1, h.radius), ("omitted",))

    def malformed(radius, order=2):
        data = h.fixture(radius, order)
        data[0, 0]["values"] = (0.0, 0.0)
        return data
    wrong_length = h.provider(callback=malformed)
    check("callback_jet_length", lambda: wrong_length.source_regular_jet(1, -1, h.radius), ("fixed lengths3",))

    def negative_error(radius, order=2):
        data = h.fixture(radius, order)
        data[0, 0]["absolute_errors"] = (-1.0, 0.0, 0.0)
        return data
    negative = h.provider(callback=negative_error)
    check("negative_callback_error", lambda: negative.source_regular_jet(1, -1, h.radius), ("nonnegative",))

    def nonfinite(radius, order=2):
        data = h.fixture(radius, order)
        data[0, 0]["values"] = (float("inf"), 0.0, 0.0)
        return data
    infinite = h.provider(callback=nonfinite)
    check("nonfinite_callback", lambda: infinite.source_regular_jet(1, -1, h.radius), ("finite",))

    incomplete_envelope = dict(h.fixture.envelopes)
    incomplete_envelope.pop((0, 0))
    check("incomplete_envelope_support", lambda: h.provider(envelopes=incomplete_envelope), ("complete",))
    check("unsupported_angular_mode", lambda: h.provider(mode_keys=((17, 0),)), ("ell",))
    check("nonpositive_Gaussian_rate", lambda: GaussianEnvelope({(F(0), 0): F(1)}), ("positive",))
    check("negative_envelope_coefficient", lambda: GaussianEnvelope({(F(1), 0): F(-1)}), ("nonnegative",))

    def violates(radius, order=2):
        data = h.fixture(radius, order)
        data[0, 0] = {"values": (1e100, 0.0, 0.0), "absolute_errors": (0.0, 0.0, 0.0)}
        return data
    violation = h.provider(callback=violates)
    check("sampled_envelope_violation", lambda: violation.source_regular_jet(0, 0, h.radius), ("violates",))
    check("boundary_side_required", lambda: h.parent.outside_response_regular_jet(1, -1, h.radius, 1), ("require side",))
    check("exterior_remainder_domain", lambda: h.parent.remainder_response_regular_jet(1, -1, 0, 1), ("exterior-only",))
    derived = h.parent.response_remainder_derivative(1)
    check("one_derivative_closure", lambda: derived.response_remainder_derivative(0), ("unsupported",))

    # Complete truthfully bounded core declarations; constructor attachment
    # only, no scalar solve. A zero source Taylor polynomial on r<=.05 has
    # the conservative bound100 for this finite fixture and its first2 jets.
    sample_radii = (F(0), h.radius/2, h.radius)
    sample_rows = [h.fixture(radius, order=2) for radius in sample_radii]
    samples = {mode: tuple(float(radius**mode[0])*row[mode]["values"][0]
                          for radius, row in zip(sample_radii, sample_rows)) for mode in MODES}
    origins = {mode: OriginSeries(0.05, (0.0,), (100.0, 100.0, 100.0)) for mode in MODES}
    def attach(provider):
        return ScalarSourceSpec(samples, origins,
            ExteriorSource(float(h.radius), {}, provider.weighted_outer_bounds()),
            residual_policy="exact_correction", residual_provider=provider)
    attach(h.parent)
    # Exact rational perturbation below one binary64 ulp: same display,
    # different mathematical anchor. It is rejected before an FD solve.
    bad_radius = h.radius+F.from_float(nextafter(float(h.radius), inf)-float(h.radius))/4
    mismatch = h.provider(radius=bad_radius)
    check("exact_anchor_mismatch", lambda: attach(mismatch), ("exact radius",))
    check("envelope_storage_cap", lambda: h.provider(max_envelope_terms=1), ("max_envelope_terms",))
    tiny_envelope = h.provider(max_envelope_work=1)
    check("envelope_work_cap", lambda: tiny_envelope.weighted_outer_bounds(), ("max_envelope_work",))
    tiny_points = h.provider(max_evaluation_points=1)
    check("midpoint_callback_cap", lambda: tiny_points.moment_records(1, -1, h.radius), ("max_evaluation_points",))
    tiny_angular = h.provider(max_angular_products=1)
    check("angular_work_cap", lambda: tiny_angular.response_remainder_derivative(1), ("max_angular_products",))
    inaccurate = h.provider(absolute_tolerance="1e-80", relative_tolerance="0",
                            initial_panels=1, max_panels=1, max_tail_steps=64)
    check("deliberately_unmet_accuracy", lambda: inaccurate.moment_records(1, -1, h.radius), ("accuracy failed",))
    check("Decimal_exponent_guard", lambda: h.provider(absolute_tolerance=D("1e-1000000000")), ("digits/exponent",))
    return {"passed": all(row["passed"] for row in rows), "checks": rows,
            "fd_solves_performed": 0, "tiny_caps_and_accuracy_rejections_not_skipped": True}


def run_localized_exterior_controls(config, progress=None):
    h = None
    try:
        settings = _settings(config)
        h = _Harness(settings, progress)
        h.run("four_moments_signed_rates_and_zero", lambda: _moment_controls(h))
        h.run("outside_response_and_boundary_jets", lambda: _response_controls(h))
        h.run("both_derivative_channels_and_two_alphas", lambda: _derivative_controls(h))
        h.run("inherited_coefficient_error_segregation", lambda: _inheritance_controls(h))
        h.run("negative_power_positive_tail_bound", lambda: _negative_power_control(h))
        h.run("support_anchor_domain_work_accuracy_guards", lambda: _guards(h))
        return {"passed": all(row["passed"] for row in h.rows),
                "settings": {"localized_control_"+key: value for key, value in settings.items()},
                "controls": h.rows, "callback_points": h.callback_count,
                "provider_objects_attempted": h.provider_count,
                "provider_work": [provider.statistics() for provider in h.providers],
                "accuracy_certified": False, "production_accuracy_certified": False,
                "fd_solves_performed": 0,
                "scope": "Inline synthetic source/response enclosure controls; no u3/W2/H6 acceptance inferred"}
    except Exception as exc:
        if h is None or not h.exception_emitted:
            row = {"name": "settings_or_preparation", "passed": False,
                   "exception": type(exc).__name__, "message": str(exc)}
            if progress is not None:
                progress({"stage": "localized_control_exception", "control_result": row})
        raise
