"""Eight bounded inline controls for exact collection and bound feasibility.

Import is inert. All fixture construction and arithmetic belong exclusively
inside a tracked call of run_collected_controls. No inverse, provider, field
or source-point evaluator is constructed/called. Expected coefficient maps
are independent rational fixtures, not values fitted to production targets.

Callbacks: collected_control_level_completed/level_result for each detail;
collected_control_completed/control_result for each of exactly eight groups;
collected_control_exception/control_result, including completed detail rows
and all available work records, before rethrowing. Subsystem events are
forwarded with the current control name. Expected rejections are named rows.
"""

from collections.abc import Mapping
from contextlib import contextmanager
from copy import deepcopy
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction as F
from math import comb
import json
import traceback

import collected_exterior_feasibility as feasibility
from collected_third_exterior import (
    CollectedExteriorLimitError, FirstExteriorCatalog, ScalarExteriorCatalog,
    collect_third_exterior,
)
from spherical_origin_reference import SourceAlgebra
from spherical_york_reference import WorkBudget


GROUP_NAMES = (
    "scalar_pg_remainders", "vector_chi_channels_and_trace",
    "computed_laurent_and_error_anchors", "weighted_derivative_maps",
    "mills_collection_and_remainder", "midpoint_simpson_partition_bounds",
    "zero_profile_feasibility_and_inheritance", "guards_caps_and_no_evaluation",
)
_SCALARS = ("u", "V0", "V1", "V2", "chi")
_FAMILIES = ("F3", "r0", "r1", "r2")


def _json(value):
    if isinstance(value, F):
        if max(abs(value.numerator).bit_length(), value.denominator.bit_length()) > 12000:
            return {"numerator_hex": hex(value.numerator), "denominator_hex": hex(value.denominator)}
        return str(value)
    if isinstance(value, Decimal):
        return str(value)
    if isinstance(value, Mapping):
        if all(isinstance(key, str) for key in value):
            return {key: _json(item) for key, item in value.items()}
        return [{"key": _json(key), "value": _json(item)} for key, item in value.items()]
    if isinstance(value, (tuple, list)):
        return [_json(item) for item in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError("Unsupported control evidence type")


def _triple(radial):
    return {name: dict(getattr(radial, name)) for name in ("A", "E", "U")}


def _target(A=None, E=None, U=None):
    return {"A": A or {}, "E": E or {}, "U": U or {}}


class _Controls:
    def __init__(self, config, progress):
        if not isinstance(config, Mapping):
            raise TypeError("config must be a mapping")
        cap = config.get("control_max_exact_operations", 1_000_000)
        if type(cap) is not int or cap < 1000:
            raise ValueError("control_max_exact_operations must be an integer>=1000")
        native, targets = 8*cap//10, cap//10
        self.settings = {
            "control_max_exact_operations": cap,
            "native_exact_cap": native, "independent_exact_cap": targets,
            "feasibility_exact_cap": cap-native-targets,
            "shared_stored_values_cap": 250_000,
            "feasibility_term_visit_cap": 20_000,
            "detail_row_cap": 2000, "collection_object_cap": 32,
            "maximum_fixture_ell": 2, "maximum_derivative_order": 4,
            "reference_decimal_precision": 96,
            "interpretation": "exact fixture and conditional bound controls, not production accuracy",
        }
        self.progress = progress
        self.budget = WorkBudget(max_fd_unknowns=1, max_point_evaluations=1,
            max_exact_products=native, max_stored_values=250_000,
            max_cartesian_calls=1, max_projection_products=1)
        self.target_operations = 0
        self.private_work = []
        self.assessment_work = []
        self._active_assessment_work = None
        self._active_private = False
        self.collections, self.algebras = [], []
        self.collection_attempts = self.forbidden_evaluator_calls = 0
        self.groups, self.rows, self.name = [], [], None
        self.level_count = self.expected_rejections = 0
        self.expected_rejection_name = None

    def forward(self, event):
        if self._active_assessment_work is not None:
            record = event.get("work")
            for key in ("feasibility_result", "failure_result"):
                candidate = event.get(key)
                if isinstance(candidate, Mapping) and isinstance(candidate.get("work"), Mapping):
                    record = candidate["work"]
            if isinstance(record, Mapping) and "envelope_term_visits" in record:
                self._active_assessment_work.update(record)
        if self.progress is not None:
            annotations = ({"expected_rejection": True, "expected_rejection_name": self.expected_rejection_name}
                           if self.expected_rejection_name is not None else {})
            self.progress({"control": self.name, **_json(event), **annotations})

    @contextmanager
    def deliberate(self, name):
        previous = self.expected_rejection_name
        self.expected_rejection_name = name
        try:
            yield
        finally:
            self.expected_rejection_name = previous

    def target_charge(self, count=1):
        if self.target_operations+count > self.settings["independent_exact_cap"]:
            raise RuntimeError("collected control independent exact-work cap exceeded")
        self.target_operations += count

    def check(self, name, passed, **details):
        if self.level_count >= self.settings["detail_row_cap"]:
            raise RuntimeError("collected control detail-row cap exceeded")
        row = {"name": name, "passed": bool(passed), **_json(details)}
        self.rows.append(row)
        self.level_count += 1
        self.forward({"stage": "collected_control_level_completed", "level_result": row})
        if not passed:
            raise AssertionError(name + "; complete control evidence retained")
        return row

    def maps(self, name, actual, expected, **details):
        actual = _triple(actual) if hasattr(actual, "A") else actual
        self.target_charge(1+sum(len(part) for part in actual.values())
                           +sum(len(part) for part in expected.values()))
        self.check(name, actual == expected, actual=actual, expected=expected, **details)

    def expect(self, name, action, kind, message):
        with self.deliberate(name):
            try:
                action()
            except kind as exc:
                self.expected_rejections += 1
                self.check(name, message in str(exc), expected_rejection=True,
                    expected_exception=kind.__name__, actual_exception=type(exc).__name__,
                    expected_message_fragment=message, message=str(exc),
                    bounded_resource_failure=bool(getattr(exc, "bounded_resource_failure", False)))
            else:
                self.check(name, False, expected_rejection=True, message="required rejection did not occur")

    def poison_u0(self, radius):
        self.forbidden_evaluator_calls += 1
        raise AssertionError("No U0/source/field evaluator is permitted in these controls")

    def algebra(self):
        remaining = self.budget.remaining("exact_products")
        if remaining <= 0:
            raise RuntimeError("collected control native exact-work pool exhausted")
        algebra = SourceAlgebra(self.budget, max_products=remaining,
                                max_terms=10_000, max_cached_couplings=128, max_ell=2)
        self.algebras.append(algebra)
        return algebra

    def collect(self, *, slots=None, profiles=None, terms=None, anchors=None,
                cap_overrides=None, radius=None, profile_beta=None):
        if self.collection_attempts >= self.settings["collection_object_cap"]:
            raise RuntimeError("collected control collection-object cap exceeded")
        self.collection_attempts += 1
        radius = F(4) if radius is None else radius
        slots, profiles, terms = slots or {}, profiles or {}, terms or {}
        scalars = {}
        for name in _SCALARS:
            rows = slots.get(name, {})
            scalars[name] = ScalarExteriorCatalog(tuple(sorted(rows)), rows,
                F(1, 8) if name == "u" else F(1), radius)
        catalog = FirstExteriorCatalog(radius, scalars,
            {"fixture": self.name, "no_inverse_or_field_construction": True})
        supplied = {name: {"beta": F(1) if profile_beta is None else profile_beta, "profiles": profiles.get(name, {}),
                          "provenance": {"independent_rational_fixture": True}}
                    for name in ("u", "V0", "V1", "V2")}
        algebra = self.algebra()
        expressions = {name: algebra.field(terms.get(name, {})) for name in _FAMILIES}
        caps = {"max_exact_operations": max(1, self.budget.remaining("exact_products")),
                "max_interval_operations": 1, "max_stored_terms": 100_000,
                "max_terms_per_map": 10_000, "max_cached_radii": 4,
                "max_point_evaluations": 1, "precision": 64,
                "max_derivative_order": 4, "max_abs_power": 256,
                "max_coefficient_bits": 16384}
        if cap_overrides:
            caps.update(cap_overrides)
        collection = collect_third_exterior(expressions=expressions, catalog=catalog,
            first_pg_profiles=supplied, coefficient_error_anchors=anchors or {},
            budget=self.budget, caps=caps, u0_enclosure=self.poison_u0, progress=self.forward)
        self.collections.append(collection)
        return collection

    def feasibility_used(self):
        records = [work.snapshot() for work in self.private_work]+self.assessment_work
        if self._active_assessment_work:
            records.append(self._active_assessment_work)
        return (sum(row.get("exact_operations", 0) for row in records),
                sum(row.get("envelope_term_visits", 0) for row in records))

    def feasibility_caps(self, overrides=None):
        exact, visits = self.feasibility_used()
        remaining_exact = self.settings["feasibility_exact_cap"]-exact
        remaining_visits = self.settings["feasibility_term_visit_cap"]-visits
        if remaining_exact <= 0 or remaining_visits <= 0:
            raise RuntimeError("collected control feasibility-work pool exhausted")
        caps = {"max_exact_operations": remaining_exact,
                "max_envelope_term_visits": remaining_visits, "max_live_terms": 4000}
        if overrides:
            for key, value in overrides.items():
                if key in caps and value > caps[key]:
                    raise ValueError("fixture override exceeds its remaining control pool")
                caps[key] = value
        return caps

    @contextmanager
    def private(self, overrides=None):
        if self._active_private or self._active_assessment_work is not None:
            raise RuntimeError("control feasibility owners must be sequential")
        work = feasibility._Work(feasibility._caps(self.feasibility_caps(overrides)))
        self.private_work.append(work)
        self._active_private = True
        try:
            yield work
        finally:
            self._active_private = False

    def assess(self, collection, *, cap_overrides=None, **overrides):
        if self._active_private or self._active_assessment_work is not None:
            raise RuntimeError("control feasibility owners must be sequential")
        caps = self.feasibility_caps(cap_overrides)
        options = {"radius": F(4), "upper": F(5), "absolute_tolerance": F(1, 10**8),
                   "relative_tolerance": F(1, 10**8), "arithmetic_reserves": F(1, 10**12),
                   "prior_moment_enclosures": None, "panel_counts": (1, 2, 4, 8),
                   "bounding_panels": 4, "rules": ("midpoint", "simpson"),
                   "mills_orders": (0, 4, 8), "precision": 64}
        options.update(overrides)
        self._active_assessment_work = {}
        try:
            result = feasibility.assess_collected_feasibility(collection, **options,
                                                             caps=caps, progress=self.forward)
            self._active_assessment_work.update(result.get("work", {}))
            return result
        finally:
            self.assessment_work.append(dict(self._active_assessment_work))
            self._active_assessment_work = None

    def snapshot(self):
        exact, visits = self.feasibility_used()
        native = self.budget.counts["exact_products"]
        return {"native": self.budget.snapshot(), "independent_exact_operations": self.target_operations,
                "feasibility_exact_operations": exact, "total_exact_operations": native+self.target_operations+exact,
                "feasibility_envelope_term_visits": visits, "settings": self.settings,
                "collection_attempts": self.collection_attempts, "collections_constructed": len(self.collections),
                "collection_statistics": [row.statistics() for row in self.collections],
                "source_algebra_statistics": [row.statistics() for row in self.algebras],
                "private_feasibility_work": [row.snapshot() for row in self.private_work],
                "public_feasibility_work": deepcopy(self.assessment_work),
                "forbidden_evaluator_calls": self.forbidden_evaluator_calls,
                "expected_rejections": self.expected_rejections, "detail_rows": self.level_count,
                "Decimal_work": "counted in subsystem records; finite fixture loops, no standalone Decimal cap",
                "pool_accounting": "80/10/10 ceilings; only actual operations counted, not full reservations"}

    def run(self, name, action):
        self.name, self.rows = name, []
        try:
            action(self)
            result = {"name": name, "passed": True, "levels": list(self.rows), "work": self.snapshot()}
            self.groups.append(result)
            self.forward({"stage": "collected_control_completed", "control_result": result})
        except Exception as exc:
            result = {"name": name, "passed": False, "levels": list(self.rows),
                      "exception": type(exc).__name__, "message": str(exc),
                      "traceback": traceback.format_exc(), "work": self.snapshot()}
            try:
                self.forward({"stage": "collected_control_exception", "control_result": result})
            except Exception:
                pass
            raise


def _primitive_term(output, primitive, coefficient=1, k=0, derivative=0, beta=None):
    return {(output[0], output[1], F(1, 2) if beta is None else beta,
             k, primitive, derivative): F(coefficient)}


def _scalar_controls(h):
    for ell, magnetic, laurent, expected in (
        (0, 0, {(1, 0): F(7, 9)}, _target({-1: F(7, 9)}, U={-1: F(-1, 16)})),
        (1, 1, {(2, 0): F(-5, 7)}, _target({-3: F(-5, 7)}, {-2: F(-1, 32)}, {-3: F(-1, 32)})),
    ):
        mode = ell, magnetic
        collection = h.collect(slots={"u": {mode: laurent}}, profiles={"u": {mode: {0: F(1)}}},
            terms={"F3": _primitive_term(mode, ("u", *mode))})
        family = collection.family("F3")
        h.maps("scalar_C_l"+str(ell), family.weighted_derivative(mode, 0, 0), expected,
               source="r^ell H_ell,m(n) exp(-r²)", inverse_alpha="1/8")
        h.check("scalar_support_l"+str(ell), family.mode_keys == (mode,), modes=family.mode_keys)


def _chi_controls(h):
    # H11=-x, H1,-1=-y, H10=z. These explicit signs are not obtained
    # from the collector or its angular derivative-channel implementation.
    for axis, mode, sign in ((0, (1, 1), -1), (1, (1, -1), -1), (2, (1, 0), 1)):
        vector = "V"+str(axis)
        collection = h.collect(slots={vector: {(0, 0): {}}, "chi": {mode: {}}},
            profiles={vector: {(0, 0): {0: F(1)}}},
            terms={"F3": _primitive_term(mode, ("chi", *mode))})
        expected = _target(E={-2: F(-sign, 8)}, U={-1: F(sign, 4), -3: F(-sign, 8)})
        h.maps("chi_monopole_axis"+str(axis), collection.family("F3").weighted_derivative(mode, 0, 0), expected)
        identifiers = collection.coefficient_error_bounds
        needed = {("chi", *mode, 0, 0), ("chi", *mode, 2, 0)}
        h.check("chi_trace_slots_axis"+str(axis), needed <= set(identifiers)
                and all(identifiers[key] is None for key in needed),
                required=sorted(needed), actual=dict(identifiers),
                meaning="Both ideal trace powers remain uncertainty slots, never nominal replacements")
    modes = ((0, 0), (2, 0))
    collection = h.collect(slots={"V2": {(1, 0): {}}, "chi": {mode: {} for mode in modes}},
        profiles={"V2": {(1, 0): {0: F(1)}}},
        terms={"F3": {**_primitive_term((0, 0), ("chi", 0, 0)),
                      **_primitive_term((2, 0), ("chi", 2, 0))}})
    h.maps("chi_z_gaussian_lower", collection.family("F3").weighted_derivative((0, 0), 0, 0),
           _target(U={-1: F(-1, 12)}))
    h.maps("chi_z_gaussian_upper", collection.family("F3").weighted_derivative((2, 0), 0, 0),
           _target(E={-4: F(-1, 8)}, U={-3: F(1, 12), -5: F(-1, 8)}),
           independent_angular_identity="z²-r²/3=(2/3)H20")


def _anchor_controls(h):
    binary_tenth = F(3602879701896397, 36028797018963968)
    mode = (0, 0)
    anchors = {
        ("u", 0, 0, 1, 0): {"computed_coefficient": binary_tenth, "absolute_error_bound": F(0)},
        ("u", 0, 0, 3, 0): {"computed_coefficient": F(-2, 5), "absolute_error_bound": F(0)},
        ("u", 0, 0, 5, 0): {"computed_coefficient": F(0), "absolute_error_bound": F(7, 11)},
        ("V0", 0, 0, 5, 0): {"computed_coefficient": F(0), "absolute_error_bound": F(7, 11)},
    }
    terms = {"F3": {**_primitive_term(mode, ("u", 0, 0)),
                    **_primitive_term(mode, ("V0", 0, 0), -1)},
             "r0": {**_primitive_term(mode, ("u", 0, 0), 2, derivative=1),
                    **_primitive_term(mode, ("V0", 0, 0), -2, derivative=1)}}
    collection = h.collect(slots={"u": {mode: {(1, 0): 0.1, (3, 0): F(-2, 5)}},
                                  "V0": {mode: {}}}, terms=terms, anchors=anchors)
    h.maps("all_computed_Laurent_terms_retained", collection.family("F3").weighted_derivative(mode, 0, 0),
           _target({-1: binary_tenth, -3: F(-2, 5)}),
           float_surrogate="0.1 means its exact binary64 coefficient")
    h.maps("computed_Laurent_Ds_retained", collection.family("r0").weighted_derivative(mode, 0, 0),
           _target({-3: -binary_tenth, -5: F(6, 5)}))
    sensitivities = collection.family("F3").coefficient_sensitivities(mode)
    h.maps("zero_central_u_error_sensitivity", sensitivities["u", 0, 0, 5, 0], _target({-5: F(1)}))
    h.maps("zero_central_V_error_sensitivity", sensitivities["V0", 0, 0, 5, 0], _target({-5: F(-1)}))
    for family, power, coefficient in (("F3", -5, F(14, 11)), ("r0", -7, F(70, 11))):
        row = collection.family(family).inherited_weighted_envelope(mode, 0, 0)
        expected = {(F(1, 2), power): coefficient}
        h.check("independent_errors_do_not_cancel_"+family,
                row["available"] and dict(row["envelope"].terms) == expected,
                actual=dict(row["envelope"].terms), expected=expected,
                included_in_nominal_acceptance=row["included_in_nominal_acceptance"])
    h.check("input_anchor_table_preserved", anchors["u", 0, 0, 5, 0]["computed_coefficient"] == 0
            and collection.catalog.scalars["u"].exterior_modes[mode][1, 0] == binary_tenth,
            catalog=collection.catalog.scalars["u"].exterior_modes)


def _put_target(h, target, power, coefficient):
    h.target_charge()
    value = target.get(power, F(0))+coefficient
    if value:
        target[power] = value
    else:
        target.pop(power, None)


def _gaussian_polynomial(beta, order):
    # Closed derivatives D^n exp(-beta*r²)/exp(-beta*r²), written
    # independently rather than generated with the collector recurrence.
    tables = {
        F(1, 2): ({0: 1}, {1: -1}, {2: 1, 0: -1}, {3: -1, 1: 3}, {4: 1, 2: -6, 0: 3}),
        F(1): ({0: 1}, {1: -2}, {2: 4, 0: -2}, {3: -8, 1: 12}, {4: 16, 2: -48, 0: 12}),
        F(3, 2): ({0: 1}, {1: -3}, {2: 9, 0: -3}, {3: -27, 1: 27}, {4: 81, 2: -162, 0: 27}),
    }
    return tables[beta][order]


def _monomial_gaussian_derivative(h, power, beta, order):
    result, falling = {}, 1
    for differentiated in range(order+1):
        if differentiated:
            h.target_charge()
            falling *= power-differentiated+1
        for shift, gaussian_coefficient in _gaussian_polynomial(beta, order-differentiated).items():
            h.target_charge(2)
            value = comb(order, differentiated)*falling*gaussian_coefficient
            _put_target(h, result, power-differentiated+shift, F(value))
    return result


def _closed_weighted_target(h, parts, weight, order):
    result = _target()
    for name, beta in (("A", F(1, 2)), ("E", F(3, 2))):
        for power, coefficient in parts[name].items():
            for exponent, value in _monomial_gaussian_derivative(h, power+weight, beta, order).items():
                h.target_charge()
                _put_target(h, result[name], exponent, coefficient*value)
    for power, coefficient in parts["U"].items():
        for exponent, value in _monomial_gaussian_derivative(h, power+weight, F(1, 2), order).items():
            h.target_charge()
            _put_target(h, result["U"], exponent, coefficient*value)
        # U0^(j)=-D^(j-1)exp(-r²), j>=1. Ordinary Leibniz, not
        # differentiation of the collector's A/E/U recurrence.
        for j in range(1, order+1):
            first = _monomial_gaussian_derivative(h, power+weight, F(1, 2), order-j)
            second = _gaussian_polynomial(F(1), j-1)
            for a, c in first.items():
                for b, d in second.items():
                    h.target_charge(3)
                    _put_target(h, result["E"], a+b, -coefficient*comb(order, j)*c*d)
    return result


def _derivative_controls(h):
    mode = (0, 0)
    collection = h.collect(slots={"u": {mode: {}}}, profiles={"u": {mode: {0: F(1)}}},
        terms={"F3": _primitive_term(mode, ("u", *mode), -16, k=1),
               "r0": _primitive_term(mode, ("u", *mode), -16, k=2)})
    literals = (
        ("F3", 2, _target(E={2: F(4), 0: F(-2)}, U={3: F(1), 1: F(-3)})),
        ("F3", 4, _target(E={4: F(40), 2: F(-96), 0: F(20)},
                           U={5: F(1), 3: F(-10), 1: F(15)})),
        ("r0", 4, _target(E={6: F(40), 4: F(-200), 2: F(204), 0: F(-24)},
                          U={7: F(1), 5: F(-18), 3: F(75), 1: F(-60)})),
    )
    for family, order, expected in literals:
        h.maps("fixed_basis_"+family+"_Dr"+str(order),
               collection.family(family).weighted_derivative(mode, 0, order), expected)
        independent = _closed_weighted_target(h, _target(U={1 if family == "F3" else 3: F(1)}), 0, order)
        h.maps("closed_Leibniz_anchor_"+family+"_Dr"+str(order), independent, expected)
    output = (1, -1)
    terms = {(1, -1, F(1, 2), 0, None, 0): F(1),
             (1, -1, F(3, 2), 1, None, 0): F(2),
             **_primitive_term(output, ("u", 0, 0), -16, k=1)}
    mixed = h.collect(slots={"u": {mode: {}}}, profiles={"u": {mode: {0: F(1)}}}, terms={"F3": terms})
    base = _target(A={0: F(1)}, E={2: F(2)}, U={1: F(1)})
    h.maps("mixed_source_exact_basis", mixed.family("F3").weighted_derivative(output, 0, 0), base)
    for moment, weight in zip(("B", "C", "T", "T1"), (1, 3, 4, 6)):
        for order in (2, 4):
            expected = _closed_weighted_target(h, base, weight, order)
            h.maps("weighted_"+moment+"_Dr"+str(order),
                mixed.family("F3").weighted_derivative(output, weight, order), expected,
                weight=weight, ell=1, independent_method="closed Gaussian polynomials plus ordinary Leibniz")


def _decimal_reference_interval(h, coefficient, beta, radius):
    h.target_charge(5)
    with localcontext() as context:
        context.prec, context.rounding = 96, ROUND_HALF_EVEN
        argument = -Decimal(beta.numerator)/Decimal(beta.denominator)*Decimal(radius*radius)
        lower_exp, upper_exp = argument.exp().next_minus(), argument.exp().next_plus()
        context.rounding = ROUND_FLOOR
        lower = Decimal(coefficient.numerator)*lower_exp/Decimal(coefficient.denominator)
        context.rounding = ROUND_CEILING
        upper = Decimal(coefficient.numerator)*upper_exp/Decimal(coefficient.denominator)
    return lower, upper


def _mills_controls(h):
    # Absolute values of the independently tabulated asymptotic coefficients.
    factors = (F(1, 2), F(1, 4), F(3, 8), F(15, 16), F(105, 32),
               F(945, 64), F(10395, 128), F(135135, 256), F(2027025, 512))
    with h.private() as work:
        for retained in (0, 1, 4, 8):
            parts = ({}, {-1: F(-1, 2)}, {0: F(1)})
            with feasibility._mills_envelope(parts, retained, work) as (actual, metadata):
                expected = ({(F(3, 2), -1): F(1)} if retained == 0 else
                            {(F(3, 2), -2*j-1): factors[j] for j in range(1, retained+1)})
                h.target_charge(len(actual)+len(expected))
                h.check("Mills_leading_cancellation_n"+str(retained), actual == expected,
                        actual=dict(actual), expected=expected, metadata=metadata)
                h.check("Mills_remainder_n"+str(retained),
                        metadata["remainder_sign"] == (-1)**retained
                        and F(metadata["remainder_factor"]) == factors[retained]
                        and metadata["remainder_radial_power"] == -2*retained-1,
                        metadata=metadata, expected_factor=factors[retained])
            partial = {-2*j-1: (-1)**j*factors[j] for j in range(retained)}
            derivative = {}
            for power, coefficient in partial.items():
                h.target_charge(2)
                _put_target(h, derivative, power-1, power*coefficient)
                _put_target(h, derivative, power+1, -2*coefficient)
            expected_derivative = ({} if retained == 0 else
                                   {0: F(-1), -2*retained: 2*(-1)**retained*factors[retained]})
            h.check("Mills_integrated_remainder_identity_n"+str(retained), derivative == expected_derivative,
                    actual=derivative, expected=expected_derivative,
                    identity="D(exp(-r²)S_n)=exp(-r²)[-1+(-1)^n(2n-1)!!/(2^n r^(2n))]")
        with feasibility._mills_envelope(({}, {-1: F(1, 2)}, {0: F(-1)}), 4, work) as (actual, metadata):
            expected = {(F(3, 2), -2*j-1): factors[j] for j in range(1, 5)}
            h.check("Mills_signed_U_same_valid_majorant", actual == expected, actual=dict(actual), expected=expected)
        engine = feasibility._Upper(64, work)
        bounds = feasibility._Bounds(F(4), F(5), 4, engine, work,
            progress=lambda row: h.forward({"stage": "collected_control_bound_plan", "plan_result": row}))
        try:
            for beta in (F(1, 2), F(3, 2)):
                for power in (-1, 0, 1, 2, 3):
                    actual = bounds.tail({(beta, power): F(1)})
                    radius = 5
                    h.target_charge(12)
                    if power == -1:
                        coefficient = F(1)/(2*beta*radius**2)
                    elif power == 0:
                        coefficient = F(1)/(2*beta*radius)
                    elif power == 1:
                        coefficient = F(1)/(2*beta)
                    elif power == 2:
                        coefficient = F(radius)/(2*beta)+F(1)/(4*beta*beta*radius)
                    else:
                        coefficient = F(radius*radius)/(2*beta)+F(1)/(2*beta*beta)
                    lower, upper = _decimal_reference_interval(h, coefficient, beta, radius)
                    with localcontext() as context:
                        context.prec, context.rounding = 96, ROUND_CEILING
                        loose_upper = upper*(1+Decimal("1e-55"))
                    h.check("Gaussian_bound_beta"+str(beta)+"_power"+str(power),
                            lower <= actual <= loose_upper,
                            actual_upper=actual, independent_lower=lower, independent_upper=upper,
                            comparison_relative_allowance="1e-55",
                            reference="closed declared positive Gaussian-tail majorant, not a new inverse")
        finally:
            bounds.close()


def _polynomial_rule(h, degree, coefficient, panels, rule):
    radius, width = F(4), F(1, panels)
    h.target_charge(4)
    integral = coefficient*(F(5)**(degree+1)-F(4)**(degree+1))/(degree+1)
    quadrature = F(0)
    for panel in range(panels):
        a, b = radius+panel*width, radius+(panel+1)*width
        midpoint = (a+b)/2
        if rule == "midpoint":
            h.target_charge(degree+5)
            quadrature += width*coefficient*midpoint**degree
        else:
            h.target_charge(3*degree+10)
            quadrature += width*coefficient*(a**degree+4*midpoint**degree+b**degree)/6
    return integral, quadrature


def _quadrature_controls(h):
    with h.private() as work:
        engine = feasibility._Upper(64, work)
        bounds = feasibility._Bounds(F(4), F(5), 4, engine, work)
        try:
            for rule, degree, coefficient, derivative in (
                ("midpoint", 2, F(3), Decimal(6)), ("simpson", 4, F(15), Decimal(360))):
                for panels in (1, 2, 4, 8):
                    actual = bounds.remainder((derivative,)*4, panels, rule)
                    h.target_charge(3)
                    expected = F(1, 4*panels**2) if rule == "midpoint" else F(1, 8*panels**4)
                    integral, quadrature = _polynomial_rule(h, degree, coefficient, panels, rule)
                    signed_error = integral-quadrature if rule == "midpoint" else quadrature-integral
                    h.check(rule+"_exact_polynomial_N"+str(panels), F(actual) == expected == signed_error,
                            actual_bound=actual, exact_target=expected, exact_signed_error=signed_error,
                            exact_integral=integral, exact_quadrature=quadrature,
                            panel_width=str(F(1, panels)))
            nonconstant = tuple(Decimal(16+j)/4 for j in (1, 2, 3, 4))
            for panels in (1, 2, 4, 8):
                actual = bounds.remainder(nonconstant, panels, "midpoint")
                h.target_charge(15)
                if panels < 4:
                    stride = 4//panels
                    expected = F(1, 24*panels**3)*sum(F(nonconstant[k+stride-1]) for k in range(0, 4, stride))
                else:
                    expected = F(1, 24*panels**2)*sum(map(F, nonconstant))/4
                integral, quadrature = _polynomial_rule(h, 3, F(1, 6), panels, "midpoint")
                h.check("nonconstant_partition_coverage_N"+str(panels),
                        F(actual) >= expected >= integral-quadrature
                        and F(actual)-expected <= expected/F(10**55),
                        actual_bound=actual, exact_supremum_rule=expected,
                        independent_polynomial_error=integral-quadrature)
            h.check("weighted_cell_sum_reuse_recorded", bounds.statistics()["weighted_cell_sum_cache_hits"] > 0,
                    statistics=bounds.statistics())
        finally:
            bounds.close()


def _zero_collection(h, bound):
    identifier = ("u", 0, 0, 1, 0)
    return h.collect(slots={"u": {(0, 0): {(1, 0): F(0)}}},
        terms={"F3": _primitive_term((0, 0), ("u", 0, 0))},
        anchors={identifier: {"computed_coefficient": F(0), "absolute_error_bound": bound,
                              "provenance": {"synthetic_uncertainty_not_zeroed": True}}})


def _assessment_summary(result):
    return {key: result.get(key) for key in ("status", "complete_coverage", "reason",
        "settings", "work", "bound_statistics", "selected_schedule", "last_envelope_plan",
        "failure", "full_provider_acceptance_established", "arithmetic_reserve_verified")}


def _zero_feasibility_controls(h):
    outcomes = []
    for label, inherited_bound in (("positive_known", F(1, 4)), ("unavailable", None)):
        collection = _zero_collection(h, inherited_bound)
        family = collection.family("F3")
        h.maps("zero_nominal_"+label, family.weighted_derivative((0, 0), 0, 0), _target())
        metadata = family.inherited_weighted_envelope((0, 0), 0, 0)
        if inherited_bound is None:
            h.check("missing_error_is_unavailable", not metadata["available"]
                    and metadata["envelope"] is None
                    and metadata["missing_error_ids"] == (("u", 0, 0, 1, 0),), metadata=metadata)
        else:
            expected = {(F(1, 2), -1): F(1, 4)}
            h.check("zero_nominal_has_positive_inherited_bound", metadata["available"]
                    and dict(metadata["envelope"].terms) == expected,
                    actual=dict(metadata["envelope"].terms), expected=expected)
        result = h.assess(collection)
        outcomes.append(result)
        h.check("complete_zero_feasibility_"+label,
                result["status"] == "feasible" and result["complete_coverage"]
                and len(result["moments"]) == 16 and len(result["families"]) == 4
                and all(row["status"] == "feasible" for row in result["moments"]),
                result=_assessment_summary(result), completed_moments=len(result["moments"]))
        h.check("zero_feasibility_reserves_remain_unverified_"+label,
                not result["arithmetic_reserve_verified"]
                and not result["full_provider_acceptance_established"]
                and not result["accuracy_certified"]
                and not result["settings"]["relative_tolerance_used_to_increase_allowance"]
                and result["settings"]["arithmetic_reserves"] == {name: "1/1000000000000" for name in ("B", "C", "T", "T1")},
                settings=result["settings"], nominal_scope=result["scope"])
        f3 = next(row for row in result["families"] if row["name"] == "F3")
        reported = f3["inherited_coefficient_metadata"][0]
        h.check("feasibility_truthful_inheritance_"+label,
                reported["available"] is (inherited_bound is not None)
                and not reported["included_in_nominal_budget"]
                and not reported["inherited_integrated_error_assessed"], reported=reported)
        h.check("zero_feasibility_no_numerical_source_work_"+label,
                result["work"]["field_calls"] == result["work"]["source_point_calls"]
                == result["work"]["inverse_calls"] == result["work"]["quadrature_integrand_evaluations"] == 0,
                work=result["work"])
    h.check("nominal_budgets_unchanged_by_inheritance_availability",
            outcomes[0]["moments"] == outcomes[1]["moments"],
            compared_moments=len(outcomes[0]["moments"]),
            statement="Unknown inherited errors are neither zeroed nor put into nominal acceptance")


def _diagnostics(catalog):
    rows = {}
    for name, scalar in catalog.scalars.items():
        inverse = "C" if name == "u" else "P"
        rows[name] = {"inverse": inverse, "residual_policy": "exact_correction",
            "base": {"inverse": inverse, "harmonic_convention": "unnormalized_real_H_lm",
                     "radius": float(scalar.radius_exact), "rows": [{"mode": list(mode)} for mode in scalar.mode_keys],
                     "mode_count": len(scalar.mode_keys)},
            "exterior": [{"mode": list(mode), "terms": [
                {"p": p, "q": q, "coefficient": float(c)} for (p, q), c in scalar.exterior_modes[mode].items()]}
                         for mode in scalar.mode_keys]}
    return {"u": rows["u"], "W1": {"first_inverse": [rows["V"+str(i)] for i in range(3)],
                                    "second_inverse": rows["chi"]}}


def _guard_controls(h):
    zero = _zero_collection(h, None)
    diagnostics = _diagnostics(zero.catalog)
    parsed = FirstExteriorCatalog.from_diagnostics(diagnostics, provenance={"synthetic_data_only": True})
    h.check("data_only_diagnostics_catalog", parsed.radius_exact == F(4)
            and parsed.scalars["u"].mode_keys == ((0, 0),)
            and dict(parsed.scalars["u"].exterior_modes[0, 0]) == {(1, 0): F(0)},
            radius=parsed.radius_exact, u_modes=parsed.scalars["u"].mode_keys)
    bad = json.loads(json.dumps(diagnostics))
    bad["u"]["base"]["harmonic_convention"] = "normalized_Y"
    h.expect("reject_harmonic_normalization_mismatch",
             lambda: FirstExteriorCatalog.from_diagnostics(bad, provenance={}), ValueError, "harmonic normalization")
    h.expect("reject_nonbinary_exact_anchor", lambda: ScalarExteriorCatalog(((0, 0),),
             {(0, 0): {}}, F(1, 8), F(1, 10)), ValueError, "binary64 anchor")
    h.expect("reject_missing_catalog_family", lambda: FirstExteriorCatalog(F(4), {}, {}),
             ValueError, "u,V0,V1,V2,chi")
    h.expect("reject_nonunit_first_PG_rate", lambda: h.collect(profile_beta=F(2)), ValueError, "beta-one")
    h.expect("reject_unknown_primitive", lambda: h.collect(terms={
        "F3": _primitive_term((0, 0), ("u", 0, 0))}), ValueError, "unknown/missing primitive")
    h.expect("reject_omitted_chi_channel", lambda: h.collect(slots={"V0": {(0, 0): {}}},
        profiles={"V0": {(0, 0): {0: F(1)}}}), ValueError, "omits a nonzero")
    h.expect("reject_anchor_central_replacement", lambda: h.collect(slots={"u": {(0, 0): {}}},
        anchors={("u", 0, 0, 1, 0): {"computed_coefficient": F(1), "absolute_error_bound": F(1)}}),
        ValueError, "replace a computed")
    h.expect("reject_unsupported_local_rate", lambda: h.collect(terms={
        "F3": {(0, 0, F(1), 0, None, 0): F(1)}}), ValueError, "outside the collected basis")
    h.expect("reject_tiny_collection_cap", lambda: h.collect(slots={"u": {(0, 0): {}}},
        profiles={"u": {(0, 0): {0: F(1)}}}, cap_overrides={"max_exact_operations": 1}),
        CollectedExteriorLimitError, "exact_operations")
    h.expect("reject_zero_arithmetic_reserve", lambda: h.assess(zero, arithmetic_reserves=F(0)),
             ValueError, "strictly positive")
    h.expect("reject_prior_without_supported_identity_gate", lambda: h.assess(zero, prior_moment_enclosures={}),
             ValueError, "prior_moment_enclosures=None")
    h.expect("reject_assessment_anchor_mismatch", lambda: h.assess(zero, radius=F(5), upper=F(6)),
             ValueError, "exact collection anchor")
    h.expect("reject_unbounded_decimal_tolerance", lambda: h.assess(zero, absolute_tolerance="1e-1000000000"),
             ValueError, "digits/exponent")
    h.expect("reject_Mills_order_out_of_scope", lambda: h.assess(zero, mills_orders=(17,)),
             ValueError, "Mills retained terms")
    partial = h.collect(terms={"r0": {(0, 0, F(1, 2), 0, None, 0): F(1)}})
    with h.deliberate("return_unresolved_after_partial_coverage"):
        result = h.assess(partial, cap_overrides={"max_envelope_term_visits": 1})
        h.expected_rejections += 1
        plan = result["last_envelope_plan"]
        h.check("return_unresolved_after_partial_coverage",
                result["status"] == "unresolved" and not result["complete_coverage"]
                and result["reason"] == "declared_work_cap" and len(result["moments"]) == 4
                and all(row["family"] == "F3" for row in result["moments"])
                and result["partial_moment"]["family"] == "r0"
                and plan["exact_upcoming_term_visits"] > plan["remaining_term_visits"]
                and result["work"]["envelope_term_visits"] == 0,
                expected_rejection=True, result=_assessment_summary(result),
                retained_completed_moments=len(result["moments"]),
                unfinished_moment=result["partial_moment"])
    with h.deliberate("return_unresolved_tiny_exact_cap"):
        result = h.assess(zero, cap_overrides={"max_exact_operations": 1})
        h.expected_rejections += 1
        h.check("return_unresolved_tiny_exact_cap", result["status"] == "unresolved"
                and not result["complete_coverage"] and result["reason"] == "declared_work_cap"
                and result["work"]["exact_operations"] <= 1,
                expected_rejection=True, result=_assessment_summary(result))
    with h.deliberate("insufficient_reserve_budget_is_unresolved_not_impossible"):
        result = h.assess(zero, arithmetic_reserves=F(2, 10**8), panel_counts=(1,),
                          rules=("midpoint",), mills_orders=(0,))
        h.expected_rejections += 1
        h.check("insufficient_reserve_budget_is_unresolved_not_impossible",
                result["status"] == "unresolved" and result["complete_coverage"]
                and result["reason"] == "no_declared_schedule_proved_sufficient"
                and len(result["moments"]) == 16 and result["selected_schedule"] is None,
                expected_rejection=True, result=_assessment_summary(result))
    forbidden = {key: h.budget.counts[key] for key in
                 ("fd_unknowns", "point_evaluations", "cartesian_calls", "projection_products")}
    collection_counts = [{key: collection.statistics()["work"][key]
                          for key in ("interval_operations", "point_evaluations", "u0_queries")}
                         for collection in h.collections]
    h.check("no_provider_inverse_field_or_source_evaluation",
            h.forbidden_evaluator_calls == 0 and h.budget.provider_calls == 0
            and all(value == 0 for value in forbidden.values())
            and all(value == 0 for row in collection_counts for value in row.values()),
            shared=forbidden, provider_calls=h.budget.provider_calls,
            poisoned_callback_calls=h.forbidden_evaluator_calls, collections=collection_counts)
    work = h.snapshot()
    h.check("cumulative_actual_control_work_within_partition",
            work["total_exact_operations"] <= h.settings["control_max_exact_operations"]
            and work["independent_exact_operations"] <= h.settings["independent_exact_cap"]
            and work["feasibility_exact_operations"] <= h.settings["feasibility_exact_cap"]
            and work["feasibility_envelope_term_visits"] <= h.settings["feasibility_term_visit_cap"],
            work=work)


def run_collected_controls(config, progress=None):
    """Run exactly eight bounded inline groups; intended only for tracked runs."""
    if progress is not None and not callable(progress):
        raise TypeError("progress must be callable or None")
    h = _Controls(config, progress)
    actions = (_scalar_controls, _chi_controls, _anchor_controls, _derivative_controls,
               _mills_controls, _quadrature_controls, _zero_feasibility_controls, _guard_controls)
    for name, action in zip(GROUP_NAMES, actions):
        h.run(name, action)
    return _json({"passed": len(h.groups) == 8 and all(row["passed"] for row in h.groups),
        "group_count": len(h.groups), "required_groups": list(GROUP_NAMES),
        "groups": h.groups, "work": h.snapshot(), "settings": h.settings,
        "source_point_evaluations": 0, "provider_constructions": 0, "inverse_solves": 0,
        "accuracy_certified": False, "production_feasibility_established": False,
        "scope": "exact rational fixture comparisons and bounded directed-arithmetic/interface controls"})
