"""Six inline actual-Simpson controls; import is inert.

One signed three-mode PG fixture is integrated at8192 panels and reused.
Expected moments and response jets come from the separately audited Gaussian
radial companion. Additional direct CollectedFamily evaluations exercise its
nonzero U0 numerical branch, without another quadrature or inverse solve.

CONTROL_GROUPS fixes the required group count. Complete groups/levels/failures
emit collected_simpson_control_completed/control_result,
collected_simpson_control_level_completed/level_result, and
collected_simpson_control_exception/control_result. Named deliberate failures
annotate all nested events. Actual work and reserved resource ceilings are
separate. Every construction/evaluation occurs only within the tracked entry.
"""

from collections.abc import Mapping
from contextlib import contextmanager
from copy import deepcopy
from decimal import Decimal as D, localcontext, ROUND_CEILING
from fractions import Fraction as F
from math import comb, isfinite
from types import MappingProxyType
import json
import traceback

from collected_simpson_reference import CollectedSimpsonExteriorTail, CollectedSimpsonLimitError
from collected_third_exterior import FirstExteriorCatalog, ScalarExteriorCatalog, collect_third_exterior
from gaussian_radial_reference import GaussianRadialSource
from localized_exterior_reference import GaussianEnvelope
from localized_exterior_controls import _DecimalReference
from spherical_origin_reference import SourceAlgebra
from spherical_york_reference import WorkBudget


CONTROL_GROUPS = (
    "signed_pg_moments", "public_correction_and_cache", "derivative_provider_transfer",
    "zero_and_inherited_uncertainty", "arithmetic_and_moment_rejections",
    "guards_work_and_provenance",
)
MODES = ((0, 0), (1, -1), (2, 1))
MOMENTS = ("B", "C", "T", "T1")


def _json(value):
    if isinstance(value, F):
        return str(value)
    if isinstance(value, D):
        return str(value)
    if isinstance(value, Mapping):
        if all(isinstance(key, str) for key in value):
            return {key: _json(item) for key, item in value.items()}
        return [{"key": _json(key), "value": _json(item)} for key, item in value.items()]
    if isinstance(value, (tuple, list)):
        return [_json(item) for item in value]
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    raise TypeError("Unsupported control evidence type")


def _settings(config):
    if not isinstance(config, Mapping):
        raise TypeError("config must be a mapping")
    defaults = {"precision": 64, "reference_precision": 96, "panels": 8192,
        "absolute_tolerance": "1e-8", "relative_tolerance": "1e-8", "arithmetic_reserves": "1e-10",
        "max_provider_objects": 24, "max_callback_points": 50_000,
        "max_interval_operations": 50_000_000, "max_bound_visits": 250_000,
        "max_bound_exact_operations": 2_000_000, "max_reference_operations": 20_000_000,
        "max_reference_sources": 8, "max_reference_moment_steps": 250_000,
        "max_reference_points": 5000, "max_reference_exact_products": 500_000,
        "max_exact_operations": 1_000_000, "max_detail_rows": 5000}
    result = {key: config.get("simpson_control_"+key, value) for key, value in defaults.items()}
    for key in defaults:
        if key not in ("absolute_tolerance", "relative_tolerance", "arithmetic_reserves"):
            if type(result[key]) is not int or result[key] <= 0:
                raise ValueError("simpson_control_"+key+" must be a positive integer")
    if not 32 <= result["precision"] <= 128 or not 96 <= result["reference_precision"] <= 128:
        raise ValueError("Control precision requires32..128; reference96..128")
    n = result["panels"]
    if n < 128 or n > 8192 or n & (n-1):
        raise ValueError("Control panels must be a power of two in128..8192")
    for key in ("absolute_tolerance", "relative_tolerance", "arithmetic_reserves"):
        value = D(str(result[key]))
        if not value.is_finite() or value < 0 or (key != "relative_tolerance" and value == 0):
            raise ValueError("Control tolerances/reserve must be finite and have declared signs")
        if value and (len(value.as_tuple().digits) > 4096 or abs(value.as_tuple().exponent) > 4096):
            raise ValueError("Control tolerance exceeds finite representation limits")
        result[key] = str(value)
    result.update({"groups": list(CONTROL_GROUPS), "group_count": len(CONTROL_GROUPS),
                   "fixture_moment_radii": [4, 5], "fixture_upper": 12,
                   "collected_numeric_radii": [4, 5, 12], "reference_max_series_terms": 2048,
                   "actual_work_is_not_reserved_work": True, "accuracy_certified": False})
    return result


class _Reference(_DecimalReference):
    def __init__(self, harness):
        self.harness = harness
        super().__init__(harness.settings["reference_precision"])

    def enclose(self, lower, upper):
        self.harness.charge("reference_operations")
        return super().enclose(lower, upper)

    def exp(self, value):
        self.harness.charge("reference_operations")
        return super().exp(value)


class _Radial:
    def __init__(self, A, E, U=None):
        self.A, self.E, self.U = (MappingProxyType(dict(row)) for row in (A, E, U or {}))


def _put(h, target, power, coefficient):
    h.charge("exact_operations")
    value = target.get(power, F(0))+coefficient
    if value:
        target[power] = value
    else:
        target.pop(power, None)


def _dr(h, polynomial, beta):
    result = {}
    for power, coefficient in polynomial.items():
        if power:
            _put(h, result, power-1, power*coefficient)
        _put(h, result, power+1, -2*beta*coefficient)
    return result


def _ds(h, polynomial, beta):
    result = {}
    for power, coefficient in polynomial.items():
        if power:
            _put(h, result, power-1, power*coefficient)
        _put(h, result, power, -beta*coefficient)
    return result


class _Fixture:
    """Independent exact PG algebra and directed callback, no Simpson reuse."""
    def __init__(self, h, *, zero=False, wide_error=0.0, behavior=None):
        self.h, self.ref = h, h.ref
        self.name, self.radius_exact = "fixture", F(4)
        self.mode_keys = ((0, 0),) if zero else MODES
        self.wide_error, self.behavior = float(wide_error), behavior
        self.calls, self.call_rows = 0, []
        self.original_signed_zero_terms = ((F(1), F(-1)) if zero else ())
        self.terms = ({(0, 0): {F(1, 2): {}}} if zero else {
            (0, 0): {F(1, 2): {0: F(1), 1: F(-1, 4)}, F(3, 2): {0: F(1, 3)}},
            (1, -1): {F(1, 2): {0: F(-1, 5)}, F(3, 2): {0: F(2, 3)}},
            (2, 1): {F(1, 2): {0: F(1)}}})
        self.derivatives, self.envelopes = {}, {}
        for mode, terms in self.terms.items():
            self.derivatives[mode] = {}
            envelopes = [dict(), dict(), dict()]
            for beta, polynomial in terms.items():
                rows = [dict(polynomial)]
                for _ in range(2):
                    rows.append(_ds(h, rows[-1], beta))
                self.derivatives[mode][beta] = rows
                for j, row in enumerate(rows):
                    for power, coefficient in row.items():
                        key = beta, 2*power
                        envelopes[j][key] = envelopes[j].get(key, F(0))+abs(coefficient)
            self.envelopes[mode] = tuple(GaussianEnvelope(row) for row in envelopes)

    def weighted_derivative(self, mode, k, order):
        if mode not in self.mode_keys:
            raise ValueError("Unknown fixture mode")
        parts = {F(1, 2): {}, F(3, 2): {}}
        for beta, polynomial in self.terms[mode].items():
            row = {2*p+k: c for p, c in polynomial.items()}
            for _ in range(order):
                row = _dr(self.h, row, beta)
            parts[beta] = row
        return _Radial(parts[F(1, 2)], parts[F(3, 2)])

    def source_regular_jets(self, radius, order=2):
        if not isinstance(radius, F) or order not in (0, 1, 2):
            raise TypeError("Fixture source requires exact Fraction and regular order0..2")
        self.h.charge("callback_points")
        self.calls += 1
        if len(self.call_rows) < 16:
            self.call_rows.append({"radius_exact": str(radius), "order": order})
        if self.behavior == "fail_third" and self.calls == 3:
            raise _InjectedLimit("deliberate third callback cap")
        square = self.ref.number(radius*radius)
        exponential = {beta: self.ref.exp(self.ref.number(-beta*radius*radius))
                       for beta in {b for terms in self.derivatives.values() for b, rows in terms.items()
                                    if any(rows[j] for j in range(order+1))}}
        out = {}
        for mode in self.mode_keys:
            jets = [self.ref.number(0) for _ in range(order+1)]
            for beta, rows in self.derivatives[mode].items():
                for j in range(order+1):
                    if not rows[j]:
                        continue
                    coefficients = tuple(rows[j].get(p, F(0)) for p in range(max(rows[j])+1))
                    jets[j] = self.ref.add(jets[j], self.ref.multiply(exponential[beta],
                                                                     self.ref.polynomial(coefficients, square)))
            shown = [self.ref.display(row) for row in jets]
            out[mode] = {"values": tuple(row[0] for row in shown),
                         "absolute_errors": tuple(max(row[1], self.wide_error) for row in shown)}
        if self.behavior == "missing":
            out.pop(next(iter(out)))
        elif self.behavior == "negative_error":
            out[self.mode_keys[0]]["absolute_errors"] = (-1.0,)*(order+1)
        elif self.behavior == "nonfloat":
            out[self.mode_keys[0]]["values"] = (D(0),)*(order+1)
        return out


class _InjectedLimit(RuntimeError):
    bounded_resource_failure = True


class _Harness:
    def __init__(self, settings, progress):
        self.settings, self.progress = settings, progress
        self.counts = {"reference_operations": 0, "callback_points": 0, "exact_operations": 0}
        self.reserved = {"interval_operations": 0, "bound_visits": 0, "bound_exact_operations": 0}
        self.providers, self.reference_sources, self.collections = [], [], []
        self.provider_attempts = self.expected_rejections = self.detail_count = 0
        self.groups, self.levels, self.events = [], [], []
        self.current = self.expected_name = None
        self.ref = _Reference(self)
        self.native = WorkBudget(max_fd_unknowns=1, max_point_evaluations=128,
            max_exact_products=settings["max_exact_operations"]//2,
            max_stored_values=250_000, max_cartesian_calls=1, max_projection_products=1)
        self.main = self.fixture = None
        self.pg_sources = self.pg_tails = ()

    def charge(self, name, count=1):
        cap = self.settings["max_"+name]
        if name == "exact_operations":
            cap -= self.settings["max_exact_operations"]//2
        if self.counts[name]+count > cap:
            raise RuntimeError("Simpson controls exceed cumulative "+name)
        self.counts[name] += count

    def forward(self, event):
        row = {"control": self.current, **_json(event)}
        if self.expected_name is not None:
            row.update(expected_rejection=True, expected_rejection_name=self.expected_name)
        if event.get("stage") in ("collected_simpson_moment_completed", "collected_simpson_failure",
                                   "collected_simpson_constructor_failure"):
            self.events.append(deepcopy(row))
        if self.progress is not None:
            self.progress(row)

    def check(self, name, passed, **details):
        if self.detail_count >= self.settings["max_detail_rows"]:
            raise RuntimeError("Simpson controls exceed detail-row cap")
        row = {"name": name, "passed": bool(passed), **_json(details)}
        self.levels.append(row)
        self.detail_count += 1
        self.forward({"stage": "collected_simpson_control_level_completed", "level_result": row})
        if not passed:
            raise AssertionError(name+"; complete control evidence retained")

    @contextmanager
    def deliberate(self, name):
        previous, self.expected_name = self.expected_name, name
        try:
            yield
        finally:
            self.expected_name = previous

    def expect(self, name, action, kind, fragment):
        with self.deliberate(name):
            try:
                action()
            except kind as exc:
                self.expected_rejections += 1
                self.check(name, fragment in str(exc), expected_rejection=True,
                    expected_exception=kind.__name__, actual_exception=type(exc).__name__, message=str(exc))
            else:
                self.check(name, False, expected_rejection=True, message="required rejection did not occur")

    def provider(self, fixture, *, heavy=False, inherited=None, overrides=None):
        if self.provider_attempts >= self.settings["max_provider_objects"]:
            raise RuntimeError("Simpson control provider-object cap exceeded")
        self.provider_attempts += 1
        allocation = {"interval_operations": 10_000_000 if heavy else 500_000,
                      "bound_visits": 150_000 if heavy else 4000,
                      "bound_exact_operations": 500_000 if heavy else 20_000}
        for key, count in allocation.items():
            if self.reserved[key]+count > self.settings["max_"+key]:
                raise RuntimeError("Simpson control reserved cumulative "+key+" cap exceeded")
        options = {"allowed_moment_radii": (F(4), F(5)) if heavy else (F(4),),
            "upper": F(12) if heavy else F(5),
            "panels": self.settings["panels"] if heavy else 16,
            "bounding_panels": 128 if heavy else 2, "mills_orders": (0, 4, 8),
            "precision": self.settings["precision"],
            "absolute_tolerance": self.settings["absolute_tolerance"],
            "relative_tolerance": self.settings["relative_tolerance"],
            "arithmetic_reserves": self.settings["arithmetic_reserves"]}
        options["caps"] = {"max_moment_queries": 2, "max_quadrature_nodes": 40_000 if heavy else 128,
            "max_callback_calls": 40_100 if heavy else 256,
            "max_interval_operations": allocation["interval_operations"], "max_moment_records": 128}
        options["bounds_caps"] = {"max_exact_operations": allocation["bound_exact_operations"],
            "max_envelope_term_visits": allocation["bound_visits"], "max_live_terms": 10_000}
        options["provider_caps"] = {"max_evaluation_points": 40_100 if heavy else 256,
            "max_cached_radii": 8, "max_envelope_terms": 2000,
            "max_envelope_work": 100_000, "max_angular_products": 100_000, "max_channels": 1000}
        if overrides:
            for key, value in overrides.items():
                if key in ("caps", "bounds_caps", "provider_caps"):
                    options[key] = {**options[key], **value}
                else:
                    options[key] = value
        # Never permit a test override to exceed its disjoint reserved pool.
        if (options["caps"]["max_interval_operations"] > allocation["interval_operations"]
            or options["bounds_caps"]["max_exact_operations"] > allocation["bound_exact_operations"]
            or options["bounds_caps"]["max_envelope_term_visits"] > allocation["bound_visits"]):
            raise ValueError("Control override exceeds its reserved resource pool")
        for key, count in allocation.items():
            self.reserved[key] += count
        provider = CollectedSimpsonExteriorTail(fixture, fixture.envelopes,
            coefficient_error_envelopes=inherited, source_provenance={"synthetic_control": True},
            progress=self.forward, **options)
        self.providers.append(provider)
        return provider

    def pg(self, polynomial, beta, ell_max):
        maximum = self.settings["max_reference_sources"]
        if len(self.reference_sources) >= maximum:
            raise RuntimeError("Reference source-object cap exceeded")
        source = GaussianRadialSource(polynomial, beta, ell_max=ell_max,
            precision=self.settings["reference_precision"],
            max_products=max(1, self.settings["max_reference_exact_products"]//maximum),
            max_moment_steps=max(1, self.settings["max_reference_moment_steps"]//maximum),
            max_series_terms=2048,
            max_point_evaluations=max(1, self.settings["max_reference_points"]//maximum),
            max_terms=10_000, max_cached_radii=32)
        self.reference_sources.append(source)
        return source

    def compare(self, name, actual, target, **details):
        if isinstance(actual, Mapping):
            actual = D(actual["lower_decimal"]), D(actual["upper_decimal"])
        with localcontext() as context:
            context.prec, context.rounding = self.settings["reference_precision"], ROUND_CEILING
            gap = max(D(0), actual[0]-target[1], target[0]-actual[1])
            difference = abs((actual[0]+actual[1])/2-(target[0]+target[1])/2)
        self.check(name, gap == 0, actual_interval=actual, reference_interval=target,
                   center_difference_decimal=difference, interval_gap_decimal=gap, **details)

    def pair(self, value, error):
        exact_error = D.from_float(error)
        return self.ref.add(self.ref.number(F.from_float(value)),
                            (exact_error.copy_negate(), exact_error))

    def snapshot(self):
        statistics = [row.statistics() for row in self.providers]
        return {"actual_harness_work": dict(self.counts), "reserved_provider_ceilings": dict(self.reserved),
            "actual_provider_interval_operations": sum(x["simpson_work"]["interval_operations"] for x in statistics),
            "actual_bound_visits": sum(x["bound_work"]["envelope_term_visits"] for x in statistics),
            "actual_bound_exact_operations": sum(x["bound_work"]["exact_operations"] for x in statistics),
            "provider_statistics": statistics, "reference_statistics": [x.statistics() for x in self.reference_sources],
            "collection_statistics": [x.statistics() for x in self.collections],
            "native_work": self.native.snapshot(), "provider_attempts": self.provider_attempts,
            "reference_sources": len(self.reference_sources), "detail_rows": self.detail_count,
            "expected_rejections": self.expected_rejections,
            "failed_constructor_allocations_are_reserved_but_not_reported_as_actual_work": True}

    def run(self, name, action):
        self.current, self.levels = name, []
        try:
            action(self)
            row = {"name": name, "passed": True, "levels": deepcopy(self.levels), "work": self.snapshot()}
            self.groups.append(row)
            self.forward({"stage": "collected_simpson_control_completed", "control_result": row})
        except Exception as exc:
            row = {"name": name, "passed": False, "levels": deepcopy(self.levels),
                   "exception": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc(),
                   "work": self.snapshot(), "retained_provider_events": deepcopy(self.events)}
            try:
                self.forward({"stage": "collected_simpson_control_exception", "control_result": row})
            except Exception:
                pass
            raise


def _reference_moment(h, mode, radius, name):
    ell, _ = mode
    weight = dict(zip(MOMENTS, (1, 3, 2*ell+2, 2*ell+4)))[name]
    total = h.ref.number(0)
    for source in h.pg_sources:
        polynomial = h.fixture.terms.get(mode, {}).get(source.beta, {})
        if not polynomial:
            continue
        powers = tuple(sorted({weight+2*k for k in polynomial}))
        record = source.moment_enclosures(radius, powers)
        moments = {row["power"]: (D(row["lower_decimal"]), D(row["upper_decimal"])) for row in record["moments"]}
        for k, coefficient in polynomial.items():
            total = h.ref.add(total, h.ref.scale(moments[weight+2*k], coefficient))
    return total


def _sum_public(h, providers, method, error_method, *args, **kwargs):
    total = None
    expected_length = kwargs.get("order", 3)+1
    for provider in providers:
        values = getattr(provider, method)(*args, **kwargs)
        errors = getattr(provider, error_method)(*args, **kwargs)
        if len(values) != expected_length or len(errors) != expected_length:
            raise AssertionError("Independent reference returned a truncated jet")
        if total is None:
            total = [h.ref.number(0) for _ in values]
        total = [h.ref.add(left, h.pair(value, error)) for left, value, error in zip(total, values, errors)]
    if total is None:
        raise AssertionError("Independent reference provider list is empty")
    return tuple(total)


def _moments(h):
    h.fixture = _Fixture(h)
    half = {(0, 0, 0): F(1), (2, 0, 0): F(-1, 4), (0, 2, 0): F(-1, 4),
            (0, 0, 2): F(-1, 4), (0, 1, 0): F(1, 5), (1, 0, 1): F(-3)}
    three_half = {(0, 0, 0): F(1, 3), (0, 1, 0): F(-2, 3)}
    h.pg_sources = (h.pg(half, F(1, 2), 2), h.pg(three_half, F(3, 2), 2))
    expected = ({(0, 0, 0): F(1), (0, 0, 1): F(-1, 4), (1, -1, 0): F(-1, 5), (2, 1, 0): F(1)},
                {(0, 0, 0): F(1, 3), (1, -1, 0): F(2, 3)})
    h.check("independent_cartesian_PG_source_identity", all(dict(s.coefficients) == e for s, e in zip(h.pg_sources, expected)))
    h.pg_tails = tuple(source.exterior(F(4)) for source in h.pg_sources)
    h.main = h.provider(h.fixture, heavy=True)
    before = h.main.statistics()
    h.check("constructor_is_lazy", before["simpson_work"]["callback_calls"] == 0
            and before["simpson_work"]["interval_operations"] == 0
            and before["bound_work"]["envelope_term_visits"] == 0, statistics=before)
    for radius in (F(4), F(5)):
        for mode in MODES:
            result = h.main.moment_records(*mode, radius)
            h.check("complete_four_moment_record", set(result["moments"]) == set(MOMENTS), mode=mode, radius=radius)
            for name, row in result["moments"].items():
                h.check("actual_moment_acceptance", row["accepted"] and row["full_moment_tolerance_met"]
                        and row["arithmetic_reserve_verified"], mode=mode, radius=radius, moment=name, record=row)
                h.compare("independent_PG_moment", row, _reference_moment(h, mode, radius, name),
                          mode=mode, radius=radius, moment=name)
    stats = h.main.statistics()
    h.check("complete_two_query_all_mode_ledger", stats["accepted_queries"] == 2
            and sum(x["accepted_moment_count"] for x in stats["query_summaries"]) == 24,
            statistics=stats)
    h.check("analytic_interval_helper_count", stats["simpson_work"]["interval_operations"]
            == stats["planned_query_counts"]["quadrature_interval_operations"], statistics=stats)


def _public(h):
    provider = h.main
    for alpha in (F(1), F(1, 8)):
        for mode in MODES:
            for radius, side in ((F(0), None), (F(2), None), (F(4), "left"),
                                 (F(4), "right"), (F(5), None)):
                values = provider.outside_response_regular_jet(*mode, radius, alpha, order=3, side=side)
                errors = provider.response_error_bounds(*mode, radius, alpha, order=3, side=side)
                record = provider.response_enclosures(*mode, radius, alpha, order=3, side=side)
                if len(values) != 4 or len(errors) != 4 or len(record["regular_s_jets"]) != 4:
                    raise AssertionError("Public response truncated an order3 jet")
                targets = _sum_public(h, h.pg_tails, "outside_response_regular_jet", "response_error_bounds",
                                      *mode, radius, alpha, order=3, side=side)
                for j, (value, error, row, target) in enumerate(zip(values, errors, record["regular_s_jets"], targets)):
                    h.check("public_response_record_identity", value == row["value"] and error == row["absolute_error_bound"],
                            mode=mode, radius=radius, side=side, alpha=alpha, derivative=j)
                    h.compare("PG_full_outside_correction", row, target, mode=mode, radius=radius,
                              side=side, alpha=alpha, derivative=j)
    for radius in (F(4), F(5)):
        for mode in MODES:
            values = provider.source_regular_jet(*mode, radius, order=2)
            errors = provider.source_error_bounds(*mode, radius, order=2)
            if len(values) != 3 or len(errors) != 3:
                raise AssertionError("Public source truncated an order2 jet")
            targets = _sum_public(h, h.pg_tails, "source_regular_jet", "source_error_bounds", *mode, radius, order=2)
            for j, (value, error, target) in enumerate(zip(values, errors, targets)):
                h.compare("PG_public_source_jet", h.pair(value, error), target, mode=mode, radius=radius, derivative=j)
    before = provider.statistics()
    provider.outside_response_regular_jet(2, 1, F(5), F(1, 8), order=3)
    provider.response_error_bounds(2, 1, F(5), F(1, 8), order=3)
    after = provider.statistics()
    h.check("accepted_query_and_source_cache_reuse", before["simpson_work"]["quadrature_nodes"]
            == after["simpson_work"]["quadrature_nodes"] and before["simpson_work"]["callback_calls"]
            == after["simpson_work"]["callback_calls"] and after["simpson_work"]["source_jet_calls"] == 2,
            before=before, after=after)
    _collected_numeric(h)


def _collected_numeric(h):
    """Numerical U0/real collector controls, without any moment quadrature."""
    names = ("u", "V0", "V1", "V2", "chi")
    slots = {(0, 0): {(1, 0): F(7, 9)}, (1, 0): {(2, 0): F(-2, 7)}}
    catalog = FirstExteriorCatalog(F(4), {name: ScalarExteriorCatalog(
        tuple(slots) if name == "u" else (), slots if name == "u" else {},
        F(1, 8) if name == "u" else F(1), F(4)) for name in names},
        {"synthetic_matched_Laurent_coefficients": True, "inverse_constructed": False})
    algebra = SourceAlgebra(h.native, max_products=h.native.remaining("exact_products"),
                            max_terms=5000, max_cached_couplings=128, max_ell=2)
    expression = {(ell, m, F(1, 2), 0, ("u", ell, m), 0): F(1) for ell, m in slots}
    expressions = {name: algebra.field(expression if name == "F3" else {}) for name in ("F3", "r0", "r1", "r2")}
    profiles = {name: {"beta": F(1), "profiles": {mode: {0: F(1)} for mode in slots} if name == "u" else {},
                       "provenance": {"independent_fixture": True}} for name in names if name != "chi"}
    source = h.pg({(0, 0, 0): F(1), (0, 0, 1): F(1)}, F(1), 1)
    tail = source.exterior(F(4))
    u0_calls = []
    def u0(radius):
        u0_calls.append(str(radius))
        record = source.moment_enclosures(radius, (0,))["moments"][0]
        return {"radius_exact": radius, "lower_decimal": record["lower_decimal"],
                "upper_decimal": record["upper_decimal"], "provenance": {"public_PG_U0_enclosure": True}}
    anchors = {("u", ell, m, p, 0): {"computed_coefficient": c, "absolute_error_bound": F(0),
               "provenance": {"exact_synthetic_matching_coefficient": True}}
               for (ell, m), row in slots.items() for (p, _), c in row.items()}
    collection = collect_third_exterior(expressions=expressions, catalog=catalog,
        first_pg_profiles=profiles, coefficient_error_anchors=anchors, budget=h.native,
        caps={"max_exact_operations": h.native.remaining("exact_products"), "max_interval_operations": 100_000,
              "max_stored_terms": 200_000, "max_terms_per_map": 10_000, "max_cached_radii": 16,
              "max_point_evaluations": 32, "precision": h.settings["precision"],
              "max_derivative_order": 4, "max_abs_power": 256, "max_coefficient_bits": 16384},
        u0_enclosure=u0, progress=h.forward)
    h.collections.append(collection)
    family = collection.family("F3")
    h.check("collected_numeric_fixture_has_U0", all(family.weighted_derivative(mode, 0, 0).U for mode in slots),
            modes=family.mode_keys)
    for radius in (F(4), F(5), F(12)):
        targets = {}
        exponential = h.ref.exp(h.ref.number(-radius*radius/2))
        for mode, matching in slots.items():
            values = tail.remainder_response_regular_jet(*mode, radius, F(1, 8), order=2)
            errors = tail.remainder_response_error_bounds(*mode, radius, F(1, 8), order=2)
            if len(values) != 3 or len(errors) != 3:
                raise AssertionError("PG remainder reference truncated a jet")
            regular = []
            for j in range(3):
                row = h.pair(values[j], errors[j])
                for (p, _), coefficient in matching.items():
                    exponent, falling = -mode[0]-p, F(1)
                    for k in range(j):
                        falling *= F(exponent, 2)-k
                    row = h.ref.add(row, h.ref.number(coefficient*falling*radius**(exponent-2*j)))
                regular.append(row)
            targets[mode] = tuple(h.ref.multiply(exponential, sum_intervals(h, (
                h.ref.scale(regular[k], comb(j, k)*F(-1, 2)**(j-k)) for k in range(j+1)))) for j in range(3))
        for order in (0, 1, 2):
            h.charge("callback_points")
            result = family.source_regular_jets(radius, order=order)
            h.check("collected_complete_numeric_support", set(result) == set(slots), radius=radius, order=order)
            for mode in slots:
                row = result[mode]
                if len(row["values"]) != order+1 or len(row["absolute_errors"]) != order+1:
                    raise AssertionError("Actual collected family truncated a numerical jet")
                for j, (value, error) in enumerate(zip(row["values"], row["absolute_errors"])):
                    h.compare("collected_U0_numeric_PG_response", h.pair(value, error), targets[mode][j],
                              mode=mode, radius=radius, requested_order=order, derivative=j)
    stats = collection.statistics()
    h.check("actual_U0_branch_and_radius_cache", u0_calls == ["4", "5", "12"]
            and stats["work"]["u0_queries"] == 3 and stats["work"]["point_evaluations"] == 3
            and stats["work"]["interval_operations"] > 0,
            U0_calls=u0_calls, work=stats)


def sum_intervals(h, rows):
    result = h.ref.number(0)
    for row in rows:
        result = h.ref.add(result, row)
    return result


def _derivatives(h):
    before = h.main.statistics()["simpson_work"]["quadrature_nodes"]
    for parent_alpha in (F(1), F(1, 8)):
        derived = h.main.response_remainder_derivative(1, alpha=parent_alpha)
        references = tuple(tail.response_remainder_derivative(1, alpha=parent_alpha) for tail in h.pg_tails)
        channels = derived.provenance()["channels"]
        h.check("both_exact_derivative_channels", {row["branch"] for row in channels} == {"lower", "upper"},
                parent_alpha=parent_alpha, channels=channels)
        for radius in (F(4), F(5)):
            anchored_refs = tuple(source.exterior(radius).response_remainder_derivative(1, alpha=parent_alpha)
                                  for source in h.pg_sources)
            for mode in derived.mode_keys:
                result = derived.moment_records(*mode, radius)
                h.check("derived_two_moment_contract", set(result["moments"]) == {"B", "T"}
                        and result["accuracy_amplification_requires_caller_budget"], mode=mode, radius=radius)
                d = 2*mode[0]+1
                b, t = h.ref.number(0), h.ref.number(0)
                for reference in anchored_refs:
                    b = h.ref.add(b, h.ref.scale(h.pair(reference.origin_shift(*mode, F(1)),
                        reference.origin_shift_error_bound(*mode, F(1))), d))
                    values = reference.algebraic_response_terms(*mode, F(1))
                    errors = reference.algebraic_response_error_bounds(*mode, F(1))
                    key = mode[0]+1, 0
                    t = h.ref.add(t, h.ref.scale(h.pair(values.get(key, 0.0), errors.get(key, 0.0)), d))
                h.compare("PG_derived_B_with_propagated_bound", result["moments"]["B"], b,
                          mode=mode, radius=radius, parent_alpha=parent_alpha)
                h.compare("PG_derived_T_with_propagated_bound", result["moments"]["T"], t,
                          mode=mode, radius=radius, parent_alpha=parent_alpha)
                values = derived.source_regular_jet(*mode, radius, order=2)
                errors = derived.source_error_bounds(*mode, radius, order=2)
                if len(values) != 3 or len(errors) != 3:
                    raise AssertionError("Derived source truncated its regular jet")
                targets = _sum_public(h, references, "source_regular_jet", "source_error_bounds", *mode, radius, order=2)
                for j, (value, error, target) in enumerate(zip(values, errors, targets)):
                    h.compare("PG_derived_source_jet", h.pair(value, error), target,
                              mode=mode, radius=radius, parent_alpha=parent_alpha, derivative=j)
        for next_alpha in (F(1), F(1, 8)):
            for mode in derived.mode_keys:
                for radius, side in ((F(2), None), (F(4), "left"), (F(4), "right"), (F(5), None)):
                    record = derived.response_enclosures(*mode, radius, next_alpha, order=3, side=side)
                    if len(record["regular_s_jets"]) != 4:
                        raise AssertionError("Derived response truncated its regular jet")
                    targets = _sum_public(h, references, "outside_response_regular_jet", "response_error_bounds",
                                          *mode, radius, next_alpha, order=3, side=side)
                    for j, (actual, target) in enumerate(zip(record["regular_s_jets"], targets)):
                        h.compare("PG_derived_response_with_propagated_bound", actual, target, mode=mode,
                                  radius=radius, side=side, parent_alpha=parent_alpha,
                                  next_alpha=next_alpha, derivative=j)
    after = h.main.statistics()["simpson_work"]["quadrature_nodes"]
    h.check("derivative_providers_do_not_integrate_again", before == after, before=before, after=after)


def _zero(h):
    fixture = _Fixture(h, zero=True)
    empty = h.provider(fixture)
    positive = {(0, 0): tuple(GaussianEnvelope({(F(1, 2), 0): F(1, 2)**j}) for j in range(3))}
    inherited = h.provider(_Fixture(h, zero=True), inherited=positive)
    records = []
    for provider in (empty, inherited):
        record = provider.moment_records(0, 0, F(4))
        h.check("signed_exact_zero_all_moments", all(row["value"] == 0.0
            and D(row["absolute_error_decimal"]) == 0 and row["accepted"]
            and row["arithmetic_reserve_verified"] for row in record["moments"].values()), record=record,
            original_signed_terms=fixture.original_signed_zero_terms)
        records.append(record["moments"])
    h.check("inherited_error_never_changes_nominal_moments", records[0] == records[1])
    absent = empty.coefficient_error_records(0, 0, F(4), F(1), order=3, side="left")
    supplied = inherited.coefficient_error_records(0, 0, F(4), F(1), order=3, side="left")
    h.check("positive_inherited_ledger_remains_separate", not absent["available"] and supplied["available"]
            and supplied["response_absolute_bounds"][0] > 0
            and not supplied["nominal_quadrature_error_included"] and not supplied["core_fd_error_included"],
            absent=absent, supplied=supplied)
    before = deepcopy(inherited.completed_moment_records())
    saved = inherited.completed_moment_records()
    saved["completed_queries"].append({"caller_mutation": True})
    after = inherited.completed_moment_records()
    h.check("completed_record_inspection_is_detached_and_inert", before == after)


def _rejections(h):
    for name, error, reserve, expected_full, expected_arithmetic in (
        ("arithmetic_reserve_only", 1e-12, "1e-14", True, False),
        ("full_moment_only", 1e-5, "1", False, True),
    ):
        provider = h.provider(_Fixture(h, zero=True, wide_error=error),
            overrides={"panels": 2, "arithmetic_reserves": reserve})
        start = len(h.events)
        h.expect(name, lambda: provider.moment_records(0, 0, F(4)), ArithmeticError, "acceptance failed")
        completed = [x["moment_result"] for x in h.events[start:] if x.get("stage") == "collected_simpson_moment_completed"]
        h.check(name+"_complete_failure_record", len(completed) == 1 and not completed[0]["accepted"]
                and completed[0]["completed_moment_count"] == 4, completed=completed)
        rows = [row for item in completed[0]["moments"] for key, row in item.items() if key != "mode"]
        h.check(name+"_independent_gate", all(row["full_moment_tolerance_met"] == expected_full
                and row["arithmetic_reserve_verified"] == expected_arithmetic for row in rows), moments=rows)
        h.check(name+"_failed_query_not_cached", provider.statistics()["accepted_queries"] == 0
                and provider.statistics()["queries_completed"] == 1,
                statistics=provider.statistics())


def _guards(h):
    before = h.fixture.calls
    h.expect("undeclared_moment_radius", lambda: h.main.moment_records(0, 0, F(6)), ValueError, "Undeclared")
    h.expect("undeclared_public_source_radius", lambda: h.main.source_regular_jet(0, 0, F(6), order=2),
             ValueError, "Undeclared")
    h.check("undeclared_queries_make_no_source_call", h.fixture.calls == before)
    h.expect("anchor_requires_one_sided_jets", lambda: h.main.outside_response_regular_jet(0, 0, F(4), F(1), order=3),
             ValueError, "require side")
    h.expect("deeper_derivative_rejected", lambda: h.main.response_remainder_derivative(1).response_remainder_derivative(1),
             ValueError, "unsupported")
    for name, override, kind, message in (
        ("constructor_node_cap", {"caps": {"max_quadrature_nodes": 1}}, CollectedSimpsonLimitError, "quadrature_nodes"),
        ("constructor_interval_cap", {"caps": {"max_interval_operations": 1}}, CollectedSimpsonLimitError, "interval_operations"),
        ("missing_exact_anchor", {"allowed_moment_radii": (F(5),)}, ValueError, "include the anchor"),
        ("inexact_query_input", {"allowed_moment_radii": (4.0,)}, TypeError, "exact integer or Fraction"),
        ("old_feasibility_ceiling_preserved", {"bounds_caps": {"max_panels": 8192}}, ValueError, "structural ceiling"),
    ):
        fixture = _Fixture(h, zero=True)
        h.expect(name, lambda override=override, fixture=fixture: h.provider(fixture, overrides=override), kind, message)
        h.check(name+"_no_callback", fixture.calls == 0)
    for behavior, kind, message in (("missing", ValueError, "omitted"),
                                     ("negative_error", TypeError, "nonnegative"),
                                     ("nonfloat", TypeError, "binary64")):
        fixture = _Fixture(h, zero=True, behavior=behavior)
        provider = h.provider(fixture, overrides={"panels": 2})
        h.expect("callback_"+behavior, lambda provider=provider: provider.moment_records(0, 0, F(4)), kind, message)
    fixture = _Fixture(h, zero=True, behavior="fail_third")
    provider = h.provider(fixture, overrides={"panels": 2})
    start = len(h.events)
    h.expect("bounded_partial_callback_failure", lambda: provider.moment_records(0, 0, F(4)),
             _InjectedLimit, "third callback")
    failures = [x["failure_result"] for x in h.events[start:] if x.get("stage") == "collected_simpson_failure"]
    h.check("partial_sums_and_counts_survive", bool(failures) and failures[-1]["bounded_resource_failure"]
            and failures[-1]["partial_query"]["nodes_completed"] == 2
            and failures[-1]["partial_query"]["partial_values_are_complete_moments"] is False
            and failures[-1]["partial_query"]["partial_weighted_sums"], failure=failures[-1] if failures else None)
    h.check("exact_endpoint_midpoint_mesh", fixture.call_rows == [
        {"radius_exact": "4", "order": 0}, {"radius_exact": "17/4", "order": 0},
        {"radius_exact": "9/2", "order": 0}], calls=fixture.call_rows)
    provenance = h.main.provenance()
    h.check("private_dependency_and_scope_declarations", len(provenance["private_dependency_sha256"]) == 2
            and provenance["bound_base_panels"] <= 4096
            and provenance["actual_interval_bounds_required"]
            and provenance["actual_arithmetic_reserve_is_a_separate_acceptance_gate"]
            and not provenance["derived_response_acceptance_established"]
            and not provenance["core_FD_error_included"], provenance=provenance)
    h.check("all_reference_work_within_cumulative_caps", all(
        source.statistics()["numerical_work"]["point_evaluations"]
            <= source.statistics()["numerical_work"]["max_point_evaluations"]
        for source in h.reference_sources), work=h.snapshot())


def run_simpson_controls(config, progress=None):
    """Run exactly six groups inside the caller's single tracked pilot."""
    h = _Harness(_settings(config), progress)
    for name, action in zip(CONTROL_GROUPS, (_moments, _public, _derivatives, _zero, _rejections, _guards)):
        h.run(name, action)
    if tuple(row["name"] for row in h.groups) != CONTROL_GROUPS:
        raise AssertionError("Fixed Simpson control groups are incomplete")
    return {"passed": all(row["passed"] for row in h.groups), "group_count": len(h.groups),
            "required_groups": list(CONTROL_GROUPS), "groups": deepcopy(h.groups),
            "settings": _json(h.settings), "work": h.snapshot(),
            "FD_solves": 0, "physical_field_construction": False,
            "accuracy_certified": False, "production_provider_acceptance_established": False,
            "scope": "Synthetic actual quadrature and public API controls; production all-mode moment/response gates remain separate"}
