"""Actual bounded Simpson moments of one exact collected exterior family.

Import and construction perform no source, moment or inverse evaluation.
The caller supplies a finite set of exact moment radii, an upper endpoint,
all resource caps and all numerical tolerances. Quadrature requests only
regular order0; the inherited public source/response APIs still use order2.

CollectedSimpsonExteriorTail subclasses the archived LocalizedExteriorTail.
Only moment acquisition, bookkeeping and provenance change. Its existing
full outside-source correction, origin shift, algebraic moment, separate
coefficient-error transfer and one derivative-of-remainder algebra remain
in use. These private dependencies are explicitly source-hash pinned.

For EACH actual [r, upper], positive Gaussian envelopes of the signed
collected weighted fourth derivative bound Simpson's remainder. The old
feasibility ceiling remains4096: at8192 we evaluate its proved4096 cell
bound on this same interval and scale it outward by1/16. No feasibility
schedule, source inverse or nested inverse quadrature is executed here.

The actual weighted callback errors, sum/conversion error and final interval
assembly rounding must fit the positive arithmetic reserve. Full moment
error must independently satisfy atol+rtol*abs(returned_center). Parent
moment acceptance is not acceptance of amplified derivative/response errors.
Those and inherited/core FD uncertainties remain the caller's obligations.
"""

from collections.abc import Mapping
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from math import isfinite
from pathlib import Path
import json
import traceback

import collected_exterior_feasibility as _bounds_api
import localized_exterior_reference as _legacy


MOMENT_NAMES = ("B", "C", "T", "T1")
PRIVATE_DEPENDENCY_SHA256 = {
    "localized_exterior_reference.py":
        "ea21df71b375b8e17957a107df5ede7035251a7998f63ea1bbd9fd95702421eb",
    "collected_exterior_feasibility.py":
        "1a775ef579569f0a888cb8fbc90afd3e85570a5cfca38fddd3900a020052279c",
}
_CAP_KEYS = ("max_moment_queries", "max_quadrature_nodes", "max_callback_calls",
             "max_interval_operations", "max_moment_records")
_PROVIDER_CAP_KEYS = ("max_evaluation_points", "max_cached_radii", "max_envelope_terms",
                      "max_envelope_work", "max_angular_products", "max_channels")
_MAX_QUERIES = 32
_MAX_PANELS = 8192
_PROGRESS_NODES = 256


def _copy(value):
    return json.loads(json.dumps(value, allow_nan=False))


def _integer(value, name, minimum=1, maximum=None):
    if type(value) is not int or value < minimum or (maximum is not None and value > maximum):
        raise ValueError(name + " is outside its declared integer range")
    return value


def _caps(values, keys, name):
    if not isinstance(values, Mapping) or set(values) != set(keys):
        raise ValueError(name + " must declare exactly " + ",".join(keys))
    return {key: _integer(values[key], name+"."+key, maximum=2**63-1) for key in keys}


def _exact_radius(value, bits, name):
    result = _bounds_api._rational(value, bits, name, exact=True)
    if result <= 0 or result*result > 10000:
        raise ValueError(name + " must satisfy0<radius<=100")
    return result


def _pins():
    result = {}
    directory = Path(__file__).resolve().parent
    for name, expected in PRIVATE_DEPENDENCY_SHA256.items():
        actual = sha256((directory/name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError("Private dependency source pin differs: " + name)
        result[name] = actual
    return result


class CollectedSimpsonLimitError(RuntimeError):
    """A declared local limit rejected work before its next charged action."""
    bounded_resource_failure = True

    def __init__(self, resource, completed, requested, limit):
        self.resource, self.completed, self.requested, self.limit = resource, completed, requested, limit
        super().__init__(f"Collected Simpson exceeds {resource}: {completed}+{requested}>{limit}")

    def metadata(self):
        return {"resource": self.resource, "completed": self.completed,
                "requested": self.requested, "limit": self.limit}


class _Work:
    def __init__(self, caps):
        self.limits = _caps(caps, _CAP_KEYS, "caps")
        self.counts = {name: 0 for name in (
            "moment_queries", "quadrature_nodes", "callback_calls", "source_jet_calls",
            "interval_operations", "moment_records", "cache_hits", "exact_float_conversions")}

    def require(self, name, count=1):
        _integer(count, "work increment", minimum=0)
        limit = self.limits.get("max_"+name)
        if limit is not None and self.counts[name]+count > limit:
            raise CollectedSimpsonLimitError(name, self.counts[name], count, limit)

    def charge(self, name, count=1):
        self.require(name, count)
        self.counts[name] += count

    def snapshot(self):
        return {**self.counts, "limits": dict(self.limits),
                "interval_work_units": "calls of bounds/number/symmetric/midpoint/value/upper/error_decimal helpers; not CPU FLOPs"}


class _Arithmetic(_legacy._Arithmetic):
    """Same directed arithmetic, with a cumulative counter on helper calls."""
    def __init__(self, precision, work):
        self.work = work
        super().__init__(precision)

    def bounds(self, lower, upper):
        self.work.charge("interval_operations")
        return super().bounds(lower, upper)

    def number(self, value):
        self.work.charge("interval_operations")
        return super().number(value)

    def symmetric(self, radius):
        self.work.charge("interval_operations")
        return super().symmetric(radius)

    def midpoint(self, interval):
        self.work.charge("interval_operations")
        return super().midpoint(interval)

    def value(self, interval):
        self.work.charge("interval_operations")
        return super().value(interval)

    def upper(self, value):
        self.work.charge("interval_operations")
        return super().upper(value)

    def error_decimal(self, interval, center):
        self.work.charge("interval_operations")
        return super().error_decimal(interval, center)


class CollectedSimpsonExteriorTail(_legacy.LocalizedExteriorTail):
    """Lazy actual moments, retaining the archived scalar/York-tail protocol.

    caps requires max_moment_queries, max_quadrature_nodes,
    max_callback_calls, max_interval_operations and max_moment_records.
    bounds_caps uses the unchanged feasibility schema and must explicitly
    set its three numerical resource caps. provider_caps requires exactly
    the six legacy resource keys listed in _PROVIDER_CAP_KEYS.

    Accepted moment queries are cached for every declared radius. No source
    point/U0 cache saving is assumed in planned work. External collector,
    shared-algebra and U0 counters remain separately caller-owned.
    """
    def __init__(self, family, envelopes, *, allowed_moment_radii, upper, panels,
                 absolute_tolerance, relative_tolerance, arithmetic_reserves,
                 caps, bounds_caps, provider_caps, bounding_panels=128,
                 mills_orders=(0, 4, 8), precision=64,
                 coefficient_error_envelopes=None, source_provenance=None, progress=None):
        try:
            self._initialize(family, envelopes, allowed_moment_radii=allowed_moment_radii,
                upper=upper, panels=panels, absolute_tolerance=absolute_tolerance,
                relative_tolerance=relative_tolerance, arithmetic_reserves=arithmetic_reserves,
                caps=caps, bounds_caps=bounds_caps, provider_caps=provider_caps,
                bounding_panels=bounding_panels, mills_orders=mills_orders, precision=precision,
                coefficient_error_envelopes=coefficient_error_envelopes,
                source_provenance=source_provenance, progress=progress)
        except Exception as exc:
            record = {"method": "construction", "exception": type(exc).__name__,
                      "message": str(exc), "traceback": traceback.format_exc(),
                      "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
                      "scientific_evaluation_performed": False}
            if hasattr(self, "_simpson_work"):
                record["simpson_work"] = self._simpson_work.snapshot()
            if hasattr(self, "_bound_work"):
                record["bound_work"] = self._bound_work.snapshot()
            if isinstance(exc, CollectedSimpsonLimitError):
                record["resource"] = exc.metadata()
            if callable(progress):
                try:
                    progress({"stage": "collected_simpson_constructor_failure", "failure_result": record})
                except Exception:
                    pass
            raise

    def _initialize(self, family, envelopes, *, allowed_moment_radii, upper, panels,
                    absolute_tolerance, relative_tolerance, arithmetic_reserves,
                    caps, bounds_caps, provider_caps, bounding_panels, mills_orders,
                    precision, coefficient_error_envelopes, source_provenance, progress):
        self._simpson_work = _Work(caps)
        if not isinstance(bounds_caps, Mapping) or not {
                "max_exact_operations", "max_envelope_term_visits", "max_live_terms"} <= set(bounds_caps):
            raise ValueError("bounds_caps must explicitly declare exact, term-visit and live-term limits")
        bound_limits = _bounds_api._caps(bounds_caps)
        self._bound_work = _bounds_api._Work(bound_limits)
        self._private_pins = _pins()
        bits = bound_limits["max_coefficient_bits"]
        self.family = family
        for method in ("weighted_derivative", "source_regular_jets"):
            if not callable(getattr(family, method, None)):
                raise TypeError("family lacks " + method)
        self.family_name = getattr(family, "name", None)
        if not isinstance(self.family_name, str) or not self.family_name or len(self.family_name) > 128:
            raise ValueError("family requires a bounded nonempty name")
        radius = _exact_radius(family.radius_exact, bits, "family radius")
        if Fraction.from_float(float(radius)) != radius:
            raise ValueError("The provider anchor must equal its public binary64 radius exactly")
        modes = _bounds_api._mode_keys(family, bound_limits)
        if not modes:
            raise ValueError("The complete source family must retain at least one mode")
        if not isinstance(allowed_moment_radii, (tuple, list)) or not 1 <= len(allowed_moment_radii) <= _MAX_QUERIES:
            raise ValueError("allowed_moment_radii needs1..32 exact radii")
        allowed = tuple(_exact_radius(value, bits, "allowed moment radius") for value in allowed_moment_radii)
        if len(set(allowed)) != len(allowed) or radius not in allowed or any(value < radius for value in allowed):
            raise ValueError("Moment radii must be distinct, include the anchor, and lie at or beyond it")
        self.allowed_moment_radii = tuple(sorted(allowed))
        self.upper_exact = _exact_radius(upper, bits, "upper")
        if self.upper_exact <= max(allowed):
            raise ValueError("upper must exceed every declared moment radius")
        self.panels = _integer(panels, "panels", maximum=_MAX_PANELS)
        self.bounding_panels = _integer(bounding_panels, "bounding_panels",
                                       maximum=bound_limits["max_bounding_panels"])
        if panels & (panels-1) or bounding_panels & (bounding_panels-1) or panels < bounding_panels:
            raise ValueError("Simpson and bounding panel counts must be aligned powers of two, N>=cells")
        if not isinstance(mills_orders, (tuple, list)) or not 1 <= len(mills_orders) <= 17:
            raise ValueError("mills_orders requires1..17 retained-term counts")
        for n in mills_orders:
            _integer(n, "Mills retained terms", minimum=0, maximum=bound_limits["max_mills_order"])
        if len(set(mills_orders)) != len(mills_orders):
            raise ValueError("Mills retained-term counts must be distinct")
        self.mills_orders = tuple(sorted(mills_orders))
        self.bound_panels = min(panels, bound_limits["max_panels"])
        if self.bound_panels < bounding_panels or self.bound_panels & (self.bound_panels-1):
            raise ValueError("Existing bound ceiling must admit an aligned base panel count")
        self._remainder_scale = Fraction(self.bound_panels, self.panels)**4
        legacy_caps = _caps(provider_caps, _PROVIDER_CAP_KEYS, "provider_caps")
        if legacy_caps["max_cached_radii"] < len(allowed):
            raise ValueError("Moment cache must retain all preregistered accepted query radii")
        self.reserves = _bounds_api._moment_settings(arithmetic_reserves, "arithmetic_reserves", bound_limits, True)
        self._active_query = None
        self._active_sums = self._active_point_errors = None
        self._last_query_record = None
        self._query_summaries = []
        self._arithmetic_maximum = Decimal(0)
        self._reserve_ratio_maximum = Decimal(0)
        self._bound_query_statistics = []
        self._weighted_cache = {}
        super().__init__(radius, modes, self._public_source_callback, envelopes,
            absolute_tolerance=absolute_tolerance, relative_tolerance=relative_tolerance,
            coefficient_error_envelopes=coefficient_error_envelopes,
            source_provenance=source_provenance, progress=progress, precision=precision,
            initial_panels=panels, max_panels=panels, max_tail_steps=1, **legacy_caps)
        self.engine = _Arithmetic(precision, self._simpson_work)
        self._planned = self._planned_counts()
        # No numerical calls: these are exact counts of the declared finite loops.
        for name, count in (("moment_queries", len(allowed)),
                            ("quadrature_nodes", self._planned["quadrature_nodes"]),
                            ("callback_calls", self._planned["total_source_callbacks_nominal_plan"]),
                            ("moment_records", self._planned["moment_records"]),
                            ("interval_operations", self._planned["quadrature_interval_operations"])):
            self._simpson_work.require(name, count)
        if self.work.limits["max_evaluation_points"] < self._planned["total_source_callbacks_nominal_plan"]:
            raise ValueError("provider max_evaluation_points cannot cover declared nodes plus public source jets")

    def _planned_counts(self):
        q, m, nodes = len(self.allowed_moment_radii), len(self.mode_keys), 2*self.panels+1
        powers = sorted({power for ell, _ in self.mode_keys for power in (1, 3, 2*ell+2, 2*ell+4)})
        factor_cost = sum(8+2*(power.bit_count()+power.bit_length()-1) for power in powers)
        # Zeros:16m helpers. Each node: factor_cost plus two fused interval
        # accumulations per each of4m moments. Final acceptance:32 per moment.
        interval_cost = 144*m+nodes*(8*m+factor_cost)
        return {"declared_moment_queries": q, "modes": m, "moments_per_query": 4*m,
                "nodes_per_query": nodes, "quadrature_nodes": q*nodes,
                "quadrature_order0_callbacks": q*nodes,
                "public_order2_callbacks_nominal_plan": q,
                "total_source_callbacks_nominal_plan": q*(nodes+1),
                "node_mode_pairs": q*nodes*m,
                "weighted_moment_contributions": q*nodes*4*m,
                "moment_records": q*4*m,
                "collector_order0_output_allocation_baseline": q*nodes*2*m,
                "exact_float_conversions": q*nodes*2*m,
                "radial_weight_powers": powers, "factor_interval_helpers_per_node": factor_cost,
                "quadrature_interval_operations_per_query": interval_cost,
                "quadrature_interval_operations": q*interval_cost,
                "interval_count_formula": "Q*(144*M+(2*N+1)*(8*M+sum_k[8+2*(popcount(k)+floor(log2(k)))]))",
                "public_source_response_and_derivative_interval_work_included": False,
                "public_source_jet_cache": "one successful order2 callback per declared radius; cache holds all; actual hits recorded by legacy source cache",
                "retries_after_failed_callbacks_included": False,
                "collector_power_exponential_U0_and_interval_work_included": False,
                "external_source_point_cache_reuse_assumed": False}

    def _callback(self, radius, order):
        self._simpson_work.charge("callback_calls")
        if order == 2:
            self._simpson_work.charge("source_jet_calls")
        raw = self.family.source_regular_jets(radius, order=order)
        if not isinstance(raw, Mapping) or set(raw) != set(self.mode_keys):
            raise ValueError("Collected callback omitted or added source modes")
        for mode in self.mode_keys:
            item = raw[mode]
            if not isinstance(item, Mapping) or "values" not in item or "absolute_errors" not in item:
                raise ValueError("Collected callback needs values and absolute_errors")
            values, errors = tuple(item["values"]), tuple(item["absolute_errors"])
            if len(values) != order+1 or len(errors) != order+1:
                raise ValueError("Collected callback returned the wrong regular-jet length")
            # Do not round a Decimal/Fraction center to float without extending
            # its error. The public collector contract already returns floats.
            if any(type(value) is not float or not isfinite(value) for value in values):
                raise TypeError("Source centers must be finite binary64 floats")
            if any(type(error) is not float or not isfinite(error) or error < 0 for error in errors):
                raise TypeError("Source errors must be finite nonnegative binary64 floats")
        return raw

    def _public_source_callback(self, radius, order=2):
        if order != 2:
            raise ValueError("The inherited public source callback requests fixed order2")
        if radius not in self.allowed_moment_radii:
            raise ValueError("Undeclared exterior source-jet radius; no collected source call performed")
        return self._callback(radius, 2)

    def _quadrature_source(self, radius):
        self.work.charge("evaluation_points")
        raw = self._callback(radius, 0)
        return {mode: (raw[mode]["values"][0], raw[mode]["absolute_errors"][0]) for mode in self.mode_keys}

    def _weighted(self, mode, weight, order):
        key = mode, weight, order
        self._bound_work.charge("derivative_requests")
        if key not in self._weighted_cache:
            self._weighted_cache[key] = self.family.weighted_derivative(mode, weight, order)
        return self._weighted_cache[key]

    def _query_bounds(self, radius):
        work = self._bound_work
        upper = _bounds_api._Upper(self.engine.precision, work)
        def planned(row):
            self._active_query["last_bound_plan"] = row
            self._emit("collected_simpson_envelope_planned", envelope_plan=row,
                       family=self.family_name, radius_exact=str(radius))
        bounds = _bounds_api._Bounds(radius, self.upper_exact, self.bounding_panels,
                                    upper, work, progress=planned)
        selected, records = {}, []
        try:
            for mode in self.mode_keys:
                selected[mode] = {}
                weights = (1, 3, 2*mode[0]+2, 2*mode[0]+4)
                for name, weight in zip(MOMENT_NAMES, weights):
                    context = {"family": self.family_name, "mode": list(mode), "moment": name,
                               "radius_exact": str(radius), "upper_exact": str(self.upper_exact)}
                    tails = {}
                    with _bounds_api._parts(self._weighted(mode, weight, 0), work) as parts:
                        fingerprint = _bounds_api._fingerprint(parts)
                        for n in self.mills_orders:
                            with _bounds_api._mills_envelope(parts, n, work) as (envelope, metadata):
                                tails[n] = bounds.tail(envelope, {**context, "weighted_derivative_order": 0,
                                                                  "mills_retained_terms": n})
                    choices = []
                    with _bounds_api._parts(self._weighted(mode, weight, 4), work) as parts:
                        derivative_fingerprint = _bounds_api._fingerprint(parts)
                        for n in self.mills_orders:
                            with _bounds_api._mills_envelope(parts, n, work) as (envelope, metadata):
                                suprema = bounds.panel_suprema(envelope, {**context, "weighted_derivative_order": 4,
                                                                         "mills_retained_terms": n})
                                base = bounds.remainder(suprema, self.bound_panels, "simpson")
                                remainder = upper.scale(base, self._remainder_scale)
                                total = upper.add(remainder, tails[n])
                                work.charge("candidate_budgets")
                                choices.append({"mills_retained_terms": n,
                                    "remainder": remainder, "tail": tails[n], "total": total,
                                    "record": {"mills_retained_terms": n,
                                        "base_panels": self.bound_panels, "actual_panels": self.panels,
                                        "base_remainder_upper_decimal": str(base),
                                        "remainder_scale_exact": str(self._remainder_scale),
                                        "simpson_remainder_bound_decimal": str(remainder),
                                        "tail_bound_decimal": str(tails[n]),
                                        "remainder_plus_tail_bound_decimal": str(total),
                                        "derivative_envelope_terms": len(envelope)}})
                    best = min(choices, key=lambda row: row["total"])
                    selected[mode][name] = best
                    record = {"mode": list(mode), "moment": name, "radial_weight": weight,
                              "weighted_integrand_fingerprint": fingerprint,
                              "weighted_fourth_derivative_fingerprint": derivative_fingerprint,
                              "selected": _copy(best["record"]),
                              "candidates": [_copy(row["record"]) for row in choices]}
                    records.append(record)
                    self._active_query["completed_bound_records"] = records
            self._emit("collected_simpson_bounds_completed", bounds_result={
                "family": self.family_name, "radius_exact": str(radius), "upper_exact": str(self.upper_exact),
                "panels": self.panels, "bounding_panels": self.bounding_panels,
                "moments": records, "actual_interval_bounds": True,
                "arithmetic_reserve_verified": False, "work": work.snapshot()})
            return selected
        finally:
            bounds.close()
            self._bound_query_statistics.append({"radius_exact": str(radius), **bounds.statistics()})

    def _query_plan(self, radius):
        nodes, count = 2*self.panels+1, 4*len(self.mode_keys)
        plan = {"family": self.family_name, "radius_exact": str(radius),
                "upper_exact": str(self.upper_exact), "panels": self.panels,
                "bounding_panels": self.bounding_panels, "mode_count": len(self.mode_keys),
                "moment_records": count, "quadrature_nodes": nodes,
                "node_mode_pairs": nodes*len(self.mode_keys),
                "weighted_moment_contributions": nodes*count,
                "collector_order0_output_allocation_baseline": 2*nodes*len(self.mode_keys),
                "quadrature_interval_operations": self._planned["quadrature_interval_operations_per_query"],
                "mesh": "exact Fraction endpoints and midpoints; full-panel Simpson h/6",
                "external_source_cache_savings_assumed": False}
        self._active_query = {"plan": plan, "nodes_completed": 0, "completed_bound_records": [],
                              "phase": "query_preflight"}
        self._emit("collected_simpson_query_planned", plan_result=plan, work=self.statistics())
        self._simpson_work.charge("moment_queries")
        for name, increment in (("quadrature_nodes", nodes),
                                ("callback_calls", nodes), ("moment_records", count),
                                ("interval_operations", self._planned["quadrature_interval_operations_per_query"])):
            self._simpson_work.require(name, increment)
        if self.work.counts["evaluation_points"]+nodes > self.work.limits["max_evaluation_points"]:
            raise CollectedSimpsonLimitError("legacy_evaluation_points",
                self.work.counts["evaluation_points"], nodes, self.work.limits["max_evaluation_points"])

    def _integrate_query(self, radius, selected):
        engine = self.engine
        initial_interval_work = self._simpson_work.counts["interval_operations"]
        names = MOMENT_NAMES
        weights = {mode: (1, 3, 2*mode[0]+2, 2*mode[0]+4) for mode in self.mode_keys}
        powers = sorted({power for row in weights.values() for power in row})
        sums = {mode: {name: engine.number(0) for name in names} for mode in self.mode_keys}
        errors = {mode: {name: engine.number(0) for name in names} for mode in self.mode_keys}
        self._active_sums, self._active_point_errors = sums, errors
        self._active_query["phase"] = "quadrature"
        width = (self.upper_exact-radius)/self.panels
        for node in range(2*self.panels+1):
            point = radius+node*width/2
            multiplicity = 1 if node in (0, 2*self.panels) else (4 if node % 2 else 2)
            self._simpson_work.charge("quadrature_nodes")
            self.work.quadrature_nodes += 1
            samples = self._quadrature_source(point)
            factors = {power: engine.number(width*Fraction(multiplicity, 6))*engine.number(point)**power
                       for power in powers}
            for mode in self.mode_keys:
                value, error = samples[mode]
                self._simpson_work.charge("exact_float_conversions", 2)
                value, error = Decimal.from_float(value), Decimal.from_float(error)
                for name, power in zip(names, weights[mode]):
                    factor, previous = factors[power], sums[mode][name]
                    low_factor, high_factor = ((factor.lo, factor.hi) if value >= 0
                                               else (factor.hi, factor.lo))
                    sums[mode][name] = engine.bounds(
                        lambda: previous.lo+low_factor*value,
                        lambda: previous.hi+high_factor*value)
                    previous_error = errors[mode][name]
                    errors[mode][name] = engine.bounds(
                        lambda: previous_error.lo+factor.lo*error,
                        lambda: previous_error.hi+factor.hi*error)
            self._active_query["nodes_completed"] = node+1
            self._active_query["last_exact_node"] = str(point)
            if (node+1) % _PROGRESS_NODES == 0 or node == 2*self.panels:
                self._emit("collected_simpson_progress", progress_result={
                    "family": self.family_name, "radius_exact": str(radius),
                    "nodes_completed": node+1, "nodes_planned": 2*self.panels+1,
                    "last_exact_node": str(point), "work": self.statistics()})
        result, accepted, reserve_verified = {}, True, True
        self._active_query["phase"] = "moment_acceptance"
        completed_rows = []
        self._active_query["completed_moment_records"] = completed_rows
        for mode in self.mode_keys:
            result[mode] = {}
            for name in names:
                chosen = selected[mode][name]
                center_interval = sums[mode][name]
                center = engine.value(center_interval)
                point_error = errors[mode][name].hi
                sum_error = engine.error_decimal(center_interval, center)
                arithmetic_interval = center_interval+engine.symmetric(point_error)
                arithmetic_error = engine.error_decimal(arithmetic_interval, center)
                full_interval = arithmetic_interval+engine.symmetric(chosen["remainder"])+engine.symmetric(chosen["tail"])
                total_error = engine.error_decimal(full_interval, center)
                # Include any outward rounding introduced when adjoining the
                # mathematical remainder/tail to the arithmetic interval.
                extra = engine.bounds(lambda: total_error-chosen["remainder"]-chosen["tail"],
                                      lambda: total_error-chosen["remainder"]-chosen["tail"]).hi
                arithmetic_error = max(arithmetic_error, extra, Decimal(0))
                reserve_lower = engine.number(self.reserves[name]).lo
                arithmetic_ok = arithmetic_error <= reserve_lower
                reserve_ratio = engine.bounds(lambda: arithmetic_error/reserve_lower,
                                              lambda: arithmetic_error/reserve_lower).hi
                self._arithmetic_maximum = max(self._arithmetic_maximum, arithmetic_error)
                self._reserve_ratio_maximum = max(self._reserve_ratio_maximum, reserve_ratio)
                allowance = engine.number(self.atol[name])+self.rtol[name]*engine.number(abs(center))
                full_ok = total_error <= allowance.lo
                passed = arithmetic_ok and full_ok
                accepted = accepted and passed
                reserve_verified = reserve_verified and arithmetic_ok
                record = {**engine.record(full_interval, center),
                    "accepted": passed, "full_moment_tolerance_met": full_ok,
                    "arithmetic_reserve_verified": arithmetic_ok,
                    "arithmetic_error_including_assembly_decimal": str(arithmetic_error),
                    "arithmetic_reserve_lower_decimal": str(reserve_lower),
                    "arithmetic_reserve_ratio_upper_decimal": str(reserve_ratio),
                    "point_arithmetic_error_bound_decimal": str(point_error),
                    "sum_and_conversion_error_bound_decimal": str(sum_error),
                    "simpson_error_bound_decimal": str(chosen["remainder"]),
                    "tail_bound_decimal": str(chosen["tail"]),
                    "allowance_lower_decimal": str(allowance.lo),
                    "mills_retained_terms": chosen["mills_retained_terms"],
                    "quadrature": "composite Simpson; explicit fourth-derivative envelope",
                    "inherited_coefficient_errors_included": False, "core_fd_errors_included": False}
                self._simpson_work.charge("moment_records")
                result[mode][name] = {"interval": full_interval, "center": center, "record": record}
                completed_rows.append({"mode": list(mode), "moment": name, **_copy(record)})
        actual_interval_work = self._simpson_work.counts["interval_operations"]-initial_interval_work
        if actual_interval_work != self._planned["quadrature_interval_operations_per_query"]:
            raise AssertionError("Analytic Simpson interval-helper count differs from actual charged work")
        return result, accepted, reserve_verified

    def _all_moments(self, radius):
        if radius not in self.allowed_moment_radii:
            raise ValueError("Undeclared exterior moment radius; no quadrature or source call performed")
        if radius in self._moments:
            self._simpson_work.charge("cache_hits")
            self._moments.move_to_end(radius)
            return self._moments[radius]
        self._query_plan(radius)
        self._active_query["phase"] = "certified_bounds"
        selected = self._query_bounds(radius)
        result, accepted, reserves_ok = self._integrate_query(radius, selected)
        rows = [row["record"] for values in result.values() for row in values.values()]
        query_arithmetic = max(Decimal(row["arithmetic_error_including_assembly_decimal"]) for row in rows)
        query_ratio = max(Decimal(row["arithmetic_reserve_ratio_upper_decimal"]) for row in rows)
        summary = {"family": self.family_name, "radius_exact": str(radius),
                   "upper_exact": str(self.upper_exact), "panels": self.panels,
                   "mode_count": len(self.mode_keys), "expected_moment_count": 4*len(self.mode_keys),
                   "completed_moment_count": len(rows),
                   "accepted_moment_count": sum(row["accepted"] for row in rows),
                   "arithmetic_reserve_verified_count": sum(row["arithmetic_reserve_verified"] for row in rows),
                   "accepted": accepted, "arithmetic_reserve_verified": reserves_ok,
                   "actual_arithmetic_maximum_decimal": str(query_arithmetic),
                   "maximum_arithmetic_reserve_ratio_upper_decimal": str(query_ratio)}
        self._query_summaries.append(_copy(summary))
        if accepted:
            self._moments[radius] = result
            self._completed.append({"radius_exact": str(radius), "panels": self.panels,
                                    "upper_exact": str(self.upper_exact), "arithmetic_reserve_verified": True})
        record = {**summary, "bounding_panels": self.bounding_panels,
                  "moments": [{"mode": list(mode), **{name: row["record"] for name, row in values.items()}}
                              for mode, values in result.items()],
                  "moment_units": "B,C,T,T1; unnormalized regular H_lm; inverse alpha excluded",
                  "derived_response_acceptance_established": False,
                  "inherited_coefficient_errors_included": False, "core_fd_errors_included": False,
                  "work": self.statistics()}
        self._last_query_record = _copy(record)
        self._emit("collected_simpson_moment_completed", moment_result=record)
        if not accepted:
            raise ArithmeticError("Collected Simpson moment or arithmetic-reserve acceptance failed")
        self._active_query = self._active_sums = self._active_point_errors = None
        return result

    def _partial_query(self):
        if self._active_query is None:
            return None
        result = _copy(self._active_query)
        if self._active_sums is not None:
            result["partial_weighted_sums"] = [{"mode": list(mode), "moments": {
                name: {"lower_decimal": str(row.lo), "upper_decimal": str(row.hi),
                       "weighted_point_error_upper_decimal": str(self._active_point_errors[mode][name].hi)}
                for name, row in values.items()}} for mode, values in self._active_sums.items()]
            result["partial_values_are_complete_moments"] = False
        return result

    def _failure(self, method, exc):
        record = {"method": method, "exception": type(exc).__name__, "message": str(exc),
                  "traceback": traceback.format_exc(), "family": self.family_name,
                  "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False))
                      or isinstance(exc, _bounds_api.FeasibilityCapError),
                  "completed_moment_queries": _copy(self._completed),
                  "last_complete_query_record": self._last_query_record,
                  "partial_query": self._partial_query(), "work": self.statistics(),
                  "external_collector_and_U0_counters_owned_by_caller": True}
        if isinstance(exc, CollectedSimpsonLimitError):
            record["resource"] = exc.metadata()
        self._failed.append({"method": method, "exception": type(exc).__name__, "message": str(exc)})
        try:
            self._emit("collected_simpson_failure", failure_result=record)
        except Exception:
            # Preserve the original numerical/resource exception if the
            # caller's checkpoint callback itself has exhausted its budget.
            pass

    def statistics(self):
        return {**super().statistics(), "simpson_work": self._simpson_work.snapshot(),
                "bound_work": self._bound_work.snapshot(),
                "allowed_moment_radii": [str(r) for r in self.allowed_moment_radii],
                "allowed_public_source_jet_radii": [str(r) for r in self.allowed_moment_radii],
                "planned_query_counts": _copy(getattr(self, "_planned", {})),
                "weighted_derivative_cache_entries": len(self._weighted_cache),
                "query_attempts": self._simpson_work.counts["moment_queries"],
                "queries_completed": len(self._query_summaries),
                "accepted_queries": len(self._completed),
                "query_summaries": _copy(self._query_summaries),
                "cached_moment_radii_exact": [str(r) for r in self._moments],
                "actual_arithmetic_maximum_decimal": str(self._arithmetic_maximum),
                "maximum_arithmetic_reserve_ratio_upper_decimal": str(self._reserve_ratio_maximum),
                "bound_query_statistics": _copy(self._bound_query_statistics),
                "private_dependency_sha256": dict(self._private_pins),
                "collector_and_external_U0_work_included": False,
                "moment_cache_policy": "all accepted preregistered radii retained; actual hits counted"}

    def provenance(self):
        result = super().provenance()
        result.update({"kind": "computed_collected_Simpson_exterior_source",
            "family": self.family_name,
            "quadrature": "composite Simpson with directed actual point/sum/conversion errors",
            "allowed_moment_radii": [str(r) for r in self.allowed_moment_radii],
            "allowed_public_source_jet_radii": [str(r) for r in self.allowed_moment_radii],
            "upper_exact": str(self.upper_exact), "panels": self.panels,
            "bounding_panels": self.bounding_panels, "mills_orders": list(self.mills_orders),
            "bound_base_panels": self.bound_panels, "bound_rescaling_exact": str(self._remainder_scale),
            "actual_interval_bounds_required": True,
            "arithmetic_reserves": {name: str(value) for name, value in self.reserves.items()},
            "actual_arithmetic_reserve_is_a_separate_acceptance_gate": True,
            "quad_source_regular_order": 0, "public_source_regular_order": 2,
            "private_dependency_sha256": dict(self._private_pins),
            "private_api_coupling": {
                "localized_exterior_reference": "subclass _all_moments result/cache shape; _Arithmetic; inherited full correction and derivative algebra",
                "collected_exterior_feasibility": "_caps/_Work/_Upper/_parts/_mills_envelope/_Bounds; existing bound ceiling unchanged"},
            "constructor_evaluates_sources_or_moments": False,
            "core_FD_error_included": False, "derived_response_acceptance_established": False})
        return result
