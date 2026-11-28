"""Optional collected exterior backend for the original third-source builder.

make_collected_third_factory returns a single-use callable. The builder calls
it AFTER its raw shell, origin and exterior trace checks. It receives the
already constructed LinearFields, public first-field diagnostics, original
beta-one Gaussian profiles and complete held-out coefficient anchors. No
inverse, local geometry or second third_expressions closure is constructed.

The call performs exact collection, declared source-continuation comparisons
and lazy provider attachment. The comparisons are actual evaluations and
therefore belong inside the tracked runner. Import and factory creation do
not perform them. Moment quadrature starts only when the returned provider
is queried by the subsequent inverse solve.

The optional typed accepted-query replay attaches only after fresh collection,
all source-continuation identities and all four lazy provider checks. It
imports complete accepted parent moments, never fields or partial queries.
Imported logical coverage and historical work remain separate from new work;
the cold resource preflight takes no deduction for imported queries.

Preflight counts cold collected callbacks from their actual signed maps.
It separates persistent scalar constants, cumulative allocations, charged
interval operations, output values and the existing Gaussian U0 engine.
These are finite operation bounds, not runtime, memory or accuracy promises.
The legacy comparison engine, later exact weighted derivatives, provider
arithmetic and amplified response errors retain their own counters/gates.
Core finite-difference/interpolation uncertainty is not certified here.
"""

from collections.abc import Mapping
from copy import deepcopy
from decimal import Decimal
from fractions import Fraction
from math import isfinite
from types import MappingProxyType
import json
import re
import traceback

from collected_third_exterior import FirstExteriorCatalog, collect_third_exterior
from localized_exterior_reference import GaussianEnvelope


FAMILIES = ("F3", "r0", "r1", "r2")
_SUMMARY_INTERVAL = 256
_MAX_BITS = 16384
_MAX_DIGITS = 5000


def _integer(value, name, minimum=0):
    if type(value) is not int or not minimum <= value <= 2**63-1:
        raise ValueError(name + " must be a bounded integer >= " + str(minimum))
    return value


def _fraction(value, name):
    """Bound before expansion; exponent strings are deliberately unsupported."""
    if isinstance(value, bool):
        raise TypeError(name + " cannot be bool")
    if isinstance(value, Fraction):
        result = value
    elif isinstance(value, int):
        result = Fraction(value)
    elif isinstance(value, float):
        if not isfinite(value):
            raise ValueError(name + " must be finite")
        result = Fraction.from_float(value)
    elif isinstance(value, str):
        if len(value) > 2*_MAX_DIGITS+3 or not re.fullmatch(r"[+-]?[0-9]+(?:/[+-]?[0-9]+)?", value):
            raise ValueError(name + " must be a bounded integer or rational string")
        def parse(part):
            sign = -1 if part.startswith("-") else 1
            digits = part.lstrip("+-")
            if len(digits) > _MAX_DIGITS:
                raise ValueError(name + " exceeds the rational digit bound")
            out = 0
            for start in range(0, len(digits), 256):
                chunk = digits[start:start+256]
                out = out*10**len(chunk)+int(chunk)
            return sign*out
        pieces = value.split("/")
        result = Fraction(parse(pieces[0]), parse(pieces[1]) if len(pieces) == 2 else 1)
    else:
        raise TypeError(name + " must be exact rational data or a finite binary64 value")
    if max(abs(result.numerator).bit_length(), result.denominator.bit_length()) > _MAX_BITS:
        raise ValueError(name + " exceeds the rational bit bound")
    return result


def _json(value):
    if value is None or isinstance(value, (str, bool)):
        return value
    if isinstance(value, Fraction):
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError("nonfinite Decimal in adapter provenance")
        return str(value)
    if isinstance(value, int):
        return value if abs(value).bit_length() < 12000 else {"integer_hex": hex(value)}
    if isinstance(value, float):
        if not isfinite(value):
            raise ValueError("nonfinite float in adapter provenance")
        return value
    if isinstance(value, Mapping):
        if all(isinstance(key, str) for key in value):
            return {key: _json(item) for key, item in value.items()}
        return [{"key": _json(key), "value": _json(item)} for key, item in value.items()]
    if isinstance(value, (tuple, list)):
        return [_json(item) for item in value]
    raise TypeError("unsupported adapter provenance type: " + type(value).__name__)


def _detached(value):
    return json.loads(json.dumps(_json(value), allow_nan=False))


class CollectedAdapterLimitError(RuntimeError):
    """A prospective cold-work or adapter allocation cap rejected work."""
    bounded_resource_failure = True

    def __init__(self, resource, required, available):
        self.resource, self.required, self.available = resource, required, available
        super().__init__(f"Collected adapter requires {resource}={required}, available={available}")

    def metadata(self):
        return {"resource": self.resource, "required": self.required, "available": self.available}


def _mode(value):
    if not isinstance(value, (tuple, list)) or len(value) != 2:
        raise ValueError("mode must be (ell,m)")
    ell, magnetic = value
    if type(ell) is not int or type(magnetic) is not int or not 0 <= ell <= 16 or abs(magnetic) > ell:
        raise ValueError("mode is outside the declared complete angular domain")
    return ell, magnetic


def _cold_map_plan(rows, modes, order):
    """Exact counter upper for ONE cold callback, excluding constant values.

    Coefficient conversions and the constants0/1 are counted once globally.
    Radius and exponent-argument conversions are counted per cold callback.
    No point, power, family, exponential or U0 cache saving is assumed.
    """
    powers, coefficients, betas = set(), set(), set()
    term_count = n_a = n_e = n_u = 0
    for radial in rows:
        for label, polynomial in (("A", radial.A), ("E", radial.E), ("U", radial.U)):
            term_count += len(polynomial)
            powers.update(polynomial)
            coefficients.update(polynomial.values())
            if polynomial:
                if label == "A":
                    n_a += 1
                elif label == "E":
                    n_e += 1
                else:
                    n_u += 1
                betas.add(Fraction(3, 2) if label == "E" else Fraction(1, 2))
    power_cost = sum(abs(p).bit_count()+max(abs(p).bit_length()-1, 0)+int(p < 0) for p in powers)
    intervals = 2*term_count+2*n_a+2*n_e+3*n_u+power_cost+1+2*len(betas)
    outputs = 2*modes*(order+1)
    constants = 1+len(betas)
    storage = outputs+2*len(powers)+2*len(betas)+2*bool(n_u)+2*constants
    return {"regular_order": order, "modes": modes, "radial_rows": len(rows),
            "coefficient_visits": term_count, "nonempty_A": n_a, "nonempty_E": n_e,
            "nonempty_U": n_u, "power_support": sorted(powers),
            "exponential_rates": sorted(betas), "power_interval_operations": power_cost,
            "interval_operations": intervals, "stored_terms": storage,
            "output_allocation": outputs, "fresh_scalar_constants": constants,
            "point_evaluations": 1, "u0_queries": int(bool(n_u))}, coefficients


class _FamilyView:
    """Counts requests, including cache hits; all arithmetic stays in collector."""
    def __init__(self, owner, family):
        self.owner, self.family = owner, family
        self.name, self.mode_keys, self.radius_exact = family.name, family.mode_keys, family.radius_exact

    def weighted_derivative(self, mode, k, order):
        return self.family.weighted_derivative(mode, k, order)

    def source_regular_jets(self, radius_exact, order=2):
        return self.owner.source_jets(self.family, radius_exact, order)


class _Factory:
    def __init__(self, collection_caps, simpson_options, identity_radii, identity_tolerance, provenance,
                 replay=None, scientific_config=None):
        if not isinstance(collection_caps, Mapping) or not isinstance(simpson_options, Mapping):
            raise TypeError("collection_caps and simpson_options must be explicit mappings")
        required = {"allowed_moment_radii", "upper", "panels", "absolute_tolerance",
                    "relative_tolerance", "arithmetic_reserves", "caps", "bounds_caps", "provider_caps"}
        optional = {"bounding_panels", "mills_orders", "precision"}
        if not required <= set(simpson_options) or set(simpson_options)-required-optional:
            raise ValueError("simpson_options must provide exactly the numerical schedule/caps of the provider API")
        self.collection_caps = deepcopy(dict(collection_caps))
        self.options = deepcopy(dict(simpson_options))
        # Validate finite metadata now; scientific constructors remain deferred.
        _json(self.collection_caps)
        _json(self.options)
        self.allowed = tuple(_fraction(r, "allowed moment radius") for r in self.options["allowed_moment_radii"])
        if not 1 <= len(self.allowed) <= 32 or len(set(self.allowed)) != len(self.allowed):
            raise ValueError("allowed moment radii must be a bounded distinct nonempty tuple")
        self.identities = tuple(_fraction(r, "identity radius") for r in identity_radii)
        if not self.identities or len(set(self.identities)) != len(self.identities) or not set(self.identities) <= set(self.allowed):
            raise ValueError("identity radii must be distinct declared moment radii")
        self.upper = _fraction(self.options["upper"], "upper endpoint")
        if min(self.allowed) <= 0 or self.upper <= max(self.allowed) or self.upper > 100:
            raise ValueError("moment radii must be positive and below upper<=100")
        self.options["allowed_moment_radii"] = self.allowed
        self.options["upper"] = self.upper
        self.panels = _integer(self.options["panels"], "panels", 1)
        if self.panels > 8192 or self.panels & (self.panels-1):
            raise ValueError("panels must be a power of two <=8192")
        if isinstance(identity_tolerance, bool):
            raise TypeError("identity tolerance cannot be bool")
        self.tolerance = float(identity_tolerance)
        if not isfinite(self.tolerance) or self.tolerance <= 0:
            raise ValueError("identity tolerance must be positive and finite")
        self.provenance = _detached({} if provenance is None else provenance)
        if replay is None:
            if scientific_config is not None:
                raise ValueError("scientific_config is supplied only with accepted-query replay")
            self.scientific_config = None
        else:
            from collected_moment_replay import AcceptedMomentReplay
            if not isinstance(replay, AcceptedMomentReplay):
                raise TypeError("replay must be a validated AcceptedMomentReplay")
            if not isinstance(scientific_config, Mapping):
                raise TypeError("accepted-query replay requires the full scientific_config mapping")
            self.scientific_config = _detached(scientific_config)
        self.replay = replay
        self.called = False
        self.phase = "unattached"
        self.progress = self.collection = self.budget = None
        self.raw = {}
        self.providers = {}
        self.records = {"passed": False}
        self.adapter_work = {"envelope_merge_visits": 0, "envelope_stored_terms": 0,
                             "preflight_support_visits": 0, "identity_rows": 0,
                             "u0_calls": 0, "u0_completed": 0}
        self.requests = {name: {"order0": 0, "order2": 0, "completed": 0} for name in FAMILIES}
        self.events = {"completed_family_evaluations": 0, "summaries_emitted": 0,
                       "by_family_order": {}, "last_radius_exact": None, "last_work": None}

    def emit(self, stage, **payload):
        if self.progress is not None:
            self.progress({"stage": stage, **_detached(payload)})

    def statistics(self):
        return _detached({"phase": self.phase, "single_use_invoked": self.called,
            "adapter_work": self.adapter_work, "source_callback_requests": self.requests,
            "aggregated_collector_events": self.events,
            "collection": None if self.collection is None else self.collection.statistics(),
            "first_pg_sources": {name: source.statistics() for name, source in self.raw.items()},
            "providers": {name: provider.statistics() for name, provider in self.providers.items()},
            "shared": None if self.budget is None else self.budget.snapshot(),
            "inverse_solves_started_by_adapter": 0, "expression_closures_repeated": 0})

    def collector_event(self, row):
        if row.get("stage") != "collected_exterior_family_evaluated":
            if self.progress is not None:
                self.progress(row)
            return
        self.events["completed_family_evaluations"] += 1
        key = str(row["family"])+"/"+str(row["order"])
        self.events["by_family_order"][key] = self.events["by_family_order"].get(key, 0)+1
        self.events["last_radius_exact"] = row["radius_exact"]
        work = row["work"]
        self.events["last_work"] = {key: work[key] for key in
            ("exact_operations", "interval_operations", "stored_terms", "point_evaluations", "u0_queries", "cache_hits")}
        if self.events["completed_family_evaluations"] % _SUMMARY_INTERVAL == 0:
            self.event_summary("periodic")

    def event_summary(self, reason):
        self.events["summaries_emitted"] += 1
        self.emit("collected_third_source_evaluation_summary", summary={
            "reason": reason, **self.events, "callback_requests": self.requests,
            "u0_calls": self.adapter_work["u0_calls"],
            "meaning": "events count completed uncached family evaluations; requests also count cache hits"})

    def provider_event(self, name, row):
        # Never suppress cap/failure, complete moment or any provider event.
        extra = {}
        if row.get("stage") == "collected_simpson_moment_completed":
            result = row["moment_result"]
            extra["row"] = {"name": "collected parent moments "+name+" at "+str(result["radius_exact"]),
                "acceptance_required": True,
                "passed": result["accepted"] is True and result["arithmetic_reserve_verified"] is True,
                "family": name, "radius_exact": result["radius_exact"],
                "mode_count": result["mode_count"],
                "expected_moment_count": result["expected_moment_count"],
                "completed_moment_count": result["completed_moment_count"],
                "accepted_moment_count": result["accepted_moment_count"],
                "arithmetic_reserve_verified_count": result["arithmetic_reserve_verified_count"],
                "scope": "nominal parent moments and their actual arithmetic reserves only"}
        self.emit("collected_third_provider", family=name, provider_event=row, **extra)
        if row.get("stage") in ("collected_simpson_moment_completed", "collected_simpson_failure"):
            self.event_summary(row["stage"])

    def source_jets(self, family, radius, order):
        if order not in (0, 2):
            raise ValueError("this adapter declares quadrature order0 and public order2 only")
        self.requests[family.name]["order"+str(order)] += 1
        out = family.source_regular_jets(radius, order=order)
        self.requests[family.name]["completed"] += 1
        return out

    def u0(self, radius):
        if not isinstance(radius, Fraction):
            raise TypeError("U0 query requires the exact Fraction quadrature radius")
        self.adapter_work["u0_calls"] += 1
        result = self.raw["u"].moment_enclosures(radius, (0,))
        if _fraction(result["beta"], "U0 beta") != 1 or _fraction(result["radius"], "U0 radius") != radius:
            raise ValueError("U0 source returned a different rate or exact radius")
        rows = result["moments"]
        if len(rows) != 1 or rows[0]["power"] != 0:
            raise ValueError("U0 source did not return precisely its zero-power moment")
        self.adapter_work["u0_completed"] += 1
        return {"radius_exact": radius, "lower_decimal": rows[0]["lower_decimal"],
                "upper_decimal": rows[0]["upper_decimal"],
                "provenance": {"source": "existing raw u GaussianRadialSource.moment_enclosures",
                    "beta": "1", "power": 0, "source_polynomial_not_used_as_a_target": True,
                    "numerical_work": result["statistics"]["numerical_work"]}}

    def anchors(self, records):
        result = {}
        for block in records:
            for row in block.get("full_matched_Laurent_comparisons", ()):
                primitive = tuple(row["primitive"])
                if len(primitive) != 3:
                    raise ValueError("coefficient primitive must be (name,ell,m)")
                identifier = (*primitive, row["tail_power"], 0)
                if identifier in result:
                    raise ValueError("duplicate first-field coefficient error anchor")
                bound = row["coefficient_error_bound"]
                result[identifier] = {
                    "computed_coefficient": _fraction(row["computed_coefficient"], "computed Laurent coefficient"),
                    "absolute_error_bound": None if bound is None else _fraction(bound, "coefficient error bound"),
                    "provenance": {"held_out_comparison": _detached(row),
                                   "computed_coefficient_kept": True}}
        return result

    def merge_envelopes(self, envelopes):
        terms = {}
        for envelope in envelopes:
            for key, coefficient in envelope.terms.items():
                self.budget.charge("exact_products")
                self.adapter_work["envelope_merge_visits"] += 1
                value = _fraction(terms.get(key, Fraction(0))+coefficient, "merged positive envelope")
                bits = max(abs(value.numerator).bit_length(), value.denominator.bit_length())
                bit_limit = self.collection_caps.get("max_coefficient_bits", _MAX_BITS)
                if bits > bit_limit:
                    raise CollectedAdapterLimitError("envelope_coefficient_bits", bits, bit_limit)
                terms[key] = value
                if len(terms) > self.collection_caps["max_terms_per_map"]:
                    raise CollectedAdapterLimitError("envelope_terms", len(terms), self.collection_caps["max_terms_per_map"])
        self.budget.charge("stored_values", len(terms))
        self.adapter_work["envelope_stored_terms"] += len(terms)
        return GaussianEnvelope(terms)

    def envelopes(self):
        nominal, inherited, availability = {}, {}, []
        self.map_rows = {}
        for name in FAMILIES:
            family = self.collection.family(name)
            nominal[name], inherited[name] = {}, {}
            by_order = {0: [], 2: []}
            for mode in family.mode_keys:
                rows = tuple(family.regular_derivative(mode, j) for j in range(3))
                by_order[0].append(rows[0])
                by_order[2].extend(rows)
                nominal[name][mode] = tuple(row.absolute_envelope() for row in rows)
                sensitivities = family.coefficient_sensitivities(mode)
                missing = [key for key in sensitivities if self.collection.coefficient_error_bounds[key] is None]
                availability.append({"family": name, "mode": mode, "available": not missing,
                    "missing_error_ids": missing, "independent_error_ids": tuple(sensitivities),
                    "regular_derivative_orders": [0, 1, 2], "included_in_nominal_acceptance": False})
                if missing:
                    self.records["coefficient_error_availability"] = _detached(availability)
                    self.emit("collected_third_inherited_unavailable", availability_result=availability[-1])
                    raise ValueError("a used first-field Laurent coefficient has no inherited bound")
                derivative_envelopes = []
                for j in range(3):
                    parts = []
                    for key, radial in sensitivities.items():
                        error = self.collection.coefficient_error_bounds[key]
                        if error:
                            parts.append(radial.derivative(j, variable="s").scaled(error).absolute_envelope())
                    derivative_envelopes.append(self.merge_envelopes(parts))
                inherited[name][mode] = tuple(derivative_envelopes)
            self.map_rows[name] = by_order
        self.records["coefficient_error_availability"] = _detached(availability)
        return nominal, inherited

    def preflight(self, *, include_identity):
        """Bound prescribed callbacks; no numerical source callback is called."""
        q, nodes = len(self.allowed), 2*self.panels+1
        n_identity = len(self.identities) if include_identity else 0
        family_plans, coefficients = {}, set()
        totals = {key: 0 for key in ("interval_operations", "stored_terms", "output_allocation",
                  "fresh_scalar_constants", "point_evaluations", "u0_queries", "callback_requests")}
        quadrature_totals = dict(totals)
        for name in FAMILIES:
            family = self.collection.family(name)
            plan0, constants0 = _cold_map_plan(self.map_rows[name][0], len(family.mode_keys), 0)
            plan2, constants2 = _cold_map_plan(self.map_rows[name][2], len(family.mode_keys), 2)
            self.adapter_work["preflight_support_visits"] += plan0["coefficient_visits"]+plan2["coefficient_visits"]
            coefficients.update(constants0)
            coefficients.update(constants2)
            counts = {"quadrature_order0": q*nodes, "public_order2": q, "identity_order2": n_identity}
            subtotal = {key: counts["quadrature_order0"]*plan0[key]+(q+n_identity)*plan2[key]
                        for key in totals if key != "callback_requests"}
            subtotal["callback_requests"] = sum(counts.values())
            for key, value in subtotal.items():
                totals[key] += value
                quadrature_totals[key] += counts["quadrature_order0"]*(1 if key == "callback_requests" else plan0[key])
            family_plans[name] = {"order0_per_cold_callback": plan0, "order2_per_cold_callback": plan2,
                "callback_counts": counts, "callback_totals": subtotal,
                "parent_moment_queries": q, "moment_records": 4*q*len(family.mode_keys)}
        # Constants are shared across all families, never evicted. Exact
        # equality of coefficient values gives a tighter safe bound than
        # counting each occurrence; no numerical coefficient is evaluated.
        constant_values = coefficients|{Fraction(0), Fraction(1)}
        constant_conversion_upper = len(constant_values)
        totals["interval_operations"] += constant_conversion_upper
        totals["stored_terms"] += 2*constant_conversion_upper
        constant_map_upper = totals["fresh_scalar_constants"]+constant_conversion_upper
        all_quadrature_constants = {value for name in FAMILIES for row in self.map_rows[name][0]
                                    for polynomial in (row.A, row.E, row.U) for value in polynomial.values()}|{Fraction(0), Fraction(1)}
        self.adapter_work["preflight_support_visits"] += sum(
            row["order0_per_cold_callback"]["coefficient_visits"] for row in family_plans.values())
        quadrature_totals["interval_operations"] += len(all_quadrature_constants)
        quadrature_totals["stored_terms"] += 2*len(all_quadrature_constants)
        work = self.collection.statistics()["work"]
        limits = work["caps"]
        pg = self.raw["u"].statistics()["numerical_work"]
        # Cold U0 calls can each exhaust one bounded series. Initial Machin
        # pi uses TWO arctangent series; do not infer its cache state.
        pg_steps = (totals["u0_queries"]+2)*pg["max_series_terms"]
        gates = []
        def gate(name, required, available):
            gates.append({"resource": name, "required": required, "available": available,
                          "passed": required <= available})
        for key in ("interval_operations", "stored_terms", "point_evaluations"):
            gate("collector_"+key, totals[key], limits["max_"+key]-work[key])
        # Even the after-identity preflight counts prior constants cold:
        # add a safe bound for those earlier exact source-jet calls.
        prior_constants = 0 if include_identity else sum(
            len(self.identities)*family_plans[name]["order2_per_cold_callback"]["fresh_scalar_constants"]
            for name in FAMILIES)
        gate("collector_persistent_constants_map", constant_map_upper+prior_constants, limits["max_terms_per_map"])
        gate("shared_exact_products_for_callback_intervals", totals["interval_operations"], self.budget.remaining("exact_products"))
        gate("shared_stored_values_for_callbacks", totals["stored_terms"], self.budget.remaining("stored_values"))
        gate("shared_point_evaluations_for_callbacks", totals["point_evaluations"], self.budget.remaining("point_evaluations"))
        gate("existing_u_PG_point_evaluations", totals["u0_queries"], pg["max_point_evaluations"]-pg["point_evaluations"])
        gate("existing_u_PG_moment_steps", pg_steps, pg["max_moment_steps"]-pg["moment_steps"])
        provider_caps, caps = self.options["provider_caps"], self.options["caps"]
        for name, row in family_plans.items():
            for key, required in (("max_moment_queries", q), ("max_quadrature_nodes", q*nodes),
                                 ("max_callback_calls", q*(nodes+1)), ("max_moment_records", row["moment_records"])):
                gate(name+"_"+key, required, _integer(caps[key], key, 1))
            gate(name+"_provider_evaluation_points", q*(nodes+1), _integer(provider_caps["max_evaluation_points"], "provider points", 1))
            gate(name+"_provider_cached_radii", q, _integer(provider_caps["max_cached_radii"], "provider cache", 1))
        result = {"passed": all(row["passed"] for row in gates), "include_future_identity": include_identity,
            "allowed_moment_radii": self.allowed, "identity_radii": self.identities,
            "upper_exact": self.upper, "panels": self.panels, "nodes_per_query": nodes,
            "family_plans": family_plans, "cold_totals": totals,
            "quadrature_only_totals": quadrature_totals,
            "global_distinct_scalar_coefficients_plus_zero_one": constant_conversion_upper,
            "persistent_constants_map_upper": constant_map_upper+prior_constants,
            "existing_U0_engine_cold_step_upper": pg_steps, "existing_U0_engine_work": pg,
            "current_collection_work": work, "resource_gates": gates,
            "counter_formulas": {
                "interval_per_cold_callback": "2T+2nA+2nE+3nU+sum_p(popcount(abs(p))+max(bitlen(abs(p))-1,0)+[p<0])+1+2nExp; scalar coefficient conversions once",
                "storage_per_cold_callback": "2M(order+1)+2P+2nExp+2hasU+2(1+nExp); scalar coefficient constants twice once",
                "constants_map": "coefficient union plus0/1 plus one exact radius and each exponent argument per cold callback",
                "U0_steps": "(cold U0 requests+2)*max_series_terms, added to already consumed source work"},
            "limitations": [
                "Bounds cover prescribed collected callbacks, not legacy identity-engine work or later exact weighted derivative construction.",
                "Provider interval, envelope, quadrature and response work have separate finite caps; this is not a proof they suffice.",
                "Public order2 source calls are cached only at the declared moment radii; extra numerical moment radii are rejected.",
                "No cache reuse, first-field uncertainty reduction, numerical accuracy, CPU time or peak-memory bound is inferred.",
                "Shared counters include previous work; further unrelated work can consume the remaining margin."]}
        if self.replay is not None:
            result["accepted_query_reuse"] = {
                "requested": True, "import_deduction_used": False,
                "scope": "full cold-work upper retained, including queries proposed for typed import"}
        self.records.setdefault("preflights", []).append(_detached(result))
        self.emit("collected_third_preflight", preflight_result=result)
        if not result["passed"]:
            failed = next(row for row in gates if not row["passed"])
            raise CollectedAdapterLimitError(failed["resource"], failed["required"], failed["available"])

    def compare_identities(self, legacy_source_jets):
        records = self.records.setdefault("identity_comparisons", [])
        for radius in self.identities:
            legacy = legacy_source_jets(radius)
            if not isinstance(legacy, Mapping) or set(legacy) != set(FAMILIES):
                raise ValueError("legacy continuation must return exactly four source families")
            for name in FAMILIES:
                family = self.collection.family(name)
                new = self.source_jets(family, radius, 2)
                old = legacy[name]
                if not isinstance(old, Mapping) or set(old)-set(family.mode_keys) or set(new) != set(family.mode_keys):
                    raise ValueError("identity comparison changed the complete source mode support")
                rows = []
                for mode in family.mode_keys:
                    # The builder retains (0,0) as a zero-family sentinel.
                    # Absence is allowed only for an exactly empty collected
                    # nominal mode, never a silently discarded contribution.
                    if mode not in old:
                        radial = family.regular_derivative(mode, 0)
                        if radial.A or radial.E or radial.U:
                            raise ValueError("legacy continuation omitted a nonzero collected mode")
                        old_row = {"values": (0.0,)*3, "absolute_errors": (0.0,)*3}
                    else:
                        old_row = old[mode]
                    for candidate in (old_row, new[mode]):
                        if len(candidate["values"]) != 3 or len(candidate["absolute_errors"]) != 3:
                            raise ValueError("identity comparison requires complete regular order0..2 triples")
                    for j in range(3):
                        values = [_fraction(candidate["values"][j], "source value") for candidate in (old_row, new[mode])]
                        errors = [_fraction(candidate["absolute_errors"][j], "source arithmetic error") for candidate in (old_row, new[mode])]
                        if min(errors) < 0:
                            raise ValueError("source arithmetic bounds cannot be negative")
                        delta = abs(values[0]-values[1])
                        scaled = delta/max(Fraction(1), *(abs(value) for value in values))
                        overlap = delta <= errors[0]+errors[1]
                        passed = overlap and scaled <= Fraction.from_float(self.tolerance)
                        rows.append({"mode": mode, "regular_order": j,
                            "legacy_value": float(values[0]), "collected_value": float(values[1]),
                            "legacy_absolute_error": float(errors[0]), "collected_absolute_error": float(errors[1]),
                            "difference_exact": delta, "scaled_residual_exact": scaled,
                            "scaled_residual": float(scaled), "arithmetic_intervals_overlap": overlap,
                            "scaled_tolerance": self.tolerance, "passed": passed})
                        self.adapter_work["identity_rows"] += 1
                result = {"family": name, "radius_exact": radius, "source_units": "regular F_lm(s), DsF, Ds²F",
                          "passed": all(row["passed"] for row in rows), "rows": rows,
                          "comparison_is_same_computed_field_continuation": True,
                          "independent_physical_error_certification": False}
                records.append(_detached(result))
                self.emit("collected_third_identity", identity_result=result,
                    row={"name": "collected continuation identity "+name+" at "+str(radius),
                         "acceptance_required": True, "passed": result["passed"],
                         "family": name, "radius_exact": radius, "compared_components": len(rows)})
                if not result["passed"]:
                    raise ArithmeticError("collected and original exterior source enclosures do not agree")
        self.event_summary("identity_checks_complete")

    def _attach(self, nominal, inherited):
        if self.replay is None:
            from collected_simpson_reference import CollectedSimpsonExteriorTail as Provider
        else:
            from collected_moment_replay import ReplayedCollectedSimpsonExteriorTail as Provider
        before = self.collection.statistics()["work"]
        numerical_keys = ("point_evaluations", "interval_operations", "u0_queries")
        for name in FAMILIES:
            provider = Provider(_FamilyView(self, self.collection.family(name)), nominal[name],
                coefficient_error_envelopes=inherited[name],
                source_provenance={"family": name, "same_computed_first_fields": True,
                    "same_exact_third_expression_closure": True, "no_target_substitution": True,
                    "inherited_coefficients_separate": True, "core_FD_error_certified": False,
                    "adapter_provenance": self.provenance},
                progress=lambda row, family_name=name: self.provider_event(family_name, row), **self.options)
            self.providers[name] = provider
            stats = provider.statistics()
            if any(stats["simpson_work"][key] != 0 for key in
                   ("moment_queries", "quadrature_nodes", "callback_calls", "source_jet_calls", "interval_operations")):
                raise RuntimeError("provider constructor performed numerical work")
            if any(stats["bound_work"][key] != 0 for key in ("exact_operations", "envelope_term_visits")):
                raise RuntimeError("provider constructor performed a numerical moment bound query")
            if provider.radius_exact != self.collection.radius_exact or tuple(provider.mode_keys) != tuple(self.collection.family(name).mode_keys):
                raise ValueError("provider changed its complete modes or exact anchor")
            outer = provider.weighted_outer_bounds()
            if set(outer) != set(provider.mode_keys) or any(not isfinite(float(value)) or value < 0 for value in outer.values()):
                raise ValueError("provider outer bounds must be finite, nonnegative and mode-complete")
        after = self.collection.statistics()["work"]
        if any(before[key] != after[key] for key in numerical_keys):
            raise RuntimeError("lazy provider construction/outer bounds evaluated collected sources")
        self.records["provider_declarations"] = {name: {
            "provenance": provider.provenance(), "statistics": provider.statistics(),
            "nominal_envelopes": provider.envelope_records(),
            "inherited_envelopes": provider.envelope_records(inherited=True)}
            for name, provider in self.providers.items()}
        self.emit("collected_third_lazy_providers", provider_result=self.records["provider_declarations"])

    def _replay_numerical_work(self):
        """Snapshot counters only; typed import must not perform numerical work."""
        return _detached({
            "collection": self.collection.statistics()["work"],
            "first_pg_sources": {name: source.statistics() for name, source in self.raw.items()},
            "shared": self.budget.snapshot(), "adapter_work": self.adapter_work,
            "source_callback_requests": self.requests,
            "providers": {name: {key: provider.statistics()[key]
                for key in ("simpson_work", "bound_work")}
                for name, provider in self.providers.items()}})

    def _import_replay(self):
        """Attach the five typed, complete queries after every fresh input gate."""
        before = self._replay_numerical_work()
        try:
            result = self.replay.attach(self.providers,
                collection_snapshot=self.collection.snapshot(),
                catalogue=self.records["catalogue"],
                scientific_config=self.scientific_config,
                progress=self.progress)
            expected_counts = {"imported_queries": 5, "imported_moment_records": 1576,
                               "newly_computed_queries": 0, "source_or_quadrature_calls": 0}
            if not isinstance(result, Mapping) or result.get("passed") is not True or any(
                    type(result.get(key)) is not int or result[key] != count
                    for key, count in expected_counts.items()):
                raise ValueError("accepted-query import did not return its complete typed five-query contract")
            if result.get("historical_work_not_charged") is not True:
                raise ValueError("accepted-query import must keep historical work separate")
            if before != self._replay_numerical_work():
                raise RuntimeError("accepted-query import performed or charged new numerical work")
            record = _detached({**result, "adapter_numerical_work_unchanged": True,
                                "cold_preflight_import_deduction_used": False})
            self.records["accepted_moment_replay"] = record
            self.emit("collected_third_moment_replay_imported", replay_result=record,
                row={"name": "typed accepted parent moment query import", "passed": True,
                     "acceptance_required": True, **expected_counts,
                     "scope": "saved parent moments bound to fresh exact inputs; no new quadrature or response acceptance"})
        except Exception as exc:
            failure = {"exception": type(exc).__name__, "message": str(exc),
                       "complete_query_import_required": True}
            self.records["accepted_moment_replay_failure"] = failure
            try:
                self.emit("collected_third_moment_replay_failed", replay_failure=failure,
                    row={"name": "typed accepted parent moment query import", "passed": False,
                         "acceptance_required": True, "scope": "typed complete-query import only"})
            except Exception:
                # A checkpoint/time cap must not replace the original import
                # rejection; the factory failure retains the partial record.
                pass
            raise

    def __call__(self, *, expressions, first_diagnostics, first_pg_sources,
                 coefficient_anchor_records, source_modes, radius_exact,
                 legacy_source_jets, budget, progress=None):
        if self.called:
            raise RuntimeError("the collected third-source factory is single-use")
        self.called = True
        self.progress, self.budget = progress, budget
        try:
            self.phase = "catalogue_and_existing_profiles"
            if progress is not None and not callable(progress):
                raise TypeError("progress must be callable")
            if not callable(legacy_source_jets):
                raise TypeError("explicit legacy continuation comparison callable required")
            radius = _fraction(radius_exact, "builder exact radius")
            if not isinstance(radius_exact, Fraction) or radius != min(self.allowed) or radius not in self.identities:
                raise ValueError("identity and allowed moment radii must include the exact builder anchor")
            if not isinstance(first_pg_sources, Mapping) or set(first_pg_sources) != {"u", "V0", "V1", "V2"}:
                raise ValueError("factory requires the four existing raw beta-one PG sources")
            self.raw = dict(first_pg_sources)
            catalog = FirstExteriorCatalog.from_diagnostics(first_diagnostics, provenance={
                "live_public_diagnostics": True, "first_fields_reconstructed": False, **self.provenance})
            if catalog.radius_exact != radius:
                raise ValueError("computed first-field catalogue has another exact anchor")
            profiles = {}
            for name, source in self.raw.items():
                if source.beta != 1 or not callable(getattr(source, "statistics", None)):
                    raise ValueError("collection requires existing exact beta-one Gaussian source profiles")
                profiles[name] = {"beta": source.beta, "profiles": source.profile.profiles,
                    "provenance": {"existing_raw_source": name, "source_reconstructed": False}}
            anchors = self.anchors(coefficient_anchor_records)
            self.records.update({"scope": "collected third-source attachment; no u3/W2 or full H6 acceptance",
                "catalogue": {name: {"mode_keys": row.mode_keys, "exterior_modes": row.exterior_modes,
                    "alpha": row.alpha, "radius_exact": row.radius_exact} for name, row in catalog.scalars.items()},
                "coefficient_anchor_count": len(anchors), "provenance": self.provenance,
                "event_policy": {"aggregated_stage": "collected_exterior_family_evaluated",
                    "summary_every_completed_evaluations": _SUMMARY_INTERVAL,
                    "preserved": "all other collector events; every provider, cap, failure, identity and complete moment event",
                    "exact_node_counts_location": "work.providers.*.simpson_work.quadrature_nodes",
                    "exact_callback_counts_location": "work.source_callback_requests",
                    "events_and_counters_are_distinct": True}})
            self.phase = "single_reused_expression_collection"
            self.collection = collect_third_exterior(expressions=expressions, catalog=catalog,
                first_pg_profiles=profiles, coefficient_error_anchors=anchors, budget=budget,
                caps=self.collection_caps, u0_enclosure=self.u0, progress=self.collector_event)
            if set(source_modes) != set(FAMILIES):
                raise ValueError("builder source mode declarations require all four families")
            for name in FAMILIES:
                modes = tuple(_mode(mode) for mode in source_modes[name])
                if tuple(self.collection.family(name).mode_keys) != modes:
                    raise ValueError("collection changed the complete ordered source modes")
            self.records["collection"] = self.collection.snapshot()
            self.phase = "regular_envelopes_and_inherited_ledger"
            nominal, inherited = self.envelopes()
            self.phase = "cold_callback_preflight"
            self.preflight(include_identity=True)
            self.phase = "declared_source_identity_evaluations"
            self.compare_identities(legacy_source_jets)
            # The old identity continuation has its own charged arithmetic;
            # recompute the remaining-resource gates after it actually ran.
            self.phase = "remaining_callback_preflight"
            self.preflight(include_identity=False)
            self.phase = "lazy_provider_construction"
            self._attach(nominal, inherited)
            if self.replay is not None:
                self.phase = "typed_accepted_query_import"
                self._import_replay()
            self.phase = "ready_for_source_specs"
            self.records["passed"] = True
            self.event_summary("adapter_complete")
            self.records["work"] = self.statistics()
            records = _detached(self.records)
            self.emit("collected_third_adapter_completed", adapter_result=records)
            return {"providers": MappingProxyType(dict(self.providers)), "records": records,
                    "work_statistics": self.statistics, "collection": self.collection}
        except Exception as exc:
            self.records["passed"] = False
            failure = {"phase": self.phase, "exception": type(exc).__name__, "message": str(exc),
                       "traceback": traceback.format_exc(), "partial_records": _detached(self.records),
                       "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False))}
            if isinstance(exc, CollectedAdapterLimitError):
                failure["resource"] = exc.metadata()
            try:
                self.event_summary("failure")
                failure["work"] = self.statistics()
                self.emit("collected_third_adapter_failure", failure_result=failure)
            except Exception:
                pass
            raise


def make_collected_third_factory(*, collection_caps, simpson_options,
                                 identity_radii=(4, 5), identity_tolerance=1e-10,
                                 provenance=None, replay=None, scientific_config=None):
    """Return the single-use optional prepare_third_sources exterior_factory.

    collection_caps is the complete explicit collector resource declaration.
    simpson_options contains the CollectedSimpsonExteriorTail numerical
    arguments: allowed_moment_radii, upper, panels, absolute_tolerance,
    relative_tolerance, arithmetic_reserves, caps, bounds_caps, provider_caps;
    optionally bounding_panels, mills_orders, precision. It supplies no
    family/envelope/source callbacks, which this adapter owns.

    The constructor validates only metadata. The later tracked factory call
    returns live providers/collection/work_statistics separately from JSON
    records. records['passed'] covers completed structural, cold-resource and
    source-identity checks, not later moments, responses or mixed H6 accuracy.
    Every inherited coefficient bound stays separate from nominal acceptance.

    replay optionally supplies a validated AcceptedMomentReplay, with the full
    scientific_config mapping. The typed replay validates the complete input
    binding and numerical dependencies after all fresh source identities and
    lazy provider checks, then atomically imports only five complete accepted
    parent queries. No fields, partial sums or prior work charges are imported.
    records['accepted_moment_replay'] reports that distinct import; provider
    statistics separate logical imported coverage from new numerical work.
    The full cold resource plan remains conservative without import deductions.
    With replay=None, scientific_config must be None and the original provider
    route is used without importing the replay module.
    """
    return _Factory(collection_caps, simpson_options, identity_radii,
                    identity_tolerance, provenance, replay, scientific_config)
