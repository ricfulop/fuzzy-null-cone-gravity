"""Bound-only, tracked-call feasibility for collected third-source tails.

This module does nothing numerical on import. It neither constructs fields
nor calls a source-point, Green, FD, HEAT, Fourier, or quadrature evaluator.
The input collection supplies exact coefficients for the nominal computed
surrogate, preserving its matched Laurent coefficients:

    exp(-r*r/2)*A(r) + exp(-3*r*r/2)*E(r)
        + exp(-r*r/2)*U(r)*U0(r),  U0(r)=int_r^infinity exp(-x*x) dx.

The duck-typed collection has family_names, radius_exact and family(name).
Each family has radius_exact, complete mode_keys, and
weighted_derivative(mode,k,order), returning read-only A/E/U maps from
integer powers of r to exact Fraction coefficients. The derivative means
Dr**order[r**k F_lm(r*r)], not differentiation before multiplication by r**k.
inherited_weighted_envelope(mode,0,0) reports the separate coefficient-error
availability; its bounds are NEVER put into the nominal tolerance budget.

Mills orders count RETAINED terms. The n-term partial sum has coefficients
(-1)**j (2j-1)!! / 2**(j+1), j=0,...,n-1, and remainder with sign (-1)**n
and magnitude at most exp(-r*r)*(2n-1)!!/(2**(n+1)*r**(2n+1)). Signed
Laurent terms are collected before absolute values. The remaining signed
remainder is conservatively majorized by its absolute bound. No monotonic
improvement with increasing n is assumed.

One partition supplies uniform derivative bounds. Finer aligned midpoint
panels use h**2/24 times the sum of cell_width*sup_cell(abs(g'')); Simpson
uses h**4/2880 and g''''. Coarser panels use the maximum of the bounds on
their constituent cells. These are remainder inequalities, not fits to
refinement data. Gaussian tails and bound arithmetic are outward bounded.

"feasible" means ONLY that remainder + tail + an explicitly supplied,
strictly positive arithmetic reserve fits the absolute tolerance. Later
integration must independently prove that its source-evaluation, weighted
sum and conversion errors fit that reserve. Relative tolerances are recorded
unchanged; this first version accepts prior_moment_enclosures=None only.
"unresolved" does not mean impossible. Core FD errors, inherited coefficient
errors and full-provider acceptance are outside this nominal budget.

All evaluative entry points must run inside an authorized tracked run.
"""

from collections import OrderedDict
from collections.abc import Mapping
from contextlib import contextmanager
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction
from hashlib import sha256
from math import isfinite, nextafter, inf
import json


_MOMENTS = ("B", "C", "T", "T1")
_RULE_ORDERS = {"midpoint": 2, "simpson": 4}
_RULE_DENOMINATORS = {"midpoint": 24, "simpson": 2880}
_DEFAULT_CAPS = {
    "max_exact_operations": 5_000_000,
    "max_envelope_term_visits": 2_000_000,
    "max_live_terms": 100_000,
    "max_abs_power": 256,
    "max_power_span": 512,
    "max_mills_order": 16,
    "max_bounding_panels": 256,
    "max_panels": 4096,
    "max_modes": 1000,
    "max_coefficient_bits": 16384,
}


class FeasibilityCapError(RuntimeError):
    """The local preflight exhausted a declared deterministic work limit."""


def _integer(value, name, low=0, high=None):
    if type(value) is not int or value < low or (high is not None and value > high):
        raise ValueError(name + " is outside its declared integer range")
    return value


def _rational(value, bits, name, exact=False):
    if isinstance(value, bool):
        raise TypeError(name + " cannot be bool")
    if isinstance(value, (int, Fraction)):
        result = Fraction(value)
    elif exact:
        raise TypeError(name + " must be an exact integer or Fraction")
    elif isinstance(value, float):
        if not isfinite(value):
            raise ValueError(name + " must be finite")
        result = Fraction.from_float(value)
    else:
        parsed_ratio = False
        if isinstance(value, str):
            if len(value) > 8192:
                raise ValueError(name + " string exceeds8192 characters")
            if "/" in value:
                parts = value.split("/")
                if len(parts) != 2 or any(len(x.strip().lstrip("+-")) > 4096 for x in parts):
                    raise ValueError(name + " rational string is too large")
                result = Fraction(int(parts[0]), int(parts[1]))
                parsed_ratio = True
            else:
                value = Decimal(value)
        if not parsed_ratio:
            if not isinstance(value, Decimal) or not value.is_finite():
                raise TypeError(name + " requires a finite rational/Decimal input")
            if value == 0:
                result = Fraction(0)
            else:
                digits = value.as_tuple()
                if len(digits.digits) > 4096 or abs(digits.exponent) > 4096:
                    raise ValueError(name + " Decimal digits/exponent exceeds4096")
                result = Fraction(value)
    if max(abs(result.numerator).bit_length(), result.denominator.bit_length()) > bits:
        raise ValueError(name + " exceeds max_coefficient_bits")
    return result


def _exact_record(value):
    if max(abs(value.numerator).bit_length(), value.denominator.bit_length()) <= 12000:
        return str(value)
    return {"numerator_hex": hex(value.numerator), "denominator_hex": hex(value.denominator)}


def _json_copy(value):
    return json.loads(json.dumps(value, allow_nan=False))


def _sequence(value, name, maximum, nonempty=True):
    if not isinstance(value, (tuple, list)) or len(value) > maximum or (nonempty and not value):
        raise ValueError(name + " requires a bounded explicit tuple/list")
    return tuple(value)


def _caps(overrides):
    result = dict(_DEFAULT_CAPS)
    if overrides is not None:
        if not isinstance(overrides, Mapping) or set(overrides) - set(result):
            raise ValueError("Unknown feasibility cap key")
        result.update(overrides)
    for key, value in result.items():
        _integer(value, key, 1)
    # Structural bounds prevent a numeric work cap from being bypassed by
    # allocating huge exponents, schedules, or coefficient representations.
    for key in ("max_abs_power", "max_power_span", "max_mills_order",
                "max_bounding_panels", "max_panels", "max_modes", "max_coefficient_bits"):
        if result[key] > _DEFAULT_CAPS[key]:
            raise ValueError(key + " exceeds the implemented structural ceiling")
    return result


class _Work:
    def __init__(self, limits):
        self.limits = limits
        self.counts = {"exact_operations": 0, "envelope_term_visits": 0,
                       "decimal_operations": 0, "derivative_requests": 0,
                       "inherited_metadata_requests": 0, "cache_hits": 0,
                       "cache_misses": 0, "completed_moments": 0,
                       "candidate_budgets": 0}
        self.live_terms = self.peak_live_terms = 0
        self.maps = {}

    def charge(self, name, count=1):
        limit = self.limits.get("max_" + name)
        if limit is not None and self.counts[name] + count > limit:
            raise FeasibilityCapError("Feasibility exceeds max_" + name)
        self.counts[name] += count

    def require(self, name, count):
        limit = self.limits.get("max_" + name)
        if limit is not None and self.counts[name] + count > limit:
            raise FeasibilityCapError("Planned bound batch exceeds max_" + name)

    def claim(self, count):
        if self.live_terms + count > self.limits["max_live_terms"]:
            raise FeasibilityCapError("Feasibility exceeds max_live_terms")
        self.live_terms += count
        self.peak_live_terms = max(self.peak_live_terms, self.live_terms)

    def release(self, count):
        self.live_terms -= count
        if self.live_terms < 0:
            raise AssertionError("Negative feasibility live-term accounting")

    @contextmanager
    def sparse(self):
        result = {}
        self.maps[id(result)] = result
        try:
            yield result
        finally:
            self.release(len(result))
            del self.maps[id(result)]

    def coefficient(self, value):
        return _rational(value, self.limits["max_coefficient_bits"], "coefficient", exact=True)

    def multiply(self, left, right):
        self.charge("exact_operations")
        return self.coefficient(left * right)

    def put(self, target, key, value):
        self.charge("exact_operations")
        value = self.coefficient(target.get(key, Fraction(0)) + value)
        existed = key in target
        if value:
            if not existed:
                self.claim(1)
            target[key] = value
        elif existed:
            del target[key]
            self.release(1)

    def power(self, power):
        return _integer(power, "Laurent power", -self.limits["max_abs_power"],
                        self.limits["max_abs_power"])

    def check_span(self, powers):
        if powers and max(powers) - min(powers) > self.limits["max_power_span"]:
            raise ValueError("Laurent power span exceeds max_power_span")

    def snapshot(self):
        return {**self.counts, "live_terms": self.live_terms,
                "peak_live_terms": self.peak_live_terms, "limits": dict(self.limits),
                "field_calls": 0, "source_point_calls": 0, "inverse_calls": 0,
                "quadrature_integrand_evaluations": 0,
                "decimal_operations_separately_capped": False,
                "decimal_counter_scope": "directed bound-arithmetic helper calls, not CPU FLOPs or every Python operation",
                "decimal_work_boundary": "term/exact work limits, explicit finite schedule/partition ceilings, and the caller's tracked wall/memory limits",
                "work_units": "coefficient merges/products; positive-envelope term visits; Decimal operations"}


class _Upper:
    """Outward positive arithmetic. No binary64 value participates in gates."""
    def __init__(self, precision, work):
        self.precision, self.work = precision, work
        self.powers, self.exponentials = {}, {}

    def operation(self, callback, rounding=ROUND_CEILING):
        self.work.charge("decimal_operations")
        with localcontext() as context:
            context.prec, context.rounding = self.precision, rounding
            value = callback()
        if not value.is_finite() or value < 0:
            raise ArithmeticError("Nonfinite or negative positive-bound arithmetic")
        return value

    def number(self, value, lower=False):
        return self.operation(lambda: Decimal(value.numerator) / Decimal(value.denominator),
                              ROUND_FLOOR if lower else ROUND_CEILING)

    def add(self, a, b):
        return self.operation(lambda: a + b)

    def multiply(self, a, b):
        return self.operation(lambda: a * b)

    def divide(self, a, b):
        if b <= 0:
            raise ArithmeticError("Nonpositive bound denominator")
        return self.operation(lambda: a / b)

    def scale(self, value, factor):
        # Multiply by the EXACT numerator before dividing by the EXACT
        # denominator. This avoids gratuitous rounding of 1/24 or 1/2880
        # before cancellation in polynomial remainder controls.
        return self.divide(self.multiply(value, Decimal(factor.numerator)), Decimal(factor.denominator))

    def radial_power(self, radius, power):
        key = radius, power
        if key not in self.powers:
            lower = power < 0
            base = self.number(radius, lower=lower)
            result, exponent = Decimal(1), abs(power)
            rounding = ROUND_FLOOR if lower else ROUND_CEILING
            while exponent:
                if exponent & 1:
                    result = self.operation(lambda result=result, base=base: result * base, rounding)
                exponent //= 2
                if exponent:
                    base = self.operation(lambda base=base: base * base, rounding)
            if lower:
                result = self.divide(Decimal(1), result)
            self.powers[key] = result
        return self.powers[key]

    def decay(self, beta, radius):
        key = beta, radius
        if key not in self.exponentials:
            rlo = self.number(radius, lower=True)
            blo = self.number(beta, lower=True)
            xlo = self.operation(lambda: blo * rlo * rlo, ROUND_FLOOR)
            self.work.charge("decimal_operations")
            with localcontext() as context:
                context.prec, context.rounding = self.precision, ROUND_HALF_EVEN
                # Decimal.exp is correctly rounded to nearest. The successor
                # covers rounding and possible underflow of this positive value.
                value = xlo.copy_negate().exp().next_plus()
            if not value.is_finite() or value <= 0:
                raise ArithmeticError("Exponential upper bound is outside Decimal range")
            self.exponentials[key] = value
        return self.exponentials[key]

    @staticmethod
    def display(value):
        result = float(value)
        if not isfinite(result):
            return {"decimal": str(value), "upper_float": None, "float_status": "out_of_range"}
        if Decimal.from_float(result) < value:
            result = nextafter(result, inf)
        if not isfinite(result):
            return {"decimal": str(value), "upper_float": None, "float_status": "out_of_range"}
        return {"decimal": str(value), "upper_float": result,
                "float_status": "upward", "nonzero_decimal": value != 0}


@contextmanager
def _parts(collected, work):
    with work.sparse() as A, work.sparse() as E, work.sparse() as U:
        for name, target in (("A", A), ("E", E), ("U", U)):
            incoming = getattr(collected, name)
            if not isinstance(incoming, Mapping) or len(incoming) > work.limits["max_live_terms"]:
                raise ValueError("Collected A/E/U must be bounded mappings")
            for power, coefficient in incoming.items():
                work.put(target, work.power(power), work.coefficient(coefficient))
            work.check_span(target)
        yield A, E, U


def _fingerprint(parts):
    digest = sha256()
    for name, part in zip(("A", "E", "U"), parts):
        digest.update(name.encode())
        for power, coefficient in sorted(part.items()):
            digest.update((str(power) + ":" + hex(coefficient.numerator) + "/"
                           + hex(coefficient.denominator) + ";").encode())
    return digest.hexdigest()


@contextmanager
def _mills_envelope(parts, retained, work):
    A, E, U = parts
    with work.sparse() as combined_E, work.sparse() as envelope:
        for power, coefficient in E.items():
            work.put(combined_E, power, coefficient)
        coefficient = Fraction(1, 2)
        for j in range(retained):
            for power, c in U.items():
                work.put(combined_E, work.power(power - 2*j - 1), work.multiply(c, coefficient))
            coefficient = work.multiply(coefficient, Fraction(-(2*j + 1), 2))
        for power, c in A.items():
            work.put(envelope, (Fraction(1, 2), power), abs(c))
        for power, c in combined_E.items():
            work.put(envelope, (Fraction(3, 2), power), abs(c))
        for power, c in U.items():
            # R_n has the recorded one-sided sign. Its symmetric magnitude
            # majorant is valid for either sign of this collected U coefficient.
            work.put(envelope, (Fraction(3, 2), work.power(power - 2*retained - 1)),
                     work.multiply(abs(c), abs(coefficient)))
        work.check_span([power for _, power in envelope])
        yield envelope, {"retained_terms": retained, "remainder_sign": 1 if retained % 2 == 0 else -1,
                         "remainder_factor": _exact_record(abs(coefficient)),
                         "remainder_radial_power": -2*retained-1,
                         "signed_terms_collected_before_absolute_value": True,
                         "remainder_majorant": "absolute bound of the signed remainder"}


class _Bounds:
    def __init__(self, radius, upper, cells, engine, work, progress=None):
        self.radius, self.upper, self.cells = radius, upper, cells
        self.engine, self.work = engine, work
        self.progress = progress
        self.width = (upper-radius)/cells
        self.endpoints = tuple(radius+j*self.width for j in range(cells+1))
        for endpoint in self.endpoints:
            _rational(endpoint, work.limits["max_coefficient_bits"], "partition endpoint", exact=True)
        self.cache, self.tail_moments = OrderedDict(), {}
        self.weighted_sums = OrderedDict()
        self.peak_cache_entries = self.peak_cache_terms = self.cache_terms = 0
        self.peak_weighted_sums = self.weighted_sum_hits = 0
        self.planned_batches = self.planned_term_visits = 0

    def close(self):
        for _, count in self.cache.values():
            self.work.release(count)
        self.cache.clear()
        self.weighted_sums.clear()
        self.cache_terms = 0

    def _plan(self, kind, envelope, hit, context):
        recurrence_visits = 0
        if hit:
            planned = 0
        elif kind == "panels":
            planned = self.cells * len(envelope)
        else:
            maximum = {}
            for beta, power in envelope:
                maximum[beta] = max(maximum.get(beta, 1), power)
            for beta, power in maximum.items():
                existing = len(self.tail_moments.get(beta, ()))
                recurrence_visits += max(0, max(2, power+1)-existing)
            planned = len(envelope)+recurrence_visits
        self.planned_batches += 1
        self.planned_term_visits += planned
        completed = self.work.counts["envelope_term_visits"]
        limit = self.work.limits["max_envelope_term_visits"]
        row = {"kind": kind, "context": context, "envelope_terms": len(envelope),
               "cache_hit": hit, "bounding_cells": self.cells if kind == "panels" else None,
               "Gaussian_recurrence_visits": recurrence_visits,
               "exact_upcoming_term_visits": planned,
               "completed_term_visits": completed, "remaining_term_visits": limit-completed,
               "term_visits_if_batch_completed": completed+planned,
               "batch_fits_remaining_term_cap": completed+planned <= limit,
               "cumulative_planned_term_visits": self.planned_term_visits,
               "global_schedule_plan_complete": False,
               "scope": "exact next compiled-envelope batch; not a claim that the full schedule fits"}
        if self.progress is not None:
            self.progress(row)
        return planned

    def _cached(self, kind, envelope, calculate, context):
        # This temporary tuple only references an already bounded exact map.
        # Retained cache-key terms are reserved before any bound evaluation.
        key = kind, tuple(sorted(envelope.items()))
        if key in self.cache:
            self.work.charge("cache_hits")
            self.cache.move_to_end(key)
            self._plan(kind, envelope, True, context)
            return self.cache[key][0]
        self.work.charge("cache_misses")
        planned = self._plan(kind, envelope, False, context)
        self.work.require("envelope_term_visits", planned)
        if len(self.cache) == 32:
            _, (_, count) = self.cache.popitem(last=False)
            self.cache_terms -= count
            self.work.release(count)
        self.work.claim(len(envelope))
        try:
            before = self.work.counts["envelope_term_visits"]
            value = calculate()
            if self.work.counts["envelope_term_visits"]-before != planned:
                raise AssertionError("Prospective envelope term-visit accounting mismatch")
        except Exception:
            self.work.release(len(envelope))
            raise
        self.cache[key] = value, len(envelope)
        self.cache_terms += len(envelope)
        self.peak_cache_entries = max(self.peak_cache_entries, len(self.cache))
        self.peak_cache_terms = max(self.peak_cache_terms, self.cache_terms)
        return value

    def panel_suprema(self, envelope, context=None):
        def calculate():
            output = []
            engine = self.engine
            for a, b in zip(self.endpoints, self.endpoints[1:]):
                total = Decimal(0)
                for (beta, power), coefficient in sorted(envelope.items()):
                    self.work.charge("envelope_term_visits")
                    endpoint = b if power > 0 else a
                    term = engine.multiply(engine.number(coefficient), engine.radial_power(endpoint, power))
                    total = engine.add(total, engine.multiply(term, engine.decay(beta, a)))
                output.append(total)
            return tuple(output)
        return self._cached("panels", envelope, calculate, context)

    def _gaussian_tail(self, beta, power):
        engine = self.engine
        if beta not in self.tail_moments:
            self.work.charge("envelope_term_visits", 2)
            base = engine.multiply(engine.decay(beta, self.upper), engine.number(1/(2*beta)))
            self.tail_moments[beta] = [engine.multiply(base, engine.radial_power(self.upper, -1)), base]
        rows = self.tail_moments[beta]
        if power < 0:
            return engine.multiply(engine.radial_power(self.upper, power), rows[0])
        while len(rows) <= power:
            self.work.charge("envelope_term_visits")
            n = len(rows)
            boundary = engine.multiply(engine.radial_power(self.upper, n-1), engine.decay(beta, self.upper))
            lower_moment = engine.multiply(engine.number(Fraction(n-1)), rows[n-2])
            rows.append(engine.multiply(engine.add(boundary, lower_moment), engine.number(1/(2*beta))))
        return rows[power]

    def tail(self, envelope, context=None):
        def calculate():
            total = Decimal(0)
            for (beta, power), coefficient in sorted(envelope.items()):
                self.work.charge("envelope_term_visits")
                total = self.engine.add(total, self.engine.multiply(self.engine.number(coefficient),
                                                                   self._gaussian_tail(beta, power)))
            return total
        return self._cached("tail", envelope, calculate, context)

    def remainder(self, suprema, panels, rule):
        engine = self.engine
        self.work.charge("exact_operations")
        h = (self.upper-self.radius)/panels
        key = suprema, min(panels, self.cells)
        if key in self.weighted_sums:
            self.weighted_sum_hits += 1
            self.weighted_sums.move_to_end(key)
            weighted = self.weighted_sums[key]
        elif not any(suprema):
            weighted = Decimal(0)
        elif panels >= self.cells:
            weighted = Decimal(0)
            width = engine.number(self.width)
            for bound in suprema:
                weighted = engine.add(weighted, engine.multiply(width, bound))
        else:
            stride, weighted = self.cells//panels, Decimal(0)
            for start in range(0, self.cells, stride):
                weighted = engine.add(weighted, max(suprema[start:start+stride]))
        if key not in self.weighted_sums:
            if len(self.weighted_sums) == 32:
                self.weighted_sums.popitem(last=False)
            self.weighted_sums[key] = weighted
            self.peak_weighted_sums = max(self.peak_weighted_sums, len(self.weighted_sums))
        if panels >= self.cells:
            if panels % self.cells:
                raise ValueError("Scheduled panels must align with bounding cells")
            factor = h**_RULE_ORDERS[rule]/_RULE_DENOMINATORS[rule]
        else:
            if self.cells % panels:
                raise ValueError("Bounding cells must align with scheduled panels")
            factor = h**(_RULE_ORDERS[rule]+1)/_RULE_DENOMINATORS[rule]
        factor = self.work.coefficient(factor)
        return engine.scale(weighted, factor)

    def statistics(self):
        return {"bounding_cells": self.cells, "maximum_cached_envelopes": 32,
                "cached_envelopes": len(self.cache), "peak_cached_envelopes": self.peak_cache_entries,
                "cached_envelope_terms": self.cache_terms, "peak_cached_envelope_terms": self.peak_cache_terms,
                "cached_radial_powers": len(self.engine.powers),
                "cached_exponentials": len(self.engine.exponentials),
                "Gaussian_tail_moments": sum(len(rows) for rows in self.tail_moments.values()),
                "planned_bound_batches": self.planned_batches,
                "cumulative_planned_term_visits": self.planned_term_visits,
                "global_schedule_plan_complete": False,
                "weighted_cell_sum_cache_hits": self.weighted_sum_hits,
                "peak_weighted_cell_sums": self.peak_weighted_sums,
                "maximum_cached_weighted_cell_sums": 32,
                "bound_arithmetic_reuse": "same cell-weighted sum reused for aligned finer panel counts"}


def _moment_settings(values, name, limits, positive):
    if not isinstance(values, Mapping):
        values = {key: values for key in _MOMENTS}
    if set(values) != set(_MOMENTS):
        raise ValueError(name + " mapping must declare exactly B,C,T,T1")
    result = {key: _rational(values[key], limits["max_coefficient_bits"], name) for key in _MOMENTS}
    if any(value < 0 or (positive and value == 0) for value in result.values()):
        raise ValueError(name + (" must be strictly positive" if positive else " must be nonnegative"))
    return result


def _mode_keys(view, limits):
    modes = _sequence(view.mode_keys, "mode_keys", limits["max_modes"])
    if len(set(modes)) != len(modes):
        raise ValueError("Family modes exceed max_modes or contain duplicates")
    for mode in modes:
        if not isinstance(mode, tuple) or len(mode) != 2:
            raise TypeError("Every mode must be an (ell,m) tuple")
        ell, m = mode
        _integer(ell, "ell", 0, limits["max_abs_power"])
        _integer(m, "m", -ell, ell)
    return modes


def _inheritance(view, mode, work):
    work.charge("inherited_metadata_requests")
    record = view.inherited_weighted_envelope(mode, 0, 0)
    if not isinstance(record, Mapping) or type(record.get("available")) is not bool:
        raise ValueError("Inherited availability record is incomplete")
    missing = _sequence(record.get("missing_error_ids", ()), "missing_error_ids",
                        work.limits["max_live_terms"], nonempty=False)
    for identifier in missing:
        work.charge("exact_operations")
        pieces = (identifier,) if isinstance(identifier, str) else identifier
        if not isinstance(pieces, tuple) or not 1 <= len(pieces) <= 8:
            raise ValueError("Invalid inherited missing_error_id")
        for piece in pieces:
            if isinstance(piece, str):
                if len(piece) > 256:
                    raise ValueError("Inherited error_id string exceeds256 characters")
            elif type(piece) is not int or abs(piece).bit_length() > 256:
                raise ValueError("Inherited error_id contains unsupported data")
    envelope = record.get("envelope")
    if record["available"]:
        if missing or envelope is None or not isinstance(envelope.terms, Mapping):
            raise ValueError("Available inherited record needs an envelope and no missing IDs")
        if len(envelope.terms) > work.limits["max_live_terms"]:
            raise ValueError("Inherited envelope exceeds max_live_terms")
        for (beta, power), coefficient in envelope.terms.items():
            work.charge("exact_operations")
            if work.coefficient(beta) <= 0 or work.coefficient(coefficient) < 0:
                raise ValueError("Inherited Gaussian envelope has invalid signs")
            work.power(power)
        count = len(envelope.terms)
    else:
        if envelope is not None:
            raise ValueError("Unavailable inherited envelope must be None")
        count = None
    return {"available": record["available"], "missing_error_ids": _json_copy(missing),
            "envelope_terms": count, "included_in_nominal_budget": False,
            "inherited_integrated_error_assessed": False, "core_FD_error_included": False}


def _choices(rows, rules, panel_counts):
    choices = []
    for rule in rules:
        for panels in panel_counts:
            count = 0
            for row in rows:
                candidates = [entry for entry in row["candidates"]
                              if entry["rule"] == rule and entry["panels"] == panels]
                if not candidates:
                    break
                best = min(candidates, key=lambda entry: Decimal(entry["total_budget"]["decimal"]))
                if best["status"] != "feasible":
                    break
                count += 1
            else:
                choices.append({"rule": rule, "panels": panels,
                                "predicted_nodes_per_family": panels if rule == "midpoint" else 2*panels+1,
                                "required_moments": count,
                                "mills_selection": "minimum recorded total per moment at this rule and panel count"})
    choices.sort(key=lambda row: (row["predicted_nodes_per_family"], row["rule"]))
    return choices


def assess_collected_feasibility(collection, *, radius, upper, absolute_tolerance,
                                relative_tolerance, arithmetic_reserves,
                                prior_moment_enclosures=None,
                                panel_counts=(16, 32, 64, 128, 256, 512, 1024, 2048, 4096),
                                bounding_panels=128, rules=("midpoint", "simpson"),
                                mills_orders=(0, 4, 8), precision=64, caps=None, progress=None):
    """Return prospective nominal budget feasibility, without evaluating sources.

    Tolerances/reserves are scalars or complete B/C/T/T1 mappings. Reserves
    must be strictly positive. A local FeasibilityCapError becomes a complete
    JSON 'unresolved' record; invalid inputs and external collection failures
    emit their partial evidence then re-raise. No tolerance is weakened.
    """
    work = bounds = engine = None
    result = {"status": "unresolved", "complete_coverage": False, "settings": {},
              "families": [], "moments": [], "partial_moment": None,
              "full_provider_acceptance_established": False, "accuracy_certified": False,
              "arithmetic_reserve_verified": False, "field_construction_performed": False,
              "source_point_evaluation_performed": False,
              "scope": "conditional nominal bound-budget feasibility; no inverse or field accuracy claim"}

    def emit(stage, **payload):
        if progress is not None:
            progress({"stage": stage, **_json_copy(payload)})

    def finish_work():
        if bounds is not None:
            bounds.close()
            result["bound_statistics"] = bounds.statistics()
        if work is not None:
            result["work"] = work.snapshot()
        statistics = getattr(collection, "statistics", None)
        if callable(statistics):
            try:
                result["collection_statistics"] = _json_copy(statistics())
            except Exception as exc:
                result["collection_statistics_error"] = type(exc).__name__ + ": " + str(exc)

    try:
        limits = _caps(caps)
        work = _Work(limits)
        _integer(precision, "precision", 32, 128)
        if prior_moment_enclosures is not None:
            raise ValueError("Initial feasibility supports prior_moment_enclosures=None only")
        bits = limits["max_coefficient_bits"]
        radius = _rational(radius, bits, "radius")
        upper = _rational(upper, bits, "upper")
        if radius <= 0 or upper <= radius:
            raise ValueError("Feasibility requires 0<radius<upper")
        anchor = _rational(collection.radius_exact, bits, "collection radius", exact=True)
        if radius != anchor:
            raise ValueError("Feasibility radius must equal the exact collection anchor")
        atol = _moment_settings(absolute_tolerance, "absolute_tolerance", limits, True)
        rtol = _moment_settings(relative_tolerance, "relative_tolerance", limits, False)
        reserves = _moment_settings(arithmetic_reserves, "arithmetic_reserves", limits, True)
        panel_counts = _sequence(panel_counts, "panel_counts", 13)
        rules = _sequence(rules, "rules", 2)
        mills_orders = _sequence(mills_orders, "mills_orders", 17)
        if not panel_counts or len(panel_counts) > 13 or len(set(panel_counts)) != len(panel_counts):
            raise ValueError("Need1..13 distinct panel counts")
        for count in panel_counts:
            _integer(count, "panels", 1, limits["max_panels"])
            if count & (count-1):
                raise ValueError("Scheduled panel counts must be powers of two")
        panel_counts = tuple(sorted(panel_counts))
        _integer(bounding_panels, "bounding_panels", 1, limits["max_bounding_panels"])
        if bounding_panels & (bounding_panels-1):
            raise ValueError("bounding_panels must be a power of two")
        if not rules or len(rules) > 2 or len(set(rules)) != len(rules) or set(rules)-set(_RULE_ORDERS):
            raise ValueError("Rules must select midpoint and/or simpson without duplicates")
        if not mills_orders or len(mills_orders) > 17 or len(set(mills_orders)) != len(mills_orders):
            raise ValueError("Need1..17 distinct Mills retained-term counts")
        for retained in mills_orders:
            _integer(retained, "Mills retained terms", 0, limits["max_mills_order"])
        mills_orders = tuple(sorted(mills_orders))
        family_names = _sequence(collection.family_names, "family_names", 4)
        if not family_names or len(family_names) > 4 or len(set(family_names)) != len(family_names):
            raise ValueError("Need1..4 distinct complete collection families")
        if any(not isinstance(name, str) or not name or len(name) > 128 for name in family_names):
            raise ValueError("Invalid family name")
        views, modes, total_modes = {}, {}, 0
        for name in family_names:
            view = collection.family(name)
            if _rational(view.radius_exact, bits, "family radius", exact=True) != radius:
                raise ValueError("Family exact anchor mismatch")
            views[name], modes[name] = view, _mode_keys(view, limits)
            total_modes += len(modes[name])
        if total_modes > limits["max_modes"]:
            raise ValueError("Total family modes exceed max_modes")
        result["settings"] = {
            "radius_exact": _exact_record(radius), "upper_exact": _exact_record(upper),
            "absolute_tolerance": {k: _exact_record(v) for k, v in atol.items()},
            "relative_tolerance": {k: _exact_record(v) for k, v in rtol.items()},
            "arithmetic_reserves": {k: _exact_record(v) for k, v in reserves.items()},
            "gate": "remainder+tail+prospective_arithmetic_reserve <= absolute_tolerance",
            "relative_tolerance_used_to_increase_allowance": False,
            "arithmetic_reserve_is_a_prospective_obligation": True,
            "prior_moment_enclosures_used": False, "precision": precision,
            "panel_counts": list(panel_counts), "bounding_panels": bounding_panels,
            "rules": list(rules), "mills_retained_terms": list(mills_orders),
            "caps": limits, "family_names": list(family_names), "total_modes": total_modes,
            "required_moment_records": 4*total_modes,
            "moment_units": "B,C,T,T1 of f_l=r^l F_l(r^2), unnormalized real H_lm(n); no inverse alpha",
            "nominal_coefficients_replaced": False,
            "Gaussian_rates": ["1/2", "3/2"],
            "Mills_remainder_sign_convention": "(-1)^retained_terms",
        }
        engine = _Upper(precision, work)
        def planned_envelope(row):
            result["last_envelope_plan"] = row
            emit("collected_feasibility_envelope_planned", envelope_plan=row)

        bounds = _Bounds(radius, upper, bounding_panels, engine, work, progress=planned_envelope)
        atol_lower = {name: engine.number(value, lower=True) for name, value in atol.items()}
        reserve_upper = {name: engine.number(value) for name, value in reserves.items()}
        emit("collected_feasibility_started", settings=result["settings"])
        for name in family_names:
            family = {"name": name, "mode_keys": [list(mode) for mode in modes[name]],
                      "inherited_coefficient_metadata": [], "complete_coverage": False}
            result["families"].append(family)
            family_rows = []
            for mode in modes[name]:
                inherited = _inheritance(views[name], mode, work)
                family["inherited_coefficient_metadata"].append({"mode": list(mode), **inherited})
                weights = (1, 3, 2*mode[0]+2, 2*mode[0]+4)
                for moment, weight in zip(_MOMENTS, weights):
                    row = {"family": name, "mode": list(mode), "moment": moment,
                           "radial_weight": weight, "candidates": [], "variants": [],
                           "inherited_coefficients_in_nominal_budget": False}
                    result["partial_moment"] = row
                    tails, tail_metadata = {}, {}
                    work.charge("derivative_requests")
                    original = views[name].weighted_derivative(mode, weight, 0)
                    with _parts(original, work) as parts:
                        row["weighted_integrand_fingerprint"] = _fingerprint(parts)
                        for retained in mills_orders:
                            with _mills_envelope(parts, retained, work) as (envelope, metadata):
                                tails[retained] = bounds.tail(envelope, {
                                    "family": name, "mode": list(mode), "moment": moment,
                                    "weighted_derivative_order": 0, "mills_retained_terms": retained})
                                tail_metadata[retained] = {**metadata, "envelope_terms": len(envelope)}
                    for rule in rules:
                        order = _RULE_ORDERS[rule]
                        work.charge("derivative_requests")
                        derivative = views[name].weighted_derivative(mode, weight, order)
                        with _parts(derivative, work) as parts:
                            derivative_fingerprint = _fingerprint(parts)
                            for retained in mills_orders:
                                with _mills_envelope(parts, retained, work) as (envelope, metadata):
                                    suprema = bounds.panel_suprema(envelope, {
                                        "family": name, "mode": list(mode), "moment": moment,
                                        "rule": rule, "weighted_derivative_order": order,
                                        "mills_retained_terms": retained})
                                    row["variants"].append({"rule": rule, "derivative_order": order,
                                        "weighted_derivative_fingerprint": derivative_fingerprint,
                                        "Mills": metadata, "derivative_envelope_terms": len(envelope),
                                        "tail_Mills": tail_metadata[retained],
                                        "maximum_cell_derivative_bound": engine.display(max(suprema, default=Decimal(0))),
                                        "tail_bound": engine.display(tails[retained])})
                                    for panels in panel_counts:
                                        remainder = bounds.remainder(suprema, panels, rule)
                                        total = engine.add(engine.add(remainder, tails[retained]), reserve_upper[moment])
                                        work.charge("candidate_budgets")
                                        row["candidates"].append({"rule": rule, "panels": panels,
                                            "mills_retained_terms": retained,
                                            "remainder_bound": engine.display(remainder),
                                            "tail_bound": engine.display(tails[retained]),
                                            "arithmetic_reserve": engine.display(reserve_upper[moment]),
                                            "total_budget": engine.display(total),
                                            "allowance_lower_decimal": str(atol_lower[moment]),
                                            "status": "feasible" if total <= atol_lower[moment] else "unresolved"})
                    row["status"] = "feasible" if any(x["status"] == "feasible" for x in row["candidates"]) else "unresolved"
                    result["moments"].append(row)
                    family_rows.append(row)
                    result["partial_moment"] = None
                    work.charge("completed_moments")
                    emit("collected_feasibility_moment_completed", moment_result=row, work=work.snapshot())
            family["complete_coverage"] = True
            family["feasible_common_schedules"] = _choices(family_rows, rules, panel_counts)
            family["status"] = "feasible" if family["feasible_common_schedules"] else "unresolved"
            emit("collected_feasibility_family_completed", family_result=family, work=work.snapshot())
        result["complete_coverage"] = True
        result["feasible_common_schedules"] = _choices(result["moments"], rules, panel_counts)
        result["selected_schedule"] = (result["feasible_common_schedules"][0]
                                       if result["feasible_common_schedules"] else None)
        result["status"] = "feasible" if result["selected_schedule"] is not None else "unresolved"
        result["reason"] = ("nominal_budget_fits_with_unverified_positive_arithmetic_reserves"
                            if result["status"] == "feasible" else "no_declared_schedule_proved_sufficient")
        finish_work()
        emit("collected_feasibility_completed", feasibility_result=result)
        return _json_copy(result)
    except Exception as exc:
        result["status"], result["complete_coverage"] = "unresolved", False
        bounded = isinstance(exc, FeasibilityCapError) or getattr(exc, "bounded_resource_failure", False) is True
        result["reason"] = "declared_work_cap" if bounded else "input_or_external_failure"
        result["failure"] = {"exception": type(exc).__name__, "message": str(exc)}
        if bounded:
            result["failure"]["owner"] = "feasibility" if isinstance(exc, FeasibilityCapError) else "collection"
            result["failure"]["bounded_resource_failure"] = True
            result["failure"]["resource_metadata"] = {
                key: getattr(exc, key, None) for key in ("phase", "resource", "count", "limit")}
        finish_work()
        try:
            emit("collected_feasibility_stopped", failure_result=result)
        except Exception:
            pass  # Preserve the original exception and already-retained local rows.
        if bounded:
            return _json_copy(result)
        raise
