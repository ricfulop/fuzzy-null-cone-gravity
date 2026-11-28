"""Bounded exterior corrections for computed, localized harmonic sources.

No construction or evaluation runs on import. This module performs no FD
solve and imports no production Green, HEAT, Fourier, pairing or tail backend.

GaussianEnvelope.terms[(beta, power)] = c >= 0 bounds a REGULAR source jet
F^(j)(s) by sum c*r**power*exp(-beta*r*r), on r>=radius_exact. Rates are
positive exact rationals; float coefficients explicitly mean their exact
binary64 values. Envelopes are declarations, not inferred from samples.

LocalizedExteriorTail(radius, mode_keys, source_regular_jets, envelopes, *,
    absolute_tolerance, relative_tolerance, coefficient_error_envelopes=None,
    source_provenance=None, progress=None, ...)
uses f_l(r)=r**l F_l(r*r), multiplying unnormalized real H_lm(n).
The batched callback receives (exact_Fraction_radius, order=2) and returns
{mode: {'values': (F,Fs,Fss), 'absolute_errors': (e0,e1,e2)}} for EVERY mode.
Those finite binary64 errors must cover evaluation at that EXACT radius.
envelopes[mode] contains three GaussianEnvelope instances. Optional separate
coefficient_error_envelopes bound inherited first-field coefficient errors;
they are NEVER mixed into nominal midpoint/arithmetic error estimates.

Four moments B,C,T,T1 have radial weights 1-l,3-l,l+2,l+4. Composite
midpoint values include h^3*sup(abs(g''))/24, weighted callback errors,
directed Decimal arithmetic, and an explicit positive Gaussian tail bound.
No quadrature refinement delta is called a bound. Required tolerances apply
in each moment's own units. Unmet accuracy or work caps raise.

Existing scalar-wrapper protocol is supported through regular order3, with
one derivative-of-response-remainder provider. That provider supplies B_h,
T_h by Fubini from the FOUR parent moments; it performs no nested inverse
quadrature. Its deeper derivative and C_h/T1_h are deliberately unsupported.
Matched core coefficients are supplied by the external FD wrapper, never
replaced here with all-space source moments. Core FD diagnostics stay separate.
"""

from collections import OrderedDict
from collections.abc import Mapping
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
from math import isfinite, nextafter, inf
from types import MappingProxyType
import json

from solid_harmonic_reference import solid_harmonic, fischer_project


MOMENT_NAMES = ("B", "C", "T", "T1")


def _integer(value, name, minimum=0, maximum=None):
    if type(value) is not int or value < minimum or (maximum is not None and value > maximum):
        raise ValueError(name+" is outside its declared integer range")
    return value


def _rational(value, name="coefficient"):
    if isinstance(value, bool):
        raise TypeError(name+" must be an exact rational or explicit finite float")
    if isinstance(value, (int, F)):
        result = F(value)
    elif isinstance(value, float) and isfinite(value):
        result = F.from_float(value)
    else:
        raise TypeError(name+" must be an exact rational or explicit finite float")
    if max(abs(result.numerator).bit_length(), result.denominator.bit_length()) > 16384:
        raise ValueError(name+" exceeds the rational bit-length cap")
    return result


def _radius(value, positive=False):
    result = _rational(value, "radius")
    if result < 0 or (positive and result == 0):
        raise ValueError("radius is outside its nonnegative/positive domain")
    try:
        display = float(result)
    except OverflowError as exc:
        raise ValueError("radius is outside binary64 range") from exc
    if not isfinite(display) or (result and display == 0):
        raise ValueError("nonzero radius must have a finite nonzero binary64 display")
    return result


def _mode(mode):
    if not isinstance(mode, tuple) or len(mode) != 2:
        raise TypeError("mode must be an (ell,m) tuple")
    ell, m = mode
    _integer(ell, "ell", maximum=16)
    if type(m) is not int or abs(m) > ell:
        raise ValueError("m must lie in -ell..ell")
    return mode


def _finite(value, name, nonnegative=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(name+" must be a finite binary64 value")
    result = float(value)
    if not isfinite(result) or (nonnegative and result < 0):
        raise ValueError(name+" must be finite"+(" and nonnegative" if nonnegative else ""))
    return result


def _put(out, key, value):
    value = out.get(key, F(0))+value
    if value:
        out[key] = value
    else:
        out.pop(key, None)


def _json_copy(value):
    return json.loads(json.dumps(value, allow_nan=False))


class _Interval:
    __slots__ = ("lo", "hi", "engine")

    def __init__(self, lo, hi, engine):
        if not lo.is_finite() or not hi.is_finite() or lo > hi:
            raise ArithmeticError("Invalid finite Decimal interval")
        self.lo, self.hi, self.engine = lo, hi, engine

    def __neg__(self):
        return _Interval(self.hi.copy_negate(), self.lo.copy_negate(), self.engine)

    def __add__(self, other):
        other = self.engine.number(other)
        return self.engine.bounds(lambda: self.lo+other.lo, lambda: self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+-self.engine.number(other)

    def __rsub__(self, other):
        return self.engine.number(other)+-self

    def __mul__(self, other):
        other = self.engine.number(other)
        return self.engine.bounds(lambda: min(a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)),
                                  lambda: max(a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.engine.number(other)
        if other.lo <= 0 <= other.hi:
            raise ArithmeticError("Interval division crosses zero")
        return self.engine.bounds(lambda: min(a/b for a in (self.lo, self.hi) for b in (other.lo, other.hi)),
                                  lambda: max(a/b for a in (self.lo, self.hi) for b in (other.lo, other.hi)))

    def __rtruediv__(self, other):
        return self.engine.number(other)/self

    def __pow__(self, power):
        if type(power) is not int or abs(power) > 512:
            raise ValueError("Integer interval power exceeds512")
        if power < 0:
            return self.engine.number(1)/(self**(-power))
        result, base, count = self.engine.number(1), self, power
        while count:
            if count % 2:
                result = result*base
            count //= 2
            if count:
                base = base*base
        return result

    def exp(self):
        with localcontext() as context:
            context.prec, context.rounding = self.engine.precision, ROUND_HALF_EVEN
            return _Interval(max(D(0), self.lo.exp().next_minus()), self.hi.exp().next_plus(), self.engine)


class _Arithmetic:
    def __init__(self, precision):
        self.precision = _integer(precision, "precision", 32, 128)
        self.underflows = 0

    def bounds(self, lower, upper):
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_FLOOR
            lo = lower()
            context.rounding = ROUND_CEILING
            hi = upper()
        return _Interval(lo, hi, self)

    def number(self, value):
        if isinstance(value, _Interval):
            if value.engine is not self:
                raise TypeError("Cannot mix interval engines")
            return value
        if isinstance(value, D):
            if not value.is_finite():
                raise ArithmeticError("Nonfinite Decimal input")
            return _Interval(value, value, self)
        value = _rational(value)
        return self.bounds(lambda: D(value.numerator)/D(value.denominator),
                           lambda: D(value.numerator)/D(value.denominator))

    def symmetric(self, radius):
        radius = self.number(radius)
        if radius.lo < 0:
            raise ArithmeticError("A symmetric error radius must be nonnegative")
        return _Interval(radius.hi.copy_negate(), radius.hi, self)

    def midpoint(self, interval):
        with localcontext() as context:
            context.prec = self.precision
            return (interval.lo+interval.hi)/2

    def value(self, interval):
        midpoint = self.midpoint(interval)
        value = float(midpoint)
        if not isfinite(value):
            raise ArithmeticError("Central value is outside finite binary64 range")
        if value == 0 and midpoint != 0:
            self.underflows += 1
        return value

    def upper(self, value):
        if not value.is_finite() or value < 0:
            raise ArithmeticError("An upper bound must be finite and nonnegative")
        result = float(value)
        if not isfinite(result):
            raise ArithmeticError("Upper bound exceeds binary64 range")
        if D.from_float(result) < value:
            result = nextafter(result, inf)
        if not isfinite(result):
            raise ArithmeticError("Upward-rounded bound exceeds binary64 range")
        return result

    def error_decimal(self, interval, center):
        center = D.from_float(center)
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_CEILING
            return max(center-interval.lo, interval.hi-center, D(0))

    def record(self, interval, center=None):
        center = self.value(interval) if center is None else center
        error = self.error_decimal(interval, center)
        return {"value": center, "lower_decimal": str(interval.lo), "upper_decimal": str(interval.hi),
                "absolute_error_bound": self.upper(error), "absolute_error_decimal": str(error)}


class GaussianEnvelope:
    """Immutable positive Gaussian-Laurent bound; no evaluation at construction."""
    __slots__ = ("terms", "key")

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("GaussianEnvelope is immutable")
        object.__setattr__(self, name, value)

    def __init__(self, terms):
        if not isinstance(terms, Mapping) or len(terms) > 100_000:
            raise ValueError("Envelope requires a mapping with at most100000 entries")
        result = {}
        for key, coefficient in terms.items():
            if not isinstance(key, tuple) or len(key) != 2:
                raise TypeError("Envelope key must be (beta, radial_power)")
            beta, power = key
            if isinstance(beta, bool) or not isinstance(beta, (int, F)):
                raise TypeError("Gaussian rates must be exact rationals")
            beta = _rational(beta, "Gaussian rate")
            if beta <= 0:
                raise ValueError("Gaussian rate must be positive")
            if type(power) is not int or abs(power) > 256:
                raise ValueError("Envelope radial powers must be integers in-256..256")
            coefficient = _rational(coefficient)
            if coefficient < 0:
                raise ValueError("Envelope coefficients must be nonnegative")
            _put(result, (beta, power), coefficient)
        self.key = tuple(sorted(result.items()))
        self.terms = MappingProxyType(dict(self.key))

    def scale(self, factor):
        factor = _rational(factor)
        if factor < 0:
            raise ValueError("Envelope scale must be nonnegative")
        return GaussianEnvelope({key: factor*c for key, c in self.key})

    def shift(self, power):
        if type(power) is not int:
            raise TypeError("Envelope shift must be an integer")
        return GaussianEnvelope({(beta, exponent+power): c for (beta, exponent), c in self.key})

    def add(self, other):
        if not isinstance(other, GaussianEnvelope):
            raise TypeError("Can add only GaussianEnvelope")
        result = dict(self.terms)
        for key, coefficient in other.key:
            _put(result, key, coefficient)
        return GaussianEnvelope(result)

    def to_json(self):
        return [{"beta": str(beta), "radial_power": power, "coefficient": str(c)}
                for (beta, power), c in self.key]


class _Work:
    def __init__(self, limits):
        self.limits = limits
        self.counts = {name: 0 for name in ("evaluation_points", "envelope_work", "angular_products")}
        self.stored_envelope_terms = self.peak_channels = self.quadrature_nodes = 0
        self.envelopes = set()

    def charge(self, name, count=1):
        if self.counts[name]+count > self.limits["max_"+name]:
            raise ValueError("Localized exterior exceeds max_"+name)
        self.counts[name] += count

    def register(self, envelope):
        if envelope.key not in self.envelopes:
            if self.stored_envelope_terms+len(envelope.key) > self.limits["max_envelope_terms"]:
                raise ValueError("Localized exterior exceeds max_envelope_terms")
            self.envelopes.add(envelope.key)
            self.stored_envelope_terms += len(envelope.key)
        return envelope

    def snapshot(self):
        return {**self.counts, "stored_envelope_terms": self.stored_envelope_terms,
                "quadrature_nodes": self.quadrature_nodes, "peak_channels": self.peak_channels,
                "limits": dict(self.limits)}


def _combine_envelopes(parts, work):
    terms = {}
    for envelope, shift, factor in parts:
        factor = _rational(factor)
        if factor < 0:
            raise ValueError("Positive envelope combination has a negative factor")
        work.charge("envelope_work", len(envelope.key))
        for (beta, exponent), coefficient in envelope.key:
            _put(terms, (beta, exponent+shift), factor*coefficient)
    return work.register(GaussianEnvelope(terms))


def _tail_envelope(envelope, power, work):
    """Positive upper envelope for int_r^infinity t**power*E(t)dt.

    U0<=e/(2 beta r), U1=e/(2 beta), and the positive recurrence for
    higher integer moments. Negative powers use U_n<=r**n U0. Valid
    at EVERY positive r; beta is never weakened or changed.
    """
    terms = {}
    for (beta, exponent), coefficient in envelope.key:
        n = exponent+power
        if abs(n) > 512:
            raise ValueError("Gaussian tail moment power exceeds512")
        factor = coefficient
        while n >= 2:
            work.charge("envelope_work")
            _put(terms, (beta, n-1), factor/(2*beta))
            factor *= F(n-1)/(2*beta)
            n -= 2
        work.charge("envelope_work")
        _put(terms, (beta, n-1), factor/(2*beta))
    return work.register(GaussianEnvelope(terms))


def _evaluate_envelope(envelope, radius, engine, work, upper_radius=None):
    """Point upper bound, or panel supremum using separated positive factors."""
    work.charge("envelope_work", len(envelope.key))
    radius = _radius(radius, True)
    upper_radius = radius if upper_radius is None else _radius(upper_radius, True)
    if upper_radius < radius:
        raise ValueError("Envelope interval endpoints are reversed")
    total = engine.number(0)
    exponentials = {}
    for (beta, power), coefficient in envelope.key:
        if beta not in exponentials:
            exponentials[beta] = engine.number(-beta*radius*radius).exp()
        endpoint = upper_radius if power > 0 else radius
        total = total+coefficient*(engine.number(endpoint)**power)*exponentials[beta]
    return total


def _regular_response(engine, ell, radius, alpha, A, B, source_jets, order):
    s, power = engine.number(radius*radius), engine.number(radius)**(-2*ell-1)
    lam = F(2*ell+1, 2)
    rows = [alpha*(power*A+B)/F(2*ell+1)]
    if order >= 1:
        rows.append(-alpha*power*A/(2*s))
    if order >= 2:
        rows.append(alpha*(lam+1)*power*A/(2*s*s)-alpha*source_jets[0]/(4*s))
    if order >= 3:
        rows.append(-alpha*(lam+1)*(lam+2)*power*A/(2*s**3)
                    +alpha*(lam+2)*source_jets[0]/(4*s*s)-alpha*source_jets[1]/(4*s))
    return tuple(rows)


class _Provider:
    """Common existing-wrapper protocol; central and inherited errors separate."""
    def _run(self, method, action):
        try:
            return action()
        except Exception as exc:
            self.root._failure(method, exc)
            raise

    def _args(self, ell, m, radius, alpha=1, order=3):
        mode = _mode((ell, m))
        _integer(order, "regular derivative order", maximum=3)
        radius, alpha = _radius(radius), _rational(alpha, "alpha")
        if alpha <= 0:
            raise ValueError("Inverse alpha must be positive")
        return mode, radius, alpha

    def _boundary(self, mode):
        return self._data(mode, self.radius_exact)

    def _response(self, mode, radius, alpha, order, side=None, remainder=False):
        if side not in (None, "left", "right"):
            raise ValueError("side must be None, left, or right")
        if remainder and radius < self.radius_exact:
            raise ValueError("Subtracted response remainder is exterior-only")
        if not remainder and radius == self.radius_exact and order and side is None:
            raise ValueError("Response derivatives at the exact anchor require side")
        engine = self.engine
        if not remainder and (radius < self.radius_exact or (radius == self.radius_exact and side != "right")):
            return (alpha*self._boundary(mode)["B"]/(2*mode[0]+1),)+(engine.number(0),)*order
        data = self._data(mode, radius)
        if remainder:
            A = -data["T"]
        elif radius == self.radius_exact:
            A = engine.number(0)
        else:
            A = self._boundary(mode)["T"]-data["T"]
        return _regular_response(engine, mode[0], radius, alpha, A, data["B"], data["F"], order)

    def outside_response_regular_jet(self, ell, m, r, alpha, order=3, side=None):
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            return tuple(self.engine.value(row) for row in self._response(mode, radius, scale, order, side))
        return self._run("outside_response_regular_jet", action)

    def response_error_bounds(self, ell, m, r, alpha, order=3, side=None):
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            return tuple(self.engine.record(row)["absolute_error_bound"]
                         for row in self._response(mode, radius, scale, order, side))
        return self._run("response_error_bounds", action)

    def response_enclosures(self, ell, m, r, alpha, order=3, side=None):
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            return {"mode": list(mode), "radius_exact": str(radius), "alpha": str(scale), "side": side,
                    "regular_s_jets": [self.engine.record(row) for row in self._response(mode, radius, scale, order, side)],
                    "inherited_coefficient_and_core_fd_errors_included": False}
        return self._run("response_enclosures", action)

    def remainder_response_regular_jet(self, ell, m, r, alpha, order=3):
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            return tuple(self.engine.value(row) for row in self._response(mode, radius, scale, order, remainder=True))
        return self._run("remainder_response_regular_jet", action)

    def remainder_response_error_bounds(self, ell, m, r, alpha, order=3):
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            return tuple(self.engine.record(row)["absolute_error_bound"]
                         for row in self._response(mode, radius, scale, order, remainder=True))
        return self._run("remainder_response_error_bounds", action)

    def remainder_response_absolute_bounds(self, ell, m, r, alpha, order=3):
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            return tuple(self.engine.upper(max(row.lo.copy_abs(), row.hi.copy_abs()))
                         for row in self._response(mode, radius, scale, order, remainder=True))
        return self._run("remainder_response_absolute_bounds", action)

    def origin_shift(self, ell, m, alpha):
        return self.outside_response_regular_jet(ell, m, 0, alpha, order=0)[0]

    def origin_shift_error_bound(self, ell, m, alpha):
        return self.response_error_bounds(ell, m, 0, alpha, order=0)[0]

    def algebraic_response_terms(self, ell, m, alpha):
        def action():
            mode, _, scale = self._args(ell, m, self.radius_exact, alpha, 0)
            interval = scale*self._boundary(mode)["T"]/(2*ell+1)
            if interval.lo == interval.hi == 0:
                return {}
            return {(ell+1, 0): self.engine.value(interval)}
        return self._run("algebraic_response_terms", action)

    def algebraic_response_error_bounds(self, ell, m, alpha):
        def action():
            mode, _, scale = self._args(ell, m, self.radius_exact, alpha, 0)
            interval = scale*self._boundary(mode)["T"]/(2*ell+1)
            return {(ell+1, 0): self.engine.record(interval)["absolute_error_bound"]}
        return self._run("algebraic_response_error_bounds", action)

    def source_regular_jet(self, ell, m, r, order=1):
        def action():
            mode, radius, _ = self._args(ell, m, r, order=order)
            if order > 2 or radius < self.radius_exact:
                raise ValueError("Source jets require r>=R and order<=2")
            return tuple(self.engine.value(row) for row in self._source(mode, radius)[:order+1])
        return self._run("source_regular_jet", action)

    def source_error_bounds(self, ell, m, r, order=1):
        def action():
            mode, radius, _ = self._args(ell, m, r, order=order)
            if order > 2 or radius < self.radius_exact:
                raise ValueError("Source jets require r>=R and order<=2")
            return tuple(self.engine.record(row)["absolute_error_bound"] for row in self._source(mode, radius)[:order+1])
        return self._run("source_error_bounds", action)

    def weighted_outer_bounds(self):
        return self._run("weighted_outer_bounds", lambda: {
            mode: self.engine.upper(self._absolute_moments(mode, self.radius_exact)["B"].hi)
            for mode in self.mode_keys})

    def envelope_records(self, inherited=False):
        """Exact serializable declarations, separate from sampled validation."""
        def action():
            envelopes = self.coefficient_envelopes if inherited else self.envelopes
            if envelopes is None:
                return {"available": False, "inherited": inherited, "missing_does_not_mean_zero": True}
            return {"available": True, "inherited": inherited, "radius_exact": str(self.radius_exact),
                    "meaning": "absolute regular s-derivative bounds, orders0..2, r>=anchor",
                    "modes": [{"mode": list(mode), "jets": [envelope.to_json() for envelope in rows]}
                              for mode, rows in envelopes.items()]}
        return self._run("envelope_records", action)

    def coefficient_error_records(self, ell, m, r, alpha=1, order=3, side=None):
        """Inherited exterior coefficient error only; no midpoint or core FD error."""
        def action():
            mode, radius, scale = self._args(ell, m, r, alpha, order)
            if self.coefficient_envelopes is None:
                return {"available": False, "meaning": "No inherited coefficient-error envelope was supplied; not zero"}
            if side not in (None, "left", "right"):
                raise ValueError("side must be None, left, or right")
            if radius == self.radius_exact and order and side is None:
                raise ValueError("Response derivatives at the exact anchor require side")
            boundary = self._absolute_moments(mode, self.radius_exact, inherited=True)
            if radius < self.radius_exact or (radius == self.radius_exact and side != "right"):
                jets = (scale*boundary["B"]/(2*ell+1),)+(self.engine.number(0),)*order
                source_bounds, moments = None, boundary
            else:
                moments = self._absolute_moments(mode, radius, inherited=True)
                source_bounds = self._envelope_source(mode, radius, inherited=True)
                A = self.engine.number(0) if radius == self.radius_exact else self.engine.symmetric(boundary["T"].hi)
                jets = _regular_response(self.engine, ell, radius, scale, A,
                    self.engine.symmetric(moments["B"].hi),
                    tuple(self.engine.symmetric(row.hi) for row in source_bounds), order)
            return {"available": True, "mode": list(mode), "radius_exact": str(radius),
                    "response_absolute_bounds": [self.engine.upper(max(row.lo.copy_abs(), row.hi.copy_abs())) for row in jets],
                    "moment_absolute_bounds": {name: self.engine.upper(row.hi) for name, row in moments.items()},
                    "source_regular_absolute_bounds": None if source_bounds is None else [self.engine.upper(row.hi) for row in source_bounds],
                    "nominal_quadrature_error_included": False, "core_fd_error_included": False}
        return self._run("coefficient_error_records", action)

    def _envelope_source(self, mode, radius, inherited=False):
        envelopes = self.coefficient_envelopes if inherited else self.envelopes
        if envelopes is None:
            raise ValueError("Inherited coefficient error was not supplied")
        return tuple(_evaluate_envelope(env, radius, self.engine, self.work)
                     for env in envelopes.get(mode, (self.root.zero_envelope,)*3))

    def _absolute_moments(self, mode, radius, inherited=False):
        envelopes = self.coefficient_envelopes if inherited else self.envelopes
        if envelopes is None:
            raise ValueError("Inherited coefficient error was not supplied")
        envelope = envelopes.get(mode, (self.root.zero_envelope,)*3)[0]
        return {name: _evaluate_envelope(self.root._tail(envelope, power), radius, self.engine, self.work)
                for name, power in zip(MOMENT_NAMES, (1, 3, 2*mode[0]+2, 2*mode[0]+4))}


class LocalizedExteriorTail(_Provider):
    """Numerically integrated exterior of a declared computed scalar source."""
    def __init__(self, radius, mode_keys, source_regular_jets, envelopes, *,
                 absolute_tolerance, relative_tolerance, coefficient_error_envelopes=None,
                 source_provenance=None, progress=None, precision=64,
                 initial_panels=16, max_panels=4096, max_tail_steps=64,
                 max_evaluation_points=100_000, max_cached_radii=32,
                 max_envelope_terms=10_000, max_envelope_work=2_000_000,
                 max_angular_products=1_000_000, max_channels=10_000):
        self.radius_exact = _radius(radius, True)
        self.radius = float(self.radius_exact)
        self.mode_keys = tuple(sorted(_mode(mode) for mode in mode_keys))
        if not self.mode_keys or len(set(self.mode_keys)) != len(self.mode_keys):
            raise ValueError("mode_keys must be nonempty and unique")
        if not callable(source_regular_jets) or (progress is not None and not callable(progress)):
            raise TypeError("Source callback and optional progress must be callable")
        self.callback, self.progress = source_regular_jets, progress
        self.source_provenance = _json_copy(source_provenance or {})
        self.engine = _Arithmetic(precision)
        limits = {"initial_panels": initial_panels, "max_panels": max_panels,
                  "max_tail_steps": max_tail_steps, "max_evaluation_points": max_evaluation_points,
                  "max_cached_radii": max_cached_radii, "max_envelope_terms": max_envelope_terms,
                  "max_envelope_work": max_envelope_work, "max_angular_products": max_angular_products,
                  "max_channels": max_channels}
        for name, value in limits.items():
            _integer(value, name, 1)
        if initial_panels > max_panels:
            raise ValueError("initial_panels exceeds max_panels")
        self.work, self.root = _Work(limits), self
        self.zero_envelope = GaussianEnvelope({})
        self.envelopes = self._validate_envelopes(envelopes)
        self.coefficient_envelopes = (None if coefficient_error_envelopes is None
                                      else self._validate_envelopes(coefficient_error_envelopes))
        self.atol = self._tolerances(absolute_tolerance, positive=True)
        self.rtol = self._tolerances(relative_tolerance, positive=False)
        self._samples, self._moments = OrderedDict(), OrderedDict()
        self._tails, self._second = {}, {}
        self._completed, self._failed = [], []

    def _validate_envelopes(self, envelopes):
        if not isinstance(envelopes, Mapping) or set(envelopes) != set(self.mode_keys):
            raise ValueError("Envelope keys must equal complete declared mode_keys")
        result = {}
        for mode, rows in envelopes.items():
            rows = tuple(rows)
            if len(rows) != 3 or any(not isinstance(row, GaussianEnvelope) for row in rows):
                raise ValueError("Each mode needs GaussianEnvelope for F,Fs,Fss")
            result[mode] = tuple(self.work.register(row) for row in rows)
        return MappingProxyType(result)

    def _tolerances(self, values, positive):
        if not isinstance(values, Mapping):
            values = {name: values for name in MOMENT_NAMES}
        if set(values) != set(MOMENT_NAMES):
            raise ValueError("Tolerance mapping must declare B,C,T,T1")
        result = {}
        for name, value in values.items():
            if isinstance(value, str):
                value = D(value)
            if isinstance(value, D):
                if not value.is_finite():
                    raise ValueError("Tolerance must be finite")
                if value == 0:
                    value = F(0)
                else:
                    # Decimal('1e-1000000000') is cheap to parse but is NOT
                    # cheap to turn into a Fraction. Bound before conversion.
                    digits = value.as_tuple()
                    if len(digits.digits) > 4096 or abs(digits.exponent) > 4096:
                        raise ValueError("Tolerance Decimal digits/exponent exceeds4096")
                    value = _rational(F(value), "tolerance")
            else:
                value = _rational(value, "tolerance")
            if value < 0 or (positive and value == 0):
                raise ValueError("Absolute tolerance must be positive; relative tolerance nonnegative")
            result[name] = value
        return MappingProxyType(result)

    def _emit(self, stage, **payload):
        if self.progress is not None:
            self.progress({"stage": stage, **_json_copy(payload)})

    def _failure(self, method, exc):
        row = {"method": method, "exception": type(exc).__name__, "message": str(exc),
               "completed_moment_queries": list(self._completed), "work": self.statistics()}
        self._failed.append(row)
        try:
            self._emit("localized_exterior_failure", failure_result=row)
        except Exception:
            pass  # Preserve the original failure, even if a driver ceiling also rejects progress.

    def _tail(self, envelope, power):
        key = envelope.key, power
        if key not in self._tails:
            self._tails[key] = _tail_envelope(envelope, power, self.work)
        return self._tails[key]

    def _sample(self, radius):
        if radius < self.radius_exact:
            raise ValueError("Localized source is declared only at r>=R")
        if radius in self._samples:
            self._samples.move_to_end(radius)
            return self._samples[radius]
        self.work.charge("evaluation_points")
        raw = self.callback(radius, order=2)
        if not isinstance(raw, Mapping) or set(raw) != set(self.mode_keys):
            raise ValueError("Source callback omitted or added declared modes")
        result = {}
        for mode in self.mode_keys:
            row = raw[mode]
            if not isinstance(row, Mapping) or "values" not in row or "absolute_errors" not in row:
                raise ValueError("Source callback row needs values and absolute_errors")
            values, errors = tuple(row["values"]), tuple(row["absolute_errors"])
            if len(values) != 3 or len(errors) != 3:
                raise ValueError("Source callback must return fixed lengths3 for F,Fs,Fss")
            values = tuple(_finite(value, "source value") for value in values)
            errors = tuple(_finite(value, "source arithmetic error", True) for value in errors)
            intervals = []
            for j, (value, error) in enumerate(zip(values, errors)):
                interval = self.engine.number(value)+self.engine.symmetric(self.engine.number(error))
                envelope = _evaluate_envelope(self.envelopes[mode][j], radius, self.engine, self.work)
                # A valid interval may be wider than the envelope. Reject
                # disjoint declarations, not conservative overlapping errors.
                lo, hi = max(interval.lo, envelope.hi.copy_negate()), min(interval.hi, envelope.hi)
                if lo > hi:
                    raise ValueError("Sampled source violates its declared Gaussian envelope")
                intervals.append(_Interval(lo, hi, self.engine))
            result[mode] = {"values": values, "errors": errors, "intervals": tuple(intervals)}
        self._samples[radius] = result
        if len(self._samples) > self.work.limits["max_cached_radii"]:
            self._samples.popitem(last=False)
        return result

    def _source(self, mode, radius):
        if mode not in self.mode_keys:
            return (self.engine.number(0),)*3
        return self._sample(radius)[mode]["intervals"]

    def _second_derivative(self, mode, k):
        key = mode, k
        if key not in self._second:
            e0, e1, e2 = self.envelopes[mode]
            self._second[key] = _combine_envelopes(((e0, k-2, k*(k-1)),
                (e1, k, 4*k+2), (e2, k+2, 4)), self.work)
        return self._second[key]

    def _cutoff(self, radius):
        upper = radius+1
        for step in range(self.work.limits["max_tail_steps"]):
            bounds = {mode: self._absolute_moments(mode, upper) for mode in self.mode_keys}
            if all(bounds[mode][name].hi <= self.engine.number(self.atol[name]/8).lo
                   for mode in self.mode_keys for name in MOMENT_NAMES):
                return upper, bounds, step+1
            upper += 1
        raise ValueError("Localized exterior cutoff exceeds max_tail_steps")

    def _integrate_level(self, radius, upper, panels, tails):
        engine = self.engine
        width = (upper-radius)/panels
        weights = {mode: (1, 3, 2*mode[0]+2, 2*mode[0]+4) for mode in self.mode_keys}
        sums = {mode: {name: engine.number(0) for name in MOMENT_NAMES} for mode in self.mode_keys}
        point_errors = {mode: {name: engine.number(0) for name in MOMENT_NAMES} for mode in self.mode_keys}
        panel_errors = {mode: {name: engine.number(0) for name in MOMENT_NAMES} for mode in self.mode_keys}
        for panel in range(panels):
            a, b = radius+panel*width, radius+(panel+1)*width
            midpoint = (a+b)/2
            samples = self._sample(midpoint)
            self.work.quadrature_nodes += 1
            for mode in self.mode_keys:
                value, error = samples[mode]["values"][0], samples[mode]["errors"][0]
                for name, k in zip(MOMENT_NAMES, weights[mode]):
                    factor = width*(engine.number(midpoint)**k)
                    sums[mode][name] = sums[mode][name]+factor*value
                    point_errors[mode][name] = point_errors[mode][name]+factor*error
                    bound = _evaluate_envelope(self._second_derivative(mode, k), a, engine, self.work, b)
                    panel_errors[mode][name] = panel_errors[mode][name]+F(1, 24)*width**3*bound
        result, accepted = {}, True
        for mode in self.mode_keys:
            result[mode] = {}
            for name in MOMENT_NAMES:
                center_interval = sums[mode][name]
                center = engine.value(center_interval)
                total_error = panel_errors[mode][name]+point_errors[mode][name]+tails[mode][name]
                interval = center_interval+engine.symmetric(total_error.hi)
                allowance = engine.number(self.atol[name])+self.rtol[name]*engine.number(abs(center))
                error = engine.error_decimal(interval, center)
                passed = error <= allowance.lo
                accepted = accepted and passed
                result[mode][name] = {"interval": interval, "center": center,
                    "record": {**engine.record(interval, center), "accepted": passed,
                        "midpoint_error_bound_decimal": str(panel_errors[mode][name].hi),
                        "point_arithmetic_error_bound_decimal": str(point_errors[mode][name].hi),
                        "tail_bound_decimal": str(tails[mode][name].hi),
                        "sum_and_conversion_error_bound_decimal": str(engine.error_decimal(center_interval, center)),
                        "allowance_lower_decimal": str(allowance.lo)}}
        return result, accepted

    def _all_moments(self, radius):
        if radius < self.radius_exact:
            raise ValueError("Moment lower endpoint lies below source anchor")
        if radius in self._moments:
            self._moments.move_to_end(radius)
            return self._moments[radius]
        upper, tails, cutoff_steps = self._cutoff(radius)
        panels = self.work.limits["initial_panels"]
        while True:
            result, accepted = self._integrate_level(radius, upper, panels, tails)
            record = {"radius_exact": str(radius), "upper_exact": str(upper), "panels": panels,
                      "cutoff_steps": cutoff_steps, "accepted": accepted,
                      "moments": [{"mode": list(mode), **{name: row["record"] for name, row in values.items()}}
                                  for mode, values in result.items()], "work": self.statistics()}
            self._emit("localized_exterior_moment_level", moment_result=record)
            if accepted:
                self._moments[radius] = result
                self._completed.append({"radius_exact": str(radius), "panels": panels, "upper_exact": str(upper)})
                if len(self._moments) > self.work.limits["max_cached_radii"]:
                    self._moments.popitem(last=False)
                self._emit("localized_exterior_moment_completed", moment_result=record)
                return result
            if panels == self.work.limits["max_panels"]:
                raise ArithmeticError("Localized exterior moment accuracy failed at max_panels")
            panels = min(2*panels, self.work.limits["max_panels"])

    def _data(self, mode, radius):
        if mode not in self.mode_keys:
            return {**{name: self.engine.number(0) for name in MOMENT_NAMES}, "F": (self.engine.number(0),)*3}
        rows = self._all_moments(radius)[mode]
        return {**{name: row["interval"] for name, row in rows.items()}, "F": self._source(mode, radius)}

    def moment_records(self, ell, m, radius):
        def action():
            mode, r, _ = self._args(ell, m, radius, order=0)
            if mode not in self.mode_keys:
                raise ValueError("Moment record requested for an undeclared mode")
            records = self._all_moments(r)[mode]
            return {"mode": list(mode), "radius_exact": str(r),
                    "moments": {name: _json_copy(row["record"]) for name, row in records.items()},
                    "inherited_coefficient_errors_included": False, "core_fd_errors_included": False,
                    "work": self.statistics()}
        return self._run("moment_records", action)

    def response_remainder_derivative(self, axis, alpha=1):
        def action():
            _integer(axis, "derivative axis", maximum=2)
            scale = _rational(alpha, "alpha")
            if scale <= 0:
                raise ValueError("Inverse alpha must be positive")
            channels = {}
            for ell, m in self.mode_keys:
                harmonic = solid_harmonic(ell, m)
                orders = tuple(int(i == axis) for i in range(3))
                # Reserve the exact, finite derivative scatter bound first.
                self.work.charge("angular_products", 4*len(harmonic.poly))
                lower = dict(harmonic.derivative(orders))
                upper = {}
                for powers, coefficient in harmonic.poly.items():
                    raised = list(powers)
                    raised[axis] += 1
                    _put(upper, tuple(raised), coefficient)
                for powers, coefficient in lower.items():
                    for direction in range(3):
                        raised = list(powers)
                        raised[direction] += 2
                        _put(upper, tuple(raised), -coefficient/F(2*ell+1))
                for branch, polynomial, output_ell in (("lower", lower, ell-1), ("upper", upper, ell+1)):
                    if not polynomial:
                        continue
                    if output_ell > 16:
                        raise ValueError("Derivative requires ell>16; no channel may be dropped")
                    available = self.work.limits["max_angular_products"]-self.work.counts["angular_products"]
                    if available < 1:
                        raise ValueError("Localized exterior exceeds max_angular_products")
                    try:
                        coefficients, stats = fischer_project(polynomial, output_ell,
                            max_products=available, max_terms=self.work.limits["max_channels"])
                    except Exception:
                        self.work.charge("angular_products", available)
                        raise
                    self.work.charge("angular_products", stats["work"]["products_and_scatters"])
                    for (l_out, m_out, trace), coefficient in coefficients.items():
                        if trace or l_out != output_ell:
                            raise ArithmeticError("Derivative angular channel is not harmonic")
                        _put(channels, ((l_out, m_out), (ell, m), branch), scale*coefficient)
                        if len(channels) > self.work.limits["max_channels"]:
                            raise ValueError("Localized derivative exceeds max_channels")
                        self.work.peak_channels = max(self.work.peak_channels, len(channels))
            return LocalizedDerivativeTail(self, channels, axis, scale)
        return self._run("response_remainder_derivative", action)

    def statistics(self):
        return {**self.work.snapshot(), "cached_moment_radii": len(self._moments),
                "cached_source_radii": len(self._samples), "completed_moment_queries": len(self._completed),
                "central_float_underflows_recorded": self.engine.underflows}

    def completed_moment_records(self):
        """Inspect cached completed evidence without initiating new integration.

        The progress callback receives every completed query. This bounded
        cache contains the most recent max_cached_radii queries; metadata
        lists every completion even after its full cached record is evicted.
        """
        return {"completed_queries": _json_copy(self._completed),
                "cached_queries": [{"radius_exact": str(radius),
                    "modes": [{"mode": list(mode), "moments": {
                        name: _json_copy(row["record"]) for name, row in rows.items()}}
                        for mode, rows in modes.items()]}
                    for radius, modes in self._moments.items()], "work": self.statistics()}

    def provenance(self):
        return {"kind": "computed_localized_exterior_source", "radius": self.radius,
                "radius_exact": str(self.radius_exact), "mode_keys": [list(mode) for mode in self.mode_keys],
                "harmonic_convention": "unnormalized H_lm(n); f_l(r)=r^l F_l(r^2)",
                "inverse_units": "alpha=1 for P=(-Delta)^-1; alpha=1/8 for C",
                "source": _json_copy(self.source_provenance), "precision": self.engine.precision,
                "absolute_tolerance_by_moment": {key: str(value) for key, value in self.atol.items()},
                "relative_tolerance_by_moment": {key: str(value) for key, value in self.rtol.items()},
                "quadrature": "composite midpoint with explicit second-derivative remainder",
                "envelope_declaration_independently_certified": False,
                "sampled_envelope_checks_are_not_a_uniform_proof": True,
                "nominal_error_bound_scope": "conditional on supplied uniform envelopes and point arithmetic bounds",
                "inherited_coefficient_error_envelopes_supplied": self.coefficient_envelopes is not None,
                "core_fd_error_included": False, "matched_coefficients_replaced": False,
                "central_exterior_source_omitted": False, "nested_inverse_quadrature": False,
                "total_error_certified": False, "work": self.statistics()}


class LocalizedDerivativeTail(_Provider):
    """One derivative of the scalar response's nonalgebraic exterior part.

    All angular signs and the parent's alpha are in exact channels. This is
    a SOURCE provider for the next scalar inverse. The parent's full outside
    source correction and its algebraic contribution are NOT differentiated
    here; the wrapper owns the latter separately.
    """
    def __init__(self, parent, channels, axis, alpha):
        self.parent, self.root, self.engine, self.work = parent, parent.root, parent.engine, parent.work
        self.radius, self.radius_exact = parent.radius, parent.radius_exact
        self.axis, self.parent_alpha = axis, alpha
        self.channels = MappingProxyType(dict(channels))
        self.mode_keys = tuple(sorted({key[0] for key in channels}))
        grouped = {}
        for (output, original, branch), coefficient in channels.items():
            grouped.setdefault(output, []).append((original, branch, coefficient))
        self.grouped = MappingProxyType({mode: tuple(rows) for mode, rows in grouped.items()})
        self.envelopes = self._derive_envelopes(parent.envelopes)
        self.coefficient_envelopes = (None if parent.coefficient_envelopes is None
                                      else self._derive_envelopes(parent.coefficient_envelopes))

    def _derive_envelopes(self, original_envelopes):
        result = {}
        for output, channels in self.grouped.items():
            parts = [[], [], []]
            for original, branch, coefficient in channels:
                ell, _ = original
                d, lam = 2*ell+1, F(2*ell+1, 2)
                factor = abs(coefficient)
                e0, e1, _ = original_envelopes[original]
                if branch == "lower":
                    B = self.root._tail(e0, 1)
                    parts[0].append((B, 0, factor/d))
                    parts[1].append((e0, 0, factor/(2*d)))
                    parts[2].append((e1, 0, factor/(2*d)))
                else:
                    T = self.root._tail(e0, 2*ell+2)
                    parts[0].append((T, -2*ell-3, factor))
                    parts[1].extend(((T, -2*ell-5, factor*(lam+1)), (e0, -2, factor/2)))
                    parts[2].extend(((T, -2*ell-7, factor*(lam+1)*(lam+2)),
                                     (e0, -4, factor*(lam+2)/2), (e1, -2, factor/2)))
            result[output] = tuple(_combine_envelopes(items, self.work) for items in parts)
        return MappingProxyType(result)

    def _data(self, mode, radius):
        B, T = self.engine.number(0), self.engine.number(0)
        source = [self.engine.number(0) for _ in range(3)]
        for original, branch, coefficient in self.grouped.get(mode, ()):
            ell, m = original
            raw = self.parent._data(original, radius)
            d, lam = 2*ell+1, F(2*ell+1, 2)
            s = self.engine.number(radius*radius)
            if branch == "lower":
                b = (raw["C"]-radius*radius*raw["B"])/(2*d)
                t = (raw["T"]-radius**d*raw["B"])/(d*d)
                jets = (raw["B"]/d, -raw["F"][0]/(2*d), -raw["F"][1]/(2*d))
            else:
                b = (radius**(-d)*raw["T"]-raw["B"])/d
                t = (raw["T1"]-radius*radius*raw["T"])/2
                power = self.engine.number(radius)**(-2*ell-3)
                jets = (power*raw["T"],
                        -(lam+1)*power*raw["T"]/s-raw["F"][0]/(2*s),
                        (lam+1)*(lam+2)*power*raw["T"]/s**2
                        +(lam+2)*raw["F"][0]/(2*s**2)-raw["F"][1]/(2*s))
            B, T = B+coefficient*b, T+coefficient*t
            source = [left+coefficient*right for left, right in zip(source, jets)]
        return {"B": B, "T": T, "F": tuple(source)}

    def _source(self, mode, radius):
        return self._data(mode, radius)["F"]

    def moment_records(self, ell, m, radius):
        def action():
            mode, r, _ = self._args(ell, m, radius, order=0)
            if r < self.radius_exact or mode not in self.mode_keys:
                raise ValueError("Derivative moment requires a declared mode and r>=R")
            values = self._data(mode, r)
            return {"mode": list(mode), "radius_exact": str(r),
                    "moments": {name: self.engine.record(values[name]) for name in ("B", "T")},
                    "available_moments": ["B", "T"], "C_T1_or_further_derivatives_supported": False,
                    "method": "exact Fubini identities from four parent moments; no nested quadrature",
                    "accuracy_amplification_requires_caller_budget": True, "work": self.root.statistics()}
        return self._run("derivative_moment_records", action)

    def response_remainder_derivative(self, axis, alpha=1):
        def reject():
            raise ValueError("Deeper localized residual differentiation is unsupported; no closure claimed")
        return self._run("response_remainder_derivative", reject)

    def statistics(self):
        return self.root.statistics()

    def provenance(self):
        return {"kind": "derivative_of_localized_response_remainder", "radius": self.radius,
                "radius_exact": str(self.radius_exact), "mode_keys": [list(mode) for mode in self.mode_keys],
                "axis": self.axis, "parent_alpha": str(self.parent_alpha),
                "channels": [{"output": list(output), "original": list(original), "branch": branch,
                              "coefficient": str(coefficient)}
                             for (output, original, branch), coefficient in self.channels.items()],
                "parent": self.parent.provenance(), "algebraic_response_differentiated_here": False,
                "core_fd_error_included": False, "deeper_derivative_supported": False,
                "nominal_error_bound_scope": "inherited parent moment enclosures and directed arithmetic",
                "total_error_certified": False}
