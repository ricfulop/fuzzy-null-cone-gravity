"""Original-recursion F3/r adapters for computed spherical first fields.

prepare_third_sources samples oracle.third_point on the actual computed u/W1,
checks complete H-mode closure/reconstruction, and returns ScalarSourceSpec
objects for u3=C F3 and W2=Y r. It performs no inverse solve or energy integral.
Inside the declared origin patch ONLY, an exact same-computed-field polynomial
identity supplies regular samples after a before-use comparison checkpoint.
Raw oracle projections, both patch/R traces, all computed a0 values, and the
independent complete PG chi-series anchors remain in the returned records.

The exterior is a positive-Gaussian times first-field continuation, evaluated
at exact Fraction radii with directed Decimal intervals. Nominal numerical
moment errors, inherited first-field coefficient errors, origin errors, and
uncertified interior FD/interpolation errors are separate. There are no
production HEAT/Fourier/pairing imports and no work at import time.
"""

from collections import OrderedDict
from collections.abc import Mapping
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
from math import comb, exp, fsum, isfinite, sqrt
from types import MappingProxyType
import traceback

from gaussian_radial_reference import GaussianRadialSource, GaussianExteriorTail, GaussianDivergenceTail
from localized_exterior_reference import GaussianEnvelope, LocalizedExteriorTail
from spherical_green_reference import OriginSeries, ExteriorSource
from spherical_york_reference import ScalarSourceSpec, SumProviders
from spherical_origin_reference import (SourceAlgebra, first_origin_contract,
    third_expressions, origin_taylor, pg_derivative, binary_rational,
    rational, integer, upper_float, falling)


def _real(value, name, positive=False):
    if isinstance(value, bool):
        raise TypeError(name+" must be a finite real")
    result = float(value)
    if not isfinite(result) or (positive and result <= 0):
        raise ValueError(name+" must be finite"+(" and positive" if positive else ""))
    return result


def _json(value):
    if isinstance(value, (F, D)):
        return str(value)
    if isinstance(value, Mapping):
        if all(isinstance(key, str) for key in value):
            return {key: _json(item) for key, item in value.items()}
        return [{"key": _json(key), "value": _json(item)} for key, item in value.items()]
    if isinstance(value, (tuple, list)):
        return [_json(item) for item in value]
    if isinstance(value, float) and not isfinite(value):
        raise ArithmeticError("nonfinite diagnostic")
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError("nonserializable diagnostic "+type(value).__name__)


def _put(out, key, value):
    value = out.get(key, F(0))+value
    if value:
        out[key] = value
    else:
        out.pop(key, None)


class _Interval:
    __slots__ = ("lo", "hi", "engine")

    def __init__(self, lo, hi, engine):
        if not lo.is_finite() or not hi.is_finite() or lo > hi:
            raise ArithmeticError("invalid finite source interval")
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
            raise ArithmeticError("source interval denominator contains zero")
        return self.engine.bounds(lambda: min(a/b for a in (self.lo, self.hi) for b in (other.lo, other.hi)),
                                  lambda: max(a/b for a in (self.lo, self.hi) for b in (other.lo, other.hi)))

    def __rtruediv__(self, other):
        return self.engine.number(other)/self

    def __pow__(self, power):
        if type(power) is not int or abs(power) > 512:
            raise ValueError("source interval integer power outside512")
        if power < 0:
            return self.engine.number(1)/(self**(-power))
        result, base = self.engine.number(1), self
        while power:
            if power & 1:
                result = result*base
            power //= 2
            if power:
                base = base*base
        return result

    def exp(self):
        self.engine.charge()
        # Decimal.exp is correctly rounded to nearest; adjacent representable
        # numbers enclose its exact value regardless of the outer context.
        with localcontext() as context:
            context.prec, context.rounding = self.engine.precision, ROUND_HALF_EVEN
            return _Interval(max(D(0), self.lo.exp().next_minus()), self.hi.exp().next_plus(), self.engine)


class _Arithmetic:
    def __init__(self, precision, algebra):
        self.precision = integer(precision, "precision", 32, 128)
        self.algebra, self.operations = algebra, 0

    def charge(self):
        self.algebra.charge(1)
        self.operations += 1

    def bounds(self, lower, upper):
        self.charge()
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_FLOOR
            lo = lower()
            context.rounding = ROUND_CEILING
            hi = upper()
        return _Interval(lo, hi, self)

    def number(self, value):
        if isinstance(value, _Interval):
            if value.engine is not self:
                raise TypeError("mixed interval engines")
            return value
        if isinstance(value, D):
            return _Interval(value, value, self)
        if isinstance(value, float):
            value = binary_rational(value)
        value = rational(value)
        return self.bounds(lambda: D(value.numerator)/D(value.denominator),
                           lambda: D(value.numerator)/D(value.denominator))

    def from_record(self, record):
        return _Interval(D(record["lower_decimal"]), D(record["upper_decimal"]), self)

    def around(self, value, error):
        c, e = binary_rational(value), binary_rational(error)
        if e < 0:
            raise ValueError("negative supplied arithmetic bound")
        return _Interval(self.number(c-e).lo, self.number(c+e).hi, self)

    def record(self, interval):
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_HALF_EVEN
            value = float((interval.lo+interval.hi)/2)
        if not isfinite(value):
            raise ArithmeticError("source central value exceeds binary64")
        exact = F.from_float(value)
        error = max(F(0), exact-F(interval.lo), F(interval.hi)-exact)
        return {"value": value, "absolute_error_bound": upper_float(error),
                "lower_decimal": str(interval.lo), "upper_decimal": str(interval.hi)}


class _Envelopes:
    """Internal positive Laurent/Gaussian maps; beta0 is allowed internally."""
    def __init__(self, algebra):
        self.algebra = algebra

    def add(self, *rows):
        out = {}
        for row in rows:
            self.algebra.charge(len(row))
            for key, coefficient in row.items():
                if coefficient < 0:
                    raise ArithmeticError("negative envelope coefficient")
                _put(out, key, coefficient)
        self.algebra.check_size(out)
        return out

    def shift(self, row, power=0, factor=1, beta=0):
        factor, beta = rational(factor), rational(beta)
        if factor < 0 or beta < 0:
            raise ValueError("envelope shifts require nonnegative factors/rates")
        self.algebra.charge(len(row))
        return {(b+beta, p+power): c*factor for (b, p), c in row.items() if c*factor}

    def pg(self, poly, beta, derivative=0):
        for _ in range(derivative):
            self.algebra.charge(2*len(poly))
            poly = pg_derivative(poly, beta)
        return {(beta, 2*k): abs(c) for k, c in poly.items() if c}

    def multiply_pg(self, row, poly, beta, derivative=0):
        for _ in range(derivative):
            self.algebra.charge(2*len(poly))
            poly = pg_derivative(poly, beta)
        return self.add(*(self.shift(row, 2*k, abs(c), beta) for k, c in poly.items()))

    def moment(self, beta, n):
        # Positive recurrence bounds U_n on every r>0, without changing beta.
        if n < 0:
            return self.shift(self.moment(beta, 0), n)
        if n == 0:
            return {(beta, -1): F(1)/(2*beta)}
        if n == 1:
            return {(beta, 0): F(1)/(2*beta)}
        return self.add({(beta, n-1): F(1)/(2*beta)},
                        self.shift(self.moment(beta, n-2), factor=F(n-1)/(2*beta)))

    def source_moments(self, source, mode):
        l, _ = mode
        poly, beta = source.profile.profiles.get(mode, {}), rational(source.beta)
        return tuple(self.add(*(self.shift(self.moment(beta, 2*k+offset), factor=abs(c))
                                for k, c in poly.items())) for offset in (1, 3, 2*l+2, 2*l+4))

    def regular_laurent(self, mode, terms, order):
        l, _ = mode
        rows = [{} for _ in range(order+1)]
        for (p, log_power), coefficient in terms.items():
            if log_power:
                raise ValueError("first-PG exterior source builder does not accept logarithmic first fields")
            coefficient = abs(binary_rational(coefficient))
            power, factor = -p-l, F(1)
            for j in range(order+1):
                rows[j] = self.add(rows[j], {(F(0), power-2*j): coefficient*abs(factor)} if factor else {})
                factor *= F(power-2*j, 2)
        return rows


def _evaluate_pg(engine, poly, beta, s, order):
    exponential = (-engine.number(beta)*s).exp() if beta else engine.number(1)
    out = []
    for _ in range(order+1):
        out.append(sum((c*s**k for k, c in poly.items()), engine.number(0))*exponential)
        poly = pg_derivative(poly, beta)
    return tuple(out)


def _expression_jets(expression, radius, primitives, engine, order=2):
    s = engine.number(radius*radius)
    out = {mode: [engine.number(0) for _ in range(order+1)] for mode in expression.modes}
    factors = {}
    for (l, m, beta, k, primitive, j), coefficient in expression.terms.items():
        key = beta, k
        if key not in factors:
            factors[key] = _evaluate_pg(engine, {k: F(1)}, beta, s, order)
        G = (engine.number(1),)+(engine.number(0),)*order if primitive is None else primitives[primitive]
        for n in range(order+1):
            out[l, m][n] += coefficient*sum((comb(n, a)*factors[key][a]*G[j+n-a]
                                             for a in range(n+1)), engine.number(0))
    return {mode: tuple(row) for mode, row in out.items()}


def _expression_envelopes(expression, primitives, env, order=2):
    out = {mode: [{} for _ in range(order+1)] for mode in expression.modes}
    for (l, m, beta, k, primitive, j), coefficient in expression.terms.items():
        rows = ({(F(0), 0): F(1)},)+({},)*order if primitive is None else primitives[primitive]
        for n in range(order+1):
            out[l, m][n] = env.add(out[l, m][n], *(env.shift(
                env.multiply_pg(rows[j+n-a], {k: F(1)}, beta, a), factor=abs(coefficient)*comb(n, a))
                for a in range(n+1)))
    return {mode: tuple(row) for mode, row in out.items()}


def _provider_leaves(provider):
    if isinstance(provider, SumProviders):
        return tuple(leaf for part in provider.providers for leaf in _provider_leaves(part))
    return () if provider is None else (provider,)


def _same_source(left, right):
    return isinstance(left, GaussianRadialSource) and isinstance(right, GaussianRadialSource) and \
        left.beta == right.beta and dict(left.coefficients) == dict(right.coefficients)


def _validate_first(fields, sources, radius, algebra):
    W = fields["W1"]
    scalars = {"u": fields["u"], **{"V"+str(i): field for i, field in enumerate(W.V)}, "chi": W.chi}
    if len(W.V) != 3 or len(sources["b1"]) != 3:
        raise ValueError("three first York components are required")
    raw = {"u": sources["u"], **{"V"+str(i): source for i, source in enumerate(sources["b1"])}}
    patches = set()
    for name, field in scalars.items():
        if field.grid.radius != float(radius):
            raise ValueError("all first fields must share the third-source outer radius")
        expected_alpha = .125 if name == "u" else 1.0
        if field.alpha != expected_alpha or field.spec.residual_policy != "exact_correction":
            raise ValueError("first fields require declared C/P inverses and exact Gaussian corrections")
        patches.update(origin.radius for origin in field.spec.origin_series.values())
        for provider in _provider_leaves(field.provider):
            if provider.radius_exact != radius:
                raise ValueError("first-provider exact anchor mismatch")
        if name in raw:
            providers = _provider_leaves(field.provider)
            if len(providers) != 1 or not isinstance(providers[0], GaussianExteriorTail) or not _same_source(providers[0].source, raw[name]):
                raise ValueError("first scalar provider does not match its declared exact PG source")
            if any(field.spec.exterior.modes.values()):
                raise ValueError("first raw PG source must not have an algebraic source tail")
    if len(patches) != 1:
        raise ValueError("all first-field origin bridges must share one physical patch")
    # Verify the actual chi provider is precisely the sum of the three
    # projected derivatives of the supplied V Gaussian remainders.
    expected, actual = {}, {}
    for axis, source in enumerate(sources["b1"]):
        for mode in source.mode_keys:
            for branch in ("lower", "upper"):
                if branch == "lower" and mode[0] == 0:
                    continue
                for output, c in algebra.derivative_channels(*mode, axis, branch).items():
                    _put(expected, (axis, output, mode, branch), c)
    for provider in _provider_leaves(W.chi.provider):
        if not isinstance(provider, GaussianDivergenceTail) or provider.parent_alpha != 1 or not _same_source(provider.source, sources["b1"][provider.axis]):
            raise ValueError("chi remainder must be the computed V Gaussian divergence")
        for (output, original, branch), c in provider.channels.items():
            _put(actual, (provider.axis, output, original, branch), c)
    if actual != expected:
        raise ValueError("incomplete or duplicated first chi derivative channels")
    return scalars, raw, F.from_float(next(iter(patches)))


class _ExteriorContract:
    """Shared exact-radius first-field continuation and linear source jets."""
    def __init__(self, expressions, scalars, raw_sources, algebra, radius, settings):
        self.expressions, self.scalars, self.sources = expressions, scalars, raw_sources
        self.algebra, self.radius, self.settings = algebra, radius, settings
        self.engine = _Arithmetic(settings["precision"], algebra)
        self.env = _Envelopes(algebra)
        self.cache, self.points = OrderedDict(), 0
        self.oracle_points = 0
        self.source_expressions = {"F3": expressions["F3"], **{"r"+str(i): row for i, row in enumerate(expressions["r"])}}
        self.primitive_envelopes, self.primitive_errors = {}, {}
        self.anchor_records = []
        self._build_envelopes()
        self._coefficient_errors()
        self.envelopes, self.inherited = {}, {}
        for name, expression in self.source_expressions.items():
            central = _expression_envelopes(expression, self.primitive_envelopes, self.env)
            # Pure local terms have exactly zero inherited coefficient error.
            dependent = algebra.field({key: c for key, c in expression.terms.items() if key[4] is not None})
            errors = _expression_envelopes(dependent, self.primitive_errors, self.env)
            self.envelopes[name] = self._positive(central)
            self.inherited[name] = self._positive({mode: errors.get(mode, ({}, {}, {})) for mode in expression.modes})

    def _positive(self, rows):
        result = {}
        for mode, jets in rows.items():
            if any(beta <= 0 for jet in jets for beta, _ in jet):
                raise ValueError("third-source exterior contains a non-Gaussian term")
            result[mode] = tuple(GaussianEnvelope(jet) for jet in jets)
        return result

    def _green_bounds(self, mode, B, T, source, alpha=1, order=5):
        l, _ = mode
        env, d = self.env, 2*l+1
        rows = [env.shift(env.add(env.shift(T, -d), B), factor=F(alpha)/d),
                env.shift(T, -d-2, F(alpha)/2)]
        for k in range(2, order+1):
            rows.append(env.shift(env.add(env.shift(source[k-2], factor=F(alpha)),
                    env.shift(rows[-1], factor=F(4*l+4*k-2))), -2, F(1, 4)))
        return tuple(rows)

    def _build_envelopes(self):
        env = self.env
        rem, moments = {}, {}
        for name, source in self.sources.items():
            field = self.scalars[name]
            for mode in field.mode_keys:
                B, C, T, T1 = env.source_moments(source, mode)
                moments[name, *mode] = B, C, T, T1
                Frows = tuple(env.pg(source.profile.profiles.get(mode, {}), source.beta, j) for j in range(4))
                rows = self._green_bounds(mode, B, T, Frows, F(1, 8) if name == "u" else F(1))
                rem[name, *mode] = rows
                laurent = env.regular_laurent(mode, field.exterior_modes.get(mode, {}), 5)
                self.primitive_envelopes[name, *mode] = tuple(env.add(a, b) for a, b in zip(laurent, rows))
        # The h Gaussian remainder is div(V_G), including all channels.
        hrem = _expression_envelopes(self.expressions["h_first"], rem, env, order=3)
        chi_moments = {}
        for axis in range(3):
            name = "V"+str(axis)
            for mode in self.scalars[name].mode_keys:
                l, m = mode
                B, C, T, T1 = moments[name, l, m]
                d = 2*l+1
                for branch in ("lower", "upper"):
                    if branch == "lower" and l == 0:
                        continue
                    if branch == "lower":
                        Bh = env.shift(env.add(C, env.shift(B, 2)), factor=F(1, 2*d))
                        Th = env.shift(env.add(T, env.shift(B, d)), factor=F(1, d*d))
                    else:
                        Bh = env.shift(env.add(env.shift(T, -d), B), factor=F(1, d))
                        Th = env.shift(env.add(T1, env.shift(T, 2)), factor=F(1, 2))
                    for output, c in self.algebra.derivative_channels(l, m, axis, branch).items():
                        oldB, oldT = chi_moments.get(output, ({}, {}))
                        chi_moments[output] = env.add(oldB, env.shift(Bh, factor=abs(c))), env.add(oldT, env.shift(Th, factor=abs(c)))
        chi = self.scalars["chi"]
        for mode in chi.mode_keys:
            B, T = chi_moments.get(mode, ({}, {}))
            remainder_source = hrem.get(mode, ({},)*4)
            laurent = env.regular_laurent(mode, chi.exterior_modes.get(mode, {}), 5)
            rem_seed = self._green_bounds(mode, B, T, remainder_source)
            self.primitive_envelopes["chi", *mode] = tuple(env.add(a, b) for a, b in zip(laurent, rem_seed))

    def _coefficient_errors(self):
        """Held-out exact-source Laurent coefficients; never central replacements."""
        engine, expected = self.engine, {}
        true_moments = {}
        for name, source in self.sources.items():
            records = source.finite_moments(F(0))
            self.anchor_records.append({"primitive": name, "independent_source_moments": records})
            true_moments[name] = {(tuple(row["mode"]), row["trace"]): engine.from_record(row["all_space"])
                                  for row in records["moments"]}
            for mode in source.mode_keys:
                l, m = mode
                alpha = F(1, 8) if name == "u" else F(1)
                expected[name, l, m, l+1, 0] = alpha*true_moments[name][mode, 0]/(2*l+1)
        for axis in range(3):
            name = "V"+str(axis)
            for mode in self.sources[name].mode_keys:
                l, m = mode
                d = 2*l+1
                for nu, coefficient in ((1-2*l, true_moments[name][mode, 0]/(2*d*(2*l-1))),
                                         (-2*l-1, -true_moments[name][mode, 1]/(2*d*(2*l+3)))):
                    for branch in ("lower", "upper"):
                        if branch == "lower" and l == 0:
                            continue
                        factor = 1+F(nu, d) if branch == "lower" else F(nu)
                        for (L, M), angular in self.algebra.derivative_channels(l, m, axis, branch).items():
                            key = "chi", L, M, 1-l-nu, 0
                            expected[key] = expected.get(key, engine.number(0))+coefficient*factor*angular
        comparisons = []
        for name, field in self.scalars.items():
            modes = set(field.mode_keys)|{(l, m) for n, l, m, _, _ in expected if n == name}
            for mode in modes:
                l, m = mode
                actual = field.exterior_modes.get(mode, {})
                pairs = set(actual)|{(p, q) for n, ll, mm, p, q in expected if (n, ll, mm) == (name, l, m)}
                errors = [{} for _ in range(6)]
                for p, q in sorted(pairs):
                    if q:
                        raise ValueError("first PG coefficient anchor does not support logs")
                    central = binary_rational(actual.get((p, q), 0.0))
                    target = expected.get((name, l, m, p, q), engine.number(0))
                    difference = engine.number(central)-target
                    bound = max(abs(F(difference.lo)), abs(F(difference.hi)))
                    factor, power = F(1), -p-l
                    for j in range(6):
                        errors[j] = self.env.add(errors[j], {(F(0), power-2*j): bound*abs(factor)} if factor and bound else {})
                        factor *= F(power-2*j, 2)
                    comparisons.append({"primitive": (name, l, m), "tail_power": p,
                        "computed_coefficient": str(central), "independent_coefficient": engine.record(target),
                        "coefficient_error_bound": str(bound), "computed_coefficient_kept": True})
                self.primitive_errors[name, l, m] = tuple(errors)
        self.anchor_records.append({"full_matched_Laurent_comparisons": comparisons,
                                    "all_Kelvin_trace_levels_retained": True})

    def _remainder(self, field, mode, radius):
        rows = [self.engine.number(0), self.engine.number(0)]
        for provider in _provider_leaves(field.provider):
            if mode not in provider.mode_keys:
                continue
            self.algebra.budget.provider_calls += 2
            values = provider.remainder_response_regular_jet(*mode, radius, field.alpha, order=1)
            errors = provider.remainder_response_error_bounds(*mode, radius, field.alpha, order=1)
            if len(values) != 2 or len(errors) != 2:
                raise ValueError("first provider remainder jet length is not2")
            rows = [a+self.engine.around(v, e) for a, v, e in zip(rows, values, errors)]
        return rows

    def _laurent(self, mode, terms, radius, order):
        l, _ = mode
        r, out = self.engine.number(radius), [self.engine.number(0) for _ in range(order+1)]
        for (p, q), c in terms.items():
            if q:
                raise ValueError("nonzero log first-field coefficient is unsupported")
            factor, power = F(1), -p-l
            for j in range(order+1):
                if factor:
                    out[j] += binary_rational(c)*factor*r**(power-2*j)
                factor *= F(power-2*j, 2)
        return out

    def primitives(self, radius):
        engine, s = self.engine, self.engine.number(radius*radius)
        result, remainders = {}, {}
        for name, source in self.sources.items():
            field = self.scalars[name]
            for mode in field.mode_keys:
                l, m = mode
                Frows = _evaluate_pg(engine, source.profile.profiles.get(mode, {}), source.beta, s, 3)
                rem = self._remainder(field, mode, radius)
                alg = self._laurent(mode, field.exterior_modes.get(mode, {}), radius, 5)
                alpha = F(1, 8) if name == "u" else F(1)
                for k in range(2, 6):
                    rem.append((-alpha*Frows[k-2]-(4*l+4*k-2)*rem[-1])/(4*s))
                remainders[name, l, m] = tuple(rem)
                result[name, l, m] = tuple(a+b for a, b in zip(rem, alg))
        hrem = _expression_jets(self.expressions["h_first"], radius, remainders, engine, order=3)
        field = self.scalars["chi"]
        for mode in field.mode_keys:
            l, m = mode
            rows = self._remainder(field, mode, radius)
            forcing = hrem.get(mode, (engine.number(0),)*4)
            for k in range(2, 6):
                rows.append((-forcing[k-2]-(4*l+4*k-2)*rows[-1])/(4*s))
            alg = self._laurent(mode, field.exterior_modes.get(mode, {}), radius, 5)
            result["chi", l, m] = tuple(a+b for a, b in zip(rows, alg))
        return result

    def evaluate(self, radius):
        if not isinstance(radius, F):
            raise TypeError("exterior source callback requires exact Fraction radius")
        if radius < self.radius:
            raise ValueError("third-source exterior requested inside its anchor")
        if radius in self.cache:
            self.cache.move_to_end(radius)
            return self.cache[radius]
        if self.points+self.oracle_points >= self.settings["max_source_points"]:
            raise RuntimeError("third-source exterior point cap exceeded")
        self.algebra.budget.charge("point_evaluations")
        self.points += 1
        primitives = self.primitives(radius)
        result = {}
        for name, expression in self.source_expressions.items():
            result[name] = {}
            for mode, jets in _expression_jets(expression, radius, primitives, self.engine).items():
                records = tuple(self.engine.record(jet) for jet in jets)
                result[name][mode] = {"values": tuple(row["value"] for row in records),
                                     "absolute_errors": tuple(row["absolute_error_bound"] for row in records)}
        self.cache[radius] = result
        while len(self.cache) > self.settings["max_cached_radii"]:
            self.cache.popitem(last=False)
        return result

    def callback(self, name, modes):
        def source_regular_jets(radius_exact, order=2):
            if order != 2:
                raise ValueError("third-source exterior callback returns derivatives0..2")
            raw = self.evaluate(radius_exact)[name]
            return {mode: raw.get(mode, {"values": (0.0,)*3, "absolute_errors": (0.0,)*3}) for mode in modes}
        return source_regular_jets

    def statistics(self):
        return {"radius_exact": str(self.radius), "evaluated_radii": self.points,
                "cached_radii": len(self.cache), "decimal_operations": self.engine.operations,
                "primitive_regular_derivatives_through": 5,
                "exact_radius_input": True, "coefficient_errors_separate": True,
                "core_FD_interpolation_error_certified": False}


def _assembly_settings(tail_options):
    if not isinstance(tail_options, Mapping) or set(tail_options)-{"provider", "assembly"}:
        raise ValueError("tail_options requires provider/assembly dictionaries")
    provider = dict(tail_options.get("provider", {}))
    if "absolute_tolerance" not in provider or "relative_tolerance" not in provider:
        raise ValueError("explicit physical-ledger moment absolute/relative tolerances are required")
    forbidden = {"radius", "mode_keys", "source_regular_jets", "envelopes", "coefficient_error_envelopes", "source_provenance", "progress"}
    if set(provider)&forbidden:
        raise ValueError("provider structural inputs are owned by the third-source builder")
    defaults = {"support_tolerance": 1e-10, "reconstruction_tolerance": 1e-10,
                "origin_projection_tolerance": 1e-10, "precision": 64,
                "max_terms": 100_000, "max_products": 10_000_000,
                "max_cached_couplings": 4096, "max_cached_radii": 32,
                "max_source_points": 1_000_000, "max_origin_degree": 32}
    extra = dict(tail_options.get("assembly", {}))
    if set(extra)-set(defaults):
        raise ValueError("unknown third-source assembly option")
    defaults.update(extra)
    for name in ("support_tolerance", "reconstruction_tolerance", "origin_projection_tolerance"):
        defaults[name] = _real(defaults[name], name, True)
    for name in set(defaults)-{"support_tolerance", "reconstruction_tolerance", "origin_projection_tolerance"}:
        integer(defaults[name], name, 1)
    if not 32 <= defaults["precision"] <= 128 or defaults["max_origin_degree"] > 32:
        raise ValueError("precision/origin-degree cap exceeds supported range")
    return defaults, provider


def _float_expression_shell(expression, radius, primitives):
    """Held-out binary64 evaluation of the exact linear operator expression."""
    s, factors, out = radius*radius, {}, {mode: [] for mode in expression.modes}
    for (l, m, beta, k, primitive, j), coefficient in expression.terms.items():
        expression.algebra.charge(1)
        if (beta, k) not in factors:
            factors[beta, k] = s**k*exp(-float(beta)*s)
        c = float(coefficient)
        if not isfinite(c):
            raise ArithmeticError("expression coefficient exceeds binary64")
        out[l, m].append(c*factors[beta, k]*(1 if primitive is None else primitives[primitive][j]))
    return {mode: _real(radius**mode[0]*fsum(values), "expression shell") for mode, values in out.items()}


def _origin_shell(polynomials, radius, engine):
    out, r = {}, engine.number(radius)
    s = r*r
    for (l, m, beta), poly in polynomials.items():
        out[l, m] = out.get((l, m), engine.number(0))+r**l*_evaluate_pg(engine, poly, beta, s, 0)[0]
    records = {mode: engine.record(value) for mode, value in out.items()}
    return {mode: row["value"] for mode, row in records.items()}, records


class _Preparation:
    def __init__(self, grid, angular, oracle, fields, pg, degree, bands, tail_options, budget, progress,
                 exterior_factory=None):
        self.grid, self.angular, self.oracle = grid, angular, oracle
        self.fields, self.pg = MappingProxyType(dict(fields)), MappingProxyType(dict(pg))
        self.degree, self.bands = degree, dict(bands)
        self.budget, self.progress = budget, progress
        self.exterior_factory = exterior_factory
        self.external_bundle = None
        self.settings, self.provider_options = _assembly_settings(tail_options)
        self.phase = "validation"
        self.records = {"passed": False, "scope": "original F3/r source assembly; u3/W2/H6 unevaluated",
                        "checks": [], "shells": [], "traces": [], "origin_regularizations": [],
                        "full_functional_validation": False, "total_error_certified": False}
        self.algebra = SourceAlgebra(budget, **{name: self.settings[name] for name in
                                    ("max_terms", "max_products", "max_cached_couplings")})
        self.exterior = None
        self.oracle_points = 0

    def emit(self, stage, **payload):
        if self.progress is not None:
            self.progress({"stage": stage, **_json(payload)})

    def check(self, name, residual, tolerance, **payload):
        residual = _real(residual, "structural residual")
        if residual < 0:
            raise ValueError("negative structural residual")
        row = {"name": name, "residual": residual, "tolerance": tolerance,
               "passed": residual <= tolerance, "acceptance_required": True, **_json(payload)}
        self.records["checks"].append(row)
        if not row["passed"]:
            self.emit("third_sources_failed_check", check=row)
            raise ArithmeticError("third-source structural gate failed: "+name)
        return row

    def work(self):
        raw_sources = getattr(self, "raw_sources", {})
        result = {"shared": self.budget.snapshot(), "algebra": self.algebra.statistics(),
                "oracle": self.oracle.statistics(),
                "first_PG_sources": {name: source.statistics() for name, source in raw_sources.items()},
                "exterior": None if self.exterior is None else self.exterior.statistics()}
        if self.external_bundle is not None:
            result["external_provider_factory"] = self.external_bundle["work_statistics"]()
        return result

    def validate(self):
        if self.progress is not None and not callable(self.progress):
            raise TypeError("progress must be callable")
        if self.exterior_factory is not None and not callable(self.exterior_factory):
            raise TypeError("exterior_factory must be callable or None")
        if set(self.bands) != {"F3", "r", "guard"}:
            raise ValueError("source_bands must declare F3,r,guard")
        for name, value in self.bands.items():
            integer(value, "source band "+name, 0, 16)
        if self.bands["guard"] <= max(self.bands["F3"], self.bands["r"]) or self.angular.ell_max != self.bands["guard"]:
            raise ValueError("full angular guard must strictly exceed both retained source bands")
        integer(self.degree, "origin_degree", 4, self.settings["max_origin_degree"])
        self.radius = F.from_float(self.grid.radius)
        self.scalars, self.raw_sources, self.patch = _validate_first(self.fields, self.pg, self.radius, self.algebra)
        if any(field.budget is not self.budget for field in self.scalars.values()) or self.fields["W1"].budget is not self.budget:
            raise ValueError("first fields and source assembly must share the supplied cumulative WorkBudget")
        if not 0 < self.patch < self.radius:
            raise ValueError("origin patch must be inside the outer radius")
        needed_joins = {float(self.patch)}
        for field in self.scalars.values():
            needed_joins.update(field.grid.breakpoints)
        if not needed_joins <= set(self.grid.breakpoints):
            raise ValueError("source grid must explicitly include the origin patch and all first-field joins")
        # Different first/source N is allowed. All first jets are interpolated
        # by their public field objects at these actual requested radii.
        self.joins = set(self.grid.breakpoints)|{self.grid.radius}
        self.records["settings"] = _json({"assembly": self.settings, "provider": self.provider_options,
            "source_bands": self.bands, "origin_degree": self.degree,
            "radius": self.grid.radius, "radius_exact": self.radius,
            "intervals": self.grid.intervals, "patch_radius": self.patch,
            "first_grid_intervals": {name: field.grid.intervals for name, field in self.scalars.items()},
            "angular": self.angular.statistics()})

    def structure(self):
        self.phase = "exact_operator_closure"
        self.expressions = third_expressions(self.algebra, self.oracle.local, self.fields)
        self.sources = {"F3": self.expressions["F3"], **{"r"+str(i): row for i, row in enumerate(self.expressions["r"])}}
        self.modes = {name: expression.modes or ((0, 0),) for name, expression in self.sources.items()}
        support = {name: {"expression_terms": len(expression.terms),
            "actual_expression_modes": expression.modes, "retained_modes": self.modes[name],
            "maximum_expression_ell": max((l for l, _ in expression.modes), default=0),
            "maximum_primitive_derivative": max((key[-1] for key in expression.terms), default=0),
            "source_band": self.bands["F3" if name == "F3" else "r"]}
            for name, expression in self.sources.items()}
        self.records["support"] = _json({"families": support, "guard_band": self.bands["guard"],
            "all_m_checked": True, "zero_modes_removed_only_by_exact_algebra": True,
            "no_theoretical_total_J_restriction": True, "Green_times_Green_rejected": True,
            "exact_reconstruction_in_every_Fischer_projection": True,
            "work": self.algebra.statistics()})
        self.emit("third_sources_structure", support=self.records["support"], work=self.work())
        for name, row in support.items():
            self.check(name+" exact angular support", max(0, row["maximum_expression_ell"]-row["source_band"]), 0,
                       actual_modes=row["actual_expression_modes"], declared_band=row["source_band"])
            self.check(name+" primitive derivative support", max(0, row["maximum_primitive_derivative"]-3), 0,
                       maximum_primitive_derivative=row["maximum_primitive_derivative"])

    def preflight(self):
        self.phase = "sampling_preflight"
        n_shells = len(self.grid.radii)+len(self.joins)
        points = n_shells*len(self.angular.directions)
        plan = self.oracle.evaluation_plan(order=3)
        oracle = self.oracle.statistics()
        terms = points*integer(plan["term_evaluations"], "oracle terms per point")
        origin_shells = sum(radius <= float(self.patch) for radius in self.grid.radii)
        # Four source families: project+full/guard/expression reconstructions;
        # origin identity reconstructions and two exterior-trace reconstructions.
        projection = (16*n_shells+4*origin_shells+8)*len(self.angular.directions)*len(self.angular.modes)
        stored = 4*n_shells*len(self.angular.modes)
        remaining = {name: oracle["caps"][name]-oracle["work"][name] for name in ("point_evaluations", "term_evaluations")}
        row = {"shells_including_explicit_sides": n_shells, "oracle_points": points,
               "oracle_terms": terms, "oracle_terms_per_point": plan["term_evaluations"],
               "oracle_remaining": remaining, "point_evaluations_upper": 3*points+1,
               "cartesian_calls_upper": 5*points, "projection_products_upper": projection,
               "raw_projection_values_upper": stored, "oracle_evaluation_plan": plan,
               "provider_internal_caps_separate": True, "source_representation_switch": False}
        self.records["preflight"] = _json(row)
        self.emit("third_sources_preflight", preflight=row, work=self.work())
        if points > remaining["point_evaluations"] or terms > remaining["term_evaluations"]:
            raise RuntimeError("raw oracle shell plan exceeds its remaining declared work cap")
        if points+1 > self.settings["max_source_points"]:
            raise RuntimeError("raw oracle shell plan exceeds max_source_points")
        for name, needed in (("point_evaluations", 3*points+1), ("cartesian_calls", 5*points),
                             ("projection_products", projection), ("stored_values", stored)):
            if needed > self.budget.remaining(name):
                raise RuntimeError("third-source shell plan exceeds remaining shared "+name)

    def origins(self):
        self.phase = "origin_contract"
        self.first_origin = first_origin_contract(self.fields, self.pg, self.algebra, self.degree, self.patch)
        self.origin_polys = {name: expression.origin_polynomials(self.first_origin["computed"])
                             for name, expression in self.sources.items()}
        self.origins, self.origin_errors = {}, {}
        for name, expression in self.sources.items():
            polynomials = self.origin_polys[name]
            # Reserve a conservative count for Taylor construction and all
            # three differentiated polynomial coefficient visits.
            count = sum(len(row)*(self.degree+1)*12 for row in polynomials.values())
            self.algebra.charge(count)
            self.origins[name] = origin_taylor(polynomials, self.degree, self.patch)
            self.origin_errors[name] = expression.inherited_origin_bounds(self.first_origin["errors"], self.patch)
            for mode in self.modes[name]:
                if mode not in self.origins[name]:
                    self.origins[name][mode] = {"coefficients": (F(0),)*(self.degree+1),
                        "coefficients_float": (0.0,)*(self.degree+1), "surrogate_truncation_bounds": (F(0),)*3,
                        "coefficient_conversion_bounds": (F(0),)*3, "error_bounds_float": (0.0,)*3,
                        "patch_radius": self.patch}
                self.origin_errors[name].setdefault(mode, (F(0),)*3)
            self.algebra.store(sum(len(row["coefficients"]) for row in self.origins[name].values()))
        summaries = {}
        for name in self.sources:
            rows = self.origins[name]
            summaries[name] = {
                "surrogate_truncation_max": [upper_float(max((row["surrogate_truncation_bounds"][j] for row in rows.values()), default=F(0))) for j in range(3)],
                "coefficient_conversion_max": [upper_float(max((row["coefficient_conversion_bounds"][j] for row in rows.values()), default=F(0))) for j in range(3)],
                "inherited_first_field_max": [upper_float(max((row[j] for row in self.origin_errors[name].values()), default=F(0))) for j in range(3)],
                "combined_source_bound_max": [upper_float(max((row["surrogate_truncation_bounds"][j]+row["coefficient_conversion_bounds"][j]+self.origin_errors[name][mode][j]
                    for mode, row in rows.items()), default=F(0))) for j in range(3)]}
        self.records["origin_contract"] = _json({"first_field_anchors": self.first_origin,
            "sources": self.origins, "inherited_first_field_bounds": self.origin_errors,
            "summary_by_family": summaries,
            "regular_derivative_orders": [0, 1, 2], "radial_variable": "s=r^2",
            "source_units": "unnormalized H_lm(x) regular coefficient F_lm(s)",
            "surrogate_and_inherited_bounds_separate": True,
            "computed_full_a0_kept": True, "chi_full_series_includes_propagated_V_a0_error": True,
            "origin_samples_use_full_same_field_PG_not_Taylor_fit": True,
            "outside_patch_FD_interpolation_bound_available": False})
        self.emit("third_sources_origin_before_use", origin_contract=self.records["origin_contract"], work=self.work())

    def exterior_setup(self):
        self.phase = "exterior_contract"
        self.exterior = _ExteriorContract(self.expressions, self.scalars, self.raw_sources,
                                          self.algebra, self.radius, self.settings)
        self.records["tail_contract"] = _json({"radius_exact": self.radius,
            "regular_derivative_orders": [0, 1, 2], "radial_variable": "s=r^2",
            "source_units": "unnormalized H_lm(x) regular coefficient F_lm(s)",
            "first_coefficient_anchors": self.exterior.anchor_records,
            "nominal_source_envelopes": {name: {mode: [row.to_json() for row in rows]
                for mode, rows in table.items()} for name, table in self.exterior.envelopes.items()},
            "inherited_coefficient_envelopes": {name: {mode: [row.to_json() for row in rows]
                for mode, rows in table.items()} for name, table in self.exterior.inherited.items()},
            "nominal_moment_error_excludes_inherited_coefficients": True,
            "Gaussian_rates_preserved": True, "exact_Fraction_radius_intervals": True,
            "central_matched_coefficients_replaced": False, "interior_FD_bound_available": False})
        self.emit("third_sources_tail_declaration", tail_contract=self.records["tail_contract"], work=self.work())

    def _project(self, values):
        count = len(self.angular.directions)*len(self.angular.modes)
        self.budget.charge("projection_products", count)
        return self.angular.project(values, max_work=max(1, count))

    def _reconstruct(self, coefficients):
        count = len(self.angular.directions)*len(self.angular.modes)
        self.budget.charge("projection_products", count)
        return self.angular.reconstruct(coefficients, max_work=max(1, count))

    def _oracle_charge(self, count):
        if self.oracle_points+count+(0 if self.exterior is None else self.exterior.points) > self.settings["max_source_points"]:
            raise RuntimeError("third-source cumulative oracle/exterior point cap exceeded")
        self.budget.charge("point_evaluations", count)
        self.oracle_points += count
        if self.exterior is not None:
            self.exterior.oracle_points = self.oracle_points

    def shell(self, radius, side):
        self._oracle_charge(len(self.angular.directions))
        uj = self.fields["u"].shell_jets(radius, self.angular, order=2, side=side)
        wj = self.fields["W1"].shell_jets(radius, self.angular, order=2, side=side)
        values = {name: [] for name in self.sources}
        for n, u, w in zip(self.angular.directions, uj, wj):
            data = self.oracle.third_point(tuple(radius*x for x in n), u_jet=u, w1_jet=w)
            values["F3"].append(_real(data["F3"], "oracle F3"))
            for i in range(3):
                values["r"+str(i)].append(_real(data["r"][i], "oracle r"))
        # Independent exact-operator expression, evaluated on the same public
        # first-field radial coefficients, is a check rather than central data.
        primitive_orders = {}
        for expression in self.sources.values():
            for key in expression.terms:
                if key[4] is not None:
                    primitive_orders[key[4]] = max(primitive_orders.get(key[4], 0), key[5])
        primitives = {key: self.scalars[key[0]].regular_jet(key[1], key[2], radius, order, side)
                      for key, order in primitive_orders.items()}
        projections, frame = {}, {"radius": radius, "side": side, "families": {}}
        self.records["shells"].append(frame)  # retained even if this frame fails
        for name, expression in self.sources.items():
            raw = self._project(values[name])
            projections[name] = raw
            reconstruction = self._reconstruct(raw)
            band = self.bands["F3" if name == "F3" else "r"]
            guards = {mode: value for mode, value in raw.items() if mode[0] > band}
            guard_values = self._reconstruct(guards)
            symbolic = _float_expression_shell(expression, radius, primitives)
            expected = self._reconstruct(symbolic)
            scale = max(1.0, *(abs(v) for v in values[name]))
            residual = max((abs(a-b) for a, b in zip(reconstruction, values[name])), default=0)/scale
            guard = max((abs(v) for v in guard_values), default=0)/scale
            closure = max((abs(a-b) for a, b in zip(expected, values[name])), default=0)/scale
            family = {"raw_projections": _json(raw), "expression_shell_coefficients": _json(symbolic),
                      "scale": scale, "reconstruction_residual": residual,
                      "guard_residual": guard, "operator_closure_residual": closure,
                      "guard_coefficients": _json(guards)}
            frame["families"][name] = family
            self.budget.charge("stored_values", len(raw))
            self.check(name+" shell reconstruction", residual, self.settings["reconstruction_tolerance"], radius=radius, side=side)
            self.check(name+" full-m guard", guard, self.settings["support_tolerance"], radius=radius, side=side)
            self.check(name+" exact operator closure", closure, self.settings["reconstruction_tolerance"], radius=radius, side=side)
        self.emit("third_sources_shell", shell_result=frame, work=self.work())
        return projections, values

    def regularize(self, radius, raw, raw_values):
        results, record = {}, {"radius": radius, "computed_field_identity": True, "families": {}}
        self.records["origin_regularizations"].append(record)
        for name in self.sources:
            coeffs, intervals = _origin_shell(self.origin_polys[name], F.from_float(radius), self.exterior.engine)
            restored = self._reconstruct(coeffs)
            scale = max(1.0, *(abs(value) for value in raw_values[name]))
            residual = max((abs(a-b) for a, b in zip(restored, raw_values[name])), default=0)/scale
            discrepancies = {mode: raw[name][mode]-coeffs.get(mode, 0.0) for mode in self.angular.modes}
            record["families"][name] = {"raw_projections": _json(raw[name]), "same_field_coefficients": _json(coeffs),
                "discrepancies": _json(discrepancies), "arithmetic_intervals": _json(intervals),
                "pointwise_identity_residual": residual, "raw_values_fitted": False}
            self.check(name+" before-use origin identity", residual, self.settings["origin_projection_tolerance"], radius=radius)
            results[name] = {mode: coeffs.get(mode, 0.0) for mode in self.modes[name]}
        # The checkpoint precedes returning replacement samples to the caller.
        self.emit("third_sources_origin_regularization", origin_result=record, work=self.work())
        return results

    def sampling(self):
        self.phase = "raw_oracle_shells"
        self.samples = {name: {mode: [] for mode in modes} for name, modes in self.modes.items()}
        self.limits = {name: {mode: {} for mode in modes} for name, modes in self.modes.items()}
        for radius in self.grid.radii:
            side = "left" if radius in self.joins else None
            raw, values = self.shell(radius, side)
            central = self.regularize(radius, raw, values) if radius <= float(self.patch) else {
                name: {mode: raw[name][mode] for mode in self.modes[name]} for name in self.sources}
            for name in self.sources:
                for mode in self.modes[name]:
                    self.samples[name][mode].append(central[name][mode])
            if radius in self.joins:
                right, _ = self.shell(radius, "right")
                trace = {"radius": radius, "left": central, "right": right,
                         "left_raw": raw, "R_trace": radius == self.grid.radius,
                         "left_origin_regularized": radius <= float(self.patch)}
                self.records["traces"].append(_json(trace))
                self.emit("third_sources_trace", trace_result=trace, work=self.work())
                if radius != self.grid.radius:
                    for name in self.sources:
                        for mode in self.modes[name]:
                            self.limits[name][mode][radius] = central[name][mode], right[name][mode]
                else:
                    self.outer_trace_gate(right)

    def outer_trace_gate(self, raw):
        self.phase = "exact_radius_exterior_trace"
        exterior = self.exterior.evaluate(self.radius)
        for name in self.sources:
            restored = {mode: _real(self.grid.radius**mode[0]*exterior[name].get(mode,
                            {"values": (0.0,)*3})["values"][0], "exterior shell") for mode in self.modes[name]}
            a, b = self._reconstruct(restored), self._reconstruct(raw[name])
            scale = max(1.0, *(abs(value) for value in b))
            residual = max((abs(x-y) for x, y in zip(a, b)), default=0)/scale
            self.check(name+" exterior right trace", residual, self.settings["reconstruction_tolerance"], radius=self.grid.radius,
                       right_oracle_coefficients=raw[name], exterior_coefficients=restored)

    def external_providers(self):
        """One optional factory call, after all legacy source/trace gates.

        Only public first-field diagnostics and the existing exact closure
        are supplied. No inverse or second closure is constructed here.
        Validate the complete provider set before constructing any specs.
        """
        self.phase = "external_provider_factory"
        bundle = self.exterior_factory(
            expressions=self.expressions,
            first_diagnostics={"u": self.fields["u"].diagnostics(),
                               "W1": self.fields["W1"].diagnostics()},
            first_pg_sources=MappingProxyType(dict(self.raw_sources)),
            coefficient_anchor_records=self.exterior.anchor_records,
            source_modes=MappingProxyType(dict(self.modes)), radius_exact=self.radius,
            legacy_source_jets=self.exterior.evaluate, budget=self.budget,
            progress=self.progress)
        if not isinstance(bundle, Mapping) or not {"providers", "records", "work_statistics"} <= set(bundle):
            raise TypeError("exterior factory must return providers, records, and work_statistics")
        if not callable(bundle["work_statistics"]):
            raise TypeError("factory work_statistics must be callable")
        if not isinstance(bundle["records"], Mapping) or bundle["records"].get("passed") is not True:
            raise ValueError("exterior factory must complete its structural and identity gates before attachment")
        providers = bundle["providers"]
        if not isinstance(providers, Mapping) or set(providers) != set(self.sources):
            raise ValueError("factory must return all four source-family providers")
        methods = ("outside_response_regular_jet", "origin_shift", "algebraic_response_terms",
                   "response_error_bounds", "remainder_response_regular_jet",
                   "response_remainder_derivative", "source_regular_jet", "weighted_outer_bounds",
                   "provenance", "envelope_records")
        for name, provider in providers.items():
            if (not isinstance(provider.radius_exact, F) or provider.radius_exact != self.radius
                    or _real(provider.radius, "factory provider radius", True) != self.grid.radius):
                raise ValueError("factory provider has the wrong exact exterior anchor")
            if tuple(provider.mode_keys) != tuple(self.modes[name]):
                raise ValueError("factory provider must retain the complete ordered source mode set")
            if any(not callable(getattr(provider, method, None)) for method in methods):
                raise TypeError("factory provider lacks the complete residual protocol")
        self.external_bundle = bundle
        self.records["external_provider_factory"] = _json(bundle["records"])
        self.emit("third_sources_external_providers", factory_result=self.records["external_provider_factory"],
                  work=self.work())
        return dict(providers)

    def specs(self):
        supplied = None if self.exterior_factory is None else self.external_providers()
        self.phase = "source_spec_attachment"
        specs, providers = {}, {}
        for name in self.sources:
            modes = self.modes[name]
            zero = lambda: tuple(GaussianEnvelope({}) for _ in range(3))
            envelopes = {mode: self.exterior.envelopes[name].get(mode, zero()) for mode in modes}
            inherited = {mode: self.exterior.inherited[name].get(mode, zero()) for mode in modes}
            def callback(row, source_name=name):
                self.emit("third_sources_provider", source=source_name, provider_event=row)
            provenance = {"family": name, "original_recursion": True, "computed_first_fields_central": True,
                          "source_units": "r^l F_lm(r^2) H_lm(n)", "core_FD_interpolation_bound_available": False,
                          "origin_coefficients_fitted": False, "error_ledgers_separate": True}
            if supplied is None:
                provider = LocalizedExteriorTail(self.radius, modes, self.exterior.callback(name, modes), envelopes,
                    coefficient_error_envelopes=inherited, source_provenance=provenance,
                    progress=callback, **self.provider_options)
            else:
                provider = supplied[name]
                provenance = {**provenance, "external_provider_factory": True,
                              "legacy_exterior_used_for_source_checks_only": True}
            outer = provider.weighted_outer_bounds()
            origins = {mode: OriginSeries(float(self.patch), self.origins[name][mode]["coefficients_float"],
                                          self.origins[name][mode]["error_bounds_float"]) for mode in modes}
            specs[name] = ScalarSourceSpec(self.samples[name], origins,
                ExteriorSource(self.grid.radius, {}, outer), residual_policy="exact_correction",
                source_limits=self.limits[name], residual_provider=provider, provenance=provenance)
            providers[name] = provider
        self.providers = providers
        self.records["provider_declarations"] = {name: {"provenance": provider.provenance(),
            "nominal": provider.envelope_records(), "inherited": provider.envelope_records(inherited=True)}
            for name, provider in providers.items()}
        return specs

    def point_sources(self, point, *, side=None):
        point = tuple(_real(value, "point coordinate") for value in point)
        if len(point) != 3 or side not in (None, "left", "right"):
            raise ValueError("point_sources requires a Cartesian triple and explicit valid side")
        radius = sqrt(fsum(x*x for x in point))
        if radius in self.joins and side is None:
            raise ValueError("point_sources requires side at patch, source joins, and R")
        self._oracle_charge(1)
        return self.oracle.third_point(point,
            u_jet=self.fields["u"].jet(point, order=2, side=side),
            w1_jet=self.fields["W1"].jet(point, order=2, side=side))

    def run(self):
        self.validate()
        self.structure()
        self.preflight()
        self.origins()
        self.exterior_setup()
        self.sampling()
        specs = self.specs()
        self.records["passed"] = True
        self.records["errors"] = {"origin": "surrogate Taylor/conversion and inherited first-field bounds are separate",
            "tail": "nominal midpoint/evaluation errors and inherited matched-coefficient bounds are separate",
            "outside_origin_interior_FD_interpolation_error_certified": False,
            "raw_oracle_arithmetic_error_certified": False,
            "structural_tolerance_is_not_an_energy_error_bound": True,
            "u3_W2_or_H6_numerically_evaluated": False}
        if self.exterior_factory is not None:
            self.records["errors"]["tail"] = "external provider nominal quadrature/evaluation errors and inherited matched-coefficient bounds are separate"
        self.records["work"] = self.work()
        records = _json(self.records)
        self.emit("third_sources_completed", source_result=records)
        return {"passed": True, "F3_spec": specs["F3"], "r_specs": tuple(specs["r"+str(i)] for i in range(3)),
                "point_sources": self.point_sources, "records": records,
                "origin_contract": records["origin_contract"], "tail_contract": records["tail_contract"],
                "support": records["support"], "errors": records["errors"],
                "providers": MappingProxyType(self.providers),
                "work_statistics": self.work}


def prepare_third_sources(grid, angular, *, oracle, first_fields, first_pg_sources,
                          origin_degree, source_bands, tail_options, budget, progress=None,
                          exterior_factory=None):
    """Prepare actual u3/W2 sources without solving either inverse.

    first_fields={'u': ScalarField, 'v': ScalarField, 'W1': YorkField}; v is
    retained by the caller but not used by F3/r. first_pg_sources={'u': PG,
    'v': PG, 'b1': (PG,PG,PG)} declares original raw sources, never targets
    substituted for computed fields. Different source/first radial N is fine;
    R and the physical origin patch agree. Declare the patch and all first
    joins in grid.breakpoints. source_bands={'F3':L,'r':Lr,'guard':Lg}, with
    angular.ell_max=Lg strictly larger than L,Lr. Actual exact expression
    support must fit, and every raw full-m guard/reconstruction must pass.

    tail_options={'provider':{absolute_tolerance,relative_tolerance,...},
                  'assembly':{...documented defaults...}}. No moment accuracy
    defaults are inferred from an uncomputed physical error budget.

    Returned live specs/providers/callable are separate from JSON records.
    passed covers structural source assembly only. Failures emit complete
    partial records and provenance then raise; no partial specs are returned.
    point_sources(point,*,side=None) always calls the original oracle on the
    computed first fields and requires a side at patch/joins/R.

    Optional exterior_factory is called exactly once after the legacy shell
    and R-trace gates, before any source spec is attached. It receives the
    same expressions/LinearFields, public first diagnostics and original PG
    sources, complete coefficient-anchor records, source modes/exact radius,
    the legacy continuation callable for explicit comparisons, shared budget
    and progress callback. Its four lazy providers replace only the moment
    backend. A None factory preserves the archived default path.
    """
    preparation = None
    try:
        preparation = _Preparation(grid, angular, oracle, first_fields, first_pg_sources,
                                   origin_degree, source_bands, tail_options, budget, progress, exterior_factory)
        return preparation.run()
    except Exception as exc:
        failure = {"passed": False, "phase": "configuration" if preparation is None else preparation.phase,
                   "exception": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc(),
                   "partial_records": {} if preparation is None else preparation.records}
        if preparation is not None:
            try:
                failure["work"] = preparation.work()
            except Exception as work_error:
                failure["work_record_error"] = type(work_error).__name__+": "+str(work_error)
        if progress is not None:
            try:
                progress({"stage": "third_sources_failure", "failure_result": _json(failure)})
            except Exception:
                pass  # Preserve the original cap/accuracy failure or interrupt.
        raise
