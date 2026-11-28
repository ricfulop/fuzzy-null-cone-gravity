"""Exact collected exterior F3/r sources, without constructing any inverse.

The regular H_lm(x) coefficient is
  A(r) exp(-r*r/2) + E(r) exp(-3*r*r/2)
                         + U(r) exp(-r*r/2) U0(r),
where U0(r)=integral_r^infinity exp(-t*t) dt and A/E/U are finite,
signed Laurent polynomials with exact Fraction coefficients. The complete
COMPUTED Laurent matching coefficients are central. Exact beta-one PG
remainders are substituted and merged before absolute values are taken.

FirstExteriorCatalog.from_diagnostics reads data, not field objects.
build_third_expression_catalog invokes the archived third_expressions ONCE
using explicit typed mode metadata. collect_third_exterior accepts that
already-built expression output, exact PG profiles, and explicit independent
coefficient-error anchors; it never silently repeats closure or an inverse.

profiles: {name: {'beta': Fraction(1),
                  'profiles': {(ell,m): {s_power: Fraction}},
                  'provenance': JSON}}, name in u,V0,V1,V2. Empty profiles
are allowed. Anchors: {(name,ell,m,p,0):
 {'computed_coefficient': Fraction, 'absolute_error_bound': Fraction or None,
  'provenance': JSON}}. A missing bound is UNAVAILABLE, not zero. An anchor
with zero central coefficient still contributes its independent sensitivity.

Every family retains its original expression modes, even after cancellation.
family.weighted_derivative(mode,k,order) means D_r^order[r^k F_lm(r*r)];
family.regular_derivative uses D_s, s=r*r. Unknown modes are rejected.
Inherited errors are separate signed maps per independent coefficient ID.
They are never combined into nominal quadrature acceptance.

Construction/derivative compilation is exact algebra only. Optional later
source_regular_jets(Fraction_radius,order=2) evaluates ONLY one family with
directed Decimal intervals. It requires u0_enclosure(radius)->
 {'radius_exact': Fraction or rational string, 'lower_decimal': str,
  'upper_decimal': str, 'provenance': JSON}; no provider is constructed here.
The supplied U0 enclosure is a mathematical input contract, not inferred
from samples. Its internal work must be separately bounded by its owner.

No import-time construction, fixture targets, production HEAT/Fourier,
geometry reconstruction, scalar/York solve, moment quadrature, or F4 logic.
"""

from collections import OrderedDict
from collections.abc import Mapping
from dataclasses import dataclass, field
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction
import json
from math import isfinite, nextafter, inf
from types import MappingProxyType
import traceback

from localized_exterior_reference import GaussianEnvelope
from spherical_origin_reference import LinearField, SourceAlgebra, third_expressions


class CollectedExteriorLimitError(RuntimeError):
    """A declared finite resource ceiling, distinct from an algebra/domain error."""
    bounded_resource_failure = True

    def __init__(self, resource, count, limit, phase):
        self.resource, self.count, self.limit, self.phase = resource, count, limit, phase
        super().__init__("collected exterior exceeds " + resource)

    def metadata(self):
        return {"resource": self.resource, "requested_count": self.count,
                "limit": self.limit, "phase": self.phase}


def _integer(value, name, minimum=None, maximum=None):
    if type(value) is not int or (minimum is not None and value < minimum) or (
            maximum is not None and value > maximum):
        raise ValueError(name + " is outside its declared integer range")
    return value


def _integer_string(value, name):
    """Bound before conversion; no decimal exponent or global int-setting change."""
    sign = 1
    if value[:1] in ("+", "-"):
        sign = -1 if value[0] == "-" else 1
        value = value[1:]
    if not value or len(value) > 5000 or any(c < "0" or c > "9" for c in value):
        raise ValueError(name + " requires a bounded integer string")
    result = 0
    for start in range(0, len(value), 256):
        part = value[start:start+256]
        result = result*10**len(part)+int(part)
        if result.bit_length() > 16384:
            raise ValueError(name + " exceeds the hard rational bit cap")
    return sign*result


def _fraction_json(value):
    """Lossless JSON even when Python limits decimal conversion of large ints."""
    try:
        return str(value)
    except ValueError:
        return {"encoding": "fraction_hex", "numerator_hex": hex(value.numerator),
                "denominator_hex": hex(value.denominator)}


def _exact(value, name="coefficient", strings=False):
    if strings and isinstance(value, str):
        if len(value) > 10003:
            raise ValueError(name + " rational string is too long")
        parts = value.split("/")
        if len(parts) not in (1, 2):
            raise ValueError(name + " must be an integer or numerator/denominator string")
        numerator = _integer_string(parts[0], name)
        denominator = 1 if len(parts) == 1 else _integer_string(parts[1], name)
        if not denominator:
            raise ValueError(name + " has zero denominator")
        value = Fraction(numerator, denominator)
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise TypeError(name + " must be an exact integer/Fraction")
    value = Fraction(value)
    if max(abs(value.numerator).bit_length(), value.denominator.bit_length()) > 16384:
        raise ValueError(name + " exceeds the hard rational bit cap")
    return value


def _binary(value):
    if isinstance(value, bool) or not isinstance(value, (int, float, Fraction)):
        raise TypeError("computed matching coefficient must be real")
    if isinstance(value, float):
        if not isfinite(value):
            raise ValueError("nonfinite computed matching coefficient")
        return Fraction.from_float(value)
    return _exact(value, "computed matching coefficient")


def _mode(value):
    if not isinstance(value, tuple) or len(value) != 2:
        raise TypeError("mode must be an (ell,m) tuple")
    ell, m = value
    _integer(ell, "ell", 0, 16)
    _integer(m, "m", -ell, ell)
    return value


def _freeze_json(value):
    # JSON round-trip rejects arbitrary live objects and nonfinite floats.
    value = json.loads(json.dumps(value, allow_nan=False))
    def freeze(item):
        if isinstance(item, dict):
            return MappingProxyType({k: freeze(v) for k, v in item.items()})
        if isinstance(item, list):
            return tuple(freeze(v) for v in item)
        return item
    return freeze(value)


def _json(value):
    if isinstance(value, Fraction):
        return _fraction_json(value)
    if isinstance(value, Mapping):
        if all(isinstance(k, str) for k in value):
            return {k: _json(v) for k, v in value.items()}
        return [{"key": _json(k), "value": _json(v)} for k, v in value.items()]
    if isinstance(value, (tuple, list)):
        return [_json(v) for v in value]
    if isinstance(value, float) and not isfinite(value):
        raise ValueError("nonfinite diagnostic")
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError("nonserializable collected exterior diagnostic")


@dataclass(frozen=True)
class ScalarExteriorCatalog:
    """Data only: no field evaluation, inverse object, or fitted coefficients."""
    mode_keys: tuple
    exterior_modes: Mapping
    alpha: Fraction
    radius_exact: Fraction

    def __post_init__(self):
        modes = tuple(_mode(mode) for mode in self.mode_keys)
        if len(set(modes)) != len(modes) or len(modes) > 289:
            raise ValueError("duplicate or excessive catalogue modes")
        if not isinstance(self.exterior_modes, Mapping) or set(self.exterior_modes) != set(modes):
            raise ValueError("catalogue must explicitly contain every exterior mode")
        rows = {}
        for mode in modes:
            row = {}
            for pair, value in self.exterior_modes[mode].items():
                if not isinstance(pair, tuple) or len(pair) != 2:
                    raise ValueError("exterior coefficient key must be (p,q)")
                p, q = pair
                _integer(p, "exterior power", -256, 256)
                if q != 0 or type(q) is not int:
                    raise ValueError("beta-one first catalogue does not support log terms")
                # Retain explicit zero slots; error anchors can also add zero slots.
                row[p, q] = _binary(value)
            rows[mode] = MappingProxyType(row)
        radius = _exact(self.radius_exact, "catalogue radius")
        if radius <= 0 or not isfinite(float(radius)) or Fraction.from_float(float(radius)) != radius:
            raise ValueError("catalogue radius must equal its positive binary64 anchor")
        alpha = _exact(self.alpha, "inverse alpha")
        if alpha <= 0:
            raise ValueError("inverse alpha must be positive")
        object.__setattr__(self, "mode_keys", tuple(sorted(modes)))
        object.__setattr__(self, "exterior_modes", MappingProxyType(rows))
        object.__setattr__(self, "alpha", alpha)
        object.__setattr__(self, "radius_exact", radius)


@dataclass(frozen=True)
class FirstExteriorCatalog:
    radius_exact: Fraction
    scalars: Mapping
    provenance: Mapping

    def __post_init__(self):
        names = {"u", "V0", "V1", "V2", "chi"}
        if not isinstance(self.scalars, Mapping) or set(self.scalars) != names:
            raise ValueError("catalogue requires u,V0,V1,V2,chi exactly")
        radius = _exact(self.radius_exact, "catalogue radius")
        rows = {}
        for name in sorted(names):
            row = self.scalars[name]
            if not isinstance(row, ScalarExteriorCatalog) or row.radius_exact != radius:
                raise ValueError("inconsistent scalar catalogue/radius")
            expected = Fraction(1, 8) if name == "u" else Fraction(1)
            if row.alpha != expected:
                raise ValueError("third-source catalogue requires C for u and P for V/chi")
            rows[name] = row
        object.__setattr__(self, "radius_exact", radius)
        object.__setattr__(self, "scalars", MappingProxyType(rows))
        object.__setattr__(self, "provenance", _freeze_json(self.provenance))

    @classmethod
    def from_diagnostics(cls, first_fields, *, provenance):
        """Capture pinned JSON diagnostics; stored v is intentionally unused."""
        if not isinstance(first_fields, Mapping):
            raise TypeError("first_fields must be a diagnostics mapping")
        york = first_fields["W1"]
        vector = tuple(york["first_inverse"])
        if len(vector) != 3:
            raise ValueError("three first-inverse diagnostic components are required")
        records = {"u": first_fields["u"], "chi": york["second_inverse"],
                   **{"V"+str(i): row for i, row in enumerate(vector)}}
        scalars = {}
        for name, record in records.items():
            base = record["base"]
            if record["residual_policy"] != "exact_correction":
                raise ValueError("catalogue requires explicit corrected first fields")
            inverse = "C" if name == "u" else "P"
            if record["inverse"] != inverse or base["inverse"] != inverse:
                raise ValueError("inconsistent recorded inverse convention")
            if base.get("harmonic_convention") != "unnormalized_real_H_lm":
                raise ValueError("catalogue harmonic normalization mismatch")
            radius = _binary(base["radius"])
            modes = tuple(_mode(tuple(row["mode"])) for row in base["rows"])
            if base["mode_count"] != len(modes):
                raise ValueError("recorded mode count mismatch")
            exterior = {}
            for row in record["exterior"]:
                mode = _mode(tuple(row["mode"]))
                if mode in exterior:
                    raise ValueError("duplicate exterior mode record")
                terms = {}
                for item in row["terms"]:
                    key = item["p"], item["q"]
                    if key in terms:
                        raise ValueError("duplicate exterior power record")
                    terms[key] = _binary(item["coefficient"])
                exterior[mode] = terms
            alpha = Fraction(1, 8) if inverse == "C" else Fraction(1)
            scalars[name] = ScalarExteriorCatalog(modes, exterior, alpha, radius)
        return cls(scalars["u"].radius_exact, scalars, provenance)


@dataclass(frozen=True)
class _ModeOnlyScalar:
    mode_keys: tuple


@dataclass(frozen=True)
class _ModeOnlyYork:
    V: tuple
    chi: _ModeOnlyScalar


def build_third_expression_catalog(algebra, local, catalog):
    """One exact closure using public formulas and explicit mode-only metadata.

    The existing third_expressions reads only mode_keys, V and chi. These
    records deliberately have no evaluation methods or inverse state.
    Every call performs one closure; callers retain/reuse its returned value.
    """
    if not isinstance(algebra, SourceAlgebra) or not isinstance(catalog, FirstExteriorCatalog):
        raise TypeError("explicit SourceAlgebra and FirstExteriorCatalog required")
    rows = catalog.scalars
    modes = {"u": _ModeOnlyScalar(rows["u"].mode_keys),
             "W1": _ModeOnlyYork(tuple(_ModeOnlyScalar(rows["V"+str(i)].mode_keys) for i in range(3)),
                                 _ModeOnlyScalar(rows["chi"].mode_keys))}
    return third_expressions(algebra, local, modes)


class _Work:
    REQUIRED = ("max_exact_operations", "max_interval_operations", "max_stored_terms",
                "max_terms_per_map", "max_cached_radii", "max_point_evaluations")

    def __init__(self, budget, caps):
        defaults = {"precision": 64, "max_derivative_order": 4,
                    "max_abs_power": 256, "max_coefficient_bits": 16384}
        if not isinstance(caps, Mapping) or any(k not in caps for k in self.REQUIRED):
            raise ValueError("all finite collection work caps must be explicit")
        if set(caps)-set(defaults)-set(self.REQUIRED):
            raise ValueError("unknown collection cap")
        limits = {**defaults, **caps}
        for key, value in limits.items():
            _integer(value, key, 1)
        if not 32 <= limits["precision"] <= 128 or not 4 <= limits["max_derivative_order"] <= 8:
            raise ValueError("precision/order outside supported finite range")
        if limits["max_abs_power"] > 256 or limits["max_coefficient_bits"] > 16384:
            raise ValueError("power/coefficient cap exceeds hard bound")
        self.budget, self.limits = budget, MappingProxyType(limits)
        self.counts = {name: 0 for name in ("exact_operations", "interval_operations",
                                          "stored_terms", "point_evaluations")}
        self.phase = "validation"
        self.u0_queries = self.cache_hits = 0

    def charge(self, name, count=1):
        _integer(count, "work count", 0)
        needed = self.counts[name]+count
        limit = self.limits["max_"+name]
        if needed > limit:
            raise CollectedExteriorLimitError(name, needed, limit, self.phase)
        category = {"exact_operations": "exact_products", "interval_operations": "exact_products",
                    "stored_terms": "stored_values", "point_evaluations": "point_evaluations"}[name]
        if count > self.budget.remaining(category):
            raise CollectedExteriorLimitError("shared_"+category, count,
                                             self.budget.remaining(category), self.phase)
        self.budget.charge(category, count)
        self.counts[name] = needed

    def coefficient(self, value):
        value = _exact(value)
        if max(abs(value.numerator).bit_length(), value.denominator.bit_length()) > self.limits["max_coefficient_bits"]:
            raise CollectedExteriorLimitError("coefficient_bits", max(abs(value.numerator).bit_length(),
                value.denominator.bit_length()), self.limits["max_coefficient_bits"], self.phase)
        return value

    def power(self, value):
        _integer(value, "Laurent power")
        if abs(value) > self.limits["max_abs_power"]:
            raise CollectedExteriorLimitError("abs_power", abs(value), self.limits["max_abs_power"], self.phase)
        return value

    def size(self, size):
        if size > self.limits["max_terms_per_map"]:
            raise CollectedExteriorLimitError("terms_per_map", size, self.limits["max_terms_per_map"], self.phase)

    def snapshot(self):
        return {**self.counts, "caps": dict(self.limits), "phase": self.phase,
                "u0_queries": self.u0_queries, "cache_hits": self.cache_hits,
                "shared": self.budget.snapshot(),
                "units": "coefficient visits/scatters and directed interval operations; not CPU instructions",
                "external_u0_internal_work_included": False}


def _put(work, out, power, value):
    work.charge("exact_operations")
    power = work.power(power)
    value = work.coefficient(out.get(power, Fraction(0))+value)
    if value:
        out[power] = value
        work.size(len(out))
    else:
        out.pop(power, None)


def _poly(work, row):
    if not isinstance(row, Mapping):
        raise TypeError("Laurent polynomial must be a power->Fraction mapping")
    out = {}
    for power, value in row.items():
        _put(work, out, power, work.coefficient(value))
    work.charge("stored_terms", len(out))
    return MappingProxyType(dict(sorted(out.items())))


def _linear(work, *parts):
    """Exact sum of (polynomial, scale, integer power shift)."""
    out = {}
    for poly, scale, shift in parts:
        scale, shift = work.coefficient(scale), work.power(shift)
        for power, value in poly.items():
            _put(work, out, power+shift, scale*value)
    return out


def _differentiate_poly(work, poly, variable):
    out = {}
    for power, value in poly.items():
        if power:
            factor, shift = (Fraction(power, 2), -2) if variable == "s" else (Fraction(power), -1)
            _put(work, out, power+shift, factor*value)
    return out


@dataclass(frozen=True)
class CollectedRadial:
    """Immutable signed coefficients in the three fixed radial basis functions."""
    A: Mapping
    E: Mapping
    U: Mapping
    _work: object = field(repr=False, compare=False)

    def __post_init__(self):
        for name in ("A", "E", "U"):
            object.__setattr__(self, name, _poly(self._work, getattr(self, name)))

    def shifted(self, power):
        work = self._work
        return CollectedRadial(*(_linear(work, (row, 1, power)) for row in (self.A, self.E, self.U)), work)

    def scaled(self, coefficient):
        work = self._work
        return CollectedRadial(*(_linear(work, (row, coefficient, 0)) for row in (self.A, self.E, self.U)), work)

    def _derivative_once(self, variable):
        w = self._work
        a, e, u = (_differentiate_poly(w, row, variable) for row in (self.A, self.E, self.U))
        if variable == "s":
            a = _linear(w, (a, 1, 0), (self.A, Fraction(-1, 2), 0))
            e = _linear(w, (e, 1, 0), (self.E, Fraction(-3, 2), 0), (self.U, Fraction(-1, 2), -1))
            u = _linear(w, (u, 1, 0), (self.U, Fraction(-1, 2), 0))
        else:
            a = _linear(w, (a, 1, 0), (self.A, -1, 1))
            e = _linear(w, (e, 1, 0), (self.E, -3, 1), (self.U, -1, 0))
            u = _linear(w, (u, 1, 0), (self.U, -1, 1))
        return CollectedRadial(a, e, u, w)

    def derivative(self, order=1, *, variable="r"):
        _integer(order, "derivative order", 0, self._work.limits["max_derivative_order"])
        if variable not in ("r", "s"):
            raise ValueError("derivative variable must be r or s")
        result = self
        for _ in range(order):
            result = result._derivative_once(variable)
        return result

    def absolute_envelope(self):
        """Basic positive bound using U0(r)<=exp(-r²)/(2r), r>0.

        Signed A/E/U terms were collected first. This bound can still lose
        cancellation between E and U; no quadrature sufficiency is asserted.
        """
        terms = {}
        w = self._work
        for row, beta, shift, factor in ((self.A, Fraction(1, 2), 0, Fraction(1)),
                                        (self.E, Fraction(3, 2), 0, Fraction(1)),
                                        (self.U, Fraction(3, 2), -1, Fraction(1, 2))):
            for power, value in row.items():
                w.charge("exact_operations")
                key = beta, w.power(power+shift)
                terms[key] = w.coefficient(terms.get(key, Fraction(0))+factor*abs(value))
                w.size(len(terms))
        w.charge("stored_terms", len(terms))
        return GaussianEnvelope(terms)

    def to_json(self):
        return {name: [{"power": p, "coefficient": _fraction_json(c)} for p, c in getattr(self, name).items()]
                for name in ("A", "E", "U")}


@dataclass(frozen=True)
class _FirstRadial:
    """Private regular first-field basis L + E exp(-r²) + U U0(r)."""
    L: Mapping
    E: Mapping
    U: Mapping
    work: object = field(repr=False, compare=False)

    def __post_init__(self):
        for name in ("L", "E", "U"):
            object.__setattr__(self, name, _poly(self.work, getattr(self, name)))

    def combine(self, other, factor=1, shift=0):
        if self.work is not other.work:
            raise TypeError("mixed collection work owners")
        return _FirstRadial(*(_linear(self.work, (a, 1, 0), (b, factor, shift))
                              for a, b in zip((self.L, self.E, self.U), (other.L, other.E, other.U))), self.work)

    def scaled(self, factor=1, shift=0):
        return _FirstRadial(*(_linear(self.work, (row, factor, shift))
                              for row in (self.L, self.E, self.U)), self.work)

    def ds(self):
        w = self.work
        l, e, u = (_differentiate_poly(w, row, "s") for row in (self.L, self.E, self.U))
        e = _linear(w, (e, 1, 0), (self.E, -1, 0), (self.U, Fraction(-1, 2), -1))
        return _FirstRadial(l, e, u, w)


def _zero_first(work):
    return _FirstRadial({}, {}, {}, work)


def _first_moments(work, profiles):
    """Finite exact U_n recurrence. No evaluation of U0 or exp occurs."""
    cache = {0: _FirstRadial({}, {}, {0: Fraction(1)}, work),
             1: _FirstRadial({}, {0: Fraction(1, 2)}, {}, work)}
    def moment(n):
        _integer(n, "PG moment order", 0, 68)
        if n not in cache:
            for k in range(2, n+1):
                if k not in cache:
                    leading = _FirstRadial({}, {k-1: Fraction(1, 2)}, {}, work)
                    cache[k] = leading.combine(cache[k-2], Fraction(k-1, 2))
        return cache[n]
    result = {}
    for name, modes in profiles.items():
        for mode, poly in modes.items():
            ell, _ = mode
            values = []
            for offset in (1, 3, 2*ell+2, 2*ell+4):
                value = _zero_first(work)
                for k, c in poly.items():
                    value = value.combine(moment(2*k+offset), c)
                values.append(value)
            result[name, *mode] = tuple(values)
    return result


def _profiles(work, supplied, catalog):
    if not isinstance(supplied, Mapping) or set(supplied) != {"u", "V0", "V1", "V2"}:
        raise ValueError("exact PG profiles require u,V0,V1,V2 exactly")
    profiles, provenance = {}, {}
    for name, record in supplied.items():
        if _exact(record["beta"], "PG beta") != 1:
            raise ValueError("collected three-factor basis requires beta-one first PG sources")
        table = record["profiles"]
        if not isinstance(table, Mapping):
            raise TypeError("PG profiles must be a mode->s-polynomial mapping")
        rows = {}
        for mode, poly in table.items():
            mode = _mode(mode)
            if mode not in catalog.scalars[name].mode_keys:
                raise ValueError("PG source mode omitted from computed catalogue")
            if not isinstance(poly, Mapping):
                raise TypeError("regular PG profile must be a polynomial mapping")
            checked = {}
            for k, c in poly.items():
                _integer(k, "PG radial polynomial power", 0, 32)
                if 2*mode[0]+2*k+4 > 68:
                    raise ValueError("PG profile exceeds supported exact moment order68")
                _put(work, checked, k, work.coefficient(c))
            rows[mode] = _poly(work, checked)
        profiles[name] = MappingProxyType(rows)
        provenance[name] = _freeze_json(record.get("provenance", {}))
    return MappingProxyType(profiles), MappingProxyType(provenance)


def _primitive_forms(work, catalog, profiles, algebra):
    moments = _first_moments(work, profiles)
    zero = _zero_first(work)
    empty = (zero, zero, zero, zero)
    forms, expected = {}, {}
    for name in ("u", "V0", "V1", "V2"):
        scalar = catalog.scalars[name]
        for mode in scalar.mode_keys:
            ell, _ = mode
            B, _, T, _ = moments.get((name, *mode), empty)
            rem = B.combine(T, -1, -2*ell-1).scaled(scalar.alpha/Fraction(2*ell+1))
            laurent = {(-p-ell): c for (p, _), c in scalar.exterior_modes[mode].items()}
            forms[name, *mode] = _FirstRadial(laurent, rem.E, rem.U, work)
            # Symbolic ideal coefficient, multiplying sqrt(pi). Used ONLY
            # to identify uncertainty slots absent from a zero nominal map.
            target = scalar.alpha*T.U.get(0, Fraction(0))/Fraction(2*(2*ell+1))
            if target:
                expected[name, *mode, ell+1, 0] = target
    # h=div V. Use exact real-harmonic derivative channels, retaining both
    # branches and the source's vector-component index. No axis assumption.
    chi_moments = {}
    for axis in range(3):
        name = "V"+str(axis)
        for mode in catalog.scalars[name].mode_keys:
            ell, magnetic = mode
            B, C, T, T1 = moments.get((name, *mode), empty)
            if not any(row.E or row.U for row in (B, C, T, T1)):
                continue  # Exactly zero Gaussian remainder; Laurent part stays.
            d = 2*ell+1
            for branch in ("lower", "upper"):
                if branch == "lower" and ell == 0:
                    continue
                if branch == "lower":
                    bh = C.combine(B, -1, 2).scaled(Fraction(1, 2*d))
                    th = T.combine(B, -1, d).scaled(Fraction(1, d*d))
                else:
                    bh = T.scaled(1, -d).combine(B, -1).scaled(Fraction(1, d))
                    th = T1.combine(T, -1, 2).scaled(Fraction(1, 2))
                alpha = catalog.scalars[name].alpha
                for output, angular in algebra.derivative_channels(ell, magnetic, axis, branch).items():
                    old_b, old_t = chi_moments.get(output, (zero, zero))
                    chi_moments[output] = (old_b.combine(bh, alpha*angular),
                                           old_t.combine(th, alpha*angular))
                    # Phi=P^2 f: both trace levels survive. Its derivative
                    # has physical radial power p=1-ell-nu on either branch.
                    for nu, coefficient in (
                            (1-2*ell, T.U.get(0, Fraction(0))/Fraction(4*d*(2*ell-1))),
                            (-2*ell-1, -T1.U.get(0, Fraction(0))/Fraction(4*d*(2*ell+3)))):
                        factor = 1+Fraction(nu, d) if branch == "lower" else Fraction(nu)
                        identifier = ("chi", *output, 1-ell-nu, 0)
                        work.charge("exact_operations")
                        value = work.coefficient(expected.get(identifier, Fraction(0))
                            +alpha*catalog.scalars["chi"].alpha*angular*factor*coefficient)
                        if value:
                            expected[identifier] = value
                        else:
                            expected.pop(identifier, None)
    chi = catalog.scalars["chi"]
    for mode, (B, T) in chi_moments.items():
        if mode not in chi.mode_keys and (B.E or B.U or T.E or T.U):
            raise ValueError("computed chi catalogue omits a nonzero exact PG derivative channel")
    if any((identifier[1], identifier[2]) not in chi.mode_keys
           for identifier in expected if identifier[0] == "chi"):
        raise ValueError("computed chi catalogue omits a nonzero ideal Laurent uncertainty channel")
    for mode in chi.mode_keys:
        ell, _ = mode
        B, T = chi_moments.get(mode, (zero, zero))
        rem = B.combine(T, -1, -2*ell-1).scaled(chi.alpha/Fraction(2*ell+1))
        laurent = {(-p-ell): c for (p, _), c in chi.exterior_modes[mode].items()}
        forms["chi", *mode] = _FirstRadial(laurent, rem.E, rem.U, work)
    work.charge("stored_terms", len(expected))
    return forms, MappingProxyType(expected)


def _anchors(work, supplied, catalog, expected):
    if supplied is None:
        supplied = {}
    if not isinstance(supplied, Mapping):
        raise TypeError("coefficient_error_anchors must be an explicit mapping or None")
    bounds, provenance, slots = {}, {}, {}
    for name, scalar in catalog.scalars.items():
        for mode in scalar.mode_keys:
            slots[name, *mode] = set()
            for p, q in scalar.exterior_modes[mode]:
                identifier = (name, *mode, p, q)
                bounds[identifier] = None
                slots[name, *mode].add(identifier)
    # Expected nonzero ideal powers are uncertainty parameters even if the
    # computed map and caller's anchor table both omit them. No ideal value
    # is ever inserted into the nominal matching coefficients.
    for identifier in expected:
        name, ell, magnetic, _, _ = identifier
        bounds.setdefault(identifier, None)
        slots[name, ell, magnetic].add(identifier)
    for identifier, record in supplied.items():
        if not isinstance(identifier, tuple) or len(identifier) != 5:
            raise TypeError("anchor ID must be (name,ell,m,p,0)")
        name, ell, magnetic, p, q = identifier
        mode = _mode((ell, magnetic))
        work.power(p)
        if type(q) is not int or q != 0 or name not in catalog.scalars:
            raise ValueError("unsupported anchor primitive or log power")
        scalar = catalog.scalars[name]
        if mode not in scalar.mode_keys:
            raise ValueError("anchor mode is outside the full computed catalogue")
        if not isinstance(record, Mapping) or "computed_coefficient" not in record or "absolute_error_bound" not in record:
            raise ValueError("anchor needs explicit computed coefficient and bound/None")
        central = work.coefficient(record["computed_coefficient"])
        if central != scalar.exterior_modes[mode].get((p, q), Fraction(0)):
            raise ValueError("anchor would replace a computed matching coefficient")
        bound = record["absolute_error_bound"]
        if bound is not None:
            bound = work.coefficient(bound)
            if bound < 0:
                raise ValueError("negative inherited coefficient bound")
        # Union with anchor-only zero central parameters is essential.
        slots[name, ell, magnetic].add(identifier)
        bounds[identifier] = bound
        provenance[identifier] = _freeze_json(record.get("provenance", {}))
        work.charge("exact_operations")
    work.charge("stored_terms", len(bounds))
    return MappingProxyType(bounds), MappingProxyType(provenance), {
        key: tuple(sorted(value)) for key, value in slots.items()}


def _source_expressions(expressions):
    if not isinstance(expressions, Mapping) or "F3" not in expressions:
        raise ValueError("explicit already-built source expressions are required")
    if "r" in expressions:
        if any("r"+str(i) in expressions for i in range(3)):
            raise ValueError("ambiguous vector source expression layout")
        vector = tuple(expressions["r"])
        if len(vector) != 3:
            raise ValueError("three vector expressions are required")
        result = {"F3": expressions["F3"], **{"r"+str(i): row for i, row in enumerate(vector)}}
    else:
        result = {name: expressions[name] for name in ("F3", "r0", "r1", "r2")}
    if any(not isinstance(row, LinearField) for row in result.values()):
        raise TypeError("all source expressions must be explicit LinearField objects")
    algebra = result["F3"].algebra
    if any(row.algebra is not algebra for row in result.values()):
        raise ValueError("source expressions must share one exact algebra")
    return result, algebra


def _compile_sources(work, sources, forms, slots):
    derivatives = {key: [value] for key, value in forms.items()}
    compiled, sensitivities, support = {}, {}, {}
    for name, expression in sources.items():
        modes = expression.modes or ((0, 0),)
        accum = {mode: ({}, {}, {}) for mode in modes}
        errors = {mode: {} for mode in modes}
        contributions = 0
        for (ell, magnetic, beta, power, primitive, derivative), coefficient in expression.terms.items():
            mode = ell, magnetic
            coefficient = work.coefficient(coefficient)
            shift = work.power(2*power)
            target = accum[mode]
            if primitive is None:
                if derivative:
                    raise ValueError("constant primitive has a derivative label")
                if beta == Fraction(1, 2):
                    index = 0
                elif beta == Fraction(3, 2):
                    index = 1
                else:
                    raise ValueError("local source rate is outside the collected basis")
                _put(work, target[index], shift, coefficient)
                contributions += 1
                continue
            if primitive not in derivatives:
                raise ValueError("source references an unknown/missing primitive catalogue mode")
            if beta != Fraction(1, 2):
                raise ValueError("first-field multiplier must have beta1/2")
            _integer(derivative, "primitive derivative", 0, work.limits["max_derivative_order"])
            rows = derivatives[primitive]
            while len(rows) <= derivative:
                rows.append(rows[-1].ds())
            row = rows[derivative]
            for output, poly in zip(target, (row.L, row.E, row.U)):
                for p, c in poly.items():
                    _put(work, output, p+shift, coefficient*c)
                    contributions += 1
            # Independent coefficient parameters have only Laurent variation.
            # Merge signed sensitivities within an ID, never across IDs.
            for identifier in slots[primitive]:
                _, original_ell, _, tail_power, _ = identifier
                p, factor = -tail_power-original_ell, Fraction(1)
                for j in range(derivative):
                    work.charge("exact_operations")
                    factor *= Fraction(p-2*j, 2)
                if factor:
                    out = errors[mode].setdefault(identifier, {})
                    _put(work, out, p-2*derivative+shift, coefficient*factor)
        compiled[name] = MappingProxyType({mode: CollectedRadial(*rows, work) for mode, rows in accum.items()})
        sensitivities[name] = MappingProxyType({mode: MappingProxyType({identifier: CollectedRadial(poly, {}, {}, work)
            for identifier, poly in rows.items() if poly}) for mode, rows in errors.items()})
        support[name] = {"input_expression_terms": len(expression.terms), "mode_keys": modes,
            "mode_count": len(modes), "zero_family_sentinel": not bool(expression.modes),
            "maximum_ell": max(mode[0] for mode in modes), "expanded_nominal_contributions": contributions,
            "collected_terms": sum(len(row.A)+len(row.E)+len(row.U) for row in compiled[name].values()),
            "sensitivity_terms": sum(len(row.A) for rows in sensitivities[name].values() for row in rows.values()),
            "nominal_zero_modes_retained": [mode for mode, row in compiled[name].items() if not (row.A or row.E or row.U)],
            "nominal_power_range": _power_range(compiled[name].values())}
    return compiled, sensitivities, support


def _power_range(rows):
    powers = [p for row in rows for poly in (row.A, row.E, row.U) for p in poly]
    return None if not powers else [min(powers), max(powers)]


class _Interval:
    __slots__ = ("lo", "hi", "engine")

    def __init__(self, lo, hi, engine):
        if not lo.is_finite() or not hi.is_finite() or lo > hi:
            raise ArithmeticError("invalid finite collected-source interval")
        self.lo, self.hi, self.engine = lo, hi, engine

    def __add__(self, other):
        other = self.engine.number(other)
        return self.engine.bounds(lambda: self.lo+other.lo, lambda: self.hi+other.hi)

    __radd__ = __add__

    def __mul__(self, other):
        other = self.engine.number(other)
        return self.engine.bounds(lambda: min(a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)),
                                  lambda: max(a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.engine.number(other)
        if other.lo <= 0 <= other.hi:
            raise ArithmeticError("collected interval division crosses zero")
        return self.engine.bounds(lambda: min(a/b for a in (self.lo, self.hi) for b in (other.lo, other.hi)),
                                  lambda: max(a/b for a in (self.lo, self.hi) for b in (other.lo, other.hi)))

    def __pow__(self, power):
        self.engine.work.power(power)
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
        self.engine.work.charge("interval_operations")
        with localcontext() as context:
            context.prec, context.rounding = self.engine.precision, ROUND_HALF_EVEN
            return _Interval(max(Decimal(0), self.lo.exp().next_minus()),
                             self.hi.exp().next_plus(), self.engine)


class _Arithmetic:
    def __init__(self, work):
        self.work, self.precision, self.constants = work, work.limits["precision"], {}

    def bounds(self, lower, upper):
        self.work.charge("interval_operations")
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_FLOOR
            lo = lower()
            context.rounding = ROUND_CEILING
            hi = upper()
        return _Interval(lo, hi, self)

    def number(self, value):
        if isinstance(value, _Interval):
            if value.engine is not self:
                raise TypeError("mixed collected interval engines")
            return value
        value = self.work.coefficient(value)
        if value not in self.constants:
            self.work.size(len(self.constants)+1)
            result = self.bounds(lambda: Decimal(value.numerator)/Decimal(value.denominator),
                                 lambda: Decimal(value.numerator)/Decimal(value.denominator))
            self.work.charge("stored_terms", 2)
            self.constants[value] = result
        return self.constants[value]

    def record(self, value):
        with localcontext() as context:
            context.prec, context.rounding = self.precision, ROUND_HALF_EVEN
            central = float((value.lo+value.hi)/2)
        if not isfinite(central):
            raise ArithmeticError("collected source exceeds binary64")
        exact = Fraction.from_float(central)
        error = max(Fraction(0), exact-Fraction(value.lo), Fraction(value.hi)-exact)
        bound = float(error)
        if not isfinite(bound):
            raise ArithmeticError("collected source bound exceeds binary64")
        if Fraction.from_float(bound) < error:
            bound = nextafter(bound, inf)
        if not isfinite(bound):
            raise ArithmeticError("upward collected source bound exceeds binary64")
        return central, bound


class CollectedFamily:
    def __init__(self, owner, name, coefficients, sensitivities):
        self._owner, self.name = owner, name
        self.radius_exact = owner.radius_exact
        self._coefficients, self._sensitivities = coefficients, sensitivities
        self.mode_keys = tuple(coefficients)
        self._regular_cache = {mode: [row] for mode, row in coefficients.items()}

    def _mode(self, mode):
        mode = _mode(mode)
        if mode not in self._coefficients:
            raise ValueError("requested mode is outside this complete source family")
        return mode

    def regular_derivative(self, mode, order):
        def action():
            key = self._mode(mode)
            _integer(order, "regular derivative order", 0, self._owner._work.limits["max_derivative_order"])
            rows = self._regular_cache[key]
            while len(rows) <= order:
                rows.append(rows[-1].derivative(variable="s"))
            return rows[order]
        return self._owner._run(self.name+".regular_derivative", action)

    def weighted_derivative(self, mode, k, order):
        """Exact D_r^order of r^k times the REGULAR source coefficient."""
        def action():
            key = self._mode(mode)
            self._owner._work.power(k)
            row = self._coefficients[key]
            if k:
                row = row.shifted(k)
            return row.derivative(order, variable="r")
        return self._owner._run(self.name+".weighted_derivative", action)

    def coefficient_sensitivities(self, mode, k=0, order=0):
        def action():
            key = self._mode(mode)
            self._owner._work.power(k)
            result = {}
            for identifier, row in self._sensitivities[key].items():
                value = row.shifted(k) if k else row
                value = value.derivative(order, variable="r")
                if value.A or value.E or value.U:
                    result[identifier] = value
            return MappingProxyType(result)
        return self._owner._run(self.name+".coefficient_sensitivities", action)

    def inherited_weighted_envelope(self, mode, k, order):
        def action():
            rows = self.coefficient_sensitivities(mode, k, order)
            missing = tuple(identifier for identifier in rows if self._owner.coefficient_error_bounds[identifier] is None)
            if missing:
                return {"available": False, "envelope": None, "missing_error_ids": missing,
                        "included_in_nominal_acceptance": False}
            terms = {}
            w = self._owner._work
            for identifier, row in rows.items():
                bound = self._owner.coefficient_error_bounds[identifier]
                if not bound:
                    continue
                envelope = row.scaled(bound).absolute_envelope()
                for pair, value in envelope.terms.items():
                    w.charge("exact_operations")
                    terms[pair] = w.coefficient(terms.get(pair, Fraction(0))+value)
                    w.size(len(terms))
            w.charge("stored_terms", len(terms))
            return {"available": True, "envelope": GaussianEnvelope(terms), "missing_error_ids": (),
                    "included_in_nominal_acceptance": False}
        return self._owner._run(self.name+".inherited_weighted_envelope", action)

    def source_regular_jets(self, radius_exact, order=2):
        """Later callback only: complete mode triples, exact-radius enclosures."""
        return self._owner._run(self.name+".source_regular_jets",
                               lambda: self._owner._evaluate_family(self, radius_exact, order))


class CollectedThirdExterior:
    family_names = ("F3", "r0", "r1", "r2")

    def __init__(self, *, catalog, profiles, sources, anchors, budget, caps, u0_enclosure, progress):
        if not isinstance(catalog, FirstExteriorCatalog):
            raise TypeError("explicit FirstExteriorCatalog required")
        if progress is not None and not callable(progress):
            raise TypeError("progress must be callable")
        if u0_enclosure is not None and not callable(u0_enclosure):
            raise TypeError("u0_enclosure must be callable or None")
        self._work = _Work(budget, caps)
        self._progress, self._u0 = progress, u0_enclosure
        self.radius_exact, self.catalog = catalog.radius_exact, catalog
        self._cache, self._engine = OrderedDict(), None
        self._families, self._support = {}, {}
        self._completed = False
        self._construct(profiles, sources, anchors)

    def _emit(self, stage, **payload):
        if self._progress is not None:
            self._progress({"stage": stage, **_json(payload)})

    def _failure(self, method, exc):
        result = {"phase": self._work.phase, "method": method, "exception": type(exc).__name__,
                  "message": str(exc), "traceback": traceback.format_exc(),
                  "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
                  "work": self.statistics()}
        if isinstance(exc, CollectedExteriorLimitError):
            result["resource"] = exc.metadata()
        try:
            self._emit("collected_exterior_failure", failure_result=result)
        except Exception:
            pass

    def _run(self, method, action):
        self._work.phase = method
        try:
            return action()
        except Exception as exc:
            self._failure(method, exc)
            raise

    def _construct(self, profiles, expressions, anchors):
        def action():
            work = self._work
            sources, algebra = _source_expressions(expressions)
            if algebra.budget is not work.budget:
                raise ValueError("expression compilation and collection require one shared budget")
            self._angular_algebra = algebra
            self._profiles, self.profile_provenance = _profiles(work, profiles, self.catalog)
            self._emit("collected_exterior_inputs", input_result={"radius_exact": self.radius_exact,
                "expression_terms": {name: len(row.terms) for name, row in sources.items()},
                "catalogue_modes": {name: row.mode_keys for name, row in self.catalog.scalars.items()},
                "expression_closure_repeated": False, "field_evaluations": 0}, work=work.snapshot())
            work.phase = "first_remainder_exact_collection"
            forms, self._expected_slots = _primitive_forms(work, self.catalog, self._profiles, algebra)
            self.coefficient_error_bounds, self.anchor_provenance, slots = _anchors(
                work, anchors, self.catalog, self._expected_slots)
            work.phase = "source_signed_collection"
            compiled, sensitivities, support = _compile_sources(work, sources, forms, slots)
            self._support = support
            self._families = MappingProxyType({name: CollectedFamily(self, name, compiled[name], sensitivities[name])
                                              for name in self.family_names})
            self._completed = True
            work.phase = "compiled"
            self._emit("collected_exterior_compiled", collection_result=self.snapshot())
        self._run("construction", action)

    def family(self, name):
        if name not in self._families:
            raise ValueError("unknown collected source family")
        return self._families[name]

    def statistics(self):
        return {"completed_exact_compilation": self._completed, "work": self._work.snapshot(),
                "cached_radii": len(self._cache), "family_support": _json(self._support),
                "field_evaluations": 0, "inverse_solves": 0, "central_moment_quadratures": 0,
                "source_algebra_work": None if not hasattr(self, "_angular_algebra") else self._angular_algebra.statistics(),
                "core_FD_error_certified": False, "total_error_certified": False}

    def snapshot(self):
        families = {}
        for name, family in self._families.items():
            families[name] = {"mode_keys": family.mode_keys,
                "coefficients": [{"mode": mode, **row.to_json()} for mode, row in family._coefficients.items()],
                "coefficient_sensitivities": [{"mode": mode, "parameters": [
                    {"error_id": identifier, **row.to_json()} for identifier, row in rows.items()]}
                    for mode, rows in family._sensitivities.items()]}
        return _json({"basis": ["A exp(-r²/2)", "E exp(-3r²/2)", "U exp(-r²/2) U0(1,r)"],
            "radius_exact": self.radius_exact, "harmonic_convention": "unnormalized H_lm(x) regular coefficients",
            "families": families, "catalogue_provenance": self.catalog.provenance,
            "profile_provenance": self.profile_provenance,
            "coefficient_error_bounds": self.coefficient_error_bounds, "anchor_provenance": self.anchor_provenance,
            "ideal_nonzero_coefficient_slots": tuple(self._expected_slots),
            "ideal_coefficients_used_only_for_missing_uncertainty_slots": True,
            "complete_computed_matching_coefficients_kept": True,
            "signed_collection_before_absolute_bounds": True,
            "unknown_coefficient_bounds_are_not_zero": True, "statistics": self.statistics()})

    def _point(self, radius):
        if not isinstance(radius, Fraction) or radius < self.radius_exact:
            raise ValueError("source evaluation requires exact Fraction radius >= anchor")
        self._work.coefficient(radius)
        if radius*radius > 10000:
            raise ValueError("collected numerical evaluation exceeds the declared beta*r²<=10000 domain")
        if radius in self._cache:
            self._cache.move_to_end(radius)
            self._work.cache_hits += 1
            return self._cache[radius]
        self._work.charge("point_evaluations")
        if self._engine is None:
            self._engine = _Arithmetic(self._work)
        row = {"r": self._engine.number(radius), "powers": {}, "exponentials": {}, "results": {}, "u0": None}
        self._cache[radius] = row
        if len(self._cache) > self._work.limits["max_cached_radii"]:
            self._cache.popitem(last=False)
        return row

    def _evaluate_radial(self, radial, radius, point):
        engine = self._engine
        def polynomial(poly):
            out = engine.number(0)
            for power, coefficient in poly.items():
                if power not in point["powers"]:
                    self._work.charge("stored_terms", 2)
                    point["powers"][power] = point["r"]**power
                out = out+engine.number(coefficient)*point["powers"][power]
            return out
        def exponential(beta):
            if beta not in point["exponentials"]:
                self._work.charge("stored_terms", 2)
                point["exponentials"][beta] = engine.number(-beta*radius*radius).exp()
            return point["exponentials"][beta]
        result = engine.number(0)
        if radial.A:
            result = result+polynomial(radial.A)*exponential(Fraction(1, 2))
        if radial.E:
            result = result+polynomial(radial.E)*exponential(Fraction(3, 2))
        if radial.U:
            if point["u0"] is None:
                if self._u0 is None:
                    raise ValueError("no U0 enclosure provider attached; exact/envelope-only collection remains available")
                self._work.u0_queries += 1
                record = self._u0(radius)
                if not isinstance(record, Mapping) or _exact(record["radius_exact"], "U0 radius", strings=True) != radius:
                    raise ValueError("U0 enclosure has the wrong exact radius")
                lo, hi = Decimal(record["lower_decimal"]), Decimal(record["upper_decimal"])
                if not lo.is_finite() or not hi.is_finite() or lo < 0 or lo > hi or hi <= 0:
                    raise ArithmeticError("invalid U0 enclosure")
                if any(len(v.as_tuple().digits) > 20000 or abs(v.as_tuple().exponent) > 40000 for v in (lo, hi)):
                    raise ValueError("U0 enclosure exceeds finite Decimal representation bounds")
                provenance = _freeze_json(record["provenance"])
                self._work.charge("stored_terms", 2)
                point["u0"] = _Interval(lo, hi, engine)
                point["u0_provenance"] = provenance
            result = result+polynomial(radial.U)*exponential(Fraction(1, 2))*point["u0"]
        return result

    def _evaluate_family(self, family, radius, order):
        _integer(order, "callback derivative order", 0, self._work.limits["max_derivative_order"])
        point = self._point(radius)
        key = family.name, order
        if key in point["results"]:
            self._work.cache_hits += 1
            return point["results"][key]
        result = {}
        for mode in family.mode_keys:
            values, errors = [], []
            for j in range(order+1):
                radial = family.regular_derivative(mode, j)
                central, error = self._engine.record(self._evaluate_radial(radial, radius, point))
                values.append(central)
                errors.append(error)
            result[mode] = MappingProxyType({"values": tuple(values), "absolute_errors": tuple(errors)})
        self._work.charge("stored_terms", 2*len(result)*(order+1))
        output = MappingProxyType(result)
        point["results"][key] = output
        self._emit("collected_exterior_family_evaluated", family=family.name, radius_exact=radius,
                   order=order, mode_count=len(result), nominal_arithmetic_bounds_only=True,
                   work=self._work.snapshot())
        return output


def collect_third_exterior(*, expressions, catalog, first_pg_profiles,
                           coefficient_error_anchors, budget, caps,
                           u0_enclosure=None, progress=None):
    """Exact-only constructor; see module docstring for all input schemas.

    Required caps: max_exact_operations, max_interval_operations,
    max_stored_terms (cumulative allocations), max_terms_per_map,
    max_cached_radii, max_point_evaluations. Optional precision=64,
    max_derivative_order=4 (hard8), max_abs_power=256,
    max_coefficient_bits=16384. Shared WorkBudget ceilings also apply.
    No tolerance or computation schedule is inferred from these caps.

    No source/envelope evaluation, moment query or inverse runs here.
    Weighted exact derivative maps and coefficient snapshots are sufficient
    for the separately owned envelope-only feasibility checker.
    """
    try:
        return CollectedThirdExterior(catalog=catalog, profiles=first_pg_profiles,
            sources=expressions, anchors=coefficient_error_anchors, budget=budget,
            caps=caps, u0_enclosure=u0_enclosure, progress=progress)
    except Exception as exc:
        # The owner reports detailed failures once initialized. This outer
        # event covers failures before owner/work initialization as well.
        if progress is not None:
            try:
                progress({"stage": "collected_exterior_constructor_failure",
                    "failure_result": {"exception": type(exc).__name__, "message": str(exc),
                        "traceback": traceback.format_exc(),
                        "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False))}})
            except Exception:
                pass
        raise
