"""Bounded exact nominal core integrand preparation for all ten canonical pairings.

prepare_canonical_core(modal_plan, W1, *, budget, caps, progress=None) consumes:
  - an accepted deeply immutable modal_plan from spatial_canonical_modal
  - an already constructed live first YorkField W1 = -V - grad(chi)/4

It never constructs W1, re-solves a radial inverse, calls the canonical source
compiler or modal projector, or evaluates Gaussian moments or quadratures.

Output normalization (exact rational Gaussian-polynomial integrands per interval):
    g_York,core,alpha / (8*pi) = sum_{interval} integral_{a}^{b} exp(-r^2) Q_{alpha,interval}(r) dr

Conventions (kept strictly distinct from regular amplitudes G(s), s = r^2):
  - Shell coefficients: v_{iLM}(r) := r^L G_{V_i,LM}(r^2), c_{lm}(r) := r^l G_{chi,lm}(r^2).
  - Direct V term: -h_LM e^(-r^2) P^{(b)}_{alpha,i,LM}(r^2) r^(L+2) v_{iLM}(r).
  - chi lower channel (l >= 1, L = l-1):
      -h_{l-1,M} d^i_{lm,M} / (4*(2l+1)) e^(-r^2) P^{(b)}_{alpha,i,l-1,M}(r^2) r^l [(l+1)c_l + r c'_l].
  - chi upper channel (l >= 0, L = l+1):
      -h_{l+1,M} a^i_{lm,M} / 4 e^(-r^2) P^{(b)}_{alpha,i,l+1,M}(r^2) r^(l+2) [r c'_l - l c_l].
  - Origin patch [0, r_p]: uses the complete stored nominal polynomial once (no doubled
    exterior harmonic shift); preserves exact rounded-full-a0 minus (base-a0 + captured shift).
  - FD cells [r_n, r_{n+1}] outside r_p: reproduces clamped four-node Lagrange interpolation
    (matching spherical_green_reference._sample_jet segment/right-stencil conventions) plus
    the verified exterior-source harmonic shift shift * r^l.

This is an exact rational reconstruction of the declared nominal interpolant, NOT a proof
of public binary64 evaluation or physical FD accuracy. g_York, g_total, kappa, Ec,
gram_square_energy, u4, independent_H6, and four_graviton_amplitude remain unavailable.
"""

from collections.abc import Mapping
from fractions import Fraction as F
import json
from math import isfinite
import struct
from types import MappingProxyType
import traceback

from gaussian_radial_reference import (
    GaussianDivergenceTail,
    GaussianExteriorTail,
)
from localized_exterior_reference import (
    LocalizedDerivativeTail,
    LocalizedExteriorTail,
)
from solid_harmonic_reference import (
    AngularSupportError,
    MAX_ELL,
    fischer_project,
    solid_harmonic,
)
from spherical_york_reference import SumProviders


LABELS = tuple("E" + str(i) for i in range(5)) + tuple("B" + str(i) for i in range(5))
MOMENT_POWER_MIN = 0
MOMENT_POWER_MAX = 68

_AUDITED_LEAF_PROVIDER_KINDS = MappingProxyType({
    GaussianExteriorTail: "PG_Gaussian_exterior_source",
    GaussianDivergenceTail: "derivative_of_PG_response_Gaussian_remainder",
    LocalizedExteriorTail: "computed_localized_exterior_source",
    LocalizedDerivativeTail: "derivative_of_localized_response_remainder",
})
_AUDITED_AGGREGATE_PROVIDER_KIND = "sum_of_exterior_residuals"
_MAX_PROVIDER_TREE_DEPTH = 64
_MAX_METADATA_TREE_DEPTH = 64

HARD_CORE_LIMITS = MappingProxyType({
    "max_exact_operations": 500_000_000,
    "max_stored_terms": 10_000_000,
    "max_modes_per_field": (MAX_ELL + 1) ** 2,
    "max_intervals": 8192,
    "max_terms_per_poly": 100_000,
    "max_radial_degree": 128,
    "max_coefficient_bits": 16384,
    "max_provider_calls": 100_000,
    "max_cached_couplings": 4096,
    "max_evidence_bytes": 67_108_864,
})

_UNAVAILABLE_KEYS = (
    "g_York",
    "g_total",
    "kappa",
    "Ec",
    "gram_square_energy",
    "u4",
    "independent_H6",
    "four_graviton_amplitude",
)

# Fields whose mappings are always non-string-keyed (mode/power/channel keys) and
# must therefore serialize uniformly as JSON entry lists ([] when empty).
_CORE_ENTRY_LIST_FIELDS = frozenset((
    "radial_polynomial",
    "angular_norms_over_4pi",
    "derivative_channels_used",
    "nodal_values",
    "origin_coefficients",
    "source_origin_coefficients",
    "origin_patch_radii",
    "origin_patch_indices",
    "base_a0",
    "provider_shifts",
    "full_a0",
    "a0_rounding_discrepancies",
    "source_limits",
    "origin_source_error_bounds",
    "provider_arithmetic_error_bounds",
    "base_diagnostics",
))
_NESTED_ENTRY_LIST_FIELDS = frozenset((
    "derivative_channels_used",
    "source_limits",
))
_RAW_METADATA_FIELDS = frozenset((
    "source_provenance",
    "provider_provenance",
    "york_source_record",
))


class SpatialCanonicalCoreLimitError(RuntimeError):
    """A declared local or shared resource cap rejected further core preparation work."""
    bounded_resource_failure = True

    def __init__(self, resource, required, available):
        self.resource, self.required, self.available = resource, required, available
        super().__init__(f"Spatial canonical core {resource}: requires {required}, available {available}")


class UnsupportedMomentPowerError(ValueError):
    """A collected Gaussian radial power fell outside the public 0..68 moment domain."""
    bounded_resource_failure = False

    def __init__(self, powers):
        self.powers = tuple(sorted(powers))
        self.min_power = min(self.powers)
        self.max_power = max(self.powers)
        super().__init__(
            f"Unsupported core Gaussian moment power(s) outside [{MOMENT_POWER_MIN}, {MOMENT_POWER_MAX}]: "
            f"{list(self.powers)}"
        )


class UnsupportedCoreFieldError(ValueError):
    """Supplied live W1 field or provider violates the nominal core capture contract."""
    bounded_resource_failure = False


def _float_bits(value):
    return struct.pack("!d", value)


def _finite_float(value, name):
    if isinstance(value, (bool, str, bytes)) or not isinstance(value, (int, float)):
        raise TypeError(name + " must be a finite real float/int")
    try:
        out = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(name + " must be a finite binary64 float") from exc
    if not isfinite(out):
        raise ValueError(name + " must be finite")
    return out


def _is_deeply_frozen(value):
    if value is None or type(value) in (str, bool, int) or type(value) is F:
        return True
    if type(value) is tuple:
        return all(_is_deeply_frozen(item) for item in value)
    if type(value) is MappingProxyType:
        return all(_is_deeply_frozen(key) and _is_deeply_frozen(item)
                   for key, item in value.items())
    return False


def _freeze(value):
    if value is None or type(value) in (str, bool, int) or type(value) is F:
        return value
    if type(value) is MappingProxyType:
        if _is_deeply_frozen(value):
            return value
        return MappingProxyType({_freeze(key): _freeze(item) for key, item in value.items()})
    if isinstance(value, Mapping):
        return MappingProxyType({_freeze(key): _freeze(item) for key, item in value.items()})
    if type(value) is tuple:
        if _is_deeply_frozen(value):
            return value
        return tuple(_freeze(item) for item in value)
    if isinstance(value, (tuple, list)):
        return tuple(_freeze(item) for item in value)
    raise TypeError("Unsupported core-plan value type: " + type(value).__name__)


def _entries_to_json(mapping, *, nested_entries=False, value_raw_metadata=False):
    if not isinstance(mapping, Mapping):
        raise TypeError("Core entry-list field must be a mapping: " + type(mapping).__name__)
    return [
        {
            "key": _to_json(key, raw_metadata=False),
            "value": (
                _entries_to_json(item, nested_entries=False)
                if nested_entries
                else _to_json(item, raw_metadata=value_raw_metadata)
            ),
        }
        for key, item in mapping.items()
    ]


def _to_json(value, *, raw_metadata=False):
    if type(value) is F:
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Mapping):
        if not value or all(type(key) is str for key in value):
            out = {}
            for key, item in value.items():
                if not raw_metadata and key in _CORE_ENTRY_LIST_FIELDS:
                    out[key] = _entries_to_json(
                        item,
                        nested_entries=(key in _NESTED_ENTRY_LIST_FIELDS),
                        value_raw_metadata=(key == "base_diagnostics"),
                    )
                else:
                    out[key] = _to_json(item, raw_metadata=(raw_metadata or key in _RAW_METADATA_FIELDS))
            return out
        return _entries_to_json(value, nested_entries=False, value_raw_metadata=raw_metadata)
    if isinstance(value, (tuple, list)):
        return [_to_json(item, raw_metadata=raw_metadata) for item in value]
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported exact core-plan metadata type: " + type(value).__name__)


def core_to_json(value):
    """Lossless float-free JSON encoder for canonical core plans.

    Schema-aware modal/power serialization contract:
    - Large Fraction values exceeding Python's integer string-digit limit fall back
      losslessly to {"fraction_hex": [hex(num), hex(den)]}.
    - Non-string-keyed fields listed in _CORE_ENTRY_LIST_FIELDS (including
      'radial_polynomial', 'angular_norms_over_4pi', 'derivative_channels_used',
      'nodal_values', 'origin_coefficients', 'provider_shifts',
      'a0_rounding_discrepancies', 'source_limits', etc.) always serialize as
      JSON arrays of {"key": ..., "value": ...} entries, emitting [] when empty.
    - Opaque provenance subtrees (_RAW_METADATA_FIELDS and base_diagnostics values)
      are serialized without schema key interception.
    - Integer metadata stays JSON integer; floats are forbidden (TypeError).
    """
    return _to_json(value, raw_metadata=False)


def _exact_metadata_tree(value, work, name, *, _active=None, _depth=0):
    """Convert diagnostic/provenance trees losslessly to float-free exact immutable objects.

    Precharges logical ops and retained entry storage before conversion/allocation
    (logical work/storage accounting, not a Python heap measurement).
    """
    if _depth > _MAX_METADATA_TREE_DEPTH:
        raise UnsupportedCoreFieldError(name + " exceeds maximum metadata nesting depth")
    if value is None or type(value) in (str, bool, int):
        work.ops(1)
        work.store(1)
        return value
    if type(value) is F:
        work.ops(1)
        work.store(1)
        return work.coefficient(value)
    if type(value) is float:
        if not isfinite(value):
            raise UnsupportedCoreFieldError(name + " contains nonfinite float")
        work.ops(2)
        work.store(1)
        return work.coefficient(F.from_float(value))
    if isinstance(value, Mapping):
        obj_id = id(value)
        active = set() if _active is None else _active
        if obj_id in active:
            raise UnsupportedCoreFieldError(name + " contains cyclic metadata mapping")
        n = len(value)
        work.ops(1 + n)
        work.store(1 + n)
        active.add(obj_id)
        try:
            out = {}
            for k, v in value.items():
                fk = _exact_metadata_tree(k, work, name + ".key", _active=active, _depth=_depth + 1)
                out[fk] = _exact_metadata_tree(v, work, name + "." + str(k), _active=active, _depth=_depth + 1)
            return MappingProxyType(out)
        finally:
            active.remove(obj_id)
    if isinstance(value, (tuple, list)):
        obj_id = id(value)
        active = set() if _active is None else _active
        if obj_id in active:
            raise UnsupportedCoreFieldError(name + " contains cyclic metadata sequence")
        n = len(value)
        work.ops(1 + n)
        work.store(1 + n)
        active.add(obj_id)
        try:
            return tuple(
                _exact_metadata_tree(item, work, name, _active=active, _depth=_depth + 1)
                for item in value
            )
        finally:
            active.remove(obj_id)
    raise TypeError(name + " contains unsupported metadata type: " + type(value).__name__)


class _CoreWork:
    """Bounded cumulative exact polynomial, coupling, provider, and evidence accounting."""

    def __init__(self, budget, caps):
        if not isinstance(caps, Mapping) or set(caps) != set(HARD_CORE_LIMITS):
            raise ValueError("caps must contain exactly the ten declared core resource keys")
        for key, maximum in HARD_CORE_LIMITS.items():
            if type(caps[key]) is not int or not 1 <= caps[key] <= maximum:
                raise ValueError(f"{key} must be an integer in [1, {maximum}]")
        for method in ("remaining", "charge", "snapshot"):
            if not callable(getattr(budget, method, None)):
                raise TypeError("budget must expose the public WorkBudget contract")
        for name in ("exact_products", "stored_values"):
            rem = budget.remaining(name)
            if type(rem) is not int or rem < 0:
                raise ValueError("invalid shared remaining budget for " + name)
        if hasattr(budget, "provider_calls") and (type(budget.provider_calls) is not int or budget.provider_calls < 0):
            raise ValueError("invalid shared budget.provider_calls counter")
        self.budget = budget
        self.caps = dict(caps)
        self.operations = 0
        self.storage = 0
        self.fischer_operations = 0
        self.fischer_peak_intermediate_terms = 0
        self.fischer_intermediate_terms_charged = 0
        self.fischer_failure_reserved_ops = 0
        self.fischer_failure_reserved_terms = 0
        self.provider_calls_made = 0
        self.provider_leaf_calls_dispatched = 0
        self.peak_terms = 0
        self.maximum_radial_degree = 0
        self.maximum_bits = 0
        self.evidence_json_bytes = None
        self.channel_cache = {}
        self.stencil_cache = {}

    def available_ops(self):
        return min(self.caps["max_exact_operations"] - self.operations,
                   self.budget.remaining("exact_products"))

    def available_storage(self):
        return min(self.caps["max_stored_terms"] - self.storage,
                   self.budget.remaining("stored_values"))

    def ops(self, count):
        if type(count) is not int or count < 0:
            raise ValueError("exact operation count must be a nonnegative integer")
        avail = self.available_ops()
        if count > avail:
            raise SpatialCanonicalCoreLimitError("exact_operations", count, avail)
        self.budget.charge("exact_products", count)
        self.operations += count

    def store(self, count):
        if type(count) is not int or count < 0:
            raise ValueError("storage count must be a nonnegative integer")
        avail = self.available_storage()
        if count > avail:
            raise SpatialCanonicalCoreLimitError("stored_terms", count, avail)
        self.budget.charge("stored_values", count)
        self.storage += count

    def provider_call(self, count=1, *, leaf_count=None):
        if type(count) is not int or count < 1:
            raise ValueError("provider call count must be a positive integer")
        if leaf_count is None:
            leaf_count = count
        elif type(leaf_count) is not int or leaf_count < 0:
            raise ValueError("provider leaf call count must be a nonnegative integer")
        avail = self.caps["max_provider_calls"] - self.provider_calls_made
        if count > avail:
            raise SpatialCanonicalCoreLimitError("provider_calls", count, avail)
        self.provider_calls_made += count
        self.provider_leaf_calls_dispatched += leaf_count
        if hasattr(self.budget, "provider_calls"):
            self.budget.provider_calls += count

    def coefficient(self, value, *, strict_fraction=False):
        if strict_fraction:
            if type(value) is not F:
                raise TypeError("coefficient must be exact Fraction")
        elif type(value) is not int and type(value) is not F:
            raise TypeError("coefficient must be int or Fraction")
        val = F(value)
        bits = max(abs(val.numerator).bit_length(), val.denominator.bit_length())
        if bits > self.caps["max_coefficient_bits"]:
            raise SpatialCanonicalCoreLimitError("coefficient_bits", bits, self.caps["max_coefficient_bits"])
        self.maximum_bits = max(self.maximum_bits, bits)
        return val

    def radial_power(self, power):
        if type(power) is not int or power < 0:
            raise UnsupportedMomentPowerError((power,))
        if power > self.caps["max_radial_degree"]:
            raise SpatialCanonicalCoreLimitError("radial_degree", power, self.caps["max_radial_degree"])
        self.maximum_radial_degree = max(self.maximum_radial_degree, power)

    def put_radial(self, out, power, delta):
        self.radial_power(power)
        val = self.coefficient(out.get(power, F(0)) + delta)
        if val:
            if power not in out:
                if len(out) >= self.caps["max_terms_per_poly"]:
                    raise SpatialCanonicalCoreLimitError("terms_per_poly", len(out) + 1, self.caps["max_terms_per_poly"])
                self.store(1)
            out[power] = val
            self.peak_terms = max(self.peak_terms, len(out))
        else:
            out.pop(power, None)

    def put_cart(self, out, powers, delta):
        val = self.coefficient(out.get(powers, F(0)) + delta)
        if val:
            if powers not in out:
                if len(out) >= self.caps["max_terms_per_poly"]:
                    raise SpatialCanonicalCoreLimitError("terms_per_poly", len(out) + 1, self.caps["max_terms_per_poly"])
                self.store(1)
            out[powers] = val
            self.peak_terms = max(self.peak_terms, len(out))
        else:
            out.pop(powers, None)

    def derivative_channels(self, ell, m, axis, branch):
        """Independently compute and Cartesian-verify harmonic derivative channels.

        Lower branch (ell >= 1):
            partial_i H_{ell,m}(x) = sum_M d^i_{ell,m,M} H_{ell-1,M}(x)
        Upper branch (ell >= 0):
            x_i H_{ell,m}(x) - (r^2 / (2*ell + 1)) partial_i H_{ell,m}(x) = sum_M a^i_{ell,m,M} H_{ell+1,M}(x)
        """
        key = (ell, m, axis, branch)
        if key in self.channel_cache:
            return self.channel_cache[key]
        if len(self.channel_cache) >= self.caps["max_cached_couplings"]:
            raise SpatialCanonicalCoreLimitError(
                "cached_couplings", len(self.channel_cache) + 1, self.caps["max_cached_couplings"]
            )
        if branch == "lower":
            if ell < 1:
                raise ValueError("lower derivative channel is absent for ell=0")
            expected_ell = ell - 1
        elif branch == "upper":
            expected_ell = ell + 1
            if expected_ell > MAX_ELL:
                raise UnsupportedCoreFieldError(
                    f"upper derivative channel for mode {(ell, m)} requires ell={expected_ell} > MAX_ELL={MAX_ELL}"
                )
        else:
            raise ValueError("unknown derivative channel branch: " + str(branch))

        harmonic = solid_harmonic(ell, m)
        if harmonic.ell != ell or harmonic.m != m:
            raise ValueError("solid_harmonic returned mismatched (ell, m)")
        h_poly = harmonic.polynomial
        self.ops(2 * len(h_poly))
        lower_poly = {}
        for powers, coeff in h_poly.items():
            if powers[axis]:
                lowered = list(powers)
                lowered[axis] -= 1
                self.put_cart(lower_poly, tuple(lowered), self.coefficient(powers[axis] * coeff))

        if branch == "lower":
            target_poly = lower_poly
        else:
            self.ops(len(h_poly) + 6 * len(lower_poly))
            target_poly = {}
            for powers, coeff in h_poly.items():
                raised = list(powers)
                raised[axis] += 1
                self.put_cart(target_poly, tuple(raised), self.coefficient(coeff))
            scale = self.coefficient(F(-1, 2 * ell + 1))
            for powers, coeff in lower_poly.items():
                term_c = self.coefficient(scale * coeff)
                for coord in range(3):
                    raised = list(powers)
                    raised[coord] += 2
                    self.put_cart(target_poly, tuple(raised), term_c)

        if not target_poly:
            frozen_empty = MappingProxyType({})
            self.channel_cache[key] = frozen_empty
            return frozen_empty

        avail_ops = self.available_ops()
        if avail_ops < 1:
            raise SpatialCanonicalCoreLimitError("exact_operations", 1, avail_ops)
        avail_store = self.available_storage()
        proj_max_terms = min(self.caps["max_terms_per_poly"], avail_store)
        if proj_max_terms < len(target_poly) or proj_max_terms < 1:
            required = max(1, len(target_poly))
            resource = "terms_per_poly" if self.caps["max_terms_per_poly"] < required else "stored_terms"
            raise SpatialCanonicalCoreLimitError(
                resource, required, avail_store if resource == "stored_terms" else self.caps["max_terms_per_poly"]
            )
        try:
            projected, stats = fischer_project(
                target_poly,
                expected_ell,
                max_products=avail_ops,
                max_terms=proj_max_terms,
                max_degree=min(32, max(1, expected_ell)),
            )
        except AngularSupportError as exc:
            spent = exc.statistics.get("work", {}) if isinstance(getattr(exc, "statistics", None), Mapping) else {}
            spent_ops = spent.get("products_and_scatters", 0)
            spent_terms = spent.get("peak_map_terms", 0)
            if type(spent_ops) is int and spent_ops > 0:
                charge_ops = min(spent_ops, self.available_ops())
                self.ops(charge_ops)
                self.fischer_operations += charge_ops
            if type(spent_terms) is int and spent_terms > 0:
                charge_terms = min(spent_terms, self.available_storage())
                self.store(charge_terms)
                self.fischer_intermediate_terms_charged += charge_terms
                self.fischer_peak_intermediate_terms = max(self.fischer_peak_intermediate_terms, spent_terms)
            raise
        except ValueError as exc:
            message = str(exc)
            if "exceeds max_products" in message or "exceeds max_terms" in message:
                # Conservative cross-resource declared ceiling reservation (frozen helper omits failure stats).
                if avail_ops > 0:
                    self.ops(avail_ops)
                    self.fischer_operations += avail_ops
                    self.fischer_failure_reserved_ops += avail_ops
                if proj_max_terms > 0:
                    self.store(proj_max_terms)
                    self.fischer_intermediate_terms_charged += proj_max_terms
                    self.fischer_failure_reserved_terms += proj_max_terms
                if "exceeds max_products" in message:
                    raise SpatialCanonicalCoreLimitError("exact_operations", avail_ops + 1, avail_ops) from exc
                limit_name = ("terms_per_poly"
                              if self.caps["max_terms_per_poly"] <= avail_store
                              else "stored_terms")
                raise SpatialCanonicalCoreLimitError(limit_name, proj_max_terms + 1, proj_max_terms) from exc
            raise

        f_work = stats.get("work", {})
        spent_ops = f_work.get("products_and_scatters", 0)
        peak_terms = f_work.get("peak_map_terms", 0)
        if type(spent_ops) is not int or spent_ops < 0 or type(peak_terms) is not int or peak_terms < 0:
            raise ValueError("fischer_project returned malformed work statistics")
        self.ops(spent_ops)
        self.fischer_operations += spent_ops
        self.store(peak_terms)
        self.fischer_intermediate_terms_charged += peak_terms
        self.fischer_peak_intermediate_terms = max(self.fischer_peak_intermediate_terms, peak_terms)

        channel_map = {}
        rebuilt = {}
        for (out_ell, out_m, trace), raw_c in projected.items():
            if trace != 0 or out_ell != expected_ell:
                raise ArithmeticError("derivative channel decomposition is not a single harmonic degree")
            c = self.coefficient(raw_c, strict_fraction=True)
            if not c:
                continue
            self.store(1)
            channel_map[(out_ell, out_m)] = c
            out_h = solid_harmonic(out_ell, out_m).polynomial
            self.ops(2 * len(out_h))
            for hp, hc in out_h.items():
                self.put_cart(rebuilt, hp, self.coefficient(c * hc))

        # Independent Cartesian verification of the derivative channel identity.
        if rebuilt != target_poly:
            raise ArithmeticError(f"independent Cartesian verification failed for derivative channel {key}")

        frozen = MappingProxyType(dict(sorted(channel_map.items())))
        self.channel_cache[key] = frozen
        return frozen

    def lagrange_stencil_basis(self, start, h_exact):
        """Exact rational Lagrange cubic basis L_{j,start}(r) = sum_{q=0}^3 B_{j,q} r^q.

        Reproduces spherical_green_reference._sample_jet / _cubic_jet at t = r/h - start
        on clamped nodes (start, start+1, start+2, start+3).
        """
        key = (start, h_exact)
        if key in self.stencil_cache:
            return self.stencil_cache[key]
        self.ops(64)
        self.store(16)
        h2 = self.coefficient(h_exact * h_exact)
        h3 = self.coefficient(h2 * h_exact)
        basis = []
        for j in range(4):
            others = [k for k in range(4) if k != j]
            denom = 1
            for k in others:
                denom *= (j - k)
            a1, a2, a3 = (start + k for k in others)
            c0 = self.coefficient(F(-(a1 * a2 * a3), denom))
            c1 = self.coefficient(F(a1 * a2 + a1 * a3 + a2 * a3, denom) / h_exact)
            c2 = self.coefficient(F(-(a1 + a2 + a3), denom) / h2)
            c3 = self.coefficient(F(1, denom) / h3)
            # Independent exact knot interpolation check L_{j,start}((start + m) * h) == delta_{j, m}.
            for m in range(4):
                r_m = (start + m) * h_exact
                val_m = ((c3 * r_m + c2) * r_m + c1) * r_m + c0
                if val_m != F(1 if m == j else 0):
                    raise ArithmeticError(f"Lagrange basis knot identity failed for start={start}, j={j}, m={m}")
            basis.append((c0, c1, c2, c3))
        frozen_basis = tuple(basis)
        self.stencil_cache[key] = frozen_basis
        return frozen_basis

    def snapshot(self):
        return {
            "exact_operations_reserved": self.operations,
            "fischer_operations_charged": self.fischer_operations,
            "fischer_failure_reserved_ops": self.fischer_failure_reserved_ops,
            "stored_terms_cumulative": self.storage,
            "fischer_intermediate_terms_charged": self.fischer_intermediate_terms_charged,
            "fischer_failure_reserved_terms": self.fischer_failure_reserved_terms,
            "fischer_failure_debit_policy": "conservative_declared_ceiling_reservation_not_observed_count_or_heap_bound",
            "fischer_peak_intermediate_terms": self.fischer_peak_intermediate_terms,
            "fischer_internal_bits_unchecked": True,
            "provider_calls_made": self.provider_calls_made,
            "provider_leaf_calls_dispatched": self.provider_leaf_calls_dispatched,
            "provider_call_counting_convention": (
                "provider_calls_made_counts_top_level_wrapper_calls_matching_WorkBudget; "
                "provider_leaf_calls_dispatched_reports_recursive_SumProviders_fanout; "
                "provider_internal_ops_and_memory_unbounded_here"
            ),
            "accounting_convention": "logical_exact_operation_and_retained_entry_accounting_not_heap_memory_measurement",
            "maximum_terms_per_poly": self.peak_terms,
            "maximum_radial_degree": self.maximum_radial_degree,
            "maximum_coefficient_bits": self.maximum_bits,
            "cached_derivative_couplings": len(self.channel_cache),
            "cached_lagrange_stencils": len(self.stencil_cache),
            "evidence_json_bytes": self.evidence_json_bytes,
            "caps": dict(self.caps),
            "shared": self.budget.snapshot(),
            "cap_adequacy_measured": False,
            "fields_constructed_here": 0,
            "inverses_solved_here": 0,
            "moments_evaluated_here": 0,
            "numerical_quadratures": 0,
        }


def _validate_modal_plan(modal_plan, work):
    if not isinstance(modal_plan, Mapping):
        raise TypeError("modal_plan must be an immutable mapping from project_canonical_sources")
    if modal_plan.get("schema") != "spatial-canonical-modal-plan-v1":
        raise ValueError("modal_plan schema must be spatial-canonical-modal-plan-v1")
    if modal_plan.get("passed") is not True:
        raise ValueError("modal_plan must report passed=True")
    if modal_plan.get("labels") != LABELS:
        raise ValueError("modal_plan labels must match ordered E0..E4, B0..B4")
    beta = modal_plan.get("gaussian_beta")
    if type(beta) is not F or beta != F(1):
        raise ValueError("modal_plan gaussian_beta must be exact Fraction(1)")
    prov = modal_plan.get("provenance")
    if (not isinstance(prov, Mapping)
            or prov.get("fixture_targets_used") is not False
            or prov.get("float_values_used") is not False
            or prov.get("truncation_used") is not False):
        raise ValueError("modal_plan provenance must certify fixture_targets_used=False, float_values_used=False, truncation_used=False")
    unavail = modal_plan.get("unavailable")
    if not isinstance(unavail, Mapping):
        raise ValueError("modal_plan must declare unavailable outputs")
    for key in _UNAVAILABLE_KEYS:
        item = unavail.get(key)
        if not isinstance(item, Mapping) or item.get("available") is not False or item.get("value") is not None:
            raise ValueError("modal_plan output must remain unavailable: " + key)

    raw_norms = modal_plan.get("angular_norms_over_4pi")
    if not isinstance(raw_norms, Mapping):
        raise ValueError("modal_plan must supply angular_norms_over_4pi mapping")
    norms = {}
    work.ops(len(raw_norms))
    for mode, raw_h in raw_norms.items():
        if type(mode) is not tuple or len(mode) != 2:
            raise ValueError("angular_norms_over_4pi key must be (ell, m)")
        ell, m = mode
        if type(ell) is not int or type(m) is not int or not 0 <= ell <= MAX_ELL or abs(m) > ell:
            raise ValueError("invalid mode in angular_norms_over_4pi: " + str(mode))
        h_val = work.coefficient(raw_h, strict_fraction=True)
        if h_val <= 0:
            raise ValueError("angular norm must be strictly positive for mode " + str(mode))
        expected_h = solid_harmonic(ell, m).norm_over_4pi
        if h_val != expected_h:
            raise ValueError(f"angular norm mismatch for mode {mode}: got {h_val}, expected {expected_h}")
        work.store(1)
        norms[mode] = h_val

    raw_sources = modal_plan.get("sources")
    if not isinstance(raw_sources, (tuple, list)) or len(raw_sources) != 10:
        raise ValueError("modal_plan must contain all ten ordered sources")
    parsed_sources = []
    for a in range(10):
        src = raw_sources[a]
        if not isinstance(src, Mapping) or src.get("label") != LABELS[a] or src.get("index") != a:
            raise ValueError(f"modal_plan source slot {a} label/index mismatch")
        comps = src.get("components")
        if not isinstance(comps, (tuple, list)) or len(comps) != 3:
            raise ValueError(f"modal_plan source {LABELS[a]} must contain three Cartesian components")
        comp_profiles = []
        for axis in range(3):
            comp = comps[axis]
            if (not isinstance(comp, Mapping)
                    or comp.get("axis") != axis
                    or comp.get("beta") != F(1)
                    or comp.get("reconstruction_exact") is not True
                    or comp.get("remainder_terms") != 0):
                raise ValueError(f"modal_plan {LABELS[a]} component {axis} invalid contract metadata")
            profs = comp.get("profiles")
            if not isinstance(profs, Mapping):
                raise TypeError(f"modal_plan {LABELS[a]} component {axis} profiles must be a mapping")
            if comp.get("exact_zero") is not (len(profs) == 0):
                raise ValueError(f"modal_plan {LABELS[a]} component {axis} exact_zero flag disagrees with profiles")
            clean_profs = {}
            for mode, s_poly in profs.items():
                if type(mode) is not tuple or len(mode) != 2:
                    raise ValueError("profile mode key must be (ell, m)")
                ell, m = mode
                if type(ell) is not int or type(m) is not int or not 0 <= ell <= MAX_ELL or abs(m) > ell:
                    raise ValueError(f"unsupported source mode {mode} outside MAX_ELL={MAX_ELL}")
                if mode not in norms:
                    raise ValueError(f"modal_plan missing angular_norms_over_4pi entry for mode {mode}")
                if not isinstance(s_poly, Mapping) or not s_poly:
                    raise ValueError(f"modal_plan profile {mode} must have nonempty radial polynomial")
                work.ops(len(s_poly))
                work.store(len(s_poly))
                clean_s = {}
                for k, raw_c in s_poly.items():
                    if type(k) is not int or k < 0:
                        raise ValueError("modal profile radial power k must be nonnegative int")
                    c = work.coefficient(raw_c, strict_fraction=True)
                    if not c:
                        raise ValueError("modal profile must not contain explicit zero coefficient")
                    clean_s[k] = c
                clean_profs[mode] = MappingProxyType(dict(sorted(clean_s.items())))
            comp_profiles.append(MappingProxyType(dict(sorted(clean_profs.items()))))
        exact_zero_src = all(len(cp) == 0 for cp in comp_profiles)
        if src.get("exact_zero") is not exact_zero_src:
            raise ValueError(f"modal_plan {LABELS[a]} source exact_zero flag mismatch")
        parsed_sources.append((LABELS[a], exact_zero_src, tuple(comp_profiles)))
    return beta, MappingProxyType(dict(sorted(norms.items()))), tuple(parsed_sources)


def _validate_and_capture_grid(grid, work):
    for attr in ("radius", "intervals", "h", "radii", "breakpoints", "breakpoint_indices"):
        if not hasattr(grid, attr):
            raise UnsupportedCoreFieldError("W1.grid missing public RadialGrid attribute: " + attr)
    radius_f = _finite_float(grid.radius, "grid.radius")
    if radius_f <= 0:
        raise UnsupportedCoreFieldError("grid.radius must be strictly positive")
    intervals = grid.intervals
    if type(intervals) is not int or intervals < 3:
        raise UnsupportedCoreFieldError("grid.intervals must be an integer >= 3")
    if intervals > work.caps["max_intervals"]:
        raise SpatialCanonicalCoreLimitError("intervals", intervals, work.caps["max_intervals"])
    h_f = _finite_float(grid.h, "grid.h")
    if h_f <= 0:
        raise UnsupportedCoreFieldError("grid.h must be strictly positive")
    radii_f = tuple(_finite_float(r, "grid.radii") for r in grid.radii)
    if len(radii_f) != intervals + 1 or radii_f[0] != 0.0 or radii_f[-1] != radius_f:
        raise UnsupportedCoreFieldError("grid.radii shape or endpoints invalid")
    if any(a >= b for a, b in zip(radii_f, radii_f[1:])):
        raise UnsupportedCoreFieldError("grid.radii must be strictly increasing")
    bp_indices = tuple(grid.breakpoint_indices)
    bps_f = tuple(_finite_float(b, "grid.breakpoints") for b in grid.breakpoints)
    if len(bp_indices) != len(bps_f):
        raise UnsupportedCoreFieldError("grid.breakpoints and grid.breakpoint_indices length mismatch")
    if any(type(idx) is not int or not 0 < idx < intervals for idx in bp_indices):
        raise UnsupportedCoreFieldError("grid.breakpoint_indices must be interior integers")
    if any(a >= b for a, b in zip(bp_indices, bp_indices[1:])):
        raise UnsupportedCoreFieldError("grid.breakpoint_indices must be strictly increasing")
    endpoints = (0, *bp_indices, intervals)
    if any(b - a < 3 for a, b in zip(endpoints, endpoints[1:])):
        raise UnsupportedCoreFieldError("every smooth grid segment must have at least 3 intervals")
    for idx, bp_f in zip(bp_indices, bps_f):
        if radii_f[idx] != bp_f:
            raise UnsupportedCoreFieldError("grid.breakpoints entry does not match grid.radii[index]")

    work.ops(intervals + 1)
    work.store(intervals + 1)
    radius_exact = work.coefficient(F.from_float(radius_f))
    h_exact = work.coefficient(F.from_float(h_f))
    radii_exact = tuple(work.coefficient(F.from_float(r)) for r in radii_f)
    bps_exact = tuple(radii_exact[idx] for idx in bp_indices)
    return {
        "radius_float": radius_f,
        "radius": radius_exact,
        "intervals": intervals,
        "h_float": h_f,
        "h": h_exact,
        "radii_float": radii_f,
        "radii": radii_exact,
        "breakpoints_float": bps_f,
        "breakpoints": bps_exact,
        "breakpoint_indices": bp_indices,
        "h_exact_match": (h_exact * intervals == radius_exact),
        "radii_exact_uniform": all(radii_exact[i] == i * h_exact for i in range(intervals + 1)),
    }


def _same_grid(grid_info, other_grid):
    return (
        _finite_float(other_grid.radius, "field.grid.radius") == grid_info["radius_float"]
        and other_grid.intervals == grid_info["intervals"]
        and _finite_float(other_grid.h, "field.grid.h") == grid_info["h_float"]
        and tuple(_finite_float(r, "field.grid.radii") for r in other_grid.radii) == grid_info["radii_float"]
        and tuple(other_grid.breakpoint_indices) == grid_info["breakpoint_indices"]
    )


def _validate_provider_contract(provider, grid_info, work, field_name):
    """Authenticate exact audited exterior-only provider classes recursively.

    Whole-interior constant-harmonicity on [0, R^-] is established from the exact
    pinned class identities (GaussianExteriorTail, GaussianDivergenceTail,
    LocalizedExteriorTail, LocalizedDerivativeTail, and recursive SumProviders),
    never from duck-typing, class-name strings, or finite point probes alone.
    Nested SumProviders nodes are inspected read-only; the original aggregate
    object, nesting, repeated-leaf multiplicity, and fsum order are preserved.
    """
    required_methods = (
        "origin_shift",
        "outside_response_regular_jet",
        "response_error_bounds",
        "provenance",
    )
    active_ancestors = set()

    def walk(node, path, depth):
        if depth > _MAX_PROVIDER_TREE_DEPTH:
            raise UnsupportedCoreFieldError(f"{path} exceeds maximum SumProviders nesting depth")
        node_id = id(node)
        if node_id in active_ancestors:
            raise UnsupportedCoreFieldError(f"{path} contains a cycle in SumProviders graph")

        node_type = type(node)
        is_aggregate = node_type is SumProviders
        if not is_aggregate and node_type not in _AUDITED_LEAF_PROVIDER_KINDS:
            raise UnsupportedCoreFieldError(
                f"{path} has unauthenticated provider class {node_type.__module__}.{node_type.__qualname__}; "
                "only exact pinned audited exterior-only provider classes and SumProviders are accepted"
            )

        for attr in ("mode_keys", "radius", "radius_exact"):
            if not hasattr(node, attr):
                raise UnsupportedCoreFieldError(f"{path} missing public attribute: {attr}")
        node_dict = getattr(node, "__dict__", None)
        for method in required_methods:
            if isinstance(node_dict, Mapping) and method in node_dict:
                raise UnsupportedCoreFieldError(f"{path} overrides audited method on instance: {method}")
            if not callable(getattr(node, method, None)):
                raise UnsupportedCoreFieldError(f"{path} missing callable method: {method}")

        p_radius_f = _finite_float(node.radius, f"{path}.radius")
        if p_radius_f != grid_info["radius_float"]:
            raise UnsupportedCoreFieldError(f"{path}.radius disagrees with grid.radius")
        p_exact = node.radius_exact
        if isinstance(p_exact, bool) or not isinstance(p_exact, (int, F)) or F(p_exact) != grid_info["radius"]:
            raise UnsupportedCoreFieldError(f"{path}.radius_exact disagrees with exact grid.radius")

        raw_modes = node.mode_keys
        if not isinstance(raw_modes, (tuple, list)):
            raise UnsupportedCoreFieldError(f"{path}.mode_keys must be a sorted unique sequence")
        work.ops(1 + len(raw_modes))
        p_modes = tuple(raw_modes)
        for mode in p_modes:
            if type(mode) is not tuple or len(mode) != 2:
                raise UnsupportedCoreFieldError(f"{path} mode must be (ell, m)")
            ell, m = mode
            if type(ell) is not int or type(m) is not int or not 0 <= ell <= MAX_ELL or abs(m) > ell:
                raise UnsupportedCoreFieldError(f"{path} unsupported mode: {mode}")
        if p_modes != tuple(sorted(set(p_modes))):
            raise UnsupportedCoreFieldError(f"{path}.mode_keys must be strictly sorted and unique")

        if is_aggregate:
            if not hasattr(node, "providers") or not isinstance(node.providers, tuple):
                raise UnsupportedCoreFieldError(f"{path}.providers must be a tuple on SumProviders")
            n_children = len(node.providers)
            work.ops(1 + n_children)
            work.store(6 + n_children)
            active_ancestors.add(node_id)
            try:
                child_topos = []
                union_modes = set()
                leaf_count = 0
                simple_fanout = {}
                error_fanout = {}
                for idx, child in enumerate(node.providers):
                    c_modes, c_topo, c_leaves, c_simple, c_err = walk(child, f"{path}.providers[{idx}]", depth + 1)
                    child_topos.append(c_topo)
                    union_modes.update(c_modes)
                    leaf_count += c_leaves
                    work.ops(len(c_modes))
                    for mode in c_modes:
                        simple_fanout[mode] = simple_fanout.get(mode, 0) + c_simple[mode]
                        # SumProviders.response_error_bounds calls BOTH response_error_bounds and
                        # outside_response_regular_jet on each matching child (spherical_york_reference.py:314-315).
                        error_fanout[mode] = error_fanout.get(mode, 0) + c_err[mode] + c_simple[mode]
            finally:
                active_ancestors.remove(node_id)
            expected_union = tuple(sorted(union_modes))
            if p_modes != expected_union:
                raise UnsupportedCoreFieldError(
                    f"{path}.mode_keys disagrees with sorted union of SumProviders child modes"
                )
            topo = MappingProxyType({
                "class": "SumProviders",
                "module": node_type.__module__,
                "expected_provenance_kind": _AUDITED_AGGREGATE_PROVIDER_KIND,
                "mode_count": len(p_modes),
                "child_count": n_children,
                "leaf_count": leaf_count,
                "children": tuple(child_topos),
            })
            return p_modes, topo, leaf_count, simple_fanout, error_fanout

        work.store(5)
        expected_kind = _AUDITED_LEAF_PROVIDER_KINDS[node_type]
        topo = MappingProxyType({
            "class": node_type.__name__,
            "module": node_type.__module__,
            "expected_provenance_kind": expected_kind,
            "mode_count": len(p_modes),
            "leaf_count": 1,
        })
        simple_fanout = {mode: 1 for mode in p_modes}
        error_fanout = {mode: 1 for mode in p_modes}
        return p_modes, topo, 1, simple_fanout, error_fanout

    p_modes, topo, leaf_count, simple_fanout, error_fanout = walk(provider, f"{field_name}.provider", 0)

    def verify_provenance_tree(node_topo, prov_obj, path):
        if not isinstance(prov_obj, Mapping):
            raise UnsupportedCoreFieldError(f"{path} provenance must be a mapping")
        expected_kind = node_topo["expected_provenance_kind"]
        if prov_obj.get("kind") != expected_kind:
            raise UnsupportedCoreFieldError(
                f"{path} provenance kind {prov_obj.get('kind')!r} disagrees with expected {expected_kind!r}"
            )
        if node_topo["class"] == "SumProviders":
            sub_provs = prov_obj.get("providers")
            if not isinstance(sub_provs, (tuple, list)) or len(sub_provs) != node_topo["child_count"]:
                raise UnsupportedCoreFieldError(
                    f"{path} SumProviders provenance 'providers' count disagrees with topology"
                )
            for idx, (c_topo, c_prov) in enumerate(zip(node_topo["children"], sub_provs)):
                verify_provenance_tree(c_topo, c_prov, f"{path}.providers[{idx}]")

    work.provider_call(1, leaf_count=leaf_count)
    raw_prov = provider.provenance()
    verify_provenance_tree(topo, raw_prov, f"{field_name}.provider.provenance")
    prov_exact = _exact_metadata_tree(raw_prov, work, f"{field_name}.provider.provenance")
    work.store(6)
    auth_record = MappingProxyType({
        "authenticated": True,
        "contract": "exact_pinned_audited_exterior_provider_classes_whole_interior_constant_harmonic",
        "interior_probes_role": "secondary_consistency_diagnostic_not_contract_proof",
        "original_aggregate_preserved": True,
        "root_class": topo["class"],
        "leaf_count": leaf_count,
        "topology": topo,
    })
    return set(p_modes), prov_exact, auth_record, simple_fanout, error_fanout


def _capture_scalar_field(field_name, field, grid_info, work, on_mode=None):
    """Capture complete public nodal, origin, base-a0, and provider-shift data from a ScalarField."""
    for attr in ("grid", "spec", "inverse", "alpha", "base", "provider", "mode_keys", "origin_coefficients"):
        if not hasattr(field, attr):
            raise UnsupportedCoreFieldError(f"{field_name} missing public ScalarField attribute: {attr}")
    if not _same_grid(grid_info, field.grid) or not _same_grid(grid_info, field.base.grid):
        raise UnsupportedCoreFieldError(f"{field_name} grid disagrees with W1.grid")
    if field.inverse != "P" or _finite_float(field.alpha, f"{field_name}.alpha") != 1.0:
        raise UnsupportedCoreFieldError(f"{field_name} must use inverse='P' (alpha=1.0) for York field W1")
    if field.base.inverse != field.inverse:
        raise UnsupportedCoreFieldError(f"{field_name}.base.inverse disagrees with field.inverse")
    spec = field.spec
    if field.provider is not spec.residual_provider:
        raise UnsupportedCoreFieldError(f"{field_name}.provider disagrees with spec.residual_provider")

    policy = spec.residual_policy
    if policy not in ("zero", "exact_correction"):
        raise UnsupportedCoreFieldError(
            f"{field_name} uses unsupported residual_policy={policy!r}; "
            "required interior harmonic correction cannot be established truthfully"
        )
    if not hasattr(spec, "exterior") or not hasattr(spec.exterior, "remainder_outer_bounds") or not hasattr(spec.exterior, "radius"):
        raise UnsupportedCoreFieldError(f"{field_name}.spec missing public ExteriorSource attributes")
    if _finite_float(spec.exterior.radius, f"{field_name}.spec.exterior.radius") != grid_info["radius_float"]:
        raise UnsupportedCoreFieldError(f"{field_name}.spec.exterior.radius disagrees with grid.radius")
    raw_outer_bounds = spec.exterior.remainder_outer_bounds
    if not isinstance(raw_outer_bounds, Mapping):
        raise UnsupportedCoreFieldError(f"{field_name}.spec.exterior.remainder_outer_bounds must be a mapping")

    modes = tuple(sorted(field.mode_keys))
    if len(modes) != len(set(modes)):
        raise UnsupportedCoreFieldError(f"{field_name}.mode_keys contains duplicates")
    if len(modes) > work.caps["max_modes_per_field"]:
        raise SpatialCanonicalCoreLimitError("modes_per_field", len(modes), work.caps["max_modes_per_field"])
    mode_set = set(modes)
    for mode in modes:
        if type(mode) is not tuple or len(mode) != 2:
            raise UnsupportedCoreFieldError(f"{field_name} mode must be (ell, m)")
        ell, m = mode
        if type(ell) is not int or type(m) is not int or not 0 <= ell <= MAX_ELL or abs(m) > ell:
            raise UnsupportedCoreFieldError(f"{field_name} mode {mode} outside supported MAX_ELL={MAX_ELL}")
    if set(raw_outer_bounds) != mode_set:
        raise UnsupportedCoreFieldError(f"{field_name}.spec.exterior.remainder_outer_bounds mode set disagrees with field.mode_keys")
    outer_bounds_f = {}
    for mode, val in raw_outer_bounds.items():
        bf = _finite_float(val, f"{field_name} {mode} exterior outer bound")
        if bf < 0.0:
            raise UnsupportedCoreFieldError(f"{field_name} {mode} exterior outer bound must be nonnegative")
        outer_bounds_f[mode] = bf

    if policy == "zero":
        if field.provider is not None:
            raise UnsupportedCoreFieldError(f"{field_name} has residual_policy='zero' with non-None provider")
        if any(bf != 0.0 for bf in outer_bounds_f.values()):
            raise UnsupportedCoreFieldError(f"{field_name} has residual_policy='zero' with nonzero outer bounds")
        provider_modes, provider_prov, provider_auth = set(), None, None
        provider_simple_fanout, provider_error_fanout = {}, {}
    else:
        if field.provider is None:
            raise UnsupportedCoreFieldError(f"{field_name} has residual_policy='exact_correction' with provider=None")
        (
            provider_modes,
            provider_prov,
            provider_auth,
            provider_simple_fanout,
            provider_error_fanout,
        ) = _validate_provider_contract(field.provider, grid_info, work, field_name)
        if not provider_modes <= mode_set:
            raise UnsupportedCoreFieldError(f"{field_name}.provider declares modes absent from field.mode_keys")
        uncovered = [mode for mode in modes if mode not in provider_modes and outer_bounds_f[mode] != 0.0]
        if uncovered:
            raise UnsupportedCoreFieldError(
                f"{field_name} exact_correction leaves nonzero exterior remainders uncovered: {uncovered}"
            )

    if not hasattr(spec, "source_limits") or not isinstance(spec.source_limits, Mapping):
        raise UnsupportedCoreFieldError(f"{field_name}.spec.source_limits must be a mapping")
    undeclared_limit_modes = sorted(set(spec.source_limits) - mode_set, key=repr)
    if undeclared_limit_modes:
        raise UnsupportedCoreFieldError(
            f"{field_name}.spec.source_limits contains undeclared mode(s): {undeclared_limit_modes}"
        )
    for lmode, lrow in spec.source_limits.items():
        if not isinstance(lrow, Mapping):
            raise UnsupportedCoreFieldError(f"{field_name}.spec.source_limits[{lmode}] must be a mapping")

    base_values_map = field.base.values
    if set(base_values_map) != mode_set or set(field.origin_coefficients) != mode_set or set(spec.origin_series) != mode_set:
        raise UnsupportedCoreFieldError(f"{field_name} mode sets disagree across base.values, origin_coefficients, and spec.origin_series")
    if hasattr(field, "origin_series_data") and callable(field.origin_series_data):
        osd = field.origin_series_data()
        if osd.get("coefficients") != field.origin_coefficients:
            raise UnsupportedCoreFieldError(f"{field_name}.origin_series_data() disagrees with origin_coefficients")

    base_diag_raw = field.base.diagnostics()
    if not isinstance(base_diag_raw, Mapping) or not isinstance(base_diag_raw.get("rows"), (tuple, list)):
        raise UnsupportedCoreFieldError(f"{field_name}.base.diagnostics() missing rows")
    base_rows = {}
    for row in base_diag_raw["rows"]:
        rmode = tuple(row["mode"])
        if rmode in base_rows:
            raise UnsupportedCoreFieldError(f"{field_name}.base.diagnostics() duplicate mode {rmode}")
        base_rows[rmode] = row
    if set(base_rows) != mode_set:
        raise UnsupportedCoreFieldError(f"{field_name}.base.diagnostics() mode set disagrees with field.mode_keys")

    nodal_values = {}
    origin_coeffs = {}
    source_origin_coeffs = {}
    origin_patch_radii = {}
    origin_patch_indices = {}
    base_a0_map = {}
    provider_shifts = {}
    full_a0_map = {}
    a0_discrepancies = {}
    source_limits_map = {}
    origin_error_bounds_map = {}
    provider_error_bounds_map = {}
    base_diag_exact = {}

    alpha_f = 1.0
    n_knots = grid_info["intervals"] + 1
    bps_f = grid_info["breakpoints_float"]
    bp_indices = grid_info["breakpoint_indices"]

    for mode in modes:
        if on_mode is not None:
            on_mode(mode)
        ell, m = mode

        # 1. Capture raw finite binary64 FD nodal values.
        raw_vals = base_values_map[mode]
        if len(raw_vals) != n_knots:
            raise UnsupportedCoreFieldError(f"{field_name} {mode} nodal value count != intervals + 1")
        work.ops(n_knots)
        work.store(n_knots)
        nodal_values[mode] = tuple(work.coefficient(F.from_float(_finite_float(v, f"{field_name} {mode} nodal"))) for v in raw_vals)

        # 2. Capture origin patch and source Taylor series.
        origin_spec = spec.origin_series[mode]
        patch_f = _finite_float(origin_spec.radius, f"{field_name} {mode} origin.radius")
        diag_patch_f = _finite_float(base_rows[mode]["origin_radius"], f"{field_name} {mode} diag origin_radius")
        if patch_f != diag_patch_f or patch_f not in bps_f:
            raise UnsupportedCoreFieldError(f"{field_name} {mode} origin patch radius must be a declared grid breakpoint")
        patch_idx = bp_indices[bps_f.index(patch_f)]
        src_origin_floats = tuple(_finite_float(d, f"{field_name} {mode} source origin coeff") for d in origin_spec.coefficients)
        if not src_origin_floats:
            raise UnsupportedCoreFieldError(f"{field_name} {mode} source origin coefficients empty")
        err_bounds_floats = tuple(_finite_float(b, f"{field_name} {mode} origin error bound") for b in origin_spec.error_bounds)
        if len(err_bounds_floats) < 3 or any(b < 0.0 for b in err_bounds_floats):
            raise UnsupportedCoreFieldError(f"{field_name} {mode} origin error_bounds invalid")

        origin_patch_radii[mode] = grid_info["radii"][patch_idx]
        origin_patch_indices[mode] = patch_idx
        work.ops(len(src_origin_floats) + len(err_bounds_floats))
        work.store(len(src_origin_floats) + len(err_bounds_floats))
        source_origin_coeffs[mode] = tuple(work.coefficient(F.from_float(d)) for d in src_origin_floats)
        origin_error_bounds_map[mode] = tuple(work.coefficient(F.from_float(b)) for b in err_bounds_floats)

        # 3. Capture base a0 directly from base.diagnostics() (NEVER inferred by subtraction).
        base_a0_f = _finite_float(base_rows[mode]["origin_a0"], f"{field_name} {mode} base origin_a0")

        # 4. Capture actual provider shift directly on the original provider object
        #    (midpoint and R-left probes are secondary runtime consistency diagnostics only;
        #     whole-interior harmonicity is authenticated by exact audited class identity above).
        if mode in provider_modes:
            simple_leaves = provider_simple_fanout[mode]
            error_leaves = provider_error_fanout[mode]
            work.provider_call(1, leaf_count=simple_leaves)
            shift_f = _finite_float(field.provider.origin_shift(ell, m, alpha_f), f"{field_name} {mode} provider.origin_shift")
            mid_f = grid_info["radii_float"][grid_info["intervals"] // 2]
            for tag, probe_r in (("midpoint", mid_f), ("R-left", grid_info["radius_float"])):
                work.provider_call(1, leaf_count=simple_leaves)
                probe_jet = tuple(field.provider.outside_response_regular_jet(ell, m, probe_r, alpha_f, order=1, side="left"))
                if len(probe_jet) != 2:
                    raise UnsupportedCoreFieldError(f"{field_name} {mode} provider jet length != 2 at {tag}")
                p0 = _finite_float(probe_jet[0], f"{field_name} {mode} provider {tag} value")
                p1 = _finite_float(probe_jet[1], f"{field_name} {mode} provider {tag} s-derivative")
                if _float_bits(p0) != _float_bits(shift_f) or p1 != 0.0:
                    raise UnsupportedCoreFieldError(
                        f"{field_name} {mode} provider secondary interior diagnostic at {tag} ({p0!r}, {p1!r}) "
                        f"disagrees with constant harmonic shift ({shift_f!r}, 0.0)"
                    )
            work.provider_call(1, leaf_count=error_leaves)
            eb0 = tuple(_finite_float(b, "provider error bound 0")
                        for b in field.provider.response_error_bounds(ell, m, 0.0, alpha_f, order=0))
            work.provider_call(1, leaf_count=error_leaves)
            ebR = tuple(_finite_float(b, "provider error bound R")
                        for b in field.provider.response_error_bounds(ell, m, grid_info["radius_float"], alpha_f, order=1, side="left"))
            if len(eb0) != 1 or len(ebR) != 2 or any(b < 0.0 for b in (*eb0, *ebR)):
                raise UnsupportedCoreFieldError(f"{field_name} {mode} provider returned invalid error bounds")
            expected_full_a0_f = base_a0_f + shift_f
            work.ops(6)
            work.store(4)
            provider_error_bounds_map[mode] = MappingProxyType({
                "at_origin_order0": work.coefficient(F.from_float(eb0[0])),
                "at_R_left_order0": work.coefficient(F.from_float(ebR[0])),
                "at_R_left_order1": work.coefficient(F.from_float(ebR[1])),
            })
        else:
            shift_f = 0.0
            expected_full_a0_f = base_a0_f
            work.ops(3)
            work.store(4)
            provider_error_bounds_map[mode] = MappingProxyType({
                "at_origin_order0": F(0),
                "at_R_left_order0": F(0),
                "at_R_left_order1": F(0),
            })

        # 5. Capture stored origin_coefficients and verify bitwise binary64 agreement for a0 and all higher coeffs.
        stored_floats = tuple(_finite_float(c, f"{field_name} {mode} origin_coefficients") for c in field.origin_coefficients[mode])
        if len(stored_floats) != 1 + len(src_origin_floats):
            raise UnsupportedCoreFieldError(f"{field_name} {mode} stored origin_coefficients length mismatch")
        full_a0_f = stored_floats[0]
        if _float_bits(full_a0_f) != _float_bits(expected_full_a0_f):
            raise UnsupportedCoreFieldError(
                f"{field_name} {mode} stored full_a0 ({full_a0_f!r}) disagrees bitwise with "
                f"base_a0 + captured_shift ({expected_full_a0_f!r})"
            )
        for k, d_f in enumerate(src_origin_floats):
            # Exact binary64 operation order of spherical_york_reference.py:495 & spherical_green_reference.py:569.
            expected_higher = -alpha_f * d_f / (2 * (k + 1) * (2 * ell + 2 * k + 3))
            if not isfinite(expected_higher) or _float_bits(stored_floats[k + 1]) != _float_bits(expected_higher):
                raise UnsupportedCoreFieldError(
                    f"{field_name} {mode} higher origin coefficient k={k + 1} ({stored_floats[k + 1]!r}) "
                    f"disagrees bitwise with documented binary64 reconstruction ({expected_higher!r})"
                )

        work.ops(len(stored_floats) + 3)
        work.store(len(stored_floats) + 4)
        base_a0_rat = work.coefficient(F.from_float(base_a0_f))
        shift_rat = work.coefficient(F.from_float(shift_f))
        full_a0_rat = work.coefficient(F.from_float(full_a0_f))
        disc_rat = work.coefficient(full_a0_rat - (base_a0_rat + shift_rat))
        origin_coeffs[mode] = tuple(work.coefficient(F.from_float(c)) for c in stored_floats)
        base_a0_map[mode] = base_a0_rat
        provider_shifts[mode] = shift_rat
        full_a0_map[mode] = full_a0_rat
        a0_discrepancies[mode] = disc_rat

        # 6. Capture source joins (left, right traces) and base diagnostics losslessly.
        raw_limits = spec.source_limits.get(mode, {})
        n_lim = len(raw_limits)
        work.ops(1 + 3 * n_lim)
        work.store(1 + 3 * n_lim)
        lim_clean = {}
        for j_rad, pair in raw_limits.items():
            jf = _finite_float(j_rad, f"{field_name} {mode} source_limit radius")
            if jf not in bps_f:
                raise UnsupportedCoreFieldError(f"{field_name} {mode} source_limit radius not in grid.breakpoints")
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise UnsupportedCoreFieldError(f"{field_name} {mode} source_limit must be (left, right) pair")
            l_val = work.coefficient(F.from_float(_finite_float(pair[0], "left trace")))
            r_val = work.coefficient(F.from_float(_finite_float(pair[1], "right trace")))
            j_idx = bp_indices[bps_f.index(jf)]
            lim_clean[grid_info["radii"][j_idx]] = (l_val, r_val)
        source_limits_map[mode] = MappingProxyType(dict(sorted(lim_clean.items())))
        base_diag_exact[mode] = _exact_metadata_tree(base_rows[mode], work, f"{field_name}.{mode}.base_diag")

    source_prov_exact = _exact_metadata_tree(spec.provenance, work, f"{field_name}.spec.provenance")
    return MappingProxyType({
        "name": field_name,
        "inverse": field.inverse,
        "alpha": F(1),
        "residual_policy": policy,
        "mode_keys": modes,
        "provider_mode_keys": tuple(sorted(provider_modes)),
        "provider_contract_authentication": provider_auth,
        "nodal_values": MappingProxyType(nodal_values),
        "origin_coefficients": MappingProxyType(origin_coeffs),
        "source_origin_coefficients": MappingProxyType(source_origin_coeffs),
        "origin_patch_radii": MappingProxyType(origin_patch_radii),
        "origin_patch_indices": MappingProxyType(origin_patch_indices),
        "base_a0": MappingProxyType(base_a0_map),
        "provider_shifts": MappingProxyType(provider_shifts),
        "full_a0": MappingProxyType(full_a0_map),
        "a0_rounding_discrepancies": MappingProxyType(a0_discrepancies),
        "a0_bitwise_verified": True,
        "higher_origin_bitwise_verified": True,
        "source_limits": MappingProxyType(source_limits_map),
        "origin_source_error_bounds": MappingProxyType(origin_error_bounds_map),
        "provider_arithmetic_error_bounds": MappingProxyType(provider_error_bounds_map),
        "source_provenance": source_prov_exact,
        "provider_provenance": provider_prov,
        "base_diagnostics": MappingProxyType(base_diag_exact),
    })


def _build_nominal_partition(grid_info, captured_fields, work):
    """Build exact nominal radial partition generalizing from actual grid & origin patches."""
    all_patch_indices = {
        idx
        for field_data in captured_fields.values()
        for idx in field_data["origin_patch_indices"].values()
    }
    intervals_n = grid_info["intervals"]
    bp_indices = grid_info["breakpoint_indices"]
    radii = grid_info["radii"]
    if not all_patch_indices:
        p_min = 0
        common_patch_idx = None
    else:
        p_min = min(all_patch_indices)
        common_patch_idx = p_min if len(all_patch_indices) == 1 else None

    endpoints = (0, *bp_indices, intervals_n)
    segments = tuple(zip(endpoints, endpoints[1:]))

    def find_segment(cell_n):
        for seg_lo, seg_hi in segments:
            if seg_lo <= cell_n < seg_hi:
                return seg_lo, seg_hi
        raise RuntimeError(f"Grid cell {cell_n} outside grid segments")

    origin_knots = (0, *(bp for bp in bp_indices if bp < p_min), p_min) if p_min > 0 else ()
    planned_intervals = (max(0, len(origin_knots) - 1)) + (intervals_n - p_min)
    if planned_intervals > work.caps["max_intervals"]:
        raise SpatialCanonicalCoreLimitError("intervals", planned_intervals, work.caps["max_intervals"])

    partition = []
    for k_lo, k_hi in zip(origin_knots, origin_knots[1:]):
        seg_lo, seg_hi = find_segment(k_lo)
        partition.append(MappingProxyType({
            "index": len(partition),
            "kind": "origin_patch",
            "knot_lo": k_lo,
            "knot_hi": k_hi,
            "a": radii[k_lo],
            "b": radii[k_hi],
            "segment_lo": seg_lo,
            "segment_hi": seg_hi,
            "stencil_start": None,
        }))

    for n in range(p_min, intervals_n):
        seg_lo, seg_hi = find_segment(n)
        # Clamped four-node stencil matching spherical_green_reference._sample_jet (right-stencil knot convention).
        start = min(max(n - 1, seg_lo), seg_hi - 3)
        work.lagrange_stencil_basis(start, grid_info["h"])
        mixed = any(idx > n for idx in all_patch_indices)
        partition.append(MappingProxyType({
            "index": len(partition),
            "kind": "mixed_origin_fd_cell" if mixed else "fd_cell",
            "knot_lo": n,
            "knot_hi": n + 1,
            "a": radii[n],
            "b": radii[n + 1],
            "segment_lo": seg_lo,
            "segment_hi": seg_hi,
            "stencil_start": start,
        }))

    work.store(len(partition))
    return tuple(partition), common_patch_idx


def _cubic_coeffs_for_mode(field_data, mode, stencil_start, h_exact, work):
    """Exact rational coefficients (gamma_0, gamma_1, gamma_2, gamma_3) of base FD cubic in r."""
    basis = work.lagrange_stencil_basis(stencil_start, h_exact)
    vals = field_data["nodal_values"][mode]
    y0, y1, y2, y3 = vals[stencil_start], vals[stencil_start + 1], vals[stencil_start + 2], vals[stencil_start + 3]
    work.ops(32)
    work.store(4)
    gammas = []
    for q in range(4):
        acc = work.coefficient(
            work.coefficient(y0 * basis[0][q])
            + work.coefficient(y1 * basis[1][q])
            + work.coefficient(y2 * basis[2][q])
            + work.coefficient(y3 * basis[3][q])
        )
        gammas.append(acc)
    return tuple(gammas)


def prepare_canonical_core(modal_plan, W1, *, budget, caps, progress=None):
    """Capture live W1 data and compile all ten exact nominal core Gaussian-polynomial integrands.

    Returns a deeply immutable exact rational plan normalized as g_York,core / (8*pi).
    Does not evaluate Gaussian moments, run quadratures, construct fields, or solve inverses.
    """
    if progress is not None and not callable(progress):
        raise TypeError("progress must be callable")

    work = None
    phase = "validation"
    current_field = None
    current_mode = None
    current_source = None
    current_interval = None
    completed_fields = []
    completed_pairings = []

    def emit(stage, **payload):
        if progress is not None:
            progress({"stage": stage, **core_to_json(payload)})

    try:
        work = _CoreWork(budget, caps)
        beta, angular_norms, parsed_sources = _validate_modal_plan(modal_plan, work)
        emit("spatial_canonical_core_validated", source_count=10, beta=beta, work=work.snapshot())

        # Phase 2: Capture live W1 fields without constructing fields or re-solving inverses.
        phase = "field_capture"
        for attr in ("V", "chi", "grid", "source_record"):
            if not hasattr(W1, attr):
                raise UnsupportedCoreFieldError("W1 missing public YorkField attribute: " + attr)
        vfields = tuple(W1.V)
        if len(vfields) != 3:
            raise UnsupportedCoreFieldError("W1.V must contain three Cartesian ScalarField components")
        if hasattr(W1, "vfields") and tuple(W1.vfields) != vfields:
            raise UnsupportedCoreFieldError("W1.vfields disagrees with W1.V")

        grid_info = _validate_and_capture_grid(W1.grid, work)
        captured_fields = {}
        def set_mode(md):
            nonlocal current_mode
            current_mode = md

        for fname, fobj in (("V0", vfields[0]), ("V1", vfields[1]), ("V2", vfields[2]), ("chi", W1.chi)):
            current_field = fname
            current_mode = None
            captured_fields[fname] = _capture_scalar_field(
                fname, fobj, grid_info, work, on_mode=set_mode
            )
            completed_fields.append(fname)
        current_field = None
        current_mode = None
        source_record_exact = _exact_metadata_tree(W1.source_record, work, "W1.source_record")
        emit("spatial_canonical_core_captured", fields=completed_fields, work=work.snapshot())

        # Phase 3: Build actual nominal radial partition & Lagrange stencil bases.
        phase = "partition_and_interpolation"
        partition, common_patch_idx = _build_nominal_partition(grid_info, captured_fields, work)
        emit("spatial_canonical_core_partitioned", interval_count=len(partition), work=work.snapshot())

        # Phase 4: Compute & independently verify all needed chi harmonic derivative channels.
        phase = "integrand_compilation"
        source_ells_by_axis = [set(), set(), set()]
        for _, _, comp_profiles in parsed_sources:
            for axis in range(3):
                for (L, _) in comp_profiles[axis]:
                    source_ells_by_axis[axis].add(L)

        chi_data = captured_fields["chi"]
        for mode in chi_data["mode_keys"]:
            ell, m = mode
            current_field = "chi"
            current_mode = mode
            for axis in range(3):
                if ell >= 1 and (ell - 1) in source_ells_by_axis[axis]:
                    work.derivative_channels(ell, m, axis, "lower")
                if (ell + 1) in source_ells_by_axis[axis]:
                    work.derivative_channels(ell, m, axis, "upper")
        current_field = None
        current_mode = None

        # Pre-cache FD cubic coefficients per (field_name, mode, stencil_start) across paired modes only.
        needed_v_modes = [set(), set(), set()]
        needed_chi_modes = set()
        pairing_links = []
        for a, (label, exact_zero_src, comp_profiles) in enumerate(parsed_sources):
            paired_v = []
            unpaired_src_v = []
            unpaired_fld_v = []
            for axis in range(3):
                v_modes = set(captured_fields[f"V{axis}"]["mode_keys"])
                s_modes = set(comp_profiles[axis].keys())
                common = tuple(sorted(s_modes & v_modes))
                paired_v.append(common)
                unpaired_src_v.append(tuple(sorted(s_modes - v_modes)))
                unpaired_fld_v.append(tuple(sorted(v_modes - s_modes)))
                needed_v_modes[axis].update(common)

            paired_chi = []
            used_chi_for_source = set()
            for chi_mode in chi_data["mode_keys"]:
                ell, m = chi_mode
                for axis in range(3):
                    s_profs = comp_profiles[axis]
                    if ell >= 1 and (ell - 1) in source_ells_by_axis[axis]:
                        ch = work.derivative_channels(ell, m, axis, "lower")
                        for target_mode, d_coeff in ch.items():
                            if target_mode in s_profs:
                                paired_chi.append((chi_mode, axis, "lower", target_mode, d_coeff))
                                used_chi_for_source.add(chi_mode)
                                needed_chi_modes.add(chi_mode)
                    if (ell + 1) in source_ells_by_axis[axis]:
                        ch = work.derivative_channels(ell, m, axis, "upper")
                        for target_mode, a_coeff in ch.items():
                            if target_mode in s_profs:
                                paired_chi.append((chi_mode, axis, "upper", target_mode, a_coeff))
                                used_chi_for_source.add(chi_mode)
                                needed_chi_modes.add(chi_mode)
            unpaired_chi = tuple(sorted(set(chi_data["mode_keys"]) - used_chi_for_source))
            pairing_links.append((
                tuple(paired_v),
                tuple(unpaired_src_v),
                tuple(unpaired_fld_v),
                tuple(paired_chi),
                unpaired_chi,
            ))

        # Cache cubic coefficients only for needed (field_name, mode, stencil_start) triples outside each mode's origin patch.
        cubic_cache = {}
        for axis in range(3):
            fname = f"V{axis}"
            fdata = captured_fields[fname]
            current_field = fname
            for mode in sorted(needed_v_modes[axis]):
                current_mode = mode
                p_idx = fdata["origin_patch_indices"][mode]
                needed_starts = sorted({
                    iv["stencil_start"]
                    for iv in partition
                    if iv["stencil_start"] is not None and iv["knot_lo"] >= p_idx
                })
                for st in needed_starts:
                    cubic_cache[(fname, mode, st)] = _cubic_coeffs_for_mode(fdata, mode, st, grid_info["h"], work)
        current_field = "chi"
        for mode in sorted(needed_chi_modes):
            current_mode = mode
            p_idx = chi_data["origin_patch_indices"][mode]
            needed_starts = sorted({
                iv["stencil_start"]
                for iv in partition
                if iv["stencil_start"] is not None and iv["knot_lo"] >= p_idx
            })
            for st in needed_starts:
                cubic_cache[("chi", mode, st)] = _cubic_coeffs_for_mode(chi_data, mode, st, grid_info["h"], work)
        current_field = None
        current_mode = None

        # Compile exact signed Gaussian-polynomial integrands for all 10 pairings x all intervals.
        all_requested_powers = set()
        pairings = []
        for a, (label, exact_zero_src, comp_profiles) in enumerate(parsed_sources):
            current_source = label
            paired_v, unpaired_src_v, unpaired_fld_v, paired_chi, unpaired_chi = pairing_links[a]
            interval_entries = []
            source_powers = set()

            for iv in partition:
                current_interval = iv["index"]
                knot_lo = iv["knot_lo"]
                st = iv["stencil_start"]
                poly = {}

                # 1. Direct V contribution: -h_LM e^(-r^2) P^{(b)}_{alpha,i,LM}(r^2) r^(L+2) v_{iLM}(r)
                for axis in range(3):
                    fdata = captured_fields[f"V{axis}"]
                    s_profs = comp_profiles[axis]
                    for mode in paired_v[axis]:
                        L, _ = mode
                        h_lm = angular_norms[mode]
                        p_s = s_profs[mode]
                        in_origin = knot_lo < fdata["origin_patch_indices"][mode]
                        if in_origin:
                            # Complete stored nominal origin polynomial ONCE (includes full_a0; no doubled shift).
                            orig = fdata["origin_coefficients"][mode]
                            work.ops(2 * len(p_s) * len(orig))
                            for k, c_b in p_s.items():
                                pref = work.coefficient(-h_lm * c_b)
                                for j, c_v in enumerate(orig):
                                    if c_v:
                                        work.put_radial(poly, 2 * L + 2 * k + 2 * j + 2, work.coefficient(pref * c_v))
                        else:
                            # FD cell: base cubic interpolant + verified exterior-source harmonic shift * r^L.
                            gammas = cubic_cache[(f"V{axis}", mode, st)]
                            shift = fdata["provider_shifts"][mode]
                            work.ops(2 * len(p_s) * 5)
                            for k, c_b in p_s.items():
                                pref = work.coefficient(-h_lm * c_b)
                                for q, g_q in enumerate(gammas):
                                    if g_q:
                                        work.put_radial(poly, L + 2 * k + q + 2, work.coefficient(pref * g_q))
                                if shift:
                                    work.put_radial(poly, 2 * L + 2 * k + 2, work.coefficient(pref * shift))

                # 2. chi lower & upper derivative-channel contributions
                for chi_mode, axis, branch, target_mode, ang_coeff in paired_chi:
                    ell, _ = chi_mode
                    h_target = angular_norms[target_mode]
                    p_s = comp_profiles[axis][target_mode]
                    in_origin = knot_lo < chi_data["origin_patch_indices"][chi_mode]
                    if branch == "lower":
                        # -h_{l-1,M} d^i_{lm,M} / (4*(2l+1)) P^{(b)} r^l [(l+1) c_l + r c'_l]
                        base_pref = work.coefficient(-h_target * ang_coeff / F(4 * (2 * ell + 1)))
                        if in_origin:
                            orig = chi_data["origin_coefficients"][chi_mode]
                            work.ops(2 * len(p_s) * len(orig))
                            for k, c_b in p_s.items():
                                pref = work.coefficient(base_pref * c_b)
                                for j, c_chi in enumerate(orig):
                                    if c_chi:
                                        factor = work.coefficient(F(2 * ell + 2 * j + 1) * c_chi)
                                        work.put_radial(poly, 2 * ell + 2 * k + 2 * j, work.coefficient(pref * factor))
                        else:
                            gammas = cubic_cache[("chi", chi_mode, st)]
                            shift = chi_data["provider_shifts"][chi_mode]
                            work.ops(2 * len(p_s) * 5)
                            for k, c_b in p_s.items():
                                pref = work.coefficient(base_pref * c_b)
                                for q, g_q in enumerate(gammas):
                                    if g_q:
                                        factor = work.coefficient(F(ell + 1 + q) * g_q)
                                        work.put_radial(poly, ell + 2 * k + q, work.coefficient(pref * factor))
                                if shift:
                                    # (2*ell + 1) cancels the denominator (2*ell + 1) cleanly.
                                    shift_factor = work.coefficient(F(2 * ell + 1) * shift)
                                    work.put_radial(poly, 2 * ell + 2 * k, work.coefficient(pref * shift_factor))
                    else:
                        # Upper branch: -h_{l+1,M} a^i_{lm,M} / 4 P^{(b)} r^(l+2) [r c'_l - l c_l]
                        base_pref = work.coefficient(-h_target * ang_coeff / F(4))
                        if in_origin:
                            orig = chi_data["origin_coefficients"][chi_mode]
                            work.ops(2 * len(p_s) * len(orig))
                            for k, c_b in p_s.items():
                                pref = work.coefficient(base_pref * c_b)
                                for j, c_chi in enumerate(orig):
                                    # j == 0 contributes 2*0 = 0 identically (harmonic a0 has zero upper derivative).
                                    if j >= 1 and c_chi:
                                        factor = work.coefficient(F(2 * j) * c_chi)
                                        work.put_radial(poly, 2 * ell + 2 * k + 2 * j + 2, work.coefficient(pref * factor))
                        else:
                            gammas = cubic_cache[("chi", chi_mode, st)]
                            # Exterior harmonic shift * r^ell cancels identically in [r c'_l - l c_l].
                            work.ops(2 * len(p_s) * 4)
                            for k, c_b in p_s.items():
                                pref = work.coefficient(base_pref * c_b)
                                for q, g_q in enumerate(gammas):
                                    mult = q - ell
                                    if mult and g_q:
                                        factor = work.coefficient(F(mult) * g_q)
                                        work.put_radial(poly, ell + 2 * k + q + 2, work.coefficient(pref * factor))

                frozen_poly = MappingProxyType(dict(sorted(poly.items())))
                source_powers.update(frozen_poly.keys())
                interval_entries.append(MappingProxyType({
                    "interval_index": iv["index"],
                    "exact_zero": len(frozen_poly) == 0,
                    "max_power": max(frozen_poly, default=None),
                    "radial_polynomial": frozen_poly,
                }))

            current_interval = None
            all_requested_powers.update(source_powers)
            exact_zero_integrand = all(ie["exact_zero"] for ie in interval_entries)
            paired_chi_summary = tuple(
                MappingProxyType({
                    "chi_mode": cm,
                    "axis": ax,
                    "branch": br,
                    "source_mode": tm,
                    "coupling": coeff,
                })
                for cm, ax, br, tm, coeff in paired_chi
            )
            pairings.append(MappingProxyType({
                "label": label,
                "index": a,
                "exact_zero_source": exact_zero_src,
                "exact_zero_integrand": exact_zero_integrand,
                "min_power": min(source_powers, default=None),
                "max_power": max(source_powers, default=None),
                "paired_v_modes": paired_v,
                "unpaired_source_v_modes": unpaired_src_v,
                "unpaired_field_v_modes": unpaired_fld_v,
                "paired_chi_channels": paired_chi_summary,
                "unpaired_chi_modes": unpaired_chi,
                "intervals": tuple(interval_entries),
            }))
            completed_pairings.append(label)
            emit("spatial_canonical_core_pairing_compiled",
                 label=label, completed=a + 1, total=10,
                 exact_zero_integrand=exact_zero_integrand,
                 max_power=max(source_powers, default=None),
                 work=work.snapshot())

        current_source = None
        current_interval = None

        # Phase 5: Moment-domain preflight (0..68, without evaluating moments) & finalization.
        phase = "finalization"
        unsupported = [p for p in all_requested_powers if not MOMENT_POWER_MIN <= p <= MOMENT_POWER_MAX]
        if unsupported:
            raise UnsupportedMomentPowerError(unsupported)
        requested_powers = tuple(sorted(all_requested_powers))

        channels_used = MappingProxyType(dict(sorted(work.channel_cache.items())))
        work.store(len(channels_used))

        grid_public = MappingProxyType({
            "radius": grid_info["radius"],
            "intervals": grid_info["intervals"],
            "h": grid_info["h"],
            "radii": grid_info["radii"],
            "breakpoints": grid_info["breakpoints"],
            "breakpoint_indices": grid_info["breakpoint_indices"],
            "common_origin_patch_index": common_patch_idx,
            "h_exact_match": grid_info["h_exact_match"],
            "radii_exact_uniform": grid_info["radii_exact_uniform"],
        })
        moment_preflight = MappingProxyType({
            "public_domain": (MOMENT_POWER_MIN, MOMENT_POWER_MAX),
            "moments_evaluated": False,
            "passed": True,
            "requested_powers": requested_powers,
            "min_power": min(requested_powers, default=None),
            "max_power": max(requested_powers, default=None),
            "distinct_power_count": len(requested_powers),
            "historical_degree_67_forecast_is_conditional": True,
        })
        error_ledgers = MappingProxyType({
            "per_field": MappingProxyType({
                fname: MappingProxyType({
                    "a0_rounding_discrepancies": fdata["a0_rounding_discrepancies"],
                    "origin_source_error_bounds": fdata["origin_source_error_bounds"],
                    "provider_arithmetic_error_bounds": fdata["provider_arithmetic_error_bounds"],
                })
                for fname, fdata in captured_fields.items()
            }),
            "interpolation_and_fd_errors": "unbounded_here_requires_held_out_public_jet_and_refinement_checks",
            "unresolved_physical_errors": "unbounded_here",
            "total_error_certified": False,
        })
        unavailable = MappingProxyType({
            key: MappingProxyType({
                "available": False,
                "value": None,
                "reason": "requires moment integration, exterior pairing, full Gram solve, and downstream assembly",
            })
            for key in _UNAVAILABLE_KEYS
        })
        plan = {
            "schema": "spatial-canonical-core-plan-v1",
            "passed": True,
            "labels": LABELS,
            "gaussian_beta": beta,
            "normalization": "g_York,core / (8*pi) = sum_{interval} integral_{a}^{b} exp(-r^2) Q_{alpha,interval}(r) dr",
            "conventions": {
                "york_field": "W1 = -V - grad(chi)/4",
                "harmonic_basis": "unnormalized real Condon-Shortley H_lm(x) = r^l H_lm(n), integral H_lm^2 dOmega = 4*pi*h_lm",
                "shell_vs_regular": "v_{iLM}(r) := r^L G_{V_i,LM}(r^2) and c_{lm}(r) := r^l G_{chi,lm}(r^2) kept distinct from G(s)",
                "origin_patch_policy": "complete stored nominal origin polynomial used once; exterior harmonic shift not doubled",
                "fd_stencil_policy": "clamped 4-node Lagrange cubic within each smooth segment matching _sample_jet right-stencil knot convention, plus shift*r^l",
                "ode_higher_jets_not_assumed_cubic_derivatives": True,
            },
            "grid": grid_public,
            "partition": partition,
            "captured_fields": MappingProxyType(captured_fields),
            "york_source_record": source_record_exact,
            "derivative_channels_used": channels_used,
            "angular_norms_over_4pi": angular_norms,
            "pairings": tuple(pairings),
            "moment_preflight": moment_preflight,
            "error_ledgers": error_ledgers,
            "required_future_checks": {
                "held_out_public_jet_checks": (
                    "Compare exact nominal piecewise-cubic + shift reconstruction against live public "
                    "(i) W1.V[i].regular_jet(..., order=1) and W1.chi.regular_jet(..., order=1) "
                    "(value and first derivative with respect to s=r^2, or explicitly converted radial "
                    "value/first derivative, excluding ODE-derived order>=2 jets), and "
                    "(ii) W1.jet(point, order=0)['value'] ONLY, at held-out interior, origin-patch, "
                    "and join left/right radii before accepting on a real field. "
                    "Exclude W1.jet(order>=1) gradient and Hessian because W1 gradient uses chi's "
                    "ODE-derived second public derivative and need not differentiate the nominal cubic."
                ),
                "w1_gradient_and_hessian_excluded": True,
                "numeric_error_bounds_fabricated_here": False,
            },
            "provenance": {
                "nominal_interpolant_reconstruction_only": True,
                "public_floating_evaluation_proved": False,
                "physical_fd_accuracy_certified": False,
                "field_constructed_here": False,
                "inverse_solved_here": False,
                "moments_evaluated_here": False,
                "derivative_channels_independently_cartesian_verified": True,
                "provider_whole_interior_contract_authenticated_by_exact_class_identity": True,
                "provider_interior_probes_are_secondary_diagnostics_only": True,
                "core_json_entry_list_fields": tuple(sorted(_CORE_ENTRY_LIST_FIELDS)),
            },
            "unavailable": unavailable,
            "work": work.snapshot(),
        }

        # Enforce finite evidence byte cap against exact JSON representation (fixed-point exact size).
        for _ in range(4):
            encoded_bytes = len(
                json.dumps(core_to_json(plan), ensure_ascii=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
            )
            if encoded_bytes > work.caps["max_evidence_bytes"]:
                raise SpatialCanonicalCoreLimitError("evidence_bytes", encoded_bytes, work.caps["max_evidence_bytes"])
            if work.evidence_json_bytes == encoded_bytes:
                break
            work.evidence_json_bytes = encoded_bytes
            plan["work"] = work.snapshot()
        else:
            raise RuntimeError("evidence_json_bytes failed to converge")
        frozen = _freeze(plan)
        phase = "complete"
        emit("spatial_canonical_core_completed",
             interval_count=len(partition),
             requested_power_count=len(requested_powers),
             max_power=moment_preflight["max_power"],
             evidence_json_bytes=work.evidence_json_bytes,
             work=plan["work"],
             unavailable=unavailable)
        return frozen
    except Exception as exc:
        work_snap = None
        snap_err = None
        if work is not None:
            try:
                work_snap = work.snapshot()
            except Exception as s_exc:
                snap_err = repr(s_exc)
        failure = {
            "phase": phase,
            "current_field": current_field,
            "current_mode": current_mode,
            "current_source": current_source,
            "current_interval": current_interval,
            "completed_fields": list(completed_fields),
            "completed_pairings": list(completed_pairings),
            "exception": type(exc).__name__,
            "message": str(exc),
            "traceback": traceback.format_exc(),
            "work": work_snap,
            "snapshot_error": snap_err,
            "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
            "partial_plan_returned": False,
        }
        if isinstance(exc, SpatialCanonicalCoreLimitError):
            failure["resource"] = {
                "name": exc.resource,
                "required": exc.required,
                "available": exc.available,
            }
        elif isinstance(exc, UnsupportedMomentPowerError):
            failure["unsupported_powers"] = list(exc.powers)
        try:
            emit("spatial_canonical_core_failure", failure_result=failure)
        except Exception:
            pass  # Preserve original failure if callback raises.
        raise
