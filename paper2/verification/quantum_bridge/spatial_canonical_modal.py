"""Bounded exact modal preparation for the ten canonical York-source pairings.

project_canonical_sources(catalog, *, budget, caps, progress=None) consumes an
immutable accepted spatial_canonical_sources catalog and projects all ten
ordered vector sources b1(Q, e_alpha) (E0..E4, B0..B4, beta=1) plus the two
exact scalar profiles required by the exterior integration contract:
  - divergence: div(b_alpha)(x) = (sum_i partial_i P_{alpha,i} - 2*beta*x_i P_{alpha,i}) e^(-beta r^2)
  - radial_dot: X_alpha(x) = sum_i x_i b_{alpha,i}(x) = r * b_{alpha,r}(x)

All modal profiles use the unnormalized real Condon--Shortley solid harmonics
H_lm(x) = r^ell H_lm(n) from solid_harmonic_reference, with exact rational
angular norms h_lm = norm_over_4pi satisfying
    integral_{S^2} H_lm(n) H_{l'm'}(n) dOmega = 4*pi*h_lm*delta_{ll'}*delta_{mm'}.
Each modal profile P_lm(s) (s = r^2) multiplies H_lm(x) exp(-beta*r^2),
preserving all factors of r. Component harmonics (b_{alpha,i}) and scalar
solid-harmonic bands (div b_alpha, X_alpha) are tracked and bounded separately.

No fixture target, held-out energy, numeric fitting, truncation, floating-point
arithmetic, live W1 capture, Green solve, or quadrature is performed here.
g_York, g_total, kappa, Ec, gram_square_energy, u4, independent_H6, and
four_graviton_amplitude remain unavailable.
"""

from collections.abc import Mapping
from fractions import Fraction as F
from types import MappingProxyType
import traceback

from solid_harmonic_reference import (
    AngularSupportError,
    MAX_DEGREE,
    MAX_ELL,
    fischer_project,
    solid_harmonic,
)


LABELS = tuple("E" + str(i) for i in range(5)) + tuple("B" + str(i) for i in range(5))
HARD_MODAL_LIMITS = MappingProxyType({
    "max_exact_operations": 500_000_000,
    "max_stored_terms": 10_000_000,
    "max_terms_per_poly": 100_000,
    "max_degree": MAX_DEGREE,
    "max_coefficient_bits": 16384,
    "max_component_ell": MAX_ELL,
    "max_scalar_ell": MAX_ELL,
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
_CATALOG_UNAVAILABLE_KEYS = ("g_York", "g_total", "kappa", "Ec", "gram_square_energy")


class SpatialCanonicalModalLimitError(RuntimeError):
    """A declared local or shared resource cap rejected further modal work."""
    bounded_resource_failure = True

    def __init__(self, resource, required, available):
        self.resource, self.required, self.available = resource, required, available
        super().__init__(f"Spatial canonical modal {resource}: requires {required}, available {available}")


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
    raise TypeError("Unsupported modal-plan value type: " + type(value).__name__)


def _entries_to_json(mapping, *, nested_entries=False):
    if not isinstance(mapping, Mapping):
        raise TypeError("Modal entry-list field must be a mapping: " + type(mapping).__name__)
    return [
        {
            "key": modal_to_json(key),
            "value": _entries_to_json(item, nested_entries=False) if nested_entries else modal_to_json(item),
        }
        for key, item in mapping.items()
    ]


def modal_to_json(value):
    """Lossless exact-data serialization for modal plans; forbids floats.

    Schema-aware modal serialization contract:
    - 'angular_norms_over_4pi' always serializes as a JSON array of
      {"key": [ell, m], "value": <exact>} entries ([] when empty).
    - 'profiles' always serializes as a JSON array of
      {"key": [ell, m], "value": [{"key": k, "value": <exact>}, ...]} entries
      ([] when empty, and [] for any empty inner radial-power mapping).
    """
    if type(value) is F:
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Mapping):
        if not value or all(type(key) is str for key in value):
            out = {}
            for key, item in value.items():
                if key == "profiles":
                    out[key] = _entries_to_json(item, nested_entries=True)
                elif key == "angular_norms_over_4pi":
                    out[key] = _entries_to_json(item, nested_entries=False)
                else:
                    out[key] = modal_to_json(item)
            return out
        return _entries_to_json(value, nested_entries=False)
    if isinstance(value, (tuple, list)):
        return [modal_to_json(item) for item in value]
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported exact modal metadata type: " + type(value).__name__)


class _ModalWork:
    """Bounded exact polynomial/modal accounting coupled to caller WorkBudget."""

    def __init__(self, budget, caps):
        if not isinstance(caps, Mapping) or set(caps) != set(HARD_MODAL_LIMITS):
            raise ValueError("caps must contain exactly the seven declared modal resource keys")
        for key, maximum in HARD_MODAL_LIMITS.items():
            minimum = 0 if key in ("max_component_ell", "max_scalar_ell") else 1
            if type(caps[key]) is not int or not minimum <= caps[key] <= maximum:
                raise ValueError(f"{key} must be an integer in [{minimum}, {maximum}]")
        for method in ("remaining", "charge", "snapshot"):
            if not callable(getattr(budget, method, None)):
                raise TypeError("budget must expose the public WorkBudget contract")
        for name in ("exact_products", "stored_values"):
            remaining = budget.remaining(name)
            if type(remaining) is not int or remaining < 0:
                raise ValueError("invalid shared remaining budget for " + name)
        self.budget = budget
        self.caps = dict(caps)
        self.operations = 0
        self.storage = 0
        self.fischer_operations = 0
        self.fischer_peak_intermediate_terms = 0
        self.fischer_intermediate_terms_charged = 0
        self.fischer_failure_reserved_ops = 0
        self.fischer_failure_reserved_terms = 0
        self.retained_modal_terms = 0
        self.peak_terms = 0
        self.maximum_degree = 0
        self.maximum_bits = 0
        self.r2_cache = {}
        self.norms = {}

    def available_ops(self):
        return min(self.caps["max_exact_operations"] - self.operations,
                   self.budget.remaining("exact_products"))

    def available_storage(self):
        return min(self.caps["max_stored_terms"] - self.storage,
                   self.budget.remaining("stored_values"))

    def ops(self, count):
        if type(count) is not int or count < 0:
            raise ValueError("exact operation count must be a nonnegative integer")
        available = self.available_ops()
        if count > available:
            raise SpatialCanonicalModalLimitError("exact_operations", count, available)
        self.budget.charge("exact_products", count)
        self.operations += count

    def store(self, count):
        if type(count) is not int or count < 0:
            raise ValueError("storage count must be a nonnegative integer")
        available = self.available_storage()
        if count > available:
            raise SpatialCanonicalModalLimitError("stored_terms", count, available)
        self.budget.charge("stored_values", count)
        self.storage += count

    def coefficient(self, value, *, strict_fraction=False):
        if strict_fraction:
            if type(value) is not F:
                raise TypeError("catalog polynomial coefficients must be exact Fraction")
        elif type(value) is not int and type(value) is not F:
            raise TypeError("modal coefficients must be int or Fraction")
        value = F(value)
        bits = max(abs(value.numerator).bit_length(), value.denominator.bit_length())
        if bits > self.caps["max_coefficient_bits"]:
            raise SpatialCanonicalModalLimitError("coefficient_bits", bits, self.caps["max_coefficient_bits"])
        self.maximum_bits = max(self.maximum_bits, bits)
        return value

    def degree(self, value):
        if type(value) is not int or value < 0:
            raise ValueError("polynomial degree must be a nonnegative integer")
        if value > self.caps["max_degree"]:
            raise SpatialCanonicalModalLimitError("degree", value, self.caps["max_degree"])
        self.maximum_degree = max(self.maximum_degree, value)

    def put(self, out, powers, value):
        self.degree(sum(powers))
        value = self.coefficient(out.get(powers, F(0)) + value)
        if value:
            if powers not in out:
                if len(out) >= self.caps["max_terms_per_poly"]:
                    raise SpatialCanonicalModalLimitError("terms_per_poly", len(out) + 1, self.caps["max_terms_per_poly"])
                self.store(1)
            out[powers] = value
            self.peak_terms = max(self.peak_terms, len(out))
        else:
            out.pop(powers, None)

    def copy_catalog_poly(self, poly, label):
        if not isinstance(poly, Mapping):
            raise TypeError(label + " must be a sparse polynomial mapping")
        if len(poly) > self.caps["max_terms_per_poly"]:
            raise SpatialCanonicalModalLimitError("input_terms_per_poly", len(poly), self.caps["max_terms_per_poly"])
        self.ops(2 * len(poly))
        out = {}
        for powers, coeff in poly.items():
            if type(powers) is not tuple or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                raise ValueError(label + " powers must be triples of nonnegative integers")
            c = self.coefficient(coeff, strict_fraction=True)
            if not c:
                raise ValueError(label + " must not contain explicit zero coefficients")
            self.put(out, powers, c)
        return MappingProxyType(out)

    def add(self, left, right, factor=F(1)):
        factor = self.coefficient(factor)
        self.ops(len(left) + 2 * len(right))
        out = {}
        for powers, value in left.items():
            self.put(out, powers, value)
        for powers, value in right.items():
            self.put(out, powers, self.coefficient(factor * value))
        return MappingProxyType(out)

    def shift(self, poly, axis):
        if poly:
            self.degree(max(map(sum, poly)) + 1)
        self.ops(len(poly))
        out = {}
        for powers, value in poly.items():
            raised = list(powers)
            raised[axis] += 1
            self.put(out, tuple(raised), value)
        return MappingProxyType(out)

    def derivative(self, poly, axis):
        self.ops(2 * len(poly))
        out = {}
        for powers, value in poly.items():
            if powers[axis]:
                lowered = list(powers)
                lowered[axis] -= 1
                self.put(out, tuple(lowered), self.coefficient(powers[axis] * value))
        return MappingProxyType(out)

    def pg(self, poly, axis, rate):
        # Derivative of P(x) * exp(-rate * r^2 / 2), where rate = 2 * beta.
        rate = self.coefficient(rate)
        if poly and rate:
            self.degree(max(map(sum, poly)) + 1)
        self.ops(4 * len(poly))
        out = {}
        for powers, value in poly.items():
            if powers[axis]:
                lowered = list(powers)
                lowered[axis] -= 1
                self.put(out, tuple(lowered), self.coefficient(powers[axis] * value))
            if rate:
                raised = list(powers)
                raised[axis] += 1
                self.put(out, tuple(raised), self.coefficient(-rate * value))
        return MappingProxyType(out)

    def multiply(self, left, right):
        if left and right:
            self.degree(max(map(sum, left)) + max(map(sum, right)))
        pairs = len(left) * len(right)
        self.ops(2 * pairs)
        out = {}
        for p, a in left.items():
            for q, b in right.items():
                powers = (p[0] + q[0], p[1] + q[1], p[2] + q[2])
                self.put(out, powers, self.coefficient(a * b))
        return MappingProxyType(out)

    def r2_power(self, k):
        if type(k) is not int or k < 0:
            raise ValueError("radial trace power k must be a nonnegative integer")
        self.degree(2 * k)
        if k not in self.r2_cache:
            if k == 0:
                self.store(1)
                self.r2_cache[0] = MappingProxyType({(0, 0, 0): F(1)})
            elif k == 1:
                self.store(3)
                self.r2_cache[1] = MappingProxyType({
                    (2, 0, 0): F(1),
                    (0, 2, 0): F(1),
                    (0, 0, 2): F(1),
                })
            else:
                prev = self.r2_power(k - 1)
                unit = self.r2_power(1)
                self.r2_cache[k] = self.multiply(prev, unit)
        return self.r2_cache[k]

    def harmonic_and_norm(self, ell, m):
        harmonic = solid_harmonic(ell, m)
        if harmonic.ell != ell or harmonic.m != m:
            raise ValueError("solid_harmonic returned mismatched (ell, m)")
        norm = self.coefficient(harmonic.norm_over_4pi, strict_fraction=True)
        if norm <= 0:
            raise ValueError("solid_harmonic norm_over_4pi must be strictly positive")
        mode = (ell, m)
        if mode not in self.norms:
            self.store(1)
            self.norms[mode] = norm
        elif self.norms[mode] != norm:
            raise ValueError("inconsistent angular norm_over_4pi for mode " + str(mode))
        return harmonic

    def project_exact(self, poly, ell_max):
        """Project poly into H_lm(x) * r^(2k) with full WorkBudget & cap accounting."""
        if not poly:
            return MappingProxyType({}), 0
        source_degree = max(map(sum, poly))
        self.degree(source_degree)
        avail_ops = self.available_ops()
        if avail_ops < 1:
            raise SpatialCanonicalModalLimitError("exact_operations", 1, avail_ops)
        avail_store = self.available_storage()
        proj_max_terms = min(self.caps["max_terms_per_poly"], avail_store)
        if proj_max_terms < len(poly) or proj_max_terms < 1:
            required = max(1, len(poly))
            resource = "terms_per_poly" if self.caps["max_terms_per_poly"] < required else "stored_terms"
            raise SpatialCanonicalModalLimitError(resource, required, avail_store if resource == "stored_terms" else self.caps["max_terms_per_poly"])
        try:
            coefficients, stats = fischer_project(
                poly,
                ell_max,
                max_products=avail_ops,
                max_terms=proj_max_terms,
                max_degree=self.caps["max_degree"],
            )
        except AngularSupportError as exc:
            # Mathematical missing-support rejection: charge actual work spent and re-raise.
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
                # Frozen fischer_project omits failure statistics on resource ValueError.
                # Debit BOTH declared ceilings (avail_ops, proj_max_terms) as conservative
                # budget reservations -- not observed counts or a certified heap bound.
                if avail_ops > 0:
                    self.ops(avail_ops)
                    self.fischer_operations += avail_ops
                    self.fischer_failure_reserved_ops += avail_ops
                if proj_max_terms > 0:
                    self.store(proj_max_terms)
                    self.fischer_intermediate_terms_charged += proj_max_terms
                    self.fischer_failure_reserved_terms += proj_max_terms
                if "exceeds max_products" in message:
                    raise SpatialCanonicalModalLimitError("exact_operations", avail_ops + 1, avail_ops) from exc
                limit_name = ("terms_per_poly"
                              if self.caps["max_terms_per_poly"] <= avail_store
                              else "stored_terms")
                raise SpatialCanonicalModalLimitError(limit_name, proj_max_terms + 1, proj_max_terms) from exc
            if "exceeds max_degree" in message:
                raise SpatialCanonicalModalLimitError("degree", source_degree, self.caps["max_degree"]) from exc
            raise

        fischer_work = stats.get("work", {})
        spent_ops = fischer_work.get("products_and_scatters", 0)
        peak_intermediate = fischer_work.get("peak_map_terms", 0)
        if type(spent_ops) is not int or spent_ops < 0 or type(peak_intermediate) is not int or peak_intermediate < 0:
            raise ValueError("fischer_project returned malformed work statistics")
        self.ops(spent_ops)
        self.fischer_operations += spent_ops
        self.store(peak_intermediate)
        self.fischer_intermediate_terms_charged += peak_intermediate
        self.fischer_peak_intermediate_terms = max(self.fischer_peak_intermediate_terms, peak_intermediate)

        # Group retained (ell, m, k) -> coeff into immutable { (ell, m): { k: Fraction } }.
        grouped = {}
        retained = 0
        for key, raw_coeff in coefficients.items():
            if type(key) is not tuple or len(key) != 3:
                raise ValueError("fischer_project key must be (ell, m, k)")
            ell, m, k = key
            if type(ell) is not int or type(m) is not int or type(k) is not int:
                raise ValueError("fischer_project mode indices must be exact integers")
            if ell < 0 or ell > ell_max or abs(m) > ell or k < 0:
                raise ValueError("fischer_project mode outside declared band: " + str(key))
            self.degree(ell + 2 * k)
            coeff = self.coefficient(raw_coeff, strict_fraction=True)
            if not coeff:
                continue
            self.harmonic_and_norm(ell, m)
            self.store(1)
            retained += 1
            mode_poly = grouped.setdefault((ell, m), {})
            if k in mode_poly:
                raise ValueError("duplicate (ell, m, k) entry from fischer_project")
            mode_poly[k] = coeff
        self.retained_modal_terms += retained
        frozen_profiles = MappingProxyType({
            mode: MappingProxyType(dict(sorted(s_poly.items())))
            for mode, s_poly in sorted(grouped.items())
        })
        return frozen_profiles, retained

    def reconstruct_from_profiles(self, profiles):
        """Independent exact Cartesian reconstruction sum_{l,m,k} c_{lmk} r^(2k) H_lm(x)."""
        rebuilt = MappingProxyType({})
        for (ell, m), s_poly in profiles.items():
            harmonic = self.harmonic_and_norm(ell, m)
            self.ops(len(harmonic.polynomial))
            for p, c in harmonic.polynomial.items():
                if type(p) is not tuple or len(p) != 3 or any(type(x) is not int or x < 0 for x in p):
                    raise ValueError("solid_harmonic polynomial has malformed powers")
                self.coefficient(c, strict_fraction=True)
            for k, coeff in s_poly.items():
                r2k = self.r2_power(k)
                term = self.multiply(r2k, harmonic.polynomial)
                rebuilt = self.add(rebuilt, term, coeff)
        return rebuilt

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
            "retained_modal_terms": self.retained_modal_terms,
            "maximum_terms_per_poly": self.peak_terms,
            "maximum_degree": self.maximum_degree,
            "maximum_coefficient_bits": self.maximum_bits,
            "fischer_internal_bits_unchecked": True,
            "r2_cache_entries": len(self.r2_cache),
            "angular_norm_entries": len(self.norms),
            "caps": dict(self.caps),
            "shared": self.budget.snapshot(),
            "cap_adequacy_measured": False,
            "green_solves": 0,
            "field_evaluations": 0,
            "numerical_quadratures": 0,
            "geometry_rebuilds": 0,
            "fixture_targets_used": False,
        }


def _validate_catalog(catalog):
    if not isinstance(catalog, Mapping):
        raise TypeError("catalog must be an immutable mapping from prepare_spatial_canonical")
    if catalog.get("passed") is not True:
        raise ValueError("catalog must report passed=True")
    if catalog.get("labels") != LABELS:
        raise ValueError("catalog labels must match ordered E0..E4, B0..B4")
    records = catalog.get("records")
    if not isinstance(records, Mapping) or records.get("passed") is not True:
        raise ValueError("catalog records must report passed=True")
    provenance = catalog.get("provenance")
    if not isinstance(provenance, Mapping) or provenance.get("production_targets_used") is not False:
        raise ValueError("catalog provenance must certify production_targets_used=False")
    unavailable = catalog.get("unavailable")
    if not isinstance(unavailable, Mapping):
        raise ValueError("catalog must declare unavailable integration outputs")
    for key in _CATALOG_UNAVAILABLE_KEYS:
        entry = unavailable.get(key)
        if not isinstance(entry, Mapping) or entry.get("available") is not False or entry.get("value") is not None:
            raise ValueError("catalog integration output must remain unavailable: " + key)
    betas = catalog.get("gaussian_betas")
    if not isinstance(betas, Mapping) or "b1" not in betas:
        raise ValueError("catalog must declare gaussian_betas['b1']")
    beta = betas["b1"]
    if type(beta) is not F or beta != F(1):
        raise ValueError("catalog gaussian_betas['b1'] must be exact Fraction(1)")
    b1 = catalog.get("b1")
    if not isinstance(b1, (tuple, list)) or len(b1) != 10:
        raise ValueError("catalog['b1'] must supply all ten ordered vector sources")
    for idx, vector in enumerate(b1):
        if not isinstance(vector, (tuple, list)) or len(vector) != 3:
            raise ValueError(f"catalog['b1'][{idx}] must contain three Cartesian vector components")
    return beta, b1


def _profile_summary(poly, profiles, beta, kind, extra=None):
    modes = tuple(profiles.keys())
    exact_zero = not profiles
    max_ell = max((ell for ell, _ in modes), default=None)
    max_s_degree = max((max(s_poly) for s_poly in profiles.values()), default=None)
    max_r_power = max((ell + 2 * k for (ell, _), s_poly in profiles.items() for k in s_poly), default=None)
    min_r_power = min((ell + 2 * k for (ell, _), s_poly in profiles.items() for k in s_poly), default=None)
    entry = {
        "kind": kind,
        "beta": beta,
        "exact_zero": exact_zero,
        "cartesian_degree": max(map(sum, poly), default=0),
        "source_terms": len(poly),
        "max_ell": max_ell,
        "max_s_degree": max_s_degree,
        "min_r_power": min_r_power,
        "max_r_power": max_r_power,
        "modes": modes,
        "profiles": profiles,
        "reconstruction_exact": True,
        "remainder_terms": 0,
    }
    if extra:
        entry.update(extra)
    return entry


def project_canonical_sources(catalog, *, budget, caps, progress=None):
    """Project all ten canonical York sources into exact immutable H-mode profiles.

    Consumes an immutable accepted catalog from prepare_spatial_canonical.
    Produces exact modal profiles for all ten ordered columns (E0..E4, B0..B4):
      - 3 Cartesian vector components b_{alpha,i} (for core V/chi and exterior V)
      - 1 scalar divergence div(b_alpha) (for exterior chi volume integral)
      - 1 scalar radial dot X_alpha = x . b_alpha = r * b_{alpha,r} (for exterior R boundary)

    All ten columns and explicit zero entries are retained. Exact Cartesian
    reconstruction is independently checked for every profile.
    """
    if progress is not None and not callable(progress):
        raise TypeError("progress must be callable")

    work = None
    phase = "validation"
    current_source = None
    current_kind = None
    checks = []
    completed_sources = []

    def emit(stage, **payload):
        if progress is not None:
            progress({"stage": stage, **modal_to_json(payload)})

    def record_check(name, passed, **details):
        row = {"name": name, "passed": bool(passed), "acceptance_required": True, **details}
        checks.append(row)
        if not passed:
            raise ValueError("Spatial canonical modal check failed: " + name)

    try:
        work = _ModalWork(budget, caps)
        beta, raw_b1 = _validate_catalog(catalog)
        rate = work.coefficient(2 * beta)
        # Validate and copy all ten exact vector sources before projection allocations.
        copied_b1 = tuple(
            tuple(work.copy_catalog_poly(raw_b1[a][i], f"b1[{LABELS[a]}][{i}]") for i in range(3))
            for a in range(10)
        )
        record_check("catalog contract and beta=1 validated", True, beta=beta, source_count=10)
        emit("spatial_canonical_modal_validated", checks=checks, work=work.snapshot())

        phase = "modal_projection"
        source_entries = []
        component_modes = set()
        divergence_modes = set()
        radial_dot_modes = set()
        nonzero_indices = []
        zero_indices = []

        for a in range(10):
            label = LABELS[a]
            current_source = label
            vec = copied_b1[a]

            # 1. Project all 3 Cartesian vector components under max_component_ell.
            comp_entries = []
            for axis in range(3):
                current_kind = f"component_{axis}"
                poly = vec[axis]
                profiles, _ = work.project_exact(poly, work.caps["max_component_ell"])
                rebuilt = work.reconstruct_from_profiles(profiles)
                record_check(
                    f"{label} component {axis} exact reconstruction",
                    rebuilt == poly,
                    source_terms=len(poly),
                    mode_count=len(profiles),
                )
                component_modes.update(profiles.keys())
                comp_entries.append(_profile_summary(
                    poly, profiles, beta, "cartesian_vector_component",
                    extra={
                        "axis": axis,
                        "representation": "b_{alpha,i}(x) = exp(-beta*r^2) sum_{L,M} H_{LM}(x) P_{alpha,i,L,M}(r^2)",
                    },
                ))

            # 2. Construct exact radial dot X_alpha = sum_i x_i b_{alpha,i} and exact divergence.
            current_kind = "scalar_assembly"
            radial_dot_poly = MappingProxyType({})
            plain_div_poly = MappingProxyType({})
            direct_pg_div = MappingProxyType({})
            for axis in range(3):
                radial_dot_poly = work.add(radial_dot_poly, work.shift(vec[axis], axis))
                plain_div_poly = work.add(plain_div_poly, work.derivative(vec[axis], axis))
                direct_pg_div = work.add(direct_pg_div, work.pg(vec[axis], axis, rate))
            div_poly = work.add(plain_div_poly, radial_dot_poly, work.coefficient(-rate))
            record_check(f"{label} divergence pg vs plain-div minus 2*beta*X identity", div_poly == direct_pg_div)

            # 3. Project scalar radial_dot under max_scalar_ell and reconstruct independently.
            current_kind = "radial_dot"
            rd_profiles, _ = work.project_exact(radial_dot_poly, work.caps["max_scalar_ell"])
            rd_rebuilt = work.reconstruct_from_profiles(rd_profiles)
            record_check(
                f"{label} radial_dot exact reconstruction",
                rd_rebuilt == radial_dot_poly,
                source_terms=len(radial_dot_poly),
                mode_count=len(rd_profiles),
            )
            radial_dot_modes.update(rd_profiles.keys())
            rd_entry = _profile_summary(
                radial_dot_poly, rd_profiles, beta, "scalar_radial_dot",
                extra={
                    "formula": "X_alpha(x) = sum_i x_i b_{alpha,i}(x) = r * b_{alpha,r}(x)",
                    "sphere_boundary_relation": (
                        "b_{alpha,r}(R*n) = (1/R) X_alpha(R*n) = exp(-beta*R^2) sum_{q,m} R^(q-1) H_qm(n) P_{X,alpha,q,m}(R^2); "
                        "(R^2/2) int_{S^2} b_r chi dOmega = 8*pi * (1/4) exp(-beta*R^2) sum_{q,m} h_qm R^(2q+1) P_{X,alpha,q,m}(R^2) G_{chi,qm}(R,right)"
                    ),
                },
            )

            # 4. Project scalar divergence under max_scalar_ell and reconstruct independently.
            current_kind = "divergence"
            div_profiles, _ = work.project_exact(div_poly, work.caps["max_scalar_ell"])
            div_rebuilt = work.reconstruct_from_profiles(div_profiles)
            record_check(
                f"{label} divergence exact reconstruction",
                div_rebuilt == div_poly,
                source_terms=len(div_poly),
                mode_count=len(div_profiles),
            )
            divergence_modes.update(div_profiles.keys())
            div_entry = _profile_summary(
                div_poly, div_profiles, beta, "scalar_divergence",
                extra={
                    "formula": "div(b_alpha)(x) = (sum_i partial_i P_{alpha,i}(x) - 2*beta*x_i P_{alpha,i}(x)) * exp(-beta*r^2)",
                },
            )

            exact_zero_source = all(entry["exact_zero"] for entry in comp_entries)
            if exact_zero_source:
                record_check(f"{label} exact zero implies zero divergence and radial_dot",
                             div_entry["exact_zero"] and rd_entry["exact_zero"])
                zero_indices.append(a)
            else:
                nonzero_indices.append(a)

            comp_ells = [e["max_ell"] for e in comp_entries if e["max_ell"] is not None]
            scalar_ells = [e["max_ell"] for e in (div_entry, rd_entry) if e["max_ell"] is not None]
            support_summary = {
                "component_max_cartesian_degree": max(e["cartesian_degree"] for e in comp_entries),
                "component_max_ell": max(comp_ells, default=None),
                "divergence_cartesian_degree": div_entry["cartesian_degree"],
                "divergence_max_ell": div_entry["max_ell"],
                "radial_dot_cartesian_degree": rd_entry["cartesian_degree"],
                "radial_dot_max_ell": rd_entry["max_ell"],
                "scalar_max_ell": max(scalar_ells, default=None),
            }
            source_record = {
                "label": label,
                "index": a,
                "beta": beta,
                "exact_zero": exact_zero_source,
                "components": tuple(comp_entries),
                "divergence": div_entry,
                "radial_dot": rd_entry,
                "support_summary": support_summary,
            }
            source_entries.append(source_record)
            completed_item = {
                "label": label,
                "index": a,
                "exact_zero": exact_zero_source,
                "support_summary": support_summary,
            }
            completed_sources.append(completed_item)
            emit("spatial_canonical_modal_source_projected",
                 source=completed_item, completed=a + 1, total=10, work=work.snapshot())

        phase = "finalization"
        current_source = None
        current_kind = None
        all_modes = tuple(sorted(component_modes | divergence_modes | radial_dot_modes))
        record_check("angular norm table covers all supported modes", set(all_modes).issubset(set(work.norms)))
        work.store(len(all_modes))
        angular_norms = MappingProxyType({mode: work.norms[mode] for mode in all_modes})

        comp_all_ells = [s["support_summary"]["component_max_ell"] for s in source_entries
                         if s["support_summary"]["component_max_ell"] is not None]
        div_all_ells = [s["support_summary"]["divergence_max_ell"] for s in source_entries
                        if s["support_summary"]["divergence_max_ell"] is not None]
        rd_all_ells = [s["support_summary"]["radial_dot_max_ell"] for s in source_entries
                       if s["support_summary"]["radial_dot_max_ell"] is not None]
        scalar_all_ells = [s["support_summary"]["scalar_max_ell"] for s in source_entries
                           if s["support_summary"]["scalar_max_ell"] is not None]

        support = {
            "declared_max_component_ell": work.caps["max_component_ell"],
            "declared_max_scalar_ell": work.caps["max_scalar_ell"],
            "declared_max_degree": work.caps["max_degree"],
            "measured_component_max_cartesian_degree": max(s["support_summary"]["component_max_cartesian_degree"] for s in source_entries),
            "measured_component_max_ell": max(comp_all_ells, default=None),
            "measured_divergence_max_cartesian_degree": max(s["support_summary"]["divergence_cartesian_degree"] for s in source_entries),
            "measured_divergence_max_ell": max(div_all_ells, default=None),
            "measured_radial_dot_max_cartesian_degree": max(s["support_summary"]["radial_dot_cartesian_degree"] for s in source_entries),
            "measured_radial_dot_max_ell": max(rd_all_ells, default=None),
            "measured_scalar_max_ell": max(scalar_all_ells, default=None),
            "component_modes": tuple(sorted(component_modes)),
            "divergence_modes": tuple(sorted(divergence_modes)),
            "radial_dot_modes": tuple(sorted(radial_dot_modes)),
            "all_modes": all_modes,
            "nonzero_source_indices": tuple(nonzero_indices),
            "exact_zero_source_indices": tuple(zero_indices),
        }
        unavailable = {
            name: {
                "available": False,
                "value": None,
                "reason": "requires live W1 core/exterior integration and full canonical assembly",
            }
            for name in _UNAVAILABLE_KEYS
        }
        plan = {
            "schema": "spatial-canonical-modal-plan-v1",
            "passed": True,
            "labels": LABELS,
            "gaussian_beta": beta,
            "gaussian_envelope": "exp(-beta*r^2), beta=1; s=r^2",
            "angular_convention": {
                "basis": "unnormalized real Condon-Shortley solid harmonics H_lm(x) = r^ell H_lm(n)",
                "examples": {"(0,0)": "1", "(1,0)": "z", "(1,1)": "-x", "(1,-1)": "-y"},
                "norm_convention": "integral_{S^2} H_lm(n) H_{l'm'}(n) dOmega = 4*pi*norm_over_4pi*delta_{ll'}*delta_{mm'}",
                "norm_factor_symbol": "h_lm = norm_over_4pi",
                "all_m_retained": True,
                "radial_factors_preserved": True,
            },
            "angular_norms_over_4pi": angular_norms,
            "sources": tuple(source_entries),
            "support": support,
            "consumer_contracts": {
                "core_pairing_over_8pi": (
                    "V term: -h_LM e^(-r^2) P_{b,alpha,i,L,M}(r^2) r^(2L+2) G_{V,iLM}(r^2) "
                    "(equivalently -h_LM e^(-r^2) P_{b,alpha,i,L,M}(r^2) r^(L+2) v_{iLM}(r) with shell coefficient v_{iLM}(r) := r^L G_{V,iLM}(r^2)); "
                    "chi lower/upper channels couple P_{b,alpha,i,ell-/+1,M}(r^2) via "
                    "SourceAlgebra.derivative_channels and h_{ell-/+1,M}"
                ),
                "exterior_pairing_over_8pi": (
                    "Volume: -1*V_modal(b_alpha) + (1/4)*chi_modal(div b_alpha); "
                    "Boundary at r=R: +(1/4)*e^(-R^2) sum_{q,m} h_qm R^(2q+1) P_{X,alpha,q,m}(R^2) G_{chi,qm}(R,right)"
                ),
            },
            "checks": tuple(checks),
            "provenance": {
                "input_kind": "immutable accepted spatial_canonical_sources catalog",
                "fixture_targets_used": False,
                "numeric_fitting_used": False,
                "truncation_used": False,
                "float_values_used": False,
                "actual_fischer_support_measured": True,
                "component_vs_scalar_harmonics_distinguished": True,
                "modal_json_entry_list_fields": ("angular_norms_over_4pi", "profiles"),
            },
            "unavailable": unavailable,
            "work": work.snapshot(),
        }
        frozen = _freeze(plan)
        phase = "complete"
        emit("spatial_canonical_modal_completed",
             support=support, checks_passed=len(checks), work=plan["work"], unavailable=unavailable)
        return frozen
    except Exception as exc:
        failure = {
            "phase": phase,
            "source_label": current_source,
            "profile_kind": current_kind,
            "exception": type(exc).__name__,
            "message": str(exc),
            "traceback": traceback.format_exc(),
            "checks": checks,
            "completed_sources": completed_sources,
            "work": None if work is None else work.snapshot(),
            "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
            "partial_plan_returned": False,
        }
        if isinstance(exc, SpatialCanonicalModalLimitError):
            failure["resource"] = {
                "name": exc.resource,
                "required": exc.required,
                "available": exc.available,
            }
        elif isinstance(exc, AngularSupportError):
            failure["remainder_terms"] = len(exc.remainder)
        try:
            emit("spatial_canonical_modal_failure", failure_result=failure)
        except Exception:
            pass  # Preserve original failure if notification callback raises.
        raise
