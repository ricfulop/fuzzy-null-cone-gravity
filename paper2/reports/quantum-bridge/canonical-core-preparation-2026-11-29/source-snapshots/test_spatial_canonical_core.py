#!/usr/bin/env python3
"""Stdlib-only manufactured synthetic unit tests for spatial_canonical_core.py.

SYNTHETIC-ONLY VERIFICATION:
- Does NOT import or execute any real paper2/verification/* module, catalog,
  constructor, solver, quadrature, or saved production data.
- Injects a faithful stdlib-only solid_harmonic_reference stub into sys.modules
  and constructs faithful stubs for RadialGrid, OriginSeries, ExteriorSource,
  ScalarModes, ScalarSourceSpec, ScalarField, YorkField, WorkBudget, and
  ConstantHarmonicProvider anchored to frozen Git 86b649c signatures/semantics.
"""

from collections.abc import Mapping
from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
import json
from math import factorial, fsum, inf, isfinite, nextafter
from pathlib import Path
import sys
from types import MappingProxyType, ModuleType
import unittest
from unittest import mock


# --- Faithful stdlib-only solid_harmonic_reference stub (no real project import) ---

STUB_MAX_ELL = 16
STUB_MAX_DEGREE = 32


class StubAngularSupportError(ValueError):
    def __init__(self, remainder, statistics):
        super().__init__("Nonzero exact Fischer remainder outside declared ell_max; terms=" + str(len(remainder)))
        self.remainder = MappingProxyType(dict(remainder))
        self.statistics = statistics


@dataclass(frozen=True)
class StubSolidHarmonic:
    ell: int
    m: int
    polynomial: Mapping
    norm_over_4pi: F


def _odd_df(n):
    acc = 1
    for v in range(n, 0, -2):
        acc *= v
    return acc


@lru_cache(maxsize=4096)
def _sphere_avg(powers):
    if any(p % 2 for p in powers):
        return F(0)
    return F(
        _odd_df(powers[0] - 1) * _odd_df(powers[1] - 1) * _odd_df(powers[2] - 1),
        _odd_df(sum(powers) + 1),
    )


def _acc(out, key, val):
    nv = out.get(key, F(0)) + val
    if nv:
        out[key] = nv
    else:
        out.pop(key, None)


def _add(a, b, factor=F(1), work=None):
    res = dict(a)
    for k, v in b.items():
        if work is not None:
            work.charge(1)
        _acc(res, k, factor * v)
        if work is not None:
            work.check(res)
    return res


def _mul(a, b, work=None):
    if work is not None:
        work.charge(len(a) * len(b))
    res = {}
    for p, c in a.items():
        for q, d in b.items():
            _acc(res, (p[0] + q[0], p[1] + q[1], p[2] + q[2]), c * d)
            if work is not None:
                work.check(res)
    return res


def _shift(poly, axis, factor=F(1)):
    out = {}
    for p, c in poly.items():
        r = list(p)
        r[axis] += 1
        nv = factor * c
        if nv:
            out[tuple(r)] = nv
    return out


@lru_cache(maxsize=33)
def _r2(k):
    num = factorial(k)
    return MappingProxyType({
        (2 * a, 2 * b, 2 * (k - a - b)): F(num, factorial(a) * factorial(b) * factorial(k - a - b))
        for a in range(k + 1) for b in range(k - a + 1)
    })


@lru_cache(maxsize=512)
def _complex_solid(ell, m):
    if ell == m == 0:
        return MappingProxyType({(0, 0, 0): F(1)}), MappingProxyType({})
    if ell == m:
        re, im = _complex_solid(m - 1, m - 1)
        fac = -(2 * m - 1)
        return (MappingProxyType(_add(_shift(re, 0, fac), _shift(im, 1, -fac))),
                MappingProxyType(_add(_shift(im, 0, fac), _shift(re, 1, fac))))
    if ell == m + 1:
        re, im = _complex_solid(m, m)
        return MappingProxyType(_shift(re, 2, 2 * m + 1)), MappingProxyType(_shift(im, 2, 2 * m + 1))
    first, second = _complex_solid(ell - 1, m), _complex_solid(ell - 2, m)
    out = []
    for a, b in zip(first, second):
        num = _add(_shift(a, 2, 2 * ell - 1), _mul(_r2(1), b), -(ell + m - 1))
        out.append(MappingProxyType({p: c / F(ell - m) for p, c in num.items()}))
    return out[0], out[1]


@lru_cache(maxsize=512)
def _stub_solid_harmonic(ell, m):
    if type(ell) is not int or not 0 <= ell <= STUB_MAX_ELL or type(m) is not int or abs(m) > ell:
        raise ValueError("invalid mode")
    re, im = _complex_solid(ell, abs(m))
    h = F(1, 2 * ell + 1) if m == 0 else F(factorial(ell + abs(m)), 2 * (2 * ell + 1) * factorial(ell - abs(m)))
    return StubSolidHarmonic(ell, m, im if m < 0 else re, h)


class _StubExactWork:
    def __init__(self, max_products, max_terms):
        self.cap = max_products
        self.term_cap = max_terms
        self.total = 0
        self.peak_terms = 0

    def charge(self, count=1):
        if self.total + count > self.cap:
            raise ValueError("Exact harmonic algebra exceeds max_products")
        self.total += count

    def check(self, mapping):
        self.peak_terms = max(self.peak_terms, len(mapping))
        if len(mapping) > self.term_cap:
            raise ValueError("Exact harmonic algebra exceeds max_terms")

    def stats(self):
        return {"products_and_scatters": self.total, "peak_map_terms": self.peak_terms,
                "max_products": self.cap, "max_terms": self.term_cap}


def _stub_fischer_project(poly, ell_max, *, max_products=5_000_000, max_terms=100_000, max_degree=STUB_MAX_DEGREE):
    if len(poly) > max_terms:
        raise ValueError("Polynomial exceeds max_terms")
    work = _StubExactWork(max_products, max_terms)
    hom = {}
    for p, c in poly.items():
        if sum(p) > max_degree:
            raise ValueError("Polynomial exceeds max_degree")
        if c:
            hom.setdefault(sum(p), {})[p] = F(c)
    coeffs, rebuilt = {}, {}
    for deg, src in sorted(hom.items()):
        for ell in range(deg % 2, min(deg, ell_max) + 1, 2):
            k = (deg - ell) // 2
            for m in range(-ell, ell + 1):
                h = _stub_solid_harmonic(ell, m)
                work.charge(len(src) * len(h.polynomial))
                proj = F(0)
                for p, c in src.items():
                    for q, d in h.polynomial.items():
                        proj += c * d * _sphere_avg((p[0] + q[0], p[1] + q[1], p[2] + q[2]))
                proj /= h.norm_over_4pi
                if proj:
                    coeffs[(ell, m, k)] = proj
                    term = _mul(_r2(k), h.polynomial, work)
                    rebuilt = _add(rebuilt, term, proj, work)
                    work.check(coeffs)
    rem = _add(poly, rebuilt, F(-1), work)
    stats = {"ell_max": ell_max, "work": work.stats()}
    if rem:
        raise StubAngularSupportError(rem, stats)
    return MappingProxyType(coeffs), stats


_stub_mod = ModuleType("solid_harmonic_reference")
_stub_mod.AngularSupportError = StubAngularSupportError
_stub_mod.MAX_ELL = STUB_MAX_ELL
_stub_mod.MAX_DEGREE = STUB_MAX_DEGREE
_stub_mod.solid_harmonic = _stub_solid_harmonic
_stub_mod.fischer_project = _stub_fischer_project
sys.modules["solid_harmonic_reference"] = _stub_mod


# --- Faithful stdlib-only audited exterior-only provider stubs anchored to frozen Git 86b649c ---

class _StubLeafProviderBase:
    """Shared interior constant-harmonic stub matching frozen _ResidualProvider/_Provider."""
    _KIND = "unset"

    def __init__(self, radius, shifts, *, radius_exact=None, error_bounds=None,
                 break_R_left=False, break_R_deriv=False, break_midpoint=False, kind_override=None):
        self.radius = float(radius)
        self.radius_exact = F.from_float(self.radius) if radius_exact is None else radius_exact
        self._shifts = {k: float(v) for k, v in shifts.items()}
        self.mode_keys = tuple(sorted(self._shifts))
        self._errors = error_bounds or {k: 1e-18 for k in self.mode_keys}
        self._break_R_left = break_R_left
        self._break_R_deriv = break_R_deriv
        self._break_midpoint = break_midpoint
        self._kind_override = kind_override
        self.call_count = 0

    def origin_shift(self, ell, m, alpha):
        self.call_count += 1
        return float(alpha) * self._shifts[(ell, m)]

    def outside_response_regular_jet(self, ell, m, r, alpha, order=3, side=None):
        self.call_count += 1
        if r == self.radius and order and side is None:
            raise ValueError("Response jets at R require an explicit side")
        val = float(alpha) * self._shifts[(ell, m)]
        if self._break_R_left and r == self.radius and side == "left":
            val += 1e-6
        if self._break_midpoint and 0.0 < r < self.radius:
            val += 1e-6
        deriv = 1e-6 if (self._break_R_deriv and r == self.radius and side == "left") else 0.0
        out = [val]
        if order >= 1:
            out.append(deriv)
        for _ in range(2, order + 1):
            out.append(0.0)
        return tuple(out)

    def response_error_bounds(self, ell, m, r, alpha, order=3, side=None):
        self.call_count += 1
        b = self._errors.get((ell, m), 0.0)
        return (b,) + (0.0,) * order

    def provenance(self):
        self.call_count += 1
        return {
            "kind": self._KIND if self._kind_override is None else self._kind_override,
            "radius": self.radius,
            "radius_exact": str(self.radius_exact),
            "mode_keys": [list(m) for m in self.mode_keys],
        }


class StubGaussianExteriorTail(_StubLeafProviderBase):
    _KIND = "PG_Gaussian_exterior_source"


class StubGaussianDivergenceTail(_StubLeafProviderBase):
    _KIND = "derivative_of_PG_response_Gaussian_remainder"


class StubLocalizedExteriorTail(_StubLeafProviderBase):
    _KIND = "computed_localized_exterior_source"


class StubLocalizedDerivativeTail(_StubLeafProviderBase):
    _KIND = "derivative_of_localized_response_remainder"


def _upper_fraction_stub(value):
    val = float(value)
    if F.from_float(val) < value:
        val = nextafter(val, inf)
    return val


class StubSumProviders:
    """Faithful stdlib replica of frozen spherical_york_reference.SumProviders (no leaf-only methods)."""
    def __init__(self, providers, radius=None, *, radius_exact=None):
        self.providers = tuple(providers)
        if radius is None:
            if not self.providers:
                raise ValueError("empty provider sum requires an explicit radius")
            radius = self.providers[0].radius_exact
        self.radius = float(radius)
        if radius_exact is not None:
            self.radius_exact = radius_exact
        else:
            self.radius_exact = F(radius) if isinstance(radius, (int, F)) else F.from_float(self.radius)
        self.mode_keys = tuple(sorted({key for p in self.providers for key in p.mode_keys}))

    def _sum_jet(self, method, ell, m, radius, order, **kwargs):
        terms = [[] for _ in range(order + 1)]
        for provider in self.providers:
            if (ell, m) not in provider.mode_keys:
                continue
            jet = tuple(getattr(provider, method)(ell, m, radius, order=order, **kwargs))
            for i, value in enumerate(jet):
                terms[i].append(float(value))
        return tuple(fsum(values) for values in terms)

    def outside_response_regular_jet(self, ell, m, radius, alpha, order=3, side=None):
        return self._sum_jet("outside_response_regular_jet", ell, m, radius, order, alpha=alpha, side=side)

    def response_error_bounds(self, ell, m, radius, alpha, order=3, side=None):
        errors = [[] for _ in range(order + 1)]
        centers = [[] for _ in range(order + 1)]
        for provider in self.providers:
            if (ell, m) not in provider.mode_keys:
                continue
            bounds = tuple(provider.response_error_bounds(ell, m, radius, alpha, order=order, side=side))
            central = tuple(provider.outside_response_regular_jet(ell, m, radius, alpha, order=order, side=side))
            for i, (bound, value) in enumerate(zip(bounds, central)):
                errors[i].append(F.from_float(float(bound)))
                centers[i].append(float(value))
        result = []
        for bounds, central in zip(errors, centers):
            exact_center_sum = sum((F.from_float(v) for v in central), F(0))
            returned_center = fsum(central)
            rounding = abs(F.from_float(returned_center) - exact_center_sum)
            result.append(_upper_fraction_stub(sum(bounds, F(0)) + rounding))
        return tuple(result)

    def origin_shift(self, ell, m, alpha):
        return fsum(
            float(provider.origin_shift(ell, m, alpha))
            for provider in self.providers
            if (ell, m) in provider.mode_keys
        )

    def provenance(self):
        return {
            "kind": "sum_of_exterior_residuals",
            "radius": self.radius,
            "radius_exact": str(self.radius_exact),
            "response_bounds_include_rounding_of_the_returned_sum": True,
            "providers": [provider.provenance() for provider in self.providers],
        }


_gauss_mod = ModuleType("gaussian_radial_reference")
_gauss_mod.GaussianExteriorTail = StubGaussianExteriorTail
_gauss_mod.GaussianDivergenceTail = StubGaussianDivergenceTail
sys.modules["gaussian_radial_reference"] = _gauss_mod

_loc_mod = ModuleType("localized_exterior_reference")
_loc_mod.LocalizedExteriorTail = StubLocalizedExteriorTail
_loc_mod.LocalizedDerivativeTail = StubLocalizedDerivativeTail
sys.modules["localized_exterior_reference"] = _loc_mod

_york_mod = ModuleType("spherical_york_reference")
_york_mod.SumProviders = StubSumProviders
sys.modules["spherical_york_reference"] = _york_mod

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("spatial_canonical_core", HERE / "spatial_canonical_core.py")
CORE = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(CORE)


# --- Faithful producer stubs anchored to frozen Git 86b649c contracts ---

class FakeWorkBudget:
    """Matches frozen spherical_york_reference.WorkBudget contract."""
    def __init__(self, exact_products=20_000_000, stored_values=5_000_000):
        self.limits = MappingProxyType({
            "fd_unknowns": 1_000_000,
            "point_evaluations": 5_000_000,
            "exact_products": exact_products,
            "stored_values": stored_values,
            "cartesian_calls": 20_000_000,
            "projection_products": 50_000_000,
        })
        self.counts = {k: 0 for k in self.limits}
        self.provider_calls = 0

    def remaining(self, key):
        return self.limits[key] - self.counts[key]

    def charge(self, key, count=1):
        if type(count) is not int or count < 0:
            raise ValueError("work count must be nonnegative int")
        if count > self.remaining(key):
            raise RuntimeError("cumulative spherical work cap exceeded: " + key)
        self.counts[key] += count

    def snapshot(self):
        return {
            "counts": dict(self.counts),
            "limits": dict(self.limits),
            "provider_calls": self.provider_calls,
            "exact_derivative_work_includes_upper_reservations": True,
            "provider_internal_work_not_inferred": True,
        }


@dataclass(frozen=True)
class FakeRadialGrid:
    """Matches frozen spherical_green_reference.RadialGrid contract."""
    radius: float
    intervals: int
    breakpoints: tuple = ()
    h: float = field(init=False)
    radii: tuple = field(init=False)
    breakpoint_indices: tuple = field(init=False)

    def __post_init__(self):
        h = self.radius / self.intervals
        idxs = tuple(sorted(round(bp / h) for bp in self.breakpoints))
        object.__setattr__(self, "h", h)
        object.__setattr__(self, "radii", tuple(i * h for i in range(self.intervals)) + (float(self.radius),))
        object.__setattr__(self, "breakpoint_indices", idxs)
        object.__setattr__(self, "breakpoints", tuple(i * h for i in idxs))


@dataclass(frozen=True)
class FakeOriginSeries:
    radius: float
    coefficients: tuple
    error_bounds: tuple


@dataclass(frozen=True)
class FakeExteriorSource:
    radius: float
    modes: Mapping
    remainder_outer_bounds: Mapping


FakeConstantHarmonicProvider = StubGaussianExteriorTail


class FakeScalarModes:
    """Matches frozen spherical_green_reference.ScalarModes public API."""
    def __init__(self, grid, inverse, values_map, base_a0_map, patch_radii_map):
        self.grid = grid
        self.inverse = inverse
        self._values = MappingProxyType({k: tuple(v) for k, v in values_map.items()})
        self._base_a0 = dict(base_a0_map)
        self._patch_radii = dict(patch_radii_map)

    @property
    def mode_keys(self):
        return tuple(sorted(self._values))

    @property
    def values(self):
        return self._values

    def diagnostics(self):
        rows = [
            {
                "mode": list(mode),
                "origin_radius": self._patch_radii[mode],
                "origin_a0": self._base_a0[mode],
                "origin_source_samples_within_declared_bound": True,
                "origin_patch_max_fd_difference": 0.0,
                "origin_a0_sample_spread": 0.0,
                "core_moment_difference": 0.0,
            }
            for mode in self.mode_keys
        ]
        return {"inverse": self.inverse, "rows": rows}


class FakeScalarSourceSpec:
    def __init__(self, origin_series, exterior, residual_policy, *, residual_provider=None, source_limits=None, provenance=None):
        self.origin_series = MappingProxyType(dict(origin_series))
        self.exterior = exterior
        self.residual_policy = residual_policy
        self.residual_provider = residual_provider
        if source_limits is None:
            self.source_limits = MappingProxyType({})
        elif isinstance(source_limits, Mapping):
            self.source_limits = MappingProxyType({
                k: (MappingProxyType(dict(v)) if isinstance(v, Mapping) else v)
                for k, v in source_limits.items()
            })
        else:
            self.source_limits = source_limits
        self.provenance = MappingProxyType(dict(provenance or {"kind": "synthetic"}))


class FakeScalarField:
    """Faithfully matches frozen spherical_york_reference.ScalarField.__init__ binary64 origin formula."""
    def __init__(self, grid, mode_defs, *, inverse="P", residual_policy="zero", provider=None,
                 source_limits=None, exterior_modes=None, tamper_higher=None, tamper_full_a0=None, bad_diag_nan=False):
        self.grid = grid
        self.inverse = inverse
        self.alpha = 0.125 if inverse == "C" else 1.0
        self.provider = provider
        self.mode_keys = tuple(sorted(mode_defs))

        values_map = {}
        origin_series_map = {}
        base_a0_map = {}
        patch_radii_map = {}
        origin_coeffs = {}
        outer_bounds = {}

        for mode, info in mode_defs.items():
            ell, m = mode
            patch_r = float(info["patch_radius"])
            src_d = tuple(float(d) for d in info["source_origin_d"])
            base_a0 = float(info["base_a0"])
            nodal = tuple(float(v) for v in info["nodal_values"])

            values_map[mode] = nodal
            patch_radii_map[mode] = patch_r
            base_a0_map[mode] = float("nan") if bad_diag_nan else base_a0
            origin_series_map[mode] = FakeOriginSeries(patch_r, src_d, info.get("error_bounds", (0.0, 0.0, 0.0)))
            outer_bounds[mode] = info.get("outer_bound", 0.0)

            # Exact binary64 construction from frozen spherical_york_reference.py:495!
            coeffs = [base_a0] + [
                -self.alpha * d / (2 * (k + 1) * (2 * ell + 2 * k + 3))
                for k, d in enumerate(src_d)
            ]
            if provider is not None and mode in provider.mode_keys:
                coeffs[0] += provider.origin_shift(ell, m, self.alpha)
            if tamper_full_a0 is not None and mode in tamper_full_a0:
                coeffs[0] = tamper_full_a0[mode](coeffs[0])
            if tamper_higher is not None and mode in tamper_higher:
                k_idx, fn = tamper_higher[mode]
                coeffs[k_idx] = fn(coeffs[k_idx])
            origin_coeffs[mode] = tuple(coeffs)

        self.base = FakeScalarModes(grid, inverse, values_map, base_a0_map, patch_radii_map)
        self.spec = FakeScalarSourceSpec(
            origin_series_map,
            FakeExteriorSource(grid.radius, MappingProxyType(dict(exterior_modes or {})), MappingProxyType(outer_bounds)),
            residual_policy,
            residual_provider=provider,
            source_limits=source_limits,
        )
        self.origin_coefficients = MappingProxyType(origin_coeffs)

    def origin_series_data(self):
        return {"coefficients": self.origin_coefficients}


class FakeYorkField:
    def __init__(self, vfields, chi):
        self.vfields = tuple(vfields)
        self.V = self.vfields
        self.chi = chi
        self.grid = chi.grid
        self.source_record = {"kind": "synthetic_york", "h_lmax": 2, "guard_lmax": 3}


def _default_caps(**overrides):
    caps = {
        "max_exact_operations": 5_000_000,
        "max_stored_terms": 500_000,
        "max_modes_per_field": 64,
        "max_intervals": 256,
        "max_terms_per_poly": 10_000,
        "max_radial_degree": 68,
        "max_coefficient_bits": 16384,
        "max_provider_calls": 1000,
        "max_cached_couplings": 512,
        "max_evidence_bytes": 16_777_216,
    }
    caps.update(overrides)
    return caps


def _make_modal_plan(comp_profiles_by_source):
    """Build a valid deeply immutable spatial-canonical-modal-plan-v1 object."""
    norms = {}
    sources = []
    for a in range(10):
        c_defs = comp_profiles_by_source.get(a, ({}, {}, {}))
        comps = []
        for axis in range(3):
            profs = {}
            for mode, s_poly in c_defs[axis].items():
                profs[mode] = MappingProxyType(dict(sorted(s_poly.items())))
                if mode[0] <= STUB_MAX_ELL:
                    norms[mode] = _stub_solid_harmonic(*mode).norm_over_4pi
            fprofs = MappingProxyType(dict(sorted(profs.items())))
            comps.append(MappingProxyType({
                "axis": axis,
                "beta": F(1),
                "exact_zero": len(fprofs) == 0,
                "profiles": fprofs,
                "reconstruction_exact": True,
                "remainder_terms": 0,
            }))
        sources.append(MappingProxyType({
            "label": CORE.LABELS[a],
            "index": a,
            "beta": F(1),
            "exact_zero": all(c["exact_zero"] for c in comps),
            "components": tuple(comps),
        }))
    return MappingProxyType({
        "schema": "spatial-canonical-modal-plan-v1",
        "passed": True,
        "labels": CORE.LABELS,
        "gaussian_beta": F(1),
        "angular_norms_over_4pi": MappingProxyType(dict(sorted(norms.items()))),
        "sources": tuple(sources),
        "provenance": MappingProxyType({
            "fixture_targets_used": False,
            "float_values_used": False,
            "truncation_used": False,
        }),
        "unavailable": MappingProxyType({
            k: MappingProxyType({"available": False, "value": None, "reason": "unavailable"})
            for k in CORE._UNAVAILABLE_KEYS
        }),
    })


def _eval_poly(poly, r):
    return sum((c * (r ** n) for n, c in poly.items()), F(0))


def _assert_deeply_immutable_and_float_free(testcase, value, path="root"):
    if value is None or type(value) in (str, bool, int) or type(value) is F:
        return
    if type(value) is float:
        testcase.fail(f"Forbidden float found at {path}: {value!r}")
    if type(value) is MappingProxyType:
        for k, v in value.items():
            _assert_deeply_immutable_and_float_free(testcase, k, f"{path}.key")
            _assert_deeply_immutable_and_float_free(testcase, v, f"{path}[{k!r}]")
        return
    if type(value) is tuple:
        for idx, item in enumerate(value):
            _assert_deeply_immutable_and_float_free(testcase, item, f"{path}[{idx}]")
        return
    testcase.fail(f"Non-frozen type {type(value).__name__} at {path}")


def _sample_jet_ref(grid, values, r, side):
    """Exact copy of frozen spherical_green_reference._sample_jet (is_source=False) for testing."""
    from bisect import bisect_right
    boundaries = (0, *grid.breakpoint_indices, grid.intervals)
    radii = tuple(grid.radii[i] for i in boundaries)
    seg = bisect_right(radii, r) - 1
    if r in radii[1:] and side != "right":
        seg -= 1
    seg = min(max(seg, 0), len(boundaries) - 2)
    lo, hi = boundaries[seg], boundaries[seg + 1]
    start = min(max(int(r / grid.h) - 1, lo), hi - 3)
    ys = [values[i] for i in range(start, start + 4)]
    t = r / grid.h - start
    v_terms, d_terms = [], []
    for j in range(4):
        other = [k for k in range(4) if k != j]
        denom = 1
        num = 1.0
        for k in other:
            denom *= j - k
            num *= t - k
        deriv = 0.0
        for om in other:
            prod = 1.0
            for k in other:
                if k != om:
                    prod *= t - k
            deriv += prod
        v_terms.append(ys[j] * num / denom)
        d_terms.append(ys[j] * deriv / (denom * grid.h))
    return fsum(v_terms), fsum(d_terms)


class SpatialCanonicalCoreTests(unittest.TestCase):
    def _build_polynomial_york_field(self):
        # Small dyadic grid: R=2, N=16 (h=1/8), origin patch 0.5 (knot 4), interior join 1.25 (knot 10).
        grid = FakeRadialGrid(2.0, 16, (0.5, 1.25))
        rs = grid.radii
        # V0: (0,0) -> G(s) = 3 - 2s => v(r) = 3 - 2r^2, source d0 = 12 => c1 = -12/(2*1*3) = -2.
        V0 = FakeScalarField(grid, {
            (0, 0): {"patch_radius": 0.5, "base_a0": 3.0, "source_origin_d": (12.0,),
                     "nodal_values": tuple(3.0 - 2.0 * r * r for r in rs)},
        })
        # V1: (1,0) -> G(s) = 5 - s => v(r) = 5r - r^3, source d0 = 10 => c1 = -10/(2*1*5) = -1.
        V1 = FakeScalarField(grid, {
            (1, 0): {"patch_radius": 0.5, "base_a0": 5.0, "source_origin_d": (10.0,),
                     "nodal_values": tuple(5.0 * r - r ** 3 for r in rs)},
        })
        # V2: zero mode (0,0).
        V2 = FakeScalarField(grid, {
            (0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                     "nodal_values": tuple(0.0 for _ in rs)},
        })
        # chi: (0,0) G(s)=7-3s (d0=18 => c1=-3) AND (1,0) G(s)=4-s (d0=10 => c1=-1).
        chi = FakeScalarField(grid, {
            (0, 0): {"patch_radius": 0.5, "base_a0": 7.0, "source_origin_d": (18.0,),
                     "nodal_values": tuple(7.0 - 3.0 * r * r for r in rs)},
            (1, 0): {"patch_radius": 0.5, "base_a0": 4.0, "source_origin_d": (10.0,),
                     "nodal_values": tuple(4.0 * r - r ** 3 for r in rs)},
        })
        return grid, FakeYorkField((V0, V1, V2), chi)

    def test_01_hand_computable_polynomial_V_and_chi_exact_integrands_and_channels(self):
        grid, W1 = self._build_polynomial_york_field()
        modal_plan = _make_modal_plan({
            0: ({(0, 0): {0: F(1)}}, {}, {}),                  # E0: (1, 0, 0) -> V0 (0,0) only
            1: ({}, {(1, 0): {0: F(1)}}, {}),                  # E1: (0, z, 0) -> V1 (1,0) only (chi (0,0) y-deriv is H_{1,-1}, orthogonal!)
            2: ({}, {}, {(0, 0): {0: F(1)}}),                  # E2: (0, 0, 1) -> chi (1,0) LOWER channel
            3: ({(1, 1): {0: F(-1)}}, {}, {}),                 # E3: (x, 0, 0) -> chi (0,0) UPPER channel (H_11=-x)
            4: ({}, {}, {(2, 0): {0: F(1)}}),                  # E4: (0, 0, H_20) -> chi (1,0) UPPER channel
            5: ({(3, 0): {0: F(1)}}, {}, {}),                  # B0: unpaired source mode (3,0) -> exact zero integrand
            # B1..B4 (indices 6..9): exact zero sources
        })
        budget = FakeWorkBudget()
        events = []
        core = CORE.prepare_canonical_core(modal_plan, W1, budget=budget, caps=_default_caps(), progress=events.append)

        self.assertTrue(core["passed"])
        self.assertEqual(core["labels"], CORE.LABELS)
        self.assertEqual(len(core["partition"]), 1 + (16 - 4))  # 1 origin patch [0, 1/2] + 12 FD cells!
        self.assertEqual(core["partition"][0]["kind"], "origin_patch")
        self.assertEqual((core["partition"][0]["a"], core["partition"][0]["b"]), (F(0), F(1, 2)))
        self.assertEqual(len(core["pairings"]), 10)

        # Verify hand-computed exact radial polynomials across ALL 13 intervals (origin AND every FD cell)!
        expected_polys = {
            0: {2: F(-3), 4: F(2)},                   # E0: -r^2*(3 - 2r^2)
            1: {4: F(-5, 3), 6: F(1, 3)},             # E1: -(1/3)*r^3*(5r - r^3)
            2: {2: F(-1), 4: F(5, 12)},               # E2: chi(1,0) lower: -r^2 + (5/12)r^4
            3: {4: F(1, 2)},                          # E3: chi(0,0) upper: +(1/2)r^4
            4: {6: F(1, 15)},                         # E4: chi(1,0) upper: +(1/15)r^6
            5: {},                                    # B0: unpaired (3,0) -> exact zero
            6: {}, 7: {}, 8: {}, 9: {},               # B1..B4: exact zero sources retained
        }
        for idx, exp_poly in expected_polys.items():
            p = core["pairings"][idx]
            self.assertEqual(p["label"], CORE.LABELS[idx])
            self.assertEqual(p["exact_zero_integrand"], len(exp_poly) == 0)
            for iv_row in p["intervals"]:
                self.assertEqual(dict(iv_row["radial_polynomial"]), exp_poly, f"mismatch at {p['label']} interval {iv_row['interval_index']}")

        # Check explicit unpaired mode accounting on B0 and zero retention on B1..B4.
        self.assertEqual(core["pairings"][5]["unpaired_source_v_modes"][0], ((3, 0),))
        self.assertFalse(core["pairings"][5]["exact_zero_source"])
        self.assertTrue(core["pairings"][5]["exact_zero_integrand"])
        for idx in range(6, 10):
            self.assertTrue(core["pairings"][idx]["exact_zero_source"])
            self.assertTrue(core["pairings"][idx]["exact_zero_integrand"])

        # Check derivative channel signs explicitly:
        ch = core["derivative_channels_used"]
        self.assertEqual(dict(ch[(1, 0, 2, "lower")]), {(0, 0): F(1)})
        self.assertEqual(dict(ch[(0, 0, 0, "upper")]), {(1, 1): F(-1)})
        self.assertEqual(dict(ch[(1, 0, 2, "upper")]), {(2, 0): F(2, 3)})

        # Check moment preflight (no moments evaluated!).
        mp = core["moment_preflight"]
        self.assertTrue(mp["passed"])
        self.assertFalse(mp["moments_evaluated"])
        self.assertEqual(mp["public_domain"], (0, 68))
        self.assertEqual(mp["requested_powers"], (2, 4, 6))
        self.assertEqual(core["work"]["moments_evaluated_here"], 0)
        self.assertEqual(core["work"]["inverses_solved_here"], 0)

        # Deep immutability, zero floats, float-free JSON serialization, exact evidence byte count, and unavailable outputs.
        _assert_deeply_immutable_and_float_free(self, core)
        compact_bytes = json.dumps(CORE.core_to_json(core), ensure_ascii=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
        self.assertEqual(len(compact_bytes), core["work"]["evidence_json_bytes"])
        self.assertEqual(events[-1]["evidence_json_bytes"], core["work"]["evidence_json_bytes"])
        for key in CORE._UNAVAILABLE_KEYS:
            self.assertIs(core["unavailable"][key]["available"], False)
            self.assertIsNone(core["unavailable"][key]["value"])

        # Independent replay from ONLY stored operands in core + modal_plan (no access to W1)!
        h_exact = core["grid"]["h"]
        iv5 = core["partition"][5]
        st5 = iv5["stencil_start"]
        nodal_v0 = core["captured_fields"]["V0"]["nodal_values"][(0, 0)]
        shift_v0 = core["captured_fields"]["V0"]["provider_shifts"][(0, 0)]
        # Re-derive Lagrange cubic independently at stencil st5 for V0 (0,0):
        replay_v0_fd = {}
        for j in range(4):
            others = [k for k in range(4) if k != j]
            denom = 1
            for k in others:
                denom *= (j - k)
            a1, a2, a3 = (st5 + k for k in others)
            lj = (
                F(-(a1 * a2 * a3), denom),
                F(a1 * a2 + a1 * a3 + a2 * a3, denom) / h_exact,
                F(-(a1 + a2 + a3), denom) / (h_exact ** 2),
                F(1, denom) / (h_exact ** 3),
            )
            yj = nodal_v0[st5 + j]
            for q in range(4):
                replay_v0_fd[q + 2] = replay_v0_fd.get(q + 2, F(0)) - core["angular_norms_over_4pi"][(0, 0)] * yj * lj[q]
        if shift_v0:
            replay_v0_fd[2] = replay_v0_fd.get(2, F(0)) - core["angular_norms_over_4pi"][(0, 0)] * shift_v0
        replay_v0_fd = {k: v for k, v in replay_v0_fd.items() if v}
        self.assertEqual(replay_v0_fd, dict(core["pairings"][0]["intervals"][5]["radial_polynomial"]))

        # Replay E2 chi (1,0) lower channel on origin patch from ONLY core["captured_fields"]["chi"] & derivative_channels_used:
        orig_chi10 = core["captured_fields"]["chi"]["origin_coefficients"][(1, 0)]
        d_10_2 = core["derivative_channels_used"][(1, 0, 2, "lower")][(0, 0)]
        h_00 = core["angular_norms_over_4pi"][(0, 0)]
        replay_e2_orig = {
            2 + 2 * j: -h_00 * d_10_2 / F(4 * 3) * F(3 + 2 * j) * c_j
            for j, c_j in enumerate(orig_chi10) if c_j
        }
        self.assertEqual(replay_e2_orig, dict(core["pairings"][2]["intervals"][0]["radial_polynomial"]))

    def test_02_clamped_stencils_right_side_boundaries_and_piecewise_join(self):
        # Grid R=2, N=16 (h=1/8), breakpoints=(0.5 [knot 4], 1.25 [knot 10]).
        # Piecewise cubic across join r=1.25: left segment [0.5, 1.25] has v_L(r)=1 + r^3,
        # right segment [1.25, 2.0] has v_R(r)=v_L(1.25) - 2*(r - 1.25).
        grid = FakeRadialGrid(2.0, 16, (0.5, 1.25))
        rs = grid.radii
        v_join = 1.0 + 1.25 ** 3
        nodal = tuple(
            (1.0 + r ** 3) if i <= 10 else (v_join - 2.0 * (r - 1.25))
            for i, r in enumerate(rs)
        )
        V0 = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,), "nodal_values": nodal}},
            source_limits={(0, 0): {1.25: (0.0, 1.0)}},
        )
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        W1 = FakeYorkField((V0, zero_f, zero_f), zero_f)
        modal_plan = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})})
        core = CORE.prepare_canonical_core(modal_plan, W1, budget=FakeWorkBudget(), caps=_default_caps())

        # Verify exact clamped stencil start indices across both smooth segments!
        expected_starts = {
            4: 4, 5: 4, 6: 5, 7: 6, 8: 7, 9: 7,          # segment [4, 10]: left-clamped at 4, right-clamped at 7
            10: 10, 11: 10, 12: 11, 13: 12, 14: 13, 15: 13,  # segment [10, 16]: left-clamped at 10, right-clamped at 13
        }
        e0_ivs = core["pairings"][0]["intervals"]
        self.assertEqual(dict(e0_ivs[0]["radial_polynomial"]), {2: F(-1)})  # origin patch: a0=1, c1=0 -> -r^2

        for iv_meta, iv_row in zip(core["partition"][1:], e0_ivs[1:]):
            n = iv_meta["knot_lo"]
            self.assertEqual(iv_meta["stencil_start"], expected_starts[n])
            poly = iv_row["radial_polynomial"]
            if n < 10:
                # Left segment [0.5, 1.25]: exact cubic v_L(r) = 1 + r^3 => -r^2 - r^5!
                self.assertEqual(dict(poly), {2: F(-1), 5: F(-1)})
            else:
                # Right segment [1.25, 2.0]: exact linear v_R(r) = (1 + 125/64 + 5/2) - 2r = 349/64 - 2r
                self.assertEqual(dict(poly), {2: F(-349, 64), 3: F(2)})

        # Cross-check reconstructed nominal integrand value against _sample_jet_ref on BOTH sides of join r=1.25 and at R-!
        # Left of join (cell n=9, interval index 6):
        val_left, _ = _sample_jet_ref(grid, nodal, 1.25, "left")
        self.assertEqual(_eval_poly(e0_ivs[6]["radial_polynomial"], F(5, 4)), -F(5, 4) ** 2 * F.from_float(val_left))
        # Right of join (cell n=10, interval index 7):
        val_right, _ = _sample_jet_ref(grid, nodal, 1.25, "right")
        self.assertEqual(_eval_poly(e0_ivs[7]["radial_polynomial"], F(5, 4)), -F(5, 4) ** 2 * F.from_float(val_right))
        # At R=2.0 left (cell n=15, interval index 12):
        val_R, _ = _sample_jet_ref(grid, nodal, 2.0, "left")
        self.assertEqual(_eval_poly(e0_ivs[12]["radial_polynomial"], F(2)), -F(4) * F.from_float(val_R))
        # Source limit captured losslessly:
        self.assertEqual(core["captured_fields"]["V0"]["source_limits"][(0, 0)][F(5, 4)], (F(0), F(1)))

        # Mixed origin patch (V0 at 0.5, V1 at 1.25) AND interior breakpoint inside origin patch (both at 1.25):
        V1_large = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 1.25, "base_a0": 2.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(2.0 for _ in rs)}},
        )
        W1_mixed = FakeYorkField((V0, V1_large, zero_f), zero_f)
        modal_mixed = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {(0, 0): {0: F(1)}}, {})})
        core_mixed = CORE.prepare_canonical_core(modal_mixed, W1_mixed, budget=FakeWorkBudget(), caps=_default_caps())
        self.assertIsNone(core_mixed["grid"]["common_origin_patch_index"])
        self.assertEqual(core_mixed["partition"][0]["kind"], "origin_patch")
        self.assertEqual(core_mixed["partition"][1]["kind"], "mixed_origin_fd_cell")
        self.assertEqual(core_mixed["partition"][7]["kind"], "fd_cell")
        # On cell n=4 (interval 1): V0 uses FD (1 + r^3), V1 uses origin patch (2) -> -(3 + r^3)*r^2!
        self.assertEqual(dict(core_mixed["pairings"][0]["intervals"][1]["radial_polynomial"]), {2: F(-3), 5: F(-1)})

        # Interior breakpoint 0.5 strictly inside common origin patch 1.25 splits origin_patch at breakpoint 0.5:
        zero_125 = FakeScalarField(grid, {(0, 0): {"patch_radius": 1.25, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                   "nodal_values": tuple(0.0 for _ in rs)}})
        core_split = CORE.prepare_canonical_core(
            _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})}),
            FakeYorkField((V1_large, zero_125, zero_125), zero_125),
            budget=FakeWorkBudget(),
            caps=_default_caps(),
        )
        self.assertEqual(core_split["partition"][0]["kind"], "origin_patch")
        self.assertEqual((core_split["partition"][0]["a"], core_split["partition"][0]["b"]), (F(0), F(1, 2)))
        self.assertEqual(core_split["partition"][1]["kind"], "origin_patch")
        self.assertEqual((core_split["partition"][1]["a"], core_split["partition"][1]["b"]), (F(1, 2), F(5, 4)))
        self.assertEqual(core_split["partition"][2]["kind"], "fd_cell")
        self.assertEqual(core_split["partition"][2]["a"], F(5, 4))

    def test_03_shifted_origin_provider_rounding_discrepancy_and_no_doubled_shift(self):
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        # Choose base_a0 = 1.0 and shift = 2^-53 + 2^-55 so IEEE-754 (1.0 + shift) ROUNDS UP to 1.0 + 2^-52!
        base_a0 = 1.0
        shift_v0 = 2.0 ** -53 + 2.0 ** -55
        full_a0_rounded = base_a0 + shift_v0
        expected_disc = F.from_float(full_a0_rounded) - (F.from_float(base_a0) + F.from_float(shift_v0))
        self.assertNotEqual(expected_disc, F(0))  # Genuine nonzero binary64 rounding discrepancy!

        prov_v0 = FakeConstantHarmonicProvider(2.0, {(0, 0): shift_v0})
        V0 = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": base_a0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(base_a0 for _ in rs), "outer_bound": 1e-10}},
            residual_policy="exact_correction",
            provider=prov_v0,
        )
        # Also test a nonzero shift on chi (1,0): lower channel gets shift, upper channel cancels shift identically!
        shift_chi = 0.25
        prov_chi = FakeConstantHarmonicProvider(2.0, {(1, 0): shift_chi})
        chi = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 2.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(2.0 * r for r in rs), "outer_bound": 1e-10}},
            residual_policy="exact_correction",
            provider=prov_chi,
        )
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        W1 = FakeYorkField((V0, zero_f, zero_f), chi)
        modal_plan = _make_modal_plan({
            0: ({(0, 0): {0: F(1)}}, {}, {}),   # E0 -> V0 (0,0)
            2: ({}, {}, {(0, 0): {0: F(1)}}),   # E2 -> chi (1,0) LOWER channel
            4: ({}, {}, {(2, 0): {0: F(1)}}),   # E4 -> chi (1,0) UPPER channel
        })
        # Provider calls explicitly counted in both local work and shared WorkBudget!
        # Per provider with 1 mode: 1 provenance + 1 origin_shift + 1 midpoint jet + 1 R-left jet + 2 error_bounds = 6 -> 12 total.
        # Note FakeScalarField.__init__ called origin_shift once per provider (2 calls) before prepare_canonical_core.
        calls_before = prov_v0.call_count + prov_chi.call_count
        self.assertEqual(calls_before, 2)
        budget = FakeWorkBudget()
        core = CORE.prepare_canonical_core(modal_plan, W1, budget=budget, caps=_default_caps())

        self.assertEqual(core["work"]["provider_calls_made"], 12)
        self.assertEqual(budget.provider_calls, 12)
        self.assertEqual((prov_v0.call_count + prov_chi.call_count) - calls_before, 12)
        self.assertEqual(core["captured_fields"]["V0"]["base_a0"][(0, 0)], F.from_float(base_a0))
        self.assertEqual(core["captured_fields"]["V0"]["full_a0"][(0, 0)], F.from_float(full_a0_rounded))
        self.assertEqual(core["captured_fields"]["V0"]["provider_shifts"][(0, 0)], F.from_float(shift_v0))
        self.assertEqual(core["captured_fields"]["V0"]["a0_rounding_discrepancies"][(0, 0)], expected_disc)
        self.assertEqual(
            core["error_ledgers"]["per_field"]["V0"]["a0_rounding_discrepancies"][(0, 0)],
            expected_disc,
        )

        # NO DOUBLED SHIFT on origin patch vs exact base+shift on FD cells!
        e0_ivs = core["pairings"][0]["intervals"]
        # Origin patch uses stored full_a0_rounded ONCE (NOT full_a0_rounded + shift_v0!):
        self.assertEqual(dict(e0_ivs[0]["radial_polynomial"]), {2: -F.from_float(full_a0_rounded)})
        # FD cells add exact base_a0 + shift_v0 (unrounded rational sum!):
        exact_sum = F.from_float(base_a0) + F.from_float(shift_v0)
        for iv_row in e0_ivs[1:]:
            self.assertEqual(dict(iv_row["radial_polynomial"]), {2: -exact_sum})
        # Difference between origin nominal coeff and FD exact base+shift equals -expected_disc!
        self.assertEqual(e0_ivs[0]["radial_polynomial"][2] - e0_ivs[1]["radial_polynomial"][2], -expected_disc)

        # Check chi (1,0) shift: full_a0 = 2.25; lower channel gives -(1/4)*h_00*1*2.25*r^2 = -9/16 r^2 EVERYWHERE;
        # upper channel cancels harmonic shift identically -> exact ZERO everywhere!
        for iv_row in core["pairings"][2]["intervals"]:
            self.assertEqual(dict(iv_row["radial_polynomial"]), {2: F(-9, 16)})
        for iv_row in core["pairings"][4]["intervals"]:
            self.assertEqual(dict(iv_row["radial_polynomial"]), {})

    def test_04_all_ten_zero_retention_large_rational_hex_and_freeze_safety(self):
        grid, W1 = self._build_polynomial_york_field()
        zero_modal = _make_modal_plan({})
        core_zero = CORE.prepare_canonical_core(zero_modal, W1, budget=FakeWorkBudget(), caps=_default_caps())
        self.assertEqual(len(core_zero["pairings"]), 10)
        self.assertTrue(all(p["exact_zero_source"] and p["exact_zero_integrand"] for p in core_zero["pairings"]))
        self.assertEqual(core_zero["moment_preflight"]["requested_powers"], ())
        self.assertIsNone(core_zero["moment_preflight"]["max_power"])
        decoded = json.loads(json.dumps(CORE.core_to_json(core_zero), allow_nan=False))
        # Consistent JSON array [] for all empty non-string-keyed maps, including empty-mode fields & opaque metadata!
        self.assertEqual(decoded["angular_norms_over_4pi"], [])
        self.assertEqual(decoded["derivative_channels_used"], [])
        for p in decoded["pairings"]:
            for iv in p["intervals"]:
                self.assertEqual(iv["radial_polynomial"], [])
        empty_f = FakeScalarField(grid, {})
        W1_empty = FakeYorkField((empty_f, empty_f, empty_f), empty_f)
        W1_empty.source_record = {"kind": "opaque", "radial_polynomial": "not_a_mapping"}
        core_empty = CORE.prepare_canonical_core(zero_modal, W1_empty, budget=FakeWorkBudget(), caps=_default_caps())
        dec_empty = json.loads(json.dumps(CORE.core_to_json(core_empty), allow_nan=False))
        self.assertEqual(dec_empty["york_source_record"]["radial_polynomial"], "not_a_mapping")
        self.assertEqual(dec_empty["error_ledgers"]["per_field"]["V0"]["a0_rounding_discrepancies"], [])
        self.assertEqual(dec_empty["captured_fields"]["V0"]["nodal_values"], [])
        self.assertEqual(dec_empty["captured_fields"]["V0"]["source_limits"], [])

        # 15,000-bit Fraction serialization under Python 3.12's default 4,300-digit limit!
        self.assertEqual(sys.get_int_max_str_digits(), 4300)
        huge = F((1 << 15000) + 1, 3)
        with self.assertRaises(ValueError):
            str(huge)
        huge_modal = _make_modal_plan({0: ({(0, 0): {0: huge}}, {}, {})})
        core_huge = CORE.prepare_canonical_core(huge_modal, W1, budget=FakeWorkBudget(), caps=_default_caps())
        parsed_huge = json.loads(json.dumps(CORE.core_to_json(core_huge), allow_nan=False))
        iv0_poly = parsed_huge["pairings"][0]["intervals"][0]["radial_polynomial"]
        # E0 has -3*huge*r^2 + 2*huge*r^4 -> verify exact hex round-trip!
        decoded_poly = {
            row["key"]: F(int(row["value"]["fraction_hex"][0], 16), int(row["value"]["fraction_hex"][1], 16))
            for row in iv0_poly
        }
        self.assertEqual(decoded_poly, {2: -3 * huge, 4: 2 * huge})

        # _freeze preserves identity on deeply frozen maps while still freezing nested mutable proxies!
        already_frozen = core_huge["pairings"][0]["intervals"][0]["radial_polynomial"]
        self.assertIs(CORE._freeze(already_frozen), already_frozen)
        nested_list = [1, 2]
        tricky = MappingProxyType({"a": nested_list})
        safe = CORE._freeze(tricky)
        self.assertIsNot(safe, tricky)
        nested_list.append(99)
        self.assertEqual(safe["a"], (1, 2))
        with self.assertRaises(TypeError):
            CORE.core_to_json(1.5)

    def test_05_rejects_malformed_nonfinite_bitwise_mismatch_and_unsupported_policies(self):
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        modal_plan = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})})
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})

        # (a) Rejects residual_policy='bounded_omission'.
        v_omit = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 for _ in rs), "outer_bound": 1e-6}},
            residual_policy="bounded_omission",
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "bounded_omission"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_omit, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (b) Rejects non-harmonic exact_correction provider (R-left value, R-left deriv, or midpoint bubble)
        #     and rejects uncovered nonzero exterior remainder under exact_correction.
        for kwargs in ({"break_R_left": True}, {"break_R_deriv": True}, {"break_midpoint": True}):
            prov_bad = FakeConstantHarmonicProvider(2.0, {(0, 0): 0.5}, **kwargs)
            v_badp = FakeScalarField(
                grid,
                {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                          "nodal_values": tuple(1.0 for _ in rs)}},
                residual_policy="exact_correction", provider=prov_bad,
            )
            with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "secondary interior diagnostic"):
                CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_badp, zero_f, zero_f), zero_f),
                                            budget=FakeWorkBudget(), caps=_default_caps())

        prov_partial = FakeConstantHarmonicProvider(2.0, {(0, 0): 0.5})
        v_uncovered = FakeScalarField(
            grid,
            {
                (0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                         "nodal_values": tuple(1.0 for _ in rs), "outer_bound": 1e-6},
                (1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                         "nodal_values": tuple(0.0 for _ in rs), "outer_bound": 1e-6},
            },
            residual_policy="exact_correction", provider=prov_partial,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "uncovered"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_uncovered, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # Reject tampered angular_norms_over_4pi in modal_plan!
        tampered_modal = dict(modal_plan)
        tampered_modal["angular_norms_over_4pi"] = MappingProxyType({(0, 0): F(2)})
        with self.assertRaisesRegex(ValueError, "angular norm mismatch"):
            CORE.prepare_canonical_core(MappingProxyType(tampered_modal),
                                        FakeYorkField((zero_f, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (c) Rejects 1-ULP bitwise mismatch in higher origin coefficient AND in full_a0!
        v_bad_hi = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (6.0,),
                      "nodal_values": tuple(1.0 - r * r for r in rs)}},
            tamper_higher={(0, 0): (1, lambda x: nextafter(x, inf))},
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "higher origin coefficient"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_bad_hi, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        v_bad_a0 = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 for _ in rs)}},
            tamper_full_a0={(0, 0): lambda x: nextafter(x, inf)},
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "stored full_a0"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_bad_a0, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (d) Rejects NaN/Inf nodal values, NaN diagnostics, inverse='C', mismatched grids, bad caps/modal_plan.
        v_nan = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": (1.0, float("nan")) + (1.0,) * (len(rs) - 2)}},
        )
        with self.assertRaises(ValueError):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_nan, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        v_inv_c = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 for _ in rs)}},
            inverse="C",
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "inverse='P'"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_inv_c, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        grid2 = FakeRadialGrid(2.0, 20, (0.5,))
        v_other_grid = FakeScalarField(
            grid2,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 for _ in grid2.radii)}},
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "grid disagrees"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_other_grid, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

    def test_06_rejects_unsupported_moment_powers_and_unsupported_modes(self):
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        # Source origin Taylor degree 33 -> origin response has j=34 (r^68) -> times r^2 = r^70 > 68!
        src_d = (0.0,) * 33 + (1.0,)
        V0 = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": src_d,
                      "nodal_values": tuple(0.0 for _ in rs)}},
        )
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        W1 = FakeYorkField((V0, zero_f, zero_f), zero_f)
        modal_plan = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})})

        # (a) With max_radial_degree=100, moment-domain preflight catches n=70 > 68 as UnsupportedMomentPowerError!
        events = []
        with self.assertRaises(CORE.UnsupportedMomentPowerError) as ctx_mp:
            CORE.prepare_canonical_core(modal_plan, W1, budget=FakeWorkBudget(),
                                        caps=_default_caps(max_radial_degree=100), progress=events.append)
        self.assertFalse(ctx_mp.exception.bounded_resource_failure)
        self.assertEqual(ctx_mp.exception.powers, (70,))
        self.assertEqual(events[-1]["failure_result"]["unsupported_powers"], [70])

        # (b) With max_radial_degree=68, local radial_degree cap catches n=70 as SpatialCanonicalCoreLimitError!
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_rd:
            CORE.prepare_canonical_core(modal_plan, W1, budget=FakeWorkBudget(), caps=_default_caps(max_radial_degree=68))
        self.assertTrue(ctx_rd.exception.bounded_resource_failure)
        self.assertEqual(ctx_rd.exception.resource, "radial_degree")

        # (c) Unsupported mode ell=17 > MAX_ELL=16 rejected cleanly.
        v_bad_mode = FakeScalarField(
            grid,
            {(17, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                       "nodal_values": tuple(0.0 for _ in rs)}},
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "MAX_ELL=16"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_bad_mode, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

    def test_07_cumulative_caps_fischer_cross_resource_debits_and_callback_isolation(self):
        grid, W1 = self._build_polynomial_york_field()
        modal_plan = _make_modal_plan({
            0: ({(0, 0): {0: F(1)}}, {}, {}),
            4: ({}, {}, {(2, 0): {0: F(1)}}),  # exercises fischer_project inside derivative_channels(1,0,2,'upper')
        })

        # (a) Local caps: intervals, modes_per_field, terms_per_poly, cached_couplings, evidence_bytes, exact_operations, stored_terms, coefficient_bits.
        modal_multi_ch = _make_modal_plan({
            0: ({(0, 0): {0: F(1)}}, {}, {}),
            2: ({}, {}, {(0, 0): {0: F(1)}}),
            4: ({}, {}, {(2, 0): {0: F(1)}}),
        })
        for cap_override, expected_resource, mp in (
            ({"max_intervals": 8}, "intervals", modal_plan),
            ({"max_modes_per_field": 1}, "modes_per_field", modal_plan),
            ({"max_terms_per_poly": 1}, "terms_per_poly", modal_plan),
            ({"max_cached_couplings": 1}, "cached_couplings", modal_multi_ch),
            ({"max_exact_operations": 20}, "exact_operations", modal_plan),
            ({"max_stored_terms": 10}, "stored_terms", modal_plan),
            ({"max_coefficient_bits": 4}, "coefficient_bits", modal_plan),
            ({"max_evidence_bytes": 256}, "evidence_bytes", modal_plan),
        ):
            with self.subTest(cap=cap_override):
                b = FakeWorkBudget()
                with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx:
                    CORE.prepare_canonical_core(mp, W1, budget=b, caps=_default_caps(**cap_override))
                self.assertTrue(ctx.exception.bounded_resource_failure)
                self.assertEqual(ctx.exception.resource, expected_resource)

        # (b) max_provider_calls cap enforced BEFORE mutating budget.provider_calls.
        prov = FakeConstantHarmonicProvider(2.0, {(0, 0): 0.25})
        v_prov = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 for _ in grid.radii)}},
            residual_policy="exact_correction", provider=prov,
        )
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in grid.radii)}})
        b_prov = FakeWorkBudget()
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_pc:
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_prov, zero_f, zero_f), zero_f),
                                        budget=b_prov, caps=_default_caps(max_provider_calls=2))
        self.assertEqual(ctx_pc.exception.resource, "provider_calls")
        self.assertEqual(b_prov.provider_calls, 2)

        # (c) Fischer resource ValueError inside derivative_channels debits BOTH ops and storage conservatively (no refund!),
        #     classifying max_products vs local terms_per_poly vs tight shared stored_terms accurately!
        for err_msg, budget_store, local_tpp, expected_res in (
            ("Exact harmonic algebra exceeds max_products", 100_000, 50, "exact_operations"),
            ("Exact harmonic algebra exceeds max_terms", 100_000, 50, "terms_per_poly"),
            ("Exact harmonic algebra exceeds max_terms", 1500, 10_000, "stored_terms"),
        ):
            with self.subTest(fischer_err=err_msg, expected_res=expected_res):
                b_fisch = FakeWorkBudget(exact_products=500_000, stored_values=budget_store)
                events_f = []
                with mock.patch.object(CORE, "fischer_project", side_effect=ValueError(err_msg)):
                    with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_fp:
                        CORE.prepare_canonical_core(
                            modal_plan, W1, budget=b_fisch,
                            caps=_default_caps(max_exact_operations=5000, max_terms_per_poly=local_tpp),
                            progress=events_f.append,
                        )
                self.assertEqual(ctx_fp.exception.resource, expected_res)
                w_f = events_f[-1]["failure_result"]["work"]
                self.assertGreater(w_f["fischer_failure_reserved_ops"], 0)
                self.assertGreater(w_f["fischer_failure_reserved_terms"], 0)
                self.assertEqual(b_fisch.counts["exact_products"], w_f["exact_operations_reserved"])
                self.assertEqual(b_fisch.counts["stored_values"], w_f["stored_terms_cumulative"])

        # (d) Poisoned failure callback NEVER masks primary exception.
        def poisoned_cb(ev):
            if ev.get("stage") == "spatial_canonical_core_failure":
                raise RuntimeError("callback crash")
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError):
            CORE.prepare_canonical_core(modal_plan, W1, budget=FakeWorkBudget(),
                                        caps=_default_caps(max_intervals=8), progress=poisoned_cb)

    def test_08_sum_providers_nested_fsum_multiplicity_and_rejections(self):
        # Family 1 (B1): faithful nested SumProviders with partial leaf mode sets,
        # preserved binary64 nesting/rounding order, repeated non-cyclic leaf multiplicity,
        # exact leaf fan-out accounting, and rejections (wrong class/subclass/radius/union/order/cycle/kind).
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        modal_plan = _make_modal_plan({
            2: ({}, {}, {(0, 0): {0: F(1)}}),   # E2 -> chi (1,0) lower channel
            4: ({}, {}, {(2, 0): {0: F(1)}}),   # E4 -> chi (1,0) upper channel
        })

        # Nested rounding order test:
        # inner = SumProviders((leaf1[1.0], leaf2[2^-53 + 2^-55])) -> fsum rounds to 1.0 + 2^-52
        # outer = SumProviders((inner, leaf3[-1.0])) -> 2^-52!
        # Flattening into fsum([1.0, 2^-53 + 2^-55, -1.0]) would instead produce 2^-53 + 2^-55 != 2^-52!
        eps = 2.0 ** -53 + 2.0 ** -55
        leaf1 = StubGaussianDivergenceTail(2.0, {(0, 0): 0.5, (1, 0): 1.0}, error_bounds={(0, 0): 1e-18, (1, 0): 1e-18})
        leaf2 = StubLocalizedDerivativeTail(2.0, {(1, 0): eps}, error_bounds={(1, 0): 1e-18})
        leaf3 = StubLocalizedExteriorTail(2.0, {(1, 0): -1.0}, error_bounds={(1, 0): 1e-18})
        inner = StubSumProviders((leaf1, leaf2))
        outer = StubSumProviders((inner, leaf3))

        expected_nested_shift = outer.origin_shift(1, 0, 1.0)
        flat_shift = fsum((1.0, eps, -1.0))
        self.assertEqual(expected_nested_shift, 2.0 ** -52)
        self.assertNotEqual(expected_nested_shift, flat_shift)

        chi = FakeScalarField(
            grid,
            {
                (0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                         "nodal_values": tuple(1.0 for _ in rs), "outer_bound": 1e-6},
                (1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                         "nodal_values": tuple(0.0 for _ in rs), "outer_bound": 1e-6},
            },
            residual_policy="exact_correction",
            provider=outer,
        )
        calls_before = leaf1.call_count + leaf2.call_count + leaf3.call_count
        budget = FakeWorkBudget()
        core = CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi),
                                           budget=budget, caps=_default_caps())
        leaf_calls_observed = (leaf1.call_count + leaf2.call_count + leaf3.call_count) - calls_before

        # Preserves exact nested rounding shift 2^-52 (NOT flattened 2^-53 + 2^-55)!
        self.assertEqual(core["captured_fields"]["chi"]["provider_shifts"][(1, 0)], F.from_float(2.0 ** -52))
        self.assertEqual(core["captured_fields"]["chi"]["provider_shifts"][(0, 0)], F(1, 2))
        # Top-level wrapper calls: 1 provenance + 2 modes * 5 calls = 11; leaf fan-out matches exact leaf calls!
        self.assertEqual(core["work"]["provider_calls_made"], 11)
        self.assertEqual(budget.provider_calls, 11)
        self.assertEqual(core["work"]["provider_leaf_calls_dispatched"], leaf_calls_observed)
        self.assertGreater(leaf_calls_observed, 11)
        auth = core["captured_fields"]["chi"]["provider_contract_authentication"]
        self.assertTrue(auth["authenticated"])
        self.assertTrue(auth["original_aggregate_preserved"])
        self.assertEqual(auth["root_class"], "SumProviders")
        self.assertEqual(auth["leaf_count"], 3)
        self.assertEqual(auth["interior_probes_role"], "secondary_consistency_diagnostic_not_contract_proof")

        # Repeated leaf in separate non-cyclic branches preserves multiplicity & exact leaf fan-out:
        # Outer(Inner(leaf_rep), leaf_rep): shift = 2 * 0.25 = 0.5; provenance=2, origin_shift=2,
        # midpoint=2, R-left=2, err(0)=5, err(R)=5 -> 18 leaf calls for 6 top-level calls!
        leaf_rep = StubGaussianExteriorTail(2.0, {(1, 0): 0.25})
        agg_rep = StubSumProviders((StubSumProviders((leaf_rep,)), leaf_rep))
        chi_rep = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 * r for r in rs), "outer_bound": 1e-6}},
            residual_policy="exact_correction",
            provider=agg_rep,
        )
        rep_before = leaf_rep.call_count
        b_rep = FakeWorkBudget()
        core_rep = CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_rep),
                                               budget=b_rep, caps=_default_caps())
        self.assertEqual(core_rep["captured_fields"]["chi"]["provider_shifts"][(1, 0)], F(1, 2))
        self.assertEqual(core_rep["captured_fields"]["chi"]["provider_contract_authentication"]["leaf_count"], 2)
        self.assertEqual(core_rep["work"]["provider_calls_made"], 6)
        self.assertEqual(core_rep["work"]["provider_leaf_calls_dispatched"], 18)
        self.assertEqual(leaf_rep.call_count - rep_before, 18)

        # Rejections inside SumProviders:
        # (a) Subclass of audited provider rejected (exact type equality, no subclass override!).
        class SubGaussian(StubGaussianExteriorTail):
            pass

        sub_leaf = SubGaussian(2.0, {(1, 0): 0.25})
        agg_sub = StubSumProviders((sub_leaf,))
        chi_sub = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 * r for r in rs), "outer_bound": 1e-6}},
            residual_policy="exact_correction", provider=agg_sub,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "unauthenticated provider class"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_sub),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (b) Mismatched leaf radius_exact inside SumProviders rejected.
        bad_rad_leaf = StubGaussianDivergenceTail(2.0, {(1, 0): 0.25}, radius_exact=F(2000001, 1000000))
        agg_rad = StubSumProviders((bad_rad_leaf,), radius=2.0, radius_exact=F(2))
        chi_rad = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 * r for r in rs), "outer_bound": 1e-6}},
            residual_policy="exact_correction", provider=agg_rad,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "radius_exact disagrees"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_rad),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (c) Aggregate mode_keys disagrees with union of children (or unsorted).
        ok_leaf = StubGaussianDivergenceTail(2.0, {(0, 0): 0.25, (1, 0): 0.25})
        agg_union = StubSumProviders((ok_leaf,))
        agg_union.mode_keys = ((0, 0),)  # omits (1, 0) from aggregate mode_keys!
        chi_union = FakeScalarField(
            grid,
            {
                (0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                         "nodal_values": tuple(0.0 for _ in rs)},
                (1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                         "nodal_values": tuple(0.0 for _ in rs)},
            },
            residual_policy="exact_correction", provider=agg_union,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "disagrees with sorted union"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_union),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (d) Wrong provenance kind on audited leaf rejected.
        bad_kind_leaf = StubGaussianDivergenceTail(2.0, {(1, 0): 0.25}, kind_override="spoofed_kind")
        agg_kind = StubSumProviders((bad_kind_leaf,))
        chi_kind = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(0.0 for _ in rs)}},
            residual_policy="exact_correction", provider=agg_kind,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "provenance kind"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_kind),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (e) Instance-level method override on audited leaf rejected.
        shadow_leaf = StubGaussianExteriorTail(2.0, {(1, 0): 0.25})
        shadow_leaf.outside_response_regular_jet = lambda *args, **kw: (0.25, 0.0)
        chi_shadow = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(0.0 for _ in rs)}},
            residual_policy="exact_correction", provider=shadow_leaf,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "overrides audited method on instance"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_shadow),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (f) Cyclic SumProviders graph (self-cycle & 2-node cycle) rejected cleanly without RecursionError!
        cyc_a = StubSumProviders((), radius=2.0)
        cyc_b = StubSumProviders((), radius=2.0)
        cyc_a.providers = (cyc_b,)
        cyc_b.providers = (cyc_a,)
        chi_cyc = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(0.0 for _ in rs)}},
            residual_policy="exact_correction", provider=cyc_a,
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "cycle in SumProviders"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_cyc),
                                        budget=FakeWorkBudget(), caps=_default_caps())

        # (g) Exponential non-cyclic SumProviders DAG bounded by existing caps BEFORE calling provenance()!
        dag = StubGaussianExteriorTail(2.0, {(1, 0): 0.0})
        for _ in range(10):  # 2^10 = 1024 leaf visits
            dag = StubSumProviders((dag, dag))
        chi_dag = FakeScalarField(
            grid,
            {(1, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(0.0 for _ in rs)}},
            residual_policy="exact_correction", provider=dag,
        )
        b_dag = FakeWorkBudget()
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_dag:
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_dag),
                                        budget=b_dag, caps=_default_caps(max_stored_terms=1000))
        self.assertEqual(ctx_dag.exception.resource, "stored_terms")
        self.assertEqual(b_dag.provider_calls, 0)  # Rejected during traversal BEFORE calling provenance()!

    def test_09_interior_bubble_provider_rejected_despite_matching_old_probes(self):
        # Family 2 (B1): Unauthenticated provider with non-harmonic interior bubble
        # G(r) = shift + c * r^2 * (r - r_mid)^2 * (r - R)^2 vanishes to order 1 at 0, r_mid, R^-
        # AND spoofs provenance()["kind"], yet is nonzero everywhere else on (0, R).
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        r_mid = grid.radii[grid.intervals // 2]  # 1.0
        R = grid.radius  # 2.0
        shift = 0.5

        class UnauthenticatedBubbleProvider:
            def __init__(self):
                self.radius = R
                self.radius_exact = F(2)
                self.mode_keys = ((0, 0),)

            def origin_shift(self, ell, m, alpha):
                return float(alpha) * shift

            def outside_response_regular_jet(self, ell, m, r, alpha, order=3, side=None):
                b = (r * r) * ((r - r_mid) ** 2) * ((r - R) ** 2)
                val = float(alpha) * (shift + 10.0 * b)
                # d/ds = (1/(2r)) d/dr; at r in {0, r_mid, R}, db/dr == 0 exactly.
                if r == 0.0 or r == r_mid or r == R:
                    ds = 0.0
                else:
                    db_dr = (
                        2 * r * ((r - r_mid) ** 2) * ((r - R) ** 2)
                        + 2 * (r * r) * (r - r_mid) * ((r - R) ** 2)
                        + 2 * (r * r) * ((r - r_mid) ** 2) * (r - R)
                    )
                    ds = float(alpha) * 10.0 * db_dr / (2.0 * r)
                out = [val, ds][:order + 1]
                while len(out) < order + 1:
                    out.append(0.0)
                return tuple(out)

            def response_error_bounds(self, ell, m, r, alpha, order=3, side=None):
                return (0.0,) * (order + 1)

            def provenance(self):
                return {"kind": "PG_Gaussian_exterior_source", "radius": self.radius}

        bubble = UnauthenticatedBubbleProvider()
        # Prove the bubble WOULD have fooled the two old sample probes bitwise while being non-constant at r=0.5!
        self.assertEqual(bubble.outside_response_regular_jet(0, 0, r_mid, 1.0, order=1, side="left"), (shift, 0.0))
        self.assertEqual(bubble.outside_response_regular_jet(0, 0, R, 1.0, order=1, side="left"), (shift, 0.0))
        self.assertNotEqual(bubble.outside_response_regular_jet(0, 0, 0.5, 1.0, order=1, side="left")[0], shift)

        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        v_bubble = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(1.0 for _ in rs), "outer_bound": 1e-6}},
            residual_policy="exact_correction",
            provider=bubble,
        )
        modal_plan = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})})
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "unauthenticated provider class"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_bubble, zero_f, zero_f), zero_f),
                                        budget=FakeWorkBudget(), caps=_default_caps())

    def test_10_realistic_chi_partial_provider_nonaxisymmetric_m_and_higher_origin_signed_zero(self):
        # Family 3: realistic W1.chi shape with partial SumProviders coverage (zero outer bounds on complement),
        # nonempty spec.exterior.modes, float/tuple W1.source_record metadata, m<0 and m>0 derivative channels,
        # and higher origin terms d_0, d_1=0.0 (-0.0 bitwise check!), d_2!
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})

        # Higher origin series for (1, -1): ell=1, source_origin_d = (10.0, 0.0, 108.0):
        #   k=0: c1 = -10/(2*1*5) = -1.0
        #   k=1: c2 = -0.0/(2*2*7) = -0.0  (IEEE-754 negative zero!)
        #   k=2: c3 = -108/(2*3*9) = -2.0
        # Higher origin series for (1, 1): ell=1, source_origin_d = (20.0, 0.0):
        #   k=0: c1 = -20/(2*1*5) = -2.0; k=1: c2 = -0.0
        # Provider covers ONLY {(0, 0), (1, -1)} (strict subset of chi.mode_keys!).
        leaf_a = StubGaussianDivergenceTail(2.0, {(0, 0): 0.5})
        leaf_b = StubGaussianDivergenceTail(2.0, {(1, -1): 0.25})
        chi_prov = StubSumProviders((leaf_a, leaf_b))
        chi = FakeScalarField(
            grid,
            {
                (0, 0): {"patch_radius": 0.5, "base_a0": 2.0, "source_origin_d": (6.0, 0.0),
                         "nodal_values": tuple(2.0 - r * r for r in rs), "outer_bound": 1e-8},
                (1, -1): {"patch_radius": 0.5, "base_a0": 3.0, "source_origin_d": (10.0, 0.0, 108.0),
                          "nodal_values": tuple(3.0 * r - r ** 3 for r in rs), "outer_bound": 1e-8},
                (1, 1): {"patch_radius": 0.5, "base_a0": 4.0, "source_origin_d": (20.0, 0.0),
                         "nodal_values": tuple(4.0 * r - 2.0 * (r ** 3) for r in rs), "outer_bound": 0.0},
                (2, -1): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                          "nodal_values": tuple(0.0 for _ in rs), "outer_bound": 0.0},
            },
            residual_policy="exact_correction",
            provider=chi_prov,
            exterior_modes={(1, -1): {(2, 0): 0.25}},
        )
        # Verify signed -0.0 is actually stored at k=2 for (1, -1)!
        self.assertEqual(CORE._float_bits(chi.origin_coefficients[(1, -1)][2]), CORE._float_bits(-0.0))

        W1 = FakeYorkField((zero_f, zero_f, zero_f), chi)
        W1.source_record = {
            "kind": "realistic_york_record",
            "floats_and_tuples": (0.125, [1.5, -2.25]),
            "nested": {"tol": 1e-10, "flags": (True, False)},
        }

        # Sources pairing with m<0 and m>0:
        #   E0: b = (0, 1, 0) -> axis=1, (0,0) pairs with chi(1,-1) LOWER channel (H_{1,-1} = -y => d^y_{(1,-1),(0,0)} = -1)!
        #   E1: b = (1, 0, 0) -> axis=0, (0,0) pairs with chi(1,1) LOWER channel (H_{1,1} = -x => d^x_{(1,1),(0,0)} = -1)!
        #   E2: b = (0, 0, H_{2,-1}) -> axis=2, (2,-1) pairs with chi(1,-1) UPPER channel (H_{2,-1} = -3yz, z*(-y) = H_{2,-1}/3 => a^z_{(1,-1),(2,-1)} = 1/3)!
        modal_plan = _make_modal_plan({
            0: ({}, {(0, 0): {0: F(1)}}, {}),
            1: ({(0, 0): {0: F(1)}}, {}, {}),
            2: ({}, {}, {(2, -1): {0: F(1)}}),
        })
        core = CORE.prepare_canonical_core(modal_plan, W1, budget=FakeWorkBudget(), caps=_default_caps())
        self.assertTrue(core["passed"])
        _assert_deeply_immutable_and_float_free(self, core)
        self.assertEqual(core["york_source_record"]["floats_and_tuples"], (F(1, 8), (F(3, 2), F(-9, 4))))
        self.assertEqual(core["captured_fields"]["chi"]["provider_mode_keys"], ((0, 0), (1, -1)))

        # Verify hand-computed m<0 and m>0 derivative channels:
        ch = core["derivative_channels_used"]
        self.assertEqual(dict(ch[(1, -1, 1, "lower")]), {(0, 0): F(-1)})
        self.assertEqual(dict(ch[(1, 1, 0, "lower")]), {(0, 0): F(-1)})
        self.assertEqual(dict(ch[(1, -1, 2, "upper")]), {(2, -1): F(1, 3)})

        # E0 origin patch: chi(1,-1) has full_a0 = 3 + 0.25 = 13/4, c1 = -1, c2 = 0, c3 = -2;
        # lower channel pref = -h_00 * (-1) / (4*3) = +1/12; factor(j) = 3 + 2j:
        #   j=0 (r^2): (1/12)*3*(13/4) = 13/16
        #   j=1 (r^4): (1/12)*5*(-1) = -5/12
        #   j=3 (r^8): (1/12)*9*(-2) = -3/2
        self.assertEqual(dict(core["pairings"][0]["intervals"][0]["radial_polynomial"]),
                         {2: F(13, 16), 4: F(-5, 12), 8: F(-3, 2)})
        # E0 FD cell: c(r) = (3.25)r - r^3 => (2c + r c') = (3*3.25)r - 5r^3; pref = +1/12 * r:
        #   r^2: 39/48 = 13/16, r^4: -5/12!
        self.assertEqual(dict(core["pairings"][0]["intervals"][1]["radial_polynomial"]),
                         {2: F(13, 16), 4: F(-5, 12)})

        # E1 origin & FD: chi(1,1) NOT covered by provider (shift=0), base_a0=4, c1=-2 =>
        #   r^2: (1/12)*3*4 = 1, r^4: (1/12)*5*(-2) = -5/6
        for iv_row in core["pairings"][1]["intervals"]:
            self.assertEqual(dict(iv_row["radial_polynomial"]), {2: F(1), 4: F(-5, 6)})

        # E2 origin patch: chi(1,-1) upper channel to (2,-1): h_{2,-1} = 3!/(2*5*1!) = 3/5, a = 1/3 =>
        #   pref = -(3/5)*(1/3)/4 = -1/20; factor(j) = 2j at power 2 + 2j + 2 = 2j + 4:
        #   j=0: 0; j=1 (r^6): (-1/20)*2*(-1) = +1/10; j=3 (r^10): (-1/20)*6*(-2) = +3/5!
        self.assertEqual(dict(core["pairings"][2]["intervals"][0]["radial_polynomial"]),
                         {6: F(1, 10), 10: F(3, 5)})
        # E2 FD cell: shift cancels identically! r^3 * (r c' - c) = r^3 * (-2r^3) = -2r^6 => (-1/20)*(-2) = +1/10 r^6!
        self.assertEqual(dict(core["pairings"][2]["intervals"][1]["radial_polynomial"]), {6: F(1, 10)})

        # Bitwise signed-zero sensitivity: flipping -0.0 to +0.0 at k=2 MUST fail bitwise verification!
        chi_pos_zero = FakeScalarField(
            grid,
            {(1, -1): {"patch_radius": 0.5, "base_a0": 3.0, "source_origin_d": (10.0, 0.0, 108.0),
                       "nodal_values": tuple(3.0 * r - r ** 3 for r in rs)}},
            tamper_higher={(1, -1): (2, lambda _x: 0.0)},
        )
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "higher origin coefficient k=2"):
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), chi_pos_zero),
                                        budget=FakeWorkBudget(), caps=_default_caps())

    def test_11_nominal_V_chi_first_jet_and_W1_value_match_while_ODE_W1_gradient_differs(self):
        # Family 4 (B2): On an FD cell for a degree-4 field chi_{0,0}(r) = r^4 (so -Delta chi = -20 r^2 = f_src),
        # the nominal clamped cubic reconstruction matches public V/chi regular_jet(order=1) and W1.jet(order=0)['value'],
        # while public W1.jet(order=1)['gradient'] (which uses chi's ODE-derived u'' = -2u'/r - f_src) GENUINELY differs!
        grid = FakeRadialGrid(2.0, 16, (0.5,))
        rs = grid.radii
        # V0_{0,0}(r) = 1 + r^2 (exact quadratic -> cubic is exact); chi_{0,0}(r) = r^4 (degree 4 -> cubic != r^4!).
        v0_vals = tuple(1.0 + r * r for r in rs)
        chi_vals = tuple(r ** 4 for r in rs)
        chi_src = tuple(-20.0 * r * r for r in rs)  # (-Delta)(r^4) = -(12 r^2 + 2/r * 4 r^3) = -20 r^2!
        V0 = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 1.0, "source_origin_d": (-6.0,),
                                             "nodal_values": v0_vals}})
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        chi = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0, -20.0),
                                              "nodal_values": chi_vals}})
        W1 = FakeYorkField((V0, zero_f, zero_f), chi)
        modal_plan = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})})
        core = CORE.prepare_canonical_core(modal_plan, W1, budget=FakeWorkBudget(), caps=_default_caps())

        # Verify required_future_checks contract text & flag (B2):
        rfc = core["required_future_checks"]
        self.assertTrue(rfc["w1_gradient_and_hessian_excluded"])
        self.assertIn("regular_jet(..., order=1)", rfc["held_out_public_jet_checks"])
        self.assertIn("W1.jet(point, order=0)['value'] ONLY", rfc["held_out_public_jet_checks"])

        # Evaluate at held-out off-knot FD point x = (r*, 0, 0), r* = 1.0625 (inside cell n=8: [1.0, 1.125]):
        r_star = F(17, 16)
        r_f = float(r_star)
        iv = next(row for row in core["partition"] if row["a"] <= r_star < row["b"])
        st = iv["stencil_start"]
        h_ex = core["grid"]["h"]

        def eval_nominal_cubic(field_name, r_exact):
            ys = core["captured_fields"][field_name]["nodal_values"][(0, 0)]
            basis = CORE._CoreWork(FakeWorkBudget(), _default_caps()).lagrange_stencil_basis(st, h_ex)
            gammas = [sum(ys[st + j] * basis[j][q] for j in range(4)) for q in range(4)]
            u = sum(gammas[q] * (r_exact ** q) for q in range(4))
            du = sum(q * gammas[q] * (r_exact ** (q - 1)) for q in range(1, 4))
            d2u_cubic = sum(q * (q - 1) * gammas[q] * (r_exact ** (q - 2)) for q in range(2, 4))
            return u, du, d2u_cubic

        v_u, v_du, _ = eval_nominal_cubic("V0", r_star)
        c_u, c_du, c_d2u_cubic = eval_nominal_cubic("chi", r_star)

        # Public spherical_green_reference._interior_jet / regular_jet(order=1) + ODE order=2 at x=(r*, 0, 0):
        pub_v_u, pub_v_du = _sample_jet_ref(grid, v0_vals, r_f, None)
        pub_c_u, pub_c_du = _sample_jet_ref(grid, chi_vals, r_f, None)
        pub_src_val, _ = _sample_jet_ref(grid, chi_src, r_f, None)
        pub_c_d2u_ode = -2.0 * pub_c_du / r_f - 1.0 * pub_src_val  # spherical_green_reference.py:386 (ell=0, alpha=1)

        # (1) V0 and chi regular_jet(order=1) match nominal reconstruction to binary64 precision:
        self.assertAlmostEqual(float(v_u), pub_v_u, places=14)
        self.assertAlmostEqual(float(v_du / (2 * r_star)), pub_v_du / (2.0 * r_f), places=14)
        self.assertAlmostEqual(float(c_u), pub_c_u, places=14)
        self.assertAlmostEqual(float(c_du / (2 * r_star)), pub_c_du / (2.0 * r_f), places=14)

        # (2) W1.jet(x, order=0)['value'][0] = -V0(r*) - (1/4) chi'(r*) matches nominal reconstruction!
        nom_w1_x = float(-v_u - c_du / F(4))
        pub_w1_x = -pub_v_u - pub_c_du / 4.0
        self.assertAlmostEqual(nom_w1_x, pub_w1_x, places=14)

        # (3) W1.jet(x, order=1)['gradient'][0][0] = -V0'(r*) - (1/4) chi''_ODE(r*) GENUINELY DIFFERS from cubic d/dr W1!
        nom_dw1_xx_cubic = float(-v_du - c_d2u_cubic / F(4))
        pub_dw1_xx_ode = -pub_v_du - pub_c_d2u_ode / 4.0
        self.assertGreater(abs(nom_dw1_xx_cubic - pub_dw1_xx_ode), 1e-3)

    def test_12_metadata_source_limits_and_provider_error_precharge_accounting(self):
        # Family 5 (B3): pre-charge verification for _exact_metadata_tree, source_limits
        # (including non-mapping/unknown-mode validation), and provider_error_bounds_map (including zero records).
        grid = FakeRadialGrid(2.0, 16, (0.5, 1.25))
        rs = grid.radii
        zero_f = FakeScalarField(grid, {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                                                 "nodal_values": tuple(0.0 for _ in rs)}})
        modal_plan = _make_modal_plan({0: ({(0, 0): {0: F(1)}}, {}, {})})

        class PrechargeSpyMapping(Mapping):
            """Raises AssertionError if iterated before pre-charge rejects an oversized mapping."""
            def __init__(self, fake_len):
                self._len = fake_len

            def __len__(self):
                return self._len

            def __iter__(self):
                raise AssertionError("Mapping was iterated before pre-charge rejected cap overflow!")

            def __getitem__(self, key):
                raise KeyError(key)

        # (a) _exact_metadata_tree pre-charges BOTH local max_stored_terms and shared WorkBudget.stored_values
        #     BEFORE iterating/converting an oversized W1.source_record!
        W1_meta = FakeYorkField((zero_f, zero_f, zero_f), zero_f)
        W1_meta.source_record = PrechargeSpyMapping(5000)
        for local_store, shared_store in ((2000, 5_000_000), (500_000, 2000)):
            with self.subTest(metadata_store_cap=(local_store, shared_store)):
                b = FakeWorkBudget(stored_values=shared_store)
                events = []
                with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx:
                    CORE.prepare_canonical_core(
                        modal_plan, W1_meta, budget=b,
                        caps=_default_caps(max_stored_terms=local_store),
                        progress=events.append,
                    )
                self.assertEqual(ctx.exception.resource, "stored_terms")
                self.assertEqual(b.counts["stored_values"], events[-1]["failure_result"]["work"]["stored_terms_cumulative"])

        # (b) Cyclic metadata mapping in W1.source_record rejected cleanly without RecursionError.
        cyc_meta = {}
        cyc_meta["self"] = cyc_meta
        W1_cyc_meta = FakeYorkField((zero_f, zero_f, zero_f), zero_f)
        W1_cyc_meta.source_record = cyc_meta
        with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, "cyclic metadata mapping"):
            CORE.prepare_canonical_core(modal_plan, W1_cyc_meta, budget=FakeWorkBudget(), caps=_default_caps())

        # (c) source_limits validation: non-mapping, unknown mode, mixed-type bad key, non-mapping per-mode row.
        for bad_limits, pattern in (
            ([1, 2], "source_limits must be a mapping"),
            ({(3, 0): {1.25: (0.0, 1.0)}}, "undeclared mode"),
            ({"bad_key": {}, (3, 0): {}}, "undeclared mode"),
            ({(0, 0): [1.0, 2.0]}, "source_limits\\[\\(0, 0\\)\\] must be a mapping"),
        ):
            with self.subTest(bad_limits=bad_limits):
                v_bad_lim = FakeScalarField(
                    grid,
                    {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                              "nodal_values": tuple(0.0 for _ in rs)}},
                    source_limits=bad_limits,
                )
                with self.assertRaisesRegex(CORE.UnsupportedCoreFieldError, pattern):
                    CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_bad_lim, zero_f, zero_f), zero_f),
                                                budget=FakeWorkBudget(), caps=_default_caps())

        # (d) source_limits pre-charges BEFORE iterating/converting an oversized per-mode source_limits map!
        v_spy_lim = FakeScalarField(
            grid,
            {(0, 0): {"patch_radius": 0.5, "base_a0": 0.0, "source_origin_d": (0.0,),
                      "nodal_values": tuple(0.0 for _ in rs)}},
        )
        v_spy_lim.spec.source_limits = MappingProxyType({(0, 0): PrechargeSpyMapping(1000)})
        b_lim = FakeWorkBudget(stored_values=1000)
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_lim:
            CORE.prepare_canonical_core(modal_plan, FakeYorkField((v_spy_lim, zero_f, zero_f), zero_f),
                                        budget=b_lim, caps=_default_caps(max_stored_terms=1000))
        self.assertEqual(ctx_lim.exception.resource, "stored_terms")

        # (e) provider_error_bounds_map pre-charges storage (4 units) & ops even on zero-policy fields,
        #     and _exact_metadata_tree pre-charges float-to-Fraction ops & storage!
        #     Exact storage before V0 (0,0) zero provider_error_bounds_map:
        #       modal_plan (1 norm + 1 poly term = 2) + grid (17) + V0 nodal (17) + V0 origin (1+3=4) = 40.
        #     With max_stored_terms=42 (avail=2 < 4), the zero-record pre-charge trips required=4, available=2!
        b_peb = FakeWorkBudget()
        events_peb = []
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_peb:
            CORE.prepare_canonical_core(
                modal_plan, FakeYorkField((zero_f, zero_f, zero_f), zero_f),
                budget=b_peb, caps=_default_caps(max_stored_terms=42), progress=events_peb.append,
            )
        self.assertEqual((ctx_peb.exception.resource, ctx_peb.exception.required, ctx_peb.exception.available),
                         ("stored_terms", 4, 2))
        self.assertEqual(b_peb.counts["stored_values"], 40)
        self.assertEqual(events_peb[-1]["failure_result"]["current_field"], "V0")
        self.assertEqual(events_peb[-1]["failure_result"]["current_mode"], [0, 0])

        # Verify float-to-Fraction pre-charge inside _exact_metadata_tree (ops(2) + store(1)):
        w_meta = CORE._CoreWork(FakeWorkBudget(exact_products=1), _default_caps())
        with self.assertRaises(CORE.SpatialCanonicalCoreLimitError) as ctx_fops:
            CORE._exact_metadata_tree(0.25, w_meta, "test_float")
        self.assertEqual((ctx_fops.exception.resource, ctx_fops.exception.required, ctx_fops.exception.available),
                         ("exact_operations", 2, 1))

        core_zero = CORE.prepare_canonical_core(modal_plan, FakeYorkField((zero_f, zero_f, zero_f), zero_f),
                                                budget=FakeWorkBudget(), caps=_default_caps())
        self.assertEqual(
            core_zero["work"]["accounting_convention"],
            "logical_exact_operation_and_retained_entry_accounting_not_heap_memory_measurement",
        )
        self.assertGreater(core_zero["work"]["stored_terms_cumulative"], 300)


if __name__ == "__main__":
    unittest.main(verbosity=2)
