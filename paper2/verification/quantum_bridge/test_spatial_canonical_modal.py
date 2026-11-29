"""Stdlib-only synthetic unit tests for spatial_canonical_modal.py.

SYNTHETIC-ONLY VERIFICATION:
- Does NOT import or execute any real project module (no solid_harmonic_reference,
  spatial_canonical_sources, spatial_canonical_controls, or field/solver modules).
- Injects a tiny stdlib-only synthetic solid_harmonic_reference stub into
  sys.modules matching the exact Condon--Shortley convention and fischer_project
  interface of frozen 564d8a5e9216a572c8296940407846f84acec07d.
- Uses inline rational constant/linear/quadratic synthetic catalogs and a fake
  WorkBudget matching the frozen WorkBudget contract (including legal zero charges).
"""

from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
import json
from math import factorial
from pathlib import Path
import sys
from types import MappingProxyType, ModuleType
import unittest
from unittest import mock


# --- Stdlib-only synthetic stub matching solid_harmonic_reference contract ---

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


def _acc(out, key, val):
    nv = out.get(key, F(0)) + val
    if nv:
        out[key] = nv
    else:
        out.pop(key, None)


def _padd(a, b, factor=F(1), work=None):
    out = dict(a)
    for k, v in b.items():
        if work is not None:
            work.charge(1)
        _acc(out, k, factor * v)
        if work is not None:
            work.check(out)
    return out


def _pmul(a, b, work=None):
    if work is not None:
        work.charge(len(a) * len(b))
    out = {}
    for p, c in a.items():
        for q, d in b.items():
            _acc(out, (p[0] + q[0], p[1] + q[1], p[2] + q[2]), c * d)
            if work is not None:
                work.check(out)
    return out


def _pshift(poly, axis, factor=F(1)):
    out = {}
    for p, c in poly.items():
        q = list(p)
        q[axis] += 1
        out[tuple(q)] = factor * c
    return out


@lru_cache(maxsize=64)
def _stub_r2(k):
    num = factorial(k)
    return MappingProxyType({
        (2 * a, 2 * b, 2 * (k - a - b)): F(num, factorial(a) * factorial(b) * factorial(k - a - b))
        for a in range(k + 1) for b in range(k - a + 1)
    })


@lru_cache(maxsize=256)
def _stub_complex_solid(ell, m):
    if ell == m == 0:
        return MappingProxyType({(0, 0, 0): F(1)}), MappingProxyType({})
    if ell == m:
        re, im = _stub_complex_solid(m - 1, m - 1)
        fac = F(-(2 * m - 1))
        real = _padd(_pshift(re, 0, fac), _pshift(im, 1, -fac))
        imag = _padd(_pshift(im, 0, fac), _pshift(re, 1, fac))
    elif ell == m + 1:
        re, im = _stub_complex_solid(m, m)
        real, imag = _pshift(re, 2, F(2 * m + 1)), _pshift(im, 2, F(2 * m + 1))
    else:
        first, second = _stub_complex_solid(ell - 1, m), _stub_complex_solid(ell - 2, m)
        out = []
        for a, b in zip(first, second):
            num = _padd(_pshift(a, 2, F(2 * ell - 1)), _pmul(_stub_r2(1), b), F(-(ell + m - 1)))
            out.append({p: c / F(ell - m) for p, c in num.items()})
        real, imag = out
    return MappingProxyType(real), MappingProxyType(imag)


@lru_cache(maxsize=256)
def _stub_solid_harmonic(ell, m):
    if type(ell) is not int or ell < 0 or ell > STUB_MAX_ELL:
        raise ValueError("ell out of range")
    if type(m) is not int or abs(m) > ell:
        raise ValueError("m out of range")
    re, im = _stub_complex_solid(ell, abs(m))
    poly = im if m < 0 else re
    h = F(1, 2 * ell + 1) if m == 0 else F(factorial(ell + abs(m)), 2 * (2 * ell + 1) * factorial(ell - abs(m)))
    return StubSolidHarmonic(ell, m, poly, h)


def _odd_fact(n):
    res = 1
    for v in range(n, 0, -2):
        res *= v
    return res


@lru_cache(maxsize=4096)
def _sphere_avg(powers):
    if any(p % 2 for p in powers):
        return F(0)
    num = 1
    for p in powers:
        num *= _odd_fact(p - 1)
    return F(num, _odd_fact(sum(powers) + 1))


class _StubWork:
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
        return {
            "products_and_scatters": self.total,
            "peak_map_terms": self.peak_terms,
            "max_products": self.cap,
            "max_terms": self.term_cap,
        }


def _stub_fischer_project(poly, ell_max, *, max_products=5_000_000, max_terms=100_000, max_degree=STUB_MAX_DEGREE):
    if type(ell_max) is not int or not 0 <= ell_max <= STUB_MAX_ELL:
        raise ValueError("ell_max out of range")
    if type(max_degree) is not int or not 0 <= max_degree <= STUB_MAX_DEGREE:
        raise ValueError("max_degree out of range")
    if len(poly) > max_terms:
        raise ValueError("Polynomial exceeds max_terms")
    work = _StubWork(max_products, max_terms)
    clean = {}
    for p, c in poly.items():
        if sum(p) > max_degree:
            raise ValueError("Polynomial exceeds max_degree")
        if c:
            clean[p] = F(c)
    homogeneous = {}
    for p, c in clean.items():
        homogeneous.setdefault(sum(p), {})[p] = c
    coefficients, reconstructed = {}, {}
    for deg, src in sorted(homogeneous.items()):
        for ell in range(deg % 2, min(deg, ell_max) + 1, 2):
            k = (deg - ell) // 2
            for m in range(-ell, ell + 1):
                harm = _stub_solid_harmonic(ell, m)
                work.charge(len(src) * len(harm.polynomial))
                proj = F(0)
                for p, c in src.items():
                    for q, d in harm.polynomial.items():
                        proj += c * d * _sphere_avg((p[0] + q[0], p[1] + q[1], p[2] + q[2]))
                proj /= harm.norm_over_4pi
                if proj:
                    coefficients[ell, m, k] = proj
                    term = _pmul(_stub_r2(k), harm.polynomial, work)
                    reconstructed = _padd(reconstructed, term, proj, work)
                    work.check(coefficients)
    remainder = _padd(clean, reconstructed, F(-1), work)
    stats = {
        "ell_max": ell_max,
        "source_degree": max((sum(p) for p in clean), default=0),
        "source_terms": len(clean),
        "fischer_terms": len(coefficients),
        "remainder_terms": len(remainder),
        "all_m": True,
        "work": work.stats(),
    }
    if remainder:
        raise StubAngularSupportError(remainder, stats)
    return MappingProxyType(coefficients), stats


def _load_modal_module():
    stub_mod = ModuleType("solid_harmonic_reference")
    stub_mod.MAX_ELL = STUB_MAX_ELL
    stub_mod.MAX_DEGREE = STUB_MAX_DEGREE
    stub_mod.AngularSupportError = StubAngularSupportError
    stub_mod.solid_harmonic = _stub_solid_harmonic
    stub_mod.fischer_project = _stub_fischer_project
    sys.modules["solid_harmonic_reference"] = stub_mod

    mod_path = Path(__file__).resolve().with_name("spatial_canonical_modal.py")
    spec = importlib.util.spec_from_file_location("spatial_canonical_modal_under_test", mod_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


MODAL = _load_modal_module()


class FakeWorkBudget:
    """Matches frozen WorkBudget contract: nonnegative int charges including 0."""

    def __init__(self, exact_products=5_000_000, stored_values=1_000_000):
        self.limits = MappingProxyType({
            "exact_products": exact_products,
            "stored_values": stored_values,
        })
        self.counts = {"exact_products": 0, "stored_values": 0}
        self.zero_charges = 0

    def remaining(self, key):
        return self.limits[key] - self.counts[key]

    def charge(self, key, count=1):
        if type(count) is not int or count < 0:
            raise ValueError("work count must be a nonnegative integer")
        if count == 0:
            self.zero_charges += 1
        if count > self.remaining(key):
            raise RuntimeError("cumulative spherical work cap exceeded: " + key)
        self.counts[key] += count

    def snapshot(self):
        return {
            "counts": dict(self.counts),
            "limits": dict(self.limits),
            "provider_calls": 0,
            "exact_derivative_work_includes_upper_reservations": True,
            "provider_internal_work_not_inferred": True,
        }


def _freeze(val):
    if val is None or type(val) in (str, bool, int) or type(val) is F:
        return val
    if isinstance(val, Mapping):
        return MappingProxyType({k: _freeze(v) for k, v in val.items()})
    if isinstance(val, (tuple, list)):
        return tuple(_freeze(v) for v in val)
    return val


def _make_catalog(b1_by_index=None, *, beta=F(1), passed=True, labels=MODAL.LABELS,
                  production_targets_used=False, g_york_available=False):
    b1 = [({}, {}, {}) for _ in range(10)]
    if b1_by_index:
        for idx, vec in b1_by_index.items():
            b1[idx] = vec
    unavailable = {
        k: {"available": False, "value": None, "reason": "synthetic stub"}
        for k in ("g_York", "g_total", "kappa", "Ec", "gram_square_energy")
    }
    if g_york_available:
        unavailable["g_York"] = {"available": True, "value": F(1), "reason": "corrupted"}
    return _freeze({
        "passed": passed,
        "labels": labels,
        "gaussian_betas": {"basis": F(1, 2), "q": F(1, 2), "s": F(1, 2),
                           "b1": beta, "b1_qs": F(1), "raw_integrands": F(2)},
        "b1": b1,
        "records": {"passed": True, "checks": ()},
        "provenance": {"production_targets_used": production_targets_used},
        "unavailable": unavailable,
    })


def _default_caps(**overrides):
    caps = {
        "max_exact_operations": 500_000,
        "max_stored_terms": 100_000,
        "max_terms_per_poly": 10_000,
        "max_degree": 16,
        "max_coefficient_bits": 1024,
        "max_component_ell": 6,
        "max_scalar_ell": 6,
    }
    caps.update(overrides)
    return caps


def _assert_deeply_immutable_and_float_free(test_case, value, path="root"):
    if value is None or type(value) in (str, bool, int) or type(value) is F:
        return
    if type(value) is float:
        test_case.fail("Float forbidden in modal plan at " + path)
    if isinstance(value, Mapping):
        test_case.assertIs(type(value), MappingProxyType, f"Mutable mapping at {path}: {type(value)}")
        for k, v in value.items():
            _assert_deeply_immutable_and_float_free(test_case, k, path + ".<key>")
            _assert_deeply_immutable_and_float_free(test_case, v, f"{path}[{k!r}]")
        return
    if isinstance(value, (tuple, list)):
        test_case.assertIs(type(value), tuple, f"Mutable sequence at {path}: {type(value)}")
        for i, item in enumerate(value):
            _assert_deeply_immutable_and_float_free(test_case, item, f"{path}[{i}]")
        return
    test_case.fail(f"Unexpected type at {path}: {type(value)}")


class SpatialCanonicalModalTests(unittest.TestCase):
    """All green results are SYNTHETIC-ONLY (inline rational fixtures & stub harmonics)."""

    def test_01_hand_verified_constant_linear_quadratic_cancellations_and_norms(self):
        # E0 (0): constant (1, 0, 0) -> comp ell=0; X=x=-H_11 (ell=1); div=-2x=+2*H_11 (ell=1).
        # E1 (1): radial (x, y, z) -> comp ell=1; X=r^2=s*H_00 (ell=0, ell=2 cancels!); div=(3-2s)*H_00.
        # E2 (2): axial (0, 0, z) -> comp ell=1; X=z^2=(1/3)s*H_00 + (2/3)*H_20 (ell=2!); div=(1-2s/3)H_00 - (4/3)H_20.
        # B0 (5): rotational (-y, x, 0) -> comp ell=1; X=0 and div=0 (exact cancellation!).
        # B3 (8): quadratic (xy, 0, z^2) -> comp ell=2; X=x^2 y + z^3 and div have deg=3, scalar ell=3!
        # Remaining 5 slots (3, 4, 6, 7, 9): exact zero.
        cat = _make_catalog({
            0: ({(0, 0, 0): F(1)}, {}, {}),
            1: ({(1, 0, 0): F(1)}, {(0, 1, 0): F(1)}, {(0, 0, 1): F(1)}),
            2: ({}, {}, {(0, 0, 1): F(1)}),
            5: ({(0, 1, 0): F(-1)}, {(1, 0, 0): F(1)}, {}),
            8: ({(1, 1, 0): F(1)}, {}, {(0, 0, 2): F(1)}),
        })
        budget = FakeWorkBudget()
        events = []
        plan = MODAL.project_canonical_sources(cat, budget=budget, caps=_default_caps(), progress=events.append)

        self.assertTrue(plan["passed"])
        self.assertEqual(plan["labels"], MODAL.LABELS)
        self.assertEqual(plan["gaussian_beta"], F(1))
        self.assertEqual(len(plan["sources"]), 10)
        self.assertEqual(tuple(s["label"] for s in plan["sources"]), MODAL.LABELS)
        self.assertEqual(plan["support"]["nonzero_source_indices"], (0, 1, 2, 5, 8))
        self.assertEqual(plan["support"]["exact_zero_source_indices"], (3, 4, 6, 7, 9))

        # E0: constant (1,0,0)
        e0 = plan["sources"][0]
        self.assertEqual(e0["components"][0]["profiles"], MappingProxyType({(0, 0): MappingProxyType({0: F(1)})}))
        self.assertEqual(e0["components"][0]["max_ell"], 0)
        self.assertTrue(e0["components"][1]["exact_zero"] and e0["components"][2]["exact_zero"])
        self.assertEqual(e0["radial_dot"]["profiles"], MappingProxyType({(1, 1): MappingProxyType({0: F(-1)})}))
        self.assertEqual(e0["radial_dot"]["max_ell"], 1)
        self.assertEqual(e0["radial_dot"]["min_r_power"], 1)
        self.assertEqual(e0["divergence"]["profiles"], MappingProxyType({(1, 1): MappingProxyType({0: F(2)})}))

        # E1: radial (x,y,z) -> exact ell=2 cancellation in X and div!
        e1 = plan["sources"][1]
        self.assertEqual(e1["components"][0]["profiles"], MappingProxyType({(1, 1): MappingProxyType({0: F(-1)})}))
        self.assertEqual(e1["components"][1]["profiles"], MappingProxyType({(1, -1): MappingProxyType({0: F(-1)})}))
        self.assertEqual(e1["components"][2]["profiles"], MappingProxyType({(1, 0): MappingProxyType({0: F(1)})}))
        self.assertEqual(e1["radial_dot"]["profiles"], MappingProxyType({(0, 0): MappingProxyType({1: F(1)})}))
        self.assertEqual(e1["radial_dot"]["max_ell"], 0)
        self.assertEqual(e1["radial_dot"]["max_s_degree"], 1)
        self.assertEqual(e1["radial_dot"]["min_r_power"], 2)
        self.assertEqual(e1["divergence"]["profiles"], MappingProxyType({(0, 0): MappingProxyType({0: F(3), 1: F(-2)})}))

        # E2: axial (0,0,z) -> scalar quadrupole (2,0) from component dipole (1,0)
        e2 = plan["sources"][2]
        self.assertEqual(e2["support_summary"]["component_max_ell"], 1)
        self.assertEqual(e2["support_summary"]["scalar_max_ell"], 2)
        self.assertEqual(e2["radial_dot"]["profiles"][(0, 0)], MappingProxyType({1: F(1, 3)}))
        self.assertEqual(e2["radial_dot"]["profiles"][(2, 0)], MappingProxyType({0: F(2, 3)}))
        self.assertEqual(e2["divergence"]["profiles"][(0, 0)], MappingProxyType({0: F(1), 1: F(-2, 3)}))
        self.assertEqual(e2["divergence"]["profiles"][(2, 0)], MappingProxyType({0: F(-4, 3)}))

        # B0: rotational (-y,x,0) -> nonzero components, exact zero X and div!
        b0 = plan["sources"][5]
        self.assertFalse(b0["exact_zero"])
        self.assertEqual(b0["support_summary"]["component_max_ell"], 1)
        self.assertTrue(b0["radial_dot"]["exact_zero"])
        self.assertTrue(b0["divergence"]["exact_zero"])
        self.assertIsNone(b0["support_summary"]["scalar_max_ell"])

        # B3: quadratic (xy, 0, z^2) -> component max_ell=2, scalar max_ell=3!
        b3 = plan["sources"][8]
        self.assertEqual(b3["components"][0]["profiles"], MappingProxyType({(2, -2): MappingProxyType({0: F(1, 6)})}))
        self.assertEqual(b3["support_summary"]["component_max_ell"], 2)
        self.assertEqual(b3["support_summary"]["scalar_max_ell"], 3)
        self.assertEqual(b3["radial_dot"]["cartesian_degree"], 3)
        self.assertEqual(b3["divergence"]["cartesian_degree"], 3)
        self.assertEqual(plan["support"]["measured_component_max_ell"], 2)
        self.assertEqual(plan["support"]["measured_scalar_max_ell"], 3)

        # Independent closed-form check of all 4pi angular norms h_lm = norm_over_4pi.
        norms = plan["angular_norms_over_4pi"]
        self.assertEqual(norms[(0, 0)], F(1))
        self.assertEqual(norms[(1, 0)], F(1, 3))
        self.assertEqual(norms[(1, 1)], F(1, 3))
        self.assertEqual(norms[(1, -1)], F(1, 3))
        self.assertEqual(norms[(2, 0)], F(1, 5))
        self.assertEqual(norms[(2, -2)], F(12, 5))
        for (ell, m), h in norms.items():
            expected_h = F(1, 2 * ell + 1) if m == 0 else F(factorial(ell + abs(m)), 2 * (2 * ell + 1) * factorial(ell - abs(m)))
            self.assertEqual(h, expected_h)
            # Independent exact sphere average <H_lm^2> == h_lm:
            hpoly = _stub_solid_harmonic(ell, m).polynomial
            avg_sq = sum(
                (c * d * _sphere_avg((p[0] + q[0], p[1] + q[1], p[2] + q[2]))
                 for p, c in hpoly.items() for q, d in hpoly.items()),
                F(0),
            )
            self.assertEqual(avg_sq, h)

        # Deep immutability, float exclusion, JSON serialization (D3), M3/M4 disclosures, and unavailable outputs.
        _assert_deeply_immutable_and_float_free(self, plan)
        serialized = json.dumps(MODAL.modal_to_json(plan), allow_nan=False)
        self.assertGreater(len(serialized), 500)
        decoded = json.loads(serialized)
        self.assertIsInstance(decoded["angular_norms_over_4pi"], list)
        self.assertGreater(len(decoded["angular_norms_over_4pi"]), 0)
        self.assertEqual(decoded["provenance"]["modal_json_entry_list_fields"], ["angular_norms_over_4pi", "profiles"])
        # D3: mixed zero and nonzero components/scalars all serialize 'profiles' as JSON arrays ([] when empty).
        saw_empty_profile = False
        saw_nonempty_profile = False
        for src in decoded["sources"]:
            for entry in (*src["components"], src["divergence"], src["radial_dot"]):
                self.assertIsInstance(entry["profiles"], list)
                if entry["exact_zero"]:
                    self.assertEqual(entry["profiles"], [])
                    saw_empty_profile = True
                else:
                    self.assertGreater(len(entry["profiles"]), 0)
                    for mode_row in entry["profiles"]:
                        self.assertIsInstance(mode_row["key"], list)
                        self.assertIsInstance(mode_row["value"], list)
                    saw_nonempty_profile = True
        self.assertTrue(saw_empty_profile and saw_nonempty_profile)
        # M3/M4 metadata contracts.
        self.assertIs(plan["work"]["fischer_internal_bits_unchecked"], True)
        self.assertIs(plan["work"]["cap_adequacy_measured"], False)
        self.assertIn("r^(2L+2) G_{V,iLM}(r^2)", plan["consumer_contracts"]["core_pairing_over_8pi"])
        self.assertIn("v_{iLM}(r) := r^L G_{V,iLM}(r^2)", plan["consumer_contracts"]["core_pairing_over_8pi"])
        with self.assertRaises(TypeError):
            plan["passed"] = False
        with self.assertRaises(TypeError):
            plan["angular_norms_over_4pi"][(0, 0)] = F(99)
        with self.assertRaises(TypeError):
            plan["sources"][0]["components"][0]["profiles"][(0, 0)][0] = F(99)
        with self.assertRaises(TypeError):
            MODAL.modal_to_json(1.5)
        for key in ("g_York", "g_total", "kappa", "Ec", "gram_square_energy", "u4", "independent_H6", "four_graviton_amplitude"):
            self.assertIs(plan["unavailable"][key]["available"], False)
            self.assertIsNone(plan["unavailable"][key]["value"])

        # Progress stages emitted cleanly and WorkBudget charged for intermediate + retained terms.
        stages = [e["stage"] for e in events]
        self.assertEqual(stages[0], "spatial_canonical_modal_validated")
        self.assertEqual(stages.count("spatial_canonical_modal_source_projected"), 10)
        self.assertEqual(stages[-1], "spatial_canonical_modal_completed")
        self.assertGreater(plan["work"]["fischer_intermediate_terms_charged"], 0)
        self.assertGreater(plan["work"]["retained_modal_terms"], 0)
        self.assertGreater(budget.counts["exact_products"], 0)
        self.assertGreater(budget.counts["stored_values"], 0)

    def test_02_all_zero_catalog_retains_all_ten_slots_and_legal_zero_charges(self):
        cat = _make_catalog({})
        budget = FakeWorkBudget()
        plan = MODAL.project_canonical_sources(cat, budget=budget, caps=_default_caps(max_component_ell=0, max_scalar_ell=0))
        self.assertTrue(plan["passed"])
        self.assertEqual(len(plan["sources"]), 10)
        self.assertEqual(plan["support"]["nonzero_source_indices"], ())
        self.assertEqual(plan["support"]["exact_zero_source_indices"], tuple(range(10)))
        self.assertEqual(plan["angular_norms_over_4pi"], MappingProxyType({}))
        self.assertIsNone(plan["support"]["measured_component_max_ell"])
        self.assertIsNone(plan["support"]["measured_scalar_max_ell"])
        self.assertGreater(budget.zero_charges, 0)  # Legal zero charges preserved.
        _assert_deeply_immutable_and_float_free(self, plan)
        # D3: all-zero catalog serializes angular_norms_over_4pi and all 50 profiles as JSON arrays [].
        decoded = json.loads(json.dumps(MODAL.modal_to_json(plan), allow_nan=False))
        self.assertEqual(decoded["angular_norms_over_4pi"], [])
        self.assertIsInstance(decoded["angular_norms_over_4pi"], list)
        for src in decoded["sources"]:
            for entry in (*src["components"], src["divergence"], src["radial_dot"]):
                self.assertEqual(entry["profiles"], [])
                self.assertIsInstance(entry["profiles"], list)
        # Also verify empty inner radial-power map under 'profiles' serializes as [].
        self.assertEqual(
            MODAL.modal_to_json({"profiles": {(0, 0): {}}}),
            {"profiles": [{"key": [0, 0], "value": []}]},
        )

    def test_03_missing_support_distinguishes_component_and_scalar_bands(self):
        # (a) Component ell=2 rejected when max_component_ell=1 (even with max_scalar_ell=4).
        cat_comp = _make_catalog({0: ({(1, 1, 0): F(1)}, {}, {})})
        events = []
        with self.assertRaises(StubAngularSupportError) as ctx:
            MODAL.project_canonical_sources(
                cat_comp, budget=FakeWorkBudget(),
                caps=_default_caps(max_component_ell=1, max_scalar_ell=4),
                progress=events.append,
            )
        self.assertFalse(getattr(ctx.exception, "bounded_resource_failure", False))
        fail = events[-1]["failure_result"]
        self.assertEqual(fail["profile_kind"], "component_0")
        self.assertGreater(fail["remainder_terms"], 0)
        self.assertIs(fail["bounded_resource_failure"], False)

        # (b) Constant (1,0,0) passes max_component_ell=0, then rejects X=x (ell=1) under max_scalar_ell=0!
        cat_const = _make_catalog({0: ({(0, 0, 0): F(1)}, {}, {})})
        events2 = []
        with self.assertRaises(StubAngularSupportError):
            MODAL.project_canonical_sources(
                cat_const, budget=FakeWorkBudget(),
                caps=_default_caps(max_component_ell=0, max_scalar_ell=0),
                progress=events2.append,
            )
        self.assertEqual(events2[-1]["failure_result"]["profile_kind"], "radial_dot")

        # (c) Quadratic (xy, 0, z^2) passes max_component_ell=2, then rejects scalar ell=3 under max_scalar_ell=2!
        cat_quad = _make_catalog({8: ({(1, 1, 0): F(1)}, {}, {(0, 0, 2): F(1)})})
        events3 = []
        with self.assertRaises(StubAngularSupportError):
            MODAL.project_canonical_sources(
                cat_quad, budget=FakeWorkBudget(),
                caps=_default_caps(max_component_ell=2, max_scalar_ell=2),
                progress=events3.append,
            )
        self.assertEqual(events3[-1]["failure_result"]["source_label"], "B3")
        self.assertEqual(events3[-1]["failure_result"]["profile_kind"], "radial_dot")

        # (d) M2: b = (y^2, -xy, 0) has X = x*y^2 - x*y^2 = 0 and div(b) = -x = H_11.
        # Under max_component_ell=2, max_scalar_ell=0: components and zero radial_dot pass,
        # and rejection must be identified specifically as divergence AngularSupportError.
        cat_div_only = _make_catalog({2: ({(0, 2, 0): F(1)}, {(1, 1, 0): F(-1)}, {})})
        events4 = []
        with self.assertRaises(StubAngularSupportError) as ctx4:
            MODAL.project_canonical_sources(
                cat_div_only, budget=FakeWorkBudget(),
                caps=_default_caps(max_component_ell=2, max_scalar_ell=0),
                progress=events4.append,
            )
        self.assertEqual(ctx4.exception.remainder, MappingProxyType({(1, 0, 0): F(-1)}))
        fail4 = events4[-1]["failure_result"]
        self.assertEqual(fail4["source_label"], "E2")
        self.assertEqual(fail4["profile_kind"], "divergence")
        self.assertIs(fail4["bounded_resource_failure"], False)
        self.assertEqual(fail4["remainder_terms"], 1)
        rd_checks = [c for c in fail4["checks"] if c["name"] == "E2 radial_dot exact reconstruction"]
        self.assertEqual(len(rd_checks), 1)
        self.assertTrue(rd_checks[0]["passed"])
        self.assertEqual(rd_checks[0]["source_terms"], 0)
        # Confirm raising max_scalar_ell to 1 accepts with zero radial_dot and div = +1 * H_11.
        plan_div_ok = MODAL.project_canonical_sources(
            cat_div_only, budget=FakeWorkBudget(),
            caps=_default_caps(max_component_ell=2, max_scalar_ell=1),
        )
        self.assertTrue(plan_div_ok["sources"][2]["radial_dot"]["exact_zero"])
        self.assertEqual(
            plan_div_ok["sources"][2]["divergence"]["profiles"],
            MappingProxyType({(1, 1): MappingProxyType({0: F(1)})}),
        )

    def test_04_malformed_rates_types_catalog_and_caps_rejected(self):
        # Malformed Gaussian rates: float, bool, int, wrong Fraction, zero, negative.
        for bad_beta in (1.0, True, 1, F(2), F(0), F(-1), "1"):
            with self.subTest(bad_beta=bad_beta):
                with self.assertRaises(ValueError):
                    MODAL.project_canonical_sources(_make_catalog({}, beta=bad_beta), budget=FakeWorkBudget(), caps=_default_caps())

        # Malformed polynomial coefficients: float, nan, bool, int, str, explicit zero F(0).
        for bad_coeff, expected_exc in (
            (1.0, TypeError),
            (float("nan"), TypeError),
            (True, TypeError),
            (1, TypeError),
            ("1", TypeError),
            (F(0), ValueError),
        ):
            with self.subTest(bad_coeff=bad_coeff):
                cat = _make_catalog({0: ({(0, 0, 0): bad_coeff}, {}, {})})
                with self.assertRaises(expected_exc):
                    MODAL.project_canonical_sources(cat, budget=FakeWorkBudget(), caps=_default_caps())

        # Malformed powers: negative and bool.
        for bad_pow in ((-1, 0, 0), (True, 0, 0), (0, 0)):
            with self.subTest(bad_pow=bad_pow):
                cat = _make_catalog({0: ({bad_pow: F(1)}, {}, {})})
                with self.assertRaises(ValueError):
                    MODAL.project_canonical_sources(cat, budget=FakeWorkBudget(), caps=_default_caps())

        # Malformed catalog guards.
        with self.assertRaises(ValueError):
            MODAL.project_canonical_sources(_make_catalog({}, passed=False), budget=FakeWorkBudget(), caps=_default_caps())
        with self.assertRaises(ValueError):
            MODAL.project_canonical_sources(_make_catalog({}, labels=MODAL.LABELS[::-1]), budget=FakeWorkBudget(), caps=_default_caps())
        with self.assertRaises(ValueError):
            MODAL.project_canonical_sources(_make_catalog({}, production_targets_used=True), budget=FakeWorkBudget(), caps=_default_caps())
        with self.assertRaises(ValueError):
            MODAL.project_canonical_sources(_make_catalog({}, g_york_available=True), budget=FakeWorkBudget(), caps=_default_caps())

        # Malformed caps (bool, out-of-range, missing key) and non-callable progress.
        with self.assertRaises(ValueError):
            MODAL.project_canonical_sources(_make_catalog({}), budget=FakeWorkBudget(), caps=_default_caps(max_component_ell=True))
        with self.assertRaises(ValueError):
            MODAL.project_canonical_sources(_make_catalog({}), budget=FakeWorkBudget(), caps=_default_caps(max_degree=33))
        with self.assertRaises(TypeError):
            MODAL.project_canonical_sources(_make_catalog({}), budget=FakeWorkBudget(), caps=_default_caps(), progress="not-callable")

    def test_05_bounded_work_storage_degree_bits_and_callback_preservation(self):
        cat_quad = _make_catalog({0: ({(1, 1, 0): F(1)}, {}, {(0, 0, 2): F(1)})})

        # (a) Local exact_operations cap exhaustion (including inside fischer_project -> LimitError, NOT ValueError!).
        events = []
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_ops:
            MODAL.project_canonical_sources(
                cat_quad, budget=FakeWorkBudget(), caps=_default_caps(max_exact_operations=10), progress=events.append
            )
        self.assertTrue(ctx_ops.exception.bounded_resource_failure)
        self.assertEqual(ctx_ops.exception.resource, "exact_operations")
        self.assertTrue(events[-1]["failure_result"]["bounded_resource_failure"])
        self.assertEqual(events[-1]["failure_result"]["resource"]["name"], "exact_operations")

        # (b) Local stored_terms cap exhaustion -> LimitError, NOT ValueError!
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_st:
            MODAL.project_canonical_sources(cat_quad, budget=FakeWorkBudget(), caps=_default_caps(max_stored_terms=3))
        self.assertEqual(ctx_st.exception.resource, "stored_terms")

        # (c) Local max_terms_per_poly cap exhaustion during intermediate Fischer / polynomial ops.
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_tp:
            MODAL.project_canonical_sources(cat_quad, budget=FakeWorkBudget(), caps=_default_caps(max_terms_per_poly=1))
        self.assertIn(ctx_tp.exception.resource, ("terms_per_poly", "input_terms_per_poly"))

        # (d) Degree cap exceeded by derived radial_dot/divergence (deg 2 -> 3 > cap 2).
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_deg:
            MODAL.project_canonical_sources(cat_quad, budget=FakeWorkBudget(), caps=_default_caps(max_degree=2))
        self.assertEqual(ctx_deg.exception.resource, "degree")

        # (e) Coefficient bit cap exceeded.
        cat_big = _make_catalog({0: ({(0, 0, 0): F(1024)}, {}, {})})
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_bits:
            MODAL.project_canonical_sources(cat_big, budget=FakeWorkBudget(), caps=_default_caps(max_coefficient_bits=4))
        self.assertEqual(ctx_bits.exception.resource, "coefficient_bits")

        # (f) Shared WorkBudget exhaustion (exact_products and stored_values) never refunded.
        tight_ops = FakeWorkBudget(exact_products=8, stored_values=100_000)
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_sops:
            MODAL.project_canonical_sources(cat_quad, budget=tight_ops, caps=_default_caps())
        self.assertEqual(ctx_sops.exception.resource, "exact_operations")
        self.assertGreater(tight_ops.counts["exact_products"], 0)

        tight_store = FakeWorkBudget(exact_products=500_000, stored_values=3)
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_sst:
            MODAL.project_canonical_sources(cat_quad, budget=tight_store, caps=_default_caps())
        self.assertEqual(ctx_sst.exception.resource, "stored_terms")
        self.assertGreater(tight_store.counts["stored_values"], 0)

        # (g) Poisoned failure notification callback does NOT mask original LimitError.
        def poisoned_progress(ev):
            if ev.get("stage") == "spatial_canonical_modal_failure":
                raise RuntimeError("callback crash")
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError):
            MODAL.project_canonical_sources(
                cat_quad, budget=FakeWorkBudget(), caps=_default_caps(max_exact_operations=10),
                progress=poisoned_progress,
            )

    def test_06_fischer_internal_limits_and_corrupted_projection_rejected(self):
        # Single-term z^2 has len(poly)=1, passes input validation, then expands to 3 intermediate terms
        # {x^2, y^2, z^2} inside fischer_project when reconstructing r^2 and H_20 = (3z^2 - r^2)/2.
        cat_z2 = _make_catalog({0: ({}, {}, {(0, 0, 2): F(1)})})

        # (a) D1: Inside fischer_project: "Exact harmonic algebra exceeds max_products" -> LimitError.
        # copy_catalog_poly uses 2 ops and 1 stored term; remaining avail_ops=3 and proj_max_terms=10_000
        # are BOTH debited as conservative declared reservations (never refunded; observed peak untouched).
        budget_ops = FakeWorkBudget(exact_products=5, stored_values=100_000)
        events_ops = []
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_fops:
            MODAL.project_canonical_sources(
                cat_z2, budget=budget_ops, caps=_default_caps(), progress=events_ops.append
            )
        self.assertTrue(ctx_fops.exception.bounded_resource_failure)
        self.assertEqual(ctx_fops.exception.resource, "exact_operations")
        self.assertIsInstance(ctx_fops.exception.__cause__, ValueError)
        self.assertIn("exceeds max_products", str(ctx_fops.exception.__cause__))
        self.assertEqual(budget_ops.remaining("exact_products"), 0)
        self.assertEqual(budget_ops.counts["exact_products"], 5)
        self.assertEqual(budget_ops.counts["stored_values"], 1 + 10_000)
        w_ops = events_ops[-1]["failure_result"]["work"]
        self.assertEqual(w_ops["exact_operations_reserved"], budget_ops.counts["exact_products"])
        self.assertEqual(w_ops["stored_terms_cumulative"], budget_ops.counts["stored_values"])
        self.assertEqual(w_ops["fischer_failure_reserved_ops"], 3)
        self.assertEqual(w_ops["fischer_failure_reserved_terms"], 10_000)
        self.assertEqual(w_ops["fischer_peak_intermediate_terms"], 0)
        self.assertEqual(
            w_ops["fischer_failure_debit_policy"],
            "conservative_declared_ceiling_reservation_not_observed_count_or_heap_bound",
        )

        # (b) D1: Inside fischer_project: "Exact harmonic algebra exceeds max_terms" from local max_terms_per_poly=2.
        # copy_catalog_poly uses 2 ops, 1 stored term -> avail_ops=198, proj_max_terms=2; BOTH debited.
        budget_local_terms = FakeWorkBudget(exact_products=500_000, stored_values=100_000)
        events_lt = []
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_ft:
            MODAL.project_canonical_sources(
                cat_z2,
                budget=budget_local_terms,
                caps=_default_caps(max_terms_per_poly=2, max_exact_operations=200),
                progress=events_lt.append,
            )
        self.assertTrue(ctx_ft.exception.bounded_resource_failure)
        self.assertEqual(ctx_ft.exception.resource, "terms_per_poly")
        self.assertIsInstance(ctx_ft.exception.__cause__, ValueError)
        self.assertIn("exceeds max_terms", str(ctx_ft.exception.__cause__))
        self.assertEqual(budget_local_terms.counts["exact_products"], 200)
        self.assertEqual(budget_local_terms.counts["stored_values"], 3)
        w_lt = events_lt[-1]["failure_result"]["work"]
        self.assertEqual(w_lt["exact_operations_reserved"], 200)
        self.assertEqual(w_lt["stored_terms_cumulative"], 3)
        self.assertEqual(w_lt["fischer_failure_reserved_ops"], 198)
        self.assertEqual(w_lt["fischer_failure_reserved_terms"], 2)
        self.assertEqual(w_lt["fischer_peak_intermediate_terms"], 0)

        # (c) D1: Inside fischer_project: "Exact harmonic algebra exceeds max_terms" from tight shared stored_values.
        # copy_catalog_poly uses 2 ops, 1 stored term -> avail_ops=498, proj_max_terms=2; BOTH shared counters exhausted.
        budget_shared_terms = FakeWorkBudget(exact_products=500, stored_values=3)
        events_st = []
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_fst:
            MODAL.project_canonical_sources(
                cat_z2,
                budget=budget_shared_terms,
                caps=_default_caps(max_terms_per_poly=100),
                progress=events_st.append,
            )
        self.assertTrue(ctx_fst.exception.bounded_resource_failure)
        self.assertEqual(ctx_fst.exception.resource, "stored_terms")
        self.assertIsInstance(ctx_fst.exception.__cause__, ValueError)
        self.assertIn("exceeds max_terms", str(ctx_fst.exception.__cause__))
        self.assertEqual(budget_shared_terms.remaining("exact_products"), 0)
        self.assertEqual(budget_shared_terms.remaining("stored_values"), 0)
        w_st = events_st[-1]["failure_result"]["work"]
        self.assertEqual(w_st["exact_operations_reserved"], 500)
        self.assertEqual(w_st["stored_terms_cumulative"], 3)
        self.assertEqual(w_st["fischer_failure_reserved_ops"], 498)
        self.assertEqual(w_st["fischer_failure_reserved_terms"], 2)

        # (d) Independent exact Cartesian reconstruction rejects silently corrupted fischer_project output.
        cat_const = _make_catalog({0: ({(0, 0, 0): F(1)}, {}, {})})
        def corrupted_fischer(poly, ell_max, **kwargs):
            return MappingProxyType({(0, 0, 0): F(2)}), {
                "work": {"products_and_scatters": 1, "peak_map_terms": 1}
            }
        with mock.patch.object(MODAL, "fischer_project", side_effect=corrupted_fischer):
            with self.assertRaises(ValueError) as ctx_bad:
                MODAL.project_canonical_sources(cat_const, budget=FakeWorkBudget(), caps=_default_caps())
            self.assertIn("exact reconstruction", str(ctx_bad.exception))

    def test_07_freeze_identity_and_safety_large_fraction_hex_and_returned_bit_gate(self):
        # (a) D2: _freeze preserves identity on already deeply frozen modal maps (no uncharged copy),
        # yet still deeply freezes MappingProxyType containing nested mutable containers.
        frozen_inner = MappingProxyType({0: F(1, 2), 1: F(-3, 4)})
        frozen_profiles = MappingProxyType({(0, 0): frozen_inner})
        self.assertIs(MODAL._freeze(frozen_profiles), frozen_profiles)
        self.assertIs(MODAL._freeze(frozen_profiles)[(0, 0)], frozen_inner)

        nested_list = [1, 2]
        nested_dict = {"x": 3}
        tricky = MappingProxyType({"a": nested_list, "b": MappingProxyType({"c": nested_dict})})
        safe_frozen = MODAL._freeze(tricky)
        self.assertIsNot(safe_frozen, tricky)
        self.assertEqual(safe_frozen["a"], (1, 2))
        self.assertIs(type(safe_frozen["b"]["c"]), MappingProxyType)
        nested_list.append(99)
        nested_dict["x"] = 99
        self.assertEqual(safe_frozen["a"], (1, 2))
        self.assertEqual(safe_frozen["b"]["c"]["x"], 3)
        with self.assertRaises(TypeError):
            MODAL._freeze(MappingProxyType({"bad": 1.5}))

        # Verify project_canonical_sources preserves object identity of projected profiles (zero copy at _freeze)
        # and explicitly meters angular_norms_over_4pi storage in finalization.
        cat_const = _make_catalog({0: ({(0, 0, 0): F(1)}, {}, {})})
        captured_profiles = []
        orig_project_exact = MODAL._ModalWork.project_exact
        def spy_project_exact(work_self, poly, ell_max):
            prof, retained = orig_project_exact(work_self, poly, ell_max)
            captured_profiles.append(prof)
            return prof, retained
        budget_id = FakeWorkBudget()
        with mock.patch.object(MODAL._ModalWork, "project_exact", new=spy_project_exact):
            plan_id = MODAL.project_canonical_sources(cat_const, budget=budget_id, caps=_default_caps())
        returned_profiles = [
            entry["profiles"]
            for src in plan_id["sources"]
            for entry in (*src["components"], src["radial_dot"], src["divergence"])
        ]
        self.assertEqual(len(captured_profiles), 50)
        for built, returned in zip(captured_profiles, returned_profiles):
            self.assertIs(returned, built)
        # Tightening stored_values by 1 below the exact final total rejects at finalization (angular_norms copy).
        exact_storage = budget_id.counts["stored_values"]
        self.assertEqual(plan_id["work"]["stored_terms_cumulative"], exact_storage)
        events_fin = []
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_fin:
            MODAL.project_canonical_sources(
                cat_const,
                budget=FakeWorkBudget(exact_products=500_000, stored_values=exact_storage - 1),
                caps=_default_caps(),
                progress=events_fin.append,
            )
        self.assertEqual(ctx_fin.exception.resource, "stored_terms")
        self.assertEqual(events_fin[-1]["failure_result"]["phase"], "finalization")

        # (b) M1: 15,000-bit Fraction fraction_hex fallback under Python 3.12's ordinary 4,300-digit limit.
        self.assertEqual(sys.get_int_max_str_digits(), 4300)
        huge = F((1 << 15000) + 1, 3)
        self.assertEqual(huge.numerator.bit_length(), 15001)
        with self.assertRaises(ValueError):
            str(huge)
        cat_huge = _make_catalog({0: ({(0, 0, 0): huge}, {}, {})})
        plan_huge = MODAL.project_canonical_sources(
            cat_huge, budget=FakeWorkBudget(), caps=_default_caps(max_coefficient_bits=16384)
        )
        raw_json = json.dumps(MODAL.modal_to_json(plan_huge), allow_nan=False)
        parsed_huge = json.loads(raw_json)
        e0_json = parsed_huge["sources"][0]
        def decode_single_coeff(entry):
            self.assertEqual(len(entry["profiles"]), 1)
            val_rows = entry["profiles"][0]["value"]
            self.assertEqual(len(val_rows), 1)
            encoded = val_rows[0]["value"]
            self.assertIsInstance(encoded, dict)
            self.assertEqual(list(encoded.keys()), ["fraction_hex"])
            num_hex, den_hex = encoded["fraction_hex"]
            return F(int(num_hex, 16), int(den_hex, 16))
        self.assertEqual(decode_single_coeff(e0_json["components"][0]), huge)
        self.assertEqual(decode_single_coeff(e0_json["radial_dot"]), -huge)
        self.assertEqual(decode_single_coeff(e0_json["divergence"]), 2 * huge)

        # (c) M3: Oversized coefficient returned by fischer_project from tiny 1-bit input is rejected
        # by max_coefficient_bits; z^4 -> H_40 coeff 8/35 has denominator 35 (6 bits > 4).
        cat_z4 = _make_catalog({0: ({}, {}, {(0, 0, 4): F(1)})})
        events_bits = []
        with self.assertRaises(MODAL.SpatialCanonicalModalLimitError) as ctx_ret_bits:
            MODAL.project_canonical_sources(
                cat_z4,
                budget=FakeWorkBudget(),
                caps=_default_caps(max_component_ell=4, max_scalar_ell=5, max_degree=6, max_coefficient_bits=4),
                progress=events_bits.append,
            )
        self.assertTrue(ctx_ret_bits.exception.bounded_resource_failure)
        self.assertEqual(ctx_ret_bits.exception.resource, "coefficient_bits")
        self.assertEqual(ctx_ret_bits.exception.required, 6)
        self.assertEqual(ctx_ret_bits.exception.available, 4)
        self.assertIs(events_bits[-1]["failure_result"]["work"]["fischer_internal_bits_unchecked"], True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
