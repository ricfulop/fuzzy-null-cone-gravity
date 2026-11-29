"""Stdlib-only synthetic unit tests for repaired spatial_canonical_controls.py.

SYNTHETIC-ONLY TEST SUITE:
- Does NOT import or execute the real spatial_canonical_sources.py, field
  constructors, oracle preparation, real fixtures, quadratures, or solvers.
- Injects a stdlib-only stub module into sys.modules["spatial_canonical_sources"]
  and uses synthetic toy polynomials/matrices and a fake WorkBudget matching the
  frozen WorkBudget contract (including legal zero-count charges).
- Passing tests verify control-harness logic and failure-mode detection ONLY;
  they establish NO scientific, physical, or production-cap result.
"""

from collections.abc import Mapping
from fractions import Fraction as F
import importlib.util
import math
from pathlib import Path
import sys
import traceback
from types import MappingProxyType, ModuleType
import unittest


LABELS = tuple("E" + str(i) for i in range(5)) + tuple("B" + str(i) for i in range(5))
HARD_LIMITS = MappingProxyType({
    "max_exact_operations": 500_000_000,
    "max_stored_terms": 10_000_000,
    "max_terms_per_poly": 100_000,
    "max_degree": 64,
    "max_coefficient_bits": 16384,
})
SYNTHETIC_ORIG_GRAM_DIAG = (
    F(2), F(2), F(3), F(4), F(5),
    F(6), F(7), F(8), F(9), F(10),
)
SYNTHETIC_MIXED_RAW_U4 = tuple(F(11, 4) if i == 8 else F(0) for i in range(10))


class StubSpatialCanonicalLimitError(RuntimeError):
    bounded_resource_failure = True

    def __init__(self, resource, required, available):
        self.resource, self.required, self.available = resource, required, available
        super().__init__(f"Spatial canonical {resource}: requires {required}, available {available}")


def _stub_catalog_to_json(value):
    if isinstance(value, F):
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Mapping):
        if all(isinstance(k, str) for k in value):
            return {k: _stub_catalog_to_json(v) for k, v in value.items()}
        return [{"key": _stub_catalog_to_json(k), "value": _stub_catalog_to_json(v)} for k, v in value.items()]
    if isinstance(value, (tuple, list)):
        return [_stub_catalog_to_json(v) for v in value]
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported exact catalog metadata: " + type(value).__name__)


def _freeze(value):
    if value is None or type(value) in (str, bool, int) or isinstance(value, F):
        return value
    if isinstance(value, Mapping):
        return MappingProxyType({k: _freeze(v) for k, v in value.items()})
    if isinstance(value, (tuple, list)):
        return tuple(_freeze(v) for v in value)
    return value


class _StubDispatch:
    fn = None


def _dispatch_prepare(local, basis, *, budget, caps, progress=None):
    return _StubDispatch.fn(local, basis, budget=budget, caps=caps, progress=progress)


def _load_controls_module():
    stub_mod = ModuleType("spatial_canonical_sources")
    stub_mod.HARD_LIMITS = HARD_LIMITS
    stub_mod.LABELS = LABELS
    stub_mod.SpatialCanonicalLimitError = StubSpatialCanonicalLimitError
    stub_mod.catalog_to_json = _stub_catalog_to_json
    stub_mod.prepare_spatial_canonical = _dispatch_prepare
    sys.modules["spatial_canonical_sources"] = stub_mod
    controls_path = Path(__file__).resolve().with_name("spatial_canonical_controls.py")
    spec = importlib.util.spec_from_file_location("spatial_canonical_controls_under_test", controls_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CONTROLS = _load_controls_module()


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


def _zero_tensor():
    return [[{} for _ in range(3)] for _ in range(3)]


def _norm_poly(poly):
    out = {}
    for p, c in poly.items():
        v = F(c)
        if v:
            out[p] = v
    return out


def _make_synthetic_inputs(*, use_int_and_sparse_zeros=True):
    # Synthetic toy basis: E0..E4 even degree (0,2), B0..B4 odd degree (1,3).
    # Uses list containers, int coefficients, and explicit sparse zeros when enabled.
    basis = []
    for a in range(10):
        t = _zero_tensor()
        if a < 5:
            p = (2 * a, 0, 0) if a < 3 else (0, 2 * (a - 2), 0)
        else:
            k = a - 5
            p = (2 * k + 1, 0, 0) if k < 3 else (0, 2 * (k - 2) + 1, 0)
        if use_int_and_sparse_zeros and a in (0, 1, 8):
            t[0][0] = {p: 1, (0, 0, 2): 0}
        else:
            t[0][0] = {p: F(1)}
        basis.append(t)

    def _make_local(q_tensor, s_tensor, b1_vec):
        eye = [[{(0, 0, 0): F(1)} if i == j else {} for j in range(3)] for i in range(3)]
        gamma1 = [_zero_tensor() for _ in range(3)]
        return {
            "q": q_tensor,
            "s": s_tensor,
            "geometry": {
                "q": q_tensor,
                "metric": {0: eye, 1: q_tensor},
                "inverse": {0: eye, 1: q_tensor},
                "gamma": {1: gamma1},
                "E": {0: s_tensor, 1: _zero_tensor()},
                "b": {1: b1_vec},
                "gaussian_rates": {
                    "metric": {0: 0, 1: 1},
                    "inverse": {0: 0, 1: 1},
                    "gamma": {1: 1},
                    "E": {0: 1, 1: 2},
                    "b": {1: 2},
                },
            },
        }

    # For pure_momentum_axis: Q=0, S=E1 (slot 1), b1(Q,S)=0
    # For monopole_mixed: Q=E1 (slot 1), S=B3 (slot 8), b1(Q,S)=synthetic nonzero vector matching b1[8]
    mixed_b1_vec = [{(1, 0, 0): 3, (0, 0, 0): 0} if use_int_and_sparse_zeros else {(1, 0, 0): F(3)}, {}, {}]
    local_by_direction = {
        "pure_momentum_axis": _make_local(_zero_tensor(), basis[1], [{}, {}, {}]),
        "monopole_mixed": _make_local(basis[1], basis[8], mixed_b1_vec),
    }

    zero3 = [["0"] * 3 for _ in range(3)]
    axis3 = [["-1/2", "0", "0"], ["0", "-1/2", "0"], ["0", "0", "1"]]
    xz3 = [["0", "0", "1"], ["0", "0", "0"], ["1", "0", "0"]]
    gram_str = [[str(SYNTHETIC_ORIG_GRAM_DIAG[i]) if i == j else "0" for j in range(10)] for i in range(10)]
    norm_meta = {
        "gram_normalized": "multiply by pi^(3/2)",
        "g_bar_c_bar_g_raw_bar_g_york_bar": "multiply by pi^(3/2)/sqrt(2)",
    }
    fixture = {
        "schema": "spatial-canonical-held-out-reference-v1",
        "independent_spatial_canonical_result_established": False,
        "new_scientific_evaluation": False,
        "source": {
            "commit": "0" * 40,
            "path": "SYNTHETIC_ONLY",
            "run_id": "synthetic-test-run",
            "sha256": "a" * 64,
        },
        "directions": [
            {
                "name": "pure_momentum_axis",
                "labels_Eq_Bq_Es_Bs": [zero3, zero3, axis3, zero3],
                "canonical": {
                    "labels_Eq_Bq_Es_Bs": [zero3, zero3, axis3, zero3],
                    "normalization": norm_meta,
                    "q_coefficients": ["0"] * 10,
                    "s_coefficients": ["1" if i == 1 else "0" for i in range(10)],
                    "g_raw_bar": ["0"] * 10,
                    "gram_normalized": gram_str,
                },
            },
            {
                "name": "monopole_mixed",
                "labels_Eq_Bq_Es_Bs": [axis3, zero3, zero3, xz3],
                "canonical": {
                    "labels_Eq_Bq_Es_Bs": [axis3, zero3, zero3, xz3],
                    "normalization": norm_meta,
                    "q_coefficients": ["1" if i == 1 else "0" for i in range(10)],
                    "s_coefficients": ["1" if i == 8 else "0" for i in range(10)],
                    "g_raw_bar": [str(v) for v in SYNTHETIC_MIXED_RAW_U4],
                    "gram_normalized": gram_str,
                },
            },
        ],
    }
    return local_by_direction, basis, fixture


def _mat_mul(a, b):
    n, k_len, m = len(a), len(b), len(b[0])
    return [[sum((a[i][k] * b[k][j] for k in range(k_len)), F(0)) for j in range(m)] for i in range(n)]


def _mat_T(a):
    return [[a[j][i] for j in range(len(a))] for i in range(len(a[0]))]


def _ldl_exact(gram):
    n = len(gram)
    lower = [[F(i == j) for j in range(n)] for i in range(n)]
    diag = []
    for i in range(n):
        pivot = gram[i][i] - sum((lower[i][k] * lower[i][k] * diag[k] for k in range(i)), F(0))
        if pivot <= 0:
            raise ValueError("The full supplied basis Gram matrix is not positive definite")
        diag.append(pivot)
        for j in range(i + 1, n):
            total = sum((lower[j][k] * lower[i][k] * diag[k] for k in range(i)), F(0))
            lower[j][i] = (gram[j][i] - total) / pivot
    return lower, diag


def _poly_add(a, b, scale=F(1)):
    out = dict(a)
    for p, v in b.items():
        nv = out.get(p, F(0)) + scale * v
        if nv:
            out[p] = nv
        else:
            out.pop(p, None)
    return out


def _make_stub_compiler(fault=None, *, allow_bad_input=None):
    """Build a synthetic stub for prepare_spatial_canonical (no real compiler)."""
    base_local, base_basis, _ = _make_synthetic_inputs(use_int_and_sparse_zeros=False)
    orig_basis_norm = [[[_norm_poly(p) for p in row] for row in t] for t in base_basis]

    M_shear = [[F(i == j) for j in range(10)] for i in range(10)]
    M_shear[0][1] = F(1, 2)
    M_shear[7][8] = F(-1, 3)
    M_inv = [[F(i == j) for j in range(10)] for i in range(10)]
    M_inv[0][1] = F(-1, 2)
    M_inv[7][8] = F(1, 3)

    def _validate_poly(poly, label, caps, state, budget):
        if not isinstance(poly, Mapping):
            raise TypeError(label + " must be a sparse polynomial mapping")
        if len(poly) > caps["max_terms_per_poly"]:
            raise StubSpatialCanonicalLimitError("input_terms_per_poly", len(poly), caps["max_terms_per_poly"])
        need_ops = 2 * len(poly)
        avail_ops = min(caps["max_exact_operations"] - state["ops"], budget.remaining("exact_products"))
        if need_ops > avail_ops:
            raise StubSpatialCanonicalLimitError("exact_operations", need_ops, avail_ops)
        budget.charge("exact_products", need_ops)
        state["ops"] += need_ops
        out = {}
        for powers, coeff in poly.items():
            if not isinstance(powers, tuple) or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                only_bool_nonneg = (
                    allow_bad_input == "bool_power"
                    and isinstance(powers, tuple)
                    and len(powers) == 3
                    and all(isinstance(p, int) and p >= 0 for p in powers)
                    and any(type(p) is bool for p in powers)
                )
                if not only_bool_nonneg:
                    raise ValueError(label + " powers must be triples of nonnegative integers")
            if sum(powers) > caps["max_degree"]:
                raise StubSpatialCanonicalLimitError("degree", sum(powers), caps["max_degree"])
            if type(coeff) is not int and not isinstance(coeff, F):
                if not ((allow_bad_input == "nan" and type(coeff) is float and math.isnan(coeff))
                        or (allow_bad_input == "inf" and type(coeff) is float and math.isinf(coeff))):
                    raise TypeError("polynomial and matrix coefficients must be int or Fraction")
                coeff = F(0)
            c = F(coeff)
            bits = max(abs(c.numerator).bit_length(), c.denominator.bit_length())
            if bits > caps["max_coefficient_bits"]:
                raise StubSpatialCanonicalLimitError("coefficient_bits", bits, caps["max_coefficient_bits"])
            if c:
                avail_store = min(caps["max_stored_terms"] - state["store"], budget.remaining("stored_values"))
                if 1 > avail_store:
                    raise StubSpatialCanonicalLimitError("stored_terms", 1, avail_store)
                budget.charge("stored_values", 1)
                state["store"] += 1
                out[powers] = c
        return out

    def _validate_tensor(tensor, label, caps, state, budget):
        if not isinstance(tensor, (tuple, list)) or len(tensor) != 3 or any(
                not isinstance(row, (tuple, list)) or len(row) != 3 for row in tensor):
            raise ValueError(label + " must be a 3-by-3 polynomial tensor")
        return [[_validate_poly(p, label, caps, state, budget) for p in row] for row in tensor]

    def _work_snap(state, caps, budget):
        return {
            "exact_operations_reserved": state["ops"],
            "stored_terms_cumulative": state["store"],
            "caps": dict(caps),
            "shared": budget.snapshot(),
            "green_solves": 0,
            "field_evaluations": 0,
            "numerical_quadratures": 0,
            "geometry_rebuilds": 0,
            "production_targets_used": False,
        }

    def prepare(local, basis, *, budget, caps, progress=None):
        phase = "validation"
        state = None

        def emit(stage, **payload):
            if progress is not None:
                progress({"stage": stage, **_stub_catalog_to_json(payload)})

        try:
            for key, maximum in HARD_LIMITS.items():
                if type(caps[key]) is not int or not 1 <= caps[key] <= maximum:
                    raise ValueError(key + " must be a positive integer <= " + str(maximum))
            state = {"ops": 0, "store": 0}
            if fault is not None and callable(fault.get("before_work")):
                fault["before_work"](local, basis, budget, caps, state)
            if not isinstance(basis, (tuple, list)) or len(basis) != 10:
                raise ValueError("basis must supply exactly ten ordered raw tensor polynomials")
            q = _validate_tensor(local["q"], "Q", caps, state, budget)
            s = _validate_tensor(local["s"], "S", caps, state, budget)
            tensors = [_validate_tensor(t, LABELS[i], caps, state, budget) for i, t in enumerate(basis)]
            for i, tensor in enumerate(tensors):
                if not all(sum(p) % 2 == int(i >= 5) for row in tensor for poly in row for p in poly):
                    raise ValueError("Spatial canonical structural check failed: " + LABELS[i] + " parity block")
            geom = local["geometry"]
            e0 = _validate_tensor(geom["E"][0], "E0", caps, state, budget)
            if e0 != s:
                raise ValueError("Spatial canonical structural check failed: geometry E0 identity")
            rates = geom["gaussian_rates"]
            for fam, entries in (("metric", ((0, 0), (1, 1))), ("inverse", ((0, 0), (1, 1))),
                                 ("gamma", ((1, 1),)), ("E", ((0, 1), (1, 2))), ("b", ((1, 2),))):
                for n, exp in entries:
                    val = rates[fam][n]
                    if not ((type(val) is int or isinstance(val, F)) and val == exp):
                        if not ((allow_bad_input == "bool_rate" and fam == "gamma" and val is True)
                                or (allow_bad_input == "float_rate" and fam == "b" and type(val) is float and val == 2.0)):
                            raise ValueError("Spatial canonical structural check failed: Gaussian rate " + fam + str(n))
            gamma1_000 = _validate_poly(geom["gamma"][1][0][0][0], "Gamma1", caps, state, budget)
            if gamma1_000 != {}:
                raise ValueError("Spatial canonical structural check failed: Gamma1 metric anchor (0, 0, 0)")
            supplied_b = [_validate_poly(p, "supplied b1(Q,S)", caps, state, budget) for p in geom["b"][1]]

            checks = [{"name": "geometry E0 identity", "passed": True, "acceptance_required": True}]
            emit("spatial_canonical_geometry_checked", checks=checks, work=_work_snap(state, caps, budget))

            phase = "full_Gram_and_factorization"
            if tensors[4] == tensors[0]:
                raise ValueError("The full supplied basis Gram matrix is not positive definite")

            is_sheared = tensors[1] != orig_basis_norm[1]
            is_mixed = any(bool(p) for row in q for p in row)
            G_orig = [[SYNTHETIC_ORIG_GRAM_DIAG[i] if i == j else F(0) for j in range(10)] for i in range(10)]
            G_orig_inv = [[F(1) / SYNTHETIC_ORIG_GRAM_DIAG[i] if i == j else F(0) for j in range(10)] for i in range(10)]
            if is_sheared:
                G = _mat_mul(_mat_mul(_mat_T(M_shear), G_orig), M_shear)
                G_inv = _mat_mul(_mat_mul(M_inv, G_orig_inv), _mat_T(M_inv))
            else:
                G = G_orig
                G_inv = G_orig_inv
            lower, diag = _ldl_exact(G)

            q_orig = [F(1) if (is_mixed and i == 1) else F(0) for i in range(10)]
            s_orig = [F(1) if i == (8 if is_mixed else 1) else F(0) for i in range(10)]
            if is_sheared:
                q_coords = [sum((M_inv[i][j] * q_orig[j] for j in range(10)), F(0)) for i in range(10)]
                s_coords = [sum((M_inv[i][j] * s_orig[j] for j in range(10)), F(0)) for i in range(10)]
            else:
                q_coords, s_coords = q_orig, s_orig

            # Synthetic linear b1 and raw_integrands matching covector transform
            if not is_mixed:
                b1_orig = [[{}, {}, {}] for _ in range(10)]
                raw_poly_orig = [{} for _ in range(10)]
                raw_u4_orig = [F(0)] * 10
            else:
                b1_orig = [[{}, {}, {}] for _ in range(10)]
                b1_orig[7] = [{(0, 1, 0): F(5)}, {}, {}]
                b1_orig[8] = [{(1, 0, 0): F(3)}, {}, {}]
                raw_poly_orig = [{} for _ in range(10)]
                raw_poly_orig[8] = {(0, 0, 0): F(11, 2)}
                raw_u4_orig = list(SYNTHETIC_MIXED_RAW_U4)

            if is_sheared:
                b1 = []
                raw_polys = []
                for a in range(10):
                    vec = []
                    for comp in range(3):
                        acc = {}
                        for j in range(10):
                            if M_shear[j][a]:
                                acc = _poly_add(acc, b1_orig[j][comp], M_shear[j][a])
                        vec.append(acc)
                    b1.append(vec)
                    racc = {}
                    for j in range(10):
                        if M_shear[j][a]:
                            racc = _poly_add(racc, raw_poly_orig[j], M_shear[j][a])
                    raw_polys.append(racc)
                raw_u4 = [sum((M_shear[j][a] * raw_u4_orig[j] for j in range(10)), F(0)) for a in range(10)]
            else:
                b1, raw_polys, raw_u4 = b1_orig, raw_poly_orig, raw_u4_orig

            raw_beta2 = [F(2) * v for v in raw_u4]
            unavailable = {
                k: {"available": False, "value": None, "reason": "synthetic stub"}
                for k in ("g_York", "g_total", "kappa", "Ec", "gram_square_energy")
            }
            cat = {
                "passed": True,
                "labels": LABELS,
                "basis": tensors,
                "q": q,
                "s": s,
                "gram_bar": G,
                "gram_bar_inverse": G_inv,
                "gram_ldl": {"lower": lower, "diagonal": diag},
                "coordinates": {"q": q_coords, "s": s_coords},
                "b1": b1,
                "b1_qs": supplied_b,
                "raw_integrands": raw_polys,
                "raw_integrals_beta2": raw_beta2,
                "raw_integrals_U4": raw_u4,
                "gaussian_betas": {"basis": F(1, 2), "q": F(1, 2), "s": F(1, 2),
                                   "b1": F(1), "b1_qs": F(1), "raw_integrands": F(2)},
                "normalization": {
                    "gram_bar": "G/pi^(3/2)",
                    "raw_integrals_U4": "multiply by U4=pi^(3/2)/sqrt(2); U4 names a unit, not scalar u4",
                },
                "provenance": {"production_targets_used": False},
                "unavailable": unavailable,
                "records": {"passed": True, "checks": checks, "synthetic_int_meta": 42},
                "work": _work_snap(state, caps, budget),
            }
            frozen = _freeze(cat)
            if fault is not None and callable(fault.get("mutate_catalog")):
                frozen = fault["mutate_catalog"](cat, frozen, is_sheared=is_sheared, is_mixed=is_mixed)
            return frozen
        except Exception as exc:
            failure = {
                "phase": phase,
                "exception": type(exc).__name__,
                "message": str(exc),
                "traceback": traceback.format_exc(),
                "checks": [],
                "completed_sources": [],
                "work": None if state is None else _work_snap(state, caps, budget),
                "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
                "partial_catalog_returned": False,
            }
            if isinstance(exc, StubSpatialCanonicalLimitError):
                failure["resource"] = {"name": exc.resource, "required": exc.required, "available": exc.available}
            if fault is not None and callable(fault.get("mutate_failure")):
                fault["mutate_failure"](failure, exc, caps)
            try:
                emit("spatial_canonical_sources_failure", failure_result=failure)
            except Exception:
                pass
            raise

    return prepare


DEFAULT_CAPS = dict(HARD_LIMITS)
DEFAULT_CONTROL_CAPS = dict(CONTROLS.HARD_CONTROL_LIMITS)


class SpatialCanonicalControlsRepairTests(unittest.TestCase):
    """All passing results in this class are SYNTHETIC-ONLY (stubbed compiler)."""

    def _run_suite(self, *, fault=None, allow_bad_input=None, budget=None, caps=None, control_caps=None,
                   use_int_and_sparse_zeros=True, progress=None):
        local, basis, fixture = _make_synthetic_inputs(use_int_and_sparse_zeros=use_int_and_sparse_zeros)
        _StubDispatch.fn = _make_stub_compiler(fault=fault, allow_bad_input=allow_bad_input)
        return CONTROLS.run_spatial_canonical_controls(
            local, basis, fixture,
            budget=FakeWorkBudget() if budget is None else budget,
            caps=DEFAULT_CAPS if caps is None else caps,
            control_caps=DEFAULT_CONTROL_CAPS if control_caps is None else control_caps,
            progress=progress,
        )

    def test_01_synthetic_only_green_with_int_sparse_zero_inputs_and_zero_charges(self):
        budget = FakeWorkBudget()
        result = self._run_suite(budget=budget, use_int_and_sparse_zeros=True)
        self.assertTrue(result["passed"])
        work = result["records"]["work"]
        self.assertEqual(work["preparations_completed"], 4)
        self.assertEqual(work["preparations_attempted"], 30)
        self.assertEqual(work["expected_rejections_completed"], 42)
        self.assertGreater(budget.zero_charges, 0)  # Legal zero charges preserved.
        self.assertEqual(result["catalogues"]["monopole_mixed"]["records"]["synthetic_int_meta"], 42)
        row_by_name = {row["name"]: row for row in result["records"]["rows"]}
        for required_probe in (
            "nan coefficients rejected",
            "inf coefficients rejected",
            "bool powers rejected",
            "bool Gaussian rate rejected",
            "float Gaussian rate rejected",
            "monopole_mixed sheared recursively immutable catalogue",
        ):
            self.assertIn(required_probe, row_by_name)
        # Positive local vs shared attribution controls with adequate headroom.
        self.assertEqual(row_by_name["max_exact_operations rejection"]["expected_available"], 1)
        self.assertEqual(row_by_name["max_exact_operations rejection"]["expected_work_counter"], ["exact_operations_reserved", 0])
        self.assertEqual(row_by_name["max_stored_terms rejection"]["expected_available"], 0)
        self.assertEqual(row_by_name["max_stored_terms rejection"]["expected_work_counter"], ["stored_terms_cumulative", 1])
        self.assertEqual(row_by_name["shared exact_products enforced"]["expected_available"], 0)
        self.assertEqual(row_by_name["shared exact_products enforced"]["expected_work_counter"], ["exact_operations_reserved", 0])
        self.assertEqual(row_by_name["shared stored_values enforced"]["expected_available"], 0)
        self.assertEqual(row_by_name["shared stored_values enforced"]["expected_work_counter"], ["stored_terms_cumulative", 0])

    def test_02_A1_control_limit_error_preserved_through_reject(self):
        events = []
        tight = {**DEFAULT_CONTROL_CAPS, "max_preparation_attempts": 10}
        with self.assertRaises(CONTROLS.SpatialCanonicalControlLimitError) as ctx:
            self._run_suite(control_caps=tight, progress=events.append)
        self.assertTrue(getattr(ctx.exception, "bounded_resource_failure", False))
        self.assertIn("max_preparation_attempts", str(ctx.exception))
        exc_events = [e for e in events if e.get("stage") == "spatial_canonical_control_exception"]
        self.assertEqual(len(exc_events), 1)
        self.assertEqual(exc_events[0]["exception_result"]["exception"], "SpatialCanonicalControlLimitError")
        self.assertTrue(exc_events[0]["exception_result"]["bounded_resource_failure"])

    def test_03_A2_local_exact_ops_aborts_when_shared_headroom_exhausted(self):
        for target_remaining in (0, 1):
            with self.subTest(target_remaining=target_remaining):
                budget = FakeWorkBudget()
                local, basis, _ = _make_synthetic_inputs()
                h = CONTROLS._Controls(budget, DEFAULT_CAPS, DEFAULT_CONTROL_CAPS, None)
                h.group = "strict_inputs_geometry_and_resource_guards"

                # Drain shared exact_products right after dependent-basis probe fails.
                def drain_exact(failure, exc, caps):
                    if "not positive definite" in str(exc):
                        rem = budget.remaining("exact_products")
                        if rem > target_remaining:
                            budget.charge("exact_products", rem - target_remaining)

                _StubDispatch.fn = _make_stub_compiler(fault={"mutate_failure": drain_exact})
                with self.assertRaises(CONTROLS.SpatialCanonicalControlLimitError) as ctx:
                    CONTROLS._guards(h, local, basis)
                self.assertIn("real shared exact_products exhaustion", str(ctx.exception))
                self.assertFalse(any(r["name"] == "max_exact_operations rejection" for r in h.rows))

    def test_04_A2_local_stored_terms_aborts_when_shared_headroom_exhausted(self):
        for target_remaining in (0, 1):
            with self.subTest(target_remaining=target_remaining):
                budget = FakeWorkBudget()
                local, basis, _ = _make_synthetic_inputs()
                h = CONTROLS._Controls(budget, DEFAULT_CAPS, DEFAULT_CONTROL_CAPS, None)
                h.group = "strict_inputs_geometry_and_resource_guards"

                # Drain shared stored_values right after max_exact_operations probe fails.
                def drain_storage(failure, exc, caps):
                    if caps["max_exact_operations"] == 1:
                        rem = budget.remaining("stored_values")
                        if rem > target_remaining:
                            budget.charge("stored_values", rem - target_remaining)

                _StubDispatch.fn = _make_stub_compiler(fault={"mutate_failure": drain_storage})
                with self.assertRaises(CONTROLS.SpatialCanonicalControlLimitError) as ctx:
                    CONTROLS._guards(h, local, basis)
                self.assertIn("real shared stored_values exhaustion", str(ctx.exception))
                self.assertFalse(any(r["name"] == "max_stored_terms rejection" for r in h.rows))

    def test_05_A2_local_storage_rejects_zero_prior_stored_attribution(self):
        # Even with adequate shared headroom, a failure reporting 0 stored terms (not 1) must fail.
        def spoof_zero_storage(failure, exc, caps):
            if isinstance(exc, StubSpatialCanonicalLimitError) and exc.resource == "stored_terms" and caps["max_stored_terms"] == 1:
                failure["work"]["stored_terms_cumulative"] = 0
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_failure": spoof_zero_storage})
        self.assertIn("max_stored_terms rejection", str(ctx.exception))

    def test_06_A2_local_exact_ops_rejects_zero_available_attribution(self):
        def spoof_zero_avail(failure, exc, caps):
            if isinstance(exc, StubSpatialCanonicalLimitError) and exc.resource == "exact_operations" and caps["max_exact_operations"] == 1:
                failure["resource"]["available"] = 0
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_failure": spoof_zero_avail})
        self.assertIn("max_exact_operations rejection", str(ctx.exception))

    def test_07_A3_poly_sum_prospective_transient_cancellation_cap(self):
        caps = {**DEFAULT_CAPS, "max_terms_per_poly": 1}
        h = CONTROLS._Controls(FakeWorkBudget(), caps, DEFAULT_CONTROL_CAPS, None)
        a, b = (0, 0, 0), (1, 0, 0)
        # Three singletons: {a:1} + {b:1} + {b:-1} finishes at 1 term, transiently needs 2.
        with self.assertRaises(CONTROLS.SpatialCanonicalControlLimitError) as ctx:
            h.poly_sum(((F(1), {a: F(1)}), (F(1), {b: F(1)}), (F(-1), {b: F(1)})))
        self.assertIn("term cap exceeded", str(ctx.exception))
        # Updating the same key stays within cap 1 and cancels cleanly.
        self.assertEqual(h.poly_sum(((F(1), {a: F(1)}), (F(-1), {a: F(1)}))), {})
        self.assertEqual(h.poly_sum(((F(1), {a: F(1)}), (F(2), {a: F(1)}))), {a: F(3)})

    def test_08_B1_scaled_inverse_fails_independent_product(self):
        def double_inverse(cat, frozen, *, is_sheared, is_mixed):
            cat["gram_bar_inverse"] = [[F(2) * v for v in row] for row in cat["gram_bar_inverse"]]
            return _freeze(cat)
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": double_inverse})
        self.assertIn("independent Gram inverse product", str(ctx.exception))

    def test_09_B1_nonzero_upper_L_with_exact_LDLT_fails_upper_zero_check(self):
        # For Gbar_{00} = Gbar_{11} = 2: L_block=[[1,1],[-1,1]], D_block=[1,1] gives L D L^T == diag(2,2)
        # with unit diagonal and positive D, yet nonzero upper entry L[0][1] = 1.
        def non_triangular_L(cat, frozen, *, is_sheared, is_mixed):
            if not is_sheared:
                L = [list(row) for row in cat["gram_ldl"]["lower"]]
                D = list(cat["gram_ldl"]["diagonal"])
                L[0][1], L[1][0] = F(1), F(-1)
                D[0], D[1] = F(1), F(1)
                cat["gram_ldl"] = {"lower": L, "diagonal": D}
                return _freeze(cat)
            return frozen
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": non_triangular_L})
        self.assertIn("LDL upper zero (0, 1)", str(ctx.exception))

    def test_10_B1_coherent_basis_Q_S_replacement_fails_caller_anchor(self):
        def coherent_replace_s(cat, frozen, *, is_sheared, is_mixed):
            if not is_sheared and not is_mixed:
                # Replace slot 1 in basis and S coherently so internal span still holds.
                alt = [[{(2, 0, 0): F(7)} if (i, j) == (0, 0) else {} for j in range(3)] for i in range(3)]
                cat["basis"][1] = alt
                cat["s"] = alt
                return _freeze(cat)
            return frozen
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": coherent_replace_s})
        self.assertIn("caller s anchor", str(ctx.exception))

        def replace_unused_basis_slot(cat, frozen, *, is_sheared, is_mixed):
            if not is_sheared and not is_mixed:
                # Alter basis[0] (unused by Q=0, S=E1) so span and caller Q/S pass, catching caller basis anchor.
                cat["basis"][0] = [[{(0, 0, 0): F(9)} if (i, j) == (0, 0) else {} for j in range(3)] for i in range(3)]
                return _freeze(cat)
            return frozen
        with self.assertRaises(AssertionError) as ctx2:
            self._run_suite(fault={"mutate_catalog": replace_unused_basis_slot})
        self.assertIn("caller basis anchor (0, 0, 0)", str(ctx2.exception))

    def test_11_B1_identically_altered_b1_qs_fails_geometry_and_weighted_anchors(self):
        def alter_b1_qs(cat, frozen, *, is_sheared, is_mixed):
            if is_mixed:
                cat["b1_qs"] = [{(1, 0, 0): F(99)}, {}, {}]
                return _freeze(cat)
            return frozen
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": alter_b1_qs})
        self.assertIn("supplied geometry b1(Q,S) anchor", str(ctx.exception))

        # Separately test weighted-column anchor when expected_local is omitted.
        local, basis, _ = _make_synthetic_inputs()
        _StubDispatch.fn = _make_stub_compiler()
        h = CONTROLS._Controls(FakeWorkBudget(), DEFAULT_CAPS, DEFAULT_CONTROL_CAPS, None)
        h.group = "two_direction_raw_gram_span"
        good = h.prepare("mixed", local["monopole_mixed"], basis)
        mutated = dict(good)
        mutated["b1_qs"] = _freeze([{(1, 0, 0): F(99)}, {}, {}])
        with self.assertRaises(AssertionError) as ctx2:
            CONTROLS._catalog_checks(h, "mixed", _freeze(mutated))
        self.assertIn("weighted-column b1(Q,S)", str(ctx2.exception))

    def test_12_B2_bool_unit_coordinate_fails_schema_before_arithmetic(self):
        def bool_coord(cat, frozen, *, is_sheared, is_mixed):
            if not is_sheared and not is_mixed:
                cat["coordinates"]["s"][1] = True  # True == F(1) in Python!
                return _freeze(cat)
            return frozen
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": bool_coord})
        self.assertIn("exact numeric/polynomial output schema", str(ctx.exception))

        # Direct helper verification: same/poly_sum/multiply reject bool coercion.
        h = CONTROLS._Controls(FakeWorkBudget(), DEFAULT_CAPS, DEFAULT_CONTROL_CAPS, None)
        self.assertFalse(h.same(True, F(1)))
        self.assertFalse(h.same(1, F(1)))
        self.assertTrue(h.same(1, 1))
        with self.assertRaises(TypeError):
            h.poly_sum(((F(1), {(0, 0, 0): True}),))
        with self.assertRaises(TypeError):
            h.multiply(((F(1),),), ((True,),))

    def test_13_B2_bool_power_and_bool_coeff_in_polynomial_fail_schema(self):
        def bool_poly(cat, frozen, *, is_sheared, is_mixed):
            if not is_sheared and is_mixed:
                cat["b1"][8][0] = {(True, 0, 0): True}
                return _freeze(cat)
            return frozen
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": bool_poly})
        self.assertIn("exact numeric/polynomial output schema", str(ctx.exception))

        # Also verify h.polynomial and h.same directly reject (True,0,0) and explicit zero.
        h = CONTROLS._Controls(FakeWorkBudget(), DEFAULT_CAPS, DEFAULT_CONTROL_CAPS, None)
        self.assertFalse(h.same({(True, 0, 0): F(1)}, {(1, 0, 0): F(1)}))
        with self.assertRaises(AssertionError):
            h.polynomial("bool_power", {(True, 0, 0): F(1)}, {(1, 0, 0): F(1)})
        with self.assertRaises(AssertionError):
            h.polynomial("explicit_zero", {(0, 0, 0): F(0)}, {})

    def test_14_B2_added_negative_probes_catch_missing_compiler_rejections(self):
        for bad_mode, expected_row in (
            ("nan", "nan coefficients rejected"),
            ("inf", "inf coefficients rejected"),
            ("bool_power", "bool powers rejected"),
            ("bool_rate", "bool Gaussian rate rejected"),
            ("float_rate", "float Gaussian rate rejected"),
        ):
            with self.subTest(bad_mode=bad_mode):
                with self.assertRaises(AssertionError) as ctx:
                    self._run_suite(allow_bad_input=bad_mode)
                self.assertIn(expected_row, str(ctx.exception))

    def test_15_B3_sheared_only_list_row_rejected_in_integrity(self):
        def sheared_list_row(cat, frozen, *, is_sheared, is_mixed):
            if is_sheared and is_mixed:
                # Equal Fraction entries, but row 0 of gram_bar is a mutable list only on sheared return.
                mut = dict(frozen)
                rows = list(frozen["gram_bar"])
                rows[0] = list(rows[0])
                mut["gram_bar"] = tuple(rows)
                return MappingProxyType(mut)
            return frozen
        with self.assertRaises(AssertionError) as ctx:
            self._run_suite(fault={"mutate_catalog": sheared_list_row})
        self.assertIn("mutable container", str(ctx.exception))

    def test_16_B3_sheared_only_float_in_unchecked_location_rejected_in_integrity(self):
        def sheared_rogue_float(cat, frozen, *, is_sheared, is_mixed):
            if is_sheared and is_mixed:
                cat["records"]["unchecked_numeric_slot"] = 0.25
                return _freeze(cat)
            return frozen
        with self.assertRaises(ValueError) as ctx:
            self._run_suite(fault={"mutate_catalog": sheared_rogue_float})
        self.assertIn("Invalid floating metadata/catalogue entry", str(ctx.exception))


if __name__ == "__main__":
    unittest.main(verbosity=2)
