"""Bounded inline controls for exact spatial canonical source preparation.

run_spatial_canonical_controls(local_by_direction, basis, fixture, *,
    budget, caps, control_caps, progress=None)
returns JSON-only ``records`` and the two original immutable ``catalogues``.
Four successful preparations are intentional: original and sheared bases for
each supplied direction. No preparation, geometry, field, Green solve, target
load or numerical integration occurs at import. The fixture supplies held-out
raw U4 factors, Gram entries and coordinates only; its York/Ec fields are not
read as targets and never enter preparation.

All control_caps keys below are required. Compiler caps remain unchanged.
Auxiliary arithmetic/copy reservations also charge the caller's shared budget.
Completed attempts/comparison cells are reported separately from reservations;
failed operations never refund shared work. Metadata traversal and cumulative
ordinary evidence bytes have separate bounds. One best-effort exception event
repeats only already-bounded partial evidence, outside the ordinary byte pool;
its size is reported. Original exceptions survive notification failures.
"""

from collections.abc import Mapping
from fractions import Fraction as F
from hashlib import sha256
from types import MappingProxyType
import json
import math
import re
import traceback

from spatial_canonical_sources import (
    HARD_LIMITS, LABELS, SpatialCanonicalLimitError,
    catalog_to_json, prepare_spatial_canonical,
)


DIRECTIONS = ("pure_momentum_axis", "monopole_mixed")
GROUP_NAMES = (
    "two_direction_raw_gram_span",
    "parity_preserving_nonorthogonal_shear",
    "strict_inputs_geometry_and_resource_guards",
    "immutability_preservation_and_failure_provenance",
)
HARD_CONTROL_LIMITS = MappingProxyType({
    "max_preparation_attempts": 32,
    "max_expected_rejections": 48,
    "max_detail_rows": 10000,
    "max_auxiliary_exact_operations": 50_000_000,
    "max_auxiliary_stored_terms": 5_000_000,
    "max_traversal_nodes": 5_000_000,
    "max_evidence_bytes": 67_108_864,
})
_UNAVAILABLE = ("g_York", "g_total", "kappa", "Ec", "gram_square_energy")


class SpatialCanonicalControlLimitError(RuntimeError):
    """A local control or caller-shared resource ceiling was reached."""
    bounded_resource_failure = True


class _NotificationFailure(RuntimeError):
    pass


def _limits(values, limits, name):
    if not isinstance(values, Mapping) or set(values) != set(limits):
        raise ValueError(name+" must contain exactly its declared keys")
    for key, maximum in limits.items():
        if type(values[key]) is not int or not 1 <= values[key] <= maximum:
            raise ValueError(name+"."+key+" must be a positive bounded integer")
    return dict(values)


def _same_key(left, right):
    if isinstance(left, tuple) and isinstance(right, tuple):
        return len(left) == len(right) and all(_same_key(a, b) for a, b in zip(left, right))
    return type(left) is type(right) and left == right


def _raw_json(value):
    """Metadata conversion; large rationals use the compiler's hex format."""
    if isinstance(value, F):
        return catalog_to_json(value)
    if isinstance(value, Mapping):
        if all(isinstance(k, str) for k in value):
            return {k: _raw_json(v) for k, v in value.items()}
        return [{"key": _raw_json(k), "value": _raw_json(v)} for k, v in value.items()]
    if isinstance(value, (tuple, list)):
        return [_raw_json(v) for v in value]
    if type(value) is float:
        if not math.isfinite(value):
            raise ValueError("Nonfinite control evidence is forbidden")
        return value
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported control evidence type: "+type(value).__name__)


class _SharedLimitView:
    """A deliberate tighter view; successful charges still reach the caller."""
    def __init__(self, parent, resource):
        self.parent, self.resource = parent, resource

    def remaining(self, key):
        return 0 if key == self.resource else self.parent.remaining(key)

    def charge(self, key, count=1):
        if count > self.remaining(key):
            raise RuntimeError("deliberate shared control limit: "+key)
        self.parent.charge(key, count)

    def snapshot(self):
        value = self.parent.snapshot()
        return {**value, "deliberate_control_remaining_override": {self.resource: 0}}


class _Controls:
    def __init__(self, budget, caps, control_caps, progress):
        self.caps = _limits(caps, HARD_LIMITS, "caps")
        self.limits = _limits(control_caps, HARD_CONTROL_LIMITS, "control_caps")
        if progress is not None and not callable(progress):
            raise TypeError("progress must be callable")
        for method in ("remaining", "charge", "snapshot"):
            if not callable(getattr(budget, method, None)):
                raise TypeError("budget must expose the public WorkBudget contract")
        self.budget, self.progress = budget, progress
        self.initial_shared = budget.snapshot()
        self.group, self.phase = None, "input_validation"
        self.rows, self.groups, self.attempts = [], [], []
        self.catalogues, self.sheared = {}, {}
        self.expected_name = None
        self.preparations_attempted = self.preparations_completed = 0
        self.expected_rejections = self.comparison_cells_completed = 0
        self.aux_ops = self.aux_stored = self.traversal_nodes = self.evidence_bytes = 0
        self.compiler_events = self.failure_notifications = 0
        self.fingerprints = {}

    def count(self, attribute, key, amount=1):
        if type(amount) is not int or amount < 0:
            raise ValueError("Invalid control reservation")
        if getattr(self, attribute)+amount > self.limits[key]:
            raise SpatialCanonicalControlLimitError(key+" exceeded")
        setattr(self, attribute, getattr(self, attribute)+amount)

    def ops(self, amount):
        if self.aux_ops+amount > self.limits["max_auxiliary_exact_operations"]:
            raise SpatialCanonicalControlLimitError("auxiliary exact-operation cap exceeded")
        if amount > self.budget.remaining("exact_products"):
            raise SpatialCanonicalControlLimitError("caller shared exact_products exhausted")
        self.budget.charge("exact_products", amount)
        self.aux_ops += amount

    def store(self, amount):
        if self.aux_stored+amount > self.limits["max_auxiliary_stored_terms"]:
            raise SpatialCanonicalControlLimitError("auxiliary stored-term cap exceeded")
        if amount > self.budget.remaining("stored_values"):
            raise SpatialCanonicalControlLimitError("caller shared stored_values exhausted")
        self.budget.charge("stored_values", amount)
        self.aux_stored += amount

    def exact(self, value):
        if type(value) is not int and not isinstance(value, F):
            raise TypeError("Control arithmetic requires int/Fraction")
        value = F(value)
        if max(abs(value.numerator).bit_length(), value.denominator.bit_length()) > self.caps["max_coefficient_bits"]:
            raise SpatialCanonicalControlLimitError("auxiliary coefficient-bit cap exceeded")
        return value

    def parse(self, value):
        """Bound text before integer construction; no decimal exponents."""
        self.ops(1)
        if type(value) is int or isinstance(value, F):
            return self.exact(value)
        bits = self.caps["max_coefficient_bits"]
        if isinstance(value, Mapping) and set(value) == {"fraction_hex"}:
            parts = value["fraction_hex"]
            if not isinstance(parts, (list, tuple)) or len(parts) != 2:
                raise ValueError("Invalid fraction_hex shape")
            out = []
            for text in parts:
                if not isinstance(text, str) or len(text) > (bits+3)//4+3 or not re.fullmatch(r"-?0x[0-9a-fA-F]+", text):
                    raise ValueError("Invalid or oversized fraction_hex integer")
                out.append(int(text, 16))
            if out[1] <= 0:
                raise ValueError("Fraction denominator must be positive")
            return self.exact(F(*out))
        if not isinstance(value, str):
            raise TypeError("Held-out exact targets require rational strings")
        digits = (bits*30103+99999)//100000+1
        if len(value) > 2*digits+3 or not re.fullmatch(r"[+-]?[0-9]+(?:/[+]?[0-9]+)?", value):
            raise ValueError("Invalid or oversized rational integer string")
        out = []
        for part in value.split("/"):
            sign = -1 if part.startswith("-") else 1
            part = part.lstrip("+-")
            if len(part) > digits:
                raise ValueError("Oversized rational integer")
            number = 0
            for i in range(0, len(part), 256):
                chunk = part[i:i+256]
                number = number*10**len(chunk)+int(chunk)
                if number.bit_length() > bits:
                    raise SpatialCanonicalControlLimitError("held-out coefficient-bit cap exceeded")
            out.append(sign*number)
        if len(out) == 2 and out[1] <= 0:
            raise ValueError("Fraction denominator must be positive")
        return self.exact(F(*out))

    def walk(self, value, *, immutable=False, digest=None, depth=0, active=None):
        self.count("traversal_nodes", "max_traversal_nodes")
        if depth > 64:
            raise SpatialCanonicalControlLimitError("control metadata depth exceeds 64")
        active = set() if active is None else active
        container = isinstance(value, (Mapping, tuple, list))
        if container:
            if id(value) in active:
                raise ValueError("Cyclic control input/evidence")
            if immutable and not isinstance(value, (MappingProxyType, tuple)):
                raise AssertionError("Catalogue contains a mutable container")
            active.add(id(value))
            if digest is not None:
                digest.update((type(value).__name__+":"+str(len(value))+"{").encode())
            iterator = value.items() if isinstance(value, Mapping) else enumerate(value)
            for key, item in iterator:
                if isinstance(value, Mapping):
                    self.walk(key, immutable=immutable, digest=digest, depth=depth+1, active=active)
                self.walk(item, immutable=immutable, digest=digest, depth=depth+1, active=active)
            active.remove(id(value))
            if digest is not None:
                digest.update(b"}")
            return
        if isinstance(value, F):
            self.exact(value)
            token = "F:"+hex(value.numerator)+"/"+hex(value.denominator)
        elif type(value) is int:
            # Metadata integers may exceed polynomial bit limits only in hex evidence.
            if abs(value).bit_length() > HARD_LIMITS["max_coefficient_bits"]:
                raise ValueError("Oversized metadata integer")
            token = "I:"+hex(value)
        elif type(value) is float:
            if immutable or not math.isfinite(value):
                raise ValueError("Invalid floating metadata/catalogue entry")
            token = "D:"+value.hex()
        elif value is None or type(value) in (str, bool):
            token = json.dumps(value, ensure_ascii=True)
        else:
            raise TypeError("Unsupported input/evidence type: "+type(value).__name__)
        if len(token) > self.limits["max_evidence_bytes"]:
            raise SpatialCanonicalControlLimitError("individual metadata token exceeds evidence cap")
        if digest is not None:
            encoded = token.encode()
            digest.update(str(len(encoded)).encode()+b":"+encoded)

    def fingerprint(self, value):
        digest = sha256()
        self.walk(value, digest=digest)
        return digest.hexdigest()

    def emit(self, stage, **payload):
        event = {"stage": stage, "control_group": self.group, **payload}
        self.walk(event)
        encoded = _raw_json(event)
        size = len(json.dumps(encoded, ensure_ascii=True, separators=(",", ":"), allow_nan=False).encode())
        self.count("evidence_bytes", "max_evidence_bytes", size)
        if self.progress is not None:
            self.progress(encoded)

    def row(self, name, passed, **details):
        if len(self.rows) >= self.limits["max_detail_rows"]:
            raise SpatialCanonicalControlLimitError("detail-row cap exceeded")
        record = _raw_json({"name": name, "passed": bool(passed), "acceptance_required": True,
                            "group": self.group, **details})
        self.rows.append(record)
        self.emit("spatial_canonical_control_level_completed", level_result=record)
        if not passed:
            raise AssertionError("Spatial canonical control failed: "+name)
        return record

    def equal(self, name, actual, expected, **details):
        before = self.traversal_nodes
        self.walk(actual)
        self.walk(expected)
        self.ops(self.traversal_nodes-before+1)
        return self.row(name, self.same(actual, expected), actual=actual, expected=expected, **details)

    def same(self, actual, expected):
        # Fully visit matching containers instead of counting a short-circuit
        # equality as a completed comparison of all coefficients.
        if isinstance(actual, Mapping) and isinstance(expected, Mapping):
            matched = len(actual) == len(expected)
            self.store(len(expected))
            expected_keys = {key: key for key in expected}
            for key, value in actual.items():
                if key not in expected:
                    self.comparison_cells_completed += 1
                    matched = False
                else:
                    if not _same_key(key, expected_keys[key]):
                        matched = False
                    if not self.same(value, expected[key]):
                        matched = False
            for key in expected:
                if key not in actual:
                    self.comparison_cells_completed += 1
                    matched = False
            return matched
        if isinstance(actual, (tuple, list)) and isinstance(expected, (tuple, list)):
            matched = len(actual) == len(expected)
            for left, right in zip(actual, expected):
                if not self.same(left, right):
                    matched = False
            self.comparison_cells_completed += abs(len(actual)-len(expected))
            return matched
        self.comparison_cells_completed += 1
        return type(actual) is type(expected) and actual == expected

    def _poly_schema_errors(self, poly, side):
        self.count("traversal_nodes", "max_traversal_nodes")
        if not isinstance(poly, Mapping):
            return [{"side": side, "expected": "Mapping", "actual_type": type(poly).__name__}]
        errors = []
        for powers, value in poly.items():
            self.count("traversal_nodes", "max_traversal_nodes")
            if not isinstance(powers, tuple) or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                errors.append({"side": side, "expected": "int3_power", "actual_type": type(powers).__name__})
            elif type(value) is not F or not value:
                errors.append({"side": side, "powers": powers, "expected": "nonzero Fraction",
                               "actual_type": type(value).__name__})
            if len(errors) >= 16:
                break
        return errors

    def _record_schema_error(self, errors, counter, path, expected, value):
        counter[0] += 1
        if len(errors) < 16:
            errors.append({"path": path, "expected": expected, "actual_type": type(value).__name__})

    def _check_fraction(self, value, path, errors, counter):
        self.count("traversal_nodes", "max_traversal_nodes")
        if type(value) is not F:
            self._record_schema_error(errors, counter, path, "Fraction", value)
            return
        self.exact(value)

    def _check_exact_poly(self, poly, path, errors, counter):
        self.count("traversal_nodes", "max_traversal_nodes")
        if not isinstance(poly, Mapping):
            self._record_schema_error(errors, counter, path, "Mapping", poly)
            return
        for powers, value in poly.items():
            self.count("traversal_nodes", "max_traversal_nodes")
            if not isinstance(powers, tuple) or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                self._record_schema_error(errors, counter, path, "int3_power", powers)
                continue
            if sum(powers) > self.caps["max_degree"]:
                raise SpatialCanonicalControlLimitError("auxiliary polynomial degree cap exceeded")
            if type(value) is not F or not value:
                self._record_schema_error(errors, counter, path+"["+str(powers)+"]", "nonzero Fraction", value)
                continue
            self.exact(value)

    def validate_catalog_schema(self, name, catalog):
        errors, counter = [], [0]

        def check_matrix(mat, path):
            if not isinstance(mat, (tuple, list)) or len(mat) != 10 or any(
                    not isinstance(row, (tuple, list)) or len(row) != 10 for row in mat):
                self._record_schema_error(errors, counter, path, "10x10_matrix", mat)
                return
            for i in range(10):
                for j in range(10):
                    self._check_fraction(mat[i][j], path+str((i, j)), errors, counter)

        def check_vec(vec, length, path):
            if not isinstance(vec, (tuple, list)) or len(vec) != length:
                self._record_schema_error(errors, counter, path, "len_"+str(length)+"_vector", vec)
                return
            for i in range(length):
                self._check_fraction(vec[i], path+"["+str(i)+"]", errors, counter)

        def check_tensor(tensor, path):
            if not isinstance(tensor, (tuple, list)) or len(tensor) != 3 or any(
                    not isinstance(row, (tuple, list)) or len(row) != 3 for row in tensor):
                self._record_schema_error(errors, counter, path, "3x3_tensor", tensor)
                return
            for i in range(3):
                for j in range(3):
                    self._check_exact_poly(tensor[i][j], path+str((i, j)), errors, counter)

        if not isinstance(catalog, Mapping):
            self._record_schema_error(errors, counter, "catalog", "Mapping", catalog)
            return self.row(name+" exact numeric/polynomial output schema", False,
                            error_count=counter[0], sample_errors=errors)
        check_matrix(catalog.get("gram_bar"), "gram_bar")
        check_matrix(catalog.get("gram_bar_inverse"), "gram_bar_inverse")
        ldl = catalog.get("gram_ldl")
        if not isinstance(ldl, Mapping) or "lower" not in ldl or "diagonal" not in ldl:
            self._record_schema_error(errors, counter, "gram_ldl", "Mapping(lower,diagonal)", ldl)
        else:
            check_matrix(ldl["lower"], "gram_ldl.lower")
            check_vec(ldl["diagonal"], 10, "gram_ldl.diagonal")
        coords = catalog.get("coordinates")
        if not isinstance(coords, Mapping) or "q" not in coords or "s" not in coords:
            self._record_schema_error(errors, counter, "coordinates", "Mapping(q,s)", coords)
        else:
            check_vec(coords["q"], 10, "coordinates.q")
            check_vec(coords["s"], 10, "coordinates.s")
        check_vec(catalog.get("raw_integrals_beta2"), 10, "raw_integrals_beta2")
        check_vec(catalog.get("raw_integrals_U4"), 10, "raw_integrals_U4")
        betas = catalog.get("gaussian_betas")
        if not isinstance(betas, Mapping):
            self._record_schema_error(errors, counter, "gaussian_betas", "Mapping", betas)
        else:
            for key, value in betas.items():
                if type(key) is not str:
                    self._record_schema_error(errors, counter, "gaussian_betas.key", "str", key)
                else:
                    self._check_fraction(value, "gaussian_betas["+key+"]", errors, counter)
        check_tensor(catalog.get("q"), "q")
        check_tensor(catalog.get("s"), "s")
        basis_out = catalog.get("basis")
        if not isinstance(basis_out, (tuple, list)) or len(basis_out) != 10:
            self._record_schema_error(errors, counter, "basis", "10_tensors", basis_out)
        else:
            for a in range(10):
                check_tensor(basis_out[a], "basis["+str(a)+"]")
        b1_out = catalog.get("b1")
        if not isinstance(b1_out, (tuple, list)) or len(b1_out) != 10:
            self._record_schema_error(errors, counter, "b1", "10_vectors", b1_out)
        else:
            for a in range(10):
                if not isinstance(b1_out[a], (tuple, list)) or len(b1_out[a]) != 3:
                    self._record_schema_error(errors, counter, "b1["+str(a)+"]", "3_vector", b1_out[a])
                else:
                    for i in range(3):
                        self._check_exact_poly(b1_out[a][i], "b1["+str(a)+"]["+str(i)+"]", errors, counter)
        b1_qs = catalog.get("b1_qs")
        if not isinstance(b1_qs, (tuple, list)) or len(b1_qs) != 3:
            self._record_schema_error(errors, counter, "b1_qs", "3_vector", b1_qs)
        else:
            for i in range(3):
                self._check_exact_poly(b1_qs[i], "b1_qs["+str(i)+"]", errors, counter)
        raws = catalog.get("raw_integrands")
        if not isinstance(raws, (tuple, list)) or len(raws) != 10:
            self._record_schema_error(errors, counter, "raw_integrands", "10_polys", raws)
        else:
            for a in range(10):
                self._check_exact_poly(raws[a], "raw_integrands["+str(a)+"]", errors, counter)
        return self.row(name+" exact numeric/polynomial output schema", counter[0] == 0,
                        error_count=counter[0], sample_errors=errors)

    def normalize_poly(self, value):
        if not isinstance(value, Mapping):
            raise TypeError("Caller polynomial must be a sparse mapping")
        self.ops(2*len(value))
        self.store(len(value))
        out = {}
        for powers, coefficient in value.items():
            if not isinstance(powers, tuple) or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                raise ValueError("Caller polynomial powers must be triples of nonnegative integers")
            if sum(powers) > self.caps["max_degree"]:
                raise SpatialCanonicalControlLimitError("auxiliary polynomial degree cap exceeded")
            coeff = self.exact(coefficient)
            if coeff:
                if powers not in out and len(out) >= self.caps["max_terms_per_poly"]:
                    raise SpatialCanonicalControlLimitError("auxiliary polynomial term cap exceeded")
                out[powers] = coeff
        return out

    def polynomial(self, name, actual, expected, **details):
        schema_errors = self._poly_schema_errors(actual, "actual")+self._poly_schema_errors(expected, "expected")
        if schema_errors:
            return self.row(name, False, schema_errors=schema_errors, **details)
        self.ops(len(actual)+len(expected)+1)
        self.store(len(actual)+len(expected))  # Conservative union/key-copy reservation.
        keys = set(actual) | set(expected)
        mismatches = []
        for key in sorted(keys):
            self.comparison_cells_completed += 1
            if actual.get(key, F(0)) != expected.get(key, F(0)):
                mismatches.append({"powers": key, "actual": actual.get(key, F(0)),
                                   "expected": expected.get(key, F(0))})
        return self.row(name, actual == expected, actual_terms=len(actual), expected_terms=len(expected),
                        compared_coefficients=len(keys), mismatches=mismatches, **details)

    def poly_sum(self, terms):
        self.store(20)  # At most ten (factor, polynomial) operand pairs.
        terms = tuple(terms)
        if len(terms) > 10:
            raise ValueError("Control polynomial linear combinations are limited to ten inputs")
        self.ops(sum(2*len(poly) for _, poly in terms))
        self.store(sum(len(poly) for _, poly in terms))
        out = {}
        for factor, poly in terms:
            factor = self.exact(factor)
            for powers, value in poly.items():
                if not isinstance(powers, tuple) or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
                    raise ValueError("Auxiliary polynomial powers must be triples of nonnegative integers")
                if sum(powers) > self.caps["max_degree"]:
                    raise SpatialCanonicalControlLimitError("auxiliary polynomial degree cap exceeded")
                total = self.exact(out.get(powers, F(0))+self.exact(factor*self.exact(value)))
                if total:
                    if powers not in out and len(out) >= self.caps["max_terms_per_poly"]:
                        raise SpatialCanonicalControlLimitError("auxiliary polynomial term cap exceeded")
                    out[powers] = total
                else:
                    out.pop(powers, None)
        return out

    def multiply(self, left, right):
        n, inner, m = len(left), len(right), len(right[0])
        self.ops(2*n*inner*m)
        self.store(2*n*m)  # Temporary dense rows and immutable rational-cell copies.
        out = []
        for i in range(n):
            row = []
            for j in range(m):
                value = F(0)
                for k in range(inner):
                    value = self.exact(value+self.exact(self.exact(left[i][k])*self.exact(right[k][j])))
                row.append(value)
            out.append(tuple(row))
        return tuple(out)

    def transpose(self, value):
        self.store(sum(map(len, value)))
        return tuple(tuple(row[i] for row in value) for i in range(len(value[0])))

    def vector(self, matrix, vector):
        self.store(len(vector))
        column = tuple((value,) for value in vector)
        result = self.multiply(matrix, column)
        self.store(len(result))
        return tuple(row[0] for row in result)

    def patch(self, value, path, replacement):
        if not path:
            return replacement
        self.store(len(value))
        out = dict(value) if isinstance(value, Mapping) else list(value)
        out[path[0]] = self.patch(value[path[0]], path[1:], replacement)
        return out

    def snapshot(self):
        compiler = [attempt["compiler_work"] for attempt in self.attempts if attempt["compiler_work"] is not None]
        return {"preparations_attempted": self.preparations_attempted,
            "preparations_completed": self.preparations_completed,
            "expected_rejections_completed": self.expected_rejections,
            "comparison_cells_completed": self.comparison_cells_completed,
            "auxiliary_exact_operations_reserved": self.aux_ops,
            "auxiliary_stored_slots_cumulative": self.aux_stored,
            "compiler_exact_operations_reserved": sum(x["exact_operations_reserved"] for x in compiler),
            "compiler_stored_terms_cumulative": sum(x["stored_terms_cumulative"] for x in compiler),
            "compiler_attempts_with_work_record": len(compiler),
            "compiler_events": self.compiler_events, "failure_notifications": self.failure_notifications,
            "traversal_nodes": self.traversal_nodes, "ordinary_evidence_bytes": self.evidence_bytes,
            "caps": dict(self.limits), "compiler_caps": dict(self.caps),
            "shared_initial": self.initial_shared, "shared_now": self.budget.snapshot(),
            "reservations_are_not_completed_CPU_operations": True,
            "auxiliary_storage_includes_conservative_container_slot_copies": True,
            "metadata_bytes_and_traversal_are_separate_from_shared_exact_counters": True,
            "green_solves": 0, "field_evaluations": 0, "numerical_quadratures": 0,
            "geometry_rebuilds": 0, "fixture_used_as_preparation_input": False}

    def prepare(self, name, local, basis, *, caps=None, budget=None, throw_stage=None):
        self.count("preparations_attempted", "max_preparation_attempts")
        attempt = {"name": name, "group": self.group, "expected_rejection": self.expected_name is not None,
            "expected_rejection_name": self.expected_name, "completed": False,
            "compiler_work": None, "failure_result": None, "notification_failure_injected": False,
            "shared_before": self.budget.snapshot()}
        self.attempts.append(attempt)

        def forward(event):
            self.compiler_events += 1
            if isinstance(event.get("work"), Mapping):
                attempt["compiler_work"] = event["work"]
            if event.get("stage") == "spatial_canonical_sources_failure":
                self.failure_notifications += 1
                attempt["failure_result"] = event["failure_result"]
                attempt["compiler_work"] = event["failure_result"]["work"]
            self.emit("spatial_canonical_control_compiler_event", attempt=name,
                expected_rejection=self.expected_name is not None,
                expected_rejection_name=self.expected_name, compiler_event=event)
            if event.get("stage") == throw_stage:
                attempt["notification_failure_injected"] = True
                raise _NotificationFailure("intentional control notification failure")

        try:
            value = prepare_spatial_canonical(local, basis, budget=self.budget if budget is None else budget,
                caps=self.caps if caps is None else caps, progress=forward)
            attempt["compiler_work"] = _raw_json(value["work"])
            attempt["completed"] = True
            self.preparations_completed += 1
            return value
        finally:
            attempt["shared_after"] = self.budget.snapshot()

    def reject(self, name, action, kind, fragment, *, phase=None, resource=None,
               available=None, work_counter=None, preparation=True):
        if self.expected_rejections >= self.limits["max_expected_rejections"]:
            raise SpatialCanonicalControlLimitError("expected-rejection cap exceeded")
        previous = self.expected_name
        self.expected_name = name
        before = len(self.attempts)
        try:
            try:
                action()
            except SpatialCanonicalControlLimitError:
                raise
            except Exception as exc:
                failure = self.attempts[-1]["failure_result"] if preparation and len(self.attempts) > before else None
                matched = type(exc) is kind and fragment in str(exc)
                if preparation:
                    matched = matched and failure is not None and failure["phase"] == phase
                    matched = matched and failure["exception"] == kind.__name__ and bool(failure["traceback"])
                    matched = matched and failure["partial_catalog_returned"] is False
                if resource is not None:
                    res = failure.get("resource") if isinstance(failure, Mapping) else None
                    matched = matched and failure is not None and failure.get("bounded_resource_failure") is True
                    matched = matched and isinstance(res, Mapping) and res.get("name") == resource
                    matched = matched and type(res.get("required")) is int and type(res.get("available")) is int
                    matched = matched and res["required"] > res["available"]
                    if available is not None:
                        matched = matched and res["available"] == available
                    if work_counter is not None:
                        counter_key, expected_count = work_counter
                        work_map = failure.get("work") if isinstance(failure, Mapping) else None
                        matched = matched and isinstance(work_map, Mapping)
                        matched = matched and type(work_map.get(counter_key)) is int
                        matched = matched and work_map[counter_key] == expected_count
                if matched:
                    self.expected_rejections += 1
                self.row(name, matched, expected_rejection=True, expected_exception=kind.__name__,
                    actual_exception=type(exc).__name__, expected_message_fragment=fragment, message=str(exc),
                    expected_phase=phase, actual_phase=None if failure is None else failure["phase"],
                    expected_resource=resource, expected_available=available,
                    expected_work_counter=None if work_counter is None else list(work_counter),
                    failure_result=failure)
            else:
                self.row(name, False, expected_rejection=True, message="required rejection did not occur")
        finally:
            self.expected_name = previous


def _fixture(h, fixture):
    if not isinstance(fixture, Mapping) or fixture.get("schema") != "spatial-canonical-held-out-reference-v1":
        raise ValueError("Unsupported spatial canonical held-out fixture schema")
    directions = fixture.get("directions")
    if not isinstance(directions, (tuple, list)) or len(directions) != 2 or any(not isinstance(x, Mapping) for x in directions):
        raise ValueError("Fixture must contain exactly two direction records")
    if {x.get("name") for x in directions} != set(DIRECTIONS):
        raise ValueError("Fixture direction labels must be unique and complete")
    source = fixture.get("source")
    if not isinstance(source, Mapping) or any(not isinstance(source.get(k), str) or not source[k] for k in ("commit", "path", "run_id", "sha256")):
        raise ValueError("Fixture source provenance is incomplete")
    if not re.fullmatch(r"[0-9a-f]{64}", source["sha256"]):
        raise ValueError("Fixture source SHA256 must be a lowercase digest")
    if fixture.get("independent_spatial_canonical_result_established") is not False or fixture.get("new_scientific_evaluation") is not False:
        raise ValueError("Held-out fixture must not declare new spatial acceptance")
    targets = {}
    h.store(27)
    zero = [[F(0) for _ in range(3)] for _ in range(3)]
    axis = [[F(-1, 2), F(0), F(0)], [F(0), F(-1, 2), F(0)], [F(0), F(0), F(1)]]
    xz = [[F(0), F(0), F(1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]]
    for record in directions:
        name, canonical = record["name"], record.get("canonical")
        if not isinstance(canonical, Mapping):
            raise ValueError("Fixture canonical entry must be a mapping")
        units = canonical.get("normalization", {})
        if units.get("gram_normalized") != "multiply by pi^(3/2)" or units.get("g_bar_c_bar_g_raw_bar_g_york_bar") != "multiply by pi^(3/2)/sqrt(2)":
            raise ValueError("Fixture Gram/U4 normalization mismatch")
        labels = record.get("labels_Eq_Bq_Es_Bs")
        if labels != canonical.get("labels_Eq_Bq_Es_Bs") or not isinstance(labels, (list, tuple)) or len(labels) != 4:
            raise ValueError("Fixture physical direction labels disagree")
        parsed_labels = []
        for matrix in labels:
            if not isinstance(matrix, (list, tuple)) or len(matrix) != 3 or any(not isinstance(row, (list, tuple)) or len(row) != 3 for row in matrix):
                raise ValueError("Fixture direction labels require four 3-by-3 matrices")
            h.store(9)
            parsed_labels.append([[h.parse(v) for v in row] for row in matrix])
        expected_labels = [zero, zero, axis, zero] if name == DIRECTIONS[0] else [axis, zero, zero, xz]
        h.ops(36)
        if parsed_labels != expected_labels:
            raise ValueError("Fixture direction name and physical labels disagree")
        target = {}
        for key in ("q_coefficients", "s_coefficients", "g_raw_bar"):
            values = canonical.get(key)
            if not isinstance(values, (tuple, list)) or len(values) != 10:
                raise ValueError("Fixture "+key+" must contain ten entries")
            h.store(10)
            target[key] = tuple(h.parse(v) for v in values)
        gram = canonical.get("gram_normalized")
        if not isinstance(gram, (list, tuple)) or len(gram) != 10 or any(not isinstance(row, (list, tuple)) or len(row) != 10 for row in gram):
            raise ValueError("Fixture Gram must be the complete 10-by-10 matrix")
        h.store(100)
        target["gram_normalized"] = tuple(tuple(h.parse(v) for v in row) for row in gram)
        qslot, sslot = (None, 1) if name == DIRECTIONS[0] else (1, 8)
        h.ops(20)
        h.store(20)
        if target["q_coefficients"] != tuple(F(i == qslot) for i in range(10)) or target["s_coefficients"] != tuple(F(i == sslot) for i in range(10)):
            raise ValueError("Fixture coordinates disagree with the declared raw basis labels")
        targets[name] = target
    return targets


def _matrix_checks(h, prefix, actual, expected):
    if len(actual) != 10 or any(len(row) != 10 for row in actual):
        h.row(prefix+" complete shape", False)
    for i in range(10):
        for j in range(10):
            h.equal(prefix+" "+str((i, j)), actual[i][j], expected[i][j])


def _catalog_checks(h, name, catalog, *, expected_local=None, expected_basis=None):
    h.validate_catalog_schema(name, catalog)
    h.equal(name+" labels", catalog["labels"], LABELS)
    h.row(name+" complete ten outputs", len(catalog["b1"]) == len(catalog["raw_integrands"]) == len(catalog["raw_integrals_U4"]) == len(catalog["raw_integrals_beta2"]) == 10
          and all(len(v) == 3 for v in catalog["b1"]))
    for key in _UNAVAILABLE:
        value = catalog["unavailable"][key]
        h.row(name+" unavailable "+key, value["available"] is False and value["value"] is None and bool(value["reason"]))
    h.row(name+" supplied tangent E0 is physical S", catalog["records"]["passed"] is True
          and any(x["name"] == "geometry E0 identity" and x["passed"] for x in catalog["records"]["checks"]))
    h.row(name+" no inverse/integration/geometry work", all(catalog["work"][key] == 0 for key in
          ("green_solves", "field_evaluations", "numerical_quadratures", "geometry_rebuilds"))
          and catalog["provenance"]["production_targets_used"] is False)
    h.equal(name+" Gram units", catalog["normalization"]["gram_bar"], "G/pi^(3/2)")
    h.equal(name+" U4 units", catalog["normalization"]["raw_integrals_U4"],
            "multiply by U4=pi^(3/2)/sqrt(2); U4 names a unit, not scalar u4")
    h.equal(name+" Gaussian betas", catalog["gaussian_betas"],
            {"basis": F(1, 2), "q": F(1, 2), "s": F(1, 2), "b1": F(1), "b1_qs": F(1), "raw_integrands": F(2)})
    lower, diagonal = catalog["gram_ldl"]["lower"], catalog["gram_ldl"]["diagonal"]
    h.row(name+" general LDL SPD", len(diagonal) == 10 and all(v > 0 for v in diagonal)
          and all(lower[i][i] == F(1) for i in range(10)))
    for i in range(10):
        for j in range(i+1, 10):
            h.equal(name+" LDL upper zero "+str((i, j)), lower[i][j], F(0))
    h.ops(100)
    h.store(100)
    ld = tuple(tuple(h.exact(h.exact(lower[i][j])*h.exact(diagonal[j])) for j in range(10)) for i in range(10))
    _matrix_checks(h, name+" independent LDL reconstruction", h.multiply(ld, h.transpose(lower)), catalog["gram_bar"])
    h.store(100)
    identity = tuple(tuple(F(i == j) for j in range(10)) for i in range(10))
    _matrix_checks(h, name+" independent Gram inverse product",
                   h.multiply(catalog["gram_bar"], catalog["gram_bar_inverse"]), identity)
    for a in range(10):
        h.ops(1)
        h.equal(name+" beta2/U4 "+str(a), catalog["raw_integrals_beta2"][a], h.exact(2*h.exact(catalog["raw_integrals_U4"][a])))
    for coordinate in ("q", "s"):
        for i in range(3):
            for j in range(3):
                rebuilt = h.poly_sum((catalog["coordinates"][coordinate][a], catalog["basis"][a][i][j]) for a in range(10))
                h.polynomial(name+" full span "+coordinate+str((i, j)), rebuilt, catalog[coordinate][i][j])
    if expected_local is not None:
        for coordinate in ("q", "s"):
            for i in range(3):
                for j in range(3):
                    h.polynomial(name+" caller "+coordinate+" anchor "+str((i, j)),
                                 catalog[coordinate][i][j], h.normalize_poly(expected_local[coordinate][i][j]))
        supplied_b1 = expected_local["geometry"]["b"][1]
        for i in range(3):
            h.polynomial(name+" supplied geometry b1(Q,S) anchor "+str(i),
                         catalog["b1_qs"][i], h.normalize_poly(supplied_b1[i]))
    if expected_basis is not None:
        for a in range(10):
            for i in range(3):
                for j in range(3):
                    h.polynomial(name+" caller basis anchor "+str((a, i, j)),
                                 catalog["basis"][a][i][j], h.normalize_poly(expected_basis[a][i][j]))
    for i in range(3):
        weighted = h.poly_sum((catalog["coordinates"]["s"][a], catalog["b1"][a][i]) for a in range(10))
        h.polynomial(name+" weighted-column b1(Q,S) "+str(i), catalog["b1_qs"][i], weighted)


def _originals(h, local, basis, targets):
    for name in DIRECTIONS:
        h.phase = "prepare_original_"+name
        catalog = h.prepare(name, local[name], basis)
        h.catalogues[name] = catalog
        h.phase = "compare_original_"+name
        _catalog_checks(h, name, catalog, expected_local=local[name], expected_basis=basis)
        target = targets[name]
        _matrix_checks(h, name+" held-out full Gram", catalog["gram_bar"], target["gram_normalized"])
        for a in range(10):
            h.equal(name+" held-out raw U4 "+str(a), catalog["raw_integrals_U4"][a], target["g_raw_bar"][a])
            for coordinate in ("q", "s"):
                h.equal(name+" held-out coordinate "+coordinate+str(a), catalog["coordinates"][coordinate][a], target[coordinate+"_coefficients"][a])
        if name == DIRECTIONS[0]:
            h.row(name+" exact Q zero", all(not p for row in catalog["q"] for p in row))
            for a in range(10):
                for i in range(3):
                    h.polynomial(name+" zero b1 "+str((a, i)), catalog["b1"][a][i], {})
                h.polynomial(name+" zero raw integrand "+str(a), catalog["raw_integrands"][a], {})
            for i in range(3):
                h.polynomial(name+" zero b1_qs "+str(i), catalog["b1_qs"][i], {})


def _shear(h, local, basis):
    h.store(400)
    matrix = [[F(i == j) for j in range(10)] for i in range(10)]
    inverse = [[F(i == j) for j in range(10)] for i in range(10)]
    matrix[0][1], matrix[7][8] = F(1, 2), F(-1, 3)
    inverse[0][1], inverse[7][8] = F(-1, 2), F(1, 3)
    matrix, inverse = tuple(map(tuple, matrix)), tuple(map(tuple, inverse))
    h.store(100)
    _matrix_checks(h, "shear exact inverse", h.multiply(matrix, inverse),
                   tuple(tuple(F(i == j) for j in range(10)) for i in range(10)))
    h.store(20)
    changed = list(basis)
    for destination, source, coefficient in ((1, 0, F(1, 2)), (8, 7, F(-1, 3))):
        h.store(9)
        changed[destination] = tuple(tuple(h.poly_sum(((F(1), basis[destination][i][j]),
                (coefficient, basis[source][i][j]))) for j in range(3)) for i in range(3))
    changed = tuple(changed)
    h.row("explicit parity-preserving shear", True, convention="e'_a=sum_b e_b M[b,a]",
          M=matrix, inverse=inverse, physical_Q_S_and_geometry_unchanged=True,
          E0_means="geometry.E[0]=physical S, not electric basis slot E0")
    for name in DIRECTIONS:
        h.phase = "prepare_sheared_"+name
        original = h.catalogues[name]
        result = h.prepare(name+"_sheared", local[name], changed)
        h.sheared[name] = result
        h.phase = "compare_sheared_"+name
        _catalog_checks(h, name+" sheared", result, expected_local=local[name], expected_basis=changed)
        expected_gram = h.multiply(h.multiply(h.transpose(matrix), original["gram_bar"]), matrix)
        expected_inverse = h.multiply(h.multiply(inverse, original["gram_bar_inverse"]), h.transpose(inverse))
        _matrix_checks(h, name+" M^T Gram M", result["gram_bar"], expected_gram)
        _matrix_checks(h, name+" inverse congruence", result["gram_bar_inverse"], expected_inverse)
        h.row(name+" non-diagonal Gram exercised", result["gram_bar"][0][1] != 0 and result["gram_bar"][7][8] != 0)
        for key in ("q", "s"):
            h.equal(name+" physical "+key+" unchanged", result[key], original[key])
            expected = h.vector(inverse, original["coordinates"][key])
            for a in range(10):
                h.equal(name+" inverse coordinate "+key+str(a), result["coordinates"][key][a], expected[a])
        for key in ("raw_integrals_beta2", "raw_integrals_U4"):
            expected = h.vector(h.transpose(matrix), original[key])
            for a in range(10):
                h.equal(name+" covector "+key+str(a), result[key][a], expected[a])
        for a in range(10):
            for i in range(3):
                expected = h.poly_sum((matrix[j][a], original["b1"][j][i]) for j in range(10))
                h.polynomial(name+" b1 covector "+str((a, i)), result["b1"][a][i], expected)
            expected = h.poly_sum((matrix[j][a], original["raw_integrands"][j]) for j in range(10))
            h.polynomial(name+" raw polynomial covector "+str(a), result["raw_integrands"][a], expected)
        for i in range(3):
            h.polynomial(name+" physical b1(Q,S) "+str(i), result["b1_qs"][i], original["b1_qs"][i])


def _guards(h, local, basis):
    h.phase = "declared_input_rejection_probes"
    source = local[DIRECTIONS[0]]
    poly_path = ("q", 0, 0)

    def probe(name, value, kind, message, *, stage="validation", resource=None,
              available=None, work_counter=None, local_caps=None, selected_basis=None, shared=None, throw=None):
        return h.reject(name, lambda: h.prepare(name, value, basis if selected_basis is None else selected_basis,
            caps=local_caps, budget=shared, throw_stage=throw), kind, message, phase=stage,
            resource=resource, available=available, work_counter=work_counter)

    for label, coefficient in (("float", 1.0), ("nan", float("nan")), ("inf", float("inf")), ("bool", True), ("string", "1")):
        bad = h.patch(source, poly_path, {(0, 0, 0): coefficient})
        probe(label+" coefficients rejected", bad, TypeError, "must be int or Fraction")
    bad = h.patch(source, poly_path, {(-1, 0, 0): F(1)})
    probe("negative powers rejected", bad, ValueError, "nonnegative integers")
    bad = h.patch(source, poly_path, {(True, 0, 0): F(1)})
    probe("bool powers rejected", bad, ValueError, "nonnegative integers")
    bad = h.patch(source, ("q",), ((), (), ()))
    probe("tensor shape rejected", bad, ValueError, "3-by-3")
    h.store(9)
    probe("missing basis slot rejected", source, ValueError, "exactly ten", selected_basis=tuple(basis[:9]))
    h.store(9)
    bad = h.patch(source, ("geometry", "E", 0), tuple(tuple({} for _ in range(3)) for _ in range(3)))
    probe("E0 is physical S guard", bad, ValueError, "geometry E0 identity")
    old = source["geometry"]["gamma"][1][0][0][0]
    bad = h.patch(source, ("geometry", "gamma", 1, 0, 0, 0), h.poly_sum(((F(1), old), (F(1), {(0, 0, 0): F(1)}))))
    probe("Gamma metric anchor rejected", bad, ValueError, "Gamma1 metric anchor (0, 0, 0)")
    bad = h.patch(source, ("geometry", "gaussian_rates", "b", 1), 3)
    probe("Gaussian rate rejected", bad, ValueError, "Gaussian rate b1")
    bad = h.patch(source, ("geometry", "gaussian_rates", "gamma", 1), True)
    probe("bool Gaussian rate rejected", bad, ValueError, "Gaussian rate gamma1")
    bad = h.patch(source, ("geometry", "gaussian_rates", "b", 1), 2.0)
    probe("float Gaussian rate rejected", bad, ValueError, "Gaussian rate b1")
    h.store(20)
    bad_basis = list(basis); bad_basis[0], bad_basis[5] = bad_basis[5], bad_basis[0]
    probe("basis parity rejected", source, ValueError, "E0 parity block", selected_basis=bad_basis)
    bad_basis = list(basis); bad_basis[4] = bad_basis[0]
    probe("dependent full Gram rejected", source, ValueError, "not positive definite",
          stage="full_Gram_and_factorization", selected_basis=bad_basis)
    tests = (
        ("max_exact_operations", source, "exact_operations", "exact_products", 1, ("exact_operations_reserved", 0)),
        ("max_stored_terms", source, "stored_terms", "stored_values", 0, ("stored_terms_cumulative", 1)),
        ("max_terms_per_poly", h.patch(source, poly_path, {(0, 0, 0): F(1), (1, 0, 0): F(1)}), "input_terms_per_poly", None, 1, None),
        ("max_degree", h.patch(source, poly_path, {(2, 0, 0): F(1)}), "degree", None, 1, None),
        ("max_coefficient_bits", h.patch(source, poly_path, {(0, 0, 0): F(2)}), "coefficient_bits", None, 1, None),
    )
    for key, value, resource, shared_key, expected_available, counter in tests:
        if shared_key is not None and h.budget.remaining(shared_key) <= 1:
            raise SpatialCanonicalControlLimitError("real shared "+shared_key+" exhaustion cannot stand in for a local cap guard")
        local_caps = {**h.caps, key: 1}
        probe(key+" rejection", value, SpatialCanonicalLimitError, "Spatial canonical "+resource,
              resource=resource, available=expected_available, work_counter=counter, local_caps=local_caps)
    for resource, label, counter_key in (
        ("exact_products", "exact_operations", "exact_operations_reserved"),
        ("stored_values", "stored_terms", "stored_terms_cumulative"),
    ):
        if h.budget.remaining(resource) <= 0:
            raise SpatialCanonicalControlLimitError("real shared exhaustion cannot stand in for a deliberate guard")
        view = _SharedLimitView(h.budget, resource)
        probe("shared "+resource+" enforced", source, SpatialCanonicalLimitError,
              "Spatial canonical "+label, resource=label, available=0,
              work_counter=(counter_key, 0), shared=view)
    probe("boolean cap rejected", source, ValueError, "max_exact_operations must", local_caps={**h.caps, "max_exact_operations": True})


def _integrity(h, local, basis, fixture):
    h.phase = "immutable_catalogue_and_preservation"

    def assign(value, key, replacement):
        value[key] = replacement

    checked = tuple(h.catalogues.items())+tuple((name+" sheared", item) for name, item in h.sheared.items())
    for name, catalog in checked:
        h.walk(catalog, immutable=True)
        h.row(name+" recursively immutable catalogue", True)
        for label, value, key, replacement in (
            ("top mapping", catalog, "passed", False),
            ("dense Gram", catalog["gram_bar"][0], 0, F(0)),
            ("polynomial", catalog["basis"][0][0][0], (0, 0, 0), F(99)),
            ("coordinate tuple", catalog["coordinates"]["s"], 0, F(99)),
        ):
            h.reject(name+" immutable "+label, lambda v=value, k=key, x=replacement: assign(v, k, x),
                     TypeError, "does not support item assignment", preparation=False)
    source = local[DIRECTIONS[0]]
    bad = h.patch(source, ("q", 0, 0), {(0, 0, 0): 1.0})
    h.reject("original rejection survives failure callback", lambda: h.prepare("poisoned_failure_notification", bad, basis,
        throw_stage="spatial_canonical_sources_failure"), TypeError, "must be int or Fraction", phase="validation")
    h.row("failure callback was actually injected", h.attempts[-1]["notification_failure_injected"])
    h.reject("successful notification exceptions propagate", lambda: h.prepare("poisoned_success_notification", source, basis,
        throw_stage="spatial_canonical_geometry_checked"), _NotificationFailure,
        "intentional control notification failure", phase="validation")
    h.row("successful callback was actually injected", h.attempts[-1]["notification_failure_injected"])
    for name, value in (("local_by_direction", local), ("basis", basis), ("fixture", fixture)):
        after = h.fingerprint(value)
        h.equal(name+" input preservation", after, h.fingerprints[name])
    h.equal("exactly four successful preparations", h.preparations_completed, 4)
    h.equal("original catalogues retained for reuse", tuple(h.catalogues), DIRECTIONS)
    h.row("all expected compiler failures retain provenance", all(
        attempt["completed"] or attempt["failure_result"] is not None for attempt in h.attempts))


def run_spatial_canonical_controls(local_by_direction, basis, fixture, *, budget, caps, control_caps, progress=None):
    """Run four bounded exact groups when explicitly called by a tracked driver.

    Successful result: {passed, records, catalogues}; only records is JSON data.
    catalogues holds the original two prepared objects, with no repeated driver
    preparation needed. All rows/groups are required. Expected negative probes
    carry context on both compiler notifications and completed detail rows.
    Unexpected exceptions emit partial evidence and re-raise; no partial pass.
    """
    h = None
    try:
        h = _Controls(budget, caps, control_caps, progress)
        if not isinstance(local_by_direction, Mapping) or set(local_by_direction) != set(DIRECTIONS):
            raise ValueError("local_by_direction must contain exactly both declared directions")
        if not isinstance(basis, (list, tuple)) or len(basis) != 10:
            raise ValueError("basis must contain ten ordered raw tensors")
        for name, value in (("local_by_direction", local_by_direction), ("basis", basis), ("fixture", fixture)):
            h.fingerprints[name] = h.fingerprint(value)
        targets = _fixture(h, fixture)
        functions = (
            lambda: _originals(h, local_by_direction, basis, targets),
            lambda: _shear(h, local_by_direction, basis),
            lambda: _guards(h, local_by_direction, basis),
            lambda: _integrity(h, local_by_direction, basis, fixture),
        )
        for name, action in zip(GROUP_NAMES, functions):
            h.group = name
            first_row, first_attempt = len(h.rows), len(h.attempts)
            action()
            group = {"name": name, "passed": True, "acceptance_required": True,
                "rows": h.rows[first_row:], "preparation_attempts": h.attempts[first_attempt:], "work": h.snapshot()}
            h.groups.append(group)
            h.emit("spatial_canonical_control_group_completed", control_result=group)
        h.phase = "complete"
        records = {"passed": True, "control_groups": list(GROUP_NAMES), "groups": h.groups,
            "rows": h.rows, "attempts": h.attempts, "work": h.snapshot(),
            "input_fingerprints": dict(h.fingerprints), "fixture_source": _raw_json(fixture["source"]),
            "fixture_comparison_fields": ["gram_normalized", "g_raw_bar", "q_coefficients", "s_coefficients"],
            "normalization": {"Gram": "pi^(3/2)", "raw": "U4=pi^(3/2)/sqrt(2)"},
            "catalogue_names": list(DIRECTIONS), "catalogues_are_live_immutable_objects_separate_from_records": True,
            "scope": "exact source/Gram preparation controls only; no York pairing, Ec or H6 integration",
            "full_functional_validation": False, "physical_error_certified": False,
            "unavailable_integration_outputs": list(_UNAVAILABLE)}
        h.store(2)
        records["work"] = h.snapshot()
        return {"passed": True, "records": _raw_json(records),
                "catalogues": MappingProxyType(dict(h.catalogues))}
    except Exception as exc:
        failure = {"passed": False, "exception": type(exc).__name__, "message": str(exc),
            "traceback": traceback.format_exc(), "phase": "setup" if h is None else h.phase,
            "group": None if h is None else h.group, "partial_catalogues_returned": False,
            "completed_groups": [] if h is None else h.groups,
            "completed_rows": [] if h is None else h.rows,
            "attempts": [] if h is None else h.attempts,
            "work": None if h is None else h.snapshot(),
            "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False))}
        if callable(progress):
            try:
                event = {"stage": "spatial_canonical_control_exception", "exception_result": _raw_json(failure),
                    "emergency_repeat_of_already_bounded_evidence": True}
                event["emergency_event_bytes_before_size_field"] = len(json.dumps(event, ensure_ascii=True,
                    separators=(",", ":"), allow_nan=False).encode())
                progress(event)
            except Exception:
                pass
        raise
