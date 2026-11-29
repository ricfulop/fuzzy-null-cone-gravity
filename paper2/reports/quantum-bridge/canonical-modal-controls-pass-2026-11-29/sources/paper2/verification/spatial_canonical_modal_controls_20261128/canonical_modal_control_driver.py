#!/usr/bin/env python3
"""Thin bounded driver for exact spatial canonical modal projection controls.

Refuses before any scientific import when launch_authorization is absent,
invalid, or expired, or when Python isolation/version/optimization checks fail.
Constructs the ten raw basis tensors and both declared physical directions from
public primitives (five_polarizations, tensor_from_labels, local_geometry with
local_R_order=0, density_order=0, york_order=1), rebuilds catalogs via the
unchanged accepted spatial_canonical_sources compiler (zero archived targets as
input), and projects three complete ten-column cases (150 full profiles):
  1. pure_momentum_axis
  2. monopole_mixed
  3. monopole_mixed_sheared (basis' = basis * M, M[0,1]=1/2, M[7,8]=-1/3)

Independently verifies full Cartesian reconstruction (without calling the modal
module's reconstruction helper), independent divergence and radial_dot from
input vectors, exact monomial sphere-moment angular norms for every encountered
harmonic, and exact 50-profile covector transformation P' = M^T P over complete
key unions including zeros and cancellations.

Passing establishes exact modal projection controls only. York fields, radial
quadrature, physical Ec, u4, independent H6, and amplitudes remain unavailable.
"""

from collections.abc import Mapping
from datetime import datetime, timezone
from fractions import Fraction as F
from math import factorial
import argparse
import hashlib
import importlib
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback


LABELS = tuple("E" + str(i) for i in range(5)) + tuple("B" + str(i) for i in range(5))
EXPECTED_DIRECTIONS = ("pure_momentum_axis", "monopole_mixed")
EXPECTED_CASES = ("pure_momentum_axis", "monopole_mixed", "monopole_mixed_sheared")
PROFILE_KINDS = ("component_0", "component_1", "component_2", "divergence", "radial_dot")
EXPECTED_PROFILES_PER_CASE = 50
EXPECTED_PROFILES_TOTAL = 150
EXPECTED_SHEAR_PROFILES = 50
PLAN_PHASES = {
    "setup": (1, "checks"),
    "input_construction": (2, "directions"),
    "projection_cases": (3, "cases"),
    "shear_verification": (1, "matrix_check"),
    "export": (1, "bundle"),
}
UNAVAILABLE_OUTPUTS = (
    "g_York", "g_total", "kappa", "Ec", "gram_square_energy",
    "u4", "independent_H6", "four_graviton_amplitude",
)
PROGRESS_LEDGER_FILENAME = "canonical-modal-control-progress.jsonl"
RESULT_FILENAME = "canonical-modal-control-results.json"
CONFIG_SCHEMA = "spatial-canonical-modal-control-driver-config-v1"
RESULT_SCHEMA = "spatial-canonical-modal-control-driver-result-v1"
REPLAY_SCHEMA = "spatial-canonical-modal-case-replay-v1"


def replay_filename_for_case(case_name):
    return f"case-{case_name}-replay.json"


class EvidenceLimitError(RuntimeError):
    """Progress ledger or replay evidence exceeded the configured byte cap."""
    bounded_resource_failure = True


class VerificationLimitError(RuntimeError):
    """Independent verification exceeded a declared local or shared cap."""
    bounded_resource_failure = True

    def __init__(self, resource, required, available):
        self.resource, self.required, self.available = resource, required, available
        super().__init__(f"Modal control verification {resource}: requires {required}, available {available}")


def exact_to_json(value):
    """Lossless float-free JSON encoder for exact verification/replay evidence."""
    if type(value) is F:
        try:
            return str(value)
        except ValueError:
            return {"fraction_hex": [hex(value.numerator), hex(value.denominator)]}
    if isinstance(value, Mapping):
        if not value or all(type(key) is str for key in value):
            return {key: exact_to_json(item) for key, item in value.items()}
        return [{"key": exact_to_json(key), "value": exact_to_json(item)}
                for key, item in value.items()]
    if isinstance(value, (tuple, list)):
        return [exact_to_json(item) for item in value]
    if value is None or type(value) in (str, bool, int):
        return value
    raise TypeError("Unsupported exact evidence value type: " + type(value).__name__)


def sparse_poly_to_json(poly):
    """Lossless deterministic JSON array encoding of a sparse Cartesian polynomial."""
    if not isinstance(poly, Mapping):
        raise TypeError("Sparse polynomial must be a mapping")
    rows = []
    for powers in sorted(poly):
        if type(powers) is not tuple or len(powers) != 3 or any(type(p) is not int or p < 0 for p in powers):
            raise ValueError("Sparse polynomial powers must be triples of nonnegative integers")
        coeff = poly[powers]
        if type(coeff) is not F:
            raise TypeError("Sparse polynomial coefficients must be exact Fraction")
        if coeff:
            rows.append({"powers": list(powers), "coeff": exact_to_json(coeff)})
    return rows


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    data = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    encoded = data.encode("utf-8")
    with tmp.open("wb") as handle:
        handle.write(encoded)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(tmp, path)
    return sha256_file(path), len(encoded)


def emit_progress(**fields):
    print("::orx:: " + json.dumps(fields, allow_nan=False), flush=True)


class _EvidenceBudget:
    """Cumulative byte ceiling across ledger, per-case replay files, and result JSON."""

    def __init__(self, max_total_bytes, max_ledger_bytes):
        if type(max_total_bytes) is not int or max_total_bytes < 1:
            raise ValueError("max_evidence_bytes must be a positive integer")
        if type(max_ledger_bytes) is not int or not 1 <= max_ledger_bytes <= max_total_bytes:
            raise ValueError("max_progress_ledger_bytes must be in [1, max_evidence_bytes]")
        self.max_total_bytes = max_total_bytes
        self.max_ledger_bytes = max_ledger_bytes
        self.ledger_bytes = 0
        self.replay_bytes = 0
        self.result_bytes = 0
        self.error = None

    def reserve_ledger(self, delta_bytes):
        if self.error is not None:
            raise EvidenceLimitError(self.error)
        next_ledger = self.ledger_bytes + delta_bytes
        if next_ledger > self.max_ledger_bytes:
            self.error = f"progress ledger byte cap exceeded: {next_ledger} > {self.max_ledger_bytes}"
            raise EvidenceLimitError(self.error)
        next_total = next_ledger + self.replay_bytes + self.result_bytes
        if next_total > self.max_total_bytes:
            self.error = f"cumulative evidence byte cap exceeded: {next_total} > {self.max_total_bytes}"
            raise EvidenceLimitError(self.error)
        self.ledger_bytes = next_ledger

    def write_replay_json(self, path, payload):
        if self.error is not None:
            raise EvidenceLimitError(self.error)
        raw = (json.dumps(payload, ensure_ascii=True, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")
        next_total = self.ledger_bytes + self.replay_bytes + len(raw) + self.result_bytes
        if next_total > self.max_total_bytes:
            self.error = f"replay evidence byte cap exceeded: {next_total} > {self.max_total_bytes}"
            raise EvidenceLimitError(self.error)
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".tmp")
        with tmp.open("wb") as handle:
            handle.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
        self.replay_bytes += len(raw)
        return sha256_file(path), len(raw)

    def write_result_json(self, path, payload, *, enforce_cap=True):
        raw = (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode("utf-8")
        if enforce_cap:
            if self.error is not None:
                raise EvidenceLimitError(self.error)
            next_total = self.ledger_bytes + self.replay_bytes + len(raw)
            if next_total > self.max_total_bytes:
                self.error = f"result evidence byte cap exceeded: {next_total} > {self.max_total_bytes}"
                raise EvidenceLimitError(self.error)
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".tmp")
        with tmp.open("wb") as handle:
            handle.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
        self.result_bytes = len(raw)
        return sha256_file(path), len(raw)

    def snapshot(self):
        return {
            "max_evidence_bytes": self.max_total_bytes,
            "max_progress_ledger_bytes": self.max_ledger_bytes,
            "ledger_bytes": self.ledger_bytes,
            "replay_bytes": self.replay_bytes,
            "result_bytes": self.result_bytes,
            "total_bytes": self.ledger_bytes + self.replay_bytes + self.result_bytes,
        }


class _ProgressLedger:
    """Bounded, flushed append-only JSONL progress ledger with sticky error latch."""

    def __init__(self, path, evidence_budget, start_monotonic):
        self.path = Path(path)
        self.evidence_budget = evidence_budget
        self.start = start_monotonic
        self.bytes_written = 0
        self.events_written = 0
        self.error = None
        self.handle = self.path.open("xb")

    def append(self, kind, payload):
        if self.error is not None:
            raise RuntimeError("Progress ledger previously failed: " + self.error)
        try:
            record = {
                "seq": self.events_written + 1,
                "elapsed_seconds": round(time.monotonic() - self.start, 6),
                "kind": kind,
                **payload,
            }
            encoded = (json.dumps(record, ensure_ascii=True, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")
        except Exception as exc:
            self.error = repr(exc)
            raise
        try:
            self.evidence_budget.reserve_ledger(len(encoded))
        except Exception as exc:
            self.error = str(exc)
            raise
        try:
            self.handle.write(encoded)
            self.handle.flush()
        except Exception as exc:
            self.error = repr(exc)
            raise
        self.bytes_written += len(encoded)
        self.events_written += 1

    def close(self):
        if self.handle is not None and not self.handle.closed:
            try:
                self.handle.flush()
                self.handle.close()
            except Exception as exc:
                self.error = self.error or repr(exc)
                raise


def validate_launch_authorization(config, *, now_utc=None):
    """Refuse launch unless config carries explicit non-null authorization."""
    if not isinstance(config, Mapping):
        raise RuntimeError("Driver config must be a JSON object")
    if config.get("schema") != CONFIG_SCHEMA:
        raise RuntimeError("Unsupported driver config schema")
    auth = config.get("launch_authorization")
    if auth is None:
        raise RuntimeError("Refusing launch: launch_authorization is null")
    if not isinstance(auth, Mapping) or auth.get("approved") is not True:
        raise RuntimeError("Refusing launch: launch_authorization must set approved=true")
    for key in ("authorized_by", "authorization_ref", "authorized_utc"):
        val = auth.get(key)
        if not isinstance(val, str) or not val.strip():
            raise RuntimeError("Refusing launch: launch_authorization." + key + " is required")
    datetime.fromisoformat(auth["authorized_utc"].replace("Z", "+00:00"))
    expires = auth.get("expires_utc")
    if expires is not None:
        if not isinstance(expires, str) or not expires.strip():
            raise RuntimeError("Refusing launch: invalid expires_utc")
        exp_dt = datetime.fromisoformat(expires.replace("Z", "+00:00"))
        now = datetime.now(timezone.utc) if now_utc is None else now_utc
        if now >= exp_dt:
            raise RuntimeError("Refusing launch: launch_authorization has expired")
    if sys.flags.optimize or os.environ.get("PYTHONOPTIMIZE") not in (None, "", "0"):
        raise RuntimeError("Refusing launch: optimized Python disables scientific assertions")
    expected_py = config.get("envelope", {}).get("python_version")
    if expected_py is not None and platform.python_version() != expected_py:
        raise RuntimeError(
            f"Refusing launch: expected Python {expected_py}, got {platform.python_version()}"
        )
    return dict(auth)


def validate_config_structure(config):
    if list(config.get("directions", [])) != list(EXPECTED_DIRECTIONS):
        raise ValueError("Config directions must be ['pure_momentum_axis', 'monopole_mixed']")
    if list(config.get("cases", [])) != list(EXPECTED_CASES):
        raise ValueError("Config cases must be ['pure_momentum_axis', 'monopole_mixed', 'monopole_mixed_sheared']")
    shear = config.get("shear")
    if (not isinstance(shear, Mapping)
            or shear.get("source_direction") != "monopole_mixed"
            or shear.get("orientation") != "basis' = basis * M"
            or shear.get("entries") != {"(0,1)": "1/2", "(7,8)": "-1/3"}
            or shear.get("physical_Q_S_unchanged") is not True):
        raise ValueError("Config shear specification must declare basis'=basis*M with M[0,1]=1/2, M[7,8]=-1/3")
    geom = config.get("geometry_request")
    if geom != {"local_R_order": 0, "density_order": 0, "york_order": 1}:
        raise ValueError("geometry_request must be {local_R_order:0, density_order:0, york_order:1}")
    env = config.get("envelope", {})
    if env.get("target") != "local_cpu" or env.get("gpu_jobs") != 0 or env.get("remote_jobs") != 0:
        raise ValueError("Envelope must be local_cpu with zero GPU/remote jobs")
    if env.get("python_version") != "3.12.11":
        raise ValueError("Envelope python_version must declare 3.12.11")
    for key in ("shared_budget", "compiler_caps", "modal_caps", "control_caps"):
        if not isinstance(config.get(key), Mapping):
            raise ValueError("Config missing mapping: " + key)
    mcaps = config["modal_caps"]
    if (mcaps.get("max_component_ell") != 16
            or mcaps.get("max_scalar_ell") != 16
            or mcaps.get("max_degree") != 32):
        raise ValueError("modal_caps must declare complete helper-supported bands (ell=16, degree=32)")
    ccaps = config["control_caps"]
    for key in (
        "max_verification_exact_operations",
        "max_verification_stored_terms",
        "max_verification_terms_per_poly",
        "max_verification_degree",
        "max_verification_coefficient_bits",
        "max_evidence_bytes",
        "max_progress_ledger_bytes",
    ):
        if type(ccaps.get(key)) is not int or ccaps[key] < 1:
            raise ValueError("control_caps." + key + " must be a positive integer")
    if ccaps["max_progress_ledger_bytes"] > ccaps["max_evidence_bytes"]:
        raise ValueError("max_progress_ledger_bytes must not exceed max_evidence_bytes")
    if config.get("scope", {}).get("archived_targets_used") is not False:
        raise ValueError("Config scope must declare archived_targets_used=false")


class _VerifyWork:
    """Standalone exact arithmetic and WorkBudget accounting for independent control checks."""

    def __init__(self, budget, control_caps):
        self.budget = budget
        self.max_ops = control_caps["max_verification_exact_operations"]
        self.max_store = control_caps["max_verification_stored_terms"]
        self.max_terms = control_caps["max_verification_terms_per_poly"]
        self.max_degree = control_caps["max_verification_degree"]
        self.max_bits = control_caps["max_verification_coefficient_bits"]
        self.ops_used = 0
        self.store_used = 0
        self.max_seen_degree = 0
        self.max_seen_bits = 0
        self.r2_cache = {}
        self.sphere_avg_cache = {}

    def ops(self, count):
        if type(count) is not int or count < 0:
            raise ValueError("verification ops count must be a nonnegative integer")
        avail = min(self.max_ops - self.ops_used, self.budget.remaining("exact_products"))
        if count > avail:
            raise VerificationLimitError("exact_operations", count, avail)
        self.budget.charge("exact_products", count)
        self.ops_used += count

    def store(self, count):
        if type(count) is not int or count < 0:
            raise ValueError("verification store count must be a nonnegative integer")
        avail = min(self.max_store - self.store_used, self.budget.remaining("stored_values"))
        if count > avail:
            raise VerificationLimitError("stored_terms", count, avail)
        self.budget.charge("stored_values", count)
        self.store_used += count

    def coeff(self, value):
        if type(value) is not int and type(value) is not F:
            raise TypeError("verification coefficient must be exact int or Fraction")
        val = F(value)
        bits = max(abs(val.numerator).bit_length(), val.denominator.bit_length())
        if bits > self.max_bits:
            raise VerificationLimitError("coefficient_bits", bits, self.max_bits)
        self.max_seen_bits = max(self.max_seen_bits, bits)
        return val

    def degree(self, deg):
        if type(deg) is not int or deg < 0:
            raise ValueError("degree must be nonnegative int")
        if deg > self.max_degree:
            raise VerificationLimitError("degree", deg, self.max_degree)
        self.max_seen_degree = max(self.max_seen_degree, deg)

    def put(self, out, powers, delta):
        self.degree(sum(powers))
        val = self.coeff(out.get(powers, F(0)) + delta)
        if val:
            if powers not in out:
                if len(out) >= self.max_terms:
                    raise VerificationLimitError("terms_per_poly", len(out) + 1, self.max_terms)
                self.store(1)
            out[powers] = val
        else:
            out.pop(powers, None)

    def poly_add(self, left, right, factor=F(1)):
        factor = self.coeff(factor)
        self.ops(len(left) + 2 * len(right))
        out = {}
        for p, c in left.items():
            self.put(out, p, c)
        for p, c in right.items():
            self.put(out, p, self.coeff(factor * c))
        return out

    def poly_mul(self, left, right):
        if left and right:
            self.degree(max(map(sum, left)) + max(map(sum, right)))
        self.ops(2 * len(left) * len(right))
        out = {}
        for p, a in left.items():
            for q, b in right.items():
                self.put(out, (p[0] + q[0], p[1] + q[1], p[2] + q[2]), self.coeff(a * b))
        return out

    def r2_power(self, k):
        if type(k) is not int or k < 0:
            raise ValueError("r2 power must be nonnegative int")
        self.degree(2 * k)
        if k not in self.r2_cache:
            if k == 0:
                self.store(1)
                self.r2_cache[0] = {(0, 0, 0): F(1)}
            elif k == 1:
                self.store(3)
                self.r2_cache[1] = {(2, 0, 0): F(1), (0, 2, 0): F(1), (0, 0, 2): F(1)}
            else:
                self.r2_cache[k] = self.poly_mul(self.r2_power(k - 1), self.r2_power(1))
        return self.r2_cache[k]

    def expected_radial_dot(self, vec):
        out = {}
        for axis in range(3):
            poly = vec[axis]
            self.ops(len(poly))
            for p, c in poly.items():
                raised = list(p)
                raised[axis] += 1
                self.put(out, tuple(raised), self.coeff(c))
        return out

    def expected_divergence(self, vec, beta):
        beta = self.coeff(beta)
        plain = {}
        for axis in range(3):
            poly = vec[axis]
            self.ops(2 * len(poly))
            for p, c in poly.items():
                if p[axis]:
                    lowered = list(p)
                    lowered[axis] -= 1
                    self.put(plain, tuple(lowered), self.coeff(p[axis] * c))
        rad = self.expected_radial_dot(vec)
        return self.poly_add(plain, rad, self.coeff(-2 * beta))

    def reconstruct_profile(self, profiles, solid_harmonic_fn, recorded_harmonics):
        """Independent Cartesian reconstruction without calling spatial_canonical_modal."""
        if not isinstance(profiles, Mapping):
            raise TypeError("modal profiles must be a mapping")
        rebuilt = {}
        radial_coeff_count = 0
        for mode, s_poly in profiles.items():
            if type(mode) is not tuple or len(mode) != 2:
                raise ValueError("modal key must be (ell, m)")
            ell, m = mode
            if type(ell) is not int or type(m) is not int or ell < 0 or abs(m) > ell:
                raise ValueError("invalid harmonic mode: " + str(mode))
            if not isinstance(s_poly, Mapping) or not s_poly:
                raise ValueError("modal mode entry must be a nonempty mapping of k -> Fraction")
            if mode not in recorded_harmonics:
                harmonic = solid_harmonic_fn(ell, m)
                if harmonic.ell != ell or harmonic.m != m:
                    raise ValueError("solid_harmonic mismatch for " + str(mode))
                h_clean = {}
                self.ops(len(harmonic.polynomial))
                for hp, hc in harmonic.polynomial.items():
                    if type(hp) is not tuple or len(hp) != 3 or any(type(v) is not int or v < 0 for v in hp):
                        raise ValueError("harmonic polynomial malformed powers")
                    h_clean[hp] = self.coeff(hc)
                    self.store(1)
                recorded_harmonics[mode] = h_clean
            h_poly = recorded_harmonics[mode]
            for k, coeff in s_poly.items():
                if type(k) is not int or k < 0:
                    raise ValueError("radial power k must be nonnegative int")
                if type(coeff) is not F or not coeff:
                    raise ValueError("modal coefficient must be nonzero exact Fraction")
                c = self.coeff(coeff)
                self.degree(ell + 2 * k)
                r2k = self.r2_power(k)
                term = self.poly_mul(r2k, h_poly)
                self.ops(2 * len(term))
                for tp, tc in term.items():
                    self.put(rebuilt, tp, self.coeff(c * tc))
                radial_coeff_count += 1
        return rebuilt, radial_coeff_count

    def compare_polys(self, actual, expected):
        keys = set(actual) | set(expected)
        self.ops(len(keys))
        mismatched = sum(1 for k in keys if actual.get(k, F(0)) != expected.get(k, F(0)))
        return {
            "exact_match": mismatched == 0,
            "expected_terms": len(expected),
            "rebuilt_terms": len(actual),
            "key_union_size": len(keys),
            "mismatched_keys": mismatched,
            "exact_zero": len(expected) == 0 and len(actual) == 0,
        }

    def sphere_average(self, powers):
        if powers not in self.sphere_avg_cache:
            if any(p % 2 for p in powers):
                val = F(0)
            else:
                def odd_df(n):
                    acc = 1
                    for v in range(n, 0, -2):
                        acc *= v
                    return acc
                num = odd_df(powers[0] - 1) * odd_df(powers[1] - 1) * odd_df(powers[2] - 1)
                den = odd_df(powers[0] + powers[1] + powers[2] + 1)
                val = self.coeff(F(num, den))
            self.store(1)
            self.sphere_avg_cache[powers] = val
        return self.sphere_avg_cache[powers]

    def moment_norm(self, h_poly):
        self.ops(2 * len(h_poly) * len(h_poly))
        total = F(0)
        for p, c in h_poly.items():
            for q, d in h_poly.items():
                avg = self.sphere_average((p[0] + q[0], p[1] + q[1], p[2] + q[2]))
                if avg:
                    total = self.coeff(total + self.coeff(self.coeff(c * d) * avg))
        return total

    def closed_form_norm(self, ell, m):
        self.ops(1)
        if m == 0:
            return self.coeff(F(1, 2 * ell + 1))
        return self.coeff(F(factorial(ell + abs(m)), 2 * (2 * ell + 1) * factorial(ell - abs(m))))

    def snapshot(self):
        return {
            "verification_exact_operations_used": self.ops_used,
            "verification_stored_terms_used": self.store_used,
            "verification_maximum_degree": self.max_seen_degree,
            "verification_maximum_coefficient_bits": self.max_seen_bits,
            "r2_cache_entries": len(self.r2_cache),
            "sphere_average_cache_entries": len(self.sphere_avg_cache),
        }


def _import_scientific_modules(module_dir):
    """Late import executed ONLY after authorization and config checks pass."""
    if module_dir is not None:
        resolved = str(Path(module_dir).resolve())
        if resolved not in sys.path:
            sys.path.insert(0, resolved)
    mods = {}
    for name in (
        "reduced_gaunt_exact",
        "reduced_gaunt_vertices",
        "higher_local_geometry",
        "spherical_york_reference",
        "solid_harmonic_reference",
        "spatial_canonical_sources",
        "spatial_canonical_modal",
    ):
        mods[name] = importlib.import_module(name)
    return mods


def _verify_and_record_pins(config, mods):
    pins = config.get("source_pins", {})
    verify = bool(config.get("verify_source_pins", True))

    imported_pins = {}
    for name, mod in mods.items():
        mod_file = getattr(mod, "__file__", None)
        if mod_file and Path(mod_file).is_file():
            digest = sha256_file(mod_file)
            imported_pins[name] = {"path": str(Path(mod_file).resolve()), "sha256": digest}
        else:
            imported_pins[name] = {"path": None, "sha256": None}

    frozen_map = pins.get("frozen_modules_sha256", {})
    for rel_path in frozen_map:
        mod_name = Path(rel_path).stem
        if mod_name not in imported_pins and mod_name in sys.modules:
            mod_file = getattr(sys.modules[mod_name], "__file__", None)
            if mod_file and Path(mod_file).is_file():
                imported_pins[mod_name] = {
                    "path": str(Path(mod_file).resolve()),
                    "sha256": sha256_file(mod_file),
                }

    if verify:
        expected_modal = pins.get("modal_module_sha256")
        if expected_modal and imported_pins["spatial_canonical_modal"]["sha256"] != expected_modal:
            raise RuntimeError("Repaired spatial_canonical_modal.py SHA256 mismatch")
        for rel_path, expected_sha in frozen_map.items():
            mod_name = Path(rel_path).stem
            if mod_name not in imported_pins or imported_pins[mod_name]["sha256"] != expected_sha:
                raise RuntimeError("Frozen source SHA256 mismatch or missing transitive module: " + mod_name)
    return imported_pins


def _build_inputs(mods, progress_cb, on_direction_done=None):
    """Construct ten raw basis tensors and both directions independently of any fixture."""
    five_polarizations = mods["reduced_gaunt_exact"].five_polarizations
    tensor_from_labels = mods["reduced_gaunt_vertices"].tensor_from_labels
    local_geometry = mods["higher_local_geometry"].local_geometry

    zero = [[F(0)] * 3 for _ in range(3)]
    labels = five_polarizations()
    if len(labels) != 5:
        raise ValueError("five_polarizations must return exactly five polarization matrices")
    basis = ([tensor_from_labels(a, zero) for a in labels]
             + [tensor_from_labels(zero, a) for a in labels])
    if len(basis) != 10:
        raise ValueError("Basis construction must yield ten tensors (E0..E4, B0..B4)")

    axis = [[F(-1, 2), F(0), F(0)], [F(0), F(-1, 2), F(0)], [F(0), F(0), F(1)]]
    xz = [[F(0), F(0), F(1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]]
    direction_tensors = (
        ("pure_momentum_axis", [[{} for _ in range(3)] for _ in range(3)], tensor_from_labels(axis, zero)),
        ("monopole_mixed", tensor_from_labels(axis, zero), tensor_from_labels(zero, xz)),
    )
    local_by_direction = {}
    for index, (name, q_tensor, s_tensor) in enumerate(direction_tensors, start=1):
        geometry = local_geometry(
            q_tensor, s_tensor,
            local_R_order=0, density_order=0, york_order=1,
            progress=lambda ev, d=name: progress_cb("geometry", d, ev),
        )
        local_by_direction[name] = {"q": q_tensor, "s": s_tensor, "geometry": geometry}
        if on_direction_done is not None:
            on_direction_done(index, name)
        emit_progress(
            phase="input_construction", step=index, of=2, unit="directions",
            m={"canonical_modal_directions_built": index},
        )
    return basis, local_by_direction


def _build_sheared_basis(verify_work, basis):
    """Build exact within-parity sheared basis' = basis * M (M[0,1]=1/2, M[7,8]=-1/3)."""
    matrix = [[F(i == j) for j in range(10)] for i in range(10)]
    inverse = [[F(i == j) for j in range(10)] for i in range(10)]
    matrix[0][1], matrix[7][8] = F(1, 2), F(-1, 3)
    inverse[0][1], inverse[7][8] = F(-1, 2), F(1, 3)
    matrix = tuple(map(tuple, matrix))
    inverse = tuple(map(tuple, inverse))

    verify_work.ops(2000)
    verify_work.store(200)
    for prod_name, left, right in (("M*M_inv", matrix, inverse), ("M_inv*M", inverse, matrix)):
        for i in range(10):
            for j in range(10):
                val = sum((left[i][k] * right[k][j] for k in range(10)), F(0))
                if val != F(i == j):
                    raise AssertionError(f"Shear inverse identity failed for {prod_name}[{i},{j}]")

    sheared = []
    for a in range(10):
        # e'_a = sum_b e_b M[b, a]  <==>  basis' = basis * M
        tensor = []
        for i in range(3):
            row = []
            for j in range(3):
                acc = {}
                for b in range(10):
                    if matrix[b][a]:
                        acc = verify_work.poly_add(acc, basis[b][i][j], matrix[b][a])
                row.append(acc)
            tensor.append(row)
        sheared.append(tensor)
    return matrix, inverse, sheared


def _extract_profile_entry(source_entry, profile_kind):
    if profile_kind.startswith("component_"):
        axis = int(profile_kind.split("_")[1])
        comps = source_entry.get("components")
        if not isinstance(comps, (tuple, list)) or len(comps) != 3:
            raise AssertionError("Source entry must contain exactly three Cartesian components")
        entry = comps[axis]
        if entry.get("axis") != axis:
            raise AssertionError(f"Component axis mismatch at {profile_kind}")
        return entry
    if profile_kind not in source_entry:
        raise AssertionError("Source entry missing required profile: " + profile_kind)
    return source_entry[profile_kind]


def _strict_opt_int_eq(actual, expected):
    if expected is None:
        return actual is None
    return type(actual) is int and actual == expected


def _verify_case_modal_plan(verify_work, case_name, catalog, modal_plan, solid_harmonic_fn, modal_caps):
    """Independent verification of all 50 profiles, support summaries, and encountered harmonic norms."""
    if not isinstance(modal_plan, Mapping) or modal_plan.get("passed") is not True:
        raise AssertionError(f"{case_name}: modal_plan did not report passed=True")
    if modal_plan.get("labels") != LABELS:
        raise AssertionError(f"{case_name}: modal_plan labels do not match E0..E4, B0..B4")
    beta = modal_plan.get("gaussian_beta")
    if type(beta) is not F or beta != F(1):
        raise AssertionError(f"{case_name}: modal_plan gaussian_beta must be exact Fraction(1)")
    sources = modal_plan.get("sources")
    if not isinstance(sources, (tuple, list)) or len(sources) != 10:
        raise AssertionError(f"{case_name}: modal_plan must retain all 10 ordered sources")
    raw_b1 = catalog.get("b1")
    if not isinstance(raw_b1, (tuple, list)) or len(raw_b1) != 10 or any(len(v) != 3 for v in raw_b1):
        raise AssertionError(f"{case_name}: catalog['b1'] must contain ten 3-component vectors")
    gram_bar = catalog.get("gram_bar")
    if (not isinstance(gram_bar, (tuple, list)) or len(gram_bar) != 10
            or any(not isinstance(row, (tuple, list)) or len(row) != 10 or any(type(v) is not F for v in row)
                   for row in gram_bar)):
        raise AssertionError(f"{case_name}: catalog['gram_bar'] must be a 10x10 matrix of exact Fractions")

    unavailable = modal_plan.get("unavailable", {})
    for key in UNAVAILABLE_OUTPUTS:
        entry = unavailable.get(key)
        if not isinstance(entry, Mapping) or entry.get("available") is not False or entry.get("value") is not None:
            raise AssertionError(f"{case_name}: output must remain unavailable: {key}")

    work = modal_plan.get("work", {})
    for zero_key in ("green_solves", "field_evaluations", "numerical_quadratures", "geometry_rebuilds"):
        if work.get(zero_key) != 0:
            raise AssertionError(f"{case_name}: unexpected nonzero modal work counter {zero_key}")
    if work.get("fixture_targets_used") is not False or work.get("cap_adequacy_measured") is not False:
        raise AssertionError(f"{case_name}: invalid modal work provenance flags")

    recorded_harmonics = {}
    profile_rows = []
    encountered_modes = set()
    comp_modes = set()
    div_modes = set()
    rd_modes = set()
    comp_max_deg = 0
    div_max_deg = 0
    rd_max_deg = 0
    nonzero_source_indices = []
    exact_zero_source_indices = []

    for a in range(10):
        src = sources[a]
        label = LABELS[a]
        if src.get("label") != label or src.get("index") != a or src.get("beta") != F(1):
            raise AssertionError(f"{case_name}: source slot {a} metadata mismatch")
        vec = catalog["b1"][a]
        expected_by_kind = {
            "component_0": vec[0],
            "component_1": vec[1],
            "component_2": vec[2],
            "radial_dot": verify_work.expected_radial_dot(vec),
            "divergence": verify_work.expected_divergence(vec, beta),
        }
        for profile_kind in PROFILE_KINDS:
            entry = _extract_profile_entry(src, profile_kind)
            expected_poly = expected_by_kind[profile_kind]
            if entry.get("beta") != F(1):
                raise AssertionError(f"{case_name} {label} {profile_kind}: beta != 1")
            if entry.get("reconstruction_exact") is not True or entry.get("remainder_terms") != 0:
                raise AssertionError(f"{case_name} {label} {profile_kind}: reported non-exact reconstruction")

            profiles = entry.get("profiles")
            rebuilt_poly, radial_coeff_count = verify_work.reconstruct_profile(
                profiles, solid_harmonic_fn, recorded_harmonics
            )
            comp = verify_work.compare_polys(rebuilt_poly, expected_poly)
            expected_zero = len(expected_poly) == 0
            expected_deg = max((sum(p) for p in expected_poly), default=0)
            expected_modes = tuple(sorted(profiles.keys()))
            expected_max_ell = max((ell for ell, _ in expected_modes), default=None)
            expected_max_s_degree = max((max(s_poly) for s_poly in profiles.values()), default=None)
            expected_min_r_power = min(
                (ell + 2 * k for (ell, _), s_poly in profiles.items() for k in s_poly),
                default=None,
            )
            expected_max_r_power = max(
                (ell + 2 * k for (ell, _), s_poly in profiles.items() for k in s_poly),
                default=None,
            )
            reported_modes = entry.get("modes")
            meta_ok = (
                entry.get("exact_zero") is expected_zero
                and type(entry.get("source_terms")) is int
                and entry.get("source_terms") == len(expected_poly)
                and type(entry.get("cartesian_degree")) is int
                and entry.get("cartesian_degree") == expected_deg
                and isinstance(reported_modes, (tuple, list))
                and tuple(reported_modes) == expected_modes
                and _strict_opt_int_eq(entry.get("max_ell"), expected_max_ell)
                and _strict_opt_int_eq(entry.get("max_s_degree"), expected_max_s_degree)
                and _strict_opt_int_eq(entry.get("min_r_power"), expected_min_r_power)
                and _strict_opt_int_eq(entry.get("max_r_power"), expected_max_r_power)
            )
            row_passed = bool(comp["exact_match"] and meta_ok)
            encountered_modes.update(expected_modes)
            if profile_kind.startswith("component_"):
                comp_modes.update(expected_modes)
                comp_max_deg = max(comp_max_deg, expected_deg)
            elif profile_kind == "divergence":
                div_modes.update(expected_modes)
                div_max_deg = max(div_max_deg, expected_deg)
            elif profile_kind == "radial_dot":
                rd_modes.update(expected_modes)
                rd_max_deg = max(rd_max_deg, expected_deg)
            row = {
                "case": case_name,
                "source_index": a,
                "source_label": label,
                "profile_kind": profile_kind,
                "passed": row_passed,
                "exact_zero": expected_zero,
                "reported_exact_zero": entry.get("exact_zero"),
                "expected_terms": comp["expected_terms"],
                "rebuilt_terms": comp["rebuilt_terms"],
                "key_union_size": comp["key_union_size"],
                "mismatched_keys": comp["mismatched_keys"],
                "cartesian_degree": expected_deg,
                "mode_count": len(profiles),
                "radial_coeff_count": radial_coeff_count,
                "max_ell": expected_max_ell,
                "max_s_degree": expected_max_s_degree,
                "min_r_power": expected_min_r_power,
                "max_r_power": expected_max_r_power,
            }
            profile_rows.append(row)
            if not row_passed:
                raise AssertionError(
                    f"{case_name} {label} {profile_kind}: independent Cartesian reconstruction or metadata mismatch "
                    f"(mismatched_keys={comp['mismatched_keys']}, meta_ok={meta_ok})"
                )
        expected_src_zero = all(len(vec[axis]) == 0 for axis in range(3))
        if src.get("exact_zero") is not expected_src_zero:
            raise AssertionError(f"{case_name} {label}: source exact_zero flag mismatch")
        if expected_src_zero:
            exact_zero_source_indices.append(a)
        else:
            nonzero_source_indices.append(a)

    if len(profile_rows) != EXPECTED_PROFILES_PER_CASE:
        raise AssertionError(f"{case_name}: expected {EXPECTED_PROFILES_PER_CASE} verified profiles, got {len(profile_rows)}")

    reported_norms = modal_plan.get("angular_norms_over_4pi")
    if not isinstance(reported_norms, Mapping):
        raise AssertionError(f"{case_name}: angular_norms_over_4pi must be a mapping")
    support = modal_plan.get("support")
    if not isinstance(support, Mapping):
        raise AssertionError(f"{case_name}: modal_plan.support must be a mapping")
    if set(reported_norms.keys()) != encountered_modes:
        raise AssertionError(f"{case_name}: angular_norms_over_4pi keys do not match encountered mode union")

    expected_support = {
        "declared_max_component_ell": modal_caps["max_component_ell"],
        "declared_max_scalar_ell": modal_caps["max_scalar_ell"],
        "declared_max_degree": modal_caps["max_degree"],
        "measured_component_max_cartesian_degree": comp_max_deg,
        "measured_component_max_ell": max((ell for ell, _ in comp_modes), default=None),
        "measured_divergence_max_cartesian_degree": div_max_deg,
        "measured_divergence_max_ell": max((ell for ell, _ in div_modes), default=None),
        "measured_radial_dot_max_cartesian_degree": rd_max_deg,
        "measured_radial_dot_max_ell": max((ell for ell, _ in rd_modes), default=None),
        "measured_scalar_max_ell": max((ell for ell, _ in (div_modes | rd_modes)), default=None),
        "component_modes": tuple(sorted(comp_modes)),
        "divergence_modes": tuple(sorted(div_modes)),
        "radial_dot_modes": tuple(sorted(rd_modes)),
        "all_modes": tuple(sorted(encountered_modes)),
        "nonzero_source_indices": tuple(nonzero_source_indices),
        "exact_zero_source_indices": tuple(exact_zero_source_indices),
    }
    for key, expected_val in expected_support.items():
        actual_val = support.get(key)
        if isinstance(expected_val, tuple):
            ok_field = isinstance(actual_val, (tuple, list)) and tuple(actual_val) == expected_val
        else:
            ok_field = _strict_opt_int_eq(actual_val, expected_val)
        if not ok_field:
            raise AssertionError(
                f"{case_name}: support.{key} mismatch (reported={actual_val!r}, verified={expected_val!r})"
            )

    norm_rows = []
    for mode in sorted(encountered_modes):
        ell, m = mode
        h_poly = recorded_harmonics[mode]
        reported = reported_norms[mode]
        if type(reported) is not F or reported <= 0:
            raise AssertionError(f"{case_name}: norm for {mode} must be positive exact Fraction")
        moment = verify_work.moment_norm(h_poly)
        formula = verify_work.closed_form_norm(ell, m)
        ok = reported == moment == formula and moment > 0
        row = {
            "case": case_name,
            "ell": ell,
            "m": m,
            "passed": ok,
            "harmonic_terms": len(h_poly),
            "reported_norm": exact_to_json(reported),
            "moment_norm": exact_to_json(moment),
            "formula_norm": exact_to_json(formula),
        }
        norm_rows.append(row)
        if not ok:
            raise AssertionError(
                f"{case_name} mode {mode}: angular norm mismatch "
                f"(reported={reported}, moment={moment}, formula={formula})"
            )

    return profile_rows, norm_rows, recorded_harmonics, expected_support


def _verify_shear_covector(verify_work, matrix, orig_catalog, sheared_catalog, orig_plan, sheared_plan):
    """Independent check of physical Q/S invariance, G'=M^T G M, and 50-profile P'=M^T P."""
    if sheared_catalog["q"] != orig_catalog["q"] or sheared_catalog["s"] != orig_catalog["s"]:
        raise AssertionError("Sheared catalog altered physical Q or S")

    orig_gram = orig_catalog["gram_bar"]
    sheared_gram = sheared_catalog["gram_bar"]
    verify_work.ops(3000)
    gram_mismatches = 0
    for i in range(10):
        for j in range(10):
            # (M^T G M)[i, j] = sum_{p, q} M[p, i] * G[p, q] * M[q, j]
            expected_g = F(0)
            for p in range(10):
                if matrix[p][i]:
                    for q in range(10):
                        if matrix[q][j]:
                            expected_g = verify_work.coeff(
                                expected_g + verify_work.coeff(
                                    verify_work.coeff(matrix[p][i] * orig_gram[p][q]) * matrix[q][j]
                                )
                            )
            if sheared_gram[i][j] != expected_g:
                gram_mismatches += 1
    nondiag_ok = sheared_gram[0][1] != F(0) and sheared_gram[7][8] != F(0)
    gram_evidence = {
        "passed": gram_mismatches == 0 and nondiag_ok,
        "entries_checked": 100,
        "mismatched_entries": gram_mismatches,
        "nondiagonal_exercised": nondiag_ok,
        "gram_bar_0_1": exact_to_json(sheared_gram[0][1]),
        "gram_bar_7_8": exact_to_json(sheared_gram[7][8]),
    }
    if not gram_evidence["passed"]:
        raise AssertionError(
            f"Sheared Gram verification failed (mismatches={gram_mismatches}, nondiag_ok={nondiag_ok})"
        )

    shear_rows = []
    for a in range(10):
        label = LABELS[a]
        contributing = [(b, matrix[b][a]) for b in range(10) if matrix[b][a]]
        for profile_kind in PROFILE_KINDS:
            actual_entry = _extract_profile_entry(sheared_plan["sources"][a], profile_kind)
            actual_profiles = actual_entry["profiles"]

            input_modes = set()
            for b, _ in contributing:
                input_modes.update(_extract_profile_entry(orig_plan["sources"][b], profile_kind)["profiles"].keys())

            expected_profiles = {}
            cancelled_to_zero = 0
            expected_nonzero = 0
            for mode in sorted(input_modes):
                k_union_in = set()
                for b, _ in contributing:
                    k_union_in.update(
                        _extract_profile_entry(orig_plan["sources"][b], profile_kind)["profiles"].get(mode, {}).keys()
                    )
                mode_out = {}
                for k in sorted(k_union_in):
                    verify_work.ops(2 * len(contributing))
                    val = F(0)
                    nonzero_terms = 0
                    for b, coeff_m in contributing:
                        c_b = _extract_profile_entry(orig_plan["sources"][b], profile_kind)["profiles"].get(mode, {}).get(k, F(0))
                        if c_b:
                            nonzero_terms += 1
                            val = verify_work.coeff(val + verify_work.coeff(coeff_m * c_b))
                    if val:
                        mode_out[k] = val
                        expected_nonzero += 1
                    elif nonzero_terms > 0:
                        cancelled_to_zero += 1
                if mode_out:
                    expected_profiles[mode] = mode_out

            mode_union = set(actual_profiles.keys()) | set(expected_profiles.keys())
            mismatched_entries = 0
            total_k_union = 0
            actual_nonzero = 0
            for mode in mode_union:
                act_s = actual_profiles.get(mode, {})
                exp_s = expected_profiles.get(mode, {})
                actual_nonzero += len(act_s)
                ks = set(act_s.keys()) | set(exp_s.keys())
                total_k_union += len(ks)
                verify_work.ops(len(ks))
                for k in ks:
                    if act_s.get(k, F(0)) != exp_s.get(k, F(0)):
                        mismatched_entries += 1

            expected_zero = len(expected_profiles) == 0
            actual_zero = len(actual_profiles) == 0
            zero_flag_ok = actual_entry.get("exact_zero") is actual_zero
            row_passed = mismatched_entries == 0 and expected_zero == actual_zero and zero_flag_ok
            row = {
                "source_index": a,
                "source_label": label,
                "profile_kind": profile_kind,
                "passed": row_passed,
                "mode_union_size": len(mode_union),
                "k_union_size": total_k_union,
                "expected_nonzero_entries": expected_nonzero,
                "actual_nonzero_entries": actual_nonzero,
                "cancelled_to_zero_entries": cancelled_to_zero,
                "mismatched_entries": mismatched_entries,
                "expected_exact_zero": expected_zero,
                "actual_exact_zero": actual_zero,
            }
            shear_rows.append(row)
            if not row_passed:
                raise AssertionError(
                    f"Shear covector P'=M^T P failed for {label} {profile_kind} "
                    f"(mismatched_entries={mismatched_entries}, expected_zero={expected_zero}, actual_zero={actual_zero})"
                )

    if len(shear_rows) != EXPECTED_SHEAR_PROFILES:
        raise AssertionError(f"Expected {EXPECTED_SHEAR_PROFILES} shear rows, got {len(shear_rows)}")
    return gram_evidence, shear_rows


def _aggregate_measured_support(case_summaries, verify_work):
    def opt_max(vals):
        present = [v for v in vals if v is not None]
        return max(present) if present else None

    return {
        "measured_component_max_ell": opt_max(c["measured_support"]["measured_component_max_ell"] for c in case_summaries),
        "measured_divergence_max_ell": opt_max(c["measured_support"]["measured_divergence_max_ell"] for c in case_summaries),
        "measured_radial_dot_max_ell": opt_max(c["measured_support"]["measured_radial_dot_max_ell"] for c in case_summaries),
        "measured_scalar_max_ell": opt_max(c["measured_support"]["measured_scalar_max_ell"] for c in case_summaries),
        "measured_component_max_cartesian_degree": opt_max(c["measured_support"]["measured_component_max_cartesian_degree"] for c in case_summaries),
        "measured_divergence_max_cartesian_degree": opt_max(c["measured_support"]["measured_divergence_max_cartesian_degree"] for c in case_summaries),
        "measured_radial_dot_max_cartesian_degree": opt_max(c["measured_support"]["measured_radial_dot_max_cartesian_degree"] for c in case_summaries),
        "independent_verification_maximum_coefficient_bits": verify_work.max_seen_bits,
        "reported_modal_work_maximum_coefficient_bits_diagnostic": max(
            c["modal_work"]["maximum_coefficient_bits"] for c in case_summaries
        ),
        "fischer_internal_bits_unchecked": True,
    }


def run_driver(config_path, output_dir, *, module_dir=None, module_loader=None):
    """Execute one bounded modal-projection control run after authorization verification."""
    start = time.monotonic()
    config_path = Path(config_path)
    output_dir = Path(output_dir)

    config_sha = sha256_file(config_path)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    auth = validate_launch_authorization(config)
    validate_config_structure(config)

    output_dir.mkdir(parents=True, exist_ok=True)
    result_path = output_dir / RESULT_FILENAME
    ledger_path = output_dir / PROGRESS_LEDGER_FILENAME
    evidence_budget = _EvidenceBudget(
        config["control_caps"]["max_evidence_bytes"],
        config["control_caps"]["max_progress_ledger_bytes"],
    )

    emit_progress(phase="setup", step=0, of=1, unit="checks")
    phase = "setup"
    phase_steps = {name: 0 for name in PLAN_PHASES}
    phase_timings = {}
    geometry_events = []
    case_summaries = []
    case_replay_files = {}
    ledger = None
    budget = None
    verify_work = None
    total_profiles_verified = 0
    total_norms_verified = 0
    current_case = None

    envelope = {
        "schema": RESULT_SCHEMA,
        "passed": False,
        "final_checks_passed": False,
        "incomplete": True,
        "status": "in_progress",
        "scope": (
            "exact spatial canonical modal projection controls only (pure_momentum_axis, "
            "monopole_mixed, monopole_mixed_sheared; 150 full profiles); York fields, "
            "quadrature, Ec, u4, independent H6, and amplitudes remain unavailable"
        ),
        "full_functional_validation": False,
        "physical_error_certified": False,
        "archived_targets_used": False,
        "unavailable_outputs": list(UNAVAILABLE_OUTPUTS),
        "cap_adequacy_measured": False,
        "fischer_internal_bits_unchecked": True,
        "unmetered_helper_work_covered_by_external_envelope_only": True,
        "launch_authorization": auth,
        "config_path": str(config_path.resolve()),
        "config_sha256": config_sha,
        "imported_source_pins": {},
        "frozen_scientific_commit": config.get("source_pins", {}).get("frozen_scientific_commit"),
        "python_version": sys.version,
        "python_isolated": bool(sys.flags.isolated),
        "platform": platform.platform(),
        "start_utc": datetime.now(timezone.utc).isoformat(),
        "end_utc": None,
        "elapsed_seconds": 0.0,
        "failed_phase": None,
        "failed_case": None,
        "phase_timings_seconds": phase_timings,
        "geometry_progress_events": geometry_events,
        "progress_ledger": PROGRESS_LEDGER_FILENAME,
        "progress_ledger_max_bytes": config["control_caps"]["max_progress_ledger_bytes"],
        "progress_ledger_bytes": 0,
        "progress_ledger_events": 0,
        "progress_ledger_sha256": None,
        "progress_ledger_error": None,
        "evidence_budget": evidence_budget.snapshot(),
        "cases_expected": len(EXPECTED_CASES),
        "cases_completed": 0,
        "profiles_expected": EXPECTED_PROFILES_TOTAL,
        "profiles_verified": 0,
        "norms_verified": 0,
        "shear_profiles_expected": EXPECTED_SHEAR_PROFILES,
        "shear_profiles_verified": 0,
        "case_summaries": case_summaries,
        "case_replay_files": case_replay_files,
        "measured_support_aggregate": None,
        "shear_verification": None,
        "verification_work": None,
        "shared_budget": None,
        "error": None,
    }

    try:
        evidence_budget.write_result_json(result_path, envelope)
        ledger = _ProgressLedger(ledger_path, evidence_budget, start)
        ledger.append("driver_started", {"config_sha256": config_sha, "phase": "setup"})

        t0 = time.monotonic()
        loader = _import_scientific_modules if module_loader is None else module_loader
        mods = loader(module_dir)
        imported_pins = _verify_and_record_pins(config, mods)
        envelope["imported_source_pins"] = imported_pins
        phase_timings["setup"] = round(time.monotonic() - t0, 6)
        phase_steps["setup"] = 1
        ledger.append("setup_completed", {
            "imported_modules": sorted(imported_pins),
            "elapsed_setup_seconds": phase_timings["setup"],
        })
        envelope["evidence_budget"] = evidence_budget.snapshot()
        evidence_budget.write_result_json(result_path, envelope)
        emit_progress(phase="setup", step=1, of=1, unit="checks")

        phase = "input_construction"
        t1 = time.monotonic()

        def on_geometry_progress(stage, direction, ev):
            entry = {"direction": direction, "stage": stage, "event": ev}
            geometry_events.append(entry)
            ledger.append("geometry_progress", entry)

        def on_direction_done(index, direction_name):
            phase_steps["input_construction"] = index
            ledger.append("direction_prepared", {"index": index, "direction": direction_name})

        basis, local_by_direction = _build_inputs(mods, on_geometry_progress, on_direction_done)
        budget = mods["spherical_york_reference"].WorkBudget(**config["shared_budget"])
        verify_work = _VerifyWork(budget, config["control_caps"])
        shear_matrix, shear_inverse, sheared_basis = _build_sheared_basis(verify_work, basis)
        phase_timings["input_construction"] = round(time.monotonic() - t1, 6)
        ledger.append("shear_basis_constructed", {
            "orientation": "basis' = basis * M",
            "entries": {"(0,1)": "1/2", "(7,8)": "-1/3"},
            "inverse_verified": True,
        })

        phase = "projection_cases"
        t2 = time.monotonic()
        case_specs = (
            ("pure_momentum_axis", "pure_momentum_axis", False, basis),
            ("monopole_mixed", "monopole_mixed", False, basis),
            ("monopole_mixed_sheared", "monopole_mixed", True, sheared_basis),
        )
        catalogs_by_case = {}
        modal_plans_by_case = {}
        prepare_fn = mods["spatial_canonical_sources"].prepare_spatial_canonical
        project_fn = mods["spatial_canonical_modal"].project_canonical_sources
        modal_to_json_fn = mods["spatial_canonical_modal"].modal_to_json
        solid_harmonic_fn = mods["solid_harmonic_reference"].solid_harmonic

        for case_index, (case_name, direction_name, is_sheared, case_basis) in enumerate(case_specs, start=1):
            current_case = case_name
            t_case = time.monotonic()
            ledger.append("case_started", {
                "case_index": case_index,
                "case": case_name,
                "direction": direction_name,
                "sheared": is_sheared,
            })

            def on_compiler_progress(ev, cname=case_name):
                stage = ev.get("stage")
                if stage in (
                    "spatial_canonical_Gram_prepared",
                    "spatial_canonical_sources_completed",
                    "spatial_canonical_sources_failure",
                ):
                    ledger.append("compiler_stage", {
                        "case": cname,
                        "stage": stage,
                        "work": ev.get("work"),
                        "failure_result": ev.get("failure_result"),
                    })

            catalog = prepare_fn(
                local_by_direction[direction_name],
                case_basis,
                budget=budget,
                caps=config["compiler_caps"],
                progress=on_compiler_progress,
            )

            def on_modal_progress(ev, cname=case_name):
                stage = ev.get("stage")
                if stage == "spatial_canonical_modal_source_projected":
                    ledger.append("modal_source_projected", {
                        "case": cname,
                        "completed": ev.get("completed"),
                        "total": ev.get("total"),
                        "source": ev.get("source"),
                    })
                elif stage in ("spatial_canonical_modal_completed", "spatial_canonical_modal_failure"):
                    ledger.append("modal_stage", {
                        "case": cname,
                        "stage": stage,
                        "work": ev.get("work"),
                        "failure_result": ev.get("failure_result"),
                    })

            modal_plan = project_fn(
                catalog,
                budget=budget,
                caps=config["modal_caps"],
                progress=on_modal_progress,
            )
            profile_rows, norm_rows, recorded_harmonics, verified_support = _verify_case_modal_plan(
                verify_work, case_name, catalog, modal_plan, solid_harmonic_fn, config["modal_caps"]
            )
            catalogs_by_case[case_name] = catalog
            modal_plans_by_case[case_name] = modal_plan

            replay_name = replay_filename_for_case(case_name)
            replay_payload = {
                "schema": REPLAY_SCHEMA,
                "case": case_name,
                "direction": direction_name,
                "sheared": is_sheared,
                "labels": list(LABELS),
                "gaussian_beta": exact_to_json(F(1)),
                "gram_bar": exact_to_json(catalog["gram_bar"]),
                "source_vectors_b1": [
                    {
                        "label": LABELS[a],
                        "index": a,
                        "components": [sparse_poly_to_json(catalog["b1"][a][axis]) for axis in range(3)],
                    }
                    for a in range(10)
                ],
                "modal_plan": modal_to_json_fn(modal_plan),
                "encountered_harmonic_polynomials": [
                    {
                        "mode": [ell, m],
                        "polynomial": sparse_poly_to_json(recorded_harmonics[(ell, m)]),
                    }
                    for (ell, m) in sorted(recorded_harmonics)
                ],
                "profile_comparison_rows": profile_rows,
                "norm_comparison_rows": norm_rows,
                "compiler_work": exact_to_json(catalog["work"]),
                "modal_work": exact_to_json(modal_plan["work"]),
                "verification_work": verify_work.snapshot(),
                "shared_budget": budget.snapshot(),
            }
            replay_sha, replay_bytes = evidence_budget.write_replay_json(output_dir / replay_name, replay_payload)
            case_replay_files[case_name] = {
                "filename": replay_name,
                "sha256": replay_sha,
                "bytes": replay_bytes,
            }

            zero_profiles = sum(1 for r in profile_rows if r["exact_zero"])
            total_profiles_verified += len(profile_rows)
            total_norms_verified += len(norm_rows)
            case_summary = {
                "case": case_name,
                "direction": direction_name,
                "sheared": is_sheared,
                "passed": True,
                "elapsed_seconds": round(time.monotonic() - t_case, 6),
                "profiles_verified": len(profile_rows),
                "zero_profiles_retained": zero_profiles,
                "nonzero_profiles": len(profile_rows) - zero_profiles,
                "norms_verified": len(norm_rows),
                "measured_support": exact_to_json(verified_support),
                "compiler_work": exact_to_json(catalog["work"]),
                "modal_work": exact_to_json(modal_plan["work"]),
                "replay_file": case_replay_files[case_name],
            }
            case_summaries.append(case_summary)
            phase_steps["projection_cases"] = case_index
            envelope["cases_completed"] = case_index
            envelope["profiles_verified"] = total_profiles_verified
            envelope["norms_verified"] = total_norms_verified
            envelope["verification_work"] = verify_work.snapshot()
            envelope["shared_budget"] = budget.snapshot()
            envelope["evidence_budget"] = evidence_budget.snapshot()

            ledger.append("case_completed", {
                "case_index": case_index,
                "case": case_name,
                "profiles_verified": len(profile_rows),
                "zero_profiles_retained": zero_profiles,
                "norms_verified": len(norm_rows),
                "measured_support": case_summary["measured_support"],
                "replay_file": case_replay_files[case_name],
                "shared_budget": budget.snapshot(),
            })
            evidence_budget.write_result_json(result_path, envelope)
            emit_progress(
                phase="projection_cases", step=case_index, of=3, unit="cases",
                m={
                    "canonical_modal_cases_completed": case_index,
                    "canonical_modal_profiles_verified": total_profiles_verified,
                },
            )
        current_case = None
        phase_timings["projection_cases"] = round(time.monotonic() - t2, 6)

        phase = "shear_verification"
        t3 = time.monotonic()
        gram_evidence, shear_rows = _verify_shear_covector(
            verify_work,
            shear_matrix,
            catalogs_by_case["monopole_mixed"],
            catalogs_by_case["monopole_mixed_sheared"],
            modal_plans_by_case["monopole_mixed"],
            modal_plans_by_case["monopole_mixed_sheared"],
        )
        phase_timings["shear_verification"] = round(time.monotonic() - t3, 6)
        phase_steps["shear_verification"] = 1
        shear_summary = {
            "passed": True,
            "source_direction": "monopole_mixed",
            "orientation": "basis' = basis * M",
            "formula": "e'_a = sum_b e_b M[b,a]; P'_a = sum_b M[b,a] P_b = (M^T P)_a",
            "matrix_M": exact_to_json(shear_matrix),
            "matrix_M_inverse": exact_to_json(shear_inverse),
            "gram_congruence": gram_evidence,
            "profiles_verified": len(shear_rows),
            "rows": shear_rows,
        }
        envelope["shear_verification"] = shear_summary
        envelope["shear_profiles_verified"] = len(shear_rows)
        ledger.append("shear_verification_completed", {
            "passed": True,
            "profiles_verified": len(shear_rows),
            "gram_congruence": gram_evidence,
            "shared_budget": budget.snapshot(),
        })
        emit_progress(
            phase="shear_verification", step=1, of=1, unit="matrix_check",
            m={
                "canonical_modal_cases_completed": len(EXPECTED_CASES),
                "canonical_modal_profiles_verified": total_profiles_verified,
            },
        )

        phase = "export"
        t4 = time.monotonic()
        if (len(case_summaries) != len(EXPECTED_CASES)
                or total_profiles_verified != EXPECTED_PROFILES_TOTAL
                or len(shear_rows) != EXPECTED_SHEAR_PROFILES):
            raise AssertionError("Final modal control coverage count mismatch")
        if ledger.error is not None or evidence_budget.error is not None:
            raise RuntimeError("Evidence accounting error prior to final export")
        for cname in EXPECTED_CASES:
            info = case_replay_files.get(cname)
            if not info or sha256_file(output_dir / info["filename"]) != info["sha256"]:
                raise RuntimeError("Case replay file missing or SHA256 mismatch: " + cname)

        measured_agg = _aggregate_measured_support(case_summaries, verify_work)
        ledger.append("modal_controls_completed", {
            "cases_completed": len(EXPECTED_CASES),
            "profiles_verified": total_profiles_verified,
            "norms_verified": total_norms_verified,
            "shear_profiles_verified": len(shear_rows),
            "measured_support_aggregate": measured_agg,
            "verification_work": verify_work.snapshot(),
            "shared_budget": budget.snapshot(),
        })
        ledger.close()
        if ledger.error is not None:
            raise RuntimeError("Progress ledger close failed: " + ledger.error)
        ledger_sha = sha256_file(ledger_path)

        envelope["measured_support_aggregate"] = measured_agg
        envelope["verification_work"] = verify_work.snapshot()
        envelope["shared_budget"] = budget.snapshot()
        envelope["progress_ledger_bytes"] = ledger.bytes_written
        envelope["progress_ledger_events"] = ledger.events_written
        envelope["progress_ledger_sha256"] = ledger_sha
        envelope["progress_ledger_error"] = None
        envelope["final_checks_passed"] = True
        envelope["incomplete"] = False
        envelope["passed"] = True
        envelope["status"] = "passed"
        envelope["end_utc"] = datetime.now(timezone.utc).isoformat()
        envelope["elapsed_seconds"] = round(time.monotonic() - start, 6)
        phase_timings["export"] = round(time.monotonic() - t4, 6)
        envelope["evidence_budget"] = evidence_budget.snapshot()

        written_sha, written_bytes = evidence_budget.write_result_json(result_path, envelope, enforce_cap=True)
        verified = json.loads(result_path.read_text(encoding="utf-8"))
        if (verified.get("passed") is not True
                or verified.get("final_checks_passed") is not True
                or verified.get("incomplete") is not False
                or verified.get("cases_completed") != len(EXPECTED_CASES)
                or verified.get("profiles_verified") != EXPECTED_PROFILES_TOTAL
                or verified.get("shear_profiles_verified") != EXPECTED_SHEAR_PROFILES
                or verified.get("progress_ledger_sha256") != ledger_sha):
            raise RuntimeError("Durable modal control result verification failed")

        phase_steps["export"] = 1
        # Provisional child completion only; supervisor owns terminal canonical_modal_controls_passed.
        emit_progress(
            phase="export", step=1, of=1, unit="bundle",
            m={
                "canonical_modal_child_completed": 1,
                "canonical_modal_cases_completed": len(EXPECTED_CASES),
                "canonical_modal_profiles_verified": total_profiles_verified,
            },
        )
        return {
            "passed": True,
            "result_path": str(result_path),
            "result_sha256": written_sha,
            "result_bytes": written_bytes,
            "ledger_path": str(ledger_path),
            "ledger_sha256": ledger_sha,
            "case_replay_files": case_replay_files,
        }
    except Exception as exc:
        snapshot_errors = {}
        if verify_work is not None:
            try:
                envelope["verification_work"] = verify_work.snapshot()
            except Exception as snap_exc:
                snapshot_errors["verification_work"] = repr(snap_exc)
        if budget is not None:
            try:
                envelope["shared_budget"] = budget.snapshot()
            except Exception as snap_exc:
                snapshot_errors["shared_budget"] = repr(snap_exc)
        if snapshot_errors:
            envelope["snapshot_refresh_errors"] = snapshot_errors

        ledger_close_err = None
        if ledger is not None:
            if ledger.error is None and evidence_budget.error is None:
                try:
                    ledger.append("driver_failure", {
                        "phase": phase,
                        "case": current_case,
                        "exception": type(exc).__name__,
                        "message": str(exc),
                        "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
                        "verification_work": envelope.get("verification_work"),
                        "shared_budget": envelope.get("shared_budget"),
                    })
                except Exception:
                    pass
            try:
                ledger.close()
            except Exception as close_exc:
                ledger_close_err = repr(close_exc)
        envelope["passed"] = False
        envelope["final_checks_passed"] = False
        envelope["incomplete"] = True
        envelope["status"] = "failed"
        envelope["failed_phase"] = phase
        envelope["failed_case"] = current_case
        envelope["end_utc"] = datetime.now(timezone.utc).isoformat()
        envelope["elapsed_seconds"] = round(time.monotonic() - start, 6)
        envelope["evidence_budget"] = evidence_budget.snapshot()
        if ledger is not None:
            envelope["progress_ledger_bytes"] = ledger.bytes_written
            envelope["progress_ledger_events"] = ledger.events_written
            envelope["progress_ledger_error"] = ledger.error or ledger_close_err or evidence_budget.error
        if ledger_path.is_file():
            try:
                envelope["progress_ledger_sha256"] = sha256_file(ledger_path)
            except Exception:
                pass
        envelope["error"] = {
            "exception": type(exc).__name__,
            "message": str(exc),
            "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
            "traceback": traceback.format_exc(),
        }
        try:
            evidence_budget.write_result_json(result_path, envelope, enforce_cap=False)
        except Exception:
            pass
        phase_of, phase_unit = PLAN_PHASES.get(phase, (1, "checks"))
        emit_progress(
            phase=phase, step=phase_steps.get(phase, 0), of=phase_of, unit=phase_unit,
            m={
                "canonical_modal_child_completed": 0,
                "canonical_modal_cases_completed": len(case_summaries),
                "canonical_modal_profiles_verified": total_profiles_verified,
            },
        )
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description="Bounded spatial canonical modal projection controls driver.")
    parser.add_argument("--config", required=True, help="Path to canonical_modal_control_config.json")
    parser.add_argument("--output-dir", required=True, help="Output directory for atomic results and replay bundles")
    parser.add_argument("--module-dir", default=None, help="Directory holding staged quantum_bridge modules")
    args = parser.parse_args(argv)
    try:
        run_driver(args.config, args.output_dir, module_dir=args.module_dir)
    except Exception as exc:
        sys.stderr.write(f"canonical_modal_control_driver failed: {type(exc).__name__}: {exc}\n")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
