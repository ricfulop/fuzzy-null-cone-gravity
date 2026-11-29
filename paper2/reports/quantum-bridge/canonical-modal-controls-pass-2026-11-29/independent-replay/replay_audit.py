#!/usr/bin/env python3
"""Standalone stdlib-only Fraction arithmetic audit for run a7a9f20b-5cc8-4a5c-a78e-0e0978a16f80.

Reads ONLY whitelisted saved JSON/JSONL outputs from the runtime directory:
  - canonical-modal-control-results.json
  - canonical-modal-control-progress.jsonl
  - case-pure_momentum_axis-replay.json
  - case-monopole_mixed-replay.json
  - case-monopole_mixed_sheared-replay.json

Performs zero project/scientific imports, zero source evaluations, and zero
float arithmetic on exact rational quantities.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import time
from typing import Any


DEFAULT_RUNTIME_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/local-runs/"
    "a7a9f20b-5cc8-4a5c-a78e-0e0978a16f80/repo/paper2/reports/"
    "spatial-canonical-modal-controls-runtime"
)
DEFAULT_OUTPUT_PATH = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "coordination/original-goals-sprint-2026-11-28/"
    "canonical-modal-run-a7a9f20b-review/replay-audit-output.json"
)

EXPECTED_CASES = (
    "pure_momentum_axis",
    "monopole_mixed",
    "monopole_mixed_sheared",
)
EXPECTED_LABELS = ("E0", "E1", "E2", "E3", "E4", "B0", "B1", "B2", "B3", "B4")
PROFILE_KINDS = (
    "component_0",
    "component_1",
    "component_2",
    "divergence",
    "radial_dot",
)
EXPECTED_UNAVAILABLE = (
    "g_York",
    "g_total",
    "kappa",
    "Ec",
    "gram_square_energy",
    "u4",
    "independent_H6",
    "four_graviton_amplitude",
)
WHITELISTED_FILENAMES = frozenset(
    {
        "canonical-modal-control-results.json",
        "canonical-modal-control-progress.jsonl",
        "case-pure_momentum_axis-replay.json",
        "case-monopole_mixed-replay.json",
        "case-monopole_mixed_sheared-replay.json",
    }
)
FRAC_RE = re.compile(r"^[+-]?\d+(?:/\d+)?$")

Poly = dict[tuple[int, int, int], Fraction]
ProfileMap = dict[tuple[int, int], dict[int, Fraction]]


def sha256_file(path: Path) -> tuple[str, int]:
    data = path.read_bytes()
    return hashlib.sha256(data).hexdigest(), len(data)


def read_whitelisted_json(runtime_dir: Path, filename: str) -> Any:
    if filename not in WHITELISTED_FILENAMES:
        raise ValueError(f"Refused non-whitelisted filename: {filename}")
    return json.loads((runtime_dir / filename).read_text(encoding="utf-8"))


def is_strict_int(value: Any) -> bool:
    return type(value) is int


def strict_opt_int_eq(actual: Any, expected: int | None) -> bool:
    if expected is None:
        return actual is None
    return is_strict_int(actual) and actual == expected


def decode_exact(value: Any, ctx: str) -> Fraction:
    if isinstance(value, bool) or isinstance(value, float):
        raise ValueError(f"{ctx}: illegal bool/float exact value {value!r}")
    if is_strict_int(value):
        return Fraction(value)
    if isinstance(value, str):
        if not FRAC_RE.match(value):
            raise ValueError(f"{ctx}: invalid rational string {value!r}")
        if "/" in value:
            num_s, den_s = value.split("/", 1)
            den = int(den_s)
            if den <= 0:
                raise ValueError(f"{ctx}: non-positive denominator in {value!r}")
            return Fraction(int(num_s), den)
        return Fraction(int(value), 1)
    if isinstance(value, dict) and set(value.keys()) == {"fraction_hex"}:
        pair = value["fraction_hex"]
        if (
            not isinstance(pair, list)
            or len(pair) != 2
            or not all(isinstance(s, str) for s in pair)
        ):
            raise ValueError(f"{ctx}: malformed fraction_hex {value!r}")
        num = int(pair[0], 16)
        den = int(pair[1], 16)
        if den <= 0:
            raise ValueError(f"{ctx}: non-positive hex denominator in {value!r}")
        return Fraction(num, den)
    raise ValueError(f"{ctx}: unsupported exact value {value!r}")


def frac_bit_length(val: Fraction) -> int:
    return max(abs(val.numerator).bit_length(), val.denominator.bit_length())


def decode_poly(raw: Any, ctx: str) -> Poly:
    if not isinstance(raw, list):
        raise ValueError(f"{ctx}: polynomial must be a list")
    out: Poly = {}
    for idx, term in enumerate(raw):
        if not isinstance(term, dict) or set(term.keys()) != {"powers", "coeff"}:
            raise ValueError(f"{ctx}[{idx}]: malformed term {term!r}")
        pw = term["powers"]
        if (
            not isinstance(pw, list)
            or len(pw) != 3
            or not all(is_strict_int(p) and p >= 0 for p in pw)
        ):
            raise ValueError(f"{ctx}[{idx}]: invalid powers {pw!r}")
        key = (pw[0], pw[1], pw[2])
        if key in out:
            raise ValueError(f"{ctx}[{idx}]: duplicate monomial key {key}")
        coeff = decode_exact(term["coeff"], f"{ctx}[{idx}].coeff")
        if coeff == 0:
            raise ValueError(f"{ctx}[{idx}]: stored zero coefficient for {key}")
        out[key] = coeff
    return out


def decode_profiles(raw: Any, ctx: str) -> ProfileMap:
    if not isinstance(raw, list):
        raise ValueError(f"{ctx}: profiles must be a list")
    out: ProfileMap = {}
    prev_mode: tuple[int, int] | None = None
    for idx, item in enumerate(raw):
        if not isinstance(item, dict) or set(item.keys()) != {"key", "value"}:
            raise ValueError(f"{ctx}[{idx}]: malformed profile entry")
        mk = item["key"]
        if (
            not isinstance(mk, list)
            or len(mk) != 2
            or not all(is_strict_int(v) for v in mk)
        ):
            raise ValueError(f"{ctx}[{idx}]: invalid mode key {mk!r}")
        ell, m = mk[0], mk[1]
        if ell < 0 or abs(m) > ell:
            raise ValueError(f"{ctx}[{idx}]: out-of-range mode {(ell, m)}")
        mode = (ell, m)
        if mode in out:
            raise ValueError(f"{ctx}[{idx}]: duplicate mode {mode}")
        if prev_mode is not None and mode < prev_mode:
            raise ValueError(f"{ctx}[{idx}]: unsorted mode {mode} after {prev_mode}")
        prev_mode = mode

        k_list = item["value"]
        if not isinstance(k_list, list) or len(k_list) == 0:
            raise ValueError(f"{ctx}[{idx}]: mode {mode} has empty/invalid k list")
        k_map: dict[int, Fraction] = {}
        prev_k: int | None = None
        for k_idx, k_item in enumerate(k_list):
            if not isinstance(k_item, dict) or set(k_item.keys()) != {"key", "value"}:
                raise ValueError(f"{ctx}[{idx}][{k_idx}]: malformed k entry")
            k = k_item["key"]
            if not is_strict_int(k) or k < 0:
                raise ValueError(f"{ctx}[{idx}][{k_idx}]: invalid k {k!r}")
            if k in k_map:
                raise ValueError(f"{ctx}[{idx}][{k_idx}]: duplicate k={k}")
            if prev_k is not None and k < prev_k:
                raise ValueError(f"{ctx}[{idx}][{k_idx}]: unsorted k={k} after {prev_k}")
            prev_k = k
            coeff = decode_exact(k_item["value"], f"{ctx}[{idx}][{k_idx}].value")
            if coeff == 0:
                raise ValueError(f"{ctx}[{idx}][{k_idx}]: stored zero coefficient for k={k}")
            k_map[k] = coeff
        out[mode] = k_map
    return out


def decode_norm_table(raw: Any, ctx: str) -> dict[tuple[int, int], Fraction]:
    if not isinstance(raw, list):
        raise ValueError(f"{ctx}: angular_norms_over_4pi must be a list")
    out: dict[tuple[int, int], Fraction] = {}
    prev_mode: tuple[int, int] | None = None
    for idx, item in enumerate(raw):
        if not isinstance(item, dict) or set(item.keys()) != {"key", "value"}:
            raise ValueError(f"{ctx}[{idx}]: malformed norm entry")
        mk = item["key"]
        if (
            not isinstance(mk, list)
            or len(mk) != 2
            or not all(is_strict_int(v) for v in mk)
        ):
            raise ValueError(f"{ctx}[{idx}]: invalid mode {mk!r}")
        mode = (mk[0], mk[1])
        if mode in out:
            raise ValueError(f"{ctx}[{idx}]: duplicate mode {mode}")
        if prev_mode is not None and mode < prev_mode:
            raise ValueError(f"{ctx}[{idx}]: unsorted mode {mode}")
        prev_mode = mode
        val = decode_exact(item["value"], f"{ctx}[{idx}].value")
        if val <= 0:
            raise ValueError(f"{ctx}[{idx}]: non-positive norm {val}")
        out[mode] = val
    return out


def decode_matrix(raw: Any, size: int, ctx: str) -> list[list[Fraction]]:
    if not isinstance(raw, list) or len(raw) != size:
        raise ValueError(f"{ctx}: expected {size} rows")
    mat: list[list[Fraction]] = []
    for r, row in enumerate(raw):
        if not isinstance(row, list) or len(row) != size:
            raise ValueError(f"{ctx}[{r}]: expected {size} columns")
        mat.append([decode_exact(v, f"{ctx}[{r}][{c}]") for c, v in enumerate(row)])
    return mat


def poly_add(a: Poly, b: Poly, scale_b: Fraction = Fraction(1)) -> Poly:
    out = dict(a)
    if scale_b == 0:
        return out
    for pw, c in b.items():
        nv = out.get(pw, Fraction(0)) + scale_b * c
        if nv == 0:
            out.pop(pw, None)
        else:
            out[pw] = nv
    return out


def poly_mul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return {}
    out: Poly = {}
    for (ax, ay, az), ca in a.items():
        for (bx, by, bz), cb in b.items():
            key = (ax + bx, ay + by, az + bz)
            nv = out.get(key, Fraction(0)) + ca * cb
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def poly_diff(poly: Poly, axis: int) -> Poly:
    out: Poly = {}
    for pw, c in poly.items():
        exp = pw[axis]
        if exp > 0:
            npw = list(pw)
            npw[axis] = exp - 1
            out[(npw[0], npw[1], npw[2])] = c * exp
    return out


def poly_mul_coord(poly: Poly, axis: int) -> Poly:
    out: Poly = {}
    for pw, c in poly.items():
        npw = list(pw)
        npw[axis] += 1
        out[(npw[0], npw[1], npw[2])] = c
    return out


def poly_laplacian(poly: Poly) -> Poly:
    out: Poly = {}
    for axis in (0, 1, 2):
        d2 = poly_diff(poly_diff(poly, axis), axis)
        out = poly_add(out, d2)
    return out


def poly_degree(poly: Poly) -> int:
    if not poly:
        return 0
    return max(px + py + pz for (px, py, pz) in poly)


def poly_compare_union(expected: Poly, actual: Poly) -> tuple[int, int]:
    union_keys = set(expected.keys()) | set(actual.keys())
    mismatches = 0
    for key in union_keys:
        if expected.get(key, Fraction(0)) != actual.get(key, Fraction(0)):
            mismatches += 1
    return len(union_keys), mismatches


def r2_power_poly(k: int, cache: dict[int, Poly]) -> Poly:
    if k in cache:
        return cache[k]
    r2: Poly = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}
    cur: Poly = {(0, 0, 0): Fraction(1)}
    cache[0] = cur
    for p in range(1, k + 1):
        if p in cache:
            cur = cache[p]
        else:
            cur = poly_mul(cur, r2)
            cache[p] = cur
    return cache[k]


def odd_double_factorial(n: int) -> int:
    if n <= 0:
        return 1
    acc = 1
    for v in range(1, n + 1, 2):
        acc *= v
    return acc


def sphere_monomial_average(px: int, py: int, pz: int) -> Fraction:
    """Exact (1 / 4pi) int_{S^2} n_x^px n_y^py n_z^pz dOmega."""
    if (px & 1) or (py & 1) or (pz & 1):
        return Fraction(0)
    num = (
        odd_double_factorial(px - 1)
        * odd_double_factorial(py - 1)
        * odd_double_factorial(pz - 1)
    )
    den = odd_double_factorial(px + py + pz + 1)
    return Fraction(num, den)


def sphere_inner_product(p1: Poly, p2: Poly) -> Fraction:
    """Exact (1 / 4pi) int_{S^2} p1(n) p2(n) dOmega."""
    total = Fraction(0)
    for (ax, ay, az), ca in p1.items():
        for (bx, by, bz), cb in p2.items():
            avg = sphere_monomial_average(ax + bx, ay + by, az + bz)
            if avg != 0:
                total += ca * cb * avg
    return total


def closed_form_norm_over_4pi(ell: int, m: int) -> Fraction:
    am = abs(m)
    if am == 0:
        return Fraction(1, 2 * ell + 1)
    return Fraction(
        math.factorial(ell + am),
        2 * (2 * ell + 1) * math.factorial(ell - am),
    )


def independent_solid_harmonic(ell: int, m: int, r2_cache: dict[int, Poly]) -> Poly:
    """First-principles unnormalized real Condon-Shortley solid harmonic H_{ell,m}(x,y,z).

    Uses Rodrigues' formula for P_ell(t), differentiates |m| times, applies
    Condon-Shortley phase (-1)^|m|, lifts homogeneously to degree ell - |m| via
    r^2 = x^2 + y^2 + z^2, and multiplies by Re((x+iy)^m) for m >= 0 or
    Im((x+iy)^|m|) for m < 0.
    """
    am = abs(m)
    # 1. Expand (t^2 - 1)^ell as dict[power -> Fraction]
    poly_t: dict[int, Fraction] = {}
    for j in range(ell + 1):
        coeff = Fraction((-1) ** (ell - j) * math.comb(ell, j), 1)
        poly_t[2 * j] = coeff
    # 2. Differentiate ell + |m| times and divide by 2^ell * ell!
    deriv_order = ell + am
    scale = Fraction((-1) ** am, (2**ell) * math.factorial(ell))
    p_deriv: dict[int, Fraction] = {}
    for deg, coeff in poly_t.items():
        if deg >= deriv_order:
            fall = math.factorial(deg) // math.factorial(deg - deriv_order)
            nv = coeff * fall * scale
            if nv != 0:
                p_deriv[deg - deriv_order] = nv

    # 3. Homogeneous lift: r^(ell - |m|) * P_ell^(|m|)(z / r)
    lifted: Poly = {}
    rem_deg = ell - am
    for z_deg, coeff in p_deriv.items():
        r2_exp = (rem_deg - z_deg) // 2
        if (rem_deg - z_deg) % 2 != 0 or r2_exp < 0:
            raise RuntimeError(f"Parity error lifting solid harmonic ({ell}, {m})")
        z_poly: Poly = {(0, 0, z_deg): coeff}
        term = poly_mul(z_poly, r2_power_poly(r2_exp, r2_cache))
        lifted = poly_add(lifted, term)

    # 4. Azimuthal polynomial: Re((x+iy)^m) if m >= 0 else Im((x+iy)^|m|)
    azim: Poly = {}
    if m >= 0:
        for k in range(0, am + 1, 2):
            c = Fraction((-1) ** (k // 2) * math.comb(am, k), 1)
            azim[(am - k, k, 0)] = c
    else:
        for k in range(1, am + 1, 2):
            c = Fraction((-1) ** ((k - 1) // 2) * math.comb(am, k), 1)
            azim[(am - k, k, 0)] = c

    return poly_mul(lifted, azim)


def reconstruct_from_profiles(
    profiles: ProfileMap,
    harmonics: dict[tuple[int, int], Poly],
    r2_cache: dict[int, Poly],
) -> Poly:
    rebuilt: Poly = {}
    for mode, k_map in profiles.items():
        if mode not in harmonics:
            raise ValueError(f"Mode {mode} missing from saved harmonics")
        h_poly = harmonics[mode]
        radial_poly: Poly = {}
        for k, coeff in k_map.items():
            radial_poly = poly_add(radial_poly, r2_power_poly(k, r2_cache), scale_b=coeff)
        rebuilt = poly_add(rebuilt, poly_mul(h_poly, radial_poly))
    return rebuilt


def profile_metadata(
    expected_poly: Poly, profiles: ProfileMap
) -> dict[str, Any]:
    exact_zero = len(expected_poly) == 0 and len(profiles) == 0
    modes = sorted(profiles.keys())
    radial_coeff_count = sum(len(k_map) for k_map in profiles.values())
    if not profiles:
        max_ell = None
        max_s_degree = None
        min_r_power = None
        max_r_power = None
    else:
        max_ell = max(ell for (ell, _) in profiles)
        max_s_degree = max(max(k_map.keys()) for k_map in profiles.values())
        r_powers = [ell + 2 * k for (ell, _), k_map in profiles.items() for k in k_map]
        min_r_power = min(r_powers)
        max_r_power = max(r_powers)
    return {
        "exact_zero": exact_zero,
        "source_terms": len(expected_poly),
        "cartesian_degree": poly_degree(expected_poly),
        "modes": [[ell, m] for (ell, m) in modes],
        "mode_count": len(modes),
        "radial_coeff_count": radial_coeff_count,
        "max_ell": max_ell,
        "max_s_degree": max_s_degree,
        "min_r_power": min_r_power,
        "max_r_power": max_r_power,
    }


def opt_max(values: list[int | None]) -> int | None:
    non_none = [v for v in values if v is not None]
    return max(non_none) if non_none else None


def get_modal_profile_entry(source_entry: dict[str, Any], kind: str) -> dict[str, Any]:
    if kind.startswith("component_"):
        axis = int(kind.split("_", 1)[1])
        return source_entry["components"][axis]
    return source_entry[kind]


def run_audit(runtime_dir: Path) -> dict[str, Any]:
    t0 = time.perf_counter()
    discrepancies: list[str] = []
    r2_cache: dict[int, Poly] = {}

    def record_err(msg: str) -> None:
        discrepancies.append(msg)

    results = read_whitelisted_json(runtime_dir, "canonical-modal-control-results.json")

    # 1. File integrity & final coverage checks
    coverage_checks: dict[str, Any] = {}
    if results.get("schema") != "spatial-canonical-modal-control-driver-result-v1":
        record_err(f"Unexpected results schema: {results.get('schema')!r}")
    for flag, expected in (
        ("passed", True),
        ("final_checks_passed", True),
        ("incomplete", False),
        ("status", "passed"),
        ("error", None),
        ("failed_phase", None),
        ("failed_case", None),
        ("archived_targets_used", False),
        ("full_functional_validation", False),
        ("physical_error_certified", False),
    ):
        if results.get(flag) != expected:
            record_err(f"results[{flag!r}]={results.get(flag)!r} != {expected!r}")

    if tuple(results.get("unavailable_outputs", ())) != EXPECTED_UNAVAILABLE:
        record_err(f"unavailable_outputs mismatch: {results.get('unavailable_outputs')!r}")

    for field, expected in (
        ("cases_expected", 3),
        ("cases_completed", 3),
        ("profiles_expected", 150),
        ("profiles_verified", 150),
        ("norms_verified", 60),
        ("shear_profiles_expected", 50),
        ("shear_profiles_verified", 50),
    ):
        if not is_strict_int(results.get(field)) or results.get(field) != expected:
            record_err(f"results[{field!r}]={results.get(field)!r} != {expected}")

    # Verify ledger file hash, bytes, and parseability
    ledger_path = runtime_dir / "canonical-modal-control-progress.jsonl"
    ledger_sha, ledger_bytes = sha256_file(ledger_path)
    if ledger_sha != results.get("progress_ledger_sha256"):
        record_err(
            f"progress ledger sha256 mismatch: disk={ledger_sha} results={results.get('progress_ledger_sha256')}"
        )
    if ledger_bytes != results.get("progress_ledger_bytes"):
        record_err(
            f"progress ledger bytes mismatch: disk={ledger_bytes} results={results.get('progress_ledger_bytes')}"
        )
    ledger_lines = ledger_path.read_text(encoding="utf-8").splitlines()
    ledger_events = [json.loads(line) for line in ledger_lines]
    if len(ledger_events) != results.get("progress_ledger_events"):
        record_err(
            f"progress ledger event count mismatch: disk={len(ledger_events)} results={results.get('progress_ledger_events')}"
        )
    for expected_seq, ev in enumerate(ledger_events, start=1):
        if ev.get("seq") != expected_seq:
            record_err(f"ledger seq mismatch at index {expected_seq}: got {ev.get('seq')!r}")
            break
    completed_ledger_cases = {
        ev["case"]: ev for ev in ledger_events if ev.get("kind") == "case_completed"
    }
    if tuple(completed_ledger_cases.keys()) != EXPECTED_CASES:
        record_err(f"ledger completed cases mismatch: {list(completed_ledger_cases.keys())!r}")
    final_ledger_events = [
        ev for ev in ledger_events if ev.get("kind") == "modal_controls_completed"
    ]
    if len(final_ledger_events) != 1:
        record_err(f"expected 1 modal_controls_completed ledger event, got {len(final_ledger_events)}")
    else:
        fin = final_ledger_events[0]
        for k, exp in (
            ("cases_completed", 3),
            ("profiles_verified", 150),
            ("norms_verified", 60),
            ("shear_profiles_verified", 50),
        ):
            if fin.get(k) != exp:
                record_err(f"ledger final {k}={fin.get(k)!r} != {exp}")

    coverage_checks["ledger_sha256_match"] = ledger_sha == results.get("progress_ledger_sha256")
    coverage_checks["ledger_events"] = len(ledger_events)
    coverage_checks["ledger_bytes"] = ledger_bytes

    # 2. Load and verify all 3 case replay files
    case_summaries_by_name = {cs["case"]: cs for cs in results.get("case_summaries", [])}
    if tuple(case_summaries_by_name.keys()) != EXPECTED_CASES:
        record_err(f"case_summaries keys mismatch: {list(case_summaries_by_name.keys())!r}")

    case_replays: dict[str, dict[str, Any]] = {}
    case_decoded_sources: dict[str, list[list[Poly]]] = {}
    case_decoded_profiles: dict[str, dict[tuple[int, str], ProfileMap]] = {}
    case_decoded_grams: dict[str, list[list[Fraction]]] = {}
    case_audit_summaries: dict[str, Any] = {}

    total_profiles_checked = 0
    total_nonzero_profiles = 0
    total_zero_profiles_retained = 0
    total_norms_checked = 0
    total_orthogonality_pairs_checked = 0
    total_monomial_keys_checked = 0
    max_bits_profile_coeffs = 0
    max_bits_source_coeffs = 0
    max_bits_harmonic_coeffs = 0
    max_bits_derived_coeffs = 0
    max_bits_norm_coeffs = 0

    for case_name in EXPECTED_CASES:
        replay_filename = f"case-{case_name}-replay.json"
        replay_sha, replay_bytes = sha256_file(runtime_dir / replay_filename)
        rf_top = results.get("case_replay_files", {}).get(case_name, {})
        rf_sum = case_summaries_by_name.get(case_name, {}).get("replay_file", {})
        rf_led = completed_ledger_cases.get(case_name, {}).get("replay_file", {})
        for label, meta in (("results.case_replay_files", rf_top), ("case_summary", rf_sum), ("ledger", rf_led)):
            if meta.get("filename") != replay_filename or meta.get("sha256") != replay_sha or meta.get("bytes") != replay_bytes:
                record_err(f"{case_name}: replay file metadata mismatch in {label}")

        replay = read_whitelisted_json(runtime_dir, replay_filename)
        case_replays[case_name] = replay

        if replay.get("schema") != "spatial-canonical-modal-case-replay-v1":
            record_err(f"{case_name}: unexpected replay schema {replay.get('schema')!r}")
        if replay.get("case") != case_name:
            record_err(f"{case_name}: replay.case={replay.get('case')!r}")
        if tuple(replay.get("labels", ())) != EXPECTED_LABELS:
            record_err(f"{case_name}: unexpected labels {replay.get('labels')!r}")
        beta = decode_exact(replay.get("gaussian_beta"), f"{case_name}.gaussian_beta")
        if beta != Fraction(1):
            record_err(f"{case_name}: gaussian_beta={beta} != 1")

        gram_bar = decode_matrix(replay.get("gram_bar"), 10, f"{case_name}.gram_bar")
        case_decoded_grams[case_name] = gram_bar

        modal_plan = replay.get("modal_plan", {})
        if modal_plan.get("schema") != "spatial-canonical-modal-plan-v1" or modal_plan.get("passed") is not True:
            record_err(f"{case_name}: invalid modal_plan schema/passed")
        if tuple(modal_plan.get("labels", ())) != EXPECTED_LABELS:
            record_err(f"{case_name}: modal_plan.labels mismatch")
        if decode_exact(modal_plan.get("gaussian_beta"), f"{case_name}.modal_plan.beta") != Fraction(1):
            record_err(f"{case_name}: modal_plan.gaussian_beta != 1")
        for chk in modal_plan.get("checks", []):
            if chk.get("passed") is not True:
                record_err(f"{case_name}: modal_plan check failed: {chk.get('name')!r}")

        # Decode saved harmonics and verify 4-way: first-principles CS formula,
        # homogeneity, harmonicity (Laplacian == 0), exact sphere moment norms,
        # closed-form h_{ell,m}, and mutual orthogonality.
        raw_harmonics = replay.get("encountered_harmonic_polynomials")
        if not isinstance(raw_harmonics, list):
            record_err(f"{case_name}: encountered_harmonic_polynomials not a list")
            raw_harmonics = []
        harmonics: dict[tuple[int, int], Poly] = {}
        prev_hm: tuple[int, int] | None = None
        for idx, h_entry in enumerate(raw_harmonics):
            mk = h_entry.get("mode")
            if not isinstance(mk, list) or len(mk) != 2 or not all(is_strict_int(v) for v in mk):
                record_err(f"{case_name}: invalid harmonic mode {mk!r}")
                continue
            mode = (mk[0], mk[1])
            if mode in harmonics:
                record_err(f"{case_name}: duplicate harmonic mode {mode}")
            if prev_hm is not None and mode < prev_hm:
                record_err(f"{case_name}: unsorted harmonic mode {mode}")
            prev_hm = mode
            h_poly = decode_poly(h_entry.get("polynomial"), f"{case_name}.harmonic{mode}")
            harmonics[mode] = h_poly
            for c in h_poly.values():
                max_bits_harmonic_coeffs = max(max_bits_harmonic_coeffs, frac_bit_length(c))

        reported_norms = decode_norm_table(
            modal_plan.get("angular_norms_over_4pi"), f"{case_name}.angular_norms_over_4pi"
        )
        norm_rows = replay.get("norm_comparison_rows", [])
        norm_rows_by_mode: dict[tuple[int, int], dict[str, Any]] = {}
        for nr in norm_rows:
            mode = (nr["ell"], nr["m"])
            if mode in norm_rows_by_mode:
                record_err(f"{case_name}: duplicate norm_comparison_row for {mode}")
            norm_rows_by_mode[mode] = nr

        if set(harmonics.keys()) != set(reported_norms.keys()):
            record_err(f"{case_name}: harmonics vs angular_norms_over_4pi mode-set mismatch")
        if set(harmonics.keys()) != set(norm_rows_by_mode.keys()):
            record_err(f"{case_name}: harmonics vs norm_comparison_rows mode-set mismatch")

        case_norms_verified = 0
        case_harmonic_checks = {
            "first_principles_exact_matches": 0,
            "homogeneous_exact": 0,
            "laplacian_zero_exact": 0,
            "norm_exact_matches": 0,
            "orthogonality_pairs_checked": 0,
            "orthogonality_mismatches": 0,
        }
        sorted_modes = sorted(harmonics.keys())
        for ell, m in sorted_modes:
            h_poly = harmonics[(ell, m)]
            # (a) First-principles Condon-Shortley match
            h_indep = independent_solid_harmonic(ell, m, r2_cache)
            _, h_mis = poly_compare_union(h_indep, h_poly)
            if h_mis != 0:
                record_err(f"{case_name}: H_{ell,m} differs from first-principles Condon-Shortley formula")
            else:
                case_harmonic_checks["first_principles_exact_matches"] += 1
            # (b) Homogeneity of degree ell
            if h_poly and all(px + py + pz == ell for (px, py, pz) in h_poly):
                case_harmonic_checks["homogeneous_exact"] += 1
            else:
                record_err(f"{case_name}: H_{ell,m} not homogeneous of degree {ell}")
            # (c) Harmonicity: Laplacian == 0
            if len(poly_laplacian(h_poly)) == 0:
                case_harmonic_checks["laplacian_zero_exact"] += 1
            else:
                record_err(f"{case_name}: H_{ell,m} has nonzero Laplacian")
            # (d) Exact sphere-moment norm == closed-form h_{ell,m} == reported == norm_row
            moment_norm = sphere_inner_product(h_poly, h_poly)
            formula_norm = closed_form_norm_over_4pi(ell, m)
            rep_norm = reported_norms.get((ell, m))
            nr = norm_rows_by_mode.get((ell, m))
            max_bits_norm_coeffs = max(
                max_bits_norm_coeffs,
                frac_bit_length(moment_norm),
                frac_bit_length(formula_norm),
            )
            row_ok = (
                nr is not None
                and nr.get("case") == case_name
                and nr.get("passed") is True
                and nr.get("harmonic_terms") == len(h_poly)
                and decode_exact(nr.get("reported_norm"), f"{case_name}.nr.rep") == moment_norm
                and decode_exact(nr.get("moment_norm"), f"{case_name}.nr.mom") == moment_norm
                and decode_exact(nr.get("formula_norm"), f"{case_name}.nr.form") == formula_norm
            )
            if moment_norm != formula_norm or rep_norm != moment_norm or not row_ok:
                record_err(
                    f"{case_name}: norm mismatch for {(ell, m)}: moment={moment_norm}, formula={formula_norm}, reported={rep_norm}"
                )
            else:
                case_harmonic_checks["norm_exact_matches"] += 1
                case_norms_verified += 1

        # (e) Mutual orthogonality across all distinct mode pairs
        for i in range(len(sorted_modes)):
            for j in range(i + 1, len(sorted_modes)):
                m1 = sorted_modes[i]
                m2 = sorted_modes[j]
                ip = sphere_inner_product(harmonics[m1], harmonics[m2])
                case_harmonic_checks["orthogonality_pairs_checked"] += 1
                if ip != 0:
                    case_harmonic_checks["orthogonality_mismatches"] += 1
                    record_err(f"{case_name}: non-orthogonal harmonics {m1} and {m2}: ip={ip}")

        total_norms_checked += case_norms_verified
        total_orthogonality_pairs_checked += case_harmonic_checks["orthogonality_pairs_checked"]

        # Decode source_vectors_b1 & replay all 50 profiles
        raw_sources = replay.get("source_vectors_b1", [])
        modal_sources = modal_plan.get("sources", [])
        profile_rows = replay.get("profile_comparison_rows", [])
        if len(raw_sources) != 10 or len(modal_sources) != 10 or len(profile_rows) != 50:
            record_err(
                f"{case_name}: counts mismatch raw_sources={len(raw_sources)}, modal_sources={len(modal_sources)}, profile_rows={len(profile_rows)}"
            )
        rows_by_key = {
            (r["source_index"], r["profile_kind"]): r for r in profile_rows
        }
        if len(rows_by_key) != 50:
            record_err(f"{case_name}: duplicate/missing keys in profile_comparison_rows")

        decoded_sources: list[list[Poly]] = []
        decoded_case_profiles: dict[tuple[int, str], ProfileMap] = {}
        case_zero_profiles: list[str] = []
        case_nonzero_profiles = 0
        case_retained_modal_terms = 0
        case_profiles_matched = 0

        # Accumulators for the 16 per-case support fields
        comp_degs: list[int] = []
        comp_ells: list[int | None] = []
        div_degs: list[int] = []
        div_ells: list[int | None] = []
        rad_degs: list[int] = []
        rad_ells: list[int | None] = []
        comp_mode_set: set[tuple[int, int]] = set()
        div_mode_set: set[tuple[int, int]] = set()
        rad_mode_set: set[tuple[int, int]] = set()
        nonzero_source_indices: list[int] = []
        exact_zero_source_indices: list[int] = []

        for src_idx in range(10):
            expected_label = EXPECTED_LABELS[src_idx]
            rs = raw_sources[src_idx]
            ms = modal_sources[src_idx]
            if rs.get("index") != src_idx or rs.get("label") != expected_label:
                record_err(f"{case_name}: raw source slot {src_idx} label/index mismatch")
            if ms.get("index") != src_idx or ms.get("label") != expected_label:
                record_err(f"{case_name}: modal source slot {src_idx} label/index mismatch")
            if decode_exact(ms.get("beta"), f"{case_name}.{expected_label}.beta") != Fraction(1):
                record_err(f"{case_name}.{expected_label}: modal source beta != 1")

            comps = [
                decode_poly(rs["components"][ax], f"{case_name}.{expected_label}.comp{ax}")
                for ax in (0, 1, 2)
            ]
            decoded_sources.append(comps)
            for comp_p in comps:
                for c in comp_p.values():
                    max_bits_source_coeffs = max(max_bits_source_coeffs, frac_bit_length(c))

            # Independently derive radial_dot = sum_i x_i P_i and divergence = sum_i (d_i P_i - 2*beta*x_i*P_i)
            expected_radial_dot: Poly = {}
            plain_div: Poly = {}
            for ax in (0, 1, 2):
                expected_radial_dot = poly_add(expected_radial_dot, poly_mul_coord(comps[ax], ax))
                plain_div = poly_add(plain_div, poly_diff(comps[ax], ax))
            expected_divergence = poly_add(plain_div, expected_radial_dot, scale_b=-2 * beta)

            # Direct product-rule check for divergence: sum_i (d_i P_i - 2*beta*x_i*P_i)
            direct_div: Poly = {}
            for ax in (0, 1, 2):
                direct_div = poly_add(direct_div, poly_diff(comps[ax], ax))
                direct_div = poly_add(direct_div, poly_mul_coord(comps[ax], ax), scale_b=-2 * beta)
            if direct_div != expected_divergence:
                record_err(f"{case_name}.{expected_label}: internal divergence cross-check failed")

            for p in (expected_radial_dot, expected_divergence):
                for c in p.values():
                    max_bits_derived_coeffs = max(max_bits_derived_coeffs, frac_bit_length(c))

            expected_by_kind: dict[str, Poly] = {
                "component_0": comps[0],
                "component_1": comps[1],
                "component_2": comps[2],
                "divergence": expected_divergence,
                "radial_dot": expected_radial_dot,
            }

            source_is_zero = all(len(c) == 0 for c in comps)
            if source_is_zero:
                exact_zero_source_indices.append(src_idx)
                if len(expected_divergence) != 0 or len(expected_radial_dot) != 0:
                    record_err(f"{case_name}.{expected_label}: zero source had nonzero derived scalar")
            else:
                nonzero_source_indices.append(src_idx)
            if ms.get("exact_zero") is not source_is_zero:
                record_err(
                    f"{case_name}.{expected_label}: exact_zero={ms.get('exact_zero')!r} != {source_is_zero!r}"
                )

            src_comp_degs: list[int] = []
            src_comp_ells: list[int | None] = []
            src_div_deg = 0
            src_div_ell: int | None = None
            src_rad_deg = 0
            src_rad_ell: int | None = None

            for kind in PROFILE_KINDS:
                entry = get_modal_profile_entry(ms, kind)
                profiles = decode_profiles(
                    entry.get("profiles"), f"{case_name}.{expected_label}.{kind}"
                )
                decoded_case_profiles[(src_idx, kind)] = profiles
                for k_map in profiles.values():
                    for c in k_map.values():
                        max_bits_profile_coeffs = max(max_bits_profile_coeffs, frac_bit_length(c))

                rebuilt = reconstruct_from_profiles(profiles, harmonics, r2_cache)
                exp_poly = expected_by_kind[kind]
                key_union_size, mismatched_keys = poly_compare_union(exp_poly, rebuilt)
                total_monomial_keys_checked += key_union_size

                if mismatched_keys != 0:
                    record_err(
                        f"{case_name}.{expected_label}.{kind}: Cartesian reconstruction mismatch ({mismatched_keys} keys)"
                    )
                else:
                    case_profiles_matched += 1

                meta = profile_metadata(exp_poly, profiles)
                case_retained_modal_terms += meta["radial_coeff_count"]
                if meta["exact_zero"]:
                    case_zero_profiles.append(f"{expected_label}.{kind}")
                else:
                    case_nonzero_profiles += 1

                # Reconcile modal_plan entry fields
                if decode_exact(entry.get("beta"), f"{case_name}.{expected_label}.{kind}.beta") != Fraction(1):
                    record_err(f"{case_name}.{expected_label}.{kind}: entry beta != 1")
                if entry.get("exact_zero") is not meta["exact_zero"]:
                    record_err(f"{case_name}.{expected_label}.{kind}: entry exact_zero mismatch")
                if entry.get("source_terms") != meta["source_terms"]:
                    record_err(f"{case_name}.{expected_label}.{kind}: entry source_terms mismatch")
                if entry.get("cartesian_degree") != meta["cartesian_degree"]:
                    record_err(f"{case_name}.{expected_label}.{kind}: entry cartesian_degree mismatch")
                if entry.get("modes") != meta["modes"]:
                    record_err(f"{case_name}.{expected_label}.{kind}: entry modes mismatch")
                for opt_field in ("max_ell", "max_s_degree", "min_r_power", "max_r_power"):
                    if not strict_opt_int_eq(entry.get(opt_field), meta[opt_field]):
                        record_err(f"{case_name}.{expected_label}.{kind}: entry {opt_field} mismatch")
                if entry.get("reconstruction_exact") is not True or entry.get("remainder_terms") != 0:
                    record_err(f"{case_name}.{expected_label}.{kind}: entry reconstruction_exact/remainder mismatch")

                # Reconcile profile_comparison_rows entry
                prow = rows_by_key.get((src_idx, kind))
                if prow is None:
                    record_err(f"{case_name}.{expected_label}.{kind}: missing profile_comparison_row")
                else:
                    checks_row = (
                        prow.get("case") == case_name
                        and prow.get("source_label") == expected_label
                        and prow.get("passed") is True
                        and prow.get("exact_zero") is meta["exact_zero"]
                        and prow.get("reported_exact_zero") is meta["exact_zero"]
                        and prow.get("expected_terms") == len(exp_poly)
                        and prow.get("rebuilt_terms") == len(rebuilt)
                        and prow.get("key_union_size") == key_union_size
                        and prow.get("mismatched_keys") == 0
                        and prow.get("cartesian_degree") == meta["cartesian_degree"]
                        and prow.get("mode_count") == meta["mode_count"]
                        and prow.get("radial_coeff_count") == meta["radial_coeff_count"]
                        and strict_opt_int_eq(prow.get("max_ell"), meta["max_ell"])
                        and strict_opt_int_eq(prow.get("max_s_degree"), meta["max_s_degree"])
                        and strict_opt_int_eq(prow.get("min_r_power"), meta["min_r_power"])
                        and strict_opt_int_eq(prow.get("max_r_power"), meta["max_r_power"])
                    )
                    if not checks_row:
                        record_err(f"{case_name}.{expected_label}.{kind}: profile_comparison_row mismatch")

                # Accumulate support
                if kind.startswith("component_"):
                    src_comp_degs.append(meta["cartesian_degree"])
                    src_comp_ells.append(meta["max_ell"])
                    comp_degs.append(meta["cartesian_degree"])
                    comp_ells.append(meta["max_ell"])
                    comp_mode_set.update(profiles.keys())
                elif kind == "divergence":
                    src_div_deg = meta["cartesian_degree"]
                    src_div_ell = meta["max_ell"]
                    div_degs.append(src_div_deg)
                    div_ells.append(src_div_ell)
                    div_mode_set.update(profiles.keys())
                elif kind == "radial_dot":
                    src_rad_deg = meta["cartesian_degree"]
                    src_rad_ell = meta["max_ell"]
                    rad_degs.append(src_rad_deg)
                    rad_ells.append(src_rad_ell)
                    rad_mode_set.update(profiles.keys())

            # Reconcile per-source support_summary (7 fields)
            expected_src_support = {
                "component_max_cartesian_degree": max(src_comp_degs),
                "component_max_ell": opt_max(src_comp_ells),
                "divergence_cartesian_degree": src_div_deg,
                "divergence_max_ell": src_div_ell,
                "radial_dot_cartesian_degree": src_rad_deg,
                "radial_dot_max_ell": src_rad_ell,
                "scalar_max_ell": opt_max([src_div_ell, src_rad_ell]),
            }
            if ms.get("support_summary") != expected_src_support:
                record_err(
                    f"{case_name}.{expected_label}: support_summary mismatch: actual={ms.get('support_summary')!r} expected={expected_src_support!r}"
                )

        case_decoded_sources[case_name] = decoded_sources
        case_decoded_profiles[case_name] = decoded_case_profiles
        total_profiles_checked += case_profiles_matched
        total_nonzero_profiles += case_nonzero_profiles
        total_zero_profiles_retained += len(case_zero_profiles)

        # Reconcile all 16 fields of per-case support summary
        all_mode_set = comp_mode_set | div_mode_set | rad_mode_set
        if all_mode_set != set(harmonics.keys()):
            record_err(
                f"{case_name}: supported all_modes ({len(all_mode_set)}) != saved harmonics ({len(harmonics)})"
            )
        caps = modal_plan.get("work", {}).get("caps", {})
        expected_support = {
            "declared_max_component_ell": caps.get("max_component_ell"),
            "declared_max_scalar_ell": caps.get("max_scalar_ell"),
            "declared_max_degree": caps.get("max_degree"),
            "measured_component_max_cartesian_degree": max(comp_degs),
            "measured_component_max_ell": opt_max(comp_ells),
            "measured_divergence_max_cartesian_degree": max(div_degs),
            "measured_divergence_max_ell": opt_max(div_ells),
            "measured_radial_dot_max_cartesian_degree": max(rad_degs),
            "measured_radial_dot_max_ell": opt_max(rad_ells),
            "measured_scalar_max_ell": opt_max(div_ells + rad_ells),
            "component_modes": [[l, m] for (l, m) in sorted(comp_mode_set)],
            "divergence_modes": [[l, m] for (l, m) in sorted(div_mode_set)],
            "radial_dot_modes": [[l, m] for (l, m) in sorted(rad_mode_set)],
            "all_modes": [[l, m] for (l, m) in sorted(all_mode_set)],
            "nonzero_source_indices": nonzero_source_indices,
            "exact_zero_source_indices": exact_zero_source_indices,
        }
        cs = case_summaries_by_name.get(case_name, {})
        led_case = completed_ledger_cases.get(case_name, {})
        support_16_ok = True
        for label, reported_sup in (
            ("modal_plan.support", modal_plan.get("support")),
            ("results.case_summary.measured_support", cs.get("measured_support")),
            ("ledger.case_completed.measured_support", led_case.get("measured_support")),
        ):
            if reported_sup != expected_support:
                support_16_ok = False
                record_err(f"{case_name}: 16-field support mismatch in {label}")

        # Reconcile per-case counts & retained modal terms
        if cs.get("profiles_verified") != 50 or cs.get("zero_profiles_retained") != len(case_zero_profiles) or cs.get("nonzero_profiles") != case_nonzero_profiles or cs.get("norms_verified") != case_norms_verified:
            record_err(f"{case_name}: case_summary profile/zero/norm counts mismatch")
        if led_case.get("profiles_verified") != 50 or led_case.get("zero_profiles_retained") != len(case_zero_profiles) or led_case.get("norms_verified") != case_norms_verified:
            record_err(f"{case_name}: ledger case_completed counts mismatch")
        if modal_plan.get("work", {}).get("retained_modal_terms") != case_retained_modal_terms:
            record_err(
                f"{case_name}: retained_modal_terms={modal_plan.get('work', {}).get('retained_modal_terms')} != {case_retained_modal_terms}"
            )

        case_audit_summaries[case_name] = {
            "replay_sha256": replay_sha,
            "replay_bytes": replay_bytes,
            "profiles_reconstructed_exact": case_profiles_matched,
            "nonzero_profiles": case_nonzero_profiles,
            "zero_profiles_retained": len(case_zero_profiles),
            "zero_profile_ids": case_zero_profiles,
            "exact_zero_source_indices": exact_zero_source_indices,
            "nonzero_source_indices": nonzero_source_indices,
            "retained_modal_terms": case_retained_modal_terms,
            "norms_verified": case_norms_verified,
            "harmonic_checks": case_harmonic_checks,
            "support_summary_16_fields_exact": support_16_ok,
            "measured_component_max_ell": expected_support["measured_component_max_ell"],
            "measured_scalar_max_ell": expected_support["measured_scalar_max_ell"],
            "measured_component_max_cartesian_degree": expected_support["measured_component_max_cartesian_degree"],
            "measured_divergence_max_cartesian_degree": expected_support["measured_divergence_max_cartesian_degree"],
            "measured_radial_dot_max_cartesian_degree": expected_support["measured_radial_dot_max_cartesian_degree"],
            "component_mode_count": len(comp_mode_set),
            "scalar_mode_count": len(div_mode_set | rad_mode_set),
            "all_mode_count": len(all_mode_set),
        }

    # 3. Reconcile measured_support_aggregate
    agg_expected = {
        "measured_component_max_ell": opt_max(
            [case_audit_summaries[c]["measured_component_max_ell"] for c in EXPECTED_CASES]
        ),
        "measured_divergence_max_ell": opt_max(
            [
                case_replays[c]["modal_plan"]["support"]["measured_divergence_max_ell"]
                for c in EXPECTED_CASES
            ]
        ),
        "measured_radial_dot_max_ell": opt_max(
            [
                case_replays[c]["modal_plan"]["support"]["measured_radial_dot_max_ell"]
                for c in EXPECTED_CASES
            ]
        ),
        "measured_scalar_max_ell": opt_max(
            [case_audit_summaries[c]["measured_scalar_max_ell"] for c in EXPECTED_CASES]
        ),
        "measured_component_max_cartesian_degree": max(
            case_audit_summaries[c]["measured_component_max_cartesian_degree"]
            for c in EXPECTED_CASES
        ),
        "measured_divergence_max_cartesian_degree": max(
            case_audit_summaries[c]["measured_divergence_max_cartesian_degree"]
            for c in EXPECTED_CASES
        ),
        "measured_radial_dot_max_cartesian_degree": max(
            case_audit_summaries[c]["measured_radial_dot_max_cartesian_degree"]
            for c in EXPECTED_CASES
        ),
    }
    reported_agg = results.get("measured_support_aggregate", {})
    for k, exp_v in agg_expected.items():
        if reported_agg.get(k) != exp_v:
            record_err(f"measured_support_aggregate[{k!r}]={reported_agg.get(k)!r} != {exp_v!r}")

    # 4. Shear verification: M, M^-1, all 100 M^T G M = G' entries,
    #    all 30 Cartesian source covector components, and all 50 P' = M^T P profiles.
    shear = results.get("shear_verification", {})
    M = decode_matrix(shear.get("matrix_M"), 10, "shear.matrix_M")
    M_inv = decode_matrix(shear.get("matrix_M_inverse"), 10, "shear.matrix_M_inverse")

    # Verify M == I + (1/2) E_{0,1} - (1/3) E_{7,8} and M * M_inv == M_inv * M == I
    for r in range(10):
        for c in range(10):
            exp_m = Fraction(1) if r == c else Fraction(0)
            if (r, c) == (0, 1):
                exp_m = Fraction(1, 2)
            elif (r, c) == (7, 8):
                exp_m = Fraction(-1, 3)
            if M[r][c] != exp_m:
                record_err(f"M[{r}][{c}]={M[r][c]} != {exp_m}")
            prod_r = sum(M[r][k] * M_inv[k][c] for k in range(10))
            prod_l = sum(M_inv[r][k] * M[k][c] for k in range(10))
            ident = Fraction(1) if r == c else Fraction(0)
            if prod_r != ident or prod_l != ident:
                record_err(f"M inverse identity failed at ({r},{c})")

    G_base = case_decoded_grams["monopole_mixed"]
    G_sheared = case_decoded_grams["monopole_mixed_sheared"]
    G_pure = case_decoded_grams["pure_momentum_axis"]

    # Check M^T G M == G' across all 100 entries
    gram_entries_matched = 0
    gram_mismatches = 0
    base_offdiag_nonzero = 0
    sheared_offdiag_nonzero: list[list[Any]] = []
    for a in range(10):
        for b in range(10):
            if a != b and G_base[a][b] != 0:
                base_offdiag_nonzero += 1
            if a != b and G_sheared[a][b] != 0:
                sheared_offdiag_nonzero.append([a, b, str(G_sheared[a][b])])
            mtgm_ab = sum(
                M[p][a] * G_base[p][q] * M[q][b]
                for p in range(10)
                for q in range(10)
            )
            if mtgm_ab == G_sheared[a][b]:
                gram_entries_matched += 1
            else:
                gram_mismatches += 1
                record_err(f"(M^T G M)[{a}][{b}]={mtgm_ab} != G'[{a}][{b}]={G_sheared[a][b]}")

    gc = shear.get("gram_congruence", {})
    if (
        gc.get("passed") is not True
        or gc.get("entries_checked") != 100
        or gc.get("mismatched_entries") != 0
        or gc.get("nondiagonal_exercised") is not True
        or decode_exact(gc.get("gram_bar_0_1"), "gc.0_1") != G_sheared[0][1]
        or decode_exact(gc.get("gram_bar_7_8"), "gc.7_8") != G_sheared[7][8]
    ):
        record_err("shear.gram_congruence metadata mismatch")

    # Verify Cartesian source covector linearity b'_a = sum_b M[b,a] b_b (30 components)
    src_base = case_decoded_sources["monopole_mixed"]
    src_sheared = case_decoded_sources["monopole_mixed_sheared"]
    source_covector_matched = 0
    for a in range(10):
        for ax in (0, 1, 2):
            expected_comp: Poly = {}
            for b in range(10):
                if M[b][a] != 0:
                    expected_comp = poly_add(expected_comp, src_base[b][ax], scale_b=M[b][a])
            _, mis = poly_compare_union(expected_comp, src_sheared[a][ax])
            if mis != 0:
                record_err(f"source covector mismatch at source {a} axis {ax}")
            else:
                source_covector_matched += 1

    # Verify all 50 modal profiles P'_a = sum_b M[b,a] P_b = (M^T P)_a over complete (ell,m,k) unions
    prof_base = case_decoded_profiles["monopole_mixed"]
    prof_sheared = case_decoded_profiles["monopole_mixed_sheared"]
    shear_rows = shear.get("rows", [])
    if len(shear_rows) != 50:
        record_err(f"expected 50 shear rows, got {len(shear_rows)}")
    shear_rows_by_key = {(r["source_index"], r["profile_kind"]): r for r in shear_rows}

    shear_profiles_matched = 0
    shear_total_k_entries_checked = 0
    shear_total_cancelled_to_zero = 0
    actively_mixed_profiles_distinct = 0
    unchanged_column_profiles_identical = 0

    for a in range(10):
        label_a = EXPECTED_LABELS[a]
        contributors = [(b, M[b][a]) for b in range(10) if M[b][a] != 0]
        for kind in PROFILE_KINDS:
            actual_p = prof_sheared[(a, kind)]
            mode_union = set(actual_p.keys())
            for b, _ in contributors:
                mode_union.update(prof_base[(b, kind)].keys())

            expected_nonzero = 0
            actual_nonzero = 0
            k_union_total = 0
            cancelled_to_zero = 0
            mismatched_entries = 0

            for mode in sorted(mode_union):
                k_union = set(actual_p.get(mode, {}).keys())
                pre_keys: set[int] = set()
                for b, _ in contributors:
                    bk = prof_base[(b, kind)].get(mode, {}).keys()
                    k_union.update(bk)
                    pre_keys.update(bk)
                for k in sorted(k_union):
                    k_union_total += 1
                    exp_val = sum(
                        (coeff * prof_base[(b, kind)].get(mode, {}).get(k, Fraction(0)) for b, coeff in contributors),
                        Fraction(0),
                    )
                    act_val = actual_p.get(mode, {}).get(k, Fraction(0))
                    if exp_val != 0:
                        expected_nonzero += 1
                    elif k in pre_keys:
                        cancelled_to_zero += 1
                    if act_val != 0:
                        actual_nonzero += 1
                    if exp_val != act_val:
                        mismatched_entries += 1

            shear_total_k_entries_checked += k_union_total
            shear_total_cancelled_to_zero += cancelled_to_zero

            if mismatched_entries != 0:
                record_err(
                    f"shear profile mismatch at {label_a}.{kind}: {mismatched_entries} entries"
                )
            else:
                shear_profiles_matched += 1

            if a in (1, 8):
                if actual_p != prof_base[(a, kind)]:
                    actively_mixed_profiles_distinct += 1
                else:
                    record_err(f"actively mixed column {label_a}.{kind} did not change under shear")
            else:
                if actual_p == prof_base[(a, kind)]:
                    unchanged_column_profiles_identical += 1
                else:
                    record_err(f"unmixed column {label_a}.{kind} changed unexpectedly under shear")

            srow = shear_rows_by_key.get((a, kind))
            exp_zero = expected_nonzero == 0
            act_zero = actual_nonzero == 0
            if srow is None:
                record_err(f"missing shear_verification row for {label_a}.{kind}")
            else:
                row_matches = (
                    srow.get("source_label") == label_a
                    and srow.get("passed") is True
                    and srow.get("mode_union_size") == len(mode_union)
                    and srow.get("k_union_size") == k_union_total
                    and srow.get("expected_nonzero_entries") == expected_nonzero
                    and srow.get("actual_nonzero_entries") == actual_nonzero
                    and srow.get("cancelled_to_zero_entries") == cancelled_to_zero
                    and srow.get("mismatched_entries") == 0
                    and srow.get("expected_exact_zero") is exp_zero
                    and srow.get("actual_exact_zero") is act_zero
                )
                if not row_matches:
                    record_err(f"shear_verification row mismatch for {label_a}.{kind}")

    elapsed = round(time.perf_counter() - t0, 6)
    overall_passed = (
        len(discrepancies) == 0
        and total_profiles_checked == 150
        and total_norms_checked == 60
        and gram_entries_matched == 100
        and shear_profiles_matched == 50
    )

    return {
        "schema": "canonical-modal-run-a7a9f20b-independent-replay-audit-v1",
        "run_id": "a7a9f20b-5cc8-4a5c-a78e-0e0978a16f80",
        "verdict": "EXACT_ARITHMETIC_GO" if overall_passed else "DISCREPANCY_FOUND",
        "passed": overall_passed,
        "elapsed_seconds": elapsed,
        "python_version": sys.version.split()[0],
        "python_isolated": bool(getattr(sys.flags, "isolated", 0)),
        "stdlib_fraction_only": True,
        "project_imports_used": False,
        "discrepancy_count": len(discrepancies),
        "discrepancies": discrepancies,
        "coverage": {
            **coverage_checks,
            "cases_verified": len(EXPECTED_CASES),
            "profiles_reconstructed_exact": total_profiles_checked,
            "profiles_nonzero": total_nonzero_profiles,
            "profiles_zero_retained": total_zero_profiles_retained,
            "monomial_keys_checked_total": total_monomial_keys_checked,
            "angular_norms_verified": total_norms_checked,
            "harmonic_orthogonality_pairs_verified": total_orthogonality_pairs_checked,
            "gram_congruence_entries_verified": gram_entries_matched,
            "source_covector_components_verified": source_covector_matched,
            "shear_profiles_verified": shear_profiles_matched,
            "shear_k_entries_checked_total": shear_total_k_entries_checked,
            "shear_cancelled_to_zero_entries": shear_total_cancelled_to_zero,
            "actively_mixed_profiles_distinct": actively_mixed_profiles_distinct,
            "unmixed_column_profiles_identical": unchanged_column_profiles_identical,
        },
        "measured_support_aggregate_verified": agg_expected,
        "independent_max_coefficient_bits": {
            "source_vectors_b1": max_bits_source_coeffs,
            "derived_div_and_radial_dot": max_bits_derived_coeffs,
            "saved_harmonics": max_bits_harmonic_coeffs,
            "modal_profiles": max_bits_profile_coeffs,
            "angular_norms_over_4pi": max_bits_norm_coeffs,
            "overall_saved_json_max": max(
                max_bits_source_coeffs,
                max_bits_derived_coeffs,
                max_bits_harmonic_coeffs,
                max_bits_profile_coeffs,
                max_bits_norm_coeffs,
            ),
            "driver_reported_independent_verification_max_bits": reported_agg.get(
                "independent_verification_maximum_coefficient_bits"
            ),
            "driver_reported_modal_work_max_bits_diagnostic": reported_agg.get(
                "reported_modal_work_maximum_coefficient_bits_diagnostic"
            ),
        },
        "gram_summary": {
            "pure_momentum_axis_equals_monopole_mixed_gram": G_pure == G_base,
            "base_offdiagonal_nonzero_count": base_offdiag_nonzero,
            "sheared_offdiagonal_nonzero_entries": sheared_offdiag_nonzero,
            "sheared_G_0_1": str(G_sheared[0][1]),
            "sheared_G_7_8": str(G_sheared[7][8]),
            "sheared_G_1_1_check": str(G_sheared[1][1])
            == str(G_base[1][1] + Fraction(1, 4) * G_base[0][0]),
            "sheared_G_8_8_check": str(G_sheared[8][8])
            == str(G_base[8][8] + Fraction(1, 9) * G_base[7][7]),
        },
        "cases": case_audit_summaries,
        "scope_boundary": {
            "proven_by_offline_replay": (
                "Exact Fraction arithmetic downstream of saved source_vectors_b1, "
                "gram_bar, and encountered_harmonic_polynomials: all 150 Cartesian "
                "reconstructions, independently derived divergence/radial_dot at beta=1, "
                "60 encountered harmonic/norm/orthogonality rows, all 16-field support "
                "summaries, exact zero retention, all 100 M^T G M = G' entries, and all "
                "50 P' = M^T P profiles."
            ),
            "not_proven_by_offline_replay": (
                "Source-to-catalog upstream provenance (that stored source_vectors_b1 and "
                "gram_bar were generated by unmodified frozen five_polarizations/"
                "tensor_from_labels/local_geometry/prepare_spatial_canonical), runtime "
                "lifecycle/source-hash/RSS/archive integrity (owned by root), and all 8 "
                "unavailable downstream physical quantities."
            ),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Independent stdlib Fraction replay audit for run a7a9f20b."
    )
    parser.add_argument("--runtime-dir", type=Path, default=DEFAULT_RUNTIME_DIR)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_PATH)
    args = parser.parse_args()

    report = run_audit(args.runtime_dir)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "verdict": report["verdict"],
                "passed": report["passed"],
                "elapsed_seconds": report["elapsed_seconds"],
                "discrepancy_count": report["discrepancy_count"],
                "coverage": report["coverage"],
            },
            indent=2,
        )
    )
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
