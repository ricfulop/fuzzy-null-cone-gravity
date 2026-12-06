"""Immutable Task-0 fail-closed verdict reducer and strict JSON validator for Wave 25 C1b."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

BANNED_TOKEN_LOWER = chr(111) + chr(114) + chr(120)

REQUIRED_PROBES: tuple[str, ...] = (
    "G1_upstream_pins_and_universal_tau41_pushforward",
    "G2_nontoric_global_base_family_geometry",
    "G3_multibase_fourfold_vertical_flux_rank",
    "G4_algebraic_g4_quantization_and_tadpole_audit",
    "G5_pure_init_lean_certificates",
    "G6_zero_import_crosscheck_figure_and_packaging",
)

ALLOWED_PROBE_GRADES: frozenset[str] = frozenset(
    {"VERIFIED_PASS", "PASS_CONDITIONAL", "OBSTRUCTED_SCOPED", "FAIL", "OPEN"}
)

ALLOWED_VERDICTS: frozenset[str] = frozenset(
    {
        "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND",
        "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS",
        "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION",
        "C1B_INCOMPLETE_OR_OPEN",
        "GATE_ERROR",
    }
)

REQUIRED_TOP_KEYS: frozenset[str] = frozenset(
    {
        "schema_version",
        "control_classification",
        "probe_grades",
        "upstream_pins_verified_count",
        "upstream_pins_expected_count",
        "baseline_b0_exact_replay_pass",
        "bases_audited_count",
        "distinct_picard_ranks_count",
        "bases_with_rank_ge_3_vertical_flux",
        "bases_clearing_fixed_base_component",
        "bases_with_quantized_integral_g4_and_positive_tadpole",
        "bases_with_zero_forced_fixed_components_and_quantized_g4",
        "lean_theorem_count",
        "lean_live_mutations_killed",
        "lean_zero_imports",
        "lean_zero_classical_choice",
        "lean_zero_forbidden_tokens",
        "zero_import_crosscheck_pass",
        "figure_arial_only_pass",
        "every_leaf_handoff_tamper_pass",
        "remote_spend_usd",
        "tracked_runs_count",
        "link3_full_pass_claimed",
        "link4_gate5_claimed",
        "dim5_proton_decay_protected_by_z2",
        "moduli_stabilization_claimed",
        "c3_yukawa_rank3_claimed",
    }
)


class StrictJSONError(ValueError):
    """Raised when a JSON payload violates strict RFC-8259 or hygiene rules."""


def _reject_constant(token: str) -> Any:
    raise StrictJSONError(f"Non-finite JSON constant rejected: {token!r}")


def _strict_parse_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise StrictJSONError(f"Float overflow rejected: {token!r}")
    if val == 0.0:
        mantissa = token.lower().split("e", 1)[0].lstrip("+-")
        if any(ch in "123456789" for ch in mantissa):
            raise StrictJSONError(f"Float underflow to zero rejected: {token!r}")
    return val


def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise StrictJSONError(f"Duplicate JSON key rejected: {key!r}")
        out[key] = val
    return out


def _check_text_hygiene(raw_text: str, *, check_banned: bool = True) -> None:
    for idx, ch in enumerate(raw_text):
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise StrictJSONError(f"Lone UTF-16 surrogate rejected at offset {idx}")
        if (code < 0x20 and code not in (0x09, 0x0A)) or code == 0x7F:
            raise StrictJSONError(f"Forbidden control byte 0x{code:02x} rejected at offset {idx}")
    if check_banned and BANNED_TOKEN_LOWER in raw_text.lower():
        raise StrictJSONError("Banned token rejected in JSON text")


def _walk_strings_for_surrogates_and_controls(obj: Any) -> None:
    if isinstance(obj, str):
        _check_text_hygiene(obj, check_banned=False)
    elif isinstance(obj, list):
        for item in obj:
            _walk_strings_for_surrogates_and_controls(item)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_text_hygiene(k, check_banned=False)
            _walk_strings_for_surrogates_and_controls(v)


def strict_loads(raw_text: str, *, check_banned: bool = True) -> Any:
    """Parse strict RFC-8259 JSON rejecting NaN/Inf, dup keys, surrogates, float over/underflow, controls."""
    if not isinstance(raw_text, str):
        raise StrictJSONError("JSON input must be str")
    _check_text_hygiene(raw_text, check_banned=check_banned)
    try:
        parsed = json.loads(
            raw_text,
            parse_constant=_reject_constant,
            parse_float=_strict_parse_float,
            object_pairs_hook=_no_dup_pairs,
        )
    except StrictJSONError:
        raise
    except Exception as exc:
        raise StrictJSONError(f"Invalid JSON: {exc}") from exc
    _walk_strings_for_surrogates_and_controls(parsed)
    return parsed


def strict_load_file(path: Path, *, check_banned: bool = True) -> Any:
    """Read UTF-8 file and parse with strict_loads."""
    raw_bytes = path.read_bytes()
    try:
        raw_text = raw_bytes.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise StrictJSONError(f"Invalid UTF-8 in {path}: {exc}") from exc
    return strict_loads(raw_text, check_banned=check_banned)


def _req_bool(d: dict[str, Any], key: str, errors: list[str]) -> bool | None:
    val = d.get(key)
    if type(val) is not bool:
        errors.append(f"{key} must be strict bool, got {type(val).__name__}")
        return None
    return val


def _req_nonneg_int(d: dict[str, Any], key: str, errors: list[str]) -> int | None:
    val = d.get(key)
    if type(val) is not int or val < 0:
        errors.append(f"{key} must be strict non-negative int, got {val!r}")
        return None
    return val


def evaluate_verdict(summary: dict[str, Any]) -> dict[str, Any]:
    """Fail-closed production reducer for Wave 25 C1b-NonToric-Z2-Escape."""
    errors: list[str] = []
    if not isinstance(summary, dict):
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": ["summary must be dict"],
        }

    missing = sorted(REQUIRED_TOP_KEYS - set(summary.keys()))
    extra = sorted(set(summary.keys()) - REQUIRED_TOP_KEYS)
    if missing:
        errors.append(f"Missing required keys: {missing}")
    if extra:
        errors.append(f"Unexpected extra keys: {extra}")

    schema_version = _req_nonneg_int(summary, "schema_version", errors)
    if schema_version is not None and schema_version != 1:
        errors.append(f"schema_version must be 1, got {schema_version}")

    ctrl = summary.get("control_classification")
    if type(ctrl) is not str or ctrl != "physical":
        errors.append(
            f"control_classification must be strictly 'physical', got {ctrl!r}"
        )

    probe_grades = summary.get("probe_grades")
    grades: dict[str, str] = {}
    if not isinstance(probe_grades, dict):
        errors.append("probe_grades must be dict")
    else:
        pg_missing = sorted(set(REQUIRED_PROBES) - set(probe_grades.keys()))
        pg_extra = sorted(set(probe_grades.keys()) - set(REQUIRED_PROBES))
        if pg_missing:
            errors.append(f"Missing probe_grades keys: {pg_missing}")
        if pg_extra:
            errors.append(f"Unexpected probe_grades keys: {pg_extra}")
        for pname in REQUIRED_PROBES:
            gval = probe_grades.get(pname)
            if type(gval) is not str or gval not in ALLOWED_PROBE_GRADES:
                errors.append(f"Invalid grade for {pname}: {gval!r}")
            else:
                grades[pname] = gval

    pins_ver = _req_nonneg_int(summary, "upstream_pins_verified_count", errors)
    pins_exp = _req_nonneg_int(summary, "upstream_pins_expected_count", errors)
    b0_pass = _req_bool(summary, "baseline_b0_exact_replay_pass", errors)
    bases_n = _req_nonneg_int(summary, "bases_audited_count", errors)
    picard_n = _req_nonneg_int(summary, "distinct_picard_ranks_count", errors)
    rank3_n = _req_nonneg_int(summary, "bases_with_rank_ge_3_vertical_flux", errors)
    clear_fix_n = _req_nonneg_int(summary, "bases_clearing_fixed_base_component", errors)
    quant_n = _req_nonneg_int(
        summary, "bases_with_quantized_integral_g4_and_positive_tadpole", errors
    )
    quant_clear_n = _req_nonneg_int(
        summary, "bases_with_zero_forced_fixed_components_and_quantized_g4", errors
    )

    lean_thms = _req_nonneg_int(summary, "lean_theorem_count", errors)
    lean_muts = _req_nonneg_int(summary, "lean_live_mutations_killed", errors)
    lean_zimp = _req_bool(summary, "lean_zero_imports", errors)
    lean_zcc = _req_bool(summary, "lean_zero_classical_choice", errors)
    lean_zforb = _req_bool(summary, "lean_zero_forbidden_tokens", errors)

    xcheck_ok = _req_bool(summary, "zero_import_crosscheck_pass", errors)
    fig_ok = _req_bool(summary, "figure_arial_only_pass", errors)
    tamper_ok = _req_bool(summary, "every_leaf_handoff_tamper_pass", errors)

    spend_usd = _req_nonneg_int(summary, "remote_spend_usd", errors)
    tracked_runs = _req_nonneg_int(summary, "tracked_runs_count", errors)

    non_overclaim_keys = (
        "link3_full_pass_claimed",
        "link4_gate5_claimed",
        "dim5_proton_decay_protected_by_z2",
        "moduli_stabilization_claimed",
        "c3_yukawa_rank3_claimed",
    )
    for k in non_overclaim_keys:
        val = _req_bool(summary, k, errors)
        if val is True:
            errors.append(f"{k} must remain False under frozen Task-0 scope")

    if spend_usd is not None and spend_usd != 0:
        errors.append(f"remote_spend_usd must be 0, got {spend_usd}")
    if tracked_runs is not None and tracked_runs != 0:
        errors.append(f"tracked_runs_count must be 0, got {tracked_runs}")
    if pins_exp is not None and pins_exp != 12:
        errors.append(f"upstream_pins_expected_count must be 12, got {pins_exp}")
    if pins_ver is not None and pins_exp is not None and pins_ver > pins_exp:
        errors.append("upstream_pins_verified_count exceeds upstream_pins_expected_count")

    # Quantitative count-hierarchy invariants
    if bases_n is not None:
        if rank3_n is not None and rank3_n > bases_n:
            errors.append("bases_with_rank_ge_3_vertical_flux > bases_audited_count")
        if clear_fix_n is not None and clear_fix_n > bases_n:
            errors.append("bases_clearing_fixed_base_component > bases_audited_count")
        if quant_n is not None and quant_n > bases_n:
            errors.append(
                "bases_with_quantized_integral_g4_and_positive_tadpole > bases_audited_count"
            )
        if quant_clear_n is not None and quant_n is not None and quant_clear_n > quant_n:
            errors.append(
                "bases_with_zero_forced_fixed_components_and_quantized_g4 > quantized count"
            )
        if (
            quant_clear_n is not None
            and clear_fix_n is not None
            and quant_clear_n > clear_fix_n
        ):
            errors.append(
                "bases_with_zero_forced_fixed_components_and_quantized_g4 > clear_fix count"
            )
        if picard_n is not None and picard_n > bases_n:
            errors.append("distinct_picard_ranks_count > bases_audited_count")

    if errors:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": errors}

    # Check hard FAIL in any probe
    if any(grades[p] == "FAIL" for p in REQUIRED_PROBES):
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": [
                f"Probe failed: {p}" for p in REQUIRED_PROBES if grades[p] == "FAIL"
            ],
        }

    # Check OPEN / incomplete
    if any(grades[p] == "OPEN" for p in REQUIRED_PROBES):
        return {
            "overall_verdict": "C1B_INCOMPLETE_OR_OPEN",
            "gate_ok": True,
            "errors": [],
        }

    # All probes resolved; enforce probe-to-metric consistency fail-closed
    if grades["G1_upstream_pins_and_universal_tau41_pushforward"] != "VERIFIED_PASS":
        errors.append("G1 must be VERIFIED_PASS for final verdict")
    if pins_ver != 12 or not b0_pass:
        errors.append("G1 requires 12/12 upstream pins verified and baseline B0 replay PASS")

    if grades["G2_nontoric_global_base_family_geometry"] != "VERIFIED_PASS":
        errors.append("G2 must be VERIFIED_PASS for final verdict")
    if bases_n < 5 or picard_n < 3:
        errors.append("G2 requires >= 5 smooth non-toric bases across >= 3 Picard ranks")

    if grades["G3_multibase_fourfold_vertical_flux_rank"] != "VERIFIED_PASS":
        errors.append("G3 must be VERIFIED_PASS for final verdict")
    if rank3_n < 1:
        errors.append("G3 requires at least 1 base with transversal vertical flux rank >= 3")

    if grades["G5_pure_init_lean_certificates"] != "VERIFIED_PASS":
        errors.append("G5 must be VERIFIED_PASS for final verdict")
    if (
        lean_thms < 24
        or lean_muts < 10
        or not lean_zimp
        or not lean_zcc
        or not lean_zforb
    ):
        errors.append("G5 Lean thresholds not met (>=24 thms, >=10 muts, pure-Init, 0 CC)")

    if grades["G6_zero_import_crosscheck_figure_and_packaging"] != "VERIFIED_PASS":
        errors.append("G6 must be VERIFIED_PASS for final verdict")
    if not (xcheck_ok and fig_ok and tamper_ok):
        errors.append("G6 requires zero-import crosscheck, Arial figure, and leaf-tamper PASS")

    if errors:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": errors}

    g4_grade = grades["G4_algebraic_g4_quantization_and_tadpole_audit"]
    if g4_grade == "VERIFIED_PASS":
        if quant_n >= 1 and quant_clear_n >= 1:
            return {
                "overall_verdict": "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND",
                "gate_ok": True,
                "errors": [],
            }
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": [
                "G4 VERIFIED_PASS requires quantized_integral_g4 >= 1 AND zero_forced_fixed_components_and_quantized_g4 >= 1"
            ],
        }

    if g4_grade == "PASS_CONDITIONAL":
        if quant_n >= 1 and quant_clear_n == 0:
            return {
                "overall_verdict": "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS",
                "gate_ok": True,
                "errors": [],
            }
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": [
                "G4 PASS_CONDITIONAL requires quantized_integral_g4 >= 1 and zero_forced_fixed_components_and_quantized_g4 == 0"
            ],
        }

    if g4_grade == "OBSTRUCTED_SCOPED":
        if quant_n == 0 and quant_clear_n == 0:
            return {
                "overall_verdict": "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION",
                "gate_ok": True,
                "errors": [],
            }
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": [
                "G4 OBSTRUCTED_SCOPED requires quantized counts == 0"
            ],
        }

    return {
        "overall_verdict": "GATE_ERROR",
        "gate_ok": False,
        "errors": [f"Unhandled G4 grade: {g4_grade!r}"],
    }
