"""Frozen fail-closed verdict reducer and strict RFC-8259 JSON utilities for Lane B8c.

IMMUTABLE AFTER TASK-0 GATE FREEZE. Any change requires a formal versioned amendment.
"""
from __future__ import annotations

import json
import math
from typing import Any

REQUIRED_TASKS: tuple[str, ...] = (
    "C1_b6b_flux_basis_and_case_i_fan_binding",
    "C2_exact_m_lattice_and_kahler_cone_obstruction_certificates",
    "C3_negative_bbhl_xi_and_gv_worldsheet_alpha_prime_control",
    "C4_optional_high_L_intake_and_r69_comparison",
    "C5_zero_import_crosscheck_and_pure_init_lean",
    "C6_figures_reproduce_check_and_tamper_suite",
)

REQUIRED_GATES: tuple[str, ...] = (
    "upstream_pins_and_quarantine_verified",
    "b6b_to_b7_primal_fan_binding_verified",
    "ks74_04_m_lattice_101_3_obstruction_certified",
    "ks74_04_contracted_bulk_t82_locked_positive",
    "bbhl_negative_xi_lvs_obstructed",
    "worldsheet_gv_and_alpha_prime_control_evaluated",
    "kklt_stabilized_chamber_passed_controls",
    "high_l_intake_evaluated",
    "lean_pure_init_and_zero_import_verified",
)

VALID_VERDICTS: tuple[str, ...] = (
    "BLOCKED",
    "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED",
    "FLUX_BOUND_AND_CONTROLS_CONDITIONAL",
    "FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED",
)


def _reject_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def _parse_finite_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float overflow rejected in strict JSON: {token!r}")
    return val


def _no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
        out[k] = v
    return out


def _validate_serializable(obj: Any) -> None:
    if obj is None or isinstance(obj, bool) or isinstance(obj, int):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float rejected in strict JSON output: {obj!r}")
        return
    if isinstance(obj, str):
        obj.encode("utf-8")
        return
    if isinstance(obj, list):
        for item in obj:
            _validate_serializable(item)
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if type(k) is not str:
                raise TypeError(f"Non-str dict key rejected in strict JSON output: {type(k).__name__}")
            k.encode("utf-8")
            _validate_serializable(v)
        return
    raise TypeError(f"Unsupported type in strict JSON output: {type(obj).__name__}")


def loads_strict_json(raw: str) -> Any:
    """Parse strict RFC-8259 JSON rejecting duplicate keys, NaN/Inf, NUL, and float overflows."""
    if "\x00" in raw:
        raise ValueError("NUL byte rejected in strict JSON input")
    return json.loads(
        raw,
        object_pairs_hook=_no_duplicate_keys,
        parse_constant=_reject_constant,
        parse_float=_parse_finite_float,
    )


def dumps_strict_json(obj: Any) -> str:
    """Serialize deterministic RFC-8259 JSON rejecting non-str keys, lone surrogates, and NaN/Inf."""
    _validate_serializable(obj)
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def _require_bool(mapping: dict[str, Any], key: str) -> bool:
    if key not in mapping:
        raise KeyError(f"Missing required physics gate: {key!r}")
    val = mapping[key]
    if type(val) is not bool:
        raise TypeError(f"Gate {key!r} must be strictly bool, got {type(val).__name__}")
    return val


def reduce_b8c_verdict(
    task_status: dict[str, str],
    physics_gates: dict[str, Any],
    stabilized_chamber_available: bool = False,
) -> dict[str, Any]:
    """Pure fail-closed 4-class verdict reducer for Lane B8c."""
    if type(stabilized_chamber_available) is not bool:
        raise TypeError(f"stabilized_chamber_available must be bool, got {type(stabilized_chamber_available).__name__}")

    missing_tasks = [t for t in REQUIRED_TASKS if t not in task_status]
    if missing_tasks:
        raise KeyError(f"Missing required tasks: {missing_tasks}")

    g = {k: _require_bool(physics_gates, k) for k in REQUIRED_GATES}
    if stabilized_chamber_available and not g["kklt_stabilized_chamber_passed_controls"]:
        pass  # Allowed: stabilized chamber submitted, failed alpha'/GV/BBHL controls -> obstructed
    if not stabilized_chamber_available and g["kklt_stabilized_chamber_passed_controls"]:
        raise ValueError("Contradictory B8c gates: kklt_stabilized_chamber_passed_controls=True without stabilized_chamber_available")

    all_tasks_done = all(task_status[t] == "COMPLETED" for t in REQUIRED_TASKS)
    base_controls_ok = (
        g["upstream_pins_and_quarantine_verified"]
        and g["b6b_to_b7_primal_fan_binding_verified"]
        and g["ks74_04_m_lattice_101_3_obstruction_certified"]
        and g["ks74_04_contracted_bulk_t82_locked_positive"]
        and g["bbhl_negative_xi_lvs_obstructed"]
        and g["worldsheet_gv_and_alpha_prime_control_evaluated"]
        and g["high_l_intake_evaluated"]
        and g["lean_pure_init_and_zero_import_verified"]
    )

    if not (all_tasks_done and base_controls_ok):
        verdict = "BLOCKED"
        alpha_prime_gv_control_certified = False
        reason = "Incomplete C1-C6 tasks or failed foundational pins/obstruction/Lean controls."
    elif g["kklt_stabilized_chamber_passed_controls"]:
        verdict = "FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED"
        alpha_prime_gv_control_certified = True
        reason = "All B6b flux bindings, exact M-lattice checks, and stabilized-chamber alpha'/BBHL/GV controls certified."
    elif stabilized_chamber_available:
        verdict = "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
        alpha_prime_gv_control_certified = False
        reason = "B6b flux binding complete, but candidate stabilized chamber failed alpha'/BBHL/GV controls."
    else:
        # No stabilized KS_74_4_04 chamber exists (obstructed by M-lattice 101/3 + BBHL xi<0);
        # report OBSTRUCTED if evaluating KS_74_4_04 directly, vs CONDITIONAL if awaiting R69 / high-L chamber.
        verdict = "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
        alpha_prime_gv_control_certified = False
        reason = (
            "B6b flux bindings and exact M-lattice/BBHL/contracted-cone obstructions certified on KS_74_4_04; "
            "no aligned alpha'-controlled KKLT/LVS chamber exists on KS_74_4_04 (R69 / high-L conditional intake pending B8a/B8b)."
        )

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "alpha_prime_gv_control_certified": alpha_prime_gv_control_certified,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "reason": reason,
    }
