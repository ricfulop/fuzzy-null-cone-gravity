"""Frozen fail-closed 6-class verdict reducer and strict RFC-8259 JSON utilities for Lane B8e.

IMMUTABLE AFTER TASK-0 GATE FREEZE (D00). Any change requires a formal versioned amendment.
"""
from __future__ import annotations

import json
import math
from typing import Any

REQUIRED_TASKS: tuple[str, ...] = (
    "E1_b8d_intake_and_86source_farkas_nogo",
    "E2_105mod_worldsheet_vs_pfaffian_frontier",
    "E3_210x210_susy_hessian_and_218x218_d7_schur",
    "E4_105mode_exact_rational_link4_and_trust_boundary",
    "E5_zero_import_80digit_crosscheck_and_pure_init_lean",
    "E6_figures_reproduce_check_and_tamper_suite",
)

REQUIRED_GATES: tuple[str, ...] = (
    "e1_b8d_intake_and_farkas_nogo_verified",
    "e2_bbhl_metric_and_pareto_frontier_verified",
    "b8e_controlled_worldsheet_and_pfaffian_vacuum_available",
    "b8c_alpha_prime_and_gv_control_certified",
    "forward_105mod_diw_converged_and_x_gt_2",
    "hessian_210x210_fd_verified_pos_def",
    "coupled_218x218_d7_position_schur_certified",
    "physical_19_k3_e3_pfaffians_and_local_S_ds_uplift_verified",
    "link4_any_mode_or_corridor_excluded",
    "link4_all_105_modes_and_corridors_survives_day0",
)

VALID_VERDICTS: tuple[str, ...] = (
    "BLOCKED",
    "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL",
    "OBSTRUCTED_HESSIAN_OR_OPEN_D7_SCHUR",
    "BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED",
    "BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN",
    "FULL_C1_C2_LINK4_SURVIVES_DAY0",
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
        if "\x00" in obj or "\x7f" in obj:
            raise ValueError("NUL or DEL control char rejected in strict JSON string")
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
            if "\x00" in k or "\x7f" in k:
                raise ValueError("NUL or DEL control char rejected in strict JSON key")
            _validate_serializable(v)
        return
    raise TypeError(f"Unsupported type in strict JSON output: {type(obj).__name__}")


def loads_strict_json(raw: str) -> Any:
    """Parse strict RFC-8259 JSON rejecting duplicate keys, NaN/Inf, overflows, and NUL/DEL controls."""
    if "\x00" in raw or "\x7f" in raw:
        raise ValueError("NUL or DEL control byte rejected in strict JSON input")
    return json.loads(
        raw,
        object_pairs_hook=_no_duplicate_keys,
        parse_constant=_reject_constant,
        parse_float=_parse_finite_float,
    )


def dumps_strict_json(obj: Any) -> str:
    """Serialize deterministic RFC-8259 JSON rejecting non-str keys, surrogates, controls, and NaN/Inf."""
    _validate_serializable(obj)
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=False) + "\n"


def _require_bool(mapping: dict[str, Any], key: str) -> bool:
    if key not in mapping:
        raise KeyError(f"Missing required physics gate: {key!r}")
    val = mapping[key]
    if type(val) is not bool:
        raise TypeError(f"Gate {key!r} must be strictly bool, got {type(val).__name__}")
    return val


def reduce_b8e_verdict(task_status: dict[str, str], physics_gates: dict[str, Any]) -> dict[str, Any]:
    """Pure fail-closed 6-class verdict reducer for Lane B8e (KS_106_4_17 105-Modulus KKLT & Link 4).

    Enforces:
      1. All 6 tasks E1-E6 COMPLETED and E1/E2 intake, Farkas, BBHL & frontier checks PASS -> else BLOCKED.
      2. No physically controlled worldsheet + Pfaffian-hierarchy 105-mod vacuum available (or B8c alpha'/GV
         control not certified) -> OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL (gate_5_credit = OPEN).
      3. Forward 105-mod D_I W = 0 / x_I > 2 or 210x210 FD Hessian positivity fails ->
         OBSTRUCTED_HESSIAN_OR_OPEN_D7_SCHUR (gate_5_credit = OPEN).
      4. Controlled 105-mod bulk KKLT & 210x210 Hessian certified:
         - Contradictory (excluded=True and survives=True) -> ValueError (fail closed).
         - Any single excluded axion mode (among all 105) or non-axion corridor ->
           BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED (gate_5_credit = EXCLUDED).
         - Coupled 218x218 D7-position 4D Schur gate, 19 K3-E3 Pfaffians + local S/dS uplift,
           and all 105/105 Link 4 modes & 5/5 corridors certified ->
           FULL_C1_C2_LINK4_SURVIVES_DAY0 (gate_5_credit = SURVIVES_DAY0).
         - Otherwise -> BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN (gate_5_credit = OPEN).
    """
    missing_tasks = [t for t in REQUIRED_TASKS if t not in task_status]
    if missing_tasks:
        raise KeyError(f"Missing required tasks: {missing_tasks}")
    extra_tasks = [t for t in task_status if t not in REQUIRED_TASKS]
    if extra_tasks:
        raise ValueError(f"Unknown task keys rejected: {extra_tasks}")

    g = {k: _require_bool(physics_gates, k) for k in REQUIRED_GATES}
    if g["link4_any_mode_or_corridor_excluded"] and g["link4_all_105_modes_and_corridors_survives_day0"]:
        raise ValueError("Contradictory Link 4 gates: cannot be both excluded and survives_day0")

    all_tasks_done = all(task_status[t] == "COMPLETED" for t in REQUIRED_TASKS)
    controls_ok = g["e1_b8d_intake_and_farkas_nogo_verified"] and g["e2_bbhl_metric_and_pareto_frontier_verified"]

    if not (all_tasks_done and controls_ok):
        verdict = "BLOCKED"
        gate_5_credit = "OPEN"
        reason = "Incomplete required tasks E1-E6 or failed E1/E2 custody, Farkas, BBHL, or frontier checks."
    elif not (
        g["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"]
        and g["b8c_alpha_prime_and_gv_control_certified"]
    ):
        verdict = "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"
        gate_5_credit = "OPEN"
        reason = (
            "No KS_106_4_17 105-modulus vacuum satisfies simultaneous stretched worldsheet control, "
            "bounded physical Pfaffian hierarchy, and B8c alpha'/GV control (while 86-source truncation "
            "is obstructed for all Pfaffians by exact CY3 Farkas-to-F-term duals)."
        )
    elif not (g["forward_105mod_diw_converged_and_x_gt_2"] and g["hessian_210x210_fd_verified_pos_def"]):
        verdict = "OBSTRUCTED_HESSIAN_OR_OPEN_D7_SCHUR"
        gate_5_credit = "OPEN"
        reason = "Forward 105-modulus D_I W = 0, x_I > 2 pairing, or 210x210 FD Hessian positivity failed."
    elif g["link4_any_mode_or_corridor_excluded"]:
        verdict = "BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
        gate_5_credit = "EXCLUDED"
        reason = "Controlled 105-modulus bulk KKLT & 210x210 Hessian certified, but >= 1 of 105 axion modes or corridors is excluded."
    elif (
        g["coupled_218x218_d7_position_schur_certified"]
        and g["physical_19_k3_e3_pfaffians_and_local_S_ds_uplift_verified"]
        and g["link4_all_105_modes_and_corridors_survives_day0"]
    ):
        verdict = "FULL_C1_C2_LINK4_SURVIVES_DAY0"
        gate_5_credit = "SURVIVES_DAY0"
        reason = "All 105 bulk moduli, coupled 218x218 D7-position Schur stabilization, 19 K3-E3 Pfaffians, local S+dS uplift, and 105/105 Link 4 corridors certified."
    else:
        verdict = "BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
        gate_5_credit = "OPEN"
        reason = "Controlled 105-modulus bulk KKLT & 210x210 Hessian certified with 0 Link 4 exclusions; 218x218 D7 positions, 19 K3-E3 Pfaffians, local S+dS uplift, or full 105-mode survival remains open."

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "gate_5_credit": gate_5_credit,
        "link3_full_pass_claimed": bool(verdict == "FULL_C1_C2_LINK4_SURVIVES_DAY0"),
        "link4_day0_pass_claimed": bool(verdict == "FULL_C1_C2_LINK4_SURVIVES_DAY0"),
        "reason": reason,
    }
