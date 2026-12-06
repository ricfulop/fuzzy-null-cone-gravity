"""Frozen fail-closed verdict reducer and strict RFC-8259 JSON utilities for Lane B8b.

IMMUTABLE AFTER TASK-0 GATE FREEZE. Any change requires a formal versioned amendment.
"""
from __future__ import annotations

import json
import math
from typing import Any

REQUIRED_TASKS: tuple[str, ...] = (
    "H1_susy_ads_pairing_and_ckm94_calibration",
    "H2_ker_q_axionic_nullspace_control_71_of_73",
    "H3_forward_73mod_kklt_and_146x146_hessian",
    "H4_canonical_73mode_axion_spectrum_and_link4_screen",
    "H5_zero_import_crosscheck_and_pure_init_lean",
    "H6_figures_reproduce_check_and_tamper_suite",
)

REQUIRED_GATES: tuple[str, ...] = (
    "h1_ckm94_pairing_calibration_pass",
    "h2_ker_q_nullspace_control_pass",
    "b8a_stretched_aligned_chamber_available",
    "forward_73mod_diw_converged_and_x_gt_2",
    "hessian_146x146_fd_verified_pos_def",
    "b8c_alpha_prime_and_gv_control_certified",
    "unconditional_73_zero_flux_and_torsion_verified",
    "local_S_quiver_and_ds_uplift_verified",
    "link4_any_mode_or_corridor_excluded",
    "link4_all_73_modes_and_corridors_survives_day0",
)

VALID_VERDICTS: tuple[str, ...] = (
    "BLOCKED",
    "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT",
    "OBSTRUCTED_HESSIAN_OR_CONTROL",
    "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED",
    "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN",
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
        obj.encode("utf-8")  # Reject lone UTF-16 surrogates
        return
    if isinstance(obj, list):
        for item in obj:
            _validate_serializable(item)
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if type(k) is not str:
                raise TypeError(f"Non-str dict key rejected in strict JSON output: {type(k).__name__}")
            k.encode("utf-8")  # Reject lone UTF-16 surrogates in keys
            _validate_serializable(v)
        return
    raise TypeError(f"Unsupported type in strict JSON output: {type(obj).__name__}")


def loads_strict_json(raw: str) -> Any:
    """Parse strict RFC-8259 JSON rejecting duplicate keys, NaN/Inf, and float overflows."""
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


def reduce_b8b_verdict(task_status: dict[str, str], physics_gates: dict[str, Any]) -> dict[str, Any]:
    """Pure fail-closed 6-class verdict reducer for Lane B8b.

    Enforces:
      1. All 6 tasks COMPLETED and both calibration/nullspace controls (H1 & H2) PASS -> else BLOCKED.
      2. If no stretched aligned chamber is available in K_ext (or neutral rank < 73 without valid flux branch)
         -> OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT.
      3. If forward 73-mod D_I W = 0 fails, any fermion singular value x_I <= 2, 146x146 Hessian fails FD/pos-def,
         or B8c alpha'/GV control fails -> OBSTRUCTED_HESSIAN_OR_CONTROL.
      4. If 73-mod bulk KKLT & 146x146 Hessian are certified:
         - Any single excluded axion mode (per #3068) or corridor exclusion -> BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED.
         - Contradictory (excluded=True and survives=True) -> ValueError (fail closed).
         - All 73/73 unconditional zero-flux+torsion, local S+dS uplift, and 73/73 Link 4 survival
           -> FULL_C1_C2_LINK4_SURVIVES_DAY0.
         - Otherwise -> BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN.
    """
    missing_tasks = [t for t in REQUIRED_TASKS if t not in task_status]
    if missing_tasks:
        raise KeyError(f"Missing required tasks: {missing_tasks}")

    g = {k: _require_bool(physics_gates, k) for k in REQUIRED_GATES}
    if g["link4_any_mode_or_corridor_excluded"] and g["link4_all_73_modes_and_corridors_survives_day0"]:
        raise ValueError("Contradictory Link 4 gates: cannot be both excluded and survives_day0")

    all_tasks_done = all(task_status[t] == "COMPLETED" for t in REQUIRED_TASKS)
    controls_ok = g["h1_ckm94_pairing_calibration_pass"] and g["h2_ker_q_nullspace_control_pass"]

    if not (all_tasks_done and controls_ok):
        verdict = "BLOCKED"
        gate_5_credit = "OPEN"
        reason = "Incomplete required tasks or failed H1/H2 mathematical controls."
    elif not g["b8a_stretched_aligned_chamber_available"]:
        verdict = "OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT"
        gate_5_credit = "OPEN"
        reason = "No stretched aligned 73-modulus chamber available (or neutral-only rank < 73 forces exact ker(q) axionic zero modes)."
    elif not (
        g["forward_73mod_diw_converged_and_x_gt_2"]
        and g["hessian_146x146_fd_verified_pos_def"]
        and g["b8c_alpha_prime_and_gv_control_certified"]
    ):
        verdict = "OBSTRUCTED_HESSIAN_OR_CONTROL"
        gate_5_credit = "OPEN"
        reason = "Forward 73-modulus D_I W = 0, x_I > 2 pairing, 146x146 Hessian positivity, or alpha'/GV control failed."
    elif g["link4_any_mode_or_corridor_excluded"]:
        verdict = "BULK_73MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"
        gate_5_credit = "EXCLUDED"
        reason = "73-modulus bulk KKLT & 146x146 Hessian certified, but >= 1 of 73 canonical axion modes or Link 4 corridors is excluded."
    elif (
        g["unconditional_73_zero_flux_and_torsion_verified"]
        and g["local_S_quiver_and_ds_uplift_verified"]
        and g["link4_all_73_modes_and_corridors_survives_day0"]
    ):
        verdict = "FULL_C1_C2_LINK4_SURVIVES_DAY0"
        gate_5_credit = "SURVIVES_DAY0"
        reason = "All 73 bulk moduli, unconditional zero-flux+torsion, local S+dS uplift, alpha'/GV control, and 73/73 Link 4 corridors certified."
    else:
        verdict = "BULK_73MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
        gate_5_credit = "OPEN"
        reason = "73-modulus bulk KKLT & 146x146 Hessian certified with 0 Link 4 exclusions; local S/dS uplift, odd-flux Pfaffians/torsion, or full 73-mode survival remains open."

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "gate_5_credit": gate_5_credit,
        "link3_full_pass_claimed": bool(verdict == "FULL_C1_C2_LINK4_SURVIVES_DAY0"),
        "link4_day0_pass_claimed": bool(verdict == "FULL_C1_C2_LINK4_SURVIVES_DAY0"),
        "reason": reason,
    }
