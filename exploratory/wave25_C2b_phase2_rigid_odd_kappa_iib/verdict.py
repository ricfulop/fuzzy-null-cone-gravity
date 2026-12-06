"""Grade-driven verdict reducer and strict RFC-8259 JSON utilities for Wave 25 C2b Phase 2."""
from __future__ import annotations

import json
from typing import Any, Mapping

REQUIRED_TASKS = (
    "T1_gysin_fw_chirality_theorem_and_cmv12_erratum",
    "T2_cmv12_global_chiral_sugra_and_tadpole_audit",
    "T3_ckm94_odd_kappa_4rigid_kklt_and_lvs",
    "T4_ckm94_3gen_chirality_and_orientifold_audit",
    "T5_link4_eschema_v310_live_stress_test",
    "T6_crosscheck_lean_figures_and_reproduce",
)

VALID_VERDICTS = frozenset({
    "PHASE2_GLOBAL_C1_C2_PASS",
    "PHASE2_CONDITIONAL_PFV_UPLIFT_OPEN",
    "PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN",
    "PHASE2_OBSTRUCTED_SCOPED",
    "PHASE2_BLOCKED",
})


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key: {k!r}")
        out[k] = v
    return out


def _reject_nonstandard_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def loads_strict_json(raw: str) -> Any:
    """Parse JSON strictly rejecting duplicate keys and NaN/Infinity constants."""
    return json.loads(
        raw,
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_nonstandard_constant,
    )


def dumps_strict_json(obj: Any) -> str:
    """Serialize canonical strict RFC-8259 JSON with sorted keys and allow_nan=False."""
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def reduce_phase2_verdict(
    task_status: Mapping[str, str],
    gates: Mapping[str, Any],
) -> dict[str, Any]:
    """Derive C2b Phase 2 verdict purely from task completion and explicit boolean physics gates."""
    missing = [t for t in REQUIRED_TASKS if t not in task_status]
    incomplete = [t for t in REQUIRED_TASKS if task_status.get(t) != "COMPLETED"]
    if missing or incomplete:
        return {
            "verdict": "PHASE2_BLOCKED",
            "missing_tasks": missing,
            "incomplete_tasks": incomplete,
            "rationale": f"Required tasks incomplete: missing={missing}, incomplete={incomplete}.",
        }

    req_bools = (
        "rigid_4mod_hessian_pos_def",
        "three_gen_chiral_exotic_free_smooth_orientifold",
        "tadpole_headroom_positive",
        "explicit_pfv_w0_constructed",
        "ds_uplift_verified",
        "link4_day0_all_corridors_compatible",
    )
    for k in req_bools:
        if k not in gates or type(gates[k]) is not bool:
            raise ValueError(f"Gate {k!r} must be an explicit bool, got {gates.get(k)!r}")

    if not gates["rigid_4mod_hessian_pos_def"]:
        verdict = "PHASE2_OBSTRUCTED_SCOPED"
        rationale = "No strictly stabilized 4-modulus rigid-divisor non-diagonal vacuum found."
    elif (
        gates["three_gen_chiral_exotic_free_smooth_orientifold"]
        and gates["tadpole_headroom_positive"]
        and gates["explicit_pfv_w0_constructed"]
        and gates["ds_uplift_verified"]
        and gates["link4_day0_all_corridors_compatible"]
    ):
        verdict = "PHASE2_GLOBAL_C1_C2_PASS"
        rationale = "All C1, C2, PFV |W_0|, dS uplift, and Link 4 Day-0 gates certified."
    elif (
        gates["three_gen_chiral_exotic_free_smooth_orientifold"]
        and gates["tadpole_headroom_positive"]
    ):
        verdict = "PHASE2_CONDITIONAL_PFV_UPLIFT_OPEN"
        rationale = (
            "Strict 4-modulus rigid-divisor stabilization, 3-gen exotic-free smooth orientifold, "
            "and D3 tadpole headroom established; explicit PFV |W_0| and/or dS uplift remain open."
        )
    else:
        verdict = "PHASE2_PARTIAL_CHIRAL_OR_TADPOLE_OPEN"
        rationale = (
            "Strict 4-modulus rigid-divisor non-diagonal stabilization achieved inside the stretched "
            "Kahler cone, while smooth exotic-free 3-gen orientifold closure or tadpole headroom remains open."
        )

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "missing_tasks": [],
        "incomplete_tasks": [],
        "rationale": rationale,
    }
