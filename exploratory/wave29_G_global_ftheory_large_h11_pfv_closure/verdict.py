"""Frozen Task-0 Verdict Reducer & Strict RFC-8259 JSON Governance for Wave 29 Track W29-G.

Evaluates the frozen 3-way verdict strictly from raw Pillar 1-4 and Verification V1-V2 grades:
  - SURVIVOR_GLOBAL_FTHEORY_PFV_KKLT
  - SCOPED_OBSTRUCTION_GLOBAL_KKLT_VISE
  - HOLD_EXACT_OPEN_GAP

Enforces fail-closed governance:
  - fabricated_proxy_spectrum_used must be False (otherwise fail-closed HOLD_EXACT_OPEN_GAP)
  - w26_1_dependency_used must be False (X26-1 containment: never rely on refuted W26-1)
  - Never grants Link-3 or Link-4 credit unless at least one concrete microscopic model clears
    Pillars 1, 2, 3, and audited Wave 25 A5/A1c/A2d/A3g Link 1 simultaneously.
  - Strictly validates RFC-8259 JSON (rejecting NaN, Infinity, -Infinity, and duplicate keys).

This file is frozen at Task 0 and MUST remain byte-identical through final verification.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"

REQUIRED_TASKS: tuple[str, ...] = (
    "P1_global_tadpole_and_sm_escape",
    "P2_kklt_lambda_cmp_tadpole_vise",
    "P3_non_antid3_uplift_and_ftheory",
    "P4_wave25_link1_eft_gate",
    "V1_crosscheck_and_lean",
    "V2_repro_figures_hygiene",
)

VERDICT_SURVIVOR = "SURVIVOR_GLOBAL_FTHEORY_PFV_KKLT"
VERDICT_SCOPED_OBSTRUCTION = "SCOPED_OBSTRUCTION_GLOBAL_KKLT_VISE"
VERDICT_HOLD_OPEN_GAP = "HOLD_EXACT_OPEN_GAP"


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key rejected (strict RFC-8259): {k!r}")
        out[k] = v
    return out


def _reject_nonstandard_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def strict_json_loads(text: str) -> Any:
    """Parse strict RFC-8259 JSON, rejecting NaN, Infinity, -Infinity, and duplicate keys."""
    return json.loads(
        text,
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_nonstandard_constant,
    )


def assert_strict_finite_json(obj: Any, path: str = "$") -> None:
    """Recursively ensure no NaN/Inf floats exist prior to strict serialization."""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj!r}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                raise ValueError(f"Non-string JSON object key at {path}: {k!r}")
            assert_strict_finite_json(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            assert_strict_finite_json(item, f"{path}[{idx}]")


def load_gate(path: Path | None = None) -> dict[str, Any]:
    target = GATE_PATH if path is None else Path(path)
    gate = strict_json_loads(target.read_text(encoding="utf-8"))
    if not isinstance(gate, dict):
        raise ValueError("design_gate.json root must be a JSON object")
    for key in (
        "schema_version",
        "track",
        "track_code",
        "tasks",
        "verdict_classes",
        "frozen_physics_thresholds",
        "link1_baseline_policy",
        "pinned_wave25_link1_sha256",
    ):
        if key not in gate:
            raise ValueError(f"Missing required design_gate key: {key!r}")
    return gate


def _require_nonneg_int(val: Any, name: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{name} must be a non-negative int, got {val!r}")
    return val


def _require_bool(val: Any, name: str) -> bool:
    if type(val) is not bool:
        raise ValueError(f"{name} must be a bool, got {val!r}")
    return val


def compute_verdict(
    grades: dict[str, str],
    *,
    unified_survivor_count: int,
    link1_admissible_unified_count: int,
    link4_day0_survives_unified_count: int,
    fabricated_proxy_spectrum_used: bool,
    w26_1_dependency_used: bool = False,
    gate: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Fail-closed 3-way dynamic verdict reducer for Wave 29 Track W29-G."""
    g = load_gate() if gate is None else gate
    tasks_cfg = g["tasks"]

    if not isinstance(grades, dict):
        raise ValueError("grades must be a dict")
    missing = [t for t in REQUIRED_TASKS if t not in grades]
    extra = [t for t in grades if t not in REQUIRED_TASKS]
    if missing or extra:
        raise ValueError(f"Task grade keys mismatch: missing={missing}, extra={extra}")

    for t in REQUIRED_TASKS:
        allowed = tasks_cfg[t]["allowed_grades"]
        if grades[t] not in allowed:
            raise ValueError(f"Invalid grade {grades[t]!r} for task {t!r}; allowed={allowed}")

    u_surv = _require_nonneg_int(unified_survivor_count, "unified_survivor_count")
    l1_surv = _require_nonneg_int(link1_admissible_unified_count, "link1_admissible_unified_count")
    l4_surv = _require_nonneg_int(link4_day0_survives_unified_count, "link4_day0_survives_unified_count")
    fab = _require_bool(fabricated_proxy_spectrum_used, "fabricated_proxy_spectrum_used")
    w26 = _require_bool(w26_1_dependency_used, "w26_1_dependency_used")

    if l1_surv > u_surv:
        raise ValueError(
            f"Inconsistent counts: link1_admissible_unified_count ({l1_surv}) > unified_survivor_count ({u_surv})"
        )
    if l4_surv > l1_surv:
        raise ValueError(
            f"Inconsistent counts: link4_day0_survives_unified_count ({l4_surv}) > link1_admissible_unified_count ({l1_surv})"
        )

    p1 = grades["P1_global_tadpole_and_sm_escape"]
    p2 = grades["P2_kklt_lambda_cmp_tadpole_vise"]
    p3 = grades["P3_non_antid3_uplift_and_ftheory"]
    p4 = grades["P4_wave25_link1_eft_gate"]
    v1 = grades["V1_crosscheck_and_lean"]
    v2 = grades["V2_repro_figures_hygiene"]

    if u_surv > 0:
        if p1 != "PASS_GLOBAL_MODEL_QGT504_BDGL_QREM_SM":
            raise ValueError("unified_survivor_count > 0 requires P1 PASS_GLOBAL_MODEL_QGT504_BDGL_QREM_SM")
        if p2 != "PASS_SIMULTANEOUS_CMP_LAMBDA_OBS_AND_TADPOLE":
            raise ValueError("unified_survivor_count > 0 requires P2 PASS_SIMULTANEOUS_CMP_LAMBDA_OBS_AND_TADPOLE")
        if p3 not in (
            "PASS_CONTROLLED_NON_ANTID3_DS_WITH_LAMBDA_OBS",
            "OBSTRUCTED_TBRANE_AND_KKLT_FTERM_CONTROL_WALLS",
        ):
            raise ValueError("unified_survivor_count > 0 requires resolved P3 grade")
    if p4 == "SURVIVES_WAVE25_LINK1_UNIFIED" and l1_surv == 0:
        raise ValueError("P4 SURVIVES_WAVE25_LINK1_UNIFIED requires link1_admissible_unified_count >= 1")
    if p4 in (
        "DIAGNOSTIC_WEAK_IIB_WAVE25_LINK1_ADMISSIBLE_ZERO_UNIFIED_SURVIVORS",
        "STRONG_FTHEORY_LINK1_OPEN_ZERO_UNIFIED_SURVIVORS",
    ) and u_surv > 0:
        raise ValueError("P4 zero-unified grade contradicts unified_survivor_count > 0")

    hold_reasons: list[str] = []
    if fab:
        hold_reasons.append("fabricated_proxy_spectrum_used_forbidden")
    if w26:
        hold_reasons.append("refuted_w26_1_baseline_forbidden")
    if any(grades[t] == "OPEN" for t in REQUIRED_TASKS):
        hold_reasons.append("one_or_more_tasks_OPEN")
    if v1 != "PASS":
        hold_reasons.append(f"V1_not_PASS:{v1}")
    if v2 != "PASS":
        hold_reasons.append(f"V2_not_PASS:{v2}")

    reasons: list[str] = []
    if hold_reasons:
        verdict = VERDICT_HOLD_OPEN_GAP
        link3_claimed = False
        link4_claimed = False
        gate_5_credit = "OPEN"
        reasons.extend(hold_reasons)
    elif u_surv >= 1 and l1_surv >= 1 and p4 == "SURVIVES_WAVE25_LINK1_UNIFIED":
        verdict = VERDICT_SURVIVOR
        link3_claimed = True
        link4_claimed = bool(l4_surv >= 1)
        gate_5_credit = "EARNED_DAY0_DERIVED" if link4_claimed else "OPEN"
        reasons.append(
            f"unified_survivor_cleared_pillars_and_wave25_link1:u={u_surv},l1={l1_surv},l4={l4_surv}"
        )
    elif u_surv >= 1 and (l1_surv == 0 or p4 == "REJECTED_BY_WAVE25_LINK1"):
        verdict = VERDICT_SCOPED_OBSTRUCTION
        link3_claimed = False
        link4_claimed = False
        gate_5_credit = "OPEN"
        reasons.append("unified_candidates_rejected_by_wave25_link1")
    else:
        has_proven_obstruction = (
            p2 in ("OBSTRUCTED_GLOBAL_KKLT_VISE_WITH_SCOPED_FRONTIER", "OBSTRUCTED_UNCONDITIONAL_ALL_CY3_CY4")
            or p1 == "OBSTRUCTED_TADPOLE_WHITNEY_BACKFIRE_AND_SM_GAP"
            or p3 == "OBSTRUCTED_TBRANE_AND_KKLT_FTERM_CONTROL_WALLS"
            or p4 == "REJECTED_BY_WAVE25_LINK1"
        )
        if has_proven_obstruction:
            verdict = VERDICT_SCOPED_OBSTRUCTION
            link3_claimed = False
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append(
                f"scoped_obstruction_established:P1={p1},P2={p2},P3={p3},P4={p4}"
            )
        else:
            verdict = VERDICT_HOLD_OPEN_GAP
            link3_claimed = False
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append(f"no_survivor_and_no_obstruction:P1={p1},P2={p2},P3={p3},P4={p4}")

    assert verdict in g["verdict_classes"], f"Emitted verdict {verdict!r} not in frozen verdict_classes"

    return {
        "verdict": verdict,
        "link3_full_pass_claimed": link3_claimed,
        "link4_day0_pass_claimed": link4_claimed,
        "gate_5_credit": gate_5_credit,
        "fabricated_proxy_spectrum_used": fab,
        "w26_1_dependency_used": w26,
        "unified_survivor_count": u_surv,
        "link1_admissible_unified_count": l1_surv,
        "link4_day0_survives_unified_count": l4_surv,
        "grades": dict(grades),
        "reasons": reasons,
    }
