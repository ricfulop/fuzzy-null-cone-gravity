"""Frozen Task-0 Verdict Reducer & Strict RFC-8259 JSON Governance for Wave 28 Track W28-A.

Evaluates the 3-way verdict for Non-Perturbative M-Theory on G2-Holonomy Manifolds (X7):
  - SURVIVOR_G2_MTHEORY_TOE_CANDIDATE
  - SCOPED_OBSTRUCTION_G2_MTHEORY
  - HOLD_EXACT_OPEN_GAP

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
    "P1_g2_geometry_chiral_sm",
    "P2_120digit_g2_ds_moduli_stab",
    "P3_g2_axiverse_hydra_and_day0_bounds",
    "P4_link1_w26_1_eft_gate_and_link4_audit",
    "V1_independent_crosscheck_and_lean",
    "V2_reproducibility_figures_and_hygiene",
)

VERDICT_SURVIVOR = "SURVIVOR_G2_MTHEORY_TOE_CANDIDATE"
VERDICT_SCOPED_OBSTRUCTION = "SCOPED_OBSTRUCTION_G2_MTHEORY"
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
    for key in ("schema_version", "track", "tasks", "verdict_classes", "frozen_physics_thresholds"):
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
    unified_compact_g2_survivors: int,
    link1_admissible_unified_survivors: int,
    link4_day0_survives_unified_count: int,
    eft_dynamical_walls_hit: int,
    fabricated_proxy_spectrum_used: bool,
    gate: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Fail-closed dynamic 3-way verdict reducer for Wave 28 Track W28-A."""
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

    u_surv = _require_nonneg_int(unified_compact_g2_survivors, "unified_compact_g2_survivors")
    l1_surv = _require_nonneg_int(link1_admissible_unified_survivors, "link1_admissible_unified_survivors")
    l4_surv = _require_nonneg_int(link4_day0_survives_unified_count, "link4_day0_survives_unified_count")
    walls = _require_nonneg_int(eft_dynamical_walls_hit, "eft_dynamical_walls_hit")
    fab = _require_bool(fabricated_proxy_spectrum_used, "fabricated_proxy_spectrum_used")

    if l1_surv > u_surv:
        raise ValueError(
            f"Inconsistent counts: link1_admissible_unified_survivors ({l1_surv}) > unified_compact_g2_survivors ({u_surv})"
        )
    if l4_surv > l1_surv:
        raise ValueError(
            f"Inconsistent counts: link4_day0_survives_unified_count ({l4_surv}) > link1_admissible_unified_survivors ({l1_surv})"
        )

    p1 = grades["P1_g2_geometry_chiral_sm"]
    p2 = grades["P2_120digit_g2_ds_moduli_stab"]
    p3 = grades["P3_g2_axiverse_hydra_and_day0_bounds"]
    p4 = grades["P4_link1_w26_1_eft_gate_and_link4_audit"]
    v1 = grades["V1_independent_crosscheck_and_lean"]
    v2 = grades["V2_reproducibility_figures_and_hygiene"]

    # Hard consistency checks between pillar grades and survivor counts
    if u_surv > 0:
        if p1 != "PASS_EXPLICIT_COMPACT_G2_CHIRAL_SM_AND_RACETRACK":
            raise ValueError("unified_compact_g2_survivors > 0 requires P1 PASS_EXPLICIT_COMPACT_G2_CHIRAL_SM_AND_RACETRACK")
        if p2 != "PASS_CONTROLLED_COMPACT_METRIC_DS_STABILIZATION":
            raise ValueError("unified_compact_g2_survivors > 0 requires P2 PASS_CONTROLLED_COMPACT_METRIC_DS_STABILIZATION")
        if p3 != "PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS":
            raise ValueError("unified_compact_g2_survivors > 0 requires P3 PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS")
    if p4 == "SURVIVES_LINK1_AND_LINK4_UNIFIED" and l4_surv == 0:
        raise ValueError("P4 SURVIVES_LINK1_AND_LINK4_UNIFIED requires link4_day0_survives_unified_count >= 1")
    if l4_surv > 0 and p4 != "SURVIVES_LINK1_AND_LINK4_UNIFIED":
        raise ValueError("link4_day0_survives_unified_count > 0 requires P4 SURVIVES_LINK1_AND_LINK4_UNIFIED")

    reasons: list[str] = []

    # 1. Fail-closed verification & anti-proxy guard
    if fab:
        reasons.append("fabricated_proxy_spectrum_used_forbidden")
    if any(grades[t] == "OPEN" for t in REQUIRED_TASKS):
        reasons.append("one_or_more_tasks_OPEN")
    if v1 != "PASS":
        reasons.append(f"V1_not_PASS:{v1}")
    if v2 != "PASS":
        reasons.append(f"V2_not_PASS:{v2}")

    if reasons:
        verdict = VERDICT_HOLD_OPEN_GAP
        link3_claimed = False
        link4_claimed = False
        gate_5_credit = "OPEN"
    elif u_surv >= 1:
        if p4 == "SURVIVES_LINK1_AND_LINK4_UNIFIED" and l4_surv >= 1:
            verdict = VERDICT_SURVIVOR
            link3_claimed = True
            link4_claimed = True
            gate_5_credit = "EARNED_DAY0_DERIVED"
            reasons.append(
                f"unified_compact_g2_survivor_cleared_all_pillars_and_links:u={u_surv},l1={l1_surv},l4={l4_surv}"
            )
        elif p4 == "REJECTED_BY_LINK1_COUPLED_SDP_OR_SINGLE_CHANNEL" or l1_surv == 0:
            verdict = VERDICT_SCOPED_OBSTRUCTION
            link3_claimed = False
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append("unified_compact_g2_survivor_rejected_by_link1_eft_gate")
        else:
            verdict = VERDICT_HOLD_OPEN_GAP
            link3_claimed = True
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append(f"unified_compact_g2_link1_pass_link4_unresolved:u={u_surv},l1={l1_surv},l4={l4_surv}")
    else:
        # Zero explicit compact unified G2 survivors
        link3_claimed = False
        link4_claimed = False
        gate_5_credit = "OPEN"
        geom_obstructed = (p1 == "OBSTRUCTED_COMPACT_G2_FAMILIES_NO_CHIRAL_SM_OR_RACETRACK")
        dyn_obstructed = (
            walls >= 1
            or p2 == "OBSTRUCTED_MODULI_STAB_CONTROL_OR_TACHYON"
            or p3 == "OBSTRUCTED_G2_HYDRA_WINO_BHSR_OR_PROTON_DECAY"
            or p4 == "REJECTED_BY_LINK1_COUPLED_SDP_OR_SINGLE_CHANNEL"
        )
        if geom_obstructed and dyn_obstructed:
            verdict = VERDICT_SCOPED_OBSTRUCTION
            reasons.append(
                f"compact_g2_geometry_and_eft_dynamical_walls_obstructed:P1={p1},P2={p2},P3={p3},P4={p4},walls={walls}"
            )
        else:
            verdict = VERDICT_HOLD_OPEN_GAP
            reasons.append(
                f"zero_unified_survivors_without_joint_geom_and_eft_obstruction:P1={p1},P2={p2},P3={p3},P4={p4},walls={walls}"
            )

    assert verdict in g["verdict_classes"], f"Emitted verdict {verdict!r} not in frozen verdict_classes"

    return {
        "verdict": verdict,
        "link3_full_pass_claimed": link3_claimed,
        "link4_day0_pass_claimed": link4_claimed,
        "gate_5_credit": gate_5_credit,
        "fabricated_proxy_spectrum_used": fab,
        "unified_compact_g2_survivors": u_surv,
        "link1_admissible_unified_survivors": l1_surv,
        "link4_day0_survives_unified_count": l4_surv,
        "eft_dynamical_walls_hit": walls,
        "grades": dict(grades),
        "reasons": reasons,
    }
