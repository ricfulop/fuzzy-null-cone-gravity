"""Frozen Task-0 Verdict Reducer & Strict RFC-8259 JSON Governance for Wave 27 Track W27-3A.

Evaluates dynamic verdicts strictly from raw task grades and derived counts for:
  - Escape 1 (Non-Toric / Quotient CICY & Low-h11 n_a = 0 Swiss-Cheese LVS)
  - Escape 2 (Full-Axion-Lifted Small-h11 Non-Equal-Pfaffian KKLT dS)
  - Link 1 (Pinned W26-1 uv_eft_gate.py) + Link 4 (Wave 25 E-Matrix) Scoring
  - Verification V1 (Zero-Import Cross-Check & Pure-Init Lean 4.36.0) + V2 (Replay & Hygiene)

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
    "E1_nontoric_quotient_lvs_escape",
    "E2_small_h11_nonequal_pfaffian_kklt_escape",
    "E3_link1_uv_eft_and_link4_ematrix_scoring",
    "V1_independent_crosscheck_and_lean",
    "V2_reproducibility_figures_and_hygiene",
)

VERDICT_PASS_UNIFIED = "PASS_CONSTRUCTIVE_IIB_ESCAPE_UNIFIED_SURVIVOR"
VERDICT_CONDITIONAL_LINK4_OPEN = "CONDITIONAL_CONSTRUCTIVE_ESCAPE_LINK1_PASS_LINK4_OPEN"
VERDICT_EXCLUDED_LINK1_OR_LINK4 = "EXCLUDED_ON_LINK1_OR_LINK4"
VERDICT_SCOPED_OBSTRUCTION = "SCOPED_OBSTRUCTION_BOTH_ESCAPES_CLOSED"
VERDICT_INCOMPLETE = "INCOMPLETE_OR_FAILED_VERIFICATION"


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
    escape1_unified_survivors: int,
    escape2_unified_survivors: int,
    link1_admissible_unified_survivors: int,
    link4_day0_survives_unified_count: int,
    link4_day0_excluded_unified_count: int,
    fabricated_proxy_spectrum_used: bool,
    gate: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Fail-closed dynamic verdict reducer for Wave 27 Track W27-3A."""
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

    e1_surv = _require_nonneg_int(escape1_unified_survivors, "escape1_unified_survivors")
    e2_surv = _require_nonneg_int(escape2_unified_survivors, "escape2_unified_survivors")
    l1_surv = _require_nonneg_int(link1_admissible_unified_survivors, "link1_admissible_unified_survivors")
    l4_pass = _require_nonneg_int(link4_day0_survives_unified_count, "link4_day0_survives_unified_count")
    l4_excl = _require_nonneg_int(link4_day0_excluded_unified_count, "link4_day0_excluded_unified_count")
    fab = _require_bool(fabricated_proxy_spectrum_used, "fabricated_proxy_spectrum_used")

    total_unified = e1_surv + e2_surv
    if l1_surv > total_unified:
        raise ValueError(
            f"Inconsistent counts: link1_admissible_unified_survivors ({l1_surv}) > total_unified ({total_unified})"
        )
    if l4_pass + l4_excl > total_unified:
        raise ValueError(
            f"Inconsistent counts: l4_pass ({l4_pass}) + l4_excl ({l4_excl}) > total_unified ({total_unified})"
        )

    e1_g = grades["E1_nontoric_quotient_lvs_escape"]
    e2_g = grades["E2_small_h11_nonequal_pfaffian_kklt_escape"]
    e3_g = grades["E3_link1_uv_eft_and_link4_ematrix_scoring"]
    v1_g = grades["V1_independent_crosscheck_and_lean"]
    v2_g = grades["V2_reproducibility_figures_and_hygiene"]

    # Hard consistency checks between escape grades and survivor counts
    if e1_g == "PASS_ESCAPE1_UNIFIED_SURVIVOR" and e1_surv == 0:
        raise ValueError("E1 grade PASS_ESCAPE1_UNIFIED_SURVIVOR requires escape1_unified_survivors >= 1")
    if e1_g != "PASS_ESCAPE1_UNIFIED_SURVIVOR" and e1_surv > 0:
        raise ValueError("escape1_unified_survivors > 0 requires E1 grade PASS_ESCAPE1_UNIFIED_SURVIVOR")
    if e2_g == "PASS_ESCAPE2_UNIFIED_SURVIVOR" and e2_surv == 0:
        raise ValueError("E2 grade PASS_ESCAPE2_UNIFIED_SURVIVOR requires escape2_unified_survivors >= 1")
    if e2_g != "PASS_ESCAPE2_UNIFIED_SURVIVOR" and e2_surv > 0:
        raise ValueError("escape2_unified_survivors > 0 requires E2 grade PASS_ESCAPE2_UNIFIED_SURVIVOR")

    reasons: list[str] = []

    # 1. Fail-closed verification and proxy guard
    if fab:
        reasons.append("fabricated_proxy_spectrum_used_forbidden")
    if any(grades[t] == "OPEN" for t in REQUIRED_TASKS):
        reasons.append("one_or_more_tasks_OPEN")
    if v1_g != "PASS":
        reasons.append(f"V1_not_PASS:{v1_g}")
    if v2_g != "PASS":
        reasons.append(f"V2_not_PASS:{v2_g}")

    if reasons:
        verdict = VERDICT_INCOMPLETE
        link3_claimed = False
        link4_claimed = False
        gate_5_credit = "OPEN"
    elif total_unified == 0:
        # Both Escape 1 and Escape 2 closed cleanly with 0 unified survivors
        if e3_g == "SURVIVES_LINK1_AND_LINK4_DAY0_UNIFIED":
            raise ValueError("Cannot claim SURVIVES_LINK1_AND_LINK4_DAY0_UNIFIED with 0 unified survivors")
        verdict = VERDICT_SCOPED_OBSTRUCTION
        link3_claimed = False
        link4_claimed = False
        gate_5_credit = "OPEN"
        reasons.append(f"zero_unified_survivors:E1={e1_g},E2={e2_g},E3={e3_g}")
    else:
        # At least one genuine unified Link-3 survivor exists in Escape 1 or Escape 2!
        if e3_g == "REJECTED_BY_LINK1_COUPLED_SDP_OR_SINGLE_CHANNEL" or l1_surv == 0:
            verdict = VERDICT_EXCLUDED_LINK1_OR_LINK4
            link3_claimed = False
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append("unified_survivor_rejected_by_link1_uv_eft_gate")
        elif e3_g == "SURVIVES_LINK1_AND_LINK4_DAY0_UNIFIED" and l4_pass >= 1:
            verdict = VERDICT_PASS_UNIFIED
            link3_claimed = True
            link4_claimed = True
            gate_5_credit = "EARNED_DAY0_DERIVED"
            reasons.append(
                f"unified_survivor_cleared_all_gates:e1={e1_surv},e2={e2_surv},l1={l1_surv},l4_pass={l4_pass}"
            )
        elif l4_pass == 0 and l4_excl == l1_surv and l4_excl >= 1:
            verdict = VERDICT_EXCLUDED_LINK1_OR_LINK4
            link3_claimed = True
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append("all_link1_admissible_unified_survivors_excluded_day0_link4")
        else:
            verdict = VERDICT_CONDITIONAL_LINK4_OPEN
            link3_claimed = True
            link4_claimed = False
            gate_5_credit = "OPEN"
            reasons.append(
                f"unified_survivor_link1_admissible_link4_open:e1={e1_surv},e2={e2_surv},l1={l1_surv},l4_pass={l4_pass},l4_excl={l4_excl}"
            )

    assert verdict in g["verdict_classes"], f"Emitted verdict {verdict!r} not in frozen verdict_classes"

    return {
        "verdict": verdict,
        "link3_full_pass_claimed": link3_claimed,
        "link4_day0_pass_claimed": link4_claimed,
        "gate_5_credit": gate_5_credit,
        "fabricated_proxy_spectrum_used": fab,
        "escape1_unified_survivors": e1_surv,
        "escape2_unified_survivors": e2_surv,
        "total_unified_survivors": total_unified,
        "link1_admissible_unified_survivors": l1_surv,
        "link4_day0_survives_unified_count": l4_pass,
        "link4_day0_excluded_unified_count": l4_excl,
        "grades": dict(grades),
        "reasons": reasons,
    }
