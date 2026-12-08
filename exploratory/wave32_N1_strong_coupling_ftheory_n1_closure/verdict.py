"""Task-0 frozen verdict reducer for Wave 32 Track W32-N1.

Pure deterministic reducer with strict governance, provenance, and
RFC-8259 finiteness guards. Do not modify after the Task-0 freeze commit.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

VERDICT_SURVIVOR = "SURVIVOR_N1_STRONG_FTHEORY_TOE_CANDIDATE"
VERDICT_OBSTRUCTION = "SCOPED_OBSTRUCTION_N1_STRONG_FTHEORY"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"

VALID_VERDICTS = (
    VERDICT_SURVIVOR,
    VERDICT_OBSTRUCTION,
    VERDICT_HOLD,
)

REQUIRED_PILLARS = (
    "pillar1_cy4_nhc_3gen_sm_audit",
    "pillar2_yukawa_dts_proton_stability",
    "pillar3_kahler_stab_species_stretched_cone",
    "pillar4_uplift_and_wave25_link1",
)

REQUIRED_CONCRETE_N1_CLASSES = (
    "WANG20_max_h11",
    "WANG20_intermediate_endpoints",
    "TW15_M_max",
    "LT22_E6_dP4",
    "Li26_E7_dP6",
    "WeaklyCurved_StretchedCone_Global_E6E7_Embedding",
    "CHLLT19_NonAnticanonical_LowH11_F11",
)

ALLOWED_ROW_STATUSES = (
    "SURVIVOR",
    "SCOPED_OBSTRUCTION",
    "HOLD_EXACT_OPEN_GAP",
)


def _unique_object_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key detected: {key}")
        out[key] = val
    return out


def _reject_nonstandard_constant(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token}")


def load_strict_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as fh:
        data = json.load(
            fh,
            object_pairs_hook=_unique_object_hook,
            parse_constant=_reject_nonstandard_constant,
        )
    if not isinstance(data, dict):
        raise ValueError("Top-level JSON document must be an object.")
    validate_strict_json_value(data)
    return data


def validate_strict_json_value(value: Any, path: str = "$") -> None:
    if isinstance(value, bool) or value is None or isinstance(value, (int, str)):
        return
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"Non-finite float at {path}: {value}")
        return
    if isinstance(value, list):
        for idx, item in enumerate(value):
            validate_strict_json_value(item, f"{path}[{idx}]")
        return
    if isinstance(value, dict):
        for key, item in value.items():
            if not isinstance(key, str):
                raise ValueError(f"Non-string JSON key at {path}: {key!r}")
            validate_strict_json_value(item, f"{path}.{key}")
        return
    raise TypeError(f"Unsupported JSON type at {path}: {type(value).__name__}")


def contains_banned_token(text: str) -> bool:
    """Reject the banned 3-letter platform acronym (case-insensitive)."""
    banned = "".join((chr(111), chr(114), chr(120)))
    return banned in text.lower()


def _require_bool(payload: dict[str, Any], key: str) -> bool:
    if key not in payload or not isinstance(payload[key], bool):
        raise ValueError(f"Missing or non-bool required field: {key}")
    return payload[key]


def _require_nonneg_int(payload: dict[str, Any], key: str) -> int:
    val = payload.get(key)
    if isinstance(val, bool) or not isinstance(val, int) or val < 0:
        raise ValueError(f"Missing or invalid non-negative int field: {key}")
    return val


def evaluate_verdict(summary: dict[str, Any]) -> dict[str, Any]:
    """Compute the frozen 3-way Track W32-N1 verdict from audited pillar evidence."""
    validate_strict_json_value(summary)

    # Hard governance invariants (tampering raises ValueError immediately).
    if _require_bool(summary, "fabricated_proxy_spectrum_used"):
        raise ValueError("Governance violation: fabricated_proxy_spectrum_used must be false.")
    if _require_bool(summary, "w26_1_dependency_used"):
        raise ValueError("Governance violation: refuted W26-1 dependency is forbidden.")
    if not _require_bool(summary, "quarantine_all_exit_1"):
        raise ValueError("Governance violation: quarantined commits must all return exit code 1.")
    if _require_nonneg_int(summary, "remote_cloud_spend_usd") != 0:
        raise ValueError("Governance violation: remote_cloud_spend_usd must be 0.")
    if _require_nonneg_int(summary, "tracked_cloud_runs") != 0:
        raise ValueError("Governance violation: tracked_cloud_runs must be 0.")
    if not _require_bool(summary, "wave25_link1_pins_verified"):
        raise ValueError("Governance violation: audited Wave 25 Link-1 pins must verify.")

    serialized = json.dumps(summary, allow_nan=False, sort_keys=True)
    if contains_banned_token(serialized):
        raise ValueError("Governance violation: banned platform token found in summary.")

    pillars = summary.get("pillars")
    if not isinstance(pillars, dict):
        raise ValueError("Missing pillars dictionary.")
    for pillar_name in REQUIRED_PILLARS:
        if pillar_name not in pillars or not isinstance(pillars[pillar_name], dict):
            raise ValueError(f"Missing required pillar payload: {pillar_name}")

    class_rows = summary.get("concrete_n1_class_verdicts")
    if not isinstance(class_rows, dict):
        raise ValueError("Missing concrete_n1_class_verdicts dictionary.")
    for cls_name in REQUIRED_CONCRETE_N1_CLASSES:
        if cls_name not in class_rows:
            raise ValueError(f"Missing required concrete N1 class verdict: {cls_name}")
        row_status = class_rows[cls_name]
        if row_status not in ALLOWED_ROW_STATUSES:
            raise ValueError(f"Invalid row status for {cls_name}: {row_status!r}")

    unified_survivors = _require_nonneg_int(summary, "unified_survivor_count")
    residual_open_corners = _require_nonneg_int(summary, "residual_open_corners_count")
    v1a_ok = _require_bool(summary, "v1a_crosscheck_passed")
    v1b_ok = _require_bool(summary, "v1b_lean_passed")
    v2_ok = _require_bool(summary, "v2_hygiene_figures_passed")
    lean_mutations_rejected = _require_nonneg_int(summary, "lean_mutations_rejected")
    link1_full_pass = _require_bool(summary, "link1_full_pass_granted")
    link3_claimed = _require_bool(summary, "link3_full_pass_claimed")
    link4_claimed = _require_bool(summary, "link4_day0_pass_claimed")
    gate_5_credit = summary.get("gate_5_credit")
    if not isinstance(gate_5_credit, str):
        raise ValueError("Missing string field gate_5_credit.")

    # Credit integrity: zero survivors forbids Link 3 / Link 4 / Gate 5 credit.
    if unified_survivors == 0:
        if link3_claimed or link4_claimed or gate_5_credit != "OPEN":
            raise ValueError(
                "Credit violation: Link 3/4 pass and Gate 5 closure require >= 1 unified survivor."
            )

    all_verification_passed = (
        v1a_ok and v1b_ok and v2_ok and lean_mutations_rejected >= 6
    )

    concrete_survivor_rows = [
        k for k in REQUIRED_CONCRETE_N1_CLASSES if class_rows[k] == "SURVIVOR"
    ]
    concrete_obstructed_rows = [
        k for k in REQUIRED_CONCRETE_N1_CLASSES if class_rows[k] == "SCOPED_OBSTRUCTION"
    ]
    concrete_hold_rows = [
        k for k in REQUIRED_CONCRETE_N1_CLASSES if class_rows[k] == "HOLD_EXACT_OPEN_GAP"
    ]

    reasons: list[str] = []

    if (
        unified_survivors >= 1
        and len(concrete_survivor_rows) >= 1
        and all_verification_passed
        and link1_full_pass
    ):
        verdict = VERDICT_SURVIVOR
        reasons.append(
            f"{unified_survivors} constructed unified N1 survivor(s) cleared all 4 pillars and Link 1."
        )
    elif (
        unified_survivors == 0
        and len(concrete_survivor_rows) == 0
        and len(concrete_hold_rows) == 0
        and len(concrete_obstructed_rows) == len(REQUIRED_CONCRETE_N1_CLASSES)
        and all_verification_passed
        and residual_open_corners >= 1
    ):
        verdict = VERDICT_OBSTRUCTION
        reasons.append(
            f"All {len(concrete_obstructed_rows)}/{len(REQUIRED_CONCRETE_N1_CLASSES)} audited concrete N1 classes are quantitatively obstructed across Pillars 1-4; {residual_open_corners} unconstructed residual open corner(s) explicitly preserved."
        )
    else:
        verdict = VERDICT_HOLD
        if not all_verification_passed:
            reasons.append("One or more verification gates (V1A/V1B/V2 or >=6 Lean mutations) did not pass.")
        if unified_survivors >= 1 and not link1_full_pass:
            reasons.append("Candidate survivor lacks full Link-1 certification.")
        if len(concrete_hold_rows) > 0:
            reasons.append(
                f"Concrete N1 class(es) remain unresolved HOLD_EXACT_OPEN_GAP: {', '.join(concrete_hold_rows)}."
            )
        if unified_survivors == 0 and residual_open_corners == 0:
            reasons.append("Residual open-corner ledger cannot be empty for a scoped obstruction verdict.")

    return {
        "verdict": verdict,
        "valid_verdict_enum": list(VALID_VERDICTS),
        "unified_survivor_count": unified_survivors,
        "concrete_n1_obstructed_count": len(concrete_obstructed_rows),
        "concrete_n1_hold_count": len(concrete_hold_rows),
        "concrete_n1_survivor_count": len(concrete_survivor_rows),
        "residual_open_corners_count": residual_open_corners,
        "all_verification_passed": all_verification_passed,
        "link1_full_pass_granted": link1_full_pass,
        "link3_full_pass_claimed": link3_claimed,
        "link4_day0_pass_claimed": link4_claimed,
        "gate_5_credit": gate_5_credit,
        "reasons": reasons,
    }
