"""Frozen grade-driven 5-class verdict reducer and strict RFC-8259 JSON utilities for Wave 25 Lane B1c."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

VALID_VERDICTS = (
    "B1C-HIGH-L-CASE1-ALL-EVEN-HKTY-PASS",
    "B1C-HIGH-L-CASE1-EVEN-M-HKTY-PASS",
    "B1C-HIGH-L-CASE1-GEOM-ONLY",
    "B1C-OBSTRUCTED-SCOPED",
    "B1C-INCOMPLETE",
)

REQUIRED_STAGE_KEYS = (
    "P0_census",
    "P1_high_L_exchange_exhaustion",
    "P2_high_L_moritz_trilayer_screen",
    "P3_exact_hkty_gv_and_multishell_racetrack",
    "P4_lean_formalization",
    "P5_reproducibility_and_handoff",
)

VALID_STAGE_GRADES = ("PASS", "FAIL", "OPEN")


def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key rejected: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(val: str) -> None:
    raise ValueError(f"Non-RFC-8259 numeric constant rejected: {val!r}")


def _strict_parse_float(text: str) -> float:
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Float overflow to non-finite rejected: {text!r}")
    if val == 0.0:
        sig = text.split("e")[0].split("E")[0]
        if any(ch in "123456789" for ch in sig):
            raise ValueError(f"Nonzero JSON literal underflow to binary64 zero rejected: {text!r}")
    return val


def loads_strict_json(raw: str | bytes) -> Any:
    text = raw.decode("utf-8") if isinstance(raw, bytes) else raw
    return json.loads(
        text,
        parse_constant=_reject_nonfinite_constant,
        parse_float=_strict_parse_float,
        object_pairs_hook=_no_dup_pairs,
    )


def load_strict_json(path: Path) -> Any:
    return loads_strict_json(path.read_bytes())


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _require_bool(mapping: dict[str, Any], key: str) -> bool:
    if key not in mapping:
        raise ValueError(f"Missing required boolean key: {key!r}")
    val = mapping[key]
    if type(val) is not bool:
        raise ValueError(f"Key {key!r} must be strict native bool, got {type(val).__name__}")
    return val


def _require_nonneg_int(mapping: dict[str, Any], key: str) -> int:
    if key not in mapping:
        raise ValueError(f"Missing required integer key: {key!r}")
    val = mapping[key]
    if type(val) is not int or val < 0:
        raise ValueError(f"Key {key!r} must be non-negative int, got {val!r}")
    return val


def reduce_verdict(stage_grades: dict[str, str], metrics: dict[str, Any]) -> dict[str, Any]:
    """Deterministically reduce frozen stage grades and summary metrics into one of 5 verdicts.

    Every missing key, non-strict type, or OPEN critical stage fails closed to B1C-INCOMPLETE.
    """
    if not isinstance(stage_grades, dict) or not isinstance(metrics, dict):
        raise ValueError("stage_grades and metrics must be dicts")

    for sk in REQUIRED_STAGE_KEYS:
        if sk not in stage_grades:
            return {
                "verdict": "B1C-INCOMPLETE",
                "reason": f"Missing required stage grade: {sk}",
                "stage_grades": dict(stage_grades),
            }
        g = stage_grades[sk]
        if g not in VALID_STAGE_GRADES:
            raise ValueError(f"Invalid grade {g!r} for stage {sk!r}")

    # Any infrastructure/reproducibility/Lean/census OPEN or FAIL fails closed to B1C-INCOMPLETE
    for mandatory in ("P0_census", "P4_lean_formalization", "P5_reproducibility_and_handoff"):
        if stage_grades[mandatory] != "PASS":
            return {
                "verdict": "B1C-INCOMPLETE",
                "reason": f"Mandatory stage {mandatory} is {stage_grades[mandatory]}",
                "stage_grades": dict(stage_grades),
            }

    for physics_stage in (
        "P1_high_L_exchange_exhaustion",
        "P2_high_L_moritz_trilayer_screen",
        "P3_exact_hkty_gv_and_multishell_racetrack",
    ):
        if stage_grades[physics_stage] == "OPEN":
            return {
                "verdict": "B1C-INCOMPLETE",
                "reason": f"Physics stage {physics_stage} is OPEN",
                "stage_grades": dict(stage_grades),
            }

    case1_geom_count = _require_nonneg_int(metrics, "certified_high_L_case1_p2_polytopes")
    even_m_hkty_count = _require_nonneg_int(metrics, "lp_complete_multishell_even_m_hkty_finalists")
    all_even_hkty_count = _require_nonneg_int(metrics, "lp_complete_multishell_all_even_hkty_finalists")
    hkty_zero_errors = _require_bool(metrics, "hkty_zero_integrability_and_integrality_errors")
    link4_all_open = _require_bool(metrics, "link4_all_5_slots_open")

    if not link4_all_open:
        return {
            "verdict": "B1C-INCOMPLETE",
            "reason": "Link 4 scope guard violated (all 5 slots must stay OPEN)",
            "stage_grades": dict(stage_grades),
        }

    if (
        stage_grades["P2_high_L_moritz_trilayer_screen"] == "PASS"
        and stage_grades["P3_exact_hkty_gv_and_multishell_racetrack"] == "PASS"
        and case1_geom_count >= 1
        and hkty_zero_errors
        and all_even_hkty_count >= 1
    ):
        return {
            "verdict": "B1C-HIGH-L-CASE1-ALL-EVEN-HKTY-PASS",
            "reason": (
                f"Certified {case1_geom_count} high-L Case I torsion-free polytope(s) with "
                f"{all_even_hkty_count} strictly all-even (2Z)^4 x (2Z)^4 and {even_m_hkty_count} even-M "
                f"LP-complete multi-shell Li_2 exact-HKTY small-|W_0| champions (0 HKTY errors)."
            ),
            "stage_grades": dict(stage_grades),
        }

    if (
        stage_grades["P2_high_L_moritz_trilayer_screen"] == "PASS"
        and stage_grades["P3_exact_hkty_gv_and_multishell_racetrack"] == "PASS"
        and case1_geom_count >= 1
        and hkty_zero_errors
        and even_m_hkty_count >= 1
    ):
        return {
            "verdict": "B1C-HIGH-L-CASE1-EVEN-M-HKTY-PASS",
            "reason": (
                f"Certified {case1_geom_count} high-L Case I torsion-free polytope(s) with "
                f"{even_m_hkty_count} even-M LP-complete multi-shell Li_2 exact-HKTY champions "
                f"(0 all-even finalists, 0 HKTY errors)."
            ),
            "stage_grades": dict(stage_grades),
        }

    if stage_grades["P2_high_L_moritz_trilayer_screen"] == "PASS" and case1_geom_count >= 1:
        return {
            "verdict": "B1C-HIGH-L-CASE1-GEOM-ONLY",
            "reason": (
                f"Certified {case1_geom_count} high-L Case I torsion-free polytope(s), "
                f"but exact HKTY multi-shell racetrack stage did not yield a passing finalist."
            ),
            "stage_grades": dict(stage_grades),
        }

    if stage_grades["P2_high_L_moritz_trilayer_screen"] == "FAIL" and case1_geom_count == 0:
        return {
            "verdict": "B1C-OBSTRUCTED-SCOPED",
            "reason": "Zero high-L torsion-free Case I survivors in the scoped h11 >= 81, h21 in {2,3,4} catalog.",
            "stage_grades": dict(stage_grades),
        }

    return {
        "verdict": "B1C-INCOMPLETE",
        "reason": "Inconsistent stage grades and metrics; fail-closed to B1C-INCOMPLETE.",
        "stage_grades": dict(stage_grades),
    }
