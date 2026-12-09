"""Frozen Task-0 verdict reducer for Wave 47 Track 2 (W47-XEIKONAL).

Committed at Task-0, before any live replay or adversarial probe, and never modified afterwards.
Reads results/verdict_inputs.json and design_gate.json and emits exactly one of
VERIFIED_PASS, AMENDED or REFUTED.

Binary rules (design_gate.json, verdict_rules):
  0. No verdict unless every scope invariant S.* is True (IncompleteAuditError).
  1. REFUTED if any refute trigger R.* is True.
  2. AMENDED if no R.* is True and any amend trigger A.* is True.
  3. VERIFIED_PASS if every R.* and A.* is False.
Notes N.* are recorded and never change the verdict.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
DESIGN_PATH = LANE / "design_gate.json"
DEFAULT_INPUTS = LANE / "results" / "verdict_inputs.json"
DEFAULT_OUTPUT = LANE / "results" / "verdict.json"

INPUT_SCHEMA = "w47_xeikonal_verdict_inputs_v1"
OUTPUT_SCHEMA = "w47_xeikonal_verdict_v1"
OUTCOMES = ("VERIFIED_PASS", "AMENDED", "REFUTED")
SECTIONS = ("scope_invariants", "refute_triggers", "amend_triggers", "notes")


class IncompleteAuditError(ValueError):
    """Raised when the inputs do not satisfy the frozen input contract."""


def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant: {token!r}")


def load_strict_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _gate_keys(gate: dict[str, Any]) -> dict[str, list[str]]:
    return {
        "scope_invariants": sorted(gate["scope_invariants"]),
        "refute_triggers": sorted(gate["triggers"]["refute"]),
        "amend_triggers": sorted(gate["triggers"]["amend"]),
        "notes": sorted(gate["triggers"]["notes"]),
    }


def validate_inputs(inputs: Any, gate: dict[str, Any]) -> None:
    """Raise IncompleteAuditError unless inputs match the frozen contract exactly."""
    if type(inputs) is not dict:
        raise IncompleteAuditError("inputs_not_object")
    expected_top = {"schema_version", "audited_final_commit", *SECTIONS}
    extra_top = sorted(set(inputs) - expected_top)
    missing_top = sorted(expected_top - set(inputs))
    if extra_top or missing_top:
        raise IncompleteAuditError(f"top_level_keys:missing={missing_top}:extra={extra_top}")
    if inputs["schema_version"] != INPUT_SCHEMA:
        raise IncompleteAuditError("schema_version_mismatch")
    if inputs["audited_final_commit"] != gate["audited"]["final_commit"]:
        raise IncompleteAuditError("audited_commit_mismatch")
    keys = _gate_keys(gate)
    for section in SECTIONS:
        block = inputs[section]
        if type(block) is not dict:
            raise IncompleteAuditError(f"{section}_not_object")
        want = set(keys[section])
        got = set(block)
        if got != want:
            raise IncompleteAuditError(
                f"{section}_keys:missing={sorted(want - got)}:extra={sorted(got - want)}"
            )
        bad = sorted(k for k, v in block.items() if type(v) is not bool)
        if bad:
            raise IncompleteAuditError(f"{section}_non_boolean:{','.join(bad)}")
    failed_scope = sorted(k for k, v in inputs["scope_invariants"].items() if v is not True)
    if failed_scope:
        raise IncompleteAuditError(f"scope_invariants_failed:{','.join(failed_scope)}")


def evaluate(inputs: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Reduce validated audit flags to VERIFIED_PASS, AMENDED or REFUTED."""
    if gate is None:
        gate = load_strict_json(DESIGN_PATH)
    if tuple(gate["verdict_rules"]["outcomes"]) != OUTCOMES:
        raise IncompleteAuditError("gate_outcomes_changed")
    validate_inputs(inputs, gate)

    refuted = sorted(k for k, v in inputs["refute_triggers"].items() if v)
    amended = sorted(k for k, v in inputs["amend_triggers"].items() if v)
    notes = sorted(k for k, v in inputs["notes"].items() if v)

    if refuted:
        verdict, rule = "REFUTED", "1:any_refute_trigger"
    elif amended:
        verdict, rule = "AMENDED", "2:any_amend_trigger_without_refute"
    else:
        verdict, rule = "VERIFIED_PASS", "3:no_refute_no_amend"

    return {
        "schema_version": OUTPUT_SCHEMA,
        "track_id": gate["track_id"],
        "audited_track_id": gate["audited"]["track_id"],
        "audited_final_commit": gate["audited"]["final_commit"],
        "audited_lane": gate["audited"]["lane_relpath"],
        "verdict": verdict,
        "rule_applied": rule,
        "refute_triggers_fired": refuted,
        "amend_triggers_fired": amended,
        "notes_raised": notes,
        "scope_invariants": dict(sorted(inputs["scope_invariants"].items())),
        "honest_scope_policy": dict(gate["honest_scope_policy"]),
    }


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    in_path = Path(args[0]) if len(args) >= 1 else DEFAULT_INPUTS
    out_path = Path(args[1]) if len(args) >= 2 else DEFAULT_OUTPUT
    result = evaluate(load_strict_json(in_path))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(dump_strict_json(result), encoding="utf-8")
    print(f"W47-XEIKONAL verdict={result['verdict']} rule={result['rule_applied']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
