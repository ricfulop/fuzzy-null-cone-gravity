"""Frozen verdict reducer for Wave 44 Track 3 (W44-SCATTER).

Committed at Task-0 before any production sweep and never modified afterwards.
Consumes results/verdict_inputs.json and design_gate.json to emit an exact,
deterministic, auditable verdict record.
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


def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant: {token!r}")


def load_strict_json(path: Path) -> Any:
    raw = path.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=_reject_constant)


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _is_true(mapping: dict[str, Any], key: str) -> bool:
    return mapping.get(key) is True


def _is_false(mapping: dict[str, Any], key: str) -> bool:
    return mapping.get(key) is False


def evaluate(inputs: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Deterministically reduce W44-SCATTER summary flags into the frozen verdict."""
    if gate is None:
        gate = load_strict_json(DESIGN_PATH)

    scope_in = inputs.get("scope_invariants") or {}
    deliv_in = inputs.get("deliverables") or {}
    s1_in = inputs.get("pillar_S1") or {}
    s2_in = inputs.get("pillar_S2") or {}

    scope_keys = list(gate["scope_invariants"])
    deliv_keys = list(gate["deliverables"])
    s1_req_keys = list(gate["pillar_S1"]["required_checks"])
    s2_req_keys = list(gate["pillar_S2"]["required_checks"])
    mech_names = list(gate["pillar_S2"]["mechanisms"])
    mech_criteria = list(gate["pillar_S2"]["per_mechanism_pass_criteria"])

    scope_status = {k: _is_true(scope_in, k) for k in scope_keys}
    deliv_status = {k: _is_true(deliv_in, k) for k in deliv_keys}
    s1_req_status = {k: s1_in.get(k) for k in s1_req_keys}
    s2_req_status = {k: s2_in.get(k) for k in s2_req_keys}

    scope_failed = [k for k, ok in scope_status.items() if not ok]
    deliv_failed = [k for k, ok in deliv_status.items() if not ok]
    s1_req_explicit_false = [k for k, v in s1_req_status.items() if v is False]
    s2_req_explicit_false = [k for k, v in s2_req_status.items() if v is False]
    s1_req_all_true = all(v is True for v in s1_req_status.values())
    s2_req_all_true = all(v is True for v in s2_req_status.values())

    # Pillar S1 classification
    s1_decouples = bool(s1_req_all_true and _is_true(s1_in, "S1_DECOUPLES"))
    s1_obstructed = bool(s1_req_all_true and _is_true(s1_in, "S1_IR_AMPLIFICATION_OBSTRUCTION"))
    s1_contradiction = bool(_is_true(s1_in, "S1_DECOUPLES") and _is_true(s1_in, "S1_IR_AMPLIFICATION_OBSTRUCTION"))

    # Pillar S2 per-mechanism evaluation
    mechanisms_raw = s2_in.get("mechanisms") or {}
    mech_pass: dict[str, bool] = {}
    mech_pole_free_pass: dict[str, bool] = {}
    for mname in mech_names:
        mrow = mechanisms_raw.get(mname) or {}
        ok_all = all(_is_true(mrow, c) for c in mech_criteria)
        mech_pass[mname] = bool(ok_all)
        mech_pole_free_pass[mname] = bool(ok_all and _is_true(mrow, "pole_free_continuum"))

    s2_completion_pass = bool(s2_req_all_true and any(mech_pass.values()))
    s2_pole_free_continuum_pass = bool(s2_req_all_true and any(mech_pole_free_pass.values()))
    s2_all_obstructed = bool(
        s2_req_all_true
        and not any(mech_pass.values())
        and _is_true(s2_in, "S2_ALL_MECHANISMS_OBSTRUCTED")
    )
    s2_contradiction = bool(any(mech_pass.values()) and _is_true(s2_in, "S2_ALL_MECHANISMS_OBSTRUCTED"))

    reasons: list[str] = []
    sub_verdict: str | None = None

    # Precedence 1: REFUTED
    if scope_failed or s1_req_explicit_false or s2_req_explicit_false or s1_contradiction or s2_contradiction:
        verdict = "REFUTED"
        if scope_failed:
            reasons.append(f"scope_invariants_failed:{','.join(scope_failed)}")
        if s1_req_explicit_false:
            reasons.append(f"s1_required_false:{','.join(s1_req_explicit_false)}")
        if s2_req_explicit_false:
            reasons.append(f"s2_required_false:{','.join(s2_req_explicit_false)}")
        if s1_contradiction:
            reasons.append("s1_contradictory_flags")
        if s2_contradiction:
            reasons.append("s2_contradictory_flags")
    # Precedence 2: HOLD_OPEN_GAP
    elif (
        deliv_failed
        or not s1_req_all_true
        or not s2_req_all_true
        or not (s1_decouples or s1_obstructed)
        or not (s2_completion_pass or s2_all_obstructed)
    ):
        verdict = "HOLD_OPEN_GAP"
        if deliv_failed:
            reasons.append(f"deliverables_failed:{','.join(deliv_failed)}")
        if not s1_req_all_true:
            reasons.append("s1_required_incomplete")
        if not s2_req_all_true:
            reasons.append("s2_required_incomplete")
        if not (s1_decouples or s1_obstructed):
            reasons.append("s1_inconclusive")
        if not (s2_completion_pass or s2_all_obstructed):
            reasons.append("s2_inconclusive")
    # Precedence 3: SCATTER_BREAKTHROUGH_W261R2_ADMISSIBLE
    elif s1_decouples and s2_completion_pass:
        verdict = "SCATTER_BREAKTHROUGH_W261R2_ADMISSIBLE"
        sub_verdict = (
            "FULL_S1_DECOUPLING_AND_S2_POLE_FREE_W261R2_ADMISSIBLE"
            if s2_pole_free_continuum_pass
            else "FULL_S1_DECOUPLING_AND_S2_HYBRID_W261R2_ADMISSIBLE"
        )
        reasons.append("both_S1_decoupling_and_S2_W261R2_completion_succeeded")
    # Precedence 4: PARTIAL_S1_OR_S2_ONLY
    elif s1_obstructed and s2_completion_pass:
        verdict = "PARTIAL_S1_OR_S2_ONLY"
        sub_verdict = (
            "S2_POLE_FREE_CONTINUUM_W261R2_ADMISSIBLE_WITH_S1_IR_OBSTRUCTION"
            if s2_pole_free_continuum_pass
            else "S2_HYBRID_W261R2_ADMISSIBLE_WITH_S1_IR_OBSTRUCTION"
        )
        reasons.append("S1_exact_IR_amplification_obstruction_and_S2_W261R2_admissible_completion")
    elif s1_decouples and s2_all_obstructed:
        verdict = "PARTIAL_S1_OR_S2_ONLY"
        sub_verdict = "S1_DECOUPLES_WITH_S2_OBSTRUCTION"
        reasons.append("S1_decoupling_succeeded_and_S2_obstructed")
    # Precedence 5: DOUBLE_OBSTRUCTION_EXACT_NOGO
    else:
        verdict = "DOUBLE_OBSTRUCTION_EXACT_NOGO"
        sub_verdict = "S1_IR_AMPLIFICATION_AND_S2_EXACT_OBSTRUCTION"
        reasons.append("both_S1_and_S2_hit_certified_obstructions")

    return {
        "schema_version": "w44_scatter_verdict_v1",
        "track_id": gate["track_id"],
        "verdict": verdict,
        "sub_verdict": sub_verdict,
        "reasons": reasons,
        "flags": {
            "S1_DECOUPLES": s1_decouples,
            "S1_IR_AMPLIFICATION_OBSTRUCTION": s1_obstructed,
            "S2_COMPLETION_PASS": s2_completion_pass,
            "S2_POLE_FREE_CONTINUUM_PASS": s2_pole_free_continuum_pass,
            "S2_ALL_MECHANISMS_OBSTRUCTED": s2_all_obstructed,
            "S2_FINITE_SPIN_CUTOFF_NOGO": _is_true(s2_in, "S2.finite_spin_cutoff_nogo_certified"),
        },
        "mechanism_pass": mech_pass,
        "mechanism_pole_free_pass": mech_pole_free_pass,
        "scope_invariants": scope_status,
        "deliverables": deliv_status,
        "honest_scope_policy": dict(gate["honest_scope_policy"]),
    }


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    in_path = Path(args[0]) if len(args) >= 1 else DEFAULT_INPUTS
    out_path = Path(args[1]) if len(args) >= 2 else DEFAULT_OUTPUT
    inputs = load_strict_json(in_path)
    result = evaluate(inputs)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(dump_strict_json(result), encoding="utf-8")
    print(f"W44-SCATTER verdict={result['verdict']} sub_verdict={result['sub_verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
