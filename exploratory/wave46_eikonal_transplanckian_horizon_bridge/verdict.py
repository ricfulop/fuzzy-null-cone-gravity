"""Frozen Task-0 verdict reducer for Wave 46 Track 3 (W46-EIKONAL-BRIDGE).

Committed at Task-0 before any production sweep and never modified afterwards.
Consumes results/verdict_inputs.json and design_gate.json to emit an exact,
deterministic, auditable verdict record in results/verdict.json.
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


def _is_bool(val: Any) -> bool:
    return isinstance(val, bool)


def evaluate(inputs: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Deterministically reduce W46-EIKONAL-BRIDGE summary flags into the frozen verdict."""
    if gate is None:
        gate = load_strict_json(DESIGN_PATH)

    if not isinstance(inputs, dict):
        raise ValueError("verdict inputs must be a JSON object")

    scope_in = inputs.get("scope_invariants") or {}
    deliv_in = inputs.get("deliverables") or {}
    e1_in = inputs.get("pillar_E1") or {}
    e2_in = inputs.get("pillar_E2") or {}
    e3_in = inputs.get("pillar_E3") or {}

    scope_keys = list(gate["scope_invariants"])
    deliv_keys = list(gate["deliverables"])
    e1_req_keys = list(gate["pillar_E1_acv_eikonal_resummation"]["required_checks"])
    e1_out_keys = list(gate["pillar_E1_acv_eikonal_resummation"]["outcome_flags"])
    e2_req_keys = list(gate["pillar_E2_tidal_horizon_crossover"]["required_checks"])
    e2_out_keys = list(gate["pillar_E2_tidal_horizon_crossover"]["outcome_flags"])
    e3_req_keys = list(gate["pillar_E3_principal3d_horizon_bridge"]["required_checks"])
    e3_out_keys = list(gate["pillar_E3_principal3d_horizon_bridge"]["outcome_flags"])

    scope_status = {k: _is_true(scope_in, k) for k in scope_keys}
    deliv_status = {k: _is_true(deliv_in, k) for k in deliv_keys}
    e1_req_status = {k: e1_in.get(k) for k in e1_req_keys}
    e2_req_status = {k: e2_in.get(k) for k in e2_req_keys}
    e3_req_status = {k: e3_in.get(k) for k in e3_req_keys}

    e1_out_status = {k: e1_in.get(k) for k in e1_out_keys}
    e2_out_status = {k: e2_in.get(k) for k in e2_out_keys}
    e3_out_status = {k: e3_in.get(k) for k in e3_out_keys}

    scope_failed = [k for k, ok in scope_status.items() if not ok]
    deliv_failed = [k for k, ok in deliv_status.items() if not ok]
    e1_req_false = [k for k, v in e1_req_status.items() if v is False]
    e2_req_false = [k for k, v in e2_req_status.items() if v is False]
    e3_req_false = [k for k, v in e3_req_status.items() if v is False]

    e1_req_all = all(v is True for v in e1_req_status.values())
    e2_req_all = all(v is True for v in e2_req_status.values())
    e3_req_all = all(v is True for v in e3_req_status.values())

    e1_out_complete = all(_is_bool(v) for v in e1_out_status.values())
    e2_out_complete = all(_is_bool(v) for v in e2_out_status.values())
    e3_out_complete = all(_is_bool(v) for v in e3_out_status.values())

    unit_ge_rs = e1_out_status.get("E1_UNITARITY_EXTERIOR_GE_RS")
    caus_ge_rs = e1_out_status.get("E1_CAUSALITY_EXTERIOR_GE_RS")
    unit_ge_2rs = e1_out_status.get("E1_UNITARITY_OUTER_GE_2RS")
    caus_ge_2rs = e1_out_status.get("E1_CAUSALITY_OUTER_GE_2RS")
    e2_pass = e2_out_status.get("E2_CROSSOVER_PASS")
    e3_pass = e3_out_status.get("E3_BRIDGE_COMPATIBLE")

    # Logical monotonicity check: exterior b >= R_s is a superset of outer b >= 2 R_s
    e1_contradiction = bool(
        (unit_ge_rs is True and unit_ge_2rs is False)
        or (caus_ge_rs is True and caus_ge_2rs is False)
    )

    reasons: list[str] = []
    sub_verdict: str | None = None

    # Precedence 1: REFUTED
    if (
        scope_failed
        or e1_req_false
        or e2_req_false
        or e3_req_false
        or e1_contradiction
    ):
        verdict = "REFUTED"
        if scope_failed:
            reasons.append(f"scope_invariants_failed:{','.join(scope_failed)}")
        if e1_req_false:
            reasons.append(f"e1_required_false:{','.join(e1_req_false)}")
        if e2_req_false:
            reasons.append(f"e2_required_false:{','.join(e2_req_false)}")
        if e3_req_false:
            reasons.append(f"e3_required_false:{','.join(e3_req_false)}")
        if e1_contradiction:
            reasons.append("e1_domain_monotonicity_contradiction")
    # Precedence 2: HOLD_OPEN_GAP
    elif (
        deliv_failed
        or not (e1_req_all and e2_req_all and e3_req_all)
        or not (e1_out_complete and e2_out_complete and e3_out_complete)
    ):
        verdict = "HOLD_OPEN_GAP"
        if deliv_failed:
            reasons.append(f"deliverables_failed:{','.join(deliv_failed)}")
        if not e1_req_all:
            reasons.append("e1_required_incomplete")
        if not e2_req_all:
            reasons.append("e2_required_incomplete")
        if not e3_req_all:
            reasons.append("e3_required_incomplete")
        if not (e1_out_complete and e2_out_complete and e3_out_complete):
            reasons.append("outcome_flags_incomplete")
    # Precedence 3: OBSTRUCTED_EIKONAL_CAUSALITY_OR_UNITARITY_FAIL
    elif (unit_ge_2rs is False) or (caus_ge_2rs is False):
        verdict = "OBSTRUCTED_EIKONAL_CAUSALITY_OR_UNITARITY_FAIL"
        if unit_ge_2rs is False and caus_ge_2rs is False:
            sub_verdict = "EXTERIOR_UNITARITY_AND_CEMZ_CAUSALITY_FAIL"
        elif unit_ge_2rs is False:
            sub_verdict = "EXTERIOR_EIKONAL_UNITARITY_FAIL"
        else:
            sub_verdict = "EXTERIOR_CEMZ_CAUSALITY_TIME_ADVANCE_FAIL"
        reasons.append("fundamental_eikonal_unitarity_or_causality_obstruction_outside_horizon")
    # Precedence 4: EIKONAL_UNITARY_BRIDGE_VERIFIED
    elif (
        unit_ge_rs is True
        and caus_ge_rs is True
        and e2_pass is True
        and e3_pass is True
    ):
        verdict = "EIKONAL_UNITARY_BRIDGE_VERIFIED"
        sub_verdict = "SM48_ACV_EIKONAL_UNITARY_CAUSAL_EXTERIOR_AND_PRINCIPAL3D_BRIDGE_COMPATIBLE"
        reasons.append("all_three_pillars_e1_e2_e3_verified_outside_classical_collapse_boundary")
    # Precedence 5: PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY
    else:
        verdict = "PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY"
        if not (unit_ge_rs is True and caus_ge_rs is True):
            sub_verdict = "UNITARY_CAUSAL_OUTER_GE_2RS_ONLY_NEAR_HORIZON_COLLAR_FAIL"
            reasons.append("eikonal_passes_for_b_ge_2Rs_only")
        elif e3_pass is False:
            sub_verdict = "EXTERIOR_EIKONAL_PASS_BUT_PRINCIPAL3D_BRIDGE_MISMATCH"
            reasons.append("exterior_eikonal_passes_without_principal3d_bridge_compatibility")
        else:
            sub_verdict = "EXTERIOR_EIKONAL_PASS_BUT_E2_CROSSOVER_INCOMPLETE"
            reasons.append("exterior_eikonal_passes_without_e2_crossover_closure")

    return {
        "schema_version": "w46_eikonal_bridge_verdict_v1",
        "track_id": gate["track_id"],
        "verdict": verdict,
        "sub_verdict": sub_verdict,
        "reasons": reasons,
        "flags": {
            "E1_ALL_REQUIRED_PASS": e1_req_all,
            "E2_ALL_REQUIRED_PASS": e2_req_all,
            "E3_ALL_REQUIRED_PASS": e3_req_all,
            "E1_UNITARITY_EXTERIOR_GE_RS": unit_ge_rs is True,
            "E1_CAUSALITY_EXTERIOR_GE_RS": caus_ge_rs is True,
            "E1_UNITARITY_OUTER_GE_2RS": unit_ge_2rs is True,
            "E1_CAUSALITY_OUTER_GE_2RS": caus_ge_2rs is True,
            "E2_CROSSOVER_PASS": e2_pass is True,
            "E3_BRIDGE_COMPATIBLE": e3_pass is True,
        },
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
    print(f"W46-EIKONAL-BRIDGE verdict={result['verdict']} sub_verdict={result['sub_verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
