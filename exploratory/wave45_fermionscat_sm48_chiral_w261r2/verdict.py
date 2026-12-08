"""Frozen Task-0 verdict reducer for Wave 45 Track 3 (W45-FERMIONSCAT).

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


def evaluate(inputs: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Deterministically reduce W45-FERMIONSCAT summary flags into the frozen verdict."""
    if gate is None:
        gate = load_strict_json(DESIGN_PATH)

    scope_in = inputs.get("scope_invariants") or {}
    deliv_in = inputs.get("deliverables") or {}
    p1_in = inputs.get("pillar_P1") or {}
    p2_in = inputs.get("pillar_P2") or {}
    p3_in = inputs.get("pillar_P3") or {}

    scope_keys = list(gate["scope_invariants"])
    deliv_keys = list(gate["deliverables"])
    p1_req_keys = list(gate["pillar_P1_chiral_5channel_smatrix"]["required_checks"])
    p2_req_keys = list(gate["pillar_P2_species_scale_unitarity"]["required_checks"])
    p3_req_keys = list(gate["pillar_P3_live_w261r2_taylor_and_boundaries"]["required_checks"])
    mech_names = list(gate["pillar_P1_chiral_5channel_smatrix"]["mechanisms"])
    mech_criteria = list(gate["pillar_P1_chiral_5channel_smatrix"]["per_mechanism_pass_criteria"])

    scope_status = {k: _is_true(scope_in, k) for k in scope_keys}
    deliv_status = {k: _is_true(deliv_in, k) for k in deliv_keys}
    p1_req_status = {k: p1_in.get(k) for k in p1_req_keys}
    p2_req_status = {k: p2_in.get(k) for k in p2_req_keys}
    p3_req_status = {k: p3_in.get(k) for k in p3_req_keys}

    scope_failed = [k for k, ok in scope_status.items() if not ok]
    deliv_failed = [k for k, ok in deliv_status.items() if not ok]
    p1_req_false = [k for k, v in p1_req_status.items() if v is False]
    p2_req_false = [k for k, v in p2_req_status.items() if v is False]
    p3_req_false = [k for k, v in p3_req_status.items() if v is False]

    p1_req_all = all(v is True for v in p1_req_status.values())
    p2_req_all = all(v is True for v in p2_req_status.values())
    p3_req_all = all(v is True for v in p3_req_status.values())

    mechanisms_raw = p1_in.get("mechanisms") or {}
    mech_full_pass: dict[str, bool] = {}
    mech_pole_free_pass: dict[str, bool] = {}
    mech_partial_pass: dict[str, bool] = {}
    for mname in mech_names:
        mrow = mechanisms_raw.get(mname) or {}
        ok_all = all(_is_true(mrow, c) for c in mech_criteria)
        ok_partial = bool(
            _is_true(mrow, "crossing_exact")
            and _is_true(mrow, "einstein_residue_unit")
            and _is_true(mrow, "linear_positivity_J30_and_59_2")
            and _is_true(mrow, "nonlinear_unitarity_J30_and_59_2")
        )
        mech_full_pass[mname] = bool(ok_all)
        mech_pole_free_pass[mname] = bool(ok_all and _is_true(mrow, "pole_free_continuum"))
        mech_partial_pass[mname] = bool(ok_partial)

    any_full_pass = any(mech_full_pass.values())
    any_pole_free_pass = any(mech_pole_free_pass.values())
    any_partial_pass = any(mech_partial_pass.values())
    p1_all_obstructed = _is_true(p1_in, "P1_ALL_OBSTRUCTED")

    p2_pass = _is_true(p2_in, "P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS")
    p2_tight = _is_true(p2_in, "P2_SPECIES_TIGHT_BELOW_1E17")
    p2_obstructed = _is_true(p2_in, "P2_SPECIES_OBSTRUCTED_BELOW_SMG")
    p2_true_count = int(p2_pass) + int(p2_tight) + int(p2_obstructed)

    p1_contradiction = bool((any_full_pass or any_partial_pass) and p1_all_obstructed)
    p2_contradiction = p2_true_count > 1

    reasons: list[str] = []
    sub_verdict: str | None = None

    # Precedence 1: REFUTED
    if (
        scope_failed
        or p1_req_false
        or p2_req_false
        or p3_req_false
        or p1_contradiction
        or p2_contradiction
    ):
        verdict = "REFUTED"
        if scope_failed:
            reasons.append(f"scope_invariants_failed:{','.join(scope_failed)}")
        if p1_req_false:
            reasons.append(f"p1_required_false:{','.join(p1_req_false)}")
        if p2_req_false:
            reasons.append(f"p2_required_false:{','.join(p2_req_false)}")
        if p3_req_false:
            reasons.append(f"p3_required_false:{','.join(p3_req_false)}")
        if p1_contradiction:
            reasons.append("p1_contradictory_flags")
        if p2_contradiction:
            reasons.append("p2_contradictory_flags")
    # Precedence 2: HOLD_OPEN_GAP
    elif (
        deliv_failed
        or not (p1_req_all and p2_req_all and p3_req_all)
        or p2_true_count == 0
        or (not any_full_pass and not any_partial_pass and not p1_all_obstructed)
    ):
        verdict = "HOLD_OPEN_GAP"
        if deliv_failed:
            reasons.append(f"deliverables_failed:{','.join(deliv_failed)}")
        if not p1_req_all:
            reasons.append("p1_required_incomplete")
        if not p2_req_all:
            reasons.append("p2_required_incomplete")
        if not p3_req_all:
            reasons.append("p3_required_incomplete")
        if p2_true_count == 0:
            reasons.append("p2_inconclusive")
        if not any_full_pass and not any_partial_pass and not p1_all_obstructed:
            reasons.append("p1_inconclusive")
    # Precedence 3: SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE
    elif any_full_pass and p2_pass:
        verdict = "SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE"
        sub_verdict = (
            "POLE_FREE_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING"
            if any_pole_free_pass
            else "HYBRID_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING"
        )
        reasons.append("full_5channel_sm48_unitary_and_w261r2_admissible_below_certified_species_ceiling")
    # Precedence 5 (checked before partial if fundamentally obstructed at SMG scale):
    elif p1_all_obstructed or p2_obstructed:
        verdict = "OBSTRUCTED_SM48_FERMION_NOGO"
        sub_verdict = (
            "SPECIES_UNITARITY_OBSTRUCTION_BELOW_LAMBDA_SMG"
            if p2_obstructed
            else "ALL_5CHANNEL_SM48_MECHANISMS_OBSTRUCTED"
        )
        reasons.append("sm48_fermion_scattering_obstructed_even_at_smg_scale")
    # Precedence 4: PARTIAL_FERMION_SCATTER_OR_SPECIES_BOUNDED
    else:
        verdict = "PARTIAL_FERMION_SCATTER_OR_SPECIES_BOUNDED"
        if any_full_pass and p2_tight:
            sub_verdict = "W261R2_ADMISSIBLE_AT_SMG_BUT_SPECIES_CEILING_LE_1E17_GEV"
            reasons.append("passes_at_smg_scale_but_species_ceiling_bounds_cutoff_at_or_below_1e17_gev")
        else:
            sub_verdict = "PARTIAL_5CHANNEL_SCATTER_ONLY"
            reasons.append("partial_5channel_unitarity_without_full_9_of_9_w261r2_pass")

    return {
        "schema_version": "w45_fermionscat_verdict_v1",
        "track_id": gate["track_id"],
        "verdict": verdict,
        "sub_verdict": sub_verdict,
        "reasons": reasons,
        "flags": {
            "P1_ANY_FULL_PASS": any_full_pass,
            "P1_POLE_FREE_PASS": any_pole_free_pass,
            "P1_ANY_PARTIAL_PASS": any_partial_pass,
            "P1_ALL_OBSTRUCTED": p1_all_obstructed,
            "P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS": p2_pass,
            "P2_SPECIES_TIGHT_BELOW_1E17": p2_tight,
            "P2_SPECIES_OBSTRUCTED_BELOW_SMG": p2_obstructed,
            "P3_ALL_REQUIRED_PASS": p3_req_all,
        },
        "mechanism_full_pass": mech_full_pass,
        "mechanism_pole_free_pass": mech_pole_free_pass,
        "mechanism_partial_pass": mech_partial_pass,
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
    print(f"W45-FERMIONSCAT verdict={result['verdict']} sub_verdict={result['sub_verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
