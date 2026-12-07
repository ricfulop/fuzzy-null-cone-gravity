"""Frozen Task-0 deterministic verdict engine for Wave 40 Track W40-D2.

Pre-registered before any physics computation. Do not modify after Task-0 freeze.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

DESIGN_GATE_PATH = Path(__file__).resolve().parent / "design_gate.json"

ALLOWED_VERDICTS = (
    "CONSTRUCTIVE_DOOR_D2_BREACH",
    "SCOPED_OBSTRUCTION_DOOR_D2_CLOSED",
    "HOLD_EXACT_OPEN_GAP",
)

SCHEME_CRITERIA_KEYS = (
    "clears_lorentzian_unitarity",
    "clears_microcausality_and_interferometry",
    "clears_curved_bg_and_stability",
    "clears_dispersion_positivity_and_vertices",
    "clears_sm48_subplanckian_uv_completion",
    "clears_cc_catastrophe",
)

BRANCH_A_SCHEMES = (
    "A1_anselmi_fakeon",
    "A2_donoghue_menezes_merlin",
    "A3_buoninfante_hidden_partner",
    "A4_kuntz_pt_qg",
    "A5_kumar_marto_dual_iho",
)

BRANCH_B_SCHEMES = (
    "B1_lorentzian_nlo_asqg_sm48",
)


def load_design_gate() -> dict[str, Any]:
    with DESIGN_GATE_PATH.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def _require_bool(mapping: dict[str, Any], key: str, ctx: str) -> bool:
    if key not in mapping or not isinstance(mapping[key], bool):
        raise ValueError(f"Missing or non-boolean field '{key}' in {ctx}")
    return mapping[key]


def check_governance_and_integrity(evidence: dict[str, Any], gate: dict[str, Any]) -> list[str]:
    """Fail-closed audit of provenance, governance, and verification floors."""
    failures: list[str] = []
    gov = evidence.get("governance")
    if not isinstance(gov, dict):
        return ["missing_governance_block"]

    inv = gate["governance_invariants"]
    if gov.get("baseline_commit") != gate["baseline_commit"]:
        failures.append("baseline_commit_mismatch")
    if gov.get("quarantined_non_ancestors_verified") is not True:
        failures.append("quarantine_check_not_verified")
    if gov.get("link1_global_verdict") != inv["link1_global_verdict"]:
        failures.append("link1_global_verdict_violation")
    if gov.get("link1_full_pass") is not False:
        failures.append("link1_full_pass_must_be_false")
    if gov.get("link3_full_pass") is not False:
        failures.append("link3_full_pass_must_be_false")
    if gov.get("link4_day0_pass") is not False:
        failures.append("link4_day0_pass_must_be_false")
    if gov.get("gate5_credit") != inv["gate5_credit"]:
        failures.append("gate5_credit_must_be_OPEN")
    if gov.get("fabricated_proxy_spectrum_used") is not False:
        failures.append("fabricated_proxy_spectrum_forbidden")
    if gov.get("paper1_paper2_regulators_kept_distinct") is not True:
        failures.append("paper1_paper2_regulators_equated")
    if gov.get("refuted_w26_1_excluded") is not True:
        failures.append("refuted_w26_1_not_excluded")
    if gov.get("remote_cloud_spend_usd") != 0:
        failures.append("remote_cloud_spend_nonzero")
    if gov.get("tracked_cloud_runs") != 0:
        failures.append("tracked_cloud_runs_nonzero")

    ver = evidence.get("verification")
    if not isinstance(ver, dict):
        failures.append("missing_verification_block")
        return failures

    floors = gate["verification_floors"]
    if ver.get("wave25_pinned_files_verified") != floors["pinned_wave25_files_required"]:
        failures.append("wave25_pinned_files_incomplete")
    if ver.get("crosscheck_passed") is not True:
        failures.append("crosscheck_failed")
    if not isinstance(ver.get("crosscheck_count"), int) or ver["crosscheck_count"] < floors["min_crosscheck_checks"]:
        failures.append("crosscheck_count_below_floor")
    if ver.get("lean_passed") is not True:
        failures.append("lean_certificate_failed")
    if not isinstance(ver.get("lean_theorem_count"), int) or ver["lean_theorem_count"] < floors["min_lean_theorems"]:
        failures.append("lean_theorem_count_below_floor")
    killed = ver.get("lean_mutations_killed")
    total = ver.get("lean_mutations_total")
    if (
        not isinstance(killed, int)
        or not isinstance(total, int)
        or killed < floors["min_lean_mutations_killed"]
        or killed != total
    ):
        failures.append("lean_mutation_floor_failed")

    return failures


def _evaluate_scheme(name: str, record: dict[str, Any]) -> dict[str, Any]:
    if not isinstance(record, dict):
        raise ValueError(f"Scheme '{name}' record must be a dict")
    criteria = {k: _require_bool(record, k, f"scheme:{name}") for k in SCHEME_CRITERIA_KEYS}
    clears_all_6 = all(criteria.values())
    clears_non_cc_5 = all(v for k, v in criteria.items() if k != "clears_cc_catastrophe")
    param_space_obstruction = _require_bool(
        record, "has_verified_param_space_non_cc_obstruction", f"scheme:{name}"
    )
    open_gap = _require_bool(
        record, "has_rigorous_nonperturbative_open_gap", f"scheme:{name}"
    )
    if clears_all_6 and param_space_obstruction:
        raise ValueError(
            f"Inconsistent record for '{name}': cannot simultaneously clear all 6 criteria and have a parameter-space obstruction"
        )
    if param_space_obstruction and open_gap:
        # Allowed only when an open gap is secondary to an already-verified full-parameter-space obstruction
        # (e.g., curved-space fakeon unclosed on top of flat-space Matsui causality obstruction).
        effective_open_gap = False
    else:
        effective_open_gap = (not clears_all_6) and open_gap
    return {
        "scheme": name,
        "criteria": criteria,
        "clears_all_6": clears_all_6,
        "clears_non_cc_5": clears_non_cc_5,
        "has_verified_param_space_non_cc_obstruction": param_space_obstruction,
        "has_rigorous_nonperturbative_open_gap": open_gap,
        "effective_unclosed_open_gap": effective_open_gap,
        "cc_obstructed": not criteria["clears_cc_catastrophe"],
    }


def evaluate_verdict(evidence: dict[str, Any]) -> dict[str, Any]:
    """Deterministic 3-way verdict classifier for Wave 40 Track W40-D2."""
    gate = load_design_gate()
    integrity_failures = check_governance_and_integrity(evidence, gate)
    if integrity_failures:
        raise ValueError(f"Governance/integrity gate failed: {integrity_failures}")

    schemes = evidence.get("schemes")
    if not isinstance(schemes, dict):
        raise ValueError("Missing 'schemes' mapping in evidence")

    expected = set(BRANCH_A_SCHEMES) | set(BRANCH_B_SCHEMES)
    missing = sorted(expected - set(schemes.keys()))
    if missing:
        raise ValueError(f"Missing required schemes in evidence: {missing}")

    branch_a_eval = [_evaluate_scheme(s, schemes[s]) for s in BRANCH_A_SCHEMES]
    branch_b_eval = [_evaluate_scheme(s, schemes[s]) for s in BRANCH_B_SCHEMES]
    all_eval = branch_a_eval + branch_b_eval

    breaching_schemes = [r["scheme"] for r in all_eval if r["clears_all_6"]]
    branch_a_all_obstructed = all(r["has_verified_param_space_non_cc_obstruction"] for r in branch_a_eval)
    branch_b_all_obstructed = all(r["has_verified_param_space_non_cc_obstruction"] for r in branch_b_eval)
    all_cc_obstructed = all(r["cc_obstructed"] for r in all_eval)

    unclosed_open_gap_schemes = [r["scheme"] for r in all_eval if r["effective_unclosed_open_gap"]]

    if breaching_schemes:
        verdict = "CONSTRUCTIVE_DOOR_D2_BREACH"
    elif branch_a_all_obstructed and branch_b_all_obstructed and not unclosed_open_gap_schemes:
        verdict = "SCOPED_OBSTRUCTION_DOOR_D2_CLOSED"
    elif unclosed_open_gap_schemes:
        verdict = "HOLD_EXACT_OPEN_GAP"
    else:
        raise ValueError(
            "Undecidable scheme state: no scheme cleared all 6 criteria, not both branches are "
            "parameter-space obstructed, and no scheme declared an effective open gap."
        )

    assert verdict in ALLOWED_VERDICTS
    return {
        "track_id": gate["track_id"],
        "verdict": verdict,
        "integrity_passed": True,
        "integrity_failures": [],
        "breaching_schemes": breaching_schemes,
        "branch_a_all_obstructed": branch_a_all_obstructed,
        "branch_b_all_obstructed": branch_b_all_obstructed,
        "all_cc_obstructed": all_cc_obstructed,
        "unclosed_open_gap_schemes": unclosed_open_gap_schemes,
        "branch_a_summary": branch_a_eval,
        "branch_b_summary": branch_b_eval,
    }
