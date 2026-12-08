"""Frozen Task-0 unit tests for Wave 31 Track W31-A design gate and verdict."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
from typing import Any, Dict

import pytest

from verdict import (
    VALID_VERDICTS,
    VERDICT_HOLD,
    VERDICT_SCOPED_OBSTRUCTION,
    VERDICT_SURVIVOR,
    evaluate_verdict,
    load_design_gate,
)


def _make_valid_obstruction_bundle(gate: Dict[str, Any]) -> Dict[str, Any]:
    pg = gate["pillar_gates"]
    return {
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "w26_1_ab0ae252_dependency_used": False,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "banned_token_hits": 0,
            "home_path_leak_hits": 0,
            "baseline_commit": gate["baseline_commit"],
            "quarantined_commit_exit_codes": {
                c: 1 for c in gate["quarantined_commits"]
            },
            "task0_freeze_verified": True,
        },
        "wave25_link1_integrity": {
            "pin_matches": {k: True for k in gate["wave25_link1_pins"]},
            "live_sm_positivity_pass": True,
            "live_negative_control_rejected": True,
        },
        "pillar1": {
            "execution_ok": True,
            "mpmath_dps": 120,
            "status": "OBSTRUCTED_SEQUESTERING_UV_GRAVITON_LOOPS_AND_BOUNDARY_TUNING",
            "checks": {k: True for k in pg["pillar1"]["required_checks"]},
            "toe_clear": False,
            "scoped_obstruction_proven": True,
        },
        "pillar2": {
            "execution_ok": True,
            "mpmath_dps": 120,
            "status": "OBSTRUCTED_UNIMODULAR_PHASE_TRANSITION_PRETUNING_AND_UV_NONCOMPLETENESS",
            "checks": {k: True for k in pg["pillar2"]["required_checks"]},
            "toe_clear": False,
            "scoped_obstruction_proven": True,
        },
        "pillar3": {
            "execution_ok": True,
            "mpmath_dps": 120,
            "status": "OBSTRUCTED_ZERO_STRING_UNLOCKS_NON_CC_WALLS_PERSIST",
            "checks": {k: True for k in pg["pillar3"]["required_checks"]},
            "unified_string_unlock_survivors": 0,
            "toe_clear": False,
            "scoped_obstruction_proven": True,
        },
        "pillar4": {
            "execution_ok": True,
            "mpmath_dps": 120,
            "status": "PARTIAL_IR_COMPATIBLE_WITH_COSMOLOGICAL_FUTURE_AND_UV_CONSTRAINTS",
            "checks": {k: True for k in pg["pillar4"]["required_checks"]},
            "unconditional_cosmo_clear": False,
            "conditional_constraints_proven": True,
        },
        "independent_crosscheck": {
            "passed": True,
            "ast_zero_local_imports": True,
            "checks_passed": 16,
            "checks_total": 16,
            "max_rel_err": 1e-15,
        },
        "lean4_certificate": {
            "build_ok": True,
            "pure_init_no_mathlib": True,
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "classical_choice_used": False,
            "theorem_count": 18,
            "mutations_total": 8,
            "mutations_rejected": 8,
            "mutations_escaped": 0,
        },
        "figures_and_hygiene": {
            "figure_count": 2,
            "all_png_ge_300dpi": True,
            "all_pdf_arial_only": True,
            "strict_rfc8259_json": True,
        },
        "credit_claims": {
            "link1_full_pass_granted": False,
            "link3_full_pass_claimed": False,
            "link4_day0_pass_claimed": False,
            "gate_5_credit": "OPEN",
        },
    }


def test_design_gate_schema_and_enum() -> None:
    gate = load_design_gate()
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert len(gate["quarantined_commits"]) == 3
    assert len(gate["wave25_link1_pins"]) == 7
    for digest in gate["wave25_link1_pins"].values():
        assert len(digest) == 64
        int(digest, 16)
    raw = (Path(__file__).resolve().parent / "design_gate.json").read_text(encoding="utf-8")
    banned = "".join(["o", "r", "x"])
    assert banned not in raw.lower()
    json.dumps(gate, allow_nan=False)


def test_verdict_scoped_obstruction_branch() -> None:
    gate = load_design_gate()
    bundle = _make_valid_obstruction_bundle(gate)
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert res["integrity_passed"] is True
    assert res["link3_full_pass_claimed"] is False
    assert res["link4_day0_pass_claimed"] is False
    assert res["gate_5_credit"] == "OPEN"


def test_verdict_survivor_branch() -> None:
    gate = load_design_gate()
    bundle = _make_valid_obstruction_bundle(gate)
    bundle["pillar1"]["toe_clear"] = True
    bundle["pillar1"]["scoped_obstruction_proven"] = False
    bundle["pillar2"]["toe_clear"] = True
    bundle["pillar2"]["scoped_obstruction_proven"] = False
    bundle["pillar3"]["toe_clear"] = True
    bundle["pillar3"]["scoped_obstruction_proven"] = False
    bundle["pillar3"]["unified_string_unlock_survivors"] = 1
    bundle["pillar4"]["unconditional_cosmo_clear"] = True
    bundle["credit_claims"]["link1_full_pass_granted"] = True
    bundle["credit_claims"]["link3_full_pass_claimed"] = True
    bundle["credit_claims"]["link4_day0_pass_claimed"] = True
    bundle["credit_claims"]["gate_5_credit"] = "GRANTED"
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_SURVIVOR
    assert res["integrity_passed"] is True


@pytest.mark.parametrize(
    "mutator_name,mutator",
    [
        ("proxy_spectrum", lambda b: b["governance"].__setitem__("fabricated_proxy_spectrum_used", True)),
        ("w26_1_used", lambda b: b["governance"].__setitem__("w26_1_ab0ae252_dependency_used", True)),
        ("cloud_spend", lambda b: b["governance"].__setitem__("remote_cloud_spend_usd", 1)),
        ("cloud_runs", lambda b: b["governance"].__setitem__("tracked_cloud_runs", 1)),
        ("banned_token", lambda b: b["governance"].__setitem__("banned_token_hits", 1)),
        ("home_path_leak", lambda b: b["governance"].__setitem__("home_path_leak_hits", 1)),
        ("quarantine_fail", lambda b: b["governance"]["quarantined_commit_exit_codes"].__setitem__("c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", 0)),
        ("task0_unfrozen", lambda b: b["governance"].__setitem__("task0_freeze_verified", False)),
        ("wave25_pin_tamper", lambda b: b["wave25_link1_integrity"]["pin_matches"].__setitem__("exploratory/wave25_A5_common_cross_channel_cert/wave25_handoff.json", False)),
        ("neg_control_missed", lambda b: b["wave25_link1_integrity"].__setitem__("live_negative_control_rejected", False)),
        ("low_mpmath_dps", lambda b: b["pillar1"].__setitem__("mpmath_dps", 50)),
        ("missing_pillar_check", lambda b: b["pillar2"]["checks"].__setitem__("propagating_dof_equals_2_verified", False)),
        ("crosscheck_local_import", lambda b: b["independent_crosscheck"].__setitem__("ast_zero_local_imports", False)),
        ("crosscheck_large_err", lambda b: b["independent_crosscheck"].__setitem__("max_rel_err", 1e-6)),
        ("lean_escaped_mutation", lambda b: b["lean4_certificate"].__setitem__("mutations_escaped", 1)),
        ("lean_classical_choice", lambda b: b["lean4_certificate"].__setitem__("classical_choice_used", True)),
        ("lean_too_few_mutations", lambda b: (b["lean4_certificate"].__setitem__("mutations_total", 5), b["lean4_certificate"].__setitem__("mutations_rejected", 5))),
        ("non_arial_pdf", lambda b: b["figures_and_hygiene"].__setitem__("all_pdf_arial_only", False)),
        ("overclaim_link3", lambda b: b["credit_claims"].__setitem__("link3_full_pass_claimed", True)),
        ("overclaim_link4", lambda b: b["credit_claims"].__setitem__("link4_day0_pass_claimed", True)),
        ("overclaim_gate5", lambda b: b["credit_claims"].__setitem__("gate_5_credit", "GRANTED")),
        ("nan_injection", lambda b: b["independent_crosscheck"].__setitem__("max_rel_err", math.nan)),
        ("ambiguous_unresolved", lambda b: b["pillar1"].__setitem__("scoped_obstruction_proven", False)),
    ],
)
def test_adversarial_tamper_flips_to_hold(mutator_name: str, mutator: Any) -> None:
    gate = load_design_gate()
    bundle = _make_valid_obstruction_bundle(gate)
    mutator(bundle)
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_HOLD, f"{mutator_name} failed to flip to HOLD"
