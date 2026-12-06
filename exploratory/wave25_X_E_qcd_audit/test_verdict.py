"""Pre-computation freeze tests for Wave 25 X-E-QCD design_gate.json and verdict.py."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from verdict import OVERALL_VERDICTS, REQUIRED_PROBES, VALID_PROBE_GRADES, compute_verdict

AUDIT_DIR = Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def _all_pass() -> dict[str, str]:
    return {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}


def test_design_gate_strict_json_and_pins() -> None:
    raw = (AUDIT_DIR / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw)
    assert gate["audit_id"] == "wave25_X_E_qcd_audit"
    assert gate["scope_and_constraints"]["remote_spend_usd"] == 0
    assert set(gate["probes"].keys()) == set(REQUIRED_PROBES)
    assert set(gate["verdict_schema"]["probe_grades"]) == VALID_PROBE_GRADES
    assert tuple(gate["verdict_schema"]["overall_verdicts"]) == OVERALL_VERDICTS
    pins = gate["pinned_target_sha256"]
    assert len(pins) == 12
    for rel_path, digest in pins.items():
        assert SHA256_RE.match(digest), f"invalid sha256 for {rel_path}: {digest}"


def test_hygiene_zero_banned_token_and_control_bytes() -> None:
    for path in sorted(AUDIT_DIR.rglob("*")):
        if not path.is_file() or path.suffix in {".png", ".pdf"}:
            continue
        raw_bytes = path.read_bytes()
        for b in raw_bytes:
            assert b != 0x7F and (b >= 0x20 or b in (0x09, 0x0A)), (
                f"disallowed control byte 0x{b:02x} in {path.name}"
            )
        text = raw_bytes.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"banned token found in {path.name}"


def test_all_verdicts_reachable_via_single_probe_mutation() -> None:
    seen: set[str] = set()

    base = compute_verdict(_all_pass())
    assert base["overall_verdict"] == "VERIFIED_SWEEP_READY"
    seen.add(base["overall_verdict"])

    for probe in REQUIRED_PROBES:
        for grade, expected in (
            ("PASS_WITH_AMENDMENTS", "CONFIRMED_WITH_AMENDMENTS"),
            ("OPEN", "AUDIT_INCOMPLETE"),
            ("BLOCKER_DEFECT", "HOLD_PRESWEEP_FIXES_REQUIRED"),
        ):
            mutated = _all_pass()
            mutated[probe] = grade
            out = compute_verdict(mutated)
            assert out["overall_verdict"] == expected
            seen.add(out["overall_verdict"])

    assert seen == set(OVERALL_VERDICTS)


def test_blocker_precedence_overrides_open_and_amended() -> None:
    grades = _all_pass()
    grades["Q2_verdict_and_boundary_contract"] = "BLOCKER_DEFECT"
    grades["Q5_lean4_formalization"] = "OPEN"
    grades["Q3_50digit_misalignment_and_harmonic_variance"] = "PASS_WITH_AMENDMENTS"
    out = compute_verdict(grades)
    assert out["overall_verdict"] == "HOLD_PRESWEEP_FIXES_REQUIRED"
    assert out["blocking_probes"] == ["Q2_verdict_and_boundary_contract"]


def test_open_precedence_overrides_amended() -> None:
    grades = _all_pass()
    grades["Q4_headroom_guards_and_handoff_integrity"] = "OPEN"
    grades["Q1_primary_source_and_provenance"] = "PASS_WITH_AMENDMENTS"
    out = compute_verdict(grades)
    assert out["overall_verdict"] == "AUDIT_INCOMPLETE"


@pytest.mark.parametrize(
    "bad_input,exc_type",
    [
        ([], TypeError),
        ("VERIFIED_PASS", TypeError),
        ({}, ValueError),
        ({p: "VERIFIED_PASS" for p in REQUIRED_PROBES[:-1]}, ValueError),
        ({**_all_pass(), "Q6_extra": "VERIFIED_PASS"}, ValueError),
        ({**_all_pass(), "Q1_primary_source_and_provenance": True}, TypeError),
        ({**_all_pass(), "Q1_primary_source_and_provenance": None}, TypeError),
        ({**_all_pass(), "Q1_primary_source_and_provenance": "PASS"}, ValueError),
    ],
)
def test_verdict_fail_closed_validation(bad_input, exc_type) -> None:
    with pytest.raises(exc_type):
        compute_verdict(bad_input)
