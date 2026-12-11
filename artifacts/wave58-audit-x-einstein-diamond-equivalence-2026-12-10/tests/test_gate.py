"""Task-0 frozen gate tests for Wave 58 Track 3A independent audit."""

import importlib.util
import json
from pathlib import Path
import re
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave58_x_diamond_frozen_gate", ROOT / "verdict.py")
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def clean_evidence():
    return {
        "schema": "5",
        "revision": "4",
        "track": GATE.DESIGN["track"],
        "audit_lean_version": "4.36.0",
        "custody": dict.fromkeys(GATE.DESIGN["custody_keys"], "pass"),
        "verification": dict.fromkeys(GATE.DESIGN["verification_keys"], "pass"),
        "decisive": dict.fromkeys(GATE.DESIGN["decisive_keys"], "clear"),
        "counterfactuals": dict.fromkeys(
            GATE.DESIGN["counterfactual_keys"], "EINSTEIN_DIAMOND_PARTIALLY_CLOSED"
        ),
        "flags": {
            "verifier_hardening_gap": False,
            "scope_amendment_required": False,
            "regulators_distinct": True,
        },
        "counts": {
            "target_pytest_passed": 35,
            "tamper_fixtures_total": 25,
            "tamper_verdict_rejected": 25,
            "tamper_verdict_accepted": 0,
            "tamper_boundary_rejected": 25,
            "tamper_boundary_accepted": 0,
            "target_lean_theorems": 30,
            "target_lean_mutations_killed": 30,
            "audit_lean_theorems": 24,
            "audit_lean_mutations_killed": 24,
            "audit_lean_axioms": 0,
            "audit_lean_imports": 0,
            "audit_lean_sorry": 0,
            "audit_lean_warnings": 0,
            "audit_lean_ground_decide": 0,
            "gigalean_pins_checked": 4,
            "gigalean_pins_verified": 4,
            "gigalean_vbm_writes": 0,
            "figures_rendered": 2,
        },
    }


def test_verified_branch():
    assert GATE.classify(clean_evidence()) == "VERIFIED"


def test_amended_branches():
    e1 = clean_evidence()
    e1["flags"]["verifier_hardening_gap"] = True
    e1["counts"]["tamper_verdict_rejected"] = 18
    e1["counts"]["tamper_verdict_accepted"] = 7
    assert GATE.classify(e1) == "AMENDED"

    e2 = clean_evidence()
    e2["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e2) == "AMENDED"

    e3 = clean_evidence()
    e3["verification"]["probe3_codressed_stress_tests"] = "unresolved"
    assert GATE.classify(e3) == "AMENDED"

    e4 = clean_evidence()
    e4["decisive"]["lean_or_pin_contradiction"] = "unresolved"
    assert GATE.classify(e4) == "AMENDED"


@pytest.mark.parametrize(
    "key",
    [
        "fresh_replay_failure",
        "d1_diamond_contradiction",
        "d2_boost_contradiction",
        "lean_or_pin_contradiction",
    ],
)
def test_refuted_decisive_witnesses(key):
    e = clean_evidence()
    e["decisive"][key] = "witness"
    assert GATE.classify(e) == "REFUTED"


@pytest.mark.parametrize("cf_key", ["F0", "F1", "F2", "F3", "F123"])
def test_refuted_counterfactual_flip(cf_key):
    e = clean_evidence()
    e["counterfactuals"][cf_key] = "EINSTEIN_DIAMOND_OBSTRUCTED"
    e["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert GATE.classify(e) == "REFUTED"


def test_counterfactual_inconsistency_fails_closed():
    e1 = clean_evidence()
    e1["counterfactuals"]["F123"] = "EINSTEIN_DIAMOND_RELATIONAL_VERIFIED"
    assert GATE.classify(e1) == "INVALID_FAIL_CLOSED"

    e2 = clean_evidence()
    e2["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert GATE.classify(e2) == "INVALID_FAIL_CLOSED"


@pytest.mark.parametrize("custody_key", GATE.DESIGN["custody_keys"])
@pytest.mark.parametrize("status", ["fail", "unresolved"])
def test_custody_failure_fails_closed(custody_key, status):
    e = clean_evidence()
    e["custody"][custody_key] = status
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


@pytest.mark.parametrize(
    "field,value",
    [
        ("audit_lean_axioms", 1),
        ("audit_lean_imports", 1),
        ("audit_lean_sorry", 1),
        ("audit_lean_warnings", 1),
        ("audit_lean_ground_decide", 1),
        ("gigalean_vbm_writes", 1),
        ("audit_lean_theorems", 23),
        ("audit_lean_mutations_killed", 23),
        ("target_lean_mutations_killed", 29),
        ("target_pytest_passed", 34),
        ("tamper_fixtures_total", 24),
        ("figures_rendered", 1),
        ("gigalean_pins_verified", 3),
    ],
)
def test_broken_certificates_always_fail_closed(field, value):
    e = clean_evidence()
    e["counts"][field] = value
    if field == "audit_lean_theorems":
        e["counts"]["audit_lean_mutations_killed"] = value
    if field == "tamper_fixtures_total":
        e["counts"]["tamper_verdict_rejected"] = value
        e["counts"]["tamper_boundary_rejected"] = value
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"
    e["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


def test_regulator_conflation_fails_closed():
    e = clean_evidence()
    e["flags"]["regulators_distinct"] = False
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"
    e["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


def test_fake_lean_version_and_identity_never_leak():
    for field, bad in (
        ("audit_lean_version", "fake"),
        ("schema", "4"),
        ("schema", 5),
        ("revision", "3"),
        ("revision", 4),
        ("track", "WRONG"),
    ):
        e = clean_evidence()
        e[field] = bad
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"
        e["flags"]["scope_amendment_required"] = True
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


def test_schema_type_bool_coercion_and_tamper_hardening():
    for section in (None, "custody", "verification", "decisive", "counterfactuals", "flags", "counts"):
        e = clean_evidence()
        target = e if section is None else e[section]
        target["injected_extra"] = True
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    for bad_zero in (False, 0.0, "0", None):
        e = clean_evidence()
        e["counts"]["audit_lean_axioms"] = bad_zero
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    for bad_bool in (0, 1, 0.0, 1.0, "false", None):
        e = clean_evidence()
        e["flags"]["verifier_hardening_gap"] = bad_bool
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    e_gap = clean_evidence()
    e_gap["counts"]["tamper_verdict_rejected"] = 24
    e_gap["counts"]["tamper_verdict_accepted"] = 1
    assert GATE.classify(e_gap) == "INVALID_FAIL_CLOSED"

    e_bgap = clean_evidence()
    e_bgap["counts"]["tamper_boundary_rejected"] = 24
    e_bgap["counts"]["tamper_boundary_accepted"] = 1
    assert GATE.classify(e_bgap) == "INVALID_FAIL_CLOSED"

    e_sum = clean_evidence()
    e_sum["counts"]["tamper_verdict_rejected"] = 10
    assert GATE.classify(e_sum) == "INVALID_FAIL_CLOSED"


@pytest.mark.parametrize(
    "raw",
    [
        '{"schema": "5", "schema": "5"}',
        '{"schema": "5", "\\u0073chema": "5"}',
        '{"schema": NaN}',
        '{"schema": Infinity}',
        '{"schema": -Infinity}',
        '{"schema": 1e400}',
        "{",
        "[]",
    ],
)
def test_strict_json_cli_rejection(tmp_path, raw):
    bad = tmp_path / "bad.json"
    bad.write_text(raw)
    assert GATE.read_verdict(bad) == "INVALID_FAIL_CLOSED"
    proc = subprocess.run(
        [sys.executable, "-B", str(ROOT / "verdict.py"), str(bad)],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 1
    assert proc.stdout.strip() == "INVALID_FAIL_CLOSED"


def test_cli_verified_exit_zero(tmp_path):
    good = tmp_path / "good.json"
    good.write_text(json.dumps(clean_evidence()))
    proc = subprocess.run(
        [sys.executable, "-B", str(ROOT / "verdict.py"), str(good)],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0
    assert proc.stdout.strip() == "VERIFIED"


def test_task0_hygiene():
    banned = bytes((111, 114, 120))
    private = [
        b"/" + seg + b"/"
        for seg in (b"users", b"home", b"private/var", b"private/tmp", b"volumes", b"mnt")
    ]
    for rel in GATE.DESIGN["custody"]["frozen_files"]:
        raw = (ROOT / rel).read_bytes()
        low = raw.lower()
        assert banned not in low, rel
        assert not any(tok in low for tok in private), rel
        assert not re.search(rb"chat_[a-z0-9-]{8,}", low), rel
        text = raw.decode("ascii")
        assert "\u2013" not in text and "\u2014" not in text, rel
