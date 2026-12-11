"""Task-0 frozen gate tests for Wave 57 Track 1A independent audit."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave57_x_b1_frozen_gate", ROOT / "verdict.py")
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def clean_evidence():
    return {
        "schema_version": 1,
        "audit_lean_version": "4.36.0",
        "custody": dict.fromkeys(GATE.DESIGN["custody_keys"], "pass"),
        "verification": dict.fromkeys(GATE.DESIGN["verification_keys"], "pass"),
        "decisive": dict.fromkeys(GATE.DESIGN["decisive_keys"], "clear"),
        "counterfactuals": dict.fromkeys(
            GATE.DESIGN["counterfactual_keys"], "BOUNDARY1_PARTIALLY_RESOLVED"
        ),
        "flags": {
            "verifier_hardening_gap": False,
            "scope_amendment_required": False,
        },
        "counts": {
            "target_pytest_passed": 37,
            "tamper_fixtures_total": 24,
            "tamper_verdict_rejected": 24,
            "tamper_verdict_accepted": 0,
            "tamper_boundary_rejected": 24,
            "tamper_boundary_accepted": 0,
            "target_lean_theorems": 26,
            "target_lean_mutations_killed": 26,
            "audit_lean_theorems": 22,
            "audit_lean_mutations_killed": 22,
            "audit_lean_axioms": 0,
            "audit_lean_imports": 0,
            "audit_lean_sorry": 0,
            "audit_lean_warnings": 0,
            "gigalean_pins_checked": 5,
            "gigalean_pins_verified": 5,
            "gigalean_vbm_writes": 0,
            "figures_rendered": 2,
            "sobol_posterior_draws": 2048,
        },
    }


def test_verified_branch():
    assert GATE.classify(clean_evidence()) == "VERIFIED"


def test_amended_branches():
    e1 = clean_evidence()
    e1["flags"]["verifier_hardening_gap"] = True
    e1["counts"]["tamper_verdict_rejected"] = 16
    e1["counts"]["tamper_verdict_accepted"] = 8
    assert GATE.classify(e1) == "AMENDED"

    e2 = clean_evidence()
    e2["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e2) == "AMENDED"

    e3 = clean_evidence()
    e3["verification"]["probe3_s3_physical_stress_tests"] = "unresolved"
    assert GATE.classify(e3) == "AMENDED"

    e4 = clean_evidence()
    e4["decisive"]["lean_or_pin_contradiction"] = "unresolved"
    assert GATE.classify(e4) == "AMENDED"


@pytest.mark.parametrize(
    "key",
    [
        "fresh_replay_failure",
        "s1_s2_physics_contradiction",
        "s3_likelihood_contradiction",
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
    e["counterfactuals"][cf_key] = "BOUNDARY1_OBSTRUCTED"
    e["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert GATE.classify(e) == "REFUTED"


def test_counterfactual_inconsistency_fails_closed():
    e1 = clean_evidence()
    e1["counterfactuals"]["F123"] = "BOUNDARY1_SEQUESTERED_CC_VIABLE"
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
        ("gigalean_vbm_writes", 1),
        ("audit_lean_theorems", 19),
        ("audit_lean_mutations_killed", 21),
        ("target_pytest_passed", 36),
        ("sobol_posterior_draws", 1024),
        ("figures_rendered", 1),
        ("gigalean_pins_verified", 4),
    ],
)
def test_broken_certificates_always_fail_closed(field, value):
    e = clean_evidence()
    e["counts"][field] = value
    if field == "audit_lean_theorems":
        e["counts"]["audit_lean_mutations_killed"] = value
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"
    # Broken Lean certificate must never leak AMENDED either.
    e["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


def test_fake_lean_version_never_leaks():
    e = clean_evidence()
    e["audit_lean_version"] = "fake"
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"
    e["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


def test_schema_type_and_tamper_hardening():
    for bad_version in (0, 2, True, 1.0, "1"):
        e = clean_evidence()
        e["schema_version"] = bad_version
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    for section in (None, "custody", "verification", "decisive", "counterfactuals", "flags", "counts"):
        e = clean_evidence()
        target = e if section is None else e[section]
        target["injected_extra"] = True
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    e_gap = clean_evidence()
    e_gap["counts"]["tamper_verdict_rejected"] = 23
    e_gap["counts"]["tamper_verdict_accepted"] = 1
    assert GATE.classify(e_gap) == "INVALID_FAIL_CLOSED"

    e_bgap = clean_evidence()
    e_bgap["counts"]["tamper_boundary_rejected"] = 23
    e_bgap["counts"]["tamper_boundary_accepted"] = 1
    assert GATE.classify(e_bgap) == "INVALID_FAIL_CLOSED"

    e_sum = clean_evidence()
    e_sum["counts"]["tamper_verdict_rejected"] = 10
    assert GATE.classify(e_sum) == "INVALID_FAIL_CLOSED"

    e_bool = clean_evidence()
    e_bool["counts"]["audit_lean_axioms"] = False
    assert GATE.classify(e_bool) == "INVALID_FAIL_CLOSED"


@pytest.mark.parametrize(
    "raw",
    [
        '{"schema_version": 1, "schema_version": 1}',
        '{"schema_version": NaN}',
        '{"schema_version": Infinity}',
        '{"schema_version": -Infinity}',
        '{"schema_version": 1e400}',
        "{",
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
        for seg in (b"Users", b"home", b"private/var", b"private/tmp", b"Volumes", b"mnt")
    ]
    for rel in GATE.DESIGN["custody"]["frozen_files"]:
        raw = (ROOT / rel).read_bytes()
        assert banned not in raw.lower(), rel
        assert not any(tok in raw for tok in private), rel
        text = raw.decode("ascii")
        assert "\u2013" not in text and "\u2014" not in text, rel
