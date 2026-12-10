"""Task-0 frozen gate tests for Wave 55 Track 1A independent audit."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave55_x_b2_frozen_gate", ROOT / "verdict.py")
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def clean_evidence():
    return {
        "schema_version": 1,
        "custody": dict.fromkeys(GATE.DESIGN["custody_keys"], "pass"),
        "verification": dict.fromkeys(GATE.DESIGN["verification_keys"], "pass"),
        "decisive": dict.fromkeys(GATE.DESIGN["decisive_keys"], "clear"),
        "counterfactuals": dict.fromkeys(
            GATE.DESIGN["counterfactual_keys"], "BOUNDARY2_PARTIALLY_SCOPED"
        ),
        "flags": {
            "verifier_hardening_gap": False,
            "scope_amendment_required": False,
        },
        "counts": {
            "target_pytest_passed": 23,
            "tamper_fixtures_total": 16,
            "tamper_fixtures_rejected": 16,
            "tamper_bypasses_found": 0,
            "target_lean_theorems": 27,
            "target_lean_mutations_killed": 27,
            "audit_lean_theorems": 22,
            "audit_lean_mutations_killed": 22,
            "audit_lean_axioms": 0,
            "audit_lean_imports": 0,
            "audit_lean_sorry": 0,
            "audit_lean_warnings": 0,
            "gigalean_pins_checked": 3,
            "gigalean_vbm_writes": 0,
            "figures_rendered": 3,
        },
    }


def test_confirmed_branch():
    assert GATE.classify(clean_evidence()) == "CONFIRMED"


def test_amended_branches():
    e1 = clean_evidence()
    e1["flags"]["verifier_hardening_gap"] = True
    e1["counts"]["tamper_fixtures_rejected"] = 12
    e1["counts"]["tamper_bypasses_found"] = 4
    assert GATE.classify(e1) == "AMENDED"

    e2 = clean_evidence()
    e2["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e2) == "AMENDED"

    e3 = clean_evidence()
    e3["verification"]["probe3_jacobi_and_pins"] = "unresolved"
    assert GATE.classify(e3) == "AMENDED"

    e4 = clean_evidence()
    e4["decisive"]["lean_or_pin_contradiction"] = "unresolved"
    assert GATE.classify(e4) == "AMENDED"


@pytest.mark.parametrize(
    "key",
    ["fresh_replay_failure", "physics_contradiction", "lean_or_pin_contradiction"],
)
def test_refuted_decisive_witnesses(key):
    e = clean_evidence()
    e["decisive"][key] = "witness"
    assert GATE.classify(e) == "REFUTED"


@pytest.mark.parametrize("cf_key", ["F0", "F1", "F2", "F3", "F123"])
def test_refuted_counterfactual_flip(cf_key):
    e = clean_evidence()
    e["counterfactuals"][cf_key] = "BOUNDARY2_OBSTRUCTED"
    e["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert GATE.classify(e) == "REFUTED"


def test_counterfactual_inconsistency_is_invalid():
    e = clean_evidence()
    e["counterfactuals"]["F123"] = "BOUNDARY2_INTERIOR_DECOUPLED"
    assert GATE.classify(e) == "INVALID"

    e2 = clean_evidence()
    e2["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert GATE.classify(e2) == "INVALID"


@pytest.mark.parametrize("custody_key", GATE.DESIGN["custody_keys"])
@pytest.mark.parametrize("status", ["fail", "unresolved"])
def test_custody_failure_is_invalid(custody_key, status):
    e = clean_evidence()
    e["custody"][custody_key] = status
    assert GATE.classify(e) == "INVALID"


def test_schema_and_count_hardening():
    for bad_version in (0, 2, True, 1.0, "1"):
        e = clean_evidence()
        e["schema_version"] = bad_version
        assert GATE.classify(e) == "INVALID"

    # Extra key rejected at every nested level.
    for section in (None, "custody", "verification", "decisive", "counterfactuals", "flags", "counts"):
        e = clean_evidence()
        target = e if section is None else e[section]
        target["injected_extra"] = True
        assert GATE.classify(e) == "INVALID"

    # Nonzero VBM writes always INVALID.
    e_vbm = clean_evidence()
    e_vbm["counts"]["gigalean_vbm_writes"] = 1
    assert GATE.classify(e_vbm) == "INVALID"

    # Tamper bypass without verifier_hardening_gap flag is INVALID.
    e_gap = clean_evidence()
    e_gap["counts"]["tamper_fixtures_rejected"] = 15
    e_gap["counts"]["tamper_bypasses_found"] = 1
    assert GATE.classify(e_gap) == "INVALID"

    # Tamper sum mismatch is INVALID.
    e_sum = clean_evidence()
    e_sum["counts"]["tamper_fixtures_rejected"] = 10
    assert GATE.classify(e_sum) == "INVALID"

    # Boolean masquerading as int in counts is INVALID.
    e_bool = clean_evidence()
    e_bool["counts"]["audit_lean_axioms"] = False
    assert GATE.classify(e_bool) == "INVALID"

    # Insufficient Lean audit certificate while marked pass is INVALID.
    e_lean = clean_evidence()
    e_lean["counts"]["audit_lean_theorems"] = 19
    e_lean["counts"]["audit_lean_mutations_killed"] = 19
    assert GATE.classify(e_lean) == "INVALID"

    # Unkilled mutation while marked pass is INVALID.
    e_mut = clean_evidence()
    e_mut["counts"]["audit_lean_mutations_killed"] = 21
    assert GATE.classify(e_mut) == "INVALID"


def test_cli_duplicate_keys_rejected(tmp_path):
    good = tmp_path / "good.json"
    good.write_text(json.dumps(clean_evidence()))
    out = subprocess.check_output([sys.executable, str(ROOT / "verdict.py"), str(good)], text=True)
    assert out.strip() == "CONFIRMED"

    dup = tmp_path / "dup.json"
    dup.write_text('{"schema_version": 1, "schema_version": 1}')
    out_dup = subprocess.check_output(
        [sys.executable, str(ROOT / "verdict.py"), str(dup)], text=True
    )
    assert out_dup.strip() == "INVALID"


def test_task0_hygiene():
    banned = bytes((111, 114, 120))
    private = [b"/" + seg + b"/" for seg in (b"Users", b"home", b"private/tmp", b"Volumes", b"mnt")]
    for rel in GATE.DESIGN["custody"]["frozen_files"]:
        raw = (ROOT / rel).read_bytes()
        assert banned not in raw.lower(), rel
        assert not any(tok in raw for tok in private), rel
